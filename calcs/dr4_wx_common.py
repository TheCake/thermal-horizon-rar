"""WX looks after WB5: the shared per-pair loader (plan of the WX looks,
step N; read-only on every input).

load_pairs() returns a dict of numpy arrays, one entry per kept pair of
list v4 (38,727 pairs), ordered by pair id ascending (pair = row of
data/dr4_t3b_sample_candidates_v4.csv). Sources:
  - the list (EDR3 columns of the catalogue, by catalogue_row);
  - data/edr3_binaries.fits.gz for EDR3 positions, proper motions and
    their errors and correlations (read once, cached for the 38,772 list
    rows in data/dr4_wx_edr3_cols.npz with the SHA-256 of the list and of
    the catalogue inside);
  - pull A (DR4 errors, ruwe, G, astrometry_origin), pull B of B1 (bin 0)
    and of B2 (bins 1-3) (DR4 pmra, pmdec, parallax, radial velocity),
    joined on (star, DR4 source_id), star = 2*pair + 0/1, DR4 ids from
    kept_pairs.csv;
  - data/dr4_wb5_data_all_pairs.csv (stratum, sbin, vt, gam as WB5 read
    them) and data/dr4_wb5_data_all.npz (counts) for the identity checks.

The velocity block is a copy of calcs/dr4_wb1_data.py velocities()
L157-201 (itself dr4_t3_loader._arrays), with rot = 1 and the radial
velocity rule 'dr4' of dr4_wb1_data.rv_view() L207-236, as the WB5 data
side ran it (calcs/dr4_wb5_data.py L320-321; calcs/dr4_wb1_data.py
L1118-1119). Its output is checked against dr4_wb1_data.velocities() run
on the same view and against the stored vt and gam.

Usage (repository root or anywhere):  py -X utf8 calcs/dr4_wx_common.py check
Imports: numpy, astropy; calcs/dr4_t3_loader.py and calcs/dr4_wb1_data.py
(both free of side effects at import: constants and functions only).
"""
import csv
import hashlib
import io
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import dr4_t3_loader as LDR                                    # noqa: E402
import dr4_wb1_data as D                                       # noqa: E402

LIST = 'data/dr4_t3b_sample_candidates_v4.csv'
DIR_A = 'data/dr4_wb1_pull_A_20261219T112642Z'
DIR_B1 = 'data/dr4_wb1_pull_B1_20261220T040924Z'
DIR_B2 = 'data/dr4_wb5_pull_B2_20261221T224729Z'
PAIRS_CSV = 'data/dr4_wb5_data_all_pairs.csv'
DATA_NPZ = 'data/dr4_wb5_data_all.npz'
CATALOGUE = 'data/edr3_binaries.fits.gz'
CACHE = 'data/dr4_wx_edr3_cols.npz'
N_PAIRS = 38727
N_LIST = 38772
SIG_SCALED_MED = (0.0111, 0.0231, 0.0391, 0.0616)   # reportMAP section 1 (design input)
K474 = 4.74047
VC_K = 0.9417

EDR3_COLS = ('source_id1', 'source_id2', 'ref_epoch1', 'ref_epoch2',
             'ra1', 'ra2', 'dec1', 'dec2',
             'parallax1', 'parallax2', 'parallax_error1', 'parallax_error2',
             'pmra1', 'pmra2', 'pmdec1', 'pmdec2',
             'pmra_error1', 'pmra_error2', 'pmdec_error1', 'pmdec_error2',
             'pmra_pmdec_corr1', 'pmra_pmdec_corr2',
             'phot_g_mean_mag1', 'phot_g_mean_mag2',
             'dr2_radial_velocity1', 'dr2_radial_velocity2',
             'dr2_radial_velocity_error1', 'dr2_radial_velocity_error2',
             'ruwe1', 'ruwe2', 'sep_AU', 'R_chance_align')

# DR4 astrometry_origin strings (pull A nulls.txt): which count as a
# companion flag. 'all_source_astrometry' = the AGIS solution is the adopted
# one (no flag). nss_* = a non-single-star solution was adopted (flag_comp).
# 'gaia_source_environment' = an environment / crowding solution: not a
# companion statement by itself; exposed separately as flag_env.
ORIGIN_COMP_PREFIX = 'nss_'
ORIGIN_ENV = 'gaia_source_environment'
INFO = {}   # filled by load_pairs: reference epochs, rv counts, input SHA-256


def P(rel):
    return os.path.join(ROOT, rel)


def input_files():
    """the files load_pairs reads (relative paths), for SHA-256 lines"""
    return [LIST, os.path.join(DIR_A, 'kept_pairs.csv').replace(os.sep, '/'),
            DIR_A + '/pullA.vot', DIR_B1 + '/pullB.vot', DIR_B2 + '/pullB.vot',
            PAIRS_CSV, DATA_NPZ, CACHE]


def sha256_file(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


# copied from calcs/dr4_t3_build.py _read_one (L199-216) and
# calcs/dr4_wb1_real.py read_vot (L123-135: the 1e20 fill -> NaN)
def read_vot(path):
    from astropy.table import Table
    t = Table.read(path)
    out = {}
    for n in t.colnames:
        c = t[n]
        if hasattr(c, 'mask') and np.any(c.mask):
            if c.dtype.kind == 'f':
                out[n.lower()] = np.asarray(c.filled(np.nan))
            else:
                out[n.lower()] = np.ma.MaskedArray(np.asarray(c.data.data),
                                                   mask=np.asarray(c.mask))
        else:
            out[n.lower()] = np.asarray(c)
    for k, v in list(out.items()):
        if isinstance(v, np.ndarray) and v.dtype.kind == 'f':
            bad = np.isfinite(v) & (np.abs(v) >= 1e19)
            if bad.any():
                v = v.copy()
                v[bad] = np.nan
                out[k] = v
    return out


def read_list():
    lines = [ln for ln in io.open(P(LIST), encoding='utf-8') if not ln.startswith('#')]
    rows = list(csv.DictReader(lines))
    out = {}
    for n in rows[0].keys():
        if n in ('catalogue_row', 'source_id1', 'source_id2'):
            out[n] = np.array([int(r[n]) for r in rows], dtype=np.int64)
        else:
            out[n] = np.array([float(r[n]) for r in rows])
    return out


# kept_pairs.csv reader: as calcs/dr4_wb1_real.py read_kept (L139-155)
def read_kept():
    with io.open(P(os.path.join(DIR_A, 'kept_pairs.csv')), encoding='utf-8') as f:
        lines = f.read().splitlines()
    head = lines[1].split(',')
    assert head == ['pair', 'edr3_source_id1', 'edr3_source_id2', 'source_id1',
                    'source_id2', 'sep_bin', 'ruwe_max', 'stratum'], 'kept_pairs header'
    f = [s.split(',') for s in lines[2:]]
    out = {c: np.array([int(r[j]) for r in f], dtype=np.int64)
           for j, c in enumerate(head) if c != 'ruwe_max'}
    out['ruwe_max'] = np.array([float(r[6]) for r in f])
    return out


def edr3_columns(L):
    """the EDR3 columns of the 38,772 list rows (list order), from the cache
    if its list SHA-256 matches, else from the catalogue (slow, once)"""
    lsha = sha256_file(P(LIST))
    cp = P(CACHE)
    if os.path.exists(cp):
        z = np.load(cp, allow_pickle=False)
        if str(z['list_sha256']) == lsha and all(c in z.files for c in EDR3_COLS):
            out = {c: z[c] for c in EDR3_COLS}
            out['catalogue_sha256'] = str(z['catalogue_sha256'])
            out['list_sha256'] = lsha
            return out
        raise SystemExit(f'STOP: {CACHE} exists but does not match the list; '
                         'move it aside by hand (this program never deletes)')
    from astropy.io import fits
    rows = L['catalogue_row']
    csha = sha256_file(P(CATALOGUE))
    with fits.open(P(CATALOGUE), memmap=False) as h:
        d = h[1].data
        out = {}
        for c in EDR3_COLS:
            a = np.asarray(d[c][rows])
            out[c] = a.astype(a.dtype.newbyteorder('='))
    np.savez(cp, list_sha256=np.array(lsha), catalogue_sha256=np.array(csha),
             catalogue_row=rows, **out)
    out['catalogue_sha256'] = csha
    out['list_sha256'] = lsha
    return out


class _Cols:
    def __init__(self, names):
        self.names = list(names)


class _View:
    """a catalogue-like view (d[name], d.columns.names, len) over the kept
    pairs, for dr4_wb1_data.rv_view / velocities and LDR._triad_turn"""

    def __init__(self, cols):
        self._c = cols
        self.columns = _Cols(cols.keys())

    def __getitem__(self, k):
        return self._c[k]

    def __len__(self):
        return len(next(iter(self._c.values())))


def _vel_block(d, pm, ok):
    """copy of calcs/dr4_wb1_data.py velocities() L157-201 with rot = 1,
    returning also the proper-motion difference vector (vx_, vy_) [mas/yr,
    2 minus 1, east and north, triad turn removed, perspective term added]
    and the builder's unit separation vector (sux_, suy_)"""
    dp = pm
    plx1, plx2 = d['parallax1'], d['parallax2']
    sep = d['sep_AU']
    G1m, G2m = d['phot_g_mean_mag1'], d['phot_g_mean_mag2']
    plx = 0.5*(plx1+plx2)
    MG1 = G1m+5*np.log10(np.maximum(plx1, 1e-6))-10
    MG2 = G2m+5*np.log10(np.maximum(plx2, 1e-6))-10
    Mtot_d = np.interp(MG1[ok], LDR.MG_T, LDR.MS_T)+np.interp(MG2[ok], LDR.MG_T, LDR.MS_T)
    s_d = sep[ok]/1e3
    dec_m = np.deg2rad(0.5*(d['dec1']+d['dec2']))
    dra = (d['ra2']-d['ra1']+180.0) % 360.0 - 180.0
    sx_ = dra*np.cos(dec_m); sy_ = d['dec2']-d['dec1']
    sn_ = np.maximum(np.hypot(sx_, sy_), 1e-12)
    sux_, suy_ = sx_/sn_, sy_/sn_
    _cn = list(d.columns.names)

    def _pick(*names):
        for n in names:
            if n in _cn:
                return np.asarray(d[n], dtype=np.float64)
        raise KeyError(names)
    r1_ = _pick('radial_velocity1', 'dr2_radial_velocity1', 'rv1')
    r2_ = _pick('radial_velocity2', 'dr2_radial_velocity2', 'rv2')
    try:
        er1_ = _pick('radial_velocity_error1', 'dr2_radial_velocity_error1')
        er2_ = _pick('radial_velocity_error2', 'dr2_radial_velocity_error2')
    except KeyError:
        er1_ = np.full(len(r1_), 2.0); er2_ = np.full(len(r2_), 2.0)
    h1_, h2_ = np.isfinite(r1_), np.isfinite(r2_)
    w1_ = np.where(h1_, 1.0/np.maximum(er1_, 0.5)**2, 0.0)
    w2_ = np.where(h2_, 1.0/np.maximum(er2_, 0.5)**2, 0.0)
    rvs_ = (np.where(h1_, r1_, 0.0)*w1_ + np.where(h2_, r2_, 0.0)*w2_) \
        / np.maximum(w1_+w2_, 1e-12)
    plxv = plx
    th_ = sep/(2.06265e8/plx)
    pmcor_ = rvs_*th_*plxv/4.74047
    spx, spy = LDR._triad_turn(d, dp)
    vx_ = dp['pmra2']-dp['pmra1'] - spx + pmcor_*sux_
    vy_ = dp['pmdec2']-dp['pmdec1'] - spy + pmcor_*suy_
    vt_d = (4.74047/plxv[ok]*np.hypot(vx_[ok], vy_[ok]))/(0.9417*np.sqrt(Mtot_d/s_d))
    cosg = np.abs(sx_*vx_+sy_*vy_)/np.maximum(np.hypot(sx_, sy_)*np.hypot(vx_, vy_), 1e-12)
    gam_d = np.degrees(np.arccos(np.clip(cosg, 0, 1)))[ok]
    return dict(vt=vt_d, gam=gam_d, vx=vx_, vy=vy_, sux=sux_, suy=suy_,
                has_rv=(h1_ | h2_), Mtot=Mtot_d, s_d=s_d, plx=plx,
                spx=spx, spy=spy, pmcor=pmcor_)


def pos_angle(ra1, dec1, ra2, dec2):
    """position angle of star 2 seen from star 1, degrees east of north
    (0 = north, 90 = east), exact spherical formula, in [0, 360)"""
    a1, d1, a2, d2 = (np.deg2rad(np.asarray(x, dtype=np.float64)) for x in (ra1, dec1, ra2, dec2))
    da = a2 - a1
    y = np.sin(da)*np.cos(d2)
    x = np.cos(d1)*np.sin(d2) - np.sin(d1)*np.cos(d2)*np.cos(da)
    return np.degrees(np.arctan2(y, x)) % 360.0


def rot_to_sep(v, pa_deg):
    """(east, north) components -> (along the separation, across it).
    Along = unit vector (sin pa, cos pa) from star 1 to star 2; across =
    (-cos pa, sin pa), so that the map is a proper rotation (det +1).
    v: (N,2) vector or (N,2,2) covariance (returns R C R^T)."""
    t = np.deg2rad(np.asarray(pa_deg, dtype=np.float64))
    s, c = np.sin(t), np.cos(t)
    R = np.empty((len(t), 2, 2))
    R[:, 0, 0], R[:, 0, 1] = s, c
    R[:, 1, 0], R[:, 1, 1] = -c, s
    v = np.asarray(v, dtype=np.float64)
    if v.ndim == 2:
        return np.einsum('nij,nj->ni', R, v)
    return np.einsum('nij,njk,nlk->nil', R, v, R)


def pm_cov(Pd, release):
    """(N,2,2) covariance [mas^2/yr^2] of the relative proper motion (star 2
    minus star 1) in (east, north) for release 'd' (DR4) or 'e' (EDR3): the
    sum of the two stars' 2x2 covariances with their pmra-pmdec correlations,
    the stars independent"""
    if release not in ('d', 'e'):
        raise ValueError(release)
    C = np.zeros((len(Pd['pair']), 2, 2))
    for s in '12':
        a, b, r = (np.asarray(Pd[f'{k}{s}_{release}'], dtype=np.float64)
                   for k in ('epmra', 'epmdec', 'corr'))
        C[:, 0, 0] += a*a
        C[:, 1, 1] += b*b
        C[:, 0, 1] += r*a*b
        C[:, 1, 0] += r*a*b
    return C


def load_pairs(verbose=False, checks=None):
    """the per-pair dict (see the module docstring); every identity check
    raises AssertionError on failure; `checks` (a list) collects PASS lines"""
    chk = checks if checks is not None else []

    def ok(cond, line):
        if not cond:
            raise AssertionError('FAIL ' + line)
        chk.append('PASS ' + line)
        if verbose:
            print('PASS ' + line, flush=True)

    L = read_list()
    ok(len(L['catalogue_row']) == N_LIST, f'list rows {len(L["catalogue_row"])} == {N_LIST}')
    E = edr3_columns(L)
    ok(np.array_equal(E['source_id1'].astype(np.int64), L['source_id1'])
       and np.array_equal(E['source_id2'].astype(np.int64), L['source_id2']),
       'catalogue rows of the list: source_id1/2 equal the list (all 38,772 rows)')
    K = read_kept()
    o = np.argsort(K['pair'], kind='stable')
    K = {k: v[o] for k, v in K.items()}
    p = K['pair']
    n = len(p)
    ok(n == N_PAIRS and len(np.unique(p)) == n, f'kept pairs {n} == {N_PAIRS}, ids unique')
    ok(np.array_equal(L['source_id1'][p], K['edr3_source_id1'])
       and np.array_equal(L['source_id2'][p], K['edr3_source_id2']),
       'kept_pairs EDR3 ids equal the list rows')

    # ---- pull A by (star, DR4 id)
    A = read_vot(P(os.path.join(DIR_A, 'pullA.vot')))
    keyA = {}
    for j, (a, b) in enumerate(zip(np.asarray(A['star']), np.asarray(A['source_id']))):
        kk = (int(a), int(b))
        if kk in keyA:
            raise AssertionError(f'FAIL pull A: (star, source_id) {kk} twice')
        keyA[kk] = j
    jA = {}
    for c, sid in (('1', K['source_id1']), ('2', K['source_id2'])):
        st = 2*p + (0 if c == '1' else 1)
        jA[c] = np.array([keyA[(int(a), int(b))] for a, b in zip(st, sid)])
    ok(True, 'pull A: every kept star found by (star, DR4 source_id), keys unique')
    pipe = np.concatenate([np.asarray(A['astro_pipeline'])[jA[c]] for c in '12'])
    ok(np.all(pipe == 3), 'pull A rows of the kept stars: astro_pipeline == 3 (AGIS) for all')

    # ---- pull B (B1 then B2, as dr4_wb5_data.py L283-292)
    Bt = {'B1': read_vot(P(os.path.join(DIR_B1, 'pullB.vot'))),
          'B2': read_vot(P(os.path.join(DIR_B2, 'pullB.vot')))}
    colsB = ('pmra', 'pmdec', 'parallax', 'radial_velocity', 'radial_velocity_error')
    allB = {c: np.concatenate([np.asarray(Bt[k][c], dtype=np.float64) for k in sorted(Bt)]) for c in colsB}
    allstar = np.concatenate([np.asarray(Bt[k]['star'], dtype=np.int64) for k in sorted(Bt)])
    allsid = np.concatenate([np.asarray(Bt[k]['source_id'], dtype=np.int64) for k in sorted(Bt)])
    keyB = {}
    for j, (s_, i_) in enumerate(zip(allstar, allsid)):
        kk = (int(s_), int(i_))
        if kk in keyB:
            raise AssertionError('FAIL pull B returned a star twice')
        keyB[kk] = j
    jB = {}
    for c, sid in (('1', K['source_id1']), ('2', K['source_id2'])):
        st = 2*p + (0 if c == '1' else 1)
        jB[c] = np.array([keyB[(int(a), int(b))] for a, b in zip(st, sid)])
    ok(all(np.all(np.isfinite(allB[m][jB[c]])) for m in ('pmra', 'pmdec', 'parallax') for c in '12'),
       'pull B: every kept star found, pmra, pmdec, parallax finite')

    # ---- per-pair EDR3 view (list order -> kept pairs)
    cols = {c: E[c][p] for c in EDR3_COLS}
    view = _View(cols)
    rows_all = np.arange(n)
    view_rv, rvcnt = D.rv_view(view, rows_all, jB, allB, 'dr4')
    pm = {f'{m}{c}': allB[m][jB[c]] for m in ('pmra', 'pmdec') for c in '12'}
    keep = np.ones(n, dtype=bool)
    V = _vel_block(view_rv, pm, keep)
    Vref = D.velocities(view_rv, keep, pm, True)
    ok(np.array_equal(V['vt'], Vref['vt_d']) and np.array_equal(V['gam'], Vref['gam_d']),
       'copied velocity block == dr4_wb1_data.velocities (rot 1, rv rule dr4), bit for bit')

    # ---- stored WB5 per-pair csv
    rows = list(csv.DictReader(io.open(P(PAIRS_CSV), encoding='utf-8')))
    S = {k: np.array([r[k] for r in rows]) for k in rows[0].keys()}
    so = np.argsort(S['pair'].astype(np.int64), kind='stable')
    S = {k: v[so] for k, v in S.items()}
    ok(np.array_equal(S['pair'].astype(np.int64), p), 'pairs csv: pair ids == kept pairs')
    ok(np.array_equal(S['catalogue_row'].astype(np.int64), L['catalogue_row'][p]),
       'pairs csv: catalogue_row == list catalogue_row')
    stratum = S['stratum'].astype(np.int64); sbin = S['sbin'].astype(np.int64)
    ok(np.array_equal(stratum, K['stratum']) and np.array_equal(sbin, K['sep_bin']),
       'stratum, sbin: pairs csv == kept_pairs.csv')
    vt = S['vt'].astype(np.float64); gam = S['gam'].astype(np.float64)
    rel = np.abs(V['vt']/vt - 1.0)
    dg = np.abs(V['gam'] - gam)
    ok(rel.max() < 1e-6 and dg.max() < 1e-6,
       f'vt recomputed (full formula: triad turn + perspective term) vs stored, all {n} pairs: '
       f'max rel diff {rel.max():.2e}; gam max abs diff {dg.max():.2e} deg')
    iv, ig = D.cells(vt, gam)
    ok(np.array_equal(iv, S['iv'].astype(np.int64)) and np.array_equal(ig, S['ig'].astype(np.int64)),
       'cells (dr4_wb1_data.cells, L239-247) of stored vt, gam == iv, ig of the pairs csv')
    Z = np.load(P(DATA_NPZ), allow_pickle=False)
    cnt = np.zeros((4, 4, D.NV, D.NG), dtype=np.int64)
    np.add.at(cnt, (stratum, sbin, iv, ig), 1)
    ok(np.array_equal(cnt, Z['counts']), 'counts (4,4,20,6) rebuilt from (stratum, sbin, iv, ig) == npz counts')
    iv2, ig2 = D.cells(V['vt'], V['gam'])
    cnt2 = np.zeros_like(cnt)
    np.add.at(cnt2, (stratum, sbin, iv2, ig2), 1)
    ok(np.array_equal(cnt2, Z['counts']), 'counts rebuilt from the RECOMPUTED vt, gam == npz counts')

    # ---- assemble
    plx = 0.5*(cols['parallax1'].astype(np.float64)+cols['parallax2'].astype(np.float64))
    ok(np.array_equal(plx, V['plx']), 'plx (mean EDR3 parallax) == the velocity block\'s')
    s_kau = V['s_d']
    mtot = V['Mtot']
    vc = VC_K*np.sqrt(mtot/s_kau)
    gA = lambda nm, c: np.asarray(A[nm], dtype=np.float64)[jA[c]]  # noqa: E731
    e4 = {'pmra_error1': gA('pmra_error', '1'), 'pmra_error2': gA('pmra_error', '2'),
          'pmdec_error1': gA('pmdec_error', '1'), 'pmdec_error2': gA('pmdec_error', '2')}
    sigv = LDR._sig_c(plx, e4)
    org = {c: np.array([str(x) for x in np.asarray(A['astrometry_origin'])[jA[c]]]) for c in '12'}
    comp = {c: np.char.startswith(org[c], ORIGIN_COMP_PREFIX) for c in '12'}
    env = {c: org[c] == ORIGIN_ENV for c in '12'}
    vx, vy = V['vx'], V['vy']
    sc = K474/plx/vc
    ux, uy = vx*sc, vy*sc
    u_par = ux*V['sux'] + uy*V['suy']
    u_perp = -ux*V['suy'] + uy*V['sux']
    pa = pos_angle(cols['ra1'], cols['dec1'], cols['ra2'], cols['dec2'])
    out = dict(
        pair=p, catalogue_row=L['catalogue_row'][p], stratum=stratum, sbin=sbin,
        vt=vt, gam=gam, s_kau=s_kau, plx=plx, dist_pc=1000.0/plx,
        m1=np.interp(cols['phot_g_mean_mag1'] + 5*np.log10(np.maximum(cols['parallax1'], 1e-6)) - 10,
                     LDR.MG_T, LDR.MS_T),
        m2=np.interp(cols['phot_g_mean_mag2'] + 5*np.log10(np.maximum(cols['parallax2'], 1e-6)) - 10,
                     LDR.MG_T, LDR.MS_T),
        mtot=mtot, theta_arcsec=L['sep_AU'][p]*plx/1000.0, vc_kms=vc,
        g1_e=cols['phot_g_mean_mag1'].astype(np.float64), g2_e=cols['phot_g_mean_mag2'].astype(np.float64),
        g1_d=gA('phot_g_mean_mag', '1'), g2_d=gA('phot_g_mean_mag', '2'),
        pmra1_d=pm['pmra1'], pmdec1_d=pm['pmdec1'], pmra2_d=pm['pmra2'], pmdec2_d=pm['pmdec2'],
        epmra1_d=e4['pmra_error1'], epmdec1_d=e4['pmdec_error1'], corr1_d=gA('pmra_pmdec_corr', '1'),
        epmra2_d=e4['pmra_error2'], epmdec2_d=e4['pmdec_error2'], corr2_d=gA('pmra_pmdec_corr', '2'),
        plx1_d=allB['parallax'][jB['1']], plx2_d=allB['parallax'][jB['2']],
        ruwe1_d=gA('ruwe', '1'), ruwe2_d=gA('ruwe', '2'),
        origin1=org['1'], origin2=org['2'],
        flag_comp=comp['1'] | comp['2'], flag_env=env['1'] | env['2'],
        rchance=L['R_chance_align'][p], has_rv=V['has_rv'],
        sigv_kms=sigv, sig_scaled=sigv/vc, pa_deg=pa,
        turn_ra=np.asarray(V['spx'], dtype=np.float64), turn_dec=np.asarray(V['spy'], dtype=np.float64),
        pmcor=np.asarray(V['pmcor'], dtype=np.float64),
        vtan_ra=K474/plx*0.5*(pm['pmra1']+pm['pmra2']),
        vtan_dec=K474/plx*0.5*(pm['pmdec1']+pm['pmdec2']),
        u_par=u_par, u_perp=u_perp,
        source_id1_e=K['edr3_source_id1'], source_id2_e=K['edr3_source_id2'],
        source_id1_d=K['source_id1'], source_id2_d=K['source_id2'],
    )
    for c in '12':
        for k, src in (('pmra', 'pmra'), ('pmdec', 'pmdec'), ('epmra', 'pmra_error'),
                       ('epmdec', 'pmdec_error'), ('corr', 'pmra_pmdec_corr'),
                       ('plx', 'parallax'), ('eplx', 'parallax_error'), ('ra', 'ra'), ('dec', 'dec')):
            key = f'{k}{c}_e' if k not in ('ra', 'dec') else f'{k}{c}'
            out[key] = cols[src + c].astype(np.float64)
    # side information (not per-pair arrays) kept out of the returned dict
    INFO.clear()
    INFO.update(ref_epoch_e=np.unique(np.concatenate([cols['ref_epoch1'], cols['ref_epoch2']])).tolist(),
                ref_epoch_d=np.unique(np.concatenate([gA('ref_epoch', c) for c in '12'])).tolist(),
                rv_counts=rvcnt, list_sha256=E['list_sha256'], catalogue_sha256=E['catalogue_sha256'])

    # ---- remaining identity checks
    ok(np.allclose(out['m1'] + out['m2'], mtot, rtol=0, atol=1e-12), 'm1 + m2 == mtot of the velocity block')
    ok(np.all(np.isfinite(sigv)), f'sigv_kms finite for all {n}')
    meds = [float(np.median(out['sig_scaled'][sbin == b])) for b in range(4)]
    ok(all(abs(m - t) <= 5e-5 for m, t in zip(meds, SIG_SCALED_MED)),
       'sig_scaled medians per bin ' + ', '.join(f'{m:.4f}' for m in meds)
       + ' == ' + ', '.join(f'{t:.4f}' for t in SIG_SCALED_MED) + ' (within 5e-5)')
    un = np.hypot(u_par, u_perp)
    r2 = np.abs(un/vt - 1)
    ok(r2.max() < 1e-6, f'|(u_par, u_perp)| == stored vt: max rel diff {r2.max():.2e}')
    g2 = np.degrees(np.arccos(np.clip(np.abs(u_par)/np.maximum(un, 1e-300), 0, 1)))
    ok(np.max(np.abs(g2 - gam)) < 1e-6, f'gam from (u_par, u_perp) == stored gam: max diff {np.max(np.abs(g2 - gam)):.2e} deg')
    pa_flat = np.degrees(np.arctan2(V['sux'], V['suy'])) % 360.0
    dpa = np.abs((pa - pa_flat + 180.0) % 360.0 - 180.0)
    # the builder's direction is a flat-sky one (dra*cos(mean dec), ddec):
    # it differs from the spherical position angle by a small amount that
    # grows with separation and |dec|; tolerance 1 deg, max and 99.9th
    # percentile printed (u_par, u_perp follow the BUILDER's direction, so
    # that they reproduce the stored gam; pa_deg is the spherical one)
    jm = int(np.argmax(dpa))
    ok(dpa.max() < 1.0, f'pa_deg (spherical) vs the builder\'s flat separation direction: max diff {dpa.max():.3f} deg '
       f'(at |dec| {abs(cols["dec1"][jm]):.1f} deg, theta {out["theta_arcsec"][jm]:.0f} arcsec); '
       f'99.9th percentile {np.percentile(dpa, 99.9):.2e} deg; median {np.median(dpa):.2e} deg')
    v1 = rot_to_sep(np.stack([ux, uy], 1), pa)
    dd = np.max(np.hypot(v1[:, 0] - u_par, v1[:, 1] - u_perp)/vt)
    ok(dd < 0.02, f'rot_to_sep(u, pa_deg) vs (u_par, u_perp): max rel diff {dd:.2e} (= the angle difference above, in radians)')
    return out


def _check():
    import time
    t0 = time.time()
    lines = []
    Pd = load_pairs(verbose=True, checks=lines)
    n = len(Pd['pair'])
    print(f'shape: {n} pairs; keys {len(Pd)}')
    for k in ('g1_d', 'g2_d', 'ruwe1_d', 'ruwe2_d', 'corr1_d', 'corr2_d', 'corr1_e', 'corr2_e',
              'plx1_d', 'plx2_d', 'eplx1_e', 'eplx2_e', 'rchance'):
        print(f'finite {k}: {int(np.isfinite(Pd[k]).sum())} of {n}')
    bad = [k for k, v in Pd.items() if len(v) != n]
    print('keys with a length other than', n, ':', bad)
    print('has_rv pairs:', int(Pd['has_rv'].sum()), '; rv counts per star:', INFO['rv_counts'])
    print('flag_comp pairs:', int(Pd['flag_comp'].sum()), '; flag_env pairs:', int(Pd['flag_env'].sum()))
    orgs = np.concatenate([Pd['origin1'], Pd['origin2']])
    u, c = np.unique(orgs, return_counts=True)
    print('astrometry_origin per kept star:', dict(zip(u.tolist(), c.tolist())))
    print('ref_epoch EDR3 distinct:', INFO['ref_epoch_e'], '; DR4 distinct:', INFO['ref_epoch_d'])
    # convention of pmra (cos dec included?): per-star ratio of DR4 to EDR3
    # pmra at high |dec| for fast stars: 1 if both are mu_alpha*, 1/cos(dec)
    # (>= 2 at |dec| > 60) if one release were d(alpha)/dt
    pd_ = np.concatenate([Pd['pmra1_d'], Pd['pmra2_d']]); pe_ = np.concatenate([Pd['pmra1_e'], Pd['pmra2_e']])
    de_ = np.concatenate([Pd['dec1'], Pd['dec2']])
    m = (np.abs(de_) > 60) & (np.abs(pe_) > 20)
    print(f'pmra convention: stars |dec|>60 and |pmra_e|>20 mas/yr: {int(m.sum())}; median pmra_d/pmra_e '
          f'{np.median(pd_[m]/pe_[m]):.3f} (1 = same convention; 1/cos(dec) would be >= 2)')
    print('cache:', CACHE, 'list sha256 inside matches; catalogue sha256',
          str(np.load(P(CACHE))['catalogue_sha256']))
    print(f'ALL {len(lines)} CHECKS PASS; {time.time() - t0:.1f} s')


if __name__ == '__main__':
    if sys.argv[1:] == ['check']:
        _check()
    else:
        print(__doc__)
