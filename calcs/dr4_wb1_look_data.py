"""WB1 after its stop: the look at the close pairs, data side and description
(DR4-WB1-CLOSE-LOOK.md, questions 1 and 3). Run from the repository root with
no arguments; reads local files only; writes data/dr4_wb1_look_data.txt.

Blinding of the wide pairs: the close bin (sep_bin == 0 of the manifest
kept_pairs.csv of pull A) is selected first; every motion column (EDR3 or DR4
proper motion, radial velocity) is taken only through the index of close-bin
rows in the same statement; the pair set is asserted equal to the 27,379
pairs of data/dr4_wb1_data_B1_pairs.csv. Errors, ruwe, parallaxes,
magnitudes and separations are not motions.

The velocity vt is recomputed here from the stated formula (registration
Section 2, as calcs/dr4_wb1_data.py velocities() applies it), written anew;
the data program is not imported. Only the mass-luminosity table and the cell
edges are taken from calcs/dr4_t3_loader.py (constants).

Deterministic: no clock, no random numbers.
"""
import io
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)
import dr4_t3_loader as LDR                                    # noqa: E402  (constants only)

ADIR = 'data/dr4_wb1_pull_A_20261219T112642Z'
BDIR = 'data/dr4_wb1_pull_B1_20261220T040924Z'
PAIRS = 'data/dr4_wb1_data_B1_pairs.csv'
NPZ = 'data/dr4_wb1_data_B1.npz'
CAND = 'data/dr4_t3b_sample_candidates_v4.csv'
CAT = 'data/edr3_binaries.fits.gz'
NOISE = 'data/dr4_wb1_noise_check.txt'
DEVQ = 'data/dr4_t3_quart_comp.txt'
OUT = 'data/dr4_wb1_look_data.txt'
N_CLOSE = 27379
K = 4.74047
VN0 = 0.9417          # sqrt(G Msun / 1 kAU) in km/s
SENT = 1e19

L = []


def out(s=''):
    L.append(s)
    print(s, flush=True)


def f8(a):
    return np.asarray(a, dtype=np.float64)


def bad(a):
    a = f8(a)
    return ~np.isfinite(a) | (np.abs(a) >= SENT)


def q(a, p):
    return float(np.percentile(a, p)) if len(a) else float('nan')


def share(m):
    return float(np.mean(m)) if len(m) else float('nan')


# ------------------------------------------------------------------ inputs
def read_kept():
    with io.open(os.path.join(ADIR, 'kept_pairs.csv'), encoding='utf-8') as f:
        lines = f.read().splitlines()
    edges = [float(x) for x in lines[0].rsplit(') ', 1)[1].split(', ')]
    head = lines[1].split(',')
    rows = [s.split(',') for s in lines[2:] if s]
    K_ = {c: np.array([int(r[j]) for r in rows], dtype=np.int64)
          for j, c in enumerate(head) if c != 'ruwe_max'}
    K_['ruwe_max'] = np.array([float(r[head.index('ruwe_max')]) for r in rows])
    return K_, edges


def read_pairs():
    with io.open(PAIRS, encoding='utf-8') as f:
        lines = f.read().splitlines()
    head = lines[0].split(',')
    rows = [s.split(',') for s in lines[1:] if s]
    P = {}
    for j, c in enumerate(head):
        if c in ('q', 'vt', 'gam'):
            P[c] = np.array([float(r[j]) for r in rows])
        elif c == 'class':
            P[c] = [r[j] for r in rows]
        else:
            P[c] = np.array([int(r[j]) for r in rows], dtype=np.int64)
    return P


def read_cand():
    with io.open(CAND, encoding='utf-8') as f:
        lines = [ln for ln in f.read().splitlines() if ln and not ln.startswith('#')]
    head = lines[0].split(',')
    jr, j1, j2 = head.index('catalogue_row'), head.index('source_id1'), head.index('source_id2')
    r = [s.split(',') for s in lines[1:]]
    return (np.array([int(x[jr]) for x in r], dtype=np.int64),
            np.array([int(x[j1]) for x in r], dtype=np.int64),
            np.array([int(x[j2]) for x in r], dtype=np.int64))


def vot(path):
    from astropy.table import Table
    t = Table.read(path)
    o, nmask = {}, {}
    for c in t.colnames:
        col = t[c]
        m = np.asarray(getattr(col, 'mask', np.zeros(len(col), bool)))
        m = np.broadcast_to(m, (len(col),)) if m.ndim == 0 else m
        nmask[c.lower()] = int(np.sum(m))
        if col.dtype.kind == 'f':
            o[c.lower()] = np.ma.filled(np.ma.asarray(col).astype(np.float64), np.nan)
        elif col.dtype.kind in 'iu':
            o[c.lower()] = np.asarray(np.ma.filled(np.ma.asarray(col).astype(np.int64), -999999))
        else:
            o[c.lower()] = np.array([str(x) for x in col])   # masked entries read '--'
    return o, nmask


def parse_reconcile(path):
    d = {}
    with io.open(path, encoding='utf-8') as f:
        for ln in f.read().splitlines():
            m = re.match(r'^(.*?):\s*(\d+)$', ln)
            if m:
                d[m.group(1).strip()] = int(m.group(2))
            else:
                d.setdefault('_lines', []).append(ln)
    return d


# ---------------------------------------------------------------- the turn
def turn(ra1, de1, ra2, de2, a1, d1, a2, d2):
    """(2 minus 1) spurious proper motion from the turn of the east/north
    triad between the two positions, symmetric mean (written anew)"""
    def en(ra, de):
        a, b = np.deg2rad(ra), np.deg2rad(de)
        e = np.column_stack([-np.sin(a), np.cos(a), np.zeros_like(a)])
        n = np.column_stack([-np.sin(b)*np.cos(a), -np.sin(b)*np.sin(a), np.cos(b)])
        return e, n
    e1, n1 = en(ra1, de1)
    e2, n2 = en(ra2, de2)
    V1 = a1[:, None]*e1 + d1[:, None]*n1
    V2 = a2[:, None]*e2 + d2[:, None]*n2
    dot = lambda x, y: np.einsum('ij,ij->i', x, y)  # noqa: E731
    sx = 0.5*((dot(V1, e2) - a1) + (a2 - dot(V2, e1)))
    sy = 0.5*((dot(V1, n2) - d1) + (d2 - dot(V2, n1)))
    return sx, sy


def main():
    out('WB1 AFTER ITS STOP: THE CLOSE PAIRS, DATA SIDE AND DESCRIPTION (DR4-WB1-CLOSE-LOOK.md, questions 1 and 3)')
    out(f'program calcs/dr4_wb1_look_data.py; inputs {ADIR}, {BDIR}, {PAIRS}, {NPZ}, {CAND}, {CAT}')
    out('no motion of a pair outside the close bin (sep_bin 0) is read: the close bin is selected from the manifest first')
    out()

    # ---- 1. the close bin from the manifest, before any motion
    Kall, edges = read_kept()
    close = Kall['sep_bin'] == 0
    Kc = {c: v[close] for c, v in Kall.items()}
    nkept = len(Kall['pair'])
    P = read_pairs()
    n = len(P['pair'])
    assert n == N_CLOSE and np.all(P['sbin'] == 0), 'pairs csv: not the 27,379 close pairs'
    assert len(Kc['pair']) == N_CLOSE, 'manifest: close count'
    pos = {int(p): j for j, p in enumerate(Kc['pair'])}
    kj = np.array([pos[int(p)] for p in P['pair']], dtype=np.int64)
    assert sorted(P['pair'].tolist()) == sorted(Kc['pair'].tolist()), 'pair sets differ'
    assert np.array_equal(Kc['edr3_source_id1'][kj], P['source_id1']) and \
        np.array_equal(Kc['edr3_source_id2'][kj], P['source_id2']), 'EDR3 ids differ'
    assert np.array_equal(Kc['stratum'][kj], P['stratum']), 'strata differ'
    assert np.array_equal(Kc['ruwe_max'][kj], P['q']), 'ruwe_max differs'
    sid4_1, sid4_2 = Kc['source_id1'][kj], Kc['source_id2'][kj]
    st = P['stratum']
    rows_l, c1, c2 = read_cand()
    assert np.array_equal(rows_l[P['pair']], P['catalogue_row']), 'catalogue rows differ from the list'
    rc = P['catalogue_row']                       # catalogue rows of the close pairs, csv order
    out(f'close bin: {n} pairs of {nkept} kept (manifest sep_bin 0) = the pairs of {PAIRS}: True (asserted)')
    out()

    # ---- catalogue: every column through the close rows only
    from astropy.io import fits
    D = fits.open(CAT, memmap=False)[1].data
    assert np.array_equal(np.asarray(D['source_id1'], np.int64)[rc], P['source_id1'])
    assert np.array_equal(np.asarray(D['source_id2'], np.int64)[rc], P['source_id2'])
    E = {}
    for c in ('ra', 'dec', 'parallax', 'parallax_error', 'phot_g_mean_mag', 'pmra', 'pmdec',
              'pmra_error', 'pmdec_error', 'ruwe', 'dr2_radial_velocity', 'dr2_radial_velocity_error'):
        for s in '12':
            E[c + s] = f8(D[c + s])[rc]                # close rows only, same statement
    E['sep_AU'] = f8(D['sep_AU'])[rc]
    del D

    # ---- pull B1 (close pairs only by construction; checked)
    B, Bmask = vot(os.path.join(BDIR, 'pullB.vot'))
    bstar = B['star'].astype(np.int64)
    assert set((bstar // 2).tolist()) == set(P['pair'].tolist()), 'pull B holds a pair outside the close bin'
    bidx = {int(s): j for j, s in enumerate(bstar)}
    assert len(bidx) == len(bstar), 'pull B: a star twice'
    jb1 = np.array([bidx[2*int(p)] for p in P['pair']])
    jb2 = np.array([bidx[2*int(p) + 1] for p in P['pair']])
    assert np.array_equal(B['source_id'][jb1], sid4_1) and np.array_equal(B['source_id'][jb2], sid4_2), \
        'pull B identifiers differ from the manifest'
    R4 = {}
    for c in ('pmra', 'pmdec', 'parallax', 'radial_velocity', 'radial_velocity_error'):
        R4[c + '1'], R4[c + '2'] = B[c][jb1], B[c][jb2]

    # ---- pull A: counterpart rows of the close stars (errors, ruwe, origin)
    A, Amask = vot(os.path.join(ADIR, 'pullA.vot'))
    p3 = A['astro_pipeline'] == 3
    akey = {}
    for j in np.nonzero(p3)[0]:
        k_ = (int(A['star'][j]), int(A['source_id'][j]))
        assert k_ not in akey, 'pull A: a counterpart row twice'
        akey[k_] = j
    ja1 = np.array([akey[(2*int(p), int(s))] for p, s in zip(P['pair'], sid4_1)])
    ja2 = np.array([akey[(2*int(p) + 1, int(s))] for p, s in zip(P['pair'], sid4_2)])
    for c in ('pmra_error', 'pmdec_error', 'ruwe', 'phot_g_mean_mag', 'ref_epoch', 'astrometric_params',
              'quality_flag', 'visibility_periods_used'):
        R4[c + '1'], R4[c + '2'] = f8(A[c])[ja1], f8(A[c])[ja2]
    org1, org2 = A['astrometry_origin'][ja1], A['astrometry_origin'][ja2]
    ruwemax_chk = np.maximum(R4['ruwe1'], R4['ruwe2'])
    same_ruwe = bool(np.allclose(ruwemax_chk, P['q'], rtol=0, atol=1e-6))

    # ================================================================ Q1
    out('=' * 100)
    out('QUESTION 1: IS THE DATA SIDE SOUND?')
    out('=' * 100)
    out('Where each column comes from (calcs/dr4_wb1_pull.py ADQL texts, read in the code):')
    out('  DR4 pmra, pmdec, parallax: gaiadr4.all_source_astrometry WHERE astro_pipeline = 3 (AGIS), by DR4 source_id (pull B, ADQL_BM = dr4_t3_build ADQL_B)')
    out('  DR4 radial_velocity(_error): gaiadr4.gaia_source by DR4 source_id (pull B, ADQL_BR)')
    out('  DR4 pmra_error, pmdec_error, ruwe, astrometric_params: all_source_astrometry, AGIS row of the counterpart (pull A, statement 1)')
    out('  astrometry_origin, DR4 G: gaiadr4.gaia_source (pull A, statement 2)')
    out('  EDR3: parallax, G, positions, separation, EDR3 pm and errors, dr2_radial_velocity: data/edr3_binaries.fits.gz')
    out(f'  pull B column units as delivered: pmra mas/yr, pmdec mas/yr, parallax mas, radial_velocity and its error: no unit in the file (scale checked against the catalogue below)')
    out()

    # -- nulls and sentinels
    out('NULLS AND SENTINELS (NaN, masked, |x| >= 1e19) in the kept close pairs, per column (stars 1 and 2 together):')
    enter = []
    def nb(name, a1, a2, enters):
        k_ = int(np.sum(bad(a1)) + np.sum(bad(a2)))
        out(f'  {name:42s} {k_:7d}   {"enters vt or the strata or the noise" if enters else "comparison only"}')
        if enters:
            enter.append((name, k_))
    for c in ('pmra', 'pmdec', 'parallax'):
        nb(f'DR4 {c} (pull B)', R4[c + '1'], R4[c + '2'], c != 'parallax')
    for c in ('pmra_error', 'pmdec_error', 'ruwe'):
        nb(f'DR4 {c} (pull A)', R4[c + '1'], R4[c + '2'], True)
    nb('DR4 phot_g_mean_mag (pull A)', R4['phot_g_mean_mag1'], R4['phot_g_mean_mag2'], False)
    for c in ('parallax', 'phot_g_mean_mag', 'ra', 'dec'):
        nb(f'EDR3 {c} (catalogue)', E[c + '1'], E[c + '2'], True)
    nb('EDR3 sep_AU (catalogue)', E['sep_AU'], E['sep_AU'][:0], True)
    for c in ('pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'parallax_error'):
        nb(f'EDR3 {c} (catalogue)', E[c + '1'], E[c + '2'], False)
    # radial velocities: absent is allowed by the rule; a sentinel must not enter
    rv4 = {s: R4['radial_velocity' + s] for s in '12'}
    ev4 = {s: R4['radial_velocity_error' + s] for s in '12'}
    has4 = {s: np.isfinite(rv4[s]) & np.isfinite(ev4[s]) for s in '12'}
    half4 = sum(int(np.sum(np.isfinite(rv4[s]) != np.isfinite(ev4[s]))) for s in '12')
    sent4 = sum(int(np.sum(np.abs(np.nan_to_num(rv4[s])) >= SENT) + np.sum(np.abs(np.nan_to_num(ev4[s])) >= SENT)) for s in '12')
    rvc = {s: E['dr2_radial_velocity' + s] for s in '12'}
    evc = {s: E['dr2_radial_velocity_error' + s] for s in '12'}
    fillc = sum(int(np.sum(np.abs(np.nan_to_num(rvc[s])) >= SENT)) for s in '12')
    okc = {s: ~bad(rvc[s]) & ~bad(evc[s]) for s in '12'}
    out(f'  DR4 radial velocity: stars with value and error {int(has4["1"].sum() + has4["2"].sum())}, '
        f'without {int((~has4["1"]).sum() + (~has4["2"]).sum())} (pull B nulls.txt: masked 13753); '
        f'value without error or error without value {half4}; |x| >= 1e19 {sent4}')
    out(f'  catalogue dr2_radial_velocity: 1e20 fills {fillc} (treated as none by the rule); usable {int(okc["1"].sum() + okc["2"].sum())}')
    # the radial velocity that enters each star (the rule) and its source
    rv_in, er_in, src = {}, {}, {}
    for s in '12':
        rv_in[s] = np.where(has4[s], rv4[s], np.where(okc[s], rvc[s], np.nan))
        er_in[s] = np.where(has4[s], ev4[s], np.where(okc[s], evc[s], np.nan))
        src[s] = np.where(has4[s], 'DR4', np.where(okc[s], 'catalogue', 'none'))
    rv_sent_in = sum(int(np.sum(np.abs(np.nan_to_num(rv_in[s])) >= SENT) + np.sum(np.abs(np.nan_to_num(er_in[s])) >= SENT)) for s in '12')
    out(f'  radial velocities that enter (rule: DR4 with value and error, else catalogue without fill, else none): '
        f'sentinel or fill entering {rv_sent_in}')
    for s in '12':
        out(f'    star {s}: DR4 {int(np.sum(src[s] == "DR4"))}, catalogue only {int(np.sum(src[s] == "catalogue"))}, none {int(np.sum(src[s] == "none"))}')
    nnull = sum(k_ for _, k_ in enter) + rv_sent_in + half4
    out(f'CHECK no null or sentinel in a kept close pair (values that enter vt, the strata or the noise; radial velocities by the rule): '
        f'{nnull} found -> {"PASS" if nnull == 0 else "FAIL"}')
    out()

    # -- counts against the reconcile records
    RB = parse_reconcile(os.path.join(BDIR, 'reconcile.txt'))
    with io.open(os.path.join(ADIR, 'reconcile.txt'), encoding='utf-8') as f:
        ra_txt = f.read()
    m_ = re.search(r'per bin 0\.2-2 (\d+), 2-6 (\d+), 6-20 (\d+), 20-50 (\d+)', ra_txt)
    a_close = int(m_.group(1))
    a_kept = int(re.search(r'kept pairs \(PREREG-DR4-WB1.md, Section 2\): (\d+)', ra_txt).group(1))
    zz = np.load(NPZ)
    cnt = zz['counts']
    prs = zz['pairs']
    meta = json.loads(str(zz['meta']))
    rb_complete = 'COMPLETE' in RB.get('_lines', [])
    zero_keys = [k_ for k_ in RB if k_ != '_lines' and any(w in k_ for w in ('unknown', 'twice', 'differ', 'missing', 'pairs_missing', 'set aside'))]
    zero_ok = all(RB[k_] == 0 for k_ in zero_keys)
    mstr = re.search(r'stars (\d+), pairs (\d+)', '\n'.join(RB.get('_lines', [])))
    ms_ok = mstr is not None and int(mstr.group(1)) == 0 and int(mstr.group(2)) == 0
    per_st_csv = [int(np.sum(st == k_)) for k_ in range(4)]
    per_st_npz = [int(cnt[k_, 0].sum()) for k_ in range(4)]
    npz_other_bins = int(cnt[:, 1:].sum())
    prs_eq = bool(np.array_equal(prs, np.column_stack([P['stratum'], P['sbin'], P['iv'], P['ig']])))
    rvc_meta = meta.get('rv_counts', {})
    rvc_mine = {}
    for s in '12':
        rvc_mine[f'star {s}: DR4'] = int(np.sum(src[s] == 'DR4'))
        rvc_mine[f'star {s}: catalogue only'] = int(np.sum(src[s] == 'catalogue'))
        rvc_mine[f'star {s}: none'] = int(np.sum(src[s] == 'none'))
    rv_eq = rvc_meta == rvc_mine
    with_rv4 = int(has4['1'].sum() + has4['2'].sum())
    items = [
        ('reconcile B1: kept pairs of the bins of B1', RB.get('kept pairs of the bins of B1 (manifest kept_pairs.csv)'), n),
        ('reconcile B1: motions uploaded', RB.get('motions uploaded'), 2*n),
        ('reconcile B1: motions returned = pull B rows', RB.get('motions returned'), len(bstar)),
        ('reconcile B1: radial velocities returned = pull B rows', RB.get('radial velocities returned'), len(bstar)),
        ('reconcile A: kept pairs 0.2-2 kAU', a_close, n),
        ('reconcile A: kept pairs all bins = manifest rows', a_kept, nkept),
        ('pull B nulls.txt: radial_velocity masked', 13753, Bmask.get('radial_velocity')),
        ('stars with a DR4 radial velocity = 2n - masked', 2*n - 13753, with_rv4),
        ('npz counts, bin 0, all strata', n, int(cnt[:, 0].sum())),
        ('npz counts, bins 1-3 (B1 only fills bin 0)', 0, npz_other_bins),
        ('npz meta n_pairs', meta.get('n_pairs'), n),
    ]
    out('COUNTS AGAINST THE RECONCILE RECORDS AND THE DATA FILES (record, here):')
    cnt_ok = True
    for name, a_, b_ in items:
        e_ = a_ == b_
        cnt_ok &= bool(e_)
        out(f'  {name:58s} {str(a_):>8s} {str(b_):>8s}  {"equal" if e_ else "DIFFER"}')
    out(f'  reconcile B1: every unknown / twice / differ / missing / set-aside count is 0: {zero_ok} ({len(zero_keys)} lines); '
        f'"missing (pmra or pmdec null or 1e20)" stars 0 pairs 0: {ms_ok}; last line COMPLETE: {rb_complete}')
    out(f'  per stratum, pairs csv {per_st_csv}, npz counts bin 0 {per_st_npz}: {"equal" if per_st_csv == per_st_npz else "DIFFER"}')
    out(f'  npz pairs array equal to the csv (stratum, sbin, iv, ig): {prs_eq}')
    out(f'  radial-velocity sources, npz meta {rvc_meta}')
    out(f'  radial-velocity sources, here     {rvc_mine}: {"equal" if rv_eq else "DIFFER"}')
    out(f'  manifest ruwe_max = max of the pull A counterpart ruwe of the two stars (1e-6): {same_ruwe}')
    cnt_ok = cnt_ok and zero_ok and ms_ok and rb_complete and per_st_csv == per_st_npz and prs_eq and rv_eq and same_ruwe
    out(f'CHECK counts equal to the reconcile record (and to the data files): -> {"PASS" if cnt_ok else "FAIL"}')
    out()

    # -- solution types
    out('SOLUTION TYPE OF THE CLOSE STARS (pull A counterpart rows; DR4 motions always from the AGIS row, astro_pipeline 3):')
    allorg = np.concatenate([org1, org2])
    for o_ in sorted(set(allorg.tolist())):
        out(f'  astrometry_origin in gaia_source {o_:28s} stars {int(np.sum(allorg == o_)):6d}')
    ap = np.concatenate([R4['astrometric_params1'], R4['astrometric_params2']])
    for v_ in sorted(set(ap.tolist())):
        out(f'  astrometric_params of the AGIS row {int(v_):4d}  stars {int(np.sum(ap == v_)):6d}')
    rep = np.concatenate([R4['ref_epoch1'], R4['ref_epoch2']])
    out(f'  ref_epoch of the AGIS rows: {sorted(set(np.round(rep, 4).tolist()))}')
    nss = (org1 != 'all_source_astrometry') | (org2 != 'all_source_astrometry')
    out('  (gaia_source of DR4 carries no AGIS proper motion for stars whose astrometry comes from an NSS solution; the pull takes')
    out('   the AGIS row from all_source_astrometry for every star, so those stars have a single-star AGIS motion here)')
    out()

    # ---- the velocity, recomputed
    out('THE SCALED VELOCITY vt, RECOMPUTED (written anew from the registration rule, compared with the csv):')
    out('  plx = (EDR3 plx1 + plx2)/2; M_G = G_EDR3 + 5 log10(max(plx_i, 1e-6)) - 10; M = interp(M_G, mass table) per star, summed')
    out('  s = sep_AU/1e3 [kAU]; rv per star by the rule, pair rv = weighted mean, weight 1/max(err, 0.5)^2 (0 if none)')
    out('  theta = sep_AU / (2.06265e8/plx); perspective term pmcor = rv * theta * plx / 4.74047 [mas/yr] along the unit vector 1->2')
    out('  dmu = DR4 pm(2) - pm(1) - turn of the east/north triad (symmetric) + pmcor * u   [per axis, mas/yr]')
    out('  vt = 4.74047/plx * |dmu| / (0.9417 sqrt(M/s));  gam = angle between dmu and the separation, folded to 0-90 deg')
    plx = 0.5*(E['parallax1'] + E['parallax2'])
    mg = {s: E['phot_g_mean_mag' + s] + 5*np.log10(np.maximum(E['parallax' + s], 1e-6)) - 10 for s in '12'}
    Mt = np.interp(mg['1'], LDR.MG_T, LDR.MS_T) + np.interp(mg['2'], LDR.MG_T, LDR.MS_T)
    s_k = E['sep_AU']/1e3
    w = {s: np.where(np.isfinite(rv_in[s]), 1.0/np.maximum(np.nan_to_num(er_in[s], nan=1.0), 0.5)**2, 0.0) for s in '12'}
    rvp = (np.nan_to_num(rv_in['1'])*w['1'] + np.nan_to_num(rv_in['2'])*w['2'])/np.maximum(w['1'] + w['2'], 1e-12)
    decm = np.deg2rad(0.5*(E['dec1'] + E['dec2']))
    sx = (((E['ra2'] - E['ra1'] + 180.0) % 360.0) - 180.0)*np.cos(decm)
    sy = E['dec2'] - E['dec1']
    sn = np.maximum(np.hypot(sx, sy), 1e-12)
    ux, uy = sx/sn, sy/sn
    th = E['sep_AU']/(2.06265e8/plx)
    pmcor = rvp*th*plx/K

    def velo(a1, d1, a2, d2):
        tx, ty = turn(E['ra1'], E['dec1'], E['ra2'], E['dec2'], a1, d1, a2, d2)
        vx = a2 - a1 - tx + pmcor*ux
        vy = d2 - d1 - ty + pmcor*uy
        vn = VN0*np.sqrt(Mt/s_k)
        vt_ = K/plx*np.hypot(vx, vy)/vn
        cg = np.abs(sx*vx + sy*vy)/np.maximum(np.hypot(sx, sy)*np.hypot(vx, vy), 1e-12)
        return vt_, np.degrees(np.arccos(np.clip(cg, 0, 1))), vx, vy, tx, ty
    vt, gam, vx4, vy4, tx4, ty4 = velo(R4['pmra1'], R4['pmdec1'], R4['pmra2'], R4['pmdec2'])
    vN = VN0*np.sqrt(Mt/s_k)
    dvt = np.abs(vt - P['vt'])
    rel = dvt/np.maximum(np.abs(P['vt']), 1e-300)
    x = np.clip(vt, 0.021, 5.9)
    iv = np.searchsorted(LDR.VE, x, side='right') - 1
    iv[x == LDR.VE[-1]] = LDR.NV - 1
    ig = np.searchsorted(LDR.GE, gam, side='right') - 1
    ig[gam == LDR.GE[-1]] = LDR.NG - 1
    out(f'  largest |vt(here) - vt(csv)| {dvt.max():.3e}; largest relative {rel.max():.3e}; pairs differing by more than 1e-9 relative: {int(np.sum(rel > 1e-9))}')
    out(f'  largest |gam(here) - gam(csv)| {np.abs(gam - P["gam"]).max():.3e} deg; speed cells equal {int(np.sum(iv == P["iv"]))} of {n}; angle cells equal {int(np.sum(ig == P["ig"]))} of {n}')
    out(f'  size of the terms (median |.| over the close pairs): turn {np.median(np.hypot(tx4, ty4)):.2e} mas/yr, perspective {np.median(np.abs(pmcor)):.2e} mas/yr, '
        f'|dmu| {np.median(np.hypot(vx4, vy4)):.3f} mas/yr')
    out(f'CHECK vt recomputed equals the csv (relative 1e-9) for all {n} close pairs: -> {"PASS" if rel.max() <= 1e-9 and np.all(iv == P["iv"]) and np.all(ig == P["ig"]) else "FAIL"}  (not a line of the plan; a check of the code)')
    out()

    # ---- DR4 against EDR3, star level
    out('DR4 AGAINST EDR3 FOR THE SAME STARS (close pairs; per star, both stars pooled):')
    pl4 = np.concatenate([R4['parallax1'], R4['parallax2']])
    pl3 = np.concatenate([E['parallax1'], E['parallax2']])
    epl3 = np.concatenate([E['parallax_error1'], E['parallax_error2']])
    zpl = (pl4 - pl3)/epl3
    out(f'  parallax DR4-EDR3: median {np.median(pl4 - pl3):+.4f} mas (not used: vt takes the EDR3 pair parallax)')
    out(f'  parallax DR4/EDR3: median {np.median(pl4/pl3):.5f} (16-84%: {q(pl4/pl3, 16):.4f}-{q(pl4/pl3, 84):.4f}); '
        f'(DR4-EDR3)/EDR3 error: median {np.median(zpl):+.3f}, median |.| {np.median(np.abs(zpl)):.3f}')
    stn = np.concatenate([st, st])
    Gs = np.concatenate([E['phot_g_mean_mag1'], E['phot_g_mean_mag2']])
    for c in ('pmra', 'pmdec'):
        p4 = np.concatenate([R4[c + '1'], R4[c + '2']])
        p3 = np.concatenate([E[c + '1'], E[c + '2']])
        e4 = np.concatenate([R4[c + '_error1'], R4[c + '_error2']])
        e3 = np.concatenate([E[c + '_error1'], E[c + '_error2']])
        z_ = (p4 - p3)/e3
        out(f'  {c}: DR4-EDR3 median {np.median(p4 - p3):+.4f} mas/yr; (DR4-EDR3)/EDR3 error median {np.median(z_):+.3f}, median |.| {np.median(np.abs(z_)):.3f}; '
            f'error ratio DR4/EDR3 median {np.median(e4/e3):.3f} (16-84%: {q(e4/e3, 16):.3f}-{q(e4/e3, 84):.3f})')
        out(f'    per stratum, median |DR4-EDR3|/EDR3 error: ' + ', '.join(
            f'S{k_} {np.median(np.abs(z_[stn == k_])):.3f}' for k_ in range(4))
            + '; error ratio: ' + ', '.join(f'S{k_} {np.median((e4/e3)[stn == k_]):.3f}' for k_ in range(4)))
        out(f'    per EDR3 G (<13, 13-15, 15-17, >=17), error ratio DR4/EDR3: ' + ', '.join(
            f'{np.median((e4/e3)[m]):.3f} (N {int(m.sum())})' for m in (Gs < 13, (Gs >= 13) & (Gs < 15), (Gs >= 15) & (Gs < 17), Gs >= 17)))
    rv4a = np.concatenate([rv4['1'], rv4['2']])
    rvca = np.concatenate([rvc['1'], rvc['2']])
    mrv = np.isfinite(rv4a) & ~bad(rvca)
    out(f'  radial velocity, stars with both DR4 and catalogue (DR2) values: {int(mrv.sum())}; DR4 minus DR2 median {np.median(rv4a[mrv] - rvca[mrv]):+.3f} km/s, '
        f'slope of DR4 on DR2 (least squares) {np.polyfit(rvca[mrv], rv4a[mrv], 1)[0]:.4f}  (scale check of the unitless column)')
    out()

    # ---- the plan's line: relative proper motion DR4 against EDR3
    out('RELATIVE PROPER MOTION OF EACH PAIR, DR4 AGAINST EDR3 (raw differences pm2-pm1, no turn or perspective term, which cancel to first order):')
    out('  z = (DR4 rel - EDR3 rel) / sqrt(EDR3 err1^2 + err2^2); zc = the same over sqrt(EDR3^2 + DR4^2 errors of both stars)')
    out('  stratum      N   ruwe range           median|z| ra   median|z| dec   median|zc| ra  median|zc| dec  share |zc|>5 ra  dec')
    lineQ = {}
    zc_all = {}
    for k_ in range(4):
        m = st == k_
        row = []
        for c in ('pmra', 'pmdec'):
            d4 = (R4[c + '2'] - R4[c + '1'])[m]
            d3 = (E[c + '2'] - E[c + '1'])[m]
            e3 = np.hypot(E[c + '_error1'], E[c + '_error2'])[m]
            e4 = np.hypot(R4[c + '_error1'], R4[c + '_error2'])[m]
            z_ = (d4 - d3)/e3
            zc = (d4 - d3)/np.hypot(e3, e4)
            zc_all[(k_, c)] = zc
            row.append((np.median(np.abs(z_)), np.median(np.abs(zc)), share(np.abs(zc) > 5)))
        lineQ[k_] = (row[0][0], row[1][0])
        out(f'  S{k_}    {int(m.sum()):6d}   {P["q"][m].min():.4f}-{P["q"][m].max():.4f}     {row[0][0]:10.3f}   {row[1][0]:12.3f}   '
            f'{row[0][1]:12.3f}  {row[1][1]:12.3f}      {row[0][2]:.4f}  {row[1][2]:.4f}')
    out('  (for honest errors a Gaussian gives median |z| = 0.674 x sqrt(1 + (DR4/EDR3 error)^2) and median |zc| = 0.674)')
    ok0 = all(0.4 <= v_ <= 1.5 for v_ in lineQ[0])
    out(f'CHECK stratum 0, median |DR4 - EDR3 relative pm| / EDR3 error of the difference in [0.4, 1.5] per axis: '
        f'ra {lineQ[0][0]:.3f}, dec {lineQ[0][1]:.3f} -> {"PASS" if ok0 else "FAIL"}')
    out()

    # ---- formal velocity errors against the forecast
    ex = np.hypot(R4['pmra_error1'], R4['pmra_error2'])
    ey = np.hypot(R4['pmdec_error1'], R4['pmdec_error2'])
    sig = K/plx*np.sqrt(0.5*(ex**2 + ey**2))          # km/s per axis (the sig_c rule, DR4 errors, EDR3 parallax)
    sigvt = sig/vN
    fc = None
    with io.open(NOISE, encoding='utf-8') as f:
        for ln in f:
            mm = re.match(r'^\s*Q1\s+0\.2-2 kAU\s.*\|\s*(\d+)\s+([0-9.]+)\s+([0-9.]+)', ln)
            if mm:
                fc = float(mm.group(2))
                break
    out(f'FORMAL VELOCITY ERROR PER AXIS (km/s) = 4.74047/plx * sqrt((e_ra^2 + e_dec^2)/2), e = DR4 errors of both stars in quadrature; '
        f'forecast for the close bin of the candidates (data/dr4_wb1_noise_check.txt): {fc}')
    for k_ in range(4):
        m = st == k_
        out(f'  S{k_}: median {np.median(sig[m]):.5f} (16-84%: {q(sig[m], 16):.5f}-{q(sig[m], 84):.5f}); real/forecast {np.median(sig[m])/fc:.3f}; '
            f'in units of the Newtonian scale median {np.median(sigvt[m]):.4f}')
    out(f'  all close pairs: median {np.median(sig):.5f}; real/forecast {np.median(sig)/fc:.3f}')
    out()

    # ================================================================ Q3
    out('=' * 100)
    out('QUESTION 3: WHAT KIND OF EXCESS IS IT IN THE THIRD STRATUM (S2)?')
    out('=' * 100)
    vtc = P['vt']
    out('SHARE OF CLOSE PAIRS PER SPEED CELL (percent; cells of the tables, vt clipped to 0.021-5.9), per stratum:')
    out('  cell  vt from   vt to   ' + '  '.join(f'   S{k_}' for k_ in range(4)))
    for c in range(LDR.NV):
        out(f'  {c:4d}  {LDR.VE[c]:7.4f}  {LDR.VE[c + 1]:7.4f} ' + '  '.join(
            f'{100*share(P["iv"][st == k_] == c):6.2f}' for k_ in range(4)))
    out()
    thr = (0.1, 0.2, 1.0, 1.5, 2.0, 3.0, 5.0)
    out('SHARES BELOW AND BEYOND MULTIPLES OF THE NEWTONIAN SCALE (vt unclipped):')
    out('  stratum      N  ' + '  '.join(f'{"vt<" + str(t) if t < 1 else "vt>" + str(t):>8s}' for t in thr))
    for k_ in list(range(4)) + ['01']:
        m = (st <= 1) if k_ == '01' else (st == k_)
        out(f'  {("S" + str(k_)):7s} {int(m.sum()):6d}  ' + '  '.join(
            f'{share(vtc[m] < t) if t < 1 else share(vtc[m] > t):8.4f}' for t in thr))
    out()

    out('BEYOND THE BOUND, IN UNITS OF THE PAIR\'S OWN FORMAL ERROR: t = (vt - 1.5) * v_N / sigma (sigma per axis, km/s)')
    out('  a broadening by a factor f of the formal errors puts excess pairs at t of order f (grid top f = 16.5: t up to ~50);')
    out('  a tail of real large velocities (unseen companions) puts them at t of hundreds')
    tt = (vtc - 1.5)*vN/sig
    tl = (3, 10, 30, 100, 300, 1000)
    out('  stratum      N  ' + '  '.join(f'{"t>" + str(t):>8s}' for t in tl) + '   median v_obs of vt>1.5 pairs (km/s)')
    for k_ in list(range(4)) + ['01']:
        m = (st <= 1) if k_ == '01' else (st == k_)
        mm = m & (vtc > 1.5)
        out(f'  {("S" + str(k_)):7s} {int(m.sum()):6d}  ' + '  '.join(f'{share(tt[m] > t):8.4f}' for t in tl)
            + f'   {np.median((vtc*vN)[mm]) if mm.any() else float("nan"):.3f}')
    m2, m01 = st == 2, st <= 1
    out('  excess of S2 over S0+S1 (share difference): ' + ', '.join(f't>{t}: {share(tt[m2] > t) - share(tt[m01] > t):+.4f}' for t in tl))
    out('  excess of S2 over S0+S1 in vt: ' + ', '.join(f'vt>{t}: {share(vtc[m2] > t) - share(vtc[m01] > t):+.4f}' for t in (1.5, 2.0, 3.0, 5.0))
        + ', ' + ', '.join(f'vt<{t}: {share(vtc[m2] < t) - share(vtc[m01] < t):+.4f}' for t in (0.1, 0.2)))
    out()

    out('THE SAME VELOCITY FROM THE EDR3 PROPER MOTIONS (same formula, same parallax, masses and radial velocities; close pairs only):')
    vt3 = velo(E['pmra1'], E['pmdec1'], E['pmra2'], E['pmdec2'])[0]
    ex3 = np.hypot(E['pmra_error1'], E['pmra_error2'])
    ey3 = np.hypot(E['pmdec_error1'], E['pmdec_error2'])
    sig3 = K/plx*np.sqrt(0.5*(ex3**2 + ey3**2))
    tt3 = (vt3 - 1.5)*vN/sig3
    out('  stratum  ' + '  '.join(f'{"vt>" + str(t):>8s}' for t in (1.5, 2.0, 3.0, 5.0)) + '  ' + '  '.join(f'{"t3>" + str(t):>8s}' for t in (30, 100, 300))
        + '   median EDR3 sigma (km/s)')
    for k_ in list(range(4)) + ['01']:
        m = (st <= 1) if k_ == '01' else (st == k_)
        out(f'  {("S" + str(k_)):7s}  ' + '  '.join(f'{share(vt3[m] > t):8.4f}' for t in (1.5, 2.0, 3.0, 5.0)) + '  '
            + '  '.join(f'{share(tt3[m] > t):8.4f}' for t in (30, 100, 300)) + f'   {np.median(sig3[m]):.5f}')
    out(f'  pairs with vt > 1.5 in DR4 that also have vt > 1.5 in EDR3, per stratum: ' + ', '.join(
        f'S{k_} {int(np.sum((st == k_) & (vtc > 1.5) & (vt3 > 1.5)))}/{int(np.sum((st == k_) & (vtc > 1.5)))}' for k_ in range(4)))
    out(f'  the same for vt > 3: ' + ', '.join(
        f'S{k_} {int(np.sum((st == k_) & (vtc > 3) & (vt3 > 3)))}/{int(np.sum((st == k_) & (vtc > 3)))}' for k_ in range(4)))
    out()

    out('SPLITS INSIDE EACH STRATUM (N, share vt>1.5, share vt>3, share t>100):')
    dist = 1000.0/plx
    Gf = np.maximum(E['phot_g_mean_mag1'], E['phot_g_mean_mag2'])
    splits = [('ruwe_max, below / above the stratum median', None),
              ('distance (pc) below / above the close-bin median', (dist, float(np.median(dist)))),
              ('G of the fainter star (EDR3) below / above the close-bin median', (Gf, float(np.median(Gf)))),
              ('separation 0.2-0.6 / 0.6-2 kAU', (s_k, 0.6)),
              ('formal velocity error (km/s) below / above the close-bin median', (sig, float(np.median(sig)))),
              ('formal error in units of v_N below / above the close-bin median', (sigvt, float(np.median(sigvt))))]
    for name, spec in splits:
        if spec is None:
            out(f'  {name}')
        else:
            out(f'  {name} (cut {spec[1]:.5g})')
        for k_ in range(4):
            m = st == k_
            if spec is None:
                a_, cut = P['q'], float(np.median(P['q'][m]))
            else:
                a_, cut = spec
            parts = []
            for lo in (True, False):
                mm = m & ((a_ <= cut) if lo else (a_ > cut))
                parts.append(f'{int(mm.sum()):5d} {share(vtc[mm] > 1.5):.4f} {share(vtc[mm] > 3):.4f} {share(tt[mm] > 100):.4f}')
            out(f'    S{k_}' + (f' (median {cut:.4f})' if spec is None else '') + ': low ' + parts[0] + ' | high ' + parts[1])
    out()

    out('SOLUTION TYPE AND THE EXCESS (pairs with a star whose DR4 gaia_source astrometry is not all_source_astrometry, i.e. an NSS solution):')
    for k_ in range(4):
        m = st == k_
        a1, a2 = m & nss, m & ~nss
        out(f'  S{k_}: NSS-flagged pairs {int(a1.sum())} ({share(nss[m]):.4f} of the stratum), vt>1.5 {share(vtc[a1] > 1.5):.4f}, vt>3 {share(vtc[a1] > 3):.4f} | '
            f'others {int(a2.sum())}, vt>1.5 {share(vtc[a2] > 1.5):.4f}, vt>3 {share(vtc[a2] > 3):.4f}')
    m = m2 & ~nss
    out(f'  S2 without NSS-flagged pairs against S0+S1 without them: vt>1.5 {share(vtc[m] > 1.5):.4f} vs {share(vtc[m01 & ~nss] > 1.5):.4f}; '
        f'vt>3 {share(vtc[m] > 3):.4f} vs {share(vtc[m01 & ~nss] > 3):.4f}')
    out()

    out('RUWE: THE STRATA EDGES OF THIS LIST AND OF THE DEVELOPMENT PAIRS')
    out(f'  this list (manifest of pull A, larger DR4 ruwe, 38,727 kept pairs): {", ".join(f"{e_:.4f}" for e_ in edges)}')
    cpe = np.percentile(P['q'], [25, 50, 75])
    out(f'  the close pairs alone (larger DR4 ruwe, 25/50/75%): {", ".join(f"{e_:.4f}" for e_ in cpe)}')
    dev = None
    with io.open(DEVQ, encoding='utf-8') as f:
        for ln in f:
            mm = re.search(r'DR4 statistic \(edges \[([0-9.]+), ([0-9.]+), ([0-9.]+)\]\)', ln)
            if mm:
                dev = [float(mm.group(i)) for i in (1, 2, 3)]
                break
    out(f'  development pairs (14,070, larger DR4 ruwe; as printed in {DEVQ}, not recomputed here): {dev}')
    out(f'  share of the close pairs of S2 with ruwe_max above 1.25: {share(P["q"][m2] > 1.25):.4f} ({int(np.sum(P["q"][m2] > 1.25))} of {int(m2.sum())})')
    for lo, hi in ((edges[1], 1.127), (1.127, 1.25), (1.25, edges[2])):
        mm = m2 & (P['q'] > lo) & (P['q'] <= hi)
        out(f'  S2 with ruwe_max in ({lo:.4f}, {hi:.4f}]: N {int(mm.sum()):5d}, vt>1.5 {share(vtc[mm] > 1.5):.4f}, vt>3 {share(vtc[mm] > 3):.4f}, t>100 {share(tt[mm] > 100):.4f}, '
            f'median |zc| ra {np.median(np.abs(((R4["pmra2"] - R4["pmra1"]) - (E["pmra2"] - E["pmra1"]))[mm] / np.hypot(np.hypot(E["pmra_error1"], E["pmra_error2"]), np.hypot(R4["pmra_error1"], R4["pmra_error2"]))[mm])):.3f}')
    out()
    with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(L) + '\n')


if __name__ == '__main__':
    main()
