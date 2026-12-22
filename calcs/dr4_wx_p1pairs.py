"""WX looks after WB5: Paper 1's pairs in the keys of the WX loader
(open read, step X, part XP; private spec SPEC_E3; read-only on every input).

load_pairs_p1() returns the dict of calcs/dr4_wx_common.load_pairs() (same
keys, dtypes and conventions where the inputs exist; exceptions below) for
the 14,070 pairs of papers/paper1_wide_binaries.md that the DR4 build of
2026-12-08 keeps (14,071 frozen pairs of data/dr4_t0_ids.csv, one lost:
no candidate), ordered by `pair` = row of data/dr4_t0_ids.csv (0..14070,
the lost row absent). Built ONLY from files on disk, no archive query:
  - data/edr3_binaries.fits.gz at the frozen rows (EDR3 positions, proper
    motions, errors, correlations, parallaxes, G, DR2 radial velocities,
    ruwe, sep_AU, R_chance_align), cached once in data/dr4_wx_p1_cols.npz
    (with the SHA-256 of the catalogue and of data/dr4_t0_ids.csv inside);
  - data/dr4_t3_pull/pullA.vot (DR4 all_source_astrometry, astro_pipeline 3:
    pmra_error, pmdec_error, pmra_pmdec_corr, ruwe, ref_epoch; joined
    gaia_source: phot_g_mean_mag, astrometry_origin), the counterpart of
    each star picked by calcs/dr4_t3_build.py match() with rule 'src' (the
    rule of the descriptive read of 2026-12-08);
  - data/dr4_t3_pull/pullB.vot (DR4 pmra, pmdec, parallax of the
    counterparts, by (star, DR4 source_id));
  - data/dr4_t3_pull/pullC.vot (third pull, 2026-12-11, gaia_source by DR4
    source_id): ONLY for the side keys has_rv4, pmcor_rv4 (DR4 radial
    velocities), never for vt.
Archive job ids and creation times of these pulls: data/dr4_t3_jobs.json
(entries pullA1_part_3000_000..009, pullA2_part_3000_000..009, pullB_part_
3000_000..009, the stacked records 'pullA' and 'pullB', pullC_part_3000_
000..009).

Conventions (as the descriptive read of 2026-12-10, calcs/dr4_t3_rot_ratio.py
source dr4, read them through dr4_t3_loader.t3_load('dr4', 'table') with
T3_MATCH=src, T3_VEL=pull, T3_PULLDIR=data/dr4_t3_pull, T3_ROT=1):
  vt, gam   DR4 scaled velocity and folded angle, axis turn removed
            (T3_ROT on); pair parallax = mean EDR3 parallax; masses from
            EDR3 G and EDR3 parallaxes; perspective term with the
            CATALOGUE's (DR2) radial velocities (rule 'catalogue'). This
            differs from WB5 (load_pairs), whose perspective term takes the
            DR4 radial velocity where there is one (rule 'dr4'); the DR4
            variant is given beside it: has_rv4, pmcor_rv4 (pull C), and
            vt_rv4, gam_rv4 (the same block with those velocities).
  vt_e, gam_e   the same with the EDR3 proper motions of the catalogue.
  stratum   0..3 = quartiles 1..4 of calcs/dr4_t3_rot_ratio.py: quality
            statistic = pair maximum of the DR4 (all_source_astrometry)
            ruwe, edges = 25/50/75 percentiles over the 14,070 kept pairs
            (dr4_t3_loader.t3_strata). NOT the stratum of WB5: main_mask()
            of calcs/dr4_wx_read.py with its default strata=(0, 1) selects
            quartiles 1 and 2 here.
  sbin      0..3 for 0.2-2, 2-6, 6-20, 20-50 kAU (s_kau exact; the frozen
            cut is 200 < sep_AU < 50000, so every pair has a bin).
  pmcor     as the old loader (catalogue radial velocities, weighted mean
            of the two stars).
  has_rv    a REAL catalogue radial velocity in either star (the 1e20 fill
            of the catalogue counts as none, as in WB5's rv_view). The old
            loader's own flag (np.isfinite) is True for every pair because
            of the fill; its pmcor is ~0 (< 1e-6 mas/yr, checked) for the
            pairs without one, so its vt is unaffected.
  flag_comp astrometry_origin of the counterpart starts with 'nss_' (from
            the gaia_source join of pull A; present for every kept star).
  flag_env  astrometry_origin == 'gaia_source_environment'.
All other keys follow calcs/dr4_wx_common.py load_pairs(). Neutral
placeholders: none for the kinematics; `catalogue_row` is the row of
data/edr3_binaries.fits.gz (as in WB5).

Usage:  py -X utf8 calcs/dr4_wx_p1pairs.py check
  -> data/dr4_wx_p1pairs_check.txt (identity gates 1-6, pass marks fixed in
  the spec before the run). The check reads the full catalogue once more
  and runs the old loader (no network).
"""
import datetime
import io
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import dr4_t3_loader as LDR                                    # noqa: E402
import dr4_t3_build as BLD                                     # noqa: E402
import dr4_wx_common as C                                      # noqa: E402

PULLDIR = 'data/dr4_t3_pull'
IDS = 'data/dr4_t0_ids.csv'
CATALOGUE = 'data/edr3_binaries.fits.gz'
CACHE = 'data/dr4_wx_p1_cols.npz'
CHECK_OUT = 'data/dr4_wx_p1pairs_check.txt'
N_FROZEN = 14071
N_KEPT = 14070
SB_EDGES = np.array([2.0, 6.0, 20.0])
INFO = {}


def P(rel):
    return os.path.join(ROOT, rel)


def _quiet(*a, **k):
    pass


def catalogue_columns():
    """the EDR3 columns (C.EDR3_COLS) at the 14,071 frozen rows, from the
    cache if the ids file matches, else from the catalogue (slow, once)"""
    isha = C.sha256_file(P(IDS))
    cp = P(CACHE)
    if os.path.exists(cp):
        z = np.load(cp, allow_pickle=False)
        if str(z['ids_sha256']) == isha and all(c in z.files for c in C.EDR3_COLS):
            out = {c: z[c] for c in C.EDR3_COLS}
            out['catalogue_row'] = z['catalogue_row']
            out['catalogue_sha256'] = str(z['catalogue_sha256'])
            return out
        raise SystemExit(f'STOP: {CACHE} exists but does not match {IDS}; move it aside by hand')
    from astropy.io import fits
    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        d = fits.open(P(CATALOGUE), memmap=False)[1].data
        okf = BLD.frozen(d)            # raises unless == data/dr4_t0_ids.csv
    finally:
        os.chdir(cwd)
    rows = np.nonzero(okf)[0]
    out = {}
    for c in C.EDR3_COLS:
        a = np.asarray(d[c][rows])
        out[c] = a.astype(a.dtype.newbyteorder('='))
    csha = C.sha256_file(P(CATALOGUE))
    np.savez(cp, ids_sha256=np.array(isha), catalogue_sha256=np.array(csha),
             catalogue_row=rows, **out)
    out['catalogue_row'] = rows
    out['catalogue_sha256'] = csha
    return out


def _match(E):
    """counterparts as dr4_t3_build.build() picks them (rule 'src'):
    returns pull A, pull B, the kept mask over the frozen pairs, and the
    pull A / pull B rows of star 1 and star 2 of the kept pairs"""
    pulls = BLD.read_pulls(P(PULLDIR))
    A, B = pulls['A'], pulls['B']
    # upload table: as BLD.upload_table (per star, EDR3 position moved by
    # T_EPOCH_SHIFT); recomputed from the cached columns
    n = len(E['catalogue_row'])

    def per_star(name):
        o = np.empty(2*n, dtype=np.float64)
        o[0::2] = np.asarray(E[name + '1'], dtype=np.float64)
        o[1::2] = np.asarray(E[name + '2'], dtype=np.float64)
        return o
    ra, dec = per_star('ra'), per_star('dec')
    pmra, pmdec = per_star('pmra'), per_star('pmdec')
    up = dict(star=np.arange(2*n, dtype=np.int64),
              ra_t=ra + pmra*BLD.T_EPOCH_SHIFT/(3.6e6*np.cos(np.deg2rad(dec))),
              dec_t=dec + pmdec*BLD.T_EPOCH_SHIFT/3.6e6,
              g_edr3=per_star('phot_g_mean_mag'))
    M = BLD.match(up, A, out=_quiet, rule='src')
    cp, rs = M['cp'], M['reason']
    sm = rs == ''
    pmatch = sm[0::2] & sm[1::2]
    c1 = np.where(pmatch, cp[0::2], 0)
    c2 = np.where(pmatch, cp[1::2], 0)
    q1 = BLD._f64(A['ruwe'])[c1]
    q2 = BLD._f64(A['ruwe'])[c2]
    qnull = pmatch & (np.isnan(q1) | np.isnan(q2))
    if qnull.sum() > BLD.NULLQ_SWITCH*pmatch.sum():
        raise AssertionError('FAIL null ruwe beyond the switch: the build would use gof')
    kept = pmatch & ~qnull
    kk = np.nonzero(kept)[0]
    jA = {'1': cp[2*kk], '2': cp[2*kk + 1]}
    key = {(int(s), int(i)): j for j, (s, i) in enumerate(zip(B['star'], B['source_id']))}
    sid = np.asarray(A['source_id'], dtype=np.int64)
    jB = {c: np.array([key[(int(2*p + (0 if c == '1' else 1)), int(sid[jA[c][t]]))]
                       for t, p in enumerate(kk)], dtype=np.int64) for c in '12'}
    return A, B, kept, jA, jB


def load_pairs_p1(verbose=False, checks=None):
    """the per-pair dict (module docstring); identity checks raise
    AssertionError; `checks` (a list) collects PASS lines"""
    chk = checks if checks is not None else []

    def ok(cond, line):
        if not cond:
            raise AssertionError('FAIL ' + line)
        chk.append('PASS ' + line)
        if verbose:
            print('PASS ' + line, flush=True)

    E = catalogue_columns()
    ids = np.loadtxt(P(IDS), delimiter=',', skiprows=1, usecols=(1, 2), dtype=np.int64)
    ok(len(ids) == N_FROZEN and np.array_equal(E['source_id1'].astype(np.int64), ids[:, 0])
       and np.array_equal(E['source_id2'].astype(np.int64), ids[:, 1]),
       f'cached frozen rows: source ids == {IDS} ({N_FROZEN} pairs, same order)')
    A, B, kept, jA, jB = _match(E)
    p = np.nonzero(kept)[0]
    n = len(p)
    ok(n == N_KEPT, f'kept pairs {n} == {N_KEPT} (rule src)')
    pipe = np.concatenate([np.asarray(A['astro_pipeline'])[jA[c]] for c in '12'])
    ok(np.all(pipe == 3), 'pull A rows of the kept stars: astro_pipeline == 3')
    ep = np.concatenate([np.asarray(A['ref_epoch'], dtype=np.float64)[jA[c]] for c in '12'])
    ok(np.all(ep == BLD.REF_EPOCH), f'pull A ref_epoch == {BLD.REF_EPOCH} for the kept stars')
    cols = {c: E[c][p] for c in C.EDR3_COLS}
    view = C._View(cols)
    keep = np.ones(n, dtype=bool)
    pm = {f'{m}{c}': np.asarray(B[m], dtype=np.float64)[jB[c]] for m in ('pmra', 'pmdec') for c in '12'}
    ok(all(np.all(np.isfinite(v)) for v in pm.values()), 'pull B: DR4 pmra, pmdec finite for all kept stars')
    rot = os.environ.get('T3_ROT')
    V = C._vel_block(view, pm, keep)          # rot = 1 inside (copy of the loader with T3_ROT=1)
    pmE = {f'{m}{c}': np.asarray(cols[m + c], dtype=np.float64) for m in ('pmra', 'pmdec') for c in '12'}
    VE = C._vel_block(view, pmE, keep)
    ok(rot == os.environ.get('T3_ROT'), 'environment untouched')
    # DR4 radial velocities (pull C, gaia_source, by DR4 source id) for the
    # side keys: rule 'dr4' of dr4_wb1_data.rv_view (DR4 where value and
    # error are finite, else the catalogue's)
    Cc = C.read_vot(P(os.path.join(PULLDIR, 'pullC.vot')))
    kC = {int(s): j for j, s in enumerate(np.asarray(Cc['source_id'], dtype=np.int64))}
    ok(len(kC) == len(Cc['source_id']), 'pull C: source ids unique')
    sidA = np.asarray(A['source_id'], dtype=np.int64)
    jC = {c: np.array([kC[int(s)] for s in sidA[jA[c]]], dtype=np.int64) for c in '12'}
    ok(True, 'pull C: every kept star found by DR4 source id')
    Bc = {'radial_velocity': np.concatenate([np.asarray(Cc['radial_velocity'], dtype=np.float64)]),
          'radial_velocity_error': np.asarray(Cc['radial_velocity_error'], dtype=np.float64)}
    import dr4_wb1_data as D
    view_rv, rvcnt = D.rv_view(view, np.arange(n), jC, Bc, 'dr4')
    V4 = C._vel_block(view_rv, pm, keep)

    plx = 0.5*(cols['parallax1'].astype(np.float64)+cols['parallax2'].astype(np.float64))
    ok(np.array_equal(plx, V['plx']), 'plx (mean EDR3 parallax) == the velocity block\'s')
    s_kau = V['s_d']
    mtot = V['Mtot']
    vc = C.VC_K*np.sqrt(mtot/s_kau)
    gA = lambda nm, c: np.asarray(A[nm], dtype=np.float64)[jA[c]]  # noqa: E731
    e4 = {'pmra_error1': gA('pmra_error', '1'), 'pmra_error2': gA('pmra_error', '2'),
          'pmdec_error1': gA('pmdec_error', '1'), 'pmdec_error2': gA('pmdec_error', '2')}
    sigv = LDR._sig_c(plx, e4)
    org = {c: np.array([str(x) for x in np.asarray(A['astrometry_origin'])[jA[c]]]) for c in '12'}
    ok(all(np.all((org[c] != '') & (org[c] != 'None') & (org[c] != '--')) for c in '12'),
       'astrometry_origin present for every kept star')
    comp = {c: np.char.startswith(org[c], C.ORIGIN_COMP_PREFIX) for c in '12'}
    env = {c: org[c] == C.ORIGIN_ENV for c in '12'}
    ruwe1, ruwe2 = gA('ruwe', '1'), gA('ruwe', '2')
    qual = np.maximum(ruwe1, ruwe2)
    qs_ = np.percentile(qual, [25, 50, 75])
    stratum = np.searchsorted(qs_, qual, side='left').astype(np.int64)  # BLD._quart rule
    QM = [qual <= qs_[0], (qual > qs_[0]) & (qual <= qs_[1]),
          (qual > qs_[1]) & (qual <= qs_[2]), qual > qs_[2]]
    ok(all(np.array_equal(stratum == q, QM[q]) for q in range(4)),
       'stratum 0..3 == the masks Q1..Q4 of t3_strata (pair max DR4 ruwe, percentile edges '
       + ', '.join(f'{x:.4f}' for x in qs_) + ')')
    sbin = np.searchsorted(SB_EDGES, s_kau, side='right').astype(np.int64)
    ok(np.all((s_kau >= 0.2) & (s_kau < 50.0)), 'every s_kau in [0.2, 50): sbin 0..3 for every pair')
    # has_rv: a real catalogue radial velocity in either star. The catalogue
    # stores a missing one as the 1e20 fill with a 1e20 error, which the old
    # loader's np.isfinite counts as present (its own has_rv is True for every
    # pair); its weight 1e-40 makes the fill harmless in pmcor (both stars
    # filled -> rvs ~ 2e-8 km/s, pmcor ~ 0). load_pairs() of WB5 nulls the
    # fill (dr4_wb1_data.rv_view); so does this key.
    real = {}
    for c in '12':
        r_ = np.asarray(cols['dr2_radial_velocity' + c], dtype=np.float64)
        e_ = np.asarray(cols['dr2_radial_velocity_error' + c], dtype=np.float64)
        real[c] = np.isfinite(r_) & (np.abs(r_) < 1e19) & np.isfinite(e_) & (np.abs(e_) < 1e19)
    has_rv = real['1'] | real['2']
    pz = np.abs(np.asarray(V['pmcor'], dtype=np.float64)[~has_rv])
    ok(pz.size == 0 or pz.max() < 1e-6,
       f'pairs without a real catalogue radial velocity ({int((~has_rv).sum())}): |pmcor| of the old loader '
       f'< 1e-6 mas/yr (max {pz.max() if pz.size else 0:.1e})')
    vx, vy = V['vx'], V['vy']
    sc = C.K474/plx/vc
    ux, uy = vx*sc, vy*sc
    u_par = ux*V['sux'] + uy*V['suy']
    u_perp = -ux*V['suy'] + uy*V['sux']
    pa = C.pos_angle(cols['ra1'], cols['dec1'], cols['ra2'], cols['dec2'])
    out = dict(
        pair=p.astype(np.int64), catalogue_row=np.asarray(E['catalogue_row'])[p].astype(np.int64),
        stratum=stratum, sbin=sbin,
        vt=V['vt'], gam=V['gam'], vt_e=VE['vt'], gam_e=VE['gam'],
        vt_rv4=V4['vt'], gam_rv4=V4['gam'],
        s_kau=s_kau, plx=plx, dist_pc=1000.0/plx,
        m1=np.interp(cols['phot_g_mean_mag1'] + 5*np.log10(np.maximum(cols['parallax1'], 1e-6)) - 10,
                     LDR.MG_T, LDR.MS_T),
        m2=np.interp(cols['phot_g_mean_mag2'] + 5*np.log10(np.maximum(cols['parallax2'], 1e-6)) - 10,
                     LDR.MG_T, LDR.MS_T),
        mtot=mtot, theta_arcsec=cols['sep_AU'].astype(np.float64)*plx/1000.0, vc_kms=vc,
        g1_e=cols['phot_g_mean_mag1'].astype(np.float64), g2_e=cols['phot_g_mean_mag2'].astype(np.float64),
        g1_d=gA('phot_g_mean_mag', '1'), g2_d=gA('phot_g_mean_mag', '2'),
        pmra1_d=pm['pmra1'], pmdec1_d=pm['pmdec1'], pmra2_d=pm['pmra2'], pmdec2_d=pm['pmdec2'],
        epmra1_d=e4['pmra_error1'], epmdec1_d=e4['pmdec_error1'], corr1_d=gA('pmra_pmdec_corr', '1'),
        epmra2_d=e4['pmra_error2'], epmdec2_d=e4['pmdec_error2'], corr2_d=gA('pmra_pmdec_corr', '2'),
        plx1_d=np.asarray(B['parallax'], dtype=np.float64)[jB['1']],
        plx2_d=np.asarray(B['parallax'], dtype=np.float64)[jB['2']],
        ruwe1_d=ruwe1, ruwe2_d=ruwe2,
        origin1=org['1'], origin2=org['2'],
        flag_comp=comp['1'] | comp['2'], flag_env=env['1'] | env['2'],
        rchance=cols['R_chance_align'].astype(np.float64), has_rv=has_rv,
        has_rv4=V4['has_rv'], pmcor_rv4=np.asarray(V4['pmcor'], dtype=np.float64),
        sigv_kms=sigv, sig_scaled=sigv/vc, pa_deg=pa,
        turn_ra=np.asarray(V['spx'], dtype=np.float64), turn_dec=np.asarray(V['spy'], dtype=np.float64),
        pmcor=np.asarray(V['pmcor'], dtype=np.float64),
        vtan_ra=C.K474/plx*0.5*(pm['pmra1']+pm['pmra2']),
        vtan_dec=C.K474/plx*0.5*(pm['pmdec1']+pm['pmdec2']),
        u_par=u_par, u_perp=u_perp,
        source_id1_e=cols['source_id1'].astype(np.int64), source_id2_e=cols['source_id2'].astype(np.int64),
        source_id1_d=sidA[jA['1']], source_id2_d=sidA[jA['2']],
    )
    for c in '12':
        for k, src in (('pmra', 'pmra'), ('pmdec', 'pmdec'), ('epmra', 'pmra_error'),
                       ('epmdec', 'pmdec_error'), ('corr', 'pmra_pmdec_corr'),
                       ('plx', 'parallax'), ('eplx', 'parallax_error'), ('ra', 'ra'), ('dec', 'dec')):
            key = f'{k}{c}_e' if k not in ('ra', 'dec') else f'{k}{c}'
            out[key] = cols[src + c].astype(np.float64)
    INFO.clear()
    INFO.update(ref_epoch_e=np.unique(np.concatenate([cols['ref_epoch1'], cols['ref_epoch2']])).tolist(),
                ref_epoch_d=[BLD.REF_EPOCH], rv_counts_dr4=rvcnt, quartile_edges=qs_.tolist(),
                catalogue_sha256=E['catalogue_sha256'], ids_sha256=C.sha256_file(P(IDS)))
    ok(np.allclose(out['m1'] + out['m2'], mtot, rtol=0, atol=1e-12), 'm1 + m2 == mtot of the velocity block')
    for k in ('epmra1_d', 'epmra2_d', 'epmdec1_d', 'epmdec2_d', 'corr1_d', 'corr2_d',
              'epmra1_e', 'epmra2_e', 'epmdec1_e', 'epmdec2_e', 'corr1_e', 'corr2_e'):
        ok(np.all(np.isfinite(out[k])), f'{k} finite for all {n}')
    un = np.hypot(u_par, u_perp)
    r2 = np.abs(un/out['vt'] - 1)
    ok(r2.max() < 1e-6, f'|(u_par, u_perp)| == vt: max rel diff {r2.max():.2e}')
    g2 = np.degrees(np.arccos(np.clip(np.abs(u_par)/np.maximum(un, 1e-300), 0, 1)))
    ok(np.max(np.abs(g2 - out['gam'])) < 1e-6, 'gam from (u_par, u_perp) == gam')
    bad = [k for k, v in out.items() if len(v) != n]
    ok(not bad, f'every key has length {n}')
    return out


# ------------------------------------------------------------------ check
def _ratio(vt, s, m):
    a = m & (s >= 0.2) & (s < 2)
    w = m & (s >= 6) & (s < 30)
    return float(np.median(vt[w])/np.median(vt[a])), int(w.sum()), int(a.sum())


def _check():
    import time
    t0 = time.time()
    L = []

    def W(s=''):
        L.append(s)
        print(s, flush=True)
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    W(f"Paper 1's pairs in the keys of the WX loader: identity gates, {stamp}")
    W('calcs/dr4_wx_p1pairs.py check; no archive query; statistics of real velocities printed: '
      'only those of gates 2 and 3 (already public)')
    W('')
    lines = []
    Pd = load_pairs_p1(verbose=False, checks=lines)
    for ln in lines:
        W('  loader ' + ln)
    n = len(Pd['pair'])
    res = []
    # gate 1
    g1 = n == N_KEPT
    res.append(g1)
    W(f'GATE 1 pair count {n} == {N_KEPT}: {"PASS" if g1 else "FAIL"}')
    # gate 2
    s = Pd['s_kau']
    r_all = _ratio(Pd['vt'], s, np.ones(n, bool))
    r_q = _ratio(Pd['vt'], s, Pd['stratum'] <= 2)
    g2 = (f'{r_all[0]:.4f}' == '1.0467' and r_all[1:] == (1361, 9949)
          and f'{r_q[0]:.4f}' == '1.0600' and r_q[1:] == (1190, 7058))
    res.append(g2)
    W(f'GATE 2 DR4 median vt 6-30 / 0.2-2 kAU: all {r_all[0]:.4f} ({r_all[1]}/{r_all[2]}), quartiles 1-3 '
      f'{r_q[0]:.4f} ({r_q[1]}/{r_q[2]}); record data/dr4_t3_rot_ratio.txt 1.0467 (1361/9949), '
      f'1.0600 (1190/7058): {"PASS" if g2 else "FAIL"}')
    # old loader, both sources, T3_ROT=1 (full catalogue)
    from astropy.io import fits
    env_old = {k: os.environ.get(k) for k in ('T3_ROT', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_QMEM', 'T3_PLX')}
    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        for k in ('T3_QMEM', 'T3_PLX'):
            os.environ.pop(k, None)
        os.environ.update(T3_ROT='1', T3_MATCH='src', T3_VEL='pull', T3_PULLDIR=PULLDIR)
        d = fits.open(CATALOGUE, memmap=False)[1].data
        Ld = LDR.t3_load('dr4', 'table', d=d)
        os.environ.pop('T3_MATCH'); os.environ.pop('T3_VEL'); os.environ.pop('T3_PULLDIR')
        Le = LDR.t3_load('edr3', 'scale:1', d=d)
    finally:
        os.chdir(cwd)
        for k, v in env_old.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    # gate 3
    re_ = _ratio(Pd['vt_e'], s, np.ones(n, bool))
    re71 = _ratio(Le['vt_d'], Le['s_d'], np.ones(len(Le['s_d']), bool))
    g3 = f'{re71[0]:.4f}' == '1.0600' and re71[1:] == (1361, 9950)
    res.append(g3)
    W(f'GATE 3 EDR3 median vt 6-30 / 0.2-2 kAU: recorded value data/dr4_t3_rot_ratio_edr3.txt and '
      f'data/stage4qb_rotation.txt 1.0600 on 14,071 pairs (1361/9950); old loader rerun on 14,071: '
      f'{re71[0]:.4f} ({re71[1]}/{re71[2]}) {"reproduced" if g3 else "NOT reproduced"}; this dict (14,070): '
      f'{re_[0]:.4f} ({re_[1]}/{re_[2]}), difference {re_[0] - re71[0]:+.4f}: {"PASS" if g3 else "FAIL"}')
    # gate 4
    okk = Ld['ok']
    rows = np.nonzero(okk)[0]
    same = np.array_equal(rows, Pd['catalogue_row'])
    rel = np.abs(Pd['vt']/Ld['vt_d'] - 1) if same else np.array([np.inf])
    dg = np.abs(Pd['gam'] - Ld['gam_d']) if same else np.array([np.inf])
    rowsE = np.nonzero(Le['ok'])[0]
    jE = np.searchsorted(rowsE, Pd['catalogue_row'])
    relE = np.abs(Pd['vt_e']/Le['vt_d'][jE] - 1)
    dgE = np.abs(Pd['gam_e'] - Le['gam_d'][jE])
    sameq = same and np.array_equal(np.maximum(Pd['ruwe1_d'], Pd['ruwe2_d']), Ld['qual'].astype(np.float64)) \
        and np.array_equal(Pd['s_kau'], Ld['s_d']) and np.array_equal(Pd['mtot'], Ld['Mtot_d'])
    Q = LDR.t3_strata(Ld)['qmasks']
    sameS = all(np.array_equal(Pd['stratum'] == q, Q[q]) for q in range(4))
    g4 = (same and sameq and sameS and rel.max() < 1e-6 and dg.max() < 1e-6
          and relE.max() < 1e-6 and dgE.max() < 1e-6)
    res.append(g4)
    W(f'GATE 4 vt recomputed from the dict\'s inputs through calcs/dr4_wx_common.py _vel_block against the '
      f'old loader t3_load(dr4, T3_MATCH=src, T3_ROT=1): same catalogue rows {same}; s_kau, mtot, '
      f'quality statistic identical {sameq}; strata == t3_strata masks {sameS}; DR4 vt max rel diff '
      f'{rel.max():.2e}, gam max diff {dg.max():.2e} deg; EDR3 vt_e (t3_load edr3, T3_ROT=1) max rel diff '
      f'{relE.max():.2e}, gam_e {dgE.max():.2e} deg: {"PASS" if g4 else "FAIL"}')
    # gate 5
    def pdef(Cv):
        a, b, c = Cv[:, 0, 0], Cv[:, 1, 1], Cv[:, 0, 1]
        return int(np.sum(~((a > 0) & (a*b - c*c > 0) & np.isfinite(a*b - c*c))))
    nd, ne = pdef(C.pm_cov(Pd, 'd')), pdef(C.pm_cov(Pd, 'e'))
    g5 = nd == 0 and ne == 0
    res.append(g5)
    W(f'GATE 5 pm_cov(P, d) and pm_cov(P, e) positive definite: not so for {nd} and {ne} pairs: '
      f'{"PASS" if g5 else "FAIL"}')
    # gate 6
    import dr4_wx_read as R
    G = R.prep(Pd, k=1.1, kE=1.45)
    bad = [k for k, v in G.items() if isinstance(v, np.ndarray) and v.dtype.kind in 'fc'
           and not np.all(np.isfinite(v))]
    g6 = not bad
    res.append(g6)
    W(f'GATE 6 prep(P, k=1.1, kE=1.45) of calcs/dr4_wx_read.py: arrays {sorted(k for k, v in G.items() if isinstance(v, np.ndarray))}; '
      f'non-finite: {bad or "none"}; nneg {int(np.sum(G["nneg"])) if np.ndim(G["nneg"]) else G["nneg"]}: '
      f'{"PASS" if g6 else "FAIL"}')
    W('')
    W(f'side information: DR4 radial velocities of pull C per star {INFO["rv_counts_dr4"]}; quartile edges '
      f'{[round(x, 4) for x in INFO["quartile_edges"]]}; flag_comp pairs {int(Pd["flag_comp"].sum())}, '
      f'flag_env pairs {int(Pd["flag_env"].sum())}; has_rv (catalogue) pairs {int(Pd["has_rv"].sum())}, '
      f'has_rv4 pairs {int(Pd["has_rv4"].sum())}; keys {len(Pd)}')
    W(f'inputs: catalogue SHA-256 {INFO["catalogue_sha256"]}; {IDS} SHA-256 {INFO["ids_sha256"]}; '
      + '; '.join(f'{PULLDIR}/{f} SHA-256 {C.sha256_file(P(PULLDIR + "/" + f))}'
                  for f in ('pullA.vot', 'pullB.vot', 'pullC.vot')))
    W('archive job ids and creation times: data/dr4_t3_jobs.json (pullA1/pullA2/pullB parts of 2026-12-08, '
      'pullC parts of 2026-12-11)')
    W(f'ALL GATES {"PASS" if all(res) else "NOT ALL PASS"} ({sum(res)} of {len(res)}); {time.time() - t0:.0f} s')
    io.open(P(CHECK_OUT), 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
    return 0 if all(res) else 1


if __name__ == '__main__':
    if sys.argv[1:] == ['check']:
        sys.exit(_check())
    print(__doc__)
