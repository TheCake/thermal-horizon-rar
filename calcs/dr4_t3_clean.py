"""DR4 Test 3, descriptive read: the tables of the dated addition of
2026-12-11 to calcs/dr4_t3_spec_D.md on the third pull (columns of
gaia_source for the stars of pull A, calcs/dr4_t3_pull_c.py).

  A. the proper motions of the release's companion solutions for the
     flagged stars in place of the single-star ones
  B. a ladder of cumulative cuts towards the cleanest pairs, and every
     cut alone
  C. quantiles, distance and mass
  D. the perspective term with the radial velocities of DR4
  E. EDR3 proper motions of stars brighter than G = 13 put on the frame
     of the faint stars (Cantat-Gaudin and Brandt 2021)

All velocities with the axis turn removed (T3_ROT=1). The read is
descriptive: Test 3 has stopped, no letter fires, no credence moves.

Usage (repo root):
  T3_MATCH=src T3_VEL=pull T3_PULLDIR=data/dr4_t3_pull \
  py -X utf8 calcs/dr4_t3_clean.py <output path> [follow [twins]]
(follow: also the tables F of the second addition of 2026-12-11;
twins: also table G of the third)
"""
import io
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dr4_t3_build as BLD  # noqa: E402
import dr4_t3_loader as LDR  # noqa: E402
import dr4_t3_label_split as LS  # noqa: E402
import dr4_t3_pull_c as PC  # noqa: E402

REF_ALL = LS.REF_RATIO
REF_UNFL = ('1.0406 (1.0206-1.0661)', '1.0427 (1.0194-1.0727)')
CLOSE, WIDE = (0.2, 2), (6, 30)
BINS = [(0.2, 2), (2, 6), (6, 30)]
THETA_MIN = 3.0                 # arcsec
RUWE_MAX = 1.2
MP_MAX, HA_MAX = 2.0, 0.1       # percent; amplitude
RV_GOF, RV_NT, FDL_MAX = 4.0, 10, 0.1
CMD_UP = 0.4                    # mag brighter than the ridge
CHI_MAX = 9.21                  # chi-square, 2 dof, 1 percent
ESC = 1.414
# Cantat-Gaudin and Brandt (2021), arXiv:2103.07432v1, Table 1: G_min,
# G_max, omega_X, omega_Y, omega_Z [microarcsec/yr]
CGB21 = np.array([
    [0.00, 9.00, 18.4, 33.8, -11.3], [9.00, 9.50, 14.0, 30.7, -19.4],
    [9.50, 10.00, 12.8, 31.4, -11.8], [10.00, 10.50, 13.6, 35.7, -10.5],
    [10.50, 11.00, 16.2, 50.0, 2.1], [11.00, 11.50, 19.4, 59.9, 0.2],
    [11.50, 11.75, 21.8, 64.2, 1.0], [11.75, 12.00, 17.7, 65.6, -1.9],
    [12.00, 12.25, 21.3, 74.8, 2.1], [12.25, 12.50, 25.7, 73.6, 1.0],
    [12.50, 12.75, 27.3, 76.6, 0.5], [12.75, 13.00, 34.9, 68.9, -2.9]])
PMK = ('pmra1', 'pmdec1', 'pmra2', 'pmdec2')
L_ = []


def P(s=''):
    print(s, flush=True)
    L_.append(s)


def tf(a):
    """truth values of a flag column as delivered (bool, number or text);
    null -> False"""
    if isinstance(a, np.ma.MaskedArray):
        m = np.ma.getmaskarray(a)
        a = np.asarray(a.data)
    else:
        a = np.asarray(a)
        m = np.zeros(len(a), dtype=bool)
    if a.dtype.kind in 'USO':
        v = np.isin(np.char.lower(np.char.strip(a.astype(str))),
                    ('true', 't', '1'))
    elif a.dtype.kind == 'f':
        v = np.nan_to_num(a) > 0
    else:
        v = a.astype(bool)
    return v & ~m


def text(a):
    vm = np.ma.asarray(a)
    return np.where(np.ma.getmaskarray(vm), 'null',
                    np.asarray(vm.data).astype(str))


def vt_of(d, keep, pm):
    """scaled velocities of the rows `keep` from the proper-motion mapping
    pm (None = the catalogue's own), through the loader's block with the
    axis turn removed"""
    old = os.environ.get('T3_ROT')
    os.environ['T3_ROT'] = '1'
    try:
        Ar = LDR._arrays(d, keep=keep, pm=pm)
    finally:
        if old is None:
            os.environ.pop('T3_ROT', None)
        else:
            os.environ['T3_ROT'] = old
    assert np.array_equal(Ar['ok'], keep)
    return Ar['vt_d']


class WithRV:
    """the catalogue with radial_velocity1/2 and their errors replaced by
    the arrays of `over` (the loader picks those names first)"""

    def __init__(self, d, over):
        self._d, self._o = d, over
        names = list(d.columns.names) + [k for k in over
                                         if k not in d.columns.names]
        self.columns = type('Cols', (), {'names': names})()

    def __getitem__(self, k):
        return self._o[k] if k in self._o else self._d[k]

    def __len__(self):
        return len(self._d)


def cgb(ra, dec, g):
    """the published correction [mas/yr] that is subtracted from the EDR3
    pmra, pmdec of a star of magnitude g; zero at g >= 13"""
    g = np.asarray(g, dtype=np.float64)
    k = np.clip(np.searchsorted(CGB21[:, 1], g, side='right'), 0,
                len(CGB21) - 1)
    on = np.isfinite(g) & (g < 13.0)
    ox, oy, oz = (np.where(on, CGB21[k, j], 0.0) for j in (2, 3, 4))
    a, b = np.deg2rad(ra), np.deg2rad(dec)
    ca = -np.sin(b)*np.cos(a)*ox - np.sin(b)*np.sin(a)*oy + np.cos(b)*oz
    cd = np.sin(a)*ox - np.cos(a)*oy
    return ca/1000.0, cd/1000.0


def qratio(v, a, w, q, n=400):
    """ratio of the q-th percentiles of v[w] and v[a] with its 16/84
    percent bounds (seed 11 for every call)"""
    rng = np.random.default_rng(11)
    va, vw = v[a], v[w]
    r = [np.percentile(rng.choice(vw, len(vw)), q)
         / np.percentile(rng.choice(va, len(va)), q) for _ in range(n)]
    lo, hi = np.percentile(r, [16, 84])
    val = np.percentile(vw, q)/np.percentile(va, q)
    return float(val), f"{val:.4f} ({lo:.4f}-{hi:.4f})"


def width(txt):
    lo, hi = txt[txt.index('(') + 1:-1].split('-')
    return float(hi) - float(lo)


def main():
    if sys.argv[2:] not in ([], ['follow'], ['follow', 'twins']) \
            or len(sys.argv) < 2:
        print(__doc__)
        return 2
    outpath = sys.argv[1]
    follow = 'follow' in sys.argv[2:]
    twins = 'twins' in sys.argv[2:]
    from astropy.io import fits
    d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
    f8 = lambda a: np.asarray(a, dtype=np.float64)  # noqa: E731

    rec = {}
    match0 = BLD.match

    def match_rec(up, A, *a, **k):
        M = match0(up, A, *a, **k)
        rec['M'], rec['A'] = M, A
        return M
    BLD.match = match_rec
    try:
        D0 = LS.load('dr4', d, False)
    finally:
        BLD.match = match0
    D1 = LS.load('dr4', d, True)
    E0, E1 = LS.load('edr3', d, False), LS.load('edr3', d, True)
    checks, stm = [], []

    P("Towards the cleanest pairs: tables A to E of the dated addition of "
      "2026-12-11, " + time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()))
    P("DESCRIPTIVE READ (dated additions of 2026-12-08 and 2026-12-11 to "
      "PREREG-DR4-T3T4.md): Test 3 has stopped under its lost-pair rule and "
      "contributes 0; no letter fires and no credence moves.")
    P("archive jobs of the pulls: data/dr4_t3_jobs.json. All velocities "
      "with the axis turn removed. Intervals: 16th to 84th percentile of "
      "400 resamples, seed 11 for every row.")

    keep = D1['ok']
    n = int(keep.sum())
    rows_k = np.nonzero(keep)[0]
    rows_e = np.nonzero(E0['ok'])[0]
    pe = np.searchsorted(rows_e, rows_k)
    c1 = (np.array_equal(D0['ok'], D1['ok'])
          and np.array_equal(E0['ok'], E1['ok'])
          and bool(np.all(pe < len(rows_e)))
          and np.array_equal(rows_e[np.minimum(pe, len(rows_e) - 1)], rows_k)
          and np.array_equal(E0['s_d'][pe], D0['s_d']))
    checks.append(('the DR4 loads keep the same pairs and the EDR3 load '
                   'holds them all with the same separations', c1))
    s, mtot = D1['s_d'], D1['Mtot_d']
    vD, vE = D1['vt_d'], E1['vt_d'][pe]

    def sel(b):
        return (s >= b[0]) & (s < b[1])
    a0, w0 = sel(CLOSE), sel(WIDE)
    allp = np.ones(n, dtype=bool)

    # counterparts, labels, the third pull
    M, A = rec['M'], rec['A']
    idx = np.nonzero(BLD.frozen(d))[0]
    pos = np.searchsorted(idx, rows_k)
    assert np.array_equal(idx[pos], rows_k)
    cp = (M['cp'][2*pos], M['cp'][2*pos + 1])
    labA = text(A['astrometry_origin'])
    lab = (labA[cp[0]], labA[cp[1]])
    sidA = np.asarray(A['source_id'], dtype=np.int64)
    C = BLD._read_one(PC.path())
    sidC = np.asarray(C['source_id'], dtype=np.int64)
    oC = np.argsort(sidC)
    ic = []
    c2 = len(np.unique(sidC)) == len(sidC)
    labC = text(C['astrometry_origin'])
    for j in (0, 1):
        k = np.clip(np.searchsorted(sidC[oC], sidA[cp[j]]), 0, len(sidC) - 1)
        ic.append(oC[k])
        c2 = (c2 and np.array_equal(sidC[ic[j]], sidA[cp[j]])
              and np.array_equal(labC[ic[j]], lab[j]))
    checks.append(('every star of the kept pairs is in the third pull, once, '
                   'with the label of pull A', bool(c2)))
    cf = {k: f8(BLD._f64(C[k])) for k in (
        'pmra', 'pmdec', 'ruwe', 'ipd_frac_multi_peak',
        'ipd_gof_harmonic_amplitude', 'radial_velocity',
        'radial_velocity_error', 'rv_nb_transits', 'rv_renormalised_gof',
        'fraction_double_lined')}
    orb = tuple(np.isin(x, ('nss_two_body_orbit', 'nss_multiple_orbits'))
                for x in lab)
    acc = tuple(x == 'nss_acceleration_astro' for x in lab)
    nss = tuple(np.char.startswith(x, 'nss_') for x in lab)
    single = tuple(x == 'all_source_astrometry' for x in lab)
    flag = nss[0] | nss[1]
    g_orb = orb[0] | orb[1]
    g_acc = flag & ~g_orb
    P()
    P(f"kept pairs {n}; flagged {int(flag.sum())}; with an orbit star "
      f"{int(g_orb.sum())}; acceleration only {int(g_acc.sum())}; pairs at "
      f"0.2-2 kAU {int(a0.sum())}, at 6-30 kAU {int(w0.sum())}")

    # identity of the two mappings
    pm0 = {k: D1['rows'][k] for k in PMK}
    pmE0 = {k: f8(d[k]) for k in PMK}
    c3 = (np.array_equal(vt_of(d, keep, pm0), vD)
          and np.array_equal(vt_of(d, keep, pmE0), vE))
    checks.append(('the unchanged proper-motion mappings give the loader\'s '
                   'velocities exactly (DR4 and EDR3)', bool(c3)))
    gr = LS.ratio_pair(D0['vt_d'], vD, a0, w0)
    checks.append((f"all pairs on DR4 as in calcs/dr4_t3_rot_ratio.py: {gr} "
                   f"against {REF_ALL}", gr == REF_ALL))
    gu = (LS.ratio(vD, ~flag & a0, ~flag & w0)[1],
          LS.ratio(vE, ~flag & a0, ~flag & w0)[1])
    checks.append((f"unflagged pairs as in data/dr4_t3_label_split.txt: {gu} "
                   f"against {REF_UNFL}", gu == REF_UNFL))

    # ---------------------------------------------------------------- A
    has_pm = tuple(np.isfinite(cf['pmra'][ic[j]])
                   & np.isfinite(cf['pmdec'][ic[j]]) for j in (0, 1))

    def pm_with(m1, m2):
        """the mapping with the stars of m1, m2 on the proper motion of
        gaia_source where it has one (a star whose proper motion is null
        there keeps the single-star solution); and the stars replaced"""
        pm = {k: v.copy() for k, v in pm0.items()}
        k = 0
        for c, m, j in (('1', m1, 0), ('2', m2, 1)):
            m = m & has_pm[j]
            k += int(m.sum())
            pm['pmra' + c][rows_k[m]] = cf['pmra'][ic[j]][m]
            pm['pmdec' + c][rows_k[m]] = cf['pmdec'][ic[j]][m]
        return pm, k
    dev = [np.hypot(cf['pmra'][ic[j]] - f8(pm0['pmra' + c][rows_k]),
                    cf['pmdec'][ic[j]] - f8(pm0['pmdec' + c][rows_k]))
           for j, c in ((0, '1'), (1, '2'))]
    P()
    P("A. PROPER MOTIONS OF THE COMPANION SOLUTIONS")
    for name, mm in (('single stars (label all_source_astrometry)', single),
                     ('orbit stars', orb), ('acceleration stars', acc)):
        x = np.concatenate([dev[0][mm[0]], dev[1][mm[1]]])
        nstar = len(x)
        x = x[np.isfinite(x)]
        if not len(x):
            P(f"  {name}: {nstar} stars; gaia_source has a proper motion "
              f"for none of them")
            continue
        P(f"  {name}: {nstar} stars, {len(x)} with a proper motion in "
          f"gaia_source; gaia_source against the single-star "
          f"table within 1e-6 mas/yr in {np.mean(x <= 1e-6):.4f}; median "
          f"and 90th percentile of the difference {np.median(x):.4f}, "
          f"{np.percentile(x, 90):.4f} mas/yr")
    variants = [('single-star solutions (the read so far)',
                 (np.zeros(n, bool), np.zeros(n, bool))),
                ('orbit stars on their solution', orb),
                ('acceleration stars on their solution', acc),
                ('all flagged stars on their solution', nss),
                ('all stars from gaia_source', (allp, allp))]
    groups = [('unflagged', ~flag), ('orbit star', g_orb),
              ('acceleration only', g_acc)]
    P("  per variant and group of pairs: pairs per bin 0.2-2 / 2-6 / 6-30 "
      "kAU | median scaled velocity | the same over the unflagged median")
    resA, nrepl = {}, {}
    for vn, mm in variants:
        pmv, nrep = pm_with(*mm)
        v = vt_of(d, keep, pmv)
        resA[vn] = v
        nrepl[vn] = nrep
        P(f"  {vn} ({nrep} stars take the proper motion of gaia_source)")
        mu = [np.median(v[~flag & sel(b)]) for b in BINS]
        for gn, g in groups:
            k = [int((g & sel(b)).sum()) for b in BINS]
            md = [np.median(v[g & sel(b)]) for b in BINS]
            P(f"    {gn:<18} {k[0]:>5} {k[1]:>5} {k[2]:>5} | "
              + ' '.join(f"{x:.4f}" for x in md) + " | "
              + ' '.join(f"{x/y:.3f}" for x, y in zip(md, mu)))
        P(f"    ratio, all pairs: {LS.ratio(v, a0, w0)[1]}; flagged pairs: "
          f"{LS.ratio(v, flag & a0, flag & w0)[1]}")
    vb, vo = resA[variants[0][0]], resA[variants[1][0]]
    va, vf = resA[variants[2][0]], resA[variants[3][0]]

    def chg(v1, g, b):
        return np.median(v1[g & sel(b)])/np.median(vb[g & sel(b)]) - 1
    x = chg(vo, g_orb, CLOSE)
    stm.append(f"(A1) orbit pairs at 0.2-2 kAU: median changes by {x:+.4f}; "
               f"less than 5 percent -> {'HIT' if abs(x) < 0.05 else 'MISSED'}")
    x = chg(vo, g_orb, WIDE)
    stm.append(f"(A2) orbit pairs at 6-30 kAU: median changes by {x:+.4f}; "
               f"falls by more than 5 percent -> "
               f"{'HIT' if x < -0.05 else 'MISSED'}")
    x = chg(va, g_acc, CLOSE)
    stm.append(f"(A3) acceleration-only pairs at 0.2-2 kAU: median changes "
               f"by {x:+.4f}; less than 5 percent -> "
               + (('HIT' if abs(x) < 0.05 else 'MISSED')
                  if nrepl[variants[2][0]] else
                  'NOT TESTABLE (gaia_source has no proper motion for '
                  'acceleration stars)'))
    r0, rf = LS.ratio(vb, a0, w0)[0], LS.ratio(vf, a0, w0)[0]
    stm.append(f"(A4) all pairs, flagged stars on their solutions: ratio "
               f"{rf:.4f} against {r0:.4f}; within 0.010 -> "
               f"{'HIT' if abs(rf - r0) <= 0.010 else 'MISSED'}")

    # ---------------------------------------------------------------- E
    # (before B: rung 7 uses the EDR3 proper motions on the faint frame)
    gmag = (f8(d['phot_g_mean_mag1'])[rows_k],
            f8(d['phot_g_mean_mag2'])[rows_k])
    cor = tuple(cgb(f8(d['ra' + c])[rows_k], f8(d['dec' + c])[rows_k],
                    gmag[j]) for j, c in ((0, '1'), (1, '2')))
    pmEc = {k: v.copy() for k, v in pmE0.items()}
    for j, c in ((0, '1'), (1, '2')):
        pmEc['pmra' + c][rows_k] -= cor[j][0]
        pmEc['pmdec' + c][rows_k] -= cor[j][1]
    vEc = vt_of(d, keep, pmEc)
    br = (gmag[0] < 13.0, gmag[1] < 13.0)
    cls = [('both stars at G of 13 or fainter', ~br[0] & ~br[1]),
           ('both brighter than 13', br[0] & br[1]),
           ('one of each', br[0] ^ br[1])]
    c5 = (all(np.all(cor[j][i][~br[j]] == 0.0) for j in (0, 1)
              for i in (0, 1))
          and np.array_equal(vEc[cls[0][1]], vE[cls[0][1]]))
    checks.append(('stars at G of 13 or fainter are unchanged by the '
                   'correction of E, and so are the pairs of two such stars',
                   bool(c5)))

    # ---------------------------------------------------------------- B
    plx = f8(D1['plx'])[rows_k] if 'plx' in D1 else \
        0.5*(f8(d['parallax1']) + f8(d['parallax2']))[rows_k]
    theta = s*plx
    ruE = (f8(d['ruwe1'])[rows_k], f8(d['ruwe2'])[rows_k])
    ruD = tuple(BLD._f64(A['ruwe'])[cp[j]] for j in (0, 1))
    bad2 = tuple(tf(A['blended'])[cp[j]] | tf(A['unreliable_astrometry'])[cp[j]]
                 for j in (0, 1))
    mp_scale = 1.0 if np.nanmax(cf['ipd_frac_multi_peak']) > 1 else 100.0
    mpE = (f8(d['ipd_frac_multi_peak1'])[rows_k],
           f8(d['ipd_frac_multi_peak2'])[rows_k])
    haE = (f8(d['ipd_gof_harmonic_amplitude1'])[rows_k],
           f8(d['ipd_gof_harmonic_amplitude2'])[rows_k])
    mpD = tuple(cf['ipd_frac_multi_peak'][ic[j]]*mp_scale for j in (0, 1))
    haD = tuple(cf['ipd_gof_harmonic_amplitude'][ic[j]] for j in (0, 1))
    sb2 = tf(C['rv_assumed_sb2'])
    rvbad = tuple(sb2[ic[j]] | (cf['fraction_double_lined'][ic[j]] > FDL_MAX)
                  | ((cf['rv_nb_transits'][ic[j]] >= RV_NT)
                     & (cf['rv_renormalised_gof'][ic[j]] > RV_GOF))
                  for j in (0, 1))
    rv = tuple(cf['radial_velocity'][ic[j]] for j in (0, 1))
    erv = tuple(cf['radial_velocity_error'][ic[j]] for j in (0, 1))
    vc = 0.9417*np.sqrt(mtot/s)
    both_rv = np.isfinite(rv[0]) & np.isfinite(rv[1])
    with np.errstate(invalid='ignore'):
        unb = both_rv & (np.abs(rv[0] - rv[1])
                         > ESC*vc + 3*np.hypot(erv[0], erv[1]))
    # colour-magnitude ridge of the sample
    mg = tuple(f8(d['phot_g_mean_mag' + c])[rows_k]
               + 5*np.log10(np.maximum(f8(d['parallax' + c])[rows_k], 1e-6))
               - 10 for c in ('1', '2'))
    col = tuple(np.where(np.abs(x) < 50, x, np.nan)   # null is 1e20
                for x in (f8(d['bp_rp1'])[rows_k], f8(d['bp_rp2'])[rows_k]))
    ca, ma = np.concatenate(col), np.concatenate(mg)
    fin = np.isfinite(ca) & np.isfinite(ma)
    ed = np.arange(np.floor(ca[fin].min()*10)/10, ca[fin].max() + 0.1, 0.1)
    kb = np.digitize(ca[fin], ed)
    cen, rid = [], []
    for i in range(1, len(ed)):
        m = kb == i
        if m.sum() >= 20:
            cen.append(0.5*(ed[i - 1] + ed[i]))
            rid.append(np.median(ma[fin][m]))
    off = tuple(mg[j] - np.interp(col[j], cen, rid) for j in (0, 1))
    with np.errstate(invalid='ignore'):
        cmd_ok = tuple(np.isfinite(off[j]) & (off[j] >= -CMD_UP)
                       for j in (0, 1))
    # proper motion stable between the releases
    chi = []
    for j, c in ((0, '1'), (1, '2')):
        da = pmEc['pmra' + c][rows_k] - f8(pm0['pmra' + c][rows_k])
        dd = pmEc['pmdec' + c][rows_k] - f8(pm0['pmdec' + c][rows_k])
        ea, ed_ = f8(d['pmra_error' + c])[rows_k], f8(d['pmdec_error' + c])[rows_k]
        ce = f8(d['pmra_pmdec_corr' + c])[rows_k]
        xa, xd = BLD._f64(A['pmra_error'])[cp[j]], BLD._f64(A['pmdec_error'])[cp[j]]
        cx = BLD._f64(A['pmra_pmdec_corr'])[cp[j]]
        c11, c22, c12 = ea**2 - xa**2, ed_**2 - xd**2, ce*ea*ed_ - cx*xa*xd
        okc = (c11 > 0) & (c22 > 0) & (c11*c22 - c12**2 > 0)
        c11 = np.where(okc, c11, ea**2)
        c22 = np.where(okc, c22, ed_**2)
        c12 = np.where(okc, c12, ce*ea*ed_)
        det = c11*c22 - c12**2
        chi.append((c22*da**2 - 2*c12*da*dd + c11*dd**2)/det)
    refm = [single[j] & (ruE[j] < RUWE_MAX) & (ruD[j] < RUWE_MAX)
            for j in (0, 1)]
    kchi = np.median(np.concatenate([chi[0][refm[0]], chi[1][refm[1]]]))/1.3863
    pm_ok = tuple(chi[j]/kchi <= CHI_MAX for j in (0, 1))
    sig18 = f8(d['Sigma18'])[rows_k]

    def both(t):
        return t[0] & t[1]
    cuts = [
        ('no companion label', ~flag),
        ('3 arcsec apart, not blended', (theta >= THETA_MIN)
         & ~bad2[0] & ~bad2[1]),
        ('RUWE below 1.2', both(tuple((ruE[j] < RUWE_MAX)
                                      & (ruD[j] < RUWE_MAX) for j in (0, 1)))),
        ('image shape', both(tuple(
            ~(mpE[j] > MP_MAX) & ~(haE[j] >= HA_MAX) & ~(mpD[j] > MP_MAX)
            & ~(haD[j] >= HA_MAX) for j in (0, 1)))),
        ('spectroscopy', ~rvbad[0] & ~rvbad[1] & ~unb),
        ('colour-magnitude', both(cmd_ok)),
        ('stable proper motion', both(pm_ok)),
        ('quiet sky', sig18 <= np.median(sig18))]
    P()
    P("B. LADDER OF CUMULATIVE CUTS: pairs at 0.2-2 kAU, at 6-30 kAU | ratio "
      "on DR4 | ratio on EDR3")
    P(f"  (DR4 ipd_frac_multi_peak read as "
      f"{'percent' if mp_scale == 1.0 else 'a fraction'}; chi-square of the "
      f"proper-motion difference rescaled by {kchi:.3f}; ridge of the "
      f"colour-magnitude diagram from {len(cen)} colour bins; median Sigma18 "
      f"{np.median(sig18):.1f})")
    g = allp.copy()
    rung = {0: g.copy()}
    lad = {}
    for i, (name, p) in enumerate([('all kept pairs', allp)] + cuts):
        g = g & p
        rung[i] = g.copy()
        lad[i] = (LS.ratio(vD, g & a0, g & w0), LS.ratio(vE, g & a0, g & w0))
        P(f"  {i} {name:<28} {int((g & a0).sum()):>5} {int((g & w0).sum()):>5}"
          f" | {lad[i][0][1]} | {lad[i][1][1]}")
        P("      medians at 0.2-2 / 6-30 kAU: total mass "
          + ' / '.join(f"{np.median(mtot[g & m]):.2f}" for m in (a0, w0))
          + " Msun, distance "
          + ' / '.join(f"{np.median(1000.0/plx[g & m]):.0f}" for m in (a0, w0))
          + " pc, DR4 velocity error "
          + ' / '.join(f"{np.median(D1['sig_O'][g & m]):.4f}"
                       for m in (a0, w0)) + " km/s")
    P("  every cut alone on the unflagged pairs (DR4): removed pairs, share "
      "| median of removed over kept at 0.2-2 / 2-6 / 6-30 kAU (removed "
      "pairs per bin) | ratio of the kept")
    base = ~flag
    alone = {}
    for name, p in cuts[1:]:
        rm, kp = base & ~p, base & p
        q = []
        for b in BINS:
            r_, k_ = rm & sel(b), kp & sel(b)
            q.append((np.median(vD[r_])/np.median(vD[k_]) if r_.sum() >= 5
                      else float('nan'), int(r_.sum())))
        alone[name] = q
        P(f"    {name:<28} {int(rm.sum()):>5} {rm.sum()/base.sum():.3f} | "
          + ' '.join(f"{x:.3f} ({k})" for x, k in q)
          + f" | {LS.ratio(vD, kp & a0, kp & w0)[1]}")
    r6 = lad[6][0][0]
    stm.append(f"(B1) rung 6 on DR4: {r6:.4f}; below 1.0406 -> "
               f"{'HIT' if r6 < 1.0406 else 'MISSED'}; above 1.02 -> "
               f"{'HIT' if r6 > 1.02 else 'MISSED'}")
    w8 = width(lad[8][0][1])
    stm.append(f"(B2) rung 8 on DR4: interval {w8:.4f} wide; wider than 0.07 "
               f"-> {'HIT' if w8 > 0.07 else 'MISSED'}")
    stm.append("(B3) removed over kept at 6-30 kAU, larger than 1: "
               + '; '.join(
                   f"{nm} {alone[nm][2][0]:.3f} -> "
                   f"{'HIT' if alone[nm][2][0] > 1 else 'MISSED'}"
                   for nm in ('RUWE below 1.2', 'image shape', 'spectroscopy',
                              'colour-magnitude', 'stable proper motion',
                              'quiet sky')))

    # ---------------------------------------------------------------- C
    P()
    P("C. QUANTILES, DISTANCE, MASS (DR4 velocities)")
    resC = {}
    for gn, g in (('unflagged pairs', ~flag), ('pairs of rung 6', rung[6])):
        P(f"  {gn}: {int((g & a0).sum())} pairs at 0.2-2 kAU, "
          f"{int((g & w0).sum())} at 6-30 kAU")
        for q in (25, 50, 75, 90):
            resC[(gn, q)] = qratio(vD, g & a0, g & w0, q)
            P(f"    ratio at the {q}th percentile: {resC[(gn, q)][1]}")
        P("    share above 1.414: "
          + ', '.join(f"{b[0]}-{b[1]} kAU {np.mean(vD[g & sel(b)] > ESC):.4f}"
                      for b in BINS))
        dist = 1000.0/plx
        for nm, x in (('distance', dist), ('total mass', mtot)):
            md = np.median(x[g])
            lo, hi = g & (x <= md), g & (x > md)
            resC[(gn, nm)] = (LS.ratio(vD, lo & a0, lo & w0),
                              LS.ratio(vD, hi & a0, hi & w0))
            P(f"    {nm}, median {md:.2f}: lower half "
              f"{int((lo & a0).sum())}/{int((lo & w0).sum())} pairs "
              f"{resC[(gn, nm)][0][1]}; upper half "
              f"{int((hi & a0).sum())}/{int((hi & w0).sum())} pairs "
              f"{resC[(gn, nm)][1][1]}")
    q25, q75 = resC[('unflagged pairs', 25)][0], resC[('unflagged pairs', 75)][0]
    stm.append(f"(C1) unflagged pairs: ratio at the 75th percentile {q75:.4f} "
               f"against {q25:.4f} at the 25th; larger -> "
               f"{'HIT' if q75 > q25 else 'MISSED'}")
    near, far = resC[('unflagged pairs', 'distance')]
    stm.append(f"(C2) unflagged pairs: farther half {far[0]:.4f} against "
               f"nearer half {near[0]:.4f}; larger -> "
               f"{'HIT' if far[0] > near[0] else 'MISSED'}")

    # ---------------------------------------------------------------- D
    nall = len(d)

    def rv_over(vals, errs):
        o = {}
        for j, c in ((0, '1'), (1, '2')):
            for nm, x in (('radial_velocity', vals[j]),
                          ('radial_velocity_error', errs[j])):
                a = np.full(nall, np.nan)
                a[rows_k] = x
                o[nm + c] = a
        return o
    pick = lambda *nms: next(f8(d[x]) for x in nms  # noqa: E731
                             if x in d.columns.names)
    crv = tuple(pick('radial_velocity' + c, 'dr2_radial_velocity' + c)[rows_k]
                for c in ('1', '2'))
    cer = tuple(pick('radial_velocity_error' + c,
                     'dr2_radial_velocity_error' + c)[rows_k]
                for c in ('1', '2'))
    has_c = tuple(np.isfinite(x) & (np.abs(x) < 1e19) for x in crv)
    v_id = vt_of(WithRV(d, rv_over(
        tuple(np.where(has_c[j], crv[j], np.nan) for j in (0, 1)), cer)),
        keep, pm0)
    rid_ = np.abs(v_id/vD - 1)
    c6 = bool(np.max(rid_) <= 1e-9)
    anyc = has_c[0] | has_c[1]
    checks.append((f"the catalogue's own radial velocities through the "
                   f"replacement path give the velocities within 1e-9 "
                   f"(largest difference {rid_.max():.1e}; "
                   f"{int((rid_ > 1e-9).sum())} pairs above 1e-9, of which "
                   f"{int(((rid_ > 1e-9) & ~anyc).sum())} have no catalogue "
                   f"radial velocity for either star, where the loader "
                   f"reads the null value 1e20 with weight 1e-40; largest "
                   f"difference among pairs with one: "
                   f"{rid_[anyc].max():.1e})", c6))
    vR = vt_of(WithRV(d, rv_over(rv, erv)), keep, pm0)
    sh_c = np.mean(has_c[0] | has_c[1])
    sh_d = np.mean(np.isfinite(rv[0]) | np.isfinite(rv[1]))
    P()
    P("D. PERSPECTIVE TERM WITH DR4 RADIAL VELOCITIES")
    P(f"  pairs with a radial velocity for at least one star: catalogue "
      f"{sh_c:.4f}, DR4 {sh_d:.4f}; for both stars: catalogue "
      f"{np.mean(has_c[0] & has_c[1]):.4f}, DR4 {np.mean(both_rv):.4f}")
    rD = (LS.ratio(vD, a0, w0), LS.ratio(vR, a0, w0))
    P(f"  ratio, all pairs, DR4 proper motions: catalogue radial velocities "
      f"{rD[0][1]}; DR4 radial velocities {rD[1][1]}")
    P(f"  unflagged pairs: {LS.ratio(vD, ~flag & a0, ~flag & w0)[1]}; "
      f"{LS.ratio(vR, ~flag & a0, ~flag & w0)[1]}")
    P(f"  pairs of rung 6: {LS.ratio(vD, rung[6] & a0, rung[6] & w0)[1]}; "
      f"{LS.ratio(vR, rung[6] & a0, rung[6] & w0)[1]}")
    stm.append(f"(D1) share of pairs with a DR4 radial velocity for at least "
               f"one star {sh_d:.4f}; above 0.95 -> "
               f"{'HIT' if sh_d > 0.95 else 'MISSED'}; ratio changes by "
               f"{rD[1][0] - rD[0][0]:+.4f}; less than 0.010 -> "
               f"{'HIT' if abs(rD[1][0] - rD[0][0]) < 0.010 else 'MISSED'}")

    # ---------------------------------------------------------------- E
    P()
    P("E. EDR3 PROPER MOTIONS OF STARS BRIGHTER THAN G = 13 ON THE FRAME OF "
      "THE FAINT STARS (Cantat-Gaudin and Brandt 2021, Table 1)")
    P("  pairs at 0.2-2, at 6-30 kAU | EDR3 ratio as read | with the "
      "correction")
    rE = {}
    for nm, g in [('all kept pairs', allp), ('unflagged pairs', ~flag)] + cls:
        rE[nm] = (LS.ratio(vE, g & a0, g & w0), LS.ratio(vEc, g & a0, g & w0))
        P(f"  {nm:<34} {int((g & a0).sum()):>5} {int((g & w0).sum()):>5} | "
          f"{rE[nm][0][1]} | {rE[nm][1][1]}")
    P("  the same classes on DR4 proper motions: "
      + '; '.join(f"{nm}: {LS.ratio(vD, g & a0, g & w0)[1]}"
                  for nm, g in cls))

    def slope(mask, corr):
        """least-squares slope through the origin of the EDR3 minus DR4
        proper motion on the correction, over the stars of mask"""
        num, den = [], []
        for j, c in ((0, '1'), (1, '2')):
            m = mask[j]
            da = (pmE0['pmra' + c][rows_k] - f8(pm0['pmra' + c][rows_k]))[m]
            dd = (pmE0['pmdec' + c][rows_k] - f8(pm0['pmdec' + c][rows_k]))[m]
            num.append(da*corr[j][0][m] + dd*corr[j][1][m])
            den.append(corr[j][0][m]**2 + corr[j][1][m]**2)
        num, den = np.concatenate(num), np.concatenate(den)
        rng = np.random.default_rng(11)
        bs = []
        for _ in range(400):
            i = rng.integers(0, len(num), len(num))
            bs.append(num[i].sum()/den[i].sum())
        lo, hi = np.percentile(bs, [16, 84])
        return num.sum()/den.sum(), lo, hi, len(num)
    good = tuple(single[j] & (ruE[j] < RUWE_MAX) & (ruD[j] < RUWE_MAX)
                 for j in (0, 1))
    sl = slope(tuple(good[j] & br[j] for j in (0, 1)), cor)
    cor_ctl = tuple(cgb(f8(d['ra' + c])[rows_k], f8(d['dec' + c])[rows_k],
                        np.full(n, 12.9)) for c in ('1', '2'))
    ctl = slope(tuple(good[j] & (gmag[j] >= 13.0) & (gmag[j] < 14.0)
                      for j in (0, 1)), cor_ctl)
    P(f"  slope of (EDR3 minus DR4 proper motion) on the published "
      f"correction, single stars with RUWE below 1.2: brighter than 13: "
      f"{sl[0]:.3f} ({sl[1]:.3f}-{sl[2]:.3f}), {sl[3]} stars; control at 13 "
      f"to 14 with the last row of the table: {ctl[0]:.3f} "
      f"({ctl[1]:.3f}-{ctl[2]:.3f}), {ctl[3]} stars")
    e0, e1 = rE['all kept pairs'][0][0], rE['all kept pairs'][1][0]
    stm.append(f"(E1) EDR3, all pairs: {e1:.4f} with the correction against "
               f"{e0:.4f}; lower -> {'HIT' if e1 < e0 else 'MISSED'}; by more "
               f"than 0.004 -> {'HIT' if e0 - e1 > 0.004 else 'MISSED'}")
    stm.append(f"(E2) slope {sl[0]:.3f}; between 0.5 and 1.5 -> "
               f"{'HIT' if 0.5 < sl[0] < 1.5 else 'MISSED'}")

    # ---------------------------------------------------------------- F
    if follow:
        P()
        P("F. FOLLOW-UP TABLES of the second addition of 2026-12-11 (written "
          "after tables A to E were read), unflagged pairs")
        g2 = np.concatenate(gmag)
        gb = np.clip(np.floor(g2), 8, 16).astype(int)

        def pairstat(h1, h2):
            """the larger of the two stars' ranks (0 to 1) of h among the
            stars of the same 1-mag bin in G; NaN if one is null"""
            h = np.concatenate([h1, h2])
            r = np.full(len(h), np.nan)
            for b in np.unique(gb):
                m = (gb == b) & np.isfinite(h)
                if m.sum():
                    r[m] = (np.argsort(np.argsort(h[m])) + 0.5)/m.sum()
            return np.maximum(r[:n], r[n:])
        base = ~flag
        HD, HE = pairstat(haD[0], haD[1]), pairstat(haE[0], haE[1])
        P(f"  pairs with the DR4 harmonic amplitude of both stars: "
          f"{int((base & np.isfinite(HD)).sum())} of {int(base.sum())}; "
          f"EDR3: {int((base & np.isfinite(HE)).sum())}")

        def parts(x, g, k):
            m = g & np.isfinite(x)
            e = np.percentile(x[m], [100.0*i/k for i in range(1, k)])
            lo = np.concatenate([[-np.inf], e])
            hi = np.concatenate([e, [np.inf]])
            return [m & (x > lo[i]) & (x <= hi[i]) for i in range(k)]

        def row(name, g):
            rd, re_ = LS.ratio(vD, g & a0, g & w0), LS.ratio(vE, g & a0, g & w0)
            P(f"    {name:<34} {int((g & a0).sum()):>5} "
              f"{int((g & w0).sum()):>5} | {rd[1]} | {re_[1]} | "
              + ' / '.join(f"{np.median(mtot[g & m]):.2f}" for m in (a0, w0))
              + " Msun, "
              + ' / '.join(f"{np.median(1000.0/plx[g & m]):.0f}"
                           for m in (a0, w0)) + " pc")
            return rd[0], re_[0]
        hdr = ("pairs at 0.2-2, at 6-30 kAU | ratio on DR4 | ratio on EDR3 | "
               "median total mass and distance in the two bins")
        resF = {}
        for nm, H in (('DR4', HD), ('EDR3', HE)):
            P(f"  F1 ({nm}). thirds of the pair's rank in the {nm} harmonic "
              f"amplitude at fixed magnitude: {hdr}")
            for i, g in enumerate(parts(H, base, 3)):
                resF[(nm, i)] = row(('lowest', 'middle', 'highest')[i]
                                    + ' third', g)
        P(f"  F2. magnitude classes, lower and upper half of the DR4 rank: "
          f"{hdr}")
        for cn, cm in cls:
            for i, g in enumerate(parts(HD, base & cm, 2)):
                resF[(cn, i)] = row(f"{cn[:22]}, {('lower', 'upper')[i]}", g)
        dg = np.abs(gmag[0] - gmag[1])
        P(f"  F3. thirds of the magnitude difference of the two stars: {hdr}")
        for i, g in enumerate(parts(dg, base, 3)):
            resF[('dG', i)] = row(('most alike', 'middle', 'most unlike')[i]
                                  + f" (median {np.median(dg[g]):.2f} mag)", g)
        dist = 1000.0/plx
        md = np.median(dist[base])
        P(f"  F4. nearer and farther half (median {md:.1f} pc), lower and "
          f"upper half of the DR4 rank: {hdr}")
        for dn, dm in (('nearer', dist <= md), ('farther', dist > md)):
            for i, g in enumerate(parts(HD, base & dm, 2)):
                resF[(dn, i)] = row(f"{dn}, {('lower', 'upper')[i]}", g)
        hit = lambda c: 'HIT' if c else 'MISSED'  # noqa: E731
        stm.append(f"(F1) DR4 amplitude, DR4 velocities: highest third "
                   f"{resF[('DR4', 2)][0]:.4f} against lowest "
                   f"{resF[('DR4', 0)][0]:.4f}; larger -> "
                   f"{hit(resF[('DR4', 2)][0] > resF[('DR4', 0)][0])}; lowest "
                   f"below 1.03 -> {hit(resF[('DR4', 0)][0] < 1.03)}")
        stm.append(f"(F1b) EDR3 amplitude, DR4 velocities: highest third "
                   f"{resF[('EDR3', 2)][0]:.4f} against lowest "
                   f"{resF[('EDR3', 0)][0]:.4f}; larger -> "
                   f"{hit(resF[('EDR3', 2)][0] > resF[('EDR3', 0)][0])}")
        k = sum(resF[(cn, 1)][0] > resF[(cn, 0)][0] for cn, _ in cls)
        stm.append(f"(F2) magnitude classes in which the upper half has the "
                   f"larger ratio (DR4): {k} of 3; all three -> {hit(k == 3)}; "
                   f"at least two -> {hit(k >= 2)}")
        stm.append(f"(F3) most alike {resF[('dG', 0)][0]:.4f} against most "
                   f"unlike {resF[('dG', 2)][0]:.4f} (DR4); larger -> "
                   f"{hit(resF[('dG', 0)][0] > resF[('dG', 2)][0])}")
        stm.append(f"(F4) farther half: upper half of the rank "
                   f"{resF[('farther', 1)][0]:.4f} against lower "
                   f"{resF[('farther', 0)][0]:.4f} (DR4); larger -> "
                   f"{hit(resF[('farther', 1)][0] > resF[('farther', 0)][0])}")

    # ---------------------------------------------------------------- G
    if follow and twins:
        gam = D1['gam_d']

        def med(x):
            rng = np.random.default_rng(11)
            r = [np.median(rng.choice(x, len(x))) for _ in range(400)]
            lo, hi = np.percentile(r, [16, 84])
            return f"{np.median(x):.4f} ({lo:.4f}-{hi:.4f})"
        P()
        P("G. THIRDS OF THE MAGNITUDE DIFFERENCE, numerator and denominator "
          "(third addition of 2026-12-11), unflagged pairs: per bin pairs | "
          "median scaled velocity on DR4 | on EDR3 | median angle between "
          "separation and relative velocity on DR4 [deg]")
        resG = {}
        for i, g in enumerate(parts(dg, base, 3)):
            P(f"  {('most alike', 'middle', 'most unlike')[i]} (median "
              f"{np.median(dg[g]):.2f} mag)")
            for b in BINS:
                m = g & sel(b)
                resG[(i, b)] = (np.median(vD[m]), np.median(gam[m]))
                P(f"    {b[0]:>4}-{b[1]:<3} {int(m.sum()):>5} | {med(vD[m])} "
                  f"| {med(vE[m])} | {med(gam[m])}")
        c_ = [resG[(i, CLOSE)][0] for i in range(3)]
        w_ = [resG[(i, WIDE)][0] for i in range(3)]
        a_ = [resG[(i, CLOSE)][1] for i in range(3)]
        hit = lambda c: 'HIT' if c else 'MISSED'  # noqa: E731
        stm.append(f"(G1) median scaled velocity at 0.2-2 kAU: most alike "
                   f"{c_[0]:.4f}, others {c_[1]:.4f}, {c_[2]:.4f}; lower than "
                   f"both -> {hit(c_[0] < min(c_[1:]))}")
        stm.append(f"(G2) at 6-30 kAU: most alike {w_[0]:.4f}, others "
                   f"{w_[1]:.4f}, {w_[2]:.4f}; not more than 5 percent above "
                   f"the larger -> {hit(w_[0] <= 1.05*max(w_[1:]))}")
        stm.append(f"(G3) median angle at 0.2-2 kAU: most alike {a_[0]:.2f}, "
                   f"others {a_[1]:.2f}, {a_[2]:.2f} deg; lower than both -> "
                   f"{hit(a_[0] < min(a_[1:]))}")

    P()
    P("STATEMENTS of the dated addition (calcs/dr4_t3_spec_D.md), computed "
      "here")
    for x in stm:
        P("  " + x)
    P()
    P("CHECKS")
    for name, c in checks:
        P(f"  {name}: {'PASS' if c else 'FAIL'}")
    allok = all(c for _, c in checks)
    P(f"checks of this script: {'PASS' if allok else 'FAIL'}")
    io.open(outpath, 'w', encoding='utf-8', newline='\n').write(
        '\n'.join(L_) + '\n')
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main())
