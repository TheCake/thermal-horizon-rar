"""WX looks after WB5, step N: the noise of the kept pairs measured without
any model of the orbits (plan of the WX looks, items N-a to N-d).

Modes (any directory; paths are relative to the repository root):
  na              proper motions of the two releases: D = (mu1 - mu2)_DR4 -
                  (mu1 - mu2)_EDR3, whitened with W = C_E - C_D
  nb <pull dir>   DR4 parallaxes and errors from <pull dir>/pull.csv
                  (columns star, source_id, parallax, parallax_error,
                  astrometric_excess_noise, ipd_frac_multi_peak,
                  ipd_gof_harmonic_amplitude, ipd_frac_odd_win,
                  blended_transits, matched_transits, tentative_parallax_bias;
                  star = 2*pair + 0/1)
  nc              the same parallax statistic on EDR3 values (check of the
                  method)
  nd              companion flags of DR4 (astrometry_origin): counts
  selftest        synthetic pairs only: the interpretation table of na, the
                  outlier test, the depth test of nc, the truncation table
Each mode writes data/dr4_wx_noise_<mode>.txt and refuses to overwrite an
existing record unless --force is given. Every record starts with the UTC
time read from the clock, the SHA-256 of this program and of every input.

Statistics (one function, widths()): for a standardized component z the
median, the robust width 1.4826 * median(|z - median(z)|), its bootstrap
standard error (500 resamples of the pairs of the slice, generator seed
SEED, the same resample indices for every component of a slice), the share
of pairs with |z| > 3 (raw z, not re-centred).
"""
import datetime
import hashlib
import io
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import dr4_wx_common as WX                                     # noqa: E402

SEED = 20261222
NBOOT = 500
MAD_K = 1.4826
THETA_EDGES = (0.0, 2.0, 4.0, 10.0, 30.0, np.inf)       # arcsec, plan N-a
GFAINT_EDGES = (-np.inf, 13.0, 15.0, 17.0, np.inf)       # EDR3 G of the fainter star
G_SPLIT = 13.0                                          # both brighter / both fainter / one each
SBIN_NAMES = ('0.2-2 kAU', '2-6 kAU', '6-20 kAU', '20-50 kAU')
R_MAIN = 0.3                                            # depth ratio cut, plan N-b
R_EDGES = (0.0, 0.1, 0.3, 1.0, 3.0, np.inf)
# nb quality classes, per pair the LARGER value of the two stars
AEN_EDGES = (0.2,)          # astrometric_excess_noise [mas]: zero (== 0), low (0 < x <= 0.2), high (> 0.2)
MP_EDGES = (10.0,)          # ipd_frac_multi_peak [per cent]: zero (== 0), low (1..10), high (> 10)
EPOCH_GAP_YR = 1.5          # DR4 ref epoch 2017.5 minus EDR3 2016.0 (dr4_wx_common check prints both)
AU_KM = 1.495978707e8
YR_S = 3.15576e7
PC_AU = 206264.806
PULL_COLS = ('star', 'source_id', 'parallax', 'parallax_error', 'astrometric_excess_noise',
             'ipd_frac_multi_peak', 'ipd_gof_harmonic_amplitude', 'ipd_frac_odd_win',
             'blended_transits', 'matched_transits', 'tentative_parallax_bias')


# ------------------------------------------------------------ record
class Rec:
    def __init__(self, mode, force):
        self.path = os.path.join(ROOT, 'data', f'dr4_wx_noise_{mode}.txt')
        self.rel = f'data/dr4_wx_noise_{mode}.txt'
        if os.path.exists(self.path) and not force:
            raise SystemExit(f'STOP: {self.rel} exists; give --force to overwrite')
        self.lines = []

    def __call__(self, s=''):
        print(s, flush=True)
        self.lines.append(s)

    def close(self):
        self('end UTC (clock): ' + utc())
        with io.open(self.path, 'w', encoding='ascii', newline='\n') as f:
            f.write('\n'.join(self.lines) + '\n')
        print('written', self.rel)


def utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def header(R, mode, extra=()):
    R(f'dr4_wx_noise.py mode {mode}')
    R('start UTC (clock): ' + utc())
    R('sha256 program calcs/dr4_wx_noise.py ' + WX.sha256_file(os.path.abspath(__file__)))
    R('sha256 program calcs/dr4_wx_common.py ' + WX.sha256_file(os.path.abspath(WX.__file__)))
    for rel in list(WX.input_files()) + list(extra):
        R(f'sha256 input {rel} ' + WX.sha256_file(os.path.join(ROOT, rel)))


# ------------------------------------------------------------ statistics
def _madw(z, axis=-1):
    m = np.median(z, axis=axis, keepdims=True)
    return np.squeeze(m, axis), MAD_K*np.median(np.abs(z - m), axis=axis)


def widths(Z, seed=SEED, nboot=NBOOT):
    """Z: (k, N) standardized components of one slice -> dict of arrays
    (k,): n, med, w, se, beyond3"""
    Z = np.asarray(Z, dtype=np.float64)
    n = Z.shape[1]
    if n == 0:
        nan = np.full(Z.shape[0], np.nan)
        return dict(n=0, med=nan, w=nan, se=nan, b3=nan)
    med, w = _madw(Z)
    se = np.full(Z.shape[0], np.nan)
    if n >= 5:
        rng = np.random.default_rng(seed)
        bw = []
        step = max(1, int(2e6 // max(n, 1)))
        done = 0
        while done < nboot:
            b = min(step, nboot - done)
            idx = rng.integers(0, n, size=(b, n))
            bw.append(_madw(Z[:, idx])[1])          # (k, b)
            done += b
        se = np.std(np.concatenate(bw, axis=1), axis=1, ddof=1)
    b3 = np.mean(np.abs(Z) > 3.0, axis=1) if n else np.full(Z.shape[0], np.nan)
    return dict(n=n, med=med, w=w, se=se, b3=b3)


def chol_whiten(Dv, W):
    """Dv (N,2), W (N,2,2) -> (z (N,2), pd (N,) bool); z by the lower
    Cholesky factor of W: z1 = D1/a, z2 = (D2 - b z1)/c"""
    a2 = W[:, 0, 0]
    det = W[:, 0, 0]*W[:, 1, 1] - W[:, 0, 1]*W[:, 1, 0]
    pd = (a2 > 0) & (det > 0) & np.isfinite(det)
    z = np.full(Dv.shape, np.nan)
    a = np.sqrt(a2[pd]); b = W[pd, 1, 0]/a; c = np.sqrt(W[pd, 1, 1] - b*b)
    z[pd, 0] = Dv[pd, 0]/a
    z[pd, 1] = (Dv[pd, 1] - b*z[pd, 0])/c
    return z, pd


def na_components(Dv, W, pa):
    """the four standardized components of na: whitened z1, z2 and D along
    and across the separation each over the root of its rotated variance"""
    z, pd = chol_whiten(Dv, W)
    Dr = WX.rot_to_sep(Dv, pa)
    Wr = WX.rot_to_sep(W, pa)
    zp = np.full(len(Dv), np.nan); zq = np.full(len(Dv), np.nan)
    zp[pd] = Dr[pd, 0]/np.sqrt(Wr[pd, 0, 0])
    zq[pd] = Dr[pd, 1]/np.sqrt(Wr[pd, 1, 1])
    return np.stack([z[:, 0], z[:, 1], zp, zq]), pd


# ------------------------------------------------------------ slices
def slices(Pd):
    """(name, mask) in the order of the plan, then the two-way table"""
    th = Pd['theta_arcsec']
    gf = np.maximum(Pd['g1_e'], Pd['g2_e'])
    out = [('all', np.ones(len(th), bool))]
    for lo, hi in zip(THETA_EDGES[:-1], THETA_EDGES[1:]):
        out.append((f'theta {lo:g}-{hi:g} arcsec', (th >= lo) & (th < hi)))
    for lo, hi in zip(GFAINT_EDGES[:-1], GFAINT_EDGES[1:]):
        out.append((f'G fainter {lo:g}-{hi:g}', (gf >= lo) & (gf < hi)))
    b1, b2 = Pd['g1_e'] < G_SPLIT, Pd['g2_e'] < G_SPLIT
    out += [('both G<13', b1 & b2), ('both G>=13', ~b1 & ~b2), ('one each side of 13', b1 ^ b2)]
    for q in range(4):
        out.append((f'stratum {q}', Pd['stratum'] == q))
    for b in range(4):
        out.append((f'sbin {b} ({SBIN_NAMES[b]})', Pd['sbin'] == b))
    for q in range(4):
        for b in range(4):
            out.append((f'stratum {q} x sbin {b}', (Pd['stratum'] == q) & (Pd['sbin'] == b)))
    return out


def sets(Pd):
    th4 = Pd['theta_arcsec'] > 4.0
    nf = ~Pd['flag_comp']
    return [('SET all pairs', np.ones(len(th4), bool)), ('SET theta > 4 arcsec', th4),
            ('SET without flag_comp', nf), ('SET without flag_comp, theta > 4 arcsec', nf & th4)]


def table(R, Pd, Z, base, names, extra=None):
    """one block per set: every slice with N and, per component, median,
    width, bootstrap s.e., share beyond 3; extra = (name, array) column of
    a per-slice median"""
    for sname, smask in sets(Pd):
        R('')
        R(f'{sname}' + (f' and {base[0]}' if base else ''))
        hdr = 'slice'.ljust(34) + 'N'.rjust(7)
        for nm in names:
            hdr += f' | {nm}: med   width  se     >3'
        if extra:
            hdr += f' | median {extra[0]}'
        R(hdr)
        for name, m in slices(Pd):
            mm = smask & m & (base[1] if base else True)
            mm = mm & np.all(np.isfinite(Z), axis=0)
            s = widths(Z[:, mm])
            line = name.ljust(34) + f'{s["n"]:7d}'
            for k in range(Z.shape[0]):
                line += f' | {s["med"][k]:+.3f} {s["w"][k]:.3f} {s["se"][k]:.3f} {s["b3"][k]:.4f}' if s['n'] else ' |   -'
            if extra:
                line += f' | {np.median(extra[1][mm]):.3f}' if s['n'] else ' | -'
            R(line)


# ------------------------------------------------------------ modes
def mode_na(R):
    Pd = WX.load_pairs()
    header(R, 'na')
    R('D = (mu1 - mu2)_DR4 - (mu1 - mu2)_EDR3 [mas/yr, (east, north); pmra = mu_alpha* in both]')
    R('W = C_E - C_D (dr4_wx_common.pm_cov; each star its pmra-pmdec correlation; stars independent)')
    rd = np.stack([Pd['pmra1_d'] - Pd['pmra2_d'], Pd['pmdec1_d'] - Pd['pmdec2_d']], 1)
    re = np.stack([Pd['pmra1_e'] - Pd['pmra2_e'], Pd['pmdec1_e'] - Pd['pmdec2_e']], 1)
    Dv = rd - re
    W = WX.pm_cov(Pd, 'e') - WX.pm_cov(Pd, 'd')
    Z, pd = na_components(Dv, W, Pd['pa_deg'])
    R(f'pairs {len(pd)}; W not positive definite: {int((~pd).sum())} (left out)')
    for b in range(4):
        m = (Pd['sbin'] == b)
        R(f'  sbin {b}: W not positive definite {int((~pd & m).sum())} of {int(m.sum())}')
    R('components: z1, z2 = Cholesky-whitened (east first); par, perp = D along / across the separation '
      '(pa_deg, star 1 to star 2) over the root of its rotated variance')
    # expected change of the relative velocity over the epoch gap from the
    # orbit's own acceleration, v_c^2/s (an upper scale: the true separation
    # is >= the projected one), in units of the formal error of D along the
    # separation
    acc = Pd['vc_kms']**2/(Pd['s_kau']*1e3*AU_KM)                 # km/s per s
    dv = acc*EPOCH_GAP_YR*YR_S                                     # km/s
    dmu = dv*Pd['plx']/WX.K474                                     # mas/yr
    Wr = WX.rot_to_sep(W, Pd['pa_deg'])
    sig_par = np.sqrt(np.where(pd, Wr[:, 0, 0], np.nan))
    R('')
    R(f'orbit acceleration over {EPOCH_GAP_YR} yr: v_c^2/s * {EPOCH_GAP_YR} yr in units of the formal error of D along the separation')
    for b in range(4):
        m = (Pd['sbin'] == b) & pd
        r = dmu[m]/sig_par[m]
        R(f'  sbin {b} ({SBIN_NAMES[b]}): N {int(m.sum())}  median {np.median(r):.4f}  90th pct {np.percentile(r, 90):.4f}  max {np.max(r):.4f}')
    table(R, Pd, Z, None, ('z1', 'z2', 'par', 'perp'))
    R.close()


def depth_ratio(plx, s_kau, e1, e2):
    """r = expected parallax difference for a line-of-sight offset equal to
    the projected separation, over the formal error of the difference.
    p [mas] = 1000/d [pc] -> dp = 1000 dd/d^2 = p^2 dd/1000 (p in mas, dd in
    pc). With dd = s_pc = s_kau*1000/206264.806: dp = p^2 s_pc/1000 mas."""
    s_pc = s_kau*1e3/PC_AU
    return plx**2*s_pc/1000.0/np.sqrt(e1**2 + e2**2)


def parallax_block(R, Pd, p1, p2, e1, e2, label, extra_classes=()):
    z = (p1 - p2)/np.sqrt(e1**2 + e2**2)
    r = depth_ratio(Pd['plx'], Pd['s_kau'], e1, e2)
    R(f'z = (plx1 - plx2)/sqrt(e1^2 + e2^2) with {label}; depth ratio r = plx^2 * s_pc/1000 / sqrt(e1^2 + e2^2)')
    R(f'finite z: {int(np.isfinite(z).sum())} of {len(z)}')
    R('')
    R('width against r (all pairs, then without flag_comp and theta > 4 arcsec):')
    for nm, base in (('all', np.ones(len(z), bool)), ('no flag_comp, theta > 4', ~Pd['flag_comp'] & (Pd['theta_arcsec'] > 4))):
        for lo, hi in zip(R_EDGES[:-1], R_EDGES[1:]):
            m = base & (r >= lo) & (r < hi) & np.isfinite(z)
            s = widths(z[None, m])
            R(f'  {nm:24s} r {lo:g}-{hi:g}: N {s["n"]:6d}' + (f'  med {s["med"][0]:+.3f} width {s["w"][0]:.3f} se {s["se"][0]:.3f} >3 {s["b3"][0]:.4f}' if s['n'] else ''))
    for cname, cls in extra_classes:
        R('')
        R(f'width in classes of {cname} (r < {R_MAIN}, all pairs):')
        for nm, m0 in cls:
            m = m0 & (r < R_MAIN) & np.isfinite(z)
            s = widths(z[None, m])
            R(f'  {nm:28s} N {s["n"]:6d}' + (f'  med {s["med"][0]:+.3f} width {s["w"][0]:.3f} se {s["se"][0]:.3f} >3 {s["b3"][0]:.4f}' if s['n'] else ''))
    R('')
    R(f'MAIN: slices on pairs with r < {R_MAIN}')
    table(R, Pd, z[None, :], (f'r < {R_MAIN}', r < R_MAIN), ('z',))
    R('')
    R('slices on all pairs (any r), with the median r per slice')
    table(R, Pd, z[None, :], None, ('z',), extra=('r', r))
    return z, r


def mode_nc(R):
    Pd = WX.load_pairs()
    header(R, 'nc')
    R('NOTE: list v4 was cut on |plx1 - plx2| < 3*hypot(errors) in EDR3 (its header line 2): z_E is truncated at 3 '
      'by construction; the selftest prints the MAD width of a truncated normal for the reading')
    parallax_block(R, Pd, Pd['plx1_e'], Pd['plx2_e'], Pd['eplx1_e'], Pd['eplx2_e'], 'EDR3 parallaxes and errors')
    R.close()


def read_pull_csv(path):
    import csv
    rows = list(csv.DictReader(io.open(path, encoding='utf-8')))
    miss = [c for c in PULL_COLS if c not in rows[0]]
    if miss:
        raise SystemExit(f'STOP: pull.csv lacks columns {miss}')

    def f(x):
        try:
            return float(x)
        except ValueError:
            return np.nan
    out = {c: np.array([f(r[c]) for r in rows]) for c in PULL_COLS if c not in ('star', 'source_id')}
    out['star'] = np.array([int(r['star']) for r in rows], dtype=np.int64)
    out['source_id'] = np.array([int(r['source_id']) for r in rows], dtype=np.int64)
    return out


def classes3(x, hi, zero_name, unit):
    return [(f'zero ({zero_name} == 0)', x == 0), (f'low (0 < x <= {hi:g} {unit})', (x > 0) & (x <= hi)),
            (f'high (x > {hi:g} {unit})', x > hi), ('not finite', ~np.isfinite(x))]


def mode_nb(R, pdir):
    Pd = WX.load_pairs()
    rel = os.path.relpath(os.path.join(os.path.abspath(pdir), 'pull.csv'), ROOT).replace(os.sep, '/')
    header(R, 'nb', extra=(rel,))
    U = read_pull_csv(os.path.join(ROOT, rel))
    key = {}
    for j, (s, i) in enumerate(zip(U['star'], U['source_id'])):
        if (int(s), int(i)) in key:
            raise SystemExit('STOP: pull.csv has a (star, source_id) twice')
        key[(int(s), int(i))] = j
    p = Pd['pair']
    J = {}
    for c in '12':
        st = 2*p + (0 if c == '1' else 1)
        J[c] = np.array([key.get((int(a), int(b)), -1) for a, b in zip(st, Pd[f'source_id{c}_d'])])
    nmiss = int(sum((J[c] < 0).sum() for c in '12'))
    R(f'pull.csv rows {len(U["star"])}; kept stars not found: {nmiss}')
    have = (J['1'] >= 0) & (J['2'] >= 0)
    g = lambda nm, c: np.where(J[c] >= 0, U[nm][np.maximum(J[c], 0)], np.nan)  # noqa: E731
    p1, p2 = g('parallax', '1'), g('parallax', '2')
    e1, e2 = g('parallax_error', '1'), g('parallax_error', '2')
    diff = np.concatenate([np.abs(p1 - Pd['plx1_d'])[have], np.abs(p2 - Pd['plx2_d'])[have]])
    R(f'pulled parallax vs pull B parallax on disk: stars differing by more than 1e-9 mas: {int((diff > 1e-9).sum())} '
      f'of {diff.size}; max difference {np.nanmax(diff):.3e} mas')
    aen = np.fmax(g('astrometric_excess_noise', '1'), g('astrometric_excess_noise', '2'))
    mp = np.fmax(g('ipd_frac_multi_peak', '1'), g('ipd_frac_multi_peak', '2'))
    R(f'classes per pair by the larger value of the two stars: astrometric_excess_noise thresholds 0 and {AEN_EDGES[0]} mas; '
      f'ipd_frac_multi_peak thresholds 0 and {MP_EDGES[0]} per cent')
    z, r = parallax_block(R, Pd, p1, p2, e1, e2, 'DR4 parallaxes and errors (pull.csv)',
                          extra_classes=(('astrometric_excess_noise', classes3(aen, AEN_EDGES[0], 'AEN', 'mas')),
                                         ('ipd_frac_multi_peak', classes3(mp, MP_EDGES[0], 'multi peak', 'per cent'))))
    b1, b2 = g('tentative_parallax_bias', '1'), g('tentative_parallax_bias', '2')
    zb = ((p1 - np.nan_to_num(b1)) - (p2 - np.nan_to_num(b2)))/np.sqrt(e1**2 + e2**2)
    R('')
    R('with tentative_parallax_bias subtracted from each parallax (0 where not finite):')
    for nm, m0 in (('r < 0.3', r < R_MAIN), ('r < 0.3, theta > 4, no flag_comp', (r < R_MAIN) & (Pd['theta_arcsec'] > 4) & ~Pd['flag_comp'])):
        m = m0 & np.isfinite(zb)
        s = widths(zb[None, m])
        R(f'  {nm:36s} N {s["n"]:6d}  med {s["med"][0]:+.3f} width {s["w"][0]:.3f} se {s["se"][0]:.3f}')
    R(f'stars with a finite tentative_parallax_bias: {int(np.isfinite(b1).sum() + np.isfinite(b2).sum())}')
    R.close()


def mode_nd(R):
    Pd = WX.load_pairs()
    header(R, 'nd')
    R(f'flag_comp = either star has an astrometry_origin starting with {WX.ORIGIN_COMP_PREFIX!r}; '
      f'flag_env = either star {WX.ORIGIN_ENV!r} (not counted as a companion)')
    R('')
    R('pairs with flag_comp / all pairs, stratum x separation bin:')
    R('stratum'.ljust(10) + ''.join(f'{SBIN_NAMES[b]:>22s}' for b in range(4)) + '                 all')
    for q in list(range(4)) + ['all']:
        mq = (Pd['stratum'] == q) if q != 'all' else np.ones(len(Pd['pair']), bool)
        line = str(q).ljust(10)
        for b in list(range(4)) + ['all']:
            m = mq & ((Pd['sbin'] == b) if b != 'all' else True)
            k, nn = int((Pd['flag_comp'] & m).sum()), int(m.sum())
            line += f'{k:>8d}/{nn:<6d}({k/max(nn, 1):.3f})'
        R(line)
    R('')
    R('flag_env pairs per separation bin: ' + ', '.join(
        f'{SBIN_NAMES[b]} {int((Pd["flag_env"] & (Pd["sbin"] == b)).sum())}/{int((Pd["sbin"] == b).sum())}' for b in range(4)))
    R('')
    R('astrometry_origin: stars, and pairs with at least one star of it')
    o = np.concatenate([Pd['origin1'], Pd['origin2']])
    for u in np.unique(o):
        R(f'  {u:28s} stars {int((o == u).sum()):6d}  pairs {int(((Pd["origin1"] == u) | (Pd["origin2"] == u)).sum()):6d}')
    R.close()


# ------------------------------------------------------------ selftest
def _synth_cov(rng, n):
    """per-star DR4 covariances and EDR3 ones (errors 1/q times larger, q in
    0.30-0.45 as DR4/EDR3 error ratios; correlations differ by up to 0.1)"""
    def cov(ea, ed, r):
        C = np.zeros((len(ea), 2, 2))
        C[:, 0, 0], C[:, 1, 1] = ea*ea, ed*ed
        C[:, 0, 1] = C[:, 1, 0] = r*ea*ed
        return C
    CD = np.zeros((n, 2, 2)); CE = np.zeros((n, 2, 2))
    for _ in range(2):
        ea = 0.02*np.exp(rng.normal(0, 0.5, n)); ed = ea*np.exp(rng.normal(0, 0.2, n))
        rd = rng.uniform(-0.5, 0.5, n)
        q = rng.uniform(0.30, 0.45, n)
        re = np.clip(rd + rng.uniform(-0.1, 0.1, n), -0.95, 0.95)
        CD += cov(ea, ed, rd); CE += cov(ea/q, ed/q, re)
    return CD, CE


def _draw(rng, C):
    """N(0, C) per row; rows with C not positive definite -> NaN"""
    det = C[:, 0, 0]*C[:, 1, 1] - C[:, 0, 1]**2
    ok = (C[:, 0, 0] > 0) & (det > 0)
    x = np.full((len(C), 2), np.nan)
    a = np.sqrt(C[ok, 0, 0]); b = C[ok, 0, 1]/a; c = np.sqrt(C[ok, 1, 1] - b*b)
    u = rng.normal(size=(ok.sum(), 2))
    x[ok, 0] = a*u[:, 0]; x[ok, 1] = b*u[:, 0] + c*u[:, 1]
    return x, ok


def _mixture_mad(eps, k_out):
    """MAD width of (1-eps) N(0,1) + eps N(0,k_out^2), by bisection"""
    from math import erf, sqrt
    F = lambda m: (1-eps)*erf(m/sqrt(2)) + eps*erf(m/(k_out*sqrt(2))) - 0.5  # noqa: E731
    lo, hi = 0.0, 10.0
    for _ in range(100):
        mid = 0.5*(lo+hi)
        lo, hi = (mid, hi) if F(mid) < 0 else (lo, mid)
    return MAD_K*0.5*(lo+hi)


def mode_selftest(R):
    R('dr4_wx_noise.py mode selftest (synthetic data only; no input file is read)')
    R('start UTC (clock): ' + utc())
    R('sha256 program calcs/dr4_wx_noise.py ' + WX.sha256_file(os.path.abspath(__file__)))
    R('sha256 program calcs/dr4_wx_common.py ' + WX.sha256_file(os.path.abspath(WX.__file__)))
    # tolerances fixed before the runs
    TOL_DIAG = 0.03         # relative, na width for k_E = k_D = k
    TOL_OUT = 0.05          # contract: MAD width with 10 per cent 5-sigma outliers within 0.05 of 1
    TOL_OUT_AN = 0.02       # MAD width vs the analytic mixture value
    TOL_DEPTH = 0.03        # absolute, nc low-r selection returns k
    TOL_SE = 0.20           # relative, bootstrap s.e. vs the asymptotic 1.1664/sqrt(N)
    rng = np.random.default_rng(SEED)
    n = 20000
    fails = []

    def chk(cond, line):
        R(('PASS ' if cond else 'FAIL ') + line)
        if not cond:
            fails.append(line)

    # 1. the interpretation table of na
    CD, CE = _synth_cov(rng, n)
    pa = rng.uniform(0, 360, n)
    W = CE - CD
    f_med = float(np.median(np.trace(CE, axis1=1, axis2=2)/np.trace(CD, axis1=1, axis2=2)))
    R('')
    R(f'1. na with nested releases: DR4 error ~ N(0, kD^2 C_D), EDR3 = DR4 + N(0, kE^2 C_E - kD^2 C_D); '
      f'{n} pairs, C_E/C_D median trace ratio f = {f_med:.2f}')
    R('   whitening by W = C_E - C_D. For C_E = f C_D the expected width is sqrt((kE^2 f - kD^2)/(f - 1)).')
    R('   kE   kD  drawable    z1     z2     par    perp   expected(f median)')
    for kE in (1.0, 1.5, 3.0):
        for kD in (1.0, 1.5, 3.0):
            x, ok = _draw(rng, kE**2*CE - kD**2*CD)
            Dv = -x                                   # D = DR4 - EDR3 = -(EDR3 - DR4)
            Z, pd = na_components(Dv, W, pa)
            m = ok & pd
            s = widths(Z[:, m], nboot=100)
            ex = (kE**2*f_med - kD**2)/(f_med - 1)
            exs = f'{np.sqrt(ex):.3f}' if ex > 0 else 'n/a'
            R(f'   {kE:.1f}  {kD:.1f}  {int(m.sum()):6d}  ' + '  '.join(f'{w:.3f}' for w in s['w']) + f'   {exs}')
            if kE == kD:
                chk(np.all(np.abs(s['w']/kE - 1) <= TOL_DIAG),
                    f'kE = kD = {kE}: all four widths within {TOL_DIAG:.0%} of {kE}')
    R('   reading: equal inflation of both releases returns k; an inflation of EDR3 alone returns MORE than kE '
      '(the DR4 part is subtracted as if correct); of DR4 alone, LESS than 1 or no drawable pair.')

    # 2. outliers
    R('')
    # run 1 of 2026-12-22 used the 20,000 pairs above and failed the 0.02
    # line by sampling noise (0.03 off in one component); since then this
    # test alone uses 200,000 pairs, tolerances unchanged
    n2 = 200000
    CD2, CE2 = _synth_cov(rng, n2)
    W2 = CE2 - CD2
    pa2 = rng.uniform(0, 360, n2)
    R(f'2. contamination: k = 1, a share eps of {n2} pairs drawn with 5 times the formal errors (5-sigma outliers, Gaussian)')
    x, ok = _draw(rng, W2)
    for eps in (0.05, 0.10):
        xo, _ = _draw(rng, 25.0*W2)
        bad = rng.random(n2) < eps
        Dv = np.where(bad[:, None], xo, x)
        Z, pd = na_components(Dv, W2, pa2)
        s = widths(Z[:, pd], nboot=100)
        an = _mixture_mad(eps, 5.0)
        R(f'   eps {eps:.2f}: widths ' + ' '.join(f'{w:.3f}' for w in s['w']) + f'; analytic MAD width {an:.3f}; share >3 ' + ' '.join(f'{b:.3f}' for b in s['b3']))
        chk(np.all(np.abs(s['w'] - an) <= TOL_OUT_AN), f'eps {eps:.2f}: widths within {TOL_OUT_AN} of the analytic mixture value {an:.3f}')
        if eps == 0.10:
            chk(np.all(np.abs(s['w'] - 1.0) <= TOL_OUT),
                f'eps 0.10 (contract): widths within {TOL_OUT} of 1 [the analytic value is {an:.3f}: '
                f'a 10 per cent contamination moves the MAD width by {an - 1:.3f}, so this line cannot pass]')

    # 3. bootstrap s.e.
    R('')
    z = rng.normal(size=(1, n))
    s = widths(z)
    asy = 1.1664/np.sqrt(n)
    chk(abs(s['se'][0]/asy - 1) <= TOL_SE, f'3. bootstrap s.e. of the width {s["se"][0]:.5f} vs asymptotic {asy:.5f} (N {n}, {NBOOT} resamples), within {TOL_SE:.0%}')

    # 4. nc depth term
    R('')
    R('4. nc: synthetic parallax pairs with a true depth (isotropic orientation, line-of-sight offset = s * cot(i))')
    plx = rng.uniform(4, 20, n)
    s_kau = np.exp(rng.uniform(np.log(0.2), np.log(50), n))
    e1 = 0.02*np.exp(rng.normal(0, 0.6, n)); e2 = 0.02*np.exp(rng.normal(0, 0.6, n))
    cosi = rng.uniform(-1, 1, n)
    los_pc = s_kau*1e3/PC_AU*cosi/np.sqrt(1 - cosi**2)
    dtrue = plx**2*los_pc/1000.0
    r = depth_ratio(plx, s_kau, e1, e2)
    R(f'   share of synthetic pairs with r < {R_MAIN}: {np.mean(r < R_MAIN):.3f}')
    R('   k    width(r<0.3)  width(all r)  width(r<0.3, |z|<3 kept, as the list cut)')
    for k in (1.0, 1.3, 2.0):
        zz = (dtrue + k*np.sqrt(e1**2 + e2**2)*rng.normal(size=n))/np.sqrt(e1**2 + e2**2)
        wl = widths(zz[None, r < R_MAIN], nboot=100)['w'][0]
        wa = widths(zz[None, :], nboot=100)['w'][0]
        tr = (r < R_MAIN) & (np.abs(zz) < 3)
        wt = widths(zz[None, tr], nboot=100)['w'][0]
        R(f'   {k:.1f}  {wl:.3f}         {wa:.3f}         {wt:.3f}')
        chk(abs(wl - k) <= TOL_DEPTH, f'nc k {k}: low-r width {wl:.3f} within {TOL_DEPTH} of {k}')

    # 5. truncation table
    R('')
    R('5. MAD width of N(0, k^2) kept only where |z| < 3 (the list v4 cut on EDR3 parallaxes), 200,000 draws each:')
    for k in (1.0, 1.1, 1.2, 1.3, 1.5, 2.0, 3.0):
        zz = k*rng.normal(size=200000)
        zz = zz[np.abs(zz) < 3]
        R(f'   k {k:.1f}: width {_madw(zz)[1]:.3f}   kept share {zz.size/200000:.3f}')
    R('')
    R(f'selftest: {len(fails)} FAIL line(s)' + ('' if not fails else ': ' + ' | '.join(fails)))
    R.close()


def main(argv):
    force = '--force' in argv
    args = [a for a in argv if a != '--force']
    if not args or args[0] not in ('na', 'nb', 'nc', 'nd', 'selftest'):
        print(__doc__)
        return 2
    mode = args[0]
    if mode == 'nb' and len(args) != 2:
        print('nb needs <pull directory>')
        return 2
    R = Rec(mode, force)
    if mode == 'na':
        mode_na(R)
    elif mode == 'nb':
        mode_nb(R, args[1])
    elif mode == 'nc':
        mode_nc(R)
    elif mode == 'nd':
        mode_nd(R)
    else:
        mode_selftest(R)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
