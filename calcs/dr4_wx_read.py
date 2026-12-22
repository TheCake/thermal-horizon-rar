"""WX looks after WB5: steps E and R of the plan (the eccentricities from the
angles; the read of the velocity scale bin by bin against a Newtonian
reference simulated pair by pair). Descriptive; no test, no letter.

Modes (repository root):
  py -X utf8 calcs/dr4_wx_read.py selftest            unit tests of the orbit bank
  py -X utf8 calcs/dr4_wx_read.py gates [--synthetic] simulated skies only; writes data/dr4_wx_gates.txt
  py -X utf8 calcs/dr4_wx_read.py skytest [--synthetic] [--out FILE]
        the complete sky table on a SIMULATED sky (the real vt and gam are
        replaced before anything is computed): a test of the sky code path
  py -X utf8 calcs/dr4_wx_read.py sky --kfile FILE [--exclude IDS] [--out FILE]
        THE REAL READ (main session only). FILE: two lines of five numbers,
        line 1 the factor k on the DR4 formal errors, line 2 the factor kE on
        the EDR3 formal errors (selection step), for angular separation < 2,
        2-4, 4-10, 10-30, > 30 arcsec. IDS: pair ids (whitespace separated)
        left out in the variant exclude_listed.

Units. Every velocity is scaled by the pair's vc_kms = 0.9417 sqrt(mtot/s_kau)
km/s = sqrt(G M / s). Frame: (along, across) the separation, star 1 -> star 2,
as calcs/dr4_wx_common.rot_to_sep defines it.

Derivations (also in the report):
 * Separation weight. A population with dN/da ~ a^-beta seen at projected
   separation s = a x (x = projected separation of the unit orbit, a = 1):
   p(x | s) ~ p_bank(x) * p_a(s/x) * |da/ds| = p_bank(x) (s/x)^-beta / x
   ~ p_bank(x) x^(beta-1). The scaled velocity ut = v sqrt(s/GM) = v1 sqrt(x)
   (v1 = unit-orbit speed) is free of a, so the weight x^(beta-1) on the bank
   gives the population at fixed s.
 * Eccentricity. Bank e is uniform on [0, 0.995] (density 1/0.995). Law
   e^alpha on [0, 0.995]: density (alpha+1) e^alpha / 0.995^(alpha+1);
   weight = density / bank density = (alpha+1) e^alpha / 0.995^alpha.
   Tables' form: (1-w) * [index 1.05 power law on 0-0.995] + w * uniform on
   0.95-0.995.
 * Depth. Star i at distance d_i has proper motion v_i / d_i. Relative proper
   motion times one common distance d: d (v2/d2 - v1/d1) with d2,1 = d +- z/2
   and v_i = V + v_i': = (v2' - v1') - V z / d + O(z^2/d^2). So the relative
   velocity gains -V z / d, V = the pair's mean tangential velocity, z =
   d2 - d1 (pc) = zrel * s_kau * 4.8481e-3. By the mirror symmetry of the
   orbit distribution through the sky plane, z given the projected
   quantities is symmetric, so the sign convention of z does not matter.
 * Radial-velocity (perspective) term: the common radial velocity v_r seen at
   two directions theta apart projects -v_r * theta (theta in rad) along the
   separation into the relative tangential velocity. The data remove it where
   a radial velocity exists (has_rv); the catalogue's selection was made on
   raw proper motions, so the term enters the selection for EVERY pair and
   the DR4 velocity only for has_rv False pairs.
 * Selection (El-Badry, Rix and Heintz 2021): Delta mu <= Delta mu_orb(5 Msun,
   circular) + 2 sigma_Delta mu; in scaled units |u_E| <= sqrt(5/mtot) +
   2 sigE, sigE = sqrt(u_E^T C_E u_E) / |u_E| with C_E the FORMAL EDR3
   covariance of the relative proper motion in scaled units (the propagated
   error of the modulus, correlations included). u_E = u_true(+perspective)
   + DR4 noise + extra noise of covariance kE^2 C_E - k^2 C_D (nested
   releases: EDR3 = DR4 + an independent part).
"""
import argparse
import hashlib
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

KAU_PC = 4.8481e-3          # 1 kAU in pc
K474 = 4.74047              # km/s per (mas/yr * kpc)... per mas/yr at plx 1 mas: v = 4.74047 mu / plx
VC0 = 0.9417                # km/s, sqrt(G Msun / 1 kAU)
GN0 = 5.931e-9              # m/s^2, G Msun / (1 kAU)^2 (checked in selftest)
RAD_ARCSEC = 206264.806
E_MAX = 0.995
ALPHAS = np.round(np.arange(0.0, 3.0001, 0.1), 10)
SHARES = np.round(np.arange(0.0, 0.4001, 0.02), 10)
TAB_INDEX = 1.05
G_EDGES = (-8.0, -8.5, -9.0, -9.5, -10.0, -10.5)
G_NAMES = ('>-8 (anchor)', '-8.5..-8', '-9..-8.5', '-9.5..-9', '-10..-9.5', '-10.5..-10', '<-10.5')
S_NAMES = ('0.2-2 kAU (anchor)', '2-6 kAU', '6-20 kAU', '20-50 kAU')
TAIL = 1.7                  # tail threshold of vt for the companion match
F_GRID_STEP, F_MAX = 0.01, 0.6
LN_TAIL = np.log(TAIL)
DL = 0.005                  # fine ln vt histogram (reference)
LO = LN_TAIL - 1906*DL      # an edge falls exactly at ln 1.7
NB = 2400
DLC = 0.02                  # coarse per-pair histogram (bootstrap)
LOC = LN_TAIL - 477*DLC
NBC = 600
ITAIL, ITAILC = 1906, 477
MIN_BIN = 200
BASE_ALPHA = np.array([1.0, 1.3, 1.3, 1.3])
KICK_MAIN = ('lu', 0.05, 2.0)
KICK_WIDE = ('lu', 0.02, 5.0)
KICK_LN = ('ln', 0.5, 0.5)

# keys of the real dict that carry measured velocities: removed in every mode but sky
VEL_KEYS = ('vt', 'gam', 'u_par', 'u_perp', 'pmra1_d', 'pmdec1_d', 'pmra2_d', 'pmdec2_d',
            'pmra1_e', 'pmdec1_e', 'pmra2_e', 'pmdec2_e')


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        h.update(f.read())
    return h.hexdigest()


def utcnow():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


# ------------------------------------------------------------------ pairs
def rot_to_sep_local(v, pa_deg):
    """same contract as dr4_wx_common.rot_to_sep (used only without it)"""
    t = np.deg2rad(np.asarray(pa_deg, dtype=np.float64))
    s, c = np.sin(t), np.cos(t)
    R = np.empty((len(t), 2, 2))
    R[:, 0, 0], R[:, 0, 1] = s, c
    R[:, 1, 0], R[:, 1, 1] = -c, s
    v = np.asarray(v, dtype=np.float64)
    if v.ndim == 2:
        return np.einsum('nij,nj->ni', R, v)
    return np.einsum('nij,njk,nlk->nil', R, v, R)


def pm_cov_local(Pd, release):
    C = np.zeros((len(Pd['pair']), 2, 2))
    for s in '12':
        a, b, r = (np.asarray(Pd[f'{k}{s}_{release}'], dtype=np.float64) for k in ('epmra', 'epmdec', 'corr'))
        C[:, 0, 0] += a*a
        C[:, 1, 1] += b*b
        C[:, 0, 1] += r*a*b
        C[:, 1, 0] += r*a*b
    return C


try:
    import dr4_wx_common as WXC
    rot_to_sep, pm_cov = WXC.rot_to_sep, WXC.pm_cov
except Exception:                                   # pragma: no cover
    WXC = None
    rot_to_sep, pm_cov = rot_to_sep_local, pm_cov_local


def synth_pairs(seed=7):
    """a synthetic pair dict with the loader's keys and realistic values
    (counts per separation bin as list v4; errors so that the scaled error
    medians are near 0.011, 0.023, 0.039, 0.062)"""
    rng = np.random.default_rng(seed)
    counts = (27379, 5600, 3700, 2048)
    edges = ((0.2, 2.0), (2.0, 6.0), (6.0, 20.0), (20.0, 50.0))
    s, sb = [], []
    for b, (n, (lo, hi)) in enumerate(zip(counts, edges)):
        s.append(np.exp(rng.uniform(np.log(lo), np.log(hi), n)))
        sb.append(np.full(n, b))
    s, sb = np.concatenate(s), np.concatenate(sb)
    n = len(s)
    d = (rng.uniform(30**3, 250**3, n))**(1/3)
    # wide pairs are nearer on average (angular separation limit of the catalogue)
    d = np.where(sb >= 2, d*rng.uniform(0.5, 1.0, n), d)
    plx = 1000.0/d
    mtot = rng.uniform(0.8, 2.5, n)
    vc = VC0*np.sqrt(mtot/s)
    out = dict(pair=np.arange(n), stratum=rng.integers(0, 4, n), sbin=sb, s_kau=s, plx=plx, dist_pc=d,
               mtot=mtot, theta_arcsec=1000.0*s/d, vc_kms=vc, pa_deg=rng.uniform(0, 360, n),
               has_rv=rng.random(n) < 0.4, flag_comp=rng.random(n) < 0.12)
    sig_kms = 0.0130*np.exp(rng.normal(0, 0.3, n))          # per axis, relative, km/s
    spm = sig_kms/np.sqrt(2)*plx/K474                         # per star per axis, mas/yr
    for c in '12':
        f = np.exp(rng.normal(0, 0.15, n))
        out[f'epmra{c}_d'] = spm*f
        out[f'epmdec{c}_d'] = spm*f*np.exp(rng.normal(0, 0.1, n))
        out[f'corr{c}_d'] = rng.uniform(-0.3, 0.3, n)
        out[f'epmra{c}_e'] = 2.7*out[f'epmra{c}_d']
        out[f'epmdec{c}_e'] = 2.7*out[f'epmdec{c}_d']
        out[f'corr{c}_e'] = out[f'corr{c}_d'] + rng.uniform(-0.1, 0.1, n)
    out['sigv_kms'] = sig_kms
    out['sig_scaled'] = sig_kms/vc
    out['vtan_ra'] = rng.normal(0, 32.0, n)
    out['vtan_dec'] = rng.normal(0, 32.0, n)
    th = out['theta_arcsec']/RAD_ARCSEC
    sp = np.hypot(out['vtan_ra'], out['vtan_dec'])*plx/K474           # mas/yr
    out['turn_ra'] = rng.normal(0, 1, n)*sp*th                          # axis turn ~ mu * angle
    out['turn_dec'] = rng.normal(0, 1, n)*sp*th
    out['pmcor'] = np.where(out['has_rv'], rng.normal(0, 35.0, n)*th*plx/K474, 0.0)
    return out


def get_pairs(synthetic, keep_velocities=False):
    if synthetic or WXC is None:
        P, src = synth_pairs(), 'synthetic pair dict (synth_pairs, seed 7)'
    else:
        P, src = WXC.load_pairs(), 'calcs/dr4_wx_common.load_pairs() (pair properties only)'
    if not keep_velocities:
        for k in VEL_KEYS:
            P.pop(k, None)
    return P, src


def subset(P, m):
    n = len(P['pair'])
    return {k: (v[m] if isinstance(v, np.ndarray) and v.shape[:1] == (n,) else v) for k, v in P.items()}


def logg(P):
    return np.log10(GN0*P['mtot']/P['s_kau']**2)


def gbin_of(P):
    lg = logg(P)
    return np.sum(lg[:, None] < np.array(G_EDGES)[None, :], axis=1)


def main_mask(P, theta_cut=4.0, flags=False, strata=(0, 1)):
    m = np.isin(P['stratum'], strata)
    if theta_cut is not None:
        m &= P['theta_arcsec'] > theta_cut
    if not flags:
        m &= ~P['flag_comp'].astype(bool)
    return m


def k_from_theta(theta, five):
    j = np.searchsorted(np.array([2.0, 4.0, 10.0, 30.0]), theta, side='right')
    return np.asarray(five, dtype=np.float64)[j]


# ------------------------------------------------------------------ bank
def kepler_E(M, e):
    E = M + 0.85*e*np.sign(np.sin(M))
    for _ in range(100):
        f = E - e*np.sin(E) - M
        E = E - f/(1.0 - e*np.cos(E))
        r = np.abs(E - e*np.sin(E) - M)
        if r.max() < 1e-12:
            break
    return E, float(np.abs(E - e*np.sin(E) - M).max())


def bank(n, seed, e_fixed=None):
    """n Kepler orbits, a = 1, GM = 1; e uniform on [0, E_MAX] (or fixed,
    or 'thermal' = f(e) = 2e on [0, 1 - 1e-9] for the unit test);
    uniform mean anomaly; isotropic orientation; line of sight = z"""
    rng = np.random.default_rng(seed)
    if e_fixed is None:
        e = rng.uniform(0.0, E_MAX, n)
    elif e_fixed == 'thermal':
        e = np.minimum(np.sqrt(rng.random(n)), 1 - 1e-9)
    else:
        e = np.full(n, float(e_fixed))
    M = rng.uniform(0.0, 2*np.pi, n)
    E, res = kepler_E(M, e)
    cE, sE = np.cos(E), np.sin(E)
    q = np.sqrt(1 - e*e)
    den = 1 - e*cE
    r = np.stack([cE - e, q*sE, np.zeros(n)], 1)
    v = np.stack([-sE/den, q*cE/den, np.zeros(n)], 1)
    Q = rng.normal(size=(n, 4))
    Q /= np.linalg.norm(Q, axis=1, keepdims=True)
    w, x, y, z = Q.T
    R = np.stack([np.stack([1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], 1),
                  np.stack([2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], 1),
                  np.stack([2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)], 1)], 1)
    r3 = np.einsum('nij,nj->ni', R, r)
    v3 = np.einsum('nij,nj->ni', R, v)
    X, Y, Z = r3.T
    xp = np.hypot(X, Y)
    vpar = (v3[:, 0]*X + v3[:, 1]*Y)/xp
    vperp = (-v3[:, 0]*Y + v3[:, 1]*X)/xp
    sq = np.sqrt(xp)
    return dict(e=e, x=xp, ut_par=vpar*sq, ut_perp=vperp*sq, zrel=Z/xp,
                r=np.linalg.norm(r3, axis=1), v2=np.sum(v3*v3, 1),
                cos3=np.sum(r3*v3, 1)/np.linalg.norm(r3, axis=1)/np.sqrt(np.sum(v3*v3, 1)),
                kepler_res=res)


def ecc_weight(e, spec, sb=None):
    """spec ('a', alpha scalar or per-sbin array) or ('t', share)"""
    if spec[0] == 'a':
        a = np.asarray(spec[1], dtype=np.float64)
        if a.ndim:
            a = a[sb]
            if e.ndim == 2:
                a = a[:, None]
        return (a + 1)*e**a/E_MAX**a
    w = spec[1]
    pl = (TAB_INDEX + 1)*e**TAB_INDEX/E_MAX**TAB_INDEX
    box = ((e >= 0.95) & (e <= E_MAX))*E_MAX/(E_MAX - 0.95)
    return (1 - w)*pl + w*box


# ------------------------------------------------------------------ generator
def prep(P, k=1.0, kE=1.3):
    """per-pair arrays in scaled units, (along, across) frame.
    Fixed terms of the selection vector (fix round 1). The data's DR4 vector is
    corrected = raw - turn + pmcor * s_hat (calcs/dr4_wx_common.py _vel_block,
    star 2 minus star 1, mas/yr), so raw = corrected + turn - pmcor * s_hat.
    The catalogue cut the RAW EDR3 difference, so the selection vector carries
    + turn (a fixed vector per pair, rotated to (along, across)) and, for pairs
    with a radial velocity, the actual perspective term -pmcor along the
    separation; for pairs without one, the random perspective draw that also
    enters the DR4 vector. (The builder's s_hat is the flat-sky direction; it
    differs from pa_deg by under 1 degree, a negligible rotation of a term of
    a few hundredths.)
    Cut (El-Badry, Rix and Heintz 2021): Delta mu <= 0.44 mas/yr (plx/mas)^1.5
    (theta/arcsec)^-0.5 + 2 sigma. With theta = s_kau * plx (arcsec) this is
    0.44 plx / sqrt(s_kau) mas/yr; times 4.74047/plx -> km/s; divided by
    vc = 0.9417 sqrt(mtot/s_kau): 0.44*4.74047/0.9417/sqrt(mtot) = 2.2149/sqrt(mtot)
    in scaled units (sqrt(5) = 2.2361 would be the exact 5 Msun circular speed)."""
    n = len(P['pair'])
    k = np.broadcast_to(np.asarray(k, dtype=np.float64), (n,)).copy()
    kE = np.broadcast_to(np.asarray(kE, dtype=np.float64), (n,)).copy()
    vc = P['vc_kms']
    f = (K474/P['plx'])/vc
    CD = rot_to_sep(pm_cov(P, 'd'), P['pa_deg'])*(f*f)[:, None, None]
    CE = rot_to_sep(pm_cov(P, 'e'), P['pa_deg'])*(f*f)[:, None, None]
    LD = sqrtm2(CD*(k*k)[:, None, None])[0]
    X = (kE*kE)[:, None, None]*CE - (k*k)[:, None, None]*CD
    LX, nneg = sqrtm2(X)
    vt = rot_to_sep(np.stack([P['vtan_ra'], P['vtan_dec']], 1), P['pa_deg'])/vc[:, None]
    turn = rot_to_sep(np.stack([P['turn_ra'], P['turn_dec']], 1), P['pa_deg'])*f[:, None]
    pfix = -np.asarray(P['pmcor'], dtype=np.float64)*f
    return dict(n=n, vc=vc, LD=LD, LX=LX, nneg=nneg, CE=CE, vtan=vt, turn=turn, pfix=pfix,
                sd=P['s_kau']*KAU_PC/P['dist_pc'], th=P['theta_arcsec']/RAD_ARCSEC,
                has_rv=P['has_rv'].astype(bool), cut=CUT_COEF/np.sqrt(P['mtot']),
                sb=P['sbin'].astype(int), gb=gbin_of(P), k=k, kE=kE)


CUT_COEF = 0.44*K474/VC0       # = 2.2149, see prep()


def sqrtm2(C):
    """symmetric square root of (N,2,2), negative eigenvalues set to 0;
    returns (S, number of matrices with a negative eigenvalue)"""
    l, V = np.linalg.eigh(C)
    nneg = int(np.sum(l.min(1) < 0))
    l = np.sqrt(np.clip(l, 0, None))
    return np.einsum('nij,nj,nkj->nik', V, l, V), nneg


def qsub(Q, rows):
    return {k: (v[rows] if isinstance(v, np.ndarray) else v) for k, v in Q.items()}


def kicks(shape, size, vc, rng):
    """2D companion kick in scaled units; shape ('lu', lo, hi): per-axis
    dispersion log-uniform lo..hi km/s; ('ln', median, dex): 2D speed
    log-normal, isotropic direction"""
    if shape[0] == 'lu':
        sig = np.exp(rng.uniform(np.log(shape[1]), np.log(shape[2]), size))
        kv = rng.normal(size=size + (2,))*sig[..., None]
    else:
        sp = 10**(np.log10(shape[1]) + shape[2]*rng.normal(size=size))
        ph = rng.uniform(0, 2*np.pi, size)
        kv = np.stack([sp*np.cos(ph), sp*np.sin(ph)], -1)
    return kv/vc[:, None, None]       # vc: (N,), size: (N, K)


def observe(Q, B, idx, rng, kappa=1.0, vr_sig=35.0):
    """orbit + geometry + DR4 noise for bank indices idx (N,K): returns the
    DR4 vector uO (N,K,2), the EDR3 vector uE (N,K,2) before any kick"""
    N, K = idx.shape
    kap = np.broadcast_to(np.asarray(kappa, dtype=np.float64), (N,))[:, None]
    up = B['ut_par'][idx]*kap
    uq = B['ut_perp'][idx]*kap
    dz = B['zrel'][idx]*Q['sd'][:, None]
    a0 = up - Q['vtan'][:, 0, None]*dz
    a1 = uq - Q['vtan'][:, 1, None]*dz
    pers = -rng.normal(0.0, vr_sig, (N, K))*(Q['th']/Q['vc'])[:, None]
    z = rng.normal(size=(N, K, 2))
    LD = Q['LD']
    n0 = LD[:, 0, 0, None]*z[..., 0] + LD[:, 0, 1, None]*z[..., 1]
    n1 = LD[:, 1, 0, None]*z[..., 0] + LD[:, 1, 1, None]*z[..., 1]
    uO = np.stack([a0 + np.where(Q['has_rv'][:, None], 0.0, pers) + n0, a1 + n1], -1)
    z = rng.normal(size=(N, K, 2))
    LX = Q['LX']
    x0 = LX[:, 0, 0, None]*z[..., 0] + LX[:, 0, 1, None]*z[..., 1]
    x1 = LX[:, 1, 0, None]*z[..., 0] + LX[:, 1, 1, None]*z[..., 1]
    pe = np.where(Q['has_rv'][:, None], Q['pfix'][:, None], pers)     # selection: actual term where an RV exists
    uE = np.stack([a0 + pe + Q['turn'][:, 0, None] + n0 + x0, a1 + Q['turn'][:, 1, None] + n1 + x1], -1)
    return uO, uE


def passes(Q, uE):
    m = np.hypot(uE[..., 0], uE[..., 1])
    C = Q['CE']
    q = (C[:, 0, 0, None]*uE[..., 0]**2 + 2*C[:, 0, 1, None]*uE[..., 0]*uE[..., 1]
         + C[:, 1, 1, None]*uE[..., 1]**2)
    sig = np.sqrt(q)/np.maximum(m, 1e-300)
    return m <= Q['cut'][:, None] + 2*sig


def vt_gam(u):
    vt = np.hypot(u[..., 0], u[..., 1])
    gam = np.degrees(np.arctan2(np.abs(u[..., 1]), np.abs(u[..., 0])))
    return vt, gam


class TruthSampler:
    """draws bank indices by weight: e law per sbin, separation weight"""
    def __init__(self, B, beta=1.6):
        self.B, self.beta, self.cache = B, beta, {}

    def cdf(self, spec):
        key = (spec[0], float(spec[1]))
        if key not in self.cache:
            w = ecc_weight(self.B['e'], spec)*self.B['x']**(self.beta - 1)
            c = np.cumsum(w)
            self.cache[key] = c/c[-1]
        return self.cache[key]

    def sample(self, sb, specs, M, rng):
        idx = np.empty((len(sb), M), dtype=np.int64)
        for s in range(4):
            r = np.nonzero(sb == s)[0]
            if len(r):
                idx[r] = np.searchsorted(self.cdf(specs[s]), rng.random((len(r), M)))
        return np.minimum(idx, len(self.B['e']) - 1)


def draw(P, settings, rng, K, B=None, sampler=None):
    """K orbits per pair from the bank by weight at `settings`; returns
    vt_obs, gam_obs, passed (N,K). settings: k, kE, beta, comp, kick, sel,
    vr_sig, alpha (per sbin), kappa (scalar or per pair)"""
    st = dict(STD_TRUTH, **settings)
    B = B if B is not None else bank(400000, 202)
    sampler = sampler or TruthSampler(B, st['beta'])
    Q = prep(P, st['k'], st['kE'])
    specs = [('a', a) for a in st['alpha']] if st.get('tab') is None else [('t', st['tab'])]*4
    idx = sampler.sample(Q['sb'], specs, K, rng)
    uO, uE = observe(Q, B, idx, rng, st['kappa'], st['vr_sig'])
    if st['comp'] > 0:
        kv = kicks(st['kick'], (Q['n'], K), Q['vc'], rng)*(rng.random((Q['n'], K)) < st['comp'])[..., None]
        uO, uE = uO + kv, uE + kv
    ok = passes(Q, uE) if st['sel'] else np.ones((Q['n'], K), bool)
    vt, gam = vt_gam(uO)
    return vt, gam, ok


STD_TRUTH = dict(k=1.0, kE=1.3, beta=1.6, comp=0.0, kick=KICK_MAIN, sel=True, vr_sig=35.0,
                 alpha=BASE_ALPHA, tab=None, kappa=1.0)


def sim_sky(Q, B, sampler, st, rng, M=4):
    """one draw per pair at truth settings, conditional on passing the
    catalogue's selection (rejection); returns vt, gam, number never passing"""
    N = Q['n']
    vt, gam = np.empty(N), np.empty(N)
    todo = np.arange(N)
    specs = [('a', a) for a in st['alpha']] if st.get('tab') is None else [('t', st['tab'])]*4
    kap_all = np.broadcast_to(np.asarray(st['kappa'], dtype=np.float64), (N,))
    for it in range(60):
        q = qsub(Q, todo)
        idx = sampler.sample(q['sb'], specs, M, rng)
        uO, uE = observe(q, B, idx, rng, kap_all[todo], st['vr_sig'])
        if st['comp'] > 0:
            kv = kicks(st['kick'], (len(todo), M), q['vc'], rng)*(rng.random((len(todo), M)) < st['comp'])[..., None]
            uO, uE = uO + kv, uE + kv
        ok = passes(q, uE) if st['sel'] else np.ones((len(todo), M), bool)
        anyok = ok.any(1)
        j = np.argmax(ok, 1)
        v, g = vt_gam(uO[np.arange(len(todo)), j])
        vt[todo], gam[todo] = v, g          # last attempt kept if never passing
        todo = todo[~anyok]
        if len(todo) == 0:
            break
    return vt, gam, len(todo)


# ------------------------------------------------------------------ reference
class Ref:
    """the estimator's Newtonian reference for a set of pairs: K uniform bank
    draws per pair, each observed with and without a companion kick (same
    orbit, same noise), each with its own selection flag; eccentricity and
    separation laws by reweighting"""
    def __init__(self, P, B, K=200, seed=303, k=1.0, kE=1.3, beta=1.6, sel=True, kick=KICK_MAIN, vr_sig=35.0):
        rng = np.random.default_rng(seed)
        Q = prep(P, k, kE)
        self.Q, self.N, self.K = Q, Q['n'], K
        idx = rng.integers(0, len(B['e']), (self.N, K))
        self.e = B['e'][idx]
        self.ws = B['x'][idx]**(beta - 1)
        uO, uE = observe(Q, B, idx, rng, 1.0, vr_sig)
        kv = kicks(kick, (self.N, K), Q['vc'], rng)
        self.p0 = passes(Q, uE) if sel else np.ones((self.N, K), bool)
        self.p1 = passes(Q, uE + kv) if sel else np.ones((self.N, K), bool)
        v0, g0 = vt_gam(uO)
        v1, g1 = vt_gam(uO + kv)
        del uO, uE, kv, idx
        self.c0 = np.minimum((g0/5).astype(np.int16), 17)
        self.c1 = np.minimum((g1/5).astype(np.int16), 17)
        self.l0, self.l1 = np.log(v0).astype(np.float32), np.log(v1).astype(np.float32)
        self.sb, self.gb = Q['sb'], Q['gb']
        self.nneg = Q['nneg']

    def weights(self, spec, comp, rows=None):
        sl = slice(None) if rows is None else rows
        sb = self.sb[sl]
        w = self.ws[sl]*ecc_weight(self.e[sl], spec, sb)*(self.p1 if comp else self.p0)[sl]
        s = w.sum(1)
        good = s > 0
        w[good] /= s[good][:, None]
        w[~good] = 0.0
        return w, int(np.sum(~good))


def fine_bin(l):
    return np.clip(((l - LO)/DL).astype(np.int64), 0, NB - 1)


class Tables:
    """pooled histograms for the pairs `rows` of a Ref, for every
    eccentricity spec in `specs`: angle cells per sbin (comp 0 and 1) and the
    fine ln vt histogram per (gbin, sbin) (comp 0 and 1)"""
    def __init__(self, ref, rows, specs):
        self.specs = list(specs)
        rows = np.asarray(rows)
        sb, gb = ref.sb[rows], ref.gb[rows]
        n = len(self.specs)
        self.ang = np.zeros((2, n, 4, 18))
        self.H = np.zeros((2, n, 7, 4, NB))
        self.lost = np.zeros((2, n), int)
        self.npairs = np.bincount(gb*4 + sb, minlength=28).reshape(7, 4)
        for comp in (0, 1):
            cell = (ref.c1 if comp else ref.c0)[rows]
            lb = fine_bin(ref.l1[rows] if comp else ref.l0[rows])
            ka = (sb[:, None]*18 + cell).ravel()
            kh = ((gb*4 + sb)[:, None]*NB + lb).ravel()
            for i, sp in enumerate(self.specs):
                w, lost = ref.weights(sp, comp, rows)
                wr = w.ravel()
                self.ang[comp, i] = np.bincount(ka, wr, 72).reshape(4, 18)
                self.H[comp, i] = np.bincount(kh, wr, 28*NB).reshape(7, 4, NB)
                self.lost[comp, i] = lost

    def ia(self, alpha):
        return self.specs.index(('a', float(np.round(alpha, 10))))


def ref_specs():
    return [('a', float(a)) for a in ALPHAS] + [('t', float(w)) for w in SHARES]


# ------------------------------------------------------------------ step E
def lnl_cells(n, p):
    p = np.maximum(p/np.maximum(p.sum(-1, keepdims=True), 1e-300), 1e-300)
    return np.sum(n*np.log(p), -1)


def chi6(n, p):
    n6 = n.reshape(6, 3).sum(1)
    p6 = p.reshape(6, 3).sum(1)
    e6 = p6/p6.sum()*n6.sum()
    return float(np.sum((n6 - e6)**2/np.maximum(e6, 1e-300)))


def fit_alpha(counts, T, f=None):
    """counts (4,18) of the sky's folded angle per sbin; T Tables; f per sbin
    companion share (None = no companions). Returns per sbin: alpha, lo, hi,
    chi6, and the tables' form share with interval and chi6"""
    f = np.zeros(4) if f is None else np.asarray(f)
    ia = [T.ia(a) for a in ALPHAS]
    it = [T.specs.index(('t', float(w))) for w in SHARES]
    out = []
    for s in range(4):
        n = counts[s]
        if n.sum() == 0:
            out.append(None)
            continue
        res = {}
        for name, ii, grid in (('alpha', ia, ALPHAS), ('share', it, SHARES)):
            p = (1 - f[s])*norm(T.ang[0, ii, s]) + f[s]*norm(T.ang[1, ii, s])
            L = lnl_cells(n[None, :], p)
            j = int(np.argmax(L))
            inside = grid[L >= L[j] - 0.5]
            res[name] = (float(grid[j]), float(inside.min()), float(inside.max()), chi6(n, p[j]), j,
                         bool(j == 0 or j == len(grid) - 1))
        out.append(res)
    return out


def norm(h):
    return h/np.maximum(h.sum(-1, keepdims=True), 1e-300)


# ------------------------------------------------------------------ step R
def hist_quantile(h, q, lo=LO, dl=DL):
    """quantile q of histogram rows h (..., nb) with linear interpolation"""
    c = np.cumsum(h, -1)
    t = c[..., -1:]*q
    j = np.minimum(np.sum(c < t, -1, keepdims=True), h.shape[-1] - 1)
    cprev = np.where(j > 0, np.take_along_axis(c, np.maximum(j - 1, 0), -1), 0.0)
    hj = np.take_along_axis(h, j, -1)
    frac = np.where(hj > 0, (t - cprev)/np.maximum(hj, 1e-300), 0.5)
    return (lo + (j + frac)*dl)[..., 0]


def tail_share(h, it=ITAIL):
    return h[..., it:].sum(-1)/np.maximum(h.sum(-1), 1e-300)


def match_f(obs, t0, t1):
    """f on the grid 0..F_MAX (step 0.01) minimizing |(1-f) t0 + f t1 - obs|
    (the mixture's tail is linear in f, so the clipped rounded root)"""
    d = t1 - t0
    f = np.where(np.abs(d) > 1e-12, (obs - t0)/np.where(np.abs(d) > 1e-12, d, 1.0), 0.0)
    return np.clip(np.round(f/F_GRID_STEP)*F_GRID_STEP, 0.0, F_MAX)


def merge_groups(npairs_g):
    """g bins with fewer than MIN_BIN pairs merged toward higher acceleration
    (lower index); returns list of lists of bin indices"""
    groups = [[g] for g in range(7)]
    cnt = list(npairs_g)
    j = 6
    while j >= 1:
        if cnt[j] < MIN_BIN and len(groups) > 1:
            groups[j - 1] = groups[j - 1] + groups[j]
            cnt[j - 1] += cnt[j]
            del groups[j], cnt[j]
        j -= 1
    return groups


def group_name(G):
    hi = (np.inf,) + G_EDGES
    lo = G_EDGES + (-np.inf,)
    a, b = lo[max(G)], hi[min(G)]
    return f'{a:g}..{b:g}' + (' (anchor)' if 0 in G else '')


def view_hist(T, comp, ia_s, view, groups):
    """pooled fine histogram per group, the alpha index per sbin ia_s"""
    out = []
    for G in groups:
        h = np.zeros(NB)
        for s in range(4):
            if view == 'g':
                h += T.H[comp, ia_s[s], G, s].sum(0)
            elif s in G:
                h += T.H[comp, ia_s[s], :, s].sum(0)
        out.append(h)
    return np.array(out)


def sky_groups_stats(lnvt, key, ngroup):
    med = np.full(ngroup, np.nan)
    tl = np.full(ngroup, np.nan)
    cnt = np.zeros(ngroup, int)
    ntl = np.zeros(ngroup, int)
    q = np.full((ngroup, 3), np.nan)
    for i in range(ngroup):
        v = lnvt[key == i]
        cnt[i] = len(v)
        if len(v):
            med[i] = np.median(v)
            ntl[i] = int(np.sum(v > LN_TAIL))
            tl[i] = ntl[i]/len(v)
            q[i] = np.percentile(v, [25, 75, 90])
    return med, tl, cnt, ntl, q


POOL = [[0], [5, 6]]           # anchor; every pair with log10 g_N below -10


def view_keys(gb, sb, groups):
    """per view: (key per pair, -1 = not in the view; groups; histogram mode)"""
    gmap = np.zeros(7, int)
    for i, G in enumerate(groups):
        gmap[G] = i
    pmap = np.full(7, -1)
    for i, G in enumerate(POOL):
        pmap[G] = i
    return {'g': (gmap[gb], groups, 'g'), 's': (sb, [[0], [1], [2], [3]], 's'), 'p': (pmap[gb], POOL, 'g')}


def view_names(view, groups):
    if view == 'g':
        return [group_name(G) for G in groups]
    if view == 's':
        return list(S_NAMES)
    return ['-8..inf (anchor)', 'pooled < -10']


def estimate(T, lnvt, gam, sb, gb, groups, fixed_f=None, ia_c=None, ia_m=None):
    """one sky (or the real sky): step E then step R for both numbers.
    groups: merged g groups. fixed_f: a fixed companion share instead of the
    match (variant). ia_c / ia_m: spec indices per sbin to use instead of the
    fit (variants). Returns a dict with views 'g', 's' and 'p' (pooled)."""
    counts = np.bincount(sb*18 + np.minimum((gam/5).astype(int), 17), minlength=72).reshape(4, 18).astype(float)
    E_c = fit_alpha(counts, T)
    if ia_c is None:
        ia_c = [E_c[s]['alpha'][4] if E_c[s] else 0 for s in range(4)]
    out = dict(E_c=E_c, ia_c=list(ia_c), groups=groups)
    # matched: f per sbin from the tail, alpha refit with the mixture, twice
    ms, tls, cnts, ntls, qs = sky_groups_stats(lnvt, sb, 4)
    if ia_m is None:
        ia_m = list(ia_c)
        for _ in range(2):
            hs0 = view_hist(T, 0, ia_m, 's', [[0], [1], [2], [3]])
            hs1 = view_hist(T, 1, ia_m, 's', [[0], [1], [2], [3]])
            fs = match_f(tls, tail_share(hs0), tail_share(hs1)) if fixed_f is None else np.full(4, fixed_f)
            fs = np.nan_to_num(fs)
            E_m = fit_alpha(counts, T, fs)
            ia_m = [E_m[s]['alpha'][4] if E_m[s] else 0 for s in range(4)]
        out['E_m'] = E_m
    out['ia_m'] = list(ia_m)
    for view, (key, grp, mode) in view_keys(gb, sb, groups).items():
        ng = len(grp)
        m_sky, t_sky, n_sky, nt_sky, q_sky = sky_groups_stats(lnvt, key, ng)
        h0c = view_hist(T, 0, ia_c, mode, grp)
        h0m = view_hist(T, 0, ia_m, mode, grp)
        h1m = view_hist(T, 1, ia_m, mode, grp)
        mN_c = hist_quantile(h0c, 0.5)
        t0, t1 = tail_share(h0m), tail_share(h1m)
        f = match_f(t_sky, t0, t1) if fixed_f is None else np.full(ng, fixed_f)
        f = f + 0.0
        hmix = (1 - f)[:, None]*norm(h0m) + f[:, None]*norm(h1m)
        mN_m = hist_quantile(hmix, 0.5)
        d_c, d_m = m_sky - mN_c, m_sky - mN_m
        out[view] = dict(
            gamma_c=np.exp(d_c - d_c[0]), gamma_m=np.exp(d_m - d_m[0]), d_c=d_c, d_m=d_m, f=f, tail=t_sky, ntail=nt_sky,
            tail_res=t_sky - ((1 - f)*t0 + f*t1), f_edge=(f <= 0.0) | (f >= F_MAX),
            n=n_sky, m_sky=m_sky, mN_c=mN_c, mN_m=mN_m, q_sky=q_sky,
            q_mock_c=np.stack([hist_quantile(h0c, q) for q in (0.25, 0.75, 0.9)], 1),
            q_mock_m=np.stack([hist_quantile(hmix, q) for q in (0.25, 0.75, 0.9)], 1),
            mock_tail0=t0, mock_tail1=t1)
    return out


# ------------------------------------------------------------------ bootstrap
class PairHists:
    """per-pair coarse ln vt histograms (and angle histograms) of a Ref for
    the pairs `rows`, by sbin, spec and component; built on demand"""
    def __init__(self, ref, rows):
        self.ref, self.rows, self.specs = ref, np.asarray(rows), ref_specs()
        self.sbr = ref.sb[self.rows]
        self.pos = [np.nonzero(self.sbr == s)[0] for s in range(4)]
        self.cache, self.acache = {}, {}

    def H(self, s, j, comp):
        key = (s, int(j), comp)
        if key not in self.cache:
            rr = self.rows[self.pos[s]]
            w, _ = self.ref.weights(self.specs[int(j)], comp, rr)
            l = (self.ref.l1 if comp else self.ref.l0)[rr]
            cb = np.clip(((l - LOC)/DLC).astype(np.int64), 0, NBC - 1)
            pid = np.repeat(np.arange(len(rr)), self.ref.K)
            self.cache[key] = np.bincount(pid*NBC + cb.ravel(), w.ravel(), len(rr)*NBC).reshape(len(rr), NBC).astype(np.float32)
        return self.cache[key]

    def A(self, s, comp):
        """(n_s, 31, 18) angle histograms per pair for the alpha grid"""
        key = (s, comp)
        if key not in self.acache:
            rr = self.rows[self.pos[s]]
            cell = (self.ref.c1 if comp else self.ref.c0)[rr].astype(np.int64)
            pid = np.repeat(np.arange(len(rr)), self.ref.K)
            out = np.zeros((len(rr), len(ALPHAS), 18), np.float32)
            for j, a in enumerate(ALPHAS):
                w, _ = self.ref.weights(('a', float(a)), comp, rr)
                out[:, j] = np.bincount(pid*18 + cell.ravel(), w.ravel(), len(rr)*18).reshape(len(rr), 18)
            self.acache[key] = out
        return self.acache[key]


def weighted_median_rows(vals, C):
    """np.median convention for integer multiplicities C (nb, m) of sorted
    values vals (m,): mean of the two middle elements for an even total"""
    cs = np.cumsum(C, 1)
    T = cs[:, -1]
    r1 = np.floor((T + 1)/2)
    r2 = np.floor(T/2) + 1
    i1 = np.minimum(np.sum(cs < r1[:, None], 1), len(vals) - 1)
    i2 = np.minimum(np.sum(cs < r2[:, None], 1), len(vals) - 1)
    return 0.5*(vals[i1] + vals[i2])


def _boot_views(ph, est, lnvt, sb, gb):
    """fixed per-view structures shared by both bootstraps"""
    V = {}
    for view, (key, grp, mode) in view_keys(gb, sb, est['groups']).items():
        ng = len(grp)
        members = [np.nonzero(key == i)[0] for i in range(ng)]
        orders = [mm[np.argsort(lnvt[mm], kind='stable')] for mm in members]
        mis = [[np.nonzero(key[ph.pos[s]] == i)[0] for s in range(4)] for i in range(ng)]
        tailflag = [(lnvt[o] > LN_TAIL).astype(np.float32) for o in orders]
        V[view] = dict(ng=ng, members=members, orders=orders, mis=mis, tailflag=tailflag)
    return V


def _pooled(ph, C, mis_i, ia, comp):
    h = 0.0
    for s in range(4):
        m = mis_i[s]
        if len(m):
            h = h + C[:, ph.pos[s][m]] @ ph.H(s, ia[s], comp)[m]
    return np.asarray(h, dtype=np.float64)


def bootstrap(ref, rows, est, lnvt, sb, gb, nboot=2000, seed=909, chunk=100, fixed_f=None, ph=None):
    """resamples of the pairs; spec (alpha) per sbin held at the estimate's
    values; f re-matched per resample (or fixed); the reference median from
    per-pair coarse histograms, shifted to the exact point value. Returns per
    view the 5th, 16th, 84th, 95th percentiles of gamma_c and gamma_m"""
    rows = np.asarray(rows)
    n = len(rows)
    rng = np.random.default_rng(seed)
    ph = ph or PairHists(ref, rows)
    V = _boot_views(ph, est, lnvt, sb, gb)
    ones = np.ones((1, n), np.float32)
    base = {}
    for view, v in V.items():
        E = est[view]
        bc, bm = np.zeros(v['ng']), np.zeros(v['ng'])
        for i in range(v['ng']):
            hc = _pooled(ph, ones, v['mis'][i], est['ia_c'], 0)
            h0 = _pooled(ph, ones, v['mis'][i], est['ia_m'], 0)
            h1 = _pooled(ph, ones, v['mis'][i], est['ia_m'], 1)
            f = E['f'][i:i+1]
            bc[i] = hist_quantile(hc, 0.5, LOC, DLC)[0]
            bm[i] = hist_quantile((1 - f)[:, None]*norm(h0) + f[:, None]*norm(h1), 0.5, LOC, DLC)[0]
        base[view] = (bc, bm)
    acc = {view: ([], []) for view in V}
    for c0 in range(0, nboot, chunk):
        nb_ = min(chunk, nboot - c0)
        C = np.stack([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(nb_)]).astype(np.float32)
        for view, v in V.items():
            E = est[view]
            ms, mc, mm_ = (np.full((nb_, v['ng']), np.nan) for _ in range(3))
            for i in range(v['ng']):
                o = v['orders'][i]
                if len(o) == 0:
                    continue
                Co = C[:, o]
                ms[:, i] = weighted_median_rows(lnvt[o], Co)
                hc = _pooled(ph, C, v['mis'][i], est['ia_c'], 0)
                mc[:, i] = E['mN_c'][i] + hist_quantile(hc, 0.5, LOC, DLC) - base[view][0][i]
                h0 = _pooled(ph, C, v['mis'][i], est['ia_m'], 0)
                h1 = _pooled(ph, C, v['mis'][i], est['ia_m'], 1)
                if fixed_f is None:
                    tl = (Co @ v['tailflag'][i])/np.maximum(Co.sum(1), 1)
                    f = match_f(tl, tail_share(h0, ITAILC), tail_share(h1, ITAILC))
                else:
                    f = np.full(nb_, fixed_f)
                hmix = (1 - f)[:, None]*norm(h0) + f[:, None]*norm(h1)
                mm_[:, i] = E['mN_m'][i] + hist_quantile(hmix, 0.5, LOC, DLC) - base[view][1][i]
            dc, dm = ms - mc, ms - mm_
            acc[view][0].append(np.exp(dc - dc[:, :1]))
            acc[view][1].append(np.exp(dm - dm[:, :1]))
    res = {}
    for view in V:
        gc, gm = np.concatenate(acc[view][0]), np.concatenate(acc[view][1])
        res[view] = dict(c=np.nanpercentile(gc, [5, 16, 84, 95], 0), m=np.nanpercentile(gm, [5, 16, 84, 95], 0),
                         draws_c=gc, draws_m=gm)
    return res


def boot_refit(ref, rows, est, lnvt, gam, sb, gb, nboot=200, seed=909):
    """bootstrap with the eccentricity law REFITTED in every resample (ceiling
    and matched, as in estimate(), on coarse per-pair histograms); for the
    check of the fixed-alpha interval. Returns per view 16/84 of gamma_c, gamma_m"""
    rows = np.asarray(rows)
    n = len(rows)
    rng = np.random.default_rng(seed)
    ph = PairHists(ref, rows)
    V = _boot_views(ph, est, lnvt, sb, gb)
    cell = np.minimum((gam/5).astype(int), 17)
    onehot = [np.eye(18, dtype=np.float32)[cell[ph.pos[s]]] for s in range(4)]
    sbtail = [(lnvt[ph.pos[s]] > LN_TAIL).astype(np.float32) for s in range(4)]
    ones = np.ones((1, n), np.float32)
    base = {}
    for view, v in V.items():
        E = est[view]
        bc, bm = np.zeros(v['ng']), np.zeros(v['ng'])
        for i in range(v['ng']):
            hc = _pooled(ph, ones, v['mis'][i], est['ia_c'], 0)
            h0 = _pooled(ph, ones, v['mis'][i], est['ia_m'], 0)
            h1 = _pooled(ph, ones, v['mis'][i], est['ia_m'], 1)
            f = E['f'][i:i+1]
            bc[i] = hist_quantile(hc, 0.5, LOC, DLC)[0]
            bm[i] = hist_quantile((1 - f)[:, None]*norm(h0) + f[:, None]*norm(h1), 0.5, LOC, DLC)[0]
        base[view] = (bc, bm)
    out = {view: ([], []) for view in V}
    for b in range(nboot):
        c = np.bincount(rng.integers(0, n, n), minlength=n).astype(np.float32)[None, :]
        ja_c, ja_m = [], []
        for s in range(4):
            cs_ = c[0, ph.pos[s]]
            if cs_.sum() == 0:
                ja_c.append(est['ia_c'][s])
                continue
            nobs = cs_ @ onehot[s]
            m0 = np.einsum('i,iac->ac', cs_, ph.A(s, 0))
            ja_c.append(int(np.argmax(lnl_cells(nobs[None, :], m0))))
        ja_m = list(ja_c)
        for _ in range(2):
            for s in range(4):
                cs_ = c[0, ph.pos[s]]
                if cs_.sum() == 0:
                    continue
                nobs = cs_ @ onehot[s]
                tl = float(cs_ @ sbtail[s])/cs_.sum()
                h0 = (cs_ @ ph.H(s, ja_m[s], 0)).astype(np.float64)[None]
                h1 = (cs_ @ ph.H(s, ja_m[s], 1)).astype(np.float64)[None]
                f = float(match_f(np.array([tl]), tail_share(h0, ITAILC), tail_share(h1, ITAILC))[0])
                m0 = norm(np.einsum('i,iac->ac', cs_, ph.A(s, 0)))
                m1 = norm(np.einsum('i,iac->ac', cs_, ph.A(s, 1)))
                ja_m[s] = int(np.argmax(lnl_cells(nobs[None, :], (1 - f)*m0 + f*m1)))
        for view, v in V.items():
            E = est[view]
            ms, mc, mm_ = (np.full(v['ng'], np.nan) for _ in range(3))
            for i in range(v['ng']):
                o = v['orders'][i]
                if len(o) == 0:
                    continue
                Co = c[:, o]
                ms[i] = weighted_median_rows(lnvt[o], Co)[0]
                hc = _pooled(ph, c, v['mis'][i], ja_c, 0)
                mc[i] = E['mN_c'][i] + hist_quantile(hc, 0.5, LOC, DLC)[0] - base[view][0][i]
                h0 = _pooled(ph, c, v['mis'][i], ja_m, 0)
                h1 = _pooled(ph, c, v['mis'][i], ja_m, 1)
                tl = (Co @ v['tailflag'][i])/max(Co.sum(), 1)
                f = match_f(tl, tail_share(h0, ITAILC), tail_share(h1, ITAILC))
                mm_[i] = E['mN_m'][i] + hist_quantile((1 - f)[:, None]*norm(h0) + f[:, None]*norm(h1), 0.5, LOC, DLC)[0] - base[view][1][i]
            dc, dm = ms - mc, ms - mm_
            out[view][0].append(np.exp(dc - dc[0]))
            out[view][1].append(np.exp(dm - dm[0]))
    return {view: dict(c=np.nanpercentile(np.array(a), [16, 84], 0), m=np.nanpercentile(np.array(b), [16, 84], 0))
            for view, (a, b) in out.items()}


# ------------------------------------------------------------------ selftest
def selftest(log):
    t0 = time.time()
    from scipy.integrate import quad
    GMSUN, AU = 1.32712440018e20, 1.495978707e11      # IAU nominal G Msun (m^3/s^2), au (m)
    gn = GMSUN/(1e3*AU)**2
    vc = np.sqrt(GMSUN/(1e3*AU))/1e3
    log(f'constants: G Msun/(1 kAU)^2 = {gn:.4e} m/s^2 (program {GN0:.4e}); sqrt(G Msun/1 kAU) = {vc:.5f} km/s (program {VC0})')
    ok_all = True

    def chk(name, cond, msg):
        nonlocal ok_all
        ok_all &= bool(cond)
        log(f"  [{'PASS' if cond else 'FAIL'}] {name}: {msg}")
    chk('constant g_N', abs(gn/GN0 - 1) < 2e-4, f'ratio {gn/GN0:.6f}')
    chk('constant vc', abs(vc/VC0 - 1) < 5e-4, f'ratio {vc/VC0:.6f} (0.9417 is the data side constant; a common scale cancels in gamma)')
    n = 2_000_000
    B = bank(n, 11)
    chk('Kepler equation', B['kepler_res'] < 1e-12, f'max residual {B["kepler_res"]:.2e}')
    ut = np.hypot(B['ut_par'], B['ut_perp'])
    chk('ut <= sqrt(2) for every bound orbit', ut.max() <= np.sqrt(2), f'max ut {ut.max():.6f} (bound {np.sqrt(2):.6f}; '
        'v^2 = 2/r - 1/a and ut^2 = v_sky^2 x <= v^2 r = 2 - r/a < 2)')
    m, se = B['v2'].mean(), B['v2'].std()/np.sqrt(n)
    chk('virial <v^2> = GM/a = 1', abs(m - 1) < 4*se, f'{m:.5f} +- {se:.5f}')
    m, se = (1/B['r']).mean(), (1/B['r']).std()/np.sqrt(n)
    chk('<1/r> = 1/a = 1', abs(m - 1) < 4*se, f'{m:.5f} +- {se:.5f}')
    ex = 1 + E_MAX**2/6
    m, se = B['r'].mean(), B['r'].std()/np.sqrt(n)
    chk('<r> = a (1 + <e^2>/2) = 1 + 0.995^2/6', abs(m - ex) < 4*se, f'{m:.5f} +- {se:.5f} (exact {ex:.5f})')
    # circular orbits
    Bc = bank(n, 12, e_fixed=0.0)
    u2 = Bc['ut_par']**2 + Bc['ut_perp']**2
    ex = 5*np.pi/32
    m, se = u2.mean(), u2.std()/np.sqrt(n)
    chk('circular <ut^2> (beta 1, no weight) = 5 pi/32', abs(m - ex) < 4*se, f'{m:.5f} +- {se:.5f} (exact {ex:.5f})')
    # beta = 1.6: E[(1+c^2)/2 * x * x^0.6] / E[x^0.6], x = sqrt(1-c^2), c uniform
    num = quad(lambda c: (1 + c*c)/2*(1 - c*c)**0.8, 0, 1)[0]
    den = quad(lambda c: (1 - c*c)**0.3, 0, 1)[0]
    w = Bc['x']**0.6
    m = np.sum(w*u2)/w.sum()
    se = np.sqrt(np.sum(w*w*(u2 - m)**2))/w.sum()
    chk('circular <ut^2> (beta 1.6, weight x^0.6)', abs(m - num/den) < 4*se, f'{m:.5f} +- {se:.5f} (quadrature {num/den:.5f})')
    # thermal: projected v-r angle uniform (Hwang, Ting and Zakamska 2022)
    gam = np.degrees(np.arctan2(np.abs(B['ut_perp']), np.abs(B['ut_par'])))
    cell = np.minimum((gam/5).astype(int), 17)
    for beta in (1.0, 1.6):
        for a in (0.0, 1.0, 2.0):
            w = ecc_weight(B['e'], ('a', a))*B['x']**(beta - 1)
            h = np.bincount(cell, w, 18)
            neff = w.sum()**2/np.sum(w*w)
            p = h/h.sum()
            chi = np.sum((p - 1/18)**2/(1/18))*neff
            msg = f'beta {beta}, alpha {a}: chi2(17 dof) vs uniform {chi:9.1f}; cell shares first/last {p[0]*18:.4f} {p[-1]*18:.4f} (x 1/18)'
            log('  [info] bank (e cut at 0.995) ' + msg)
    Bt = bank(n, 13, e_fixed='thermal')
    gt = np.degrees(np.arctan2(np.abs(Bt['ut_perp']), np.abs(Bt['ut_par'])))
    ct = np.minimum((gt/5).astype(int), 17)
    for beta in (1.0, 1.6):
        w = Bt['x']**(beta - 1)
        h = np.bincount(ct, w, 18)
        neff = w.sum()**2/np.sum(w*w)
        p = h/h.sum()
        chi = np.sum((p - 1/18)**2/(1/18))*neff
        chk(f'full thermal (e to 1) -> uniform sky-plane angle, beta {beta}', chi < 40.8,
            f'chi2(17 dof) {chi:.1f}; first/last cell {p[0]*18:.4f} {p[-1]*18:.4f} (x 1/18)')
    h = np.bincount(np.minimum(((Bt['cos3'] + 1)/2*20).astype(int), 19), None, 20)
    chi = np.sum((h/h.sum() - 0.05)**2/0.05)*n
    chk('full thermal -> 3D cos(r,v) uniform (velocity isotropy of the ergodic ensemble)', chi < 43.8, f'chi2(19 dof) {chi:.1f}')
    # depth term sign/size on a toy: z = +1 pc at 100 pc, V = 40 km/s east
    d, z, V = 100.0, 1.0, 40.0
    mu1, mu2 = V/(d - z/2), V/(d + z/2)
    dv = d*(mu2 - mu1)
    chk('depth term -V z/d', abs(dv - (-V*z/d)) < 1e-3*V*z/d, f'exact {dv:.6f} km/s, formula {-V*z/d:.6f}')
    # rotation contract
    v = rot_to_sep(np.array([[np.sin(0.3), np.cos(0.3)]]), np.array([np.degrees(0.3)]))
    chk('rot_to_sep: the separation direction maps to (1, 0)', np.allclose(v, [[1, 0]]), f'{v}')
    log(f'selftest {"PASS" if ok_all else "FAIL"} in {time.time() - t0:.1f} s')
    return ok_all


# ------------------------------------------------------------------ gates
def run_skies(Q, B, sampler, T, sb, gb, groups, truth, nsky, seed):
    st = dict(STD_TRUTH, **truth)
    out = []
    lost = 0
    for i in range(nsky):
        rng = np.random.default_rng([seed, i])
        vt, gam, nl = sim_sky(Q, B, sampler, st, rng)
        lost += nl
        e = estimate(T, np.log(vt), gam, sb, gb, groups)
        out.append(e)
    return out, lost


def collect(res, view, key):
    return np.array([r[view][key] for r in res])


def kappa_vec(gb, sb, view, kap):
    return np.where((gb > 0) if view == 'g' else (sb > 0), kap, 1.0)


def gates(args, log):
    t_start = time.time()
    P, src = get_pairs(args.synthetic)
    m = main_mask(P)
    Pm = subset(P, m)
    n = len(Pm['pair'])
    gb, sb = gbin_of(Pm), Pm['sbin'].astype(int)
    log(f'pairs: {src}; main sample (strata Q1+Q2, theta > 4 arcsec, no companion flag): {n}')
    log('seeds: reference bank 101, truth bank 202, reference draws 303, skies SeedSequence([truth seed, sky index]) with truth seeds listed below')
    B_ref = bank(1_000_000, 101)
    B_tru = bank(1_000_000, 202)
    ref = Ref(Pm, B_ref, K=args.K, seed=303)
    log(f'reference: K = {args.K} draws per pair; pairs whose kE^2 C_E - k^2 C_D is not positive definite: {ref.nneg} (positive part used)')
    T = Tables(ref, np.arange(n), ref_specs())
    log(f'pairs with no reference draw passing the selection: comp0 {T.lost[0].max()}, comp1 {T.lost[1].max()}')
    npg = np.bincount(gb, minlength=7)
    groups = merge_groups(npg)
    log('g_N bins (log10 m/s^2): pairs ' + ', '.join(f'{G_NAMES[g]}: {npg[g]}' for g in range(7)))
    log('after merging bins with < 200 pairs toward higher acceleration: ' + '; '.join(group_name(G) for G in groups))
    log(f'separation bins: pairs ' + ', '.join(f'{S_NAMES[s]}: {np.sum(sb == s)}' for s in range(4)))
    log(f'setup {time.time() - t_start:.1f} s')
    Q = prep(Pm, 1.0, 1.3)
    samplers = {}

    def S(beta=1.6):
        if beta not in samplers:
            samplers[beta] = TruthSampler(B_tru, beta)
        return samplers[beta]
    Qk = {1.0: Q, 1.25: prep(Pm, 1.25, 1.3)}
    NAMES = {v: view_names(v, groups) for v in ('g', 's', 'p')}
    ns = args.nsky
    R = {}
    t1 = time.time()

    def go(name, truth, seed, k=1.0):
        t = time.time()
        R[name], lost = run_skies(Qk[k], B_tru, S(), T, sb, gb, groups, truth, ns, seed)
        log(f'  ran {name}: {ns} skies, seed {seed}, {time.time() - t:.1f} s, draws never passing selection: {lost}')
    go('null', {}, 1000)
    log(f'time per sky {(time.time() - t1)/ns:.3f} s')
    go('null_comp', dict(comp=0.15), 1001)
    go('g1a', {}, 1002, k=1.25)
    go('g1b', dict(alpha=BASE_ALPHA + 0.3), 1003)
    go('g1c_ln', dict(comp=0.15, kick=KICK_LN), 1004)
    kgrid = np.round(np.arange(1.01, 1.2001, args.kstep), 3)
    for view in ('g', 's'):
        for comp in (0.0, 0.15):
            for j, kap in enumerate(kgrid):
                go(f'k_{view}_{comp}_{kap}', dict(comp=comp, kappa=kappa_vec(gb, sb, view, kap)),
                   2000 + 100*(view == 's') + 50*(comp > 0) + j)
    # --------- tables
    allpass = True

    def line_med(view, name, key):
        a = collect(R[name], view, key)
        return np.nanmedian(a, 0), np.nanpercentile(a, 16, 0), np.nanpercentile(a, 84, 0)

    def gate_print(title, view, name, key, target, extra=None):
        nonlocal allpass
        med, p16, p84 = line_med(view, name, key)
        names = NAMES[view]
        okb = np.abs(med[1:] - target) <= 0.03
        ok = bool(np.all(okb))
        if extra is not None:
            ok &= extra(med)
        allpass &= ok
        log(f'{title} [{view} view] {"PASS" if ok else "FAIL"}')
        for i in range(1, len(med)):
            log(f'    {names[i]:>18s}: median {med[i]:.4f}  (16-84: {p16[i]:.4f} to {p84[i]:.4f})  target {target:.3f}  '
                f'{"ok" if okb[i-1] else "OUT"}')
        return ok
    log('')
    log('GATE 1 (Newtonian truths, 200 skies each; 0.03 refers to the median over skies)')
    for view in ('g', 's', 'p'):
        gate_print('Gate 0 (standard truth, reference only) gamma_ceiling', view, 'null', 'gamma_c', 1.0)
        gate_print('Gate 0 (standard truth) gamma_matched', view, 'null', 'gamma_m', 1.0)
        gate_print('Gate 1a (noise k 1.25) gamma_ceiling', view, 'g1a', 'gamma_c', 1.0)
        gate_print('Gate 1b (alpha +0.3) gamma_ceiling', view, 'g1b', 'gamma_c', 1.0)
        gate_print('Gate 1c (companions 0.15, main kick) gamma_matched', view, 'null_comp', 'gamma_m', 1.0)
        med, p16, p84 = line_med(view, 'null_comp', 'gamma_c')
        okc = bool(np.all(med[1:] >= 0.99))
        allpass &= okc
        log(f'Gate 1c ceiling property (gamma_ceiling >= 0.99 every bin) [{view}] {"PASS" if okc else "FAIL"}: '
            + ', '.join(f'{x:.4f}' for x in med[1:]))
        fm = collect(R['null_comp'], view, 'f')
        log(f'    matched f per bin (median over skies; truth 0.15): ' + ', '.join(f'{x:.3f}' for x in np.median(fm, 0)))
        med, p16, p84 = line_med(view, 'g1c_ln', 'gamma_m')
        log(f'Gate 1c, truth kick log-normal (no pass mark) gamma_matched [{view}]: '
            + ', '.join(f'{a:.4f} ({b:.3f}-{c:.3f})' for a, b, c in zip(med[1:], p16[1:], p84[1:])))
        med2 = line_med(view, 'g1c_ln', 'gamma_c')[0]
        log(f'    same skies gamma_ceiling: ' + ', '.join(f'{x:.4f}' for x in med2[1:]))
        for nm in ('null', 'null_comp', 'g1c_ln'):
            dc, dm, fa = (collect(R[nm], view, kk)[:, 0] for kk in ('d_c', 'd_m', 'f'))
            log(f'    ANCHOR absolute offset m_sky - m_ref [{view}] truth {nm}: without companions {np.median(dc):+.4f} '
                f'(16-84 {np.percentile(dc, 16):+.4f} to {np.percentile(dc, 84):+.4f}); matched {np.median(dm):+.4f} '
                f'(16-84 {np.percentile(dm, 16):+.4f} to {np.percentile(dm, 84):+.4f}); anchor f median {np.median(fa):.3f}')
    log('')
    log('ALPHA recovered (median and 16-84 over skies), per separation bin; truth')
    for name, tr in (('null', BASE_ALPHA), ('g1b', BASE_ALPHA + 0.3), ('null_comp', BASE_ALPHA), ('g1a', BASE_ALPHA)):
        for which in ('c', 'm'):
            a = np.array([[ALPHAS[i] for i in r['ia_' + which]] for r in R[name]])
            log(f'  {name:9s} fit {"ceiling" if which == "c" else "matched"}: ' + '; '.join(
                f'{S_NAMES[s].split(" ")[0]} {np.median(a[:, s]):.2f} ({np.percentile(a[:, s], 16):.2f}-{np.percentile(a[:, s], 84):.2f}) truth {tr[s]:.1f}'
                for s in range(4)))
    log('')
    log('GATE 2 (injected kappa in every non-anchor bin; 200 skies each)')
    for view in ('g', 's', 'p'):
        inj = 's' if view == 's' else 'g'
        for comp, key, lab in ((0.0, 'gamma_c', '2a gamma_ceiling, no companions'), (0.15, 'gamma_m', '2b gamma_matched, companions 0.15')):
            for kap in (1.03, 1.05, 1.10, 1.20):
                if f'k_{inj}_{comp}_{kap}' not in R:
                    log(f'  (kappa {kap} not on this run grid)')
                    continue
                gate_print(f'Gate {lab}, kappa {kap:.2f}', view, f'k_{inj}_{comp}_{kap}', key, kap)
            log(f'  bias curve, gate {lab} [{view}] (median - kappa per bin):')
            for kap in kgrid:
                med = line_med(view, f'k_{inj}_{comp}_{kap}', key)[0]
                log(f'    kappa {kap:.2f}: ' + ' '.join(f'{x - kap:+.4f}' for x in med[1:]))
    log('')
    log('GATE 3 (reach: smallest kappa with >= 90% of 200 skies above the 95th percentile of the matching Newtonian skies)')
    reach = {}
    for view in ('g', 's', 'p'):
        names = NAMES[view]
        inj = 's' if view == 's' else 'g'
        for comp, key, null, lab in ((0.0, 'gamma_c', 'null', 'ceiling'), (0.15, 'gamma_m', 'null_comp', 'matched')):
            thr = np.percentile(collect(R[null], view, key), 95, 0)
            rr = []
            for i in range(1, len(names)):
                r_ = None
                for kap in kgrid:
                    a = collect(R[f'k_{inj}_{comp}_{kap}'], view, key)[:, i]
                    if np.mean(a > thr[i]) >= 0.9:
                        r_ = kap
                        break
                rr.append(r_)
            reach[(view, lab)] = rr
            log(f'  {lab} [{view}]: ' + '; '.join(f'{names[i]}: thr {thr[i]:.4f} reach {("%.2f" % r) if r else "> 1.20"}'
                                                    for i, r in zip(range(1, len(names)), rr)))
    log('')
    log(f'ALL GATES {"PASS" if allpass else "NOT ALL PASS (see FAIL lines)"}')
    log(f'total time {time.time() - t_start:.1f} s on one core')
    return allpass


# ------------------------------------------------------------------ sky
def _iv(g, bt, i):
    return f'{g:.4f} ({bt[1][i]:.4f}-{bt[2][i]:.4f}) [{bt[0][i]:.4f}, {bt[3][i]:.4f}]'


def read_exclude(path):
    with open(path) as f:
        return [int(t) for ln in f if ln.strip() and not ln.lstrip().startswith('#') for t in ln.split()]


def read_factors(path):
    with open(path) as f:
        rows = [[float(x) for x in ln.split()] for ln in f if ln.strip() and not ln.lstrip().startswith('#')]
    assert len(rows) == 2 and all(len(r) == 5 for r in rows), 'factor file: two lines of five numbers (k, then kE)'
    return rows


def read_sky(P, kfive, log, nboot=2000, K=200, label='REAL SKY', kEfive=(1.3,)*5, exclude=None,
             nboot_var=None, nrefit=200):
    """the complete sky table: main number with intervals, variants (each with
    its own bootstrap), splits, pooled group, the refit check of the
    bootstrap. P must carry vt and gam (the real ones in mode sky, a simulated
    sky in mode skytest)."""
    t0 = time.time()
    nboot_var = nboot if nboot_var is None else nboot_var
    log(f'{label}: read at {utcnow()}; resamples: main and splits {nboot}, variants {nboot_var}')
    base = np.isin(P['stratum'], (0, 1))
    Pb = subset(P, base)                           # superset: Q1+Q2, all theta, flags included
    kb = k_from_theta(Pb['theta_arcsec'], kfive)
    kEb = k_from_theta(Pb['theta_arcsec'], kEfive)
    log(f'noise factor k on DR4 errors per angular separation (<2, 2-4, 4-10, 10-30, >30 arcsec): {list(kfive)}')
    log(f'factor kE on EDR3 errors (selection step), same slices: {list(kEfive)}')
    B_ref = bank(1_000_000, 101)
    lnvt_b = np.log(Pb['vt'])
    gam_b = Pb['gam']
    sb_b, gb_b = Pb['sbin'].astype(int), gbin_of(Pb)
    m_main = main_mask(Pb)
    refb = Ref(Pb, B_ref, K=K, seed=303, k=kb, kE=kEb)
    specs = ref_specs()
    log(f'pairs Q1+Q2: {len(Pb["pair"])}; main sample: {m_main.sum()}')
    log(f'reference (Q1+Q2 superset): pairs whose kE^2 C_E - k^2 C_D needed clipping to its positive part: {refb.nneg}')
    results = {}

    def analyse(name, ref, rows, lnvt=None, gam=None, nb=nboot, **kw):
        rows = np.asarray(rows)
        lv = lnvt_b if lnvt is None else lnvt
        gm = gam_b if gam is None else gam
        T = Tables(ref, rows, specs)
        groups = merge_groups(np.bincount(ref.gb[rows], minlength=7))
        e = estimate(T, lv[rows], gm[rows], ref.sb[rows], ref.gb[rows], groups, **kw)
        e['n'] = len(rows)
        lost0 = max(T.lost[0, j] for j in set(e['ia_c']) | set(e['ia_m']))
        lost1 = max(T.lost[1, j] for j in set(e['ia_m']))
        e['boot'] = bootstrap(ref, rows, e, lv[rows], ref.sb[rows], ref.gb[rows], nboot=nb,
                              fixed_f=kw.get('fixed_f'))
        edge = {v: [view_names(v, groups)[i] for i in np.nonzero(e[v]['f_edge'])[0]] for v in ('g', 's', 'p')}
        log(f'  [{name}] pairs {len(rows)}; pairs with no surviving reference draw: without kick {lost0}, with kick {lost1}; '
            'max |tail residual| g/s/p ' + '/'.join(f'{np.nanmax(np.abs(e[v]["tail_res"])):.4f}' for v in ('g', 's', 'p'))
            + '; f at 0 or 0.6: ' + '; '.join(f'{v}: {", ".join(edge[v]) or "none"}' for v in ('g', 's', 'p')))
        results[name] = e
        return e
    log('')
    log('DIAGNOSTICS per analysis (reference losses, tail match residuals, f at a grid end)')
    rmain = np.nonzero(m_main)[0]
    em = analyse('main', refb, rmain)
    # ---- variants
    E_c, E_m = em['E_c'], em['E_m']

    def idx(x):
        return int(round(x*10))
    lo_c = [idx(E_c[s]['alpha'][1]) if E_c[s] else em['ia_c'][s] for s in range(4)]
    hi_c = [idx(E_c[s]['alpha'][2]) if E_c[s] else em['ia_c'][s] for s in range(4)]
    lo_m = [idx(E_m[s]['alpha'][1]) if E_m[s] else em['ia_m'][s] for s in range(4)]
    hi_m = [idx(E_m[s]['alpha'][2]) if E_m[s] else em['ia_m'][s] for s in range(4)]
    var = {}
    var['alpha_lo'] = analyse('alpha_lo', refb, rmain, nb=nboot_var, ia_c=lo_c, ia_m=lo_m)
    var['alpha_hi'] = analyse('alpha_hi', refb, rmain, nb=nboot_var, ia_c=hi_c, ia_m=hi_m)
    it20 = specs.index(('t', 0.2))
    var['tables_0.20'] = analyse('tables_0.20', refb, rmain, nb=nboot_var, ia_c=[it20]*4, ia_m=[it20]*4)
    var['comp_fixed_0.10'] = analyse('comp_fixed_0.10', refb, rmain, nb=nboot_var, fixed_f=0.10)
    var['comp_fixed_0.20'] = analyse('comp_fixed_0.20', refb, rmain, nb=nboot_var, fixed_f=0.20)
    var['all_theta'] = analyse('all_theta', refb, np.nonzero(main_mask(Pb, theta_cut=None))[0], nb=nboot_var)
    var['flags_in'] = analyse('flags_in', refb, np.nonzero(main_mask(Pb, flags=True))[0], nb=nboot_var)
    var['Q1_only'] = analyse('Q1_only', refb, np.nonzero(m_main & (Pb['stratum'] == 0))[0], nb=nboot_var)
    var['Q2_only'] = analyse('Q2_only', refb, np.nonzero(m_main & (Pb['stratum'] == 1))[0], nb=nboot_var)
    if exclude is not None:
        ex = np.isin(Pb['pair'], np.asarray(exclude))
        log(f'  variant exclude_listed: {len(exclude)} pair ids listed, {int(np.sum(ex & m_main))} of them in the main sample')
        var['exclude_listed'] = analyse('exclude_listed', refb, np.nonzero(m_main & ~ex)[0], nb=nboot_var)
    Pm = subset(Pb, m_main)
    km, kEm = kb[m_main], kEb[m_main]
    for name, kw in (('k_x0.8', dict(k=0.8*km, kE=kEm)), ('k_x1.25', dict(k=1.25*km, kE=kEm)),
                     ('beta_1.0', dict(k=km, kE=kEm, beta=1.0)), ('beta_2.0', dict(k=km, kE=kEm, beta=2.0)),
                     ('selection_off', dict(k=km, kE=kEm, sel=False)),
                     ('kick_0.02-5', dict(k=km, kE=kEm, kick=KICK_WIDE)), ('kick_lognormal', dict(k=km, kE=kEm, kick=KICK_LN))):
        r = Ref(Pm, B_ref, K=K, seed=303, **kw)
        log(f'  reference of variant {name}: pairs needing the positive-part clip {r.nneg}')
        var[name] = analyse(name, r, np.arange(len(Pm['pair'])), lnvt=np.log(Pm['vt']), gam=Pm['gam'], nb=nboot_var)
        del r
    # ---- step E printout
    log('')
    log('STEP E: eccentricity law from the folded angle, per separation bin (main sample)')
    for lab, E in (('no companions', E_c), ('with matched companions', E_m)):
        log(f'  fit {lab}:')
        for s in range(4):
            if E[s] is None:
                continue
            a, sh = E[s]['alpha'], E[s]['share']
            log(f'    {S_NAMES[s]:>20s}: alpha {a[0]:.1f} ({a[1]:.1f}-{a[2]:.1f}) chi2(6 cells) {a[3]:.1f}{" AT GRID END" if a[5] else ""}; '
                f'tables form share {sh[0]:.2f} ({sh[1]:.2f}-{sh[2]:.2f}) chi2 {sh[3]:.1f}{" AT GRID END" if sh[5] else ""}')
    for q in (0, 1):
        rq = np.nonzero(m_main & (Pb['stratum'] == q))[0]
        Tq = Tables(refb, rq, specs)
        cnt = np.bincount(sb_b[rq]*18 + np.minimum((gam_b[rq]/5).astype(int), 17), minlength=72).reshape(4, 18).astype(float)
        Eq = fit_alpha(cnt, Tq)
        log(f'  stratum Q{q+1} alone (no companions): ' + '; '.join(
            f'{S_NAMES[s].split(" ")[0]} alpha {Eq[s]["alpha"][0]:.1f} ({Eq[s]["alpha"][1]:.1f}-{Eq[s]["alpha"][2]:.1f}) chi2 {Eq[s]["alpha"][3]:.1f}'
            for s in range(4) if Eq[s]))
    # ---- main table
    vtitle = {'g': 'bins of log10 g_N [m/s^2]', 's': 'separation bins', 'p': 'pooled: all pairs with log10 g_N < -10'}
    for view in ('g', 's', 'p'):
        E = em[view]
        names = view_names(view, em['groups'])
        bt = em['boot'][view]
        log('')
        log(f'STEP R, main sample, {vtitle[view]}; gamma_ceiling = reference WITHOUT companions (a CEILING on the velocity '
            'scale, not an estimate); gamma_matched = companion share matched to the tail vt > 1.7')
        log('  columns: gamma (16-84) [5th, 95th] of the resamples; f, observed tail share and count, tail residual, '
            'f at a grid end; off_ceil, off_match = absolute m_sky - m_ref (ln vt); sky and mock(ceiling) vt p25 p50 p75 p90')
        for i in range(len(names)):
            qs = np.exp(np.r_[E['q_sky'][i][:1], E['m_sky'][i], E['q_sky'][i][1:]])
            qm = np.exp(np.r_[E['q_mock_c'][i][:1], E['mN_c'][i], E['q_mock_c'][i][1:]])
            log(f'  {names[i]:>20s} n {E["n"][i]:6d} | ceiling {_iv(E["gamma_c"][i], bt["c"], i)} | '
                f'matched {_iv(E["gamma_m"][i], bt["m"], i)} | f {E["f"][i]:4.2f} tail {E["tail"][i]:6.4f} ({E["ntail"][i]}) '
                f'res {E["tail_res"][i]:+.4f}{" EDGE" if E["f_edge"][i] else ""} | off {E["d_c"][i]:+.4f} {E["d_m"][i]:+.4f} | '
                + ' '.join(f'{x:.3f}' for x in qs) + ' | ' + ' '.join(f'{x:.3f}' for x in qm))
    # ---- variants table
    log('')
    log('VARIANTS: gamma (16-84) [5th, 95th] per bin; the spread of the point values is the systematic interval')
    for view in ('g', 's', 'p'):
        names = view_names(view, em['groups'])
        for key, bk, lab in (('gamma_c', 'c', 'gamma_ceiling'), ('gamma_m', 'm', 'gamma_matched')):
            log(f'  {lab} [{view}] bins: ' + ' | '.join(names[1:]))
            allv = [em[view][key]]
            for vn, ve in [('main', em)] + list(var.items()):
                same = ve['groups'] == em['groups'] or view != 'g'
                nm_ = names if same else view_names(view, ve['groups'])
                row = ' | '.join(_iv(ve[view][key][i], ve['boot'][view][bk], i) for i in range(1, len(nm_)))
                if not same:
                    log(f'    {vn:>16s}: (own bins: {", ".join(nm_[1:])}) {row}')
                    continue
                if vn != 'main':
                    allv.append(ve[view][key])
                log(f'    {vn:>16s}: {row}')
            allv = np.array(allv)
            log(f'    {"syst. min-max":>16s}: ' + ' | '.join(f'{a:.4f}-{b:.4f}' for a, b in zip(allv.min(0)[1:], allv.max(0)[1:])))
            dk = 'd_c' if key == 'gamma_c' else 'd_m'
            log(f'    {"anchor offset":>16s}: main {em[view][dk][0]:+.4f} (f {em[view]["f"][0]:.2f}); ' + '; '.join(
                f'{vn} {ve[view][dk][0]:+.4f}' for vn, ve in var.items()))
    # ---- splits
    log('')
    log('SPLITS (halves defined within each g_N bin of the main sample; each half with its own anchor and alpha fit)')
    gbm = gb_b[rmain]
    split_def = {
        'distance': Pb['dist_pc'][rmain],
        'mass at fixed g_N': Pb['mtot'][rmain],
        'noise/orbital speed': Pb['sig_scaled'][rmain]*kb[rmain],
    }
    splits = [(f'{sname} {hname}', rmain[hm]) for sname, val in split_def.items()
              for hname, hm in (('lower half', _half(val, gbm)), ('upper half', ~_half(val, gbm)))]
    splits += [(f'Q{q+1}', np.nonzero(m_main & (Pb['stratum'] == q))[0]) for q in (0, 1)]
    for nm, rr in splits:
        e = analyse('split ' + nm, refb, rr)
        for view in ('g', 's', 'p'):
            names = view_names(view, e['groups'])
            bt = e['boot'][view]
            log(f'    {nm} [{view}]: ' + '; '.join(
                f'{names[i]} n {e[view]["n"][i]} ceil {_iv(e[view]["gamma_c"][i], bt["c"], i)} '
                f'match {_iv(e[view]["gamma_m"][i], bt["m"], i)} f {e[view]["f"][i]:.2f}'
                for i in range(1, len(names)))
                + f'; ANCHOR off_ceil {e[view]["d_c"][0]:+.4f} off_match {e[view]["d_m"][0]:+.4f} f {e[view]["f"][0]:.2f}')
    # ---- bootstrap check: alpha held fixed against alpha refitted per resample
    if nrefit:
        log('')
        log(f'BOOTSTRAP CHECK (main sample, {nrefit} resamples, same seed): 16-84 width with alpha refitted in every resample '
            'divided by the width with alpha held fixed')
        rr = rmain
        bf = bootstrap(refb, rr, em, lnvt_b[rr], sb_b[rr], gb_b[rr], nboot=nrefit, seed=4321)
        br = boot_refit(refb, rr, em, lnvt_b[rr], gam_b[rr], sb_b[rr], gb_b[rr], nboot=nrefit, seed=4321)
        for view in ('g', 's', 'p'):
            names = view_names(view, em['groups'])
            for bk, lab in (('c', 'ceiling'), ('m', 'matched')):
                wf = bf[view][bk][2] - bf[view][bk][1]
                wr = br[view][bk][1] - br[view][bk][0]
                log(f'  {lab} [{view}]: ' + '; '.join(f'{names[i]} {wr[i]/wf[i]:.2f} ({wr[i]:.4f}/{wf[i]:.4f})'
                                                      for i in range(1, len(names))))
    log(f'anchor tail share and matched f: g view {em["g"]["tail"][0]:.4f} (n {em["g"]["ntail"][0]}), f {em["g"]["f"][0]:.2f}; '
        f's view {em["s"]["tail"][0]:.4f} (n {em["s"]["ntail"][0]}), f {em["s"]["f"][0]:.2f}')
    log(f'{label}: table done in {time.time() - t0:.1f} s')
    return results


def _half(val, gbm):
    low = np.zeros(len(val), bool)
    for g in range(7):
        mm = gbm == g
        if mm.any():
            low[mm] = val[mm] <= np.median(val[mm])
    return low


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['selftest', 'gates', 'skytest', 'sky'])
    ap.add_argument('--synthetic', action='store_true')
    ap.add_argument('--nsky', type=int, default=200)
    ap.add_argument('--K', type=int, default=200)
    ap.add_argument('--kstep', type=float, default=0.01)
    ap.add_argument('--kfile', default=None)
    ap.add_argument('--exclude', default=None)
    ap.add_argument('--out', default=None)
    ap.add_argument('--nboot', type=int, default=2000)
    ap.add_argument('--nboot_var', type=int, default=None)
    ap.add_argument('--nrefit', type=int, default=200)
    args = ap.parse_args()
    lines = []
    t_all = time.time()

    def log(s):
        print(s, flush=True)
        lines.append(s)
    for h in (f'dr4_wx_read.py mode {args.mode}; started {utcnow()} (UTC, from the clock)',
              f'program SHA-256 {sha256(os.path.abspath(__file__))}'):
        log(h)
    if WXC is not None:
        log(f'loader calcs/dr4_wx_common.py SHA-256 {sha256(os.path.join(HERE, "dr4_wx_common.py"))}')
    std = args.nsky == 200 and args.kstep == 0.01 and args.K == 200
    if args.mode == 'selftest':
        selftest(log)
        out = args.out
    elif args.mode == 'gates':
        if not std:
            log(f'NON-STANDARD RUN: nsky {args.nsky}, kstep {args.kstep}, K {args.K} (record not written to data/)')
        gates(args, log)
        out = args.out or (os.path.join(ROOT, 'data', 'dr4_wx_gates_v2.txt') if std else None)
    elif args.mode == 'skytest':
        P, src = get_pairs(args.synthetic)
        five, fiveE = read_factors(args.kfile) if args.kfile else ([1.0]*5, [1.3]*5)
        exclude = read_exclude(args.exclude) if args.exclude else None
        log(f'SKYTEST on SIMULATED skies; pairs: {src}')
        if args.kfile:
            log(f'factor file {os.path.basename(args.kfile)} sha256 {sha256(args.kfile)}: k {five}, kE {fiveE}')
        if args.exclude:
            log(f'exclusion list {os.path.basename(args.exclude)} sha256 {sha256(args.exclude)}: {len(exclude)} pair ids (used as a set of ids only)')
        Q = prep(P, k_from_theta(P['theta_arcsec'], five), k_from_theta(P['theta_arcsec'], fiveE))
        Bt = bank(1_000_000, 202)
        samp = TruthSampler(Bt, 1.6)
        gbP = gbin_of(P)
        for lab, kap, seed in (('SIMULATED NEWTONIAN SKY', 1.0, 4242), ('SIMULATED SKY, KAPPA 1.10 OUTSIDE THE g_N ANCHOR', 1.10, 4243)):
            t1 = time.time()
            vt, gam, nl = sim_sky(Q, Bt, samp, dict(STD_TRUTH, comp=0.10, kappa=np.where(gbP > 0, kap, 1.0)),
                                  np.random.default_rng(seed))
            P['vt'], P['gam'] = vt, gam
            log('')
            log(f'=== {lab}: truth Newton x {kap} for pairs with log10 g_N < -8 (separation-bin anchor partly boosted), '
                f'base alpha, companions 0.10 (main kick), k and kE of the factor file, seed {seed}; never passing {nl}')
            read_sky(P, five, log, nboot=args.nboot, K=args.K, label=lab, kEfive=fiveE, exclude=exclude,
                     nboot_var=args.nboot_var, nrefit=args.nrefit)
            log(f'{lab}: run time {time.time() - t1:.1f} s')
        out = args.out or (os.path.join(ROOT, 'data', 'dr4_wx_skytest.txt')
                           if (args.kfile and args.exclude and not args.synthetic) else None)
    else:
        if not args.kfile:
            raise SystemExit('sky needs --kfile (two lines of five factors: k, then kE)')
        five, fiveE = read_factors(args.kfile)
        exclude = read_exclude(args.exclude) if args.exclude else None
        log(f'factor file {os.path.basename(args.kfile)} sha256 {sha256(args.kfile)}'
            + (f'; exclude file {os.path.basename(args.exclude)} sha256 {sha256(args.exclude)}' if args.exclude else ''))
        P, src = get_pairs(False, keep_velocities=True)
        log(f'pairs: {src} (with the measured vt and gam)')
        read_sky(P, five, log, nboot=args.nboot, K=args.K, kEfive=fiveE, exclude=exclude,
                 nboot_var=args.nboot_var, nrefit=args.nrefit)
        out = args.out or os.path.join(ROOT, 'data', 'dr4_wx_sky.txt')
    log(f'finished {utcnow()}; total run time {time.time() - t_all:.1f} s')
    if out:
        with open(out, 'w', encoding='ascii', newline='\n') as f:
            f.write('\n'.join(lines) + '\n')
        print(f'written {os.path.relpath(out, ROOT)}')


if __name__ == '__main__':
    main()
