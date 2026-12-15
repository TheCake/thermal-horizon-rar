"""STAGE 9I — THE FINE-ALPHA DROP SCAN (the 9F successor).
Pre-registered BEFORE any run (decider-adjacent; pre-signed map
56 / 50 / hold-53).

9F's drop world rejects alpha >= 0.5 but its 5-pt grid cannot see
below 0.5.  A_FINE = 0..0.6 step 0.1; PRIMARY = M-DROP fine
marginal (Q1-Q3, per-stratum noise, LNPI on shared fcomp).
POWER GATE (7J fullpow standard): synthetic Q1-Q3 sky at truth
alpha = 0.3 (pre-stated nuisances, multinomial at real counts,
rng 9); null letters blocked unless the machinery recovers it.

Gates: G9I-0 lineage BIT-identity to the 9F npz at shared alphas
{0.0, 0.5}; G9I-1 analytic combiner 1e-12; G9I-2 synthetic census;
G9I-3 cube identity at alpha = 0.5 (bit).
Bars (locked, ORDERED): I-POWER-FAIL / I-SMALL-ALPHA /
I-NEWTON-FLAT / I-GRAY-CARRIED.
Output: data/stage9i_finealpha.txt
"""
import math, re
import numpy as np
# correction #22 (PREREG-FIX2223.md): the model-side selection ceiling is
# the EBRH21 construction cut -- circular 5-Msun form (measured catalog
# edge 2.106 km/s kAU^0.5) + 2*sigma per axis (A8/H4: the sig pool
# carries the 0.5 factor in code and IS the per-axis sigma).
# SEL_LEGACY=1 restores the retired escape form (identity gate only).
import os as _os_sel
V0_CEIL = 2.978 if _os_sel.environ.get('SEL_LEGACY') == '1' else 2.106
CS_CEIL = 2.8284 if _os_sel.environ.get('SEL_LEGACY') == '1' else 2.0
import time
from astropy.io import fits
from scipy.special import logsumexp

L_ = []
def P(s):
    print(s, flush=True)
    L_.append(s)

# T3 (DR4 Test 3, code block B1; calcs/dr4_t3_spec_B1.md, interface of
# SPEC_A.md s.2, the pattern of calcs/stage7j_marginal.py): T3MODE=two =
# the TWO-EPOCH mode. Each simulated pair carries a selection vector S
# (legacy: kernel at 2.83 yr, sigma_S, `keep` exactly as today) and an
# observation vector O (kernel at T3_TOBS, companion direction advanced
# by T3_DT along a circular inner orbit, sigma_O of the SAME picked pair,
# deviates correlated with S's at rho); the histogram is filled from O.
# Default T3MODE='' leaves every legacy path untouched (gate B1). T3_TAG
# enters every output name and every product this script reads back; in
# the legacy mode it is naming-only. New random numbers come ONLY from
# np.random.default_rng([seed, 4]) (wperp) and ([seed, 5]) (h1, h2).
# Extra in this script: T3_FPMSEL also takes 'q:f1,f2,f3,f4' (a fixed
# selection-side inflation per quartile Q1..Q4); T3_FPMX = extra f_pm
# nodes appended to the grid; T3_ETAWR = 'eta,wr' (required off the
# identity point); T3_CELLS = 'seed:law,...' (run a subset of cells);
# T3GATES=1 runs gates B3-B5 and exits. The model log-probability of
# every histogram bin is stored per grid point (data/stage9i_lpp*.npy).
import os
T3MODE = os.environ.get('T3MODE', '')
assert T3MODE in ('', 'two'), T3MODE
T3TWO = (T3MODE == 'two')
# T3 (block C, calcs/dr4_t3_spec_C.md): T3_SRC = 'edr3' (default) | 'dr4'
# (the pulled DR4 rows in env T3_PULLDIR through calcs/dr4_t3_build.py);
# 'dr4' only in T3MODE=two and with T3_SIGO=table
T3_SRC = os.environ.get('T3_SRC', 'edr3')
assert T3_SRC in ('edr3', 'dr4'), T3_SRC
assert T3_SRC == 'edr3' or T3TWO, 'T3_SRC=dr4 needs T3MODE=two'
T3_TAG = os.environ.get('T3_TAG', '')
TAGS = ''
if T3_TAG:
    assert re.fullmatch(r'[a-z0-9]+', T3_TAG), T3_TAG
    TAGS = f'_t3{T3_TAG}'
T3 = dict(two=False)
if not T3TWO:
    for _k in ('T3_TOBS', 'T3_DT', 'T3_RHO', 'T3_FPMSEL', 'T3_SIGO',
               'T3_FPMX', 'T3_ETAWR', 'T3_CELLS', 'T3GATES'):
        assert _k not in os.environ, f'{_k} is set but T3MODE is not two'
else:
    assert T3_TAG, 'T3_TAG is required in T3MODE=two'
    # switches the DR4 chain does not use: asserted OFF (the retired
    # selection form and the fixed-step integrator are identity-gate
    # worlds of corrections #22/#23, never a DR4 run)
    assert _os_sel.environ.get('SEL_LEGACY') != '1' \
        and os.environ.get('ADAPT', '1') != '0', \
        'T3MODE=two: SEL_LEGACY=1 / ADAPT=0 must be off'
    T3['two'] = True
    T3['tobs'] = float(os.environ['T3_TOBS'])
    T3['dt'] = float(os.environ['T3_DT'])
    _r = os.environ['T3_RHO']
    T3['rho'] = 'nested' if _r == 'nested' else float(_r)
    if T3['rho'] != 'nested':
        assert 0.0 <= T3['rho'] <= 1.0, T3['rho']
    _f = os.environ.get('T3_FPMSEL', 'tied')
    if _f == 'tied':
        T3['fsel'] = 'tied'
    elif _f.startswith('q:'):
        T3['fsel'] = tuple(float(x) for x in _f[2:].split(','))
        assert len(T3['fsel']) == 4, T3['fsel']
    else:
        T3['fsel'] = float(_f)
    T3['sigo'] = os.environ['T3_SIGO']
    assert T3['sigo'] == 'table' or T3['sigo'].startswith('scale:'), \
        T3['sigo']
    if T3_SRC == 'dr4':
        assert T3['sigo'] == 'table', 'T3_SRC=dr4 needs T3_SIGO=table'
    _x = os.environ.get('T3_FPMX', '')
    T3['fpmx'] = tuple(float(x) for x in _x.split(',')) if _x else ()
    _e = os.environ.get('T3_ETAWR', '')
    T3['etawr'] = tuple(float(x) for x in _e.split(',')) if _e else None
    if T3['etawr'] is not None:
        assert len(T3['etawr']) == 2, T3['etawr']
    _c = os.environ.get('T3_CELLS', '')
    T3['cells'] = ([(int(x.split(':')[0]), x.split(':')[1])
                    for x in _c.split(',')] if _c else None)
# T3_SEEDX = 'seed,...' (stage 4QF, calcs/stage4qf_spec.md part A): further
# realizations of the model population after SEEDS. They have no 7J cube
# and no 8LB line, so T3MODE=two with T3_ETAWR is required. Unset, nothing
# changes.
_sx = os.environ.get('T3_SEEDX', '')
T3_SEEDX = tuple(int(x) for x in _sx.split(',')) if _sx else ()
if T3_SEEDX:
    assert T3TWO and T3['etawr'] is not None, \
        'T3_SEEDX needs T3MODE=two and T3_ETAWR'

def _t3_fs(qi):
    # T3: the selection-side inflation of stratum qi (None = tied: the
    # f_pm node itself multiplies sigma_S, as in the legacy mode)
    if T3['fsel'] == 'tied':
        return None
    if isinstance(T3['fsel'], tuple):
        return T3['fsel'][qi]
    return T3['fsel']

src = open('calcs/stage2b_population.py').read()
ns = {}
exec(src.split('# ---------- validation')[0], ns)
run = ns['run']
GM = 4*np.pi**2; A0_CAN = 7.99e-7

def load_tab(path):
    t = np.load(path); y, b = t[0][::-1], t[1][::-1]
    lny = np.log(y); lny_u = np.linspace(lny[0], lny[-1], 512)
    return lny_u, np.interp(lny_u, lny, b)
LNY_U, TAB_S = load_tab('data/efe_boost_simple_g1p2.npy')
_,     TAB_B = load_tab('data/efe_boost_be_g1p2.npy')
LNY0, DLNY = LNY_U[0], LNY_U[1]-LNY_U[0]

d = fits.open('data/edr3_binaries.fits.gz', memmap=False)[1].data
plx1, plx2 = d['parallax1'], d['parallax2']
eplx1, eplx2 = d['parallax_error1'], d['parallax_error2']
sep, Rch = d['sep_AU'], d['R_chance_align']
G1m, G2m = d['phot_g_mean_mag1'], d['phot_g_mean_mag2']
plx = 0.5*(plx1+plx2)
MG1 = G1m+5*np.log10(np.maximum(plx1, 1e-6))-10
MG2 = G2m+5*np.log10(np.maximum(plx2, 1e-6))-10
sigv = 4.74047/plx*np.sqrt(d['pmra_error1']**2+d['pmdec_error1']**2
                           + d['pmra_error2']**2+d['pmdec_error2']**2)
ok = (Rch < 0.01) & (plx1 > 5) & (plx2 > 5) \
   & (plx1/np.maximum(eplx1, 1e-6) > 20) & (plx2/np.maximum(eplx2, 1e-6) > 20) \
   & (np.abs(plx1-plx2) < 3*np.hypot(eplx1, eplx2)) \
   & (sep > 200) & (sep < 50000) \
   & (MG1 > 2.6) & (MG1 < 14.2) & (MG2 > 2.6) & (MG2 < 14.2) & (sigv < 0.03)
MG_T = np.array([2.6,3.4,4.2,4.8,5.4,6.0,6.83,7.57,8.16,8.82,9.29,10.05,
                 11.21,12.45,14.26])
MS_T = np.array([1.60,1.33,1.12,1.00,0.90,0.82,0.70,0.64,0.57,0.50,0.44,
                 0.37,0.23,0.162,0.102])
Mtot_d = np.interp(MG1[ok],MG_T,MS_T)+np.interp(MG2[ok],MG_T,MS_T)
s_d = sep[ok]/1e3
dec_m = np.deg2rad(0.5*(d['dec1']+d['dec2']))
dra = (d['ra2']-d['ra1']+180.0) % 360.0 - 180.0
sx_ = dra*np.cos(dec_m); sy_ = d['dec2']-d['dec1']
sn_ = np.maximum(np.hypot(sx_, sy_), 1e-12)
sux_, suy_ = sx_/sn_, sy_/sn_
_cn = list(d.columns.names)
def _pick(*names):
    for n in names:
        if n in _cn: return np.asarray(d[n], dtype=np.float64)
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
th_ = sep/(2.06265e8/plx)
pmcor_ = rvs_*th_*plx/4.74047
vx_ = d['pmra2']-d['pmra1'] + pmcor_*sux_
vy_ = d['pmdec2']-d['pmdec1'] + pmcor_*suy_
vt_d = (4.74047/plx[ok]*np.hypot(vx_[ok], vy_[ok]))/(0.9417*np.sqrt(Mtot_d/s_d))
e_vx = np.sqrt(d['pmra_error1']**2+d['pmra_error2']**2)
e_vy = np.sqrt(d['pmdec_error1']**2+d['pmdec_error2']**2)
cosg = np.abs(sx_*vx_+sy_*vy_)/np.maximum(np.hypot(sx_,sy_)*np.hypot(vx_,vy_),
                                          1e-12)
gam_d = np.degrees(np.arccos(np.clip(cosg, 0, 1)))[ok]
sig_c = ((4.74047/plx)*np.sqrt(0.5*(e_vx**2+e_vy**2)))
SBINS = [(0.2,2),(2,6),(6,20),(20,50)]
SC2 = (np.array([0.63, 3.46, 11.0, 31.6])/31.6)**2
VE = np.logspace(np.log10(0.02), np.log10(6.0), 21)
GE = np.linspace(0, 90, 7)
NV, NG = 20, 6
vcen = np.sqrt(VE[:-1]*VE[1:]); gcen = 0.5*(GE[:-1]+GE[1:])
FLY = np.zeros((NV, NG))
for i in range(NV):
    for j in range(NG):
        FLY[i,j] = (1.0 if (0.5 <= vcen[i] <= 3.0) else 0.0) \
                   * max(30.0-gcen[j], 0.0)
FLY /= max(FLY.sum(), 1e-12)
UNI = np.ones((NV, NG))/(NV*NG)
if T3TWO and T3_SRC == 'dr4':
    # T3 on DR4 (block C): the kept pairs and data velocities come from the
    # DR4 build; sig_c stays EDR3, so sig_c[ok] = sigma_S. T3_VEL=edr3
    # (pull A only): EDR3 velocities as a marked stand-in for the mock
    # gates, first line of the saved text, tags starting with 'ev'.
    from dr4_t3_loader import t3_load
    from dr4_t3_build import EV_LINE
    _LD = t3_load('dr4', T3['sigo'], d=d)
    if not _LD['has_vel']:
        raise SystemExit('T3_SRC=dr4: no velocities (no pull B in '
                         'T3_PULLDIR, and T3_VEL is not edr3); the '
                         'fits need them: add pull B, or set '
                         'T3_VEL=edr3 (pull A only) for the marked '
                         'EDR3 stand-in. Stopped before any GPU work.')
    if _LD['vel_source'] == 'edr3':
        assert T3_TAG.startswith('ev'), \
            'T3_VEL=edr3 (EDR3 velocity stand-in): T3_TAG must start with ev'
        L_.append(EV_LINE)      # printed by the build; saved here first
    ok, s_d, Mtot_d = _LD['ok'], _LD['s_d'], _LD['Mtot_d']
    vt_d, gam_d = _LD['vt_d'], _LD['gam_d']
sig_ok = sig_c[ok]
vc_ok = 0.9417*np.sqrt(Mtot_d/s_d)

def build_stratum(pm):
    D2, PLs, UB, FB = [], [], [], []
    for b in SBINS:
        m = (s_d>=b[0])&(s_d<b[1])&pm
        h,_,_ = np.histogram2d(np.clip(vt_d[m],0.021,5.9), gam_d[m],
                               bins=[VE, GE])
        D2.append(h.astype(float))
        PLs.append(sig_ok[m])
        cutp = V0_CEIL/np.sqrt(s_d[m]) + CS_CEIL*sig_ok[m]
        acc = np.array([(vcen[i]*vc_ok[m] <= cutp).mean()
                        if m.sum() else 0.0 for i in range(NV)])
        for tpl, store in ((UNI, UB), (FLY, FB)):
            t = tpl*acc[:,None]
            store.append(t/max(t.sum(), 1e-12))
    ND = [int(h.sum()) for h in D2]
    return D2, PLs, UB, FB, ND

ALLM = np.ones(len(s_d), dtype=bool)
data_2d, noise_pool, UNI_B, FLY_B, NDATA = build_stratum(ALLM)

N = 500_000
A_FINE = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
A_GRID5 = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
E_GRID  = np.array([1.05, 1.3])
WR_GRID = np.array([0.10, 0.20, 0.30, 0.40, 0.50])
FCOMP_GRID = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70])
FC0 = 0.10
FFLY_GRID = np.array([0.05, 0.10])
FPM_GRID = np.array([1.2, 1.5, 1.8, 2.1, 2.4, 3.0])
KW_GRID = np.array([0.7, 1.0, 1.4])
SQ_GRID = np.array([0.0, 0.1, 0.2, 0.3])
WS2_GRID = np.array([0.0, 0.045])
SEEDS = (31, 101)
if T3_SEEDX:
    SEEDS = SEEDS + tuple(s_ for s_ in T3_SEEDX if s_ not in SEEDS)
prior_eta = -0.5*((E_GRID-1.3)/0.3)**2

pz = np.load('data/stage7jz_prior.npz', allow_pickle=True)
fg, lp = pz['fh_grid'], pz['lnpi_host']
sup = lp > -1e8
gband = pz['conv_band']/0.30
GS = np.linspace(float(gband[0]), float(gband[1]), 25)
fhmin, fhmax = fg[sup].min(), fg[sup].max()
LNPI = np.full(len(FCOMP_GRID), -1e9)
for gi in GS:
    fh_eq = FCOMP_GRID/gi
    m = (fh_eq >= fhmin) & (fh_eq <= fhmax)
    cand = np.full(len(FCOMP_GRID), -1e9)
    cand[m] = np.interp(fh_eq[m], fg, lp)
    LNPI = np.maximum(LNPI, cand)

def build_pop(seed):
    rng = np.random.default_rng(seed)
    p = {}
    u = rng.random(N); lo, hi, g = 0.15, 60.0, -0.6
    p['a_s']  = ((lo**g+u*(hi**g-lo**g))**(1/g))*1e3
    p['u_e']  = rng.random(N)
    p['psi0'] = rng.random(N)*2*np.pi
    nrm = rng.normal(size=(N,3)); nrm /= np.linalg.norm(nrm,axis=1,keepdims=True)
    p['f_ip'] = np.sqrt(np.clip(1-nrm[:,0]**2,0,1))
    p['M_s']  = 0.6+1.8*rng.random(N)
    p['uph']  = rng.random(N)
    xhat = np.zeros((N,3)); xhat[:,0]=1
    ef = xhat-nrm*nrm[:,[0]]
    ef /= np.maximum(np.linalg.norm(ef,axis=1,keepdims=True),1e-12)
    p['ef'] = ef; p['e2'] = np.cross(nrm,ef)
    los = rng.normal(size=(N,3)); los /= np.linalg.norm(los,axis=1,keepdims=True)
    p['los'] = los
    p['u_mix'] = rng.random(N)
    p['pick'] = [rng.integers(0, max(len(noise_pool[bi]),1), N)
                 for bi in range(len(SBINS))]
    p['gn1'], p['gn2'] = rng.normal(size=N), rng.normal(size=N)
    M_h = 0.5*p['M_s']
    p['comp'] = {}
    for k in (1, 2):
        u_q = rng.random(N)
        q = 0.1+0.9*u_q
        logP = rng.normal(5.03, 2.28, N)
        P_yr = 10**logP/365.25
        a_in = (M_h*(1+q)*P_yr**2)**(1/3)
        valid = (a_in < 130.0) & (a_in < p['a_s']/5.0)
        v_orb = 29.78*np.sqrt(M_h*(1+q)/np.maximum(a_in,1e-3))
        u_ = np.pi*2.83/np.maximum(P_yr, 1e-9)
        S = np.where(u_ < 1e-2, 1.0 - u_*u_/10.0,
                     3.0*(np.sin(u_) - u_*np.cos(u_))
                     / np.maximum(u_, 1e-300)**3)
        MGp = np.interp(-np.clip(M_h, MS_T[-1], MS_T[0]), -MS_T, MG_T)
        MGs = np.interp(-np.clip(q*M_h, MS_T[-1], MS_T[0]), -MS_T, MG_T)
        l_ = 10**(-0.4*(MGs-MGp))
        wfac = np.abs(q/(1+q) - l_/(1+l_))
        w = wfac*v_orb*S/4.74047*valid
        if T3['two']:
            # T3: the observation-side amplitude, the same expression
            # with the kernel at T_OBS (deterministic in P: no draw);
            # same series-guarded, SIGNED form
            u_O = np.pi*T3['tobs']/np.maximum(P_yr, 1e-9)
            S_O = np.where(u_O < 1e-2, 1.0 - u_O*u_O/10.0,
                           3.0*(np.sin(u_O) - u_O*np.cos(u_O))
                           / np.maximum(u_O, 1e-300)**3)
            w_O = wfac*v_orb*S_O/4.74047*valid
        wd = rng.normal(size=(N,3)); wd /= np.linalg.norm(wd,axis=1,keepdims=True)
        p['comp'][k] = dict(w=w, wd=wd, uc=rng.random(N),
                            mh=q*M_h*valid, P=P_yr)
        if T3['two']:
            p['comp'][k]['wO'] = w_O
    p['gs'] = rng.normal(size=N)
    if T3['two']:
        # T3: new random numbers come only from SEPARATE generators:
        # wperp (slot 1, slot 2) from default_rng([seed, 4]) only if
        # DT != 0; h1, h2 from default_rng([seed, 5]) only if rho != 1
        # for some pair (verbatim from stage7j_marginal.py)
        g4 = np.random.default_rng([seed, 4])
        for k in (1, 2):
            c = p['comp'][k]
            if T3['dt'] == 0.0:
                c['wdO'] = c['wd']          # no arithmetic, no draw
            else:
                # wperp: unit vector perpendicular to wd (one Gram-
                # Schmidt pass on a Gaussian draw); wd_O = cos(psi) wd +
                # sin(psi) wperp, psi = 2 pi DT / P (circular inner orbit
                # advanced by DT)
                r_ = g4.normal(size=(N, 3))
                r_ -= np.sum(r_*c['wd'], axis=1, keepdims=True)*c['wd']
                r_ /= np.linalg.norm(r_, axis=1, keepdims=True)
                psi_ = 2*np.pi*T3['dt']/c['P']
                c['wdO'] = (np.cos(psi_)[:, None]*c['wd']
                            + np.sin(psi_)[:, None]*r_)
        if not T3['rho_one']:
            g5 = np.random.default_rng([seed, 5])
            p['h1'], p['h2'] = g5.normal(size=N), g5.normal(size=N)
    return p

def e_of_x(p, eta, wr):
    al = np.interp(np.log10(p['a_s']), np.log10([100,500,1000,50000]),
                   [0.6, 1.0, eta, eta])
    e_pow = 0.95*p['u_e']**(1/(1+al))
    # amendment-1 standard: BIT-VERBATIM marginal expression
    erf = 0.95
    e_rad = erf+(0.995-erf)*p['u_e']
    return np.where(p['u_mix'] < wr, e_rad, e_pow)

def vp_c(p, e_s, tab_a):
    a_s, M_s = p['a_s'], p['M_s']
    rp, ra = a_s*(1-e_s), a_s*(1+e_s)
    xg, wg = np.polynomial.legendre.leggauss(32)
    lo_, hi_ = np.log(rp), np.log(ra)
    lr = 0.5*(hi_-lo_)[:,None]*xg[None,:] + 0.5*(hi_+lo_)[:,None]
    r = np.exp(lr)
    gN = GM*M_s[:,None]/r**2
    bst = np.interp(np.log(gN/A0_CAN), LNY_U, tab_a, right=1.0)
    dPhi = np.sum(wg[None,:]*bst*gN*r, axis=1)*0.5*(hi_-lo_)
    return np.sqrt(np.maximum(2*dPhi/(1-(rp/ra)**2), 0))

def project(p, o):
    ef, e2, los = p['ef'], p['e2'], p['los']
    s3 = o[:,0,None]*ef+o[:,1,None]*e2
    v3 = o[:,2,None]*ef+o[:,3,None]*e2
    ssky = s3-los*np.sum(s3*los,axis=1,keepdims=True)
    vsky = v3-los*np.sum(v3*los,axis=1,keepdims=True)
    smag = np.linalg.norm(ssky,axis=1)
    b1 = ssky/np.maximum(smag[:,None],1e-12)
    b2 = np.cross(los, b1)
    b2 /= np.maximum(np.linalg.norm(b2,axis=1,keepdims=True),1e-12)
    vpar = np.sum(vsky*b1,axis=1)
    vper = np.sum(vsky*b2,axis=1)
    return smag, vpar, vper

def eval_block_g(p, prj, D2, PLs, UB, FB, FPM_G, SQ_G):
    """generalized grids; VERBATIM 9A/8Z block at the std grids."""
    smag, vpar, vper = prj
    s_kau = smag/1e3
    out = np.zeros((len(FCOMP_GRID), len(FFLY_GRID), len(FPM_G),
                    len(KW_GRID), len(SQ_G), len(WS2_GRID)))
    for bi, b in enumerate(SBINS):
        idx = np.where((s_kau>=b[0])&(s_kau<b[1]))[0]
        if len(idx) < 500 or len(PLs[bi]) == 0: continue
        vc = 2*np.pi*np.sqrt(p['M_s'][idx]/smag[idx])
        sg0 = PLs[bi][p['pick'][bi][idx] % len(PLs[bi])]/4.74047
        g1_i, g2_i = p['gn1'][idx], p['gn2'][idx]
        sk_i = s_kau[idx]
        gk_full = p['gs'][idx]
        for fi, fcm in enumerate(FCOMP_GRID):
            cvp = np.zeros(len(idx)); cvq = np.zeros(len(idx))
            mh_tot = np.zeros(len(idx))
            for k in (1, 2):
                c = p['comp'][k]
                act = c['uc'][idx] < fcm
                mh_tot += act*c['mh'][idx]
                cvp += act*c['w'][idx]*c['wd'][idx,0]
                cvq += act*c['w'][idx]*c['wd'][idx,1]
            boost = np.sqrt(1+mh_tot/p['M_s'][idx])
            for ki, kwv in enumerate(KW_GRID):
                vp_a = vpar[idx] + kwv*cvp
                vq_a = vper[idx] + kwv*cvq
                for pi, fpm in enumerate(FPM_G):
                    for wi, ws in enumerate(WS2_GRID):
                        if ws == 0.0:
                            vp_n = vp_a*boost + g1_i*sg0*fpm
                            vq_n = vq_a*boost + g2_i*sg0*fpm
                        else:
                            sig_eff = np.sqrt((sg0*fpm)**2
                                              + (ws/4.74047)**2)
                            vp_n = vp_a*boost + g1_i*sig_eff
                            vq_n = vq_a*boost + g2_i*sig_eff
                        vmag = np.hypot(vp_n, vq_n)
                        keep = vmag*4.74047 <= (V0_CEIL/np.sqrt(sk_i)
                                                + CS_CEIL*sg0*4.74047)
                        vtn = (vmag/vc)[keep]
                        gmn = np.degrees(np.arccos(np.clip(
                            np.abs(vp_n[keep])
                            / np.maximum(vmag[keep], 1e-12), 0, 1)))
                        gk = gk_full[keep]
                        for si, sqv in enumerate(SQ_G):
                            vts = vtn*np.exp(sqv*gk)
                            h,_,_ = np.histogram2d(
                                np.clip(vts,0.021,5.9), gmn,
                                bins=[VE, GE])
                            p0 = np.maximum(h/max(h.sum(),1), 1e-5)
                            p0 /= p0.sum()
                            for yi, ff in enumerate(FFLY_GRID):
                                wch = min(FC0*SC2[bi], 0.5)
                                wfl = min(ff*SC2[bi], 0.5)
                                wtot = min(wch+wfl, 0.6)
                                mixc = (wch*UB[bi]
                                        + wfl*FB[bi])/(wch+wfl)
                                pp = (1-wtot)*p0 + wtot*mixc
                                out[fi, yi, pi, ki, si, wi] += \
                                    np.sum(D2[bi]*np.log(pp))
    return out

def eval_pp_cell(p, prj, PLs, UB, FB, cell):
    """pp per s-bin at ONE cell (fi, yi, fpm, ki, sqv, ws=0) —
    the VERBATIM pp construction path of eval_block_g."""
    fi, yi, fpm, ki, sqv = cell
    fcm = FCOMP_GRID[fi]; kwv = KW_GRID[ki]; ff = FFLY_GRID[yi]
    smag, vpar, vper = prj
    s_kau = smag/1e3
    pps = []
    for bi, b in enumerate(SBINS):
        idx = np.where((s_kau>=b[0])&(s_kau<b[1]))[0]
        if len(idx) < 500 or len(PLs[bi]) == 0:
            pps.append(None); continue
        vc = 2*np.pi*np.sqrt(p['M_s'][idx]/smag[idx])
        sg0 = PLs[bi][p['pick'][bi][idx] % len(PLs[bi])]/4.74047
        g1_i, g2_i = p['gn1'][idx], p['gn2'][idx]
        sk_i = s_kau[idx]
        gk_full = p['gs'][idx]
        cvp = np.zeros(len(idx)); cvq = np.zeros(len(idx))
        mh_tot = np.zeros(len(idx))
        for k in (1, 2):
            c = p['comp'][k]
            act = c['uc'][idx] < fcm
            mh_tot += act*c['mh'][idx]
            cvp += act*c['w'][idx]*c['wd'][idx,0]
            cvq += act*c['w'][idx]*c['wd'][idx,1]
        boost = np.sqrt(1+mh_tot/p['M_s'][idx])
        vp_a = vpar[idx] + kwv*cvp
        vq_a = vper[idx] + kwv*cvq
        vp_n = vp_a*boost + g1_i*sg0*fpm
        vq_n = vq_a*boost + g2_i*sg0*fpm
        vmag = np.hypot(vp_n, vq_n)
        keep = vmag*4.74047 <= (V0_CEIL/np.sqrt(sk_i)
                                + CS_CEIL*sg0*4.74047)
        vtn = (vmag/vc)[keep]
        gmn = np.degrees(np.arccos(np.clip(
            np.abs(vp_n[keep])
            / np.maximum(vmag[keep], 1e-12), 0, 1)))
        gk = gk_full[keep]
        vts = vtn*np.exp(sqv*gk)
        h,_,_ = np.histogram2d(np.clip(vts,0.021,5.9), gmn,
                               bins=[VE, GE])
        p0 = np.maximum(h/max(h.sum(),1), 1e-5)
        p0 /= p0.sum()
        wch = min(FC0*SC2[bi], 0.5)
        wfl = min(ff*SC2[bi], 0.5)
        wtot = min(wch+wfl, 0.6)
        mixc = (wch*UB[bi] + wfl*FB[bi])/(wch+wfl)
        pp = (1-wtot)*p0 + wtot*mixc
        pps.append(pp)
    return pps

ship = {}
for ln in open('data/stage8lb_read.txt').read().splitlines():
    mm = re.match(r"\[(simple|BE) (\d+)\] MAP cell: alpha=([\d.]+), "
                  r"wr=([\d.]+), fcomp=([\d.]+), fpm=([\d.]+), "
                  r"kw=([\d.]+), sq=([\d.]+); CENSUS corrected-kernel: "
                  r"mu=\(([\d.]+), ([\d.]+)\)", ln)
    if mm:
        ship[(mm.group(1), int(mm.group(2)))] = dict(
            alpha=float(mm.group(3)), wr=float(mm.group(4)))
assert len(ship) == 4, ship

okv = ok
ruwe = np.maximum(_pick('ruwe1', 'RUWE1'),
                  _pick('ruwe2', 'RUWE2'))[okv]
if T3TWO and T3_SRC == 'dr4':
    ruwe = _LD['qual']      # T3 on DR4: the quality statistic of the build
qs_ = np.percentile(ruwe, [25, 50, 75])
QMASKS = [ruwe <= qs_[0],
          (ruwe > qs_[0]) & (ruwe <= qs_[1]),
          (ruwe > qs_[1]) & (ruwe <= qs_[2]),
          ruwe > qs_[2]]
STRATA = [build_stratum(mk) for mk in QMASKS]

# T3: the shared loader (calcs/dr4_t3_loader.py). In EDR3 mode it must
# return arrays bit-identical to the inline blocks above (checked on every
# two-epoch run; gate B5 hashes them); the observation-side pools come
# from it (same pair order: one pick index = one pair (sigma_S, sigma_O)).
NOISE_O = None; STRATA_O = None; NFPM0 = len(FPM_GRID)
FPM_G9 = FPM_GRID
if T3TWO:
    from dr4_t3_loader import t3_load, t3_strata
    _L = _LD if T3_SRC == 'dr4' else t3_load('edr3', T3['sigo'], d=d)
    _Q = t3_strata(_L)
    assert np.array_equal(_L['ok'], ok) \
        and all(np.array_equal(_L[k_], v_) for k_, v_ in (
            ('s_d', s_d), ('Mtot_d', Mtot_d), ('vt_d', vt_d),
            ('gam_d', gam_d), ('sig_S', sig_ok), ('qual', ruwe))) \
        and all(np.array_equal(a_, b_) for a_, b_ in
                zip(_L['data_2d'] + _L['noise_pool'], data_2d + noise_pool)) \
        and all(np.array_equal(a_, b_) for a_, b_ in zip(_Q['qmasks'], QMASKS)) \
        and all(np.array_equal(a_, b_) for qi in range(4) for a_, b_ in
                zip(_Q['D2'][qi] + _Q['PLs'][qi], STRATA[qi][0] + STRATA[qi][1])), \
        'T3 loader is not bit-identical to the inline blocks'
    NOISE_O = _L['noise_pool_O']
    STRATA_O = _Q['PLOs']
    if T3['fpmx']:
        FPM_G9 = np.concatenate([FPM_GRID, np.array(T3['fpmx'])])

    def _t3_rho_one():
        # rho == 1 for every pair -> the S deviates serve O (no draw)
        if T3['rho'] == 'nested':
            return all(bool(np.all(qo >= qs)) for PO, PS in
                       zip(STRATA_O + [NOISE_O],
                           [s_[1] for s_ in STRATA] + [noise_pool])
                       for qo, qs in zip(PO, PS))
        return T3['rho'] == 1.0
    T3['rho_one'] = _t3_rho_one()
    # the identity point (SPEC_A s.2): the legacy lineage gates G9I-0 /
    # G9I-3 (comparators = the pre-fix 9F tables and 7J cube) are run
    # there and skipped (disclosed) elsewhere: off identity no 9F product
    # is read
    T3['ident'] = (T3['tobs'] == 2.83 and T3['dt'] == 0.0
                   and T3['rho_one'] and T3['fsel'] == 'tied'
                   and T3['sigo'] == 'scale:1')
    if not T3['ident']:
        assert T3['etawr'] is not None, \
            'T3MODE=two off the identity point: T3_ETAWR="eta,wr" required'
    _nout = [[int(np.count_nonzero(
        (vt_d[(s_d>=b[0])&(s_d<b[1])&pm] < VE[0])
        | (vt_d[(s_d>=b[0])&(s_d<b[1])&pm] > VE[-1]))) for b in SBINS]
        for pm in QMASKS]
    print(f"T3 two-epoch: tag {T3_TAG}, T_OBS={T3['tobs']}, DT={T3['dt']}, "
          f"rho={T3['rho']} (rho_one={T3['rho_one']}), fpm_sel={T3['fsel']}"
          f", sigma_O={T3['sigo']}, fpm grid={FPM_G9.tolist()}, "
          f"eta,wr={T3['etawr'] or 'legacy MAP'}, identity={T3['ident']}; "
          f"data pairs outside the histogram range [{VE[0]}, {VE[-1]}] "
          f"per stratum x bin {_nout} (total {sum(map(sum, _nout))} of "
          f"{len(vt_d)}; clipped in, as legacy)", flush=True)

def _t3_deviates(p, idx, sg0, sgO):
    # T3: the O-side noise deviates (verbatim from stage7j_marginal.py).
    # rho == 1 for every pair: the S deviates themselves (no arithmetic,
    # no draw); else rho*g + sqrt(1-rho^2)*h with h from [seed, 5].
    if T3['rho_one']:
        return p['gn1'][idx], p['gn2'][idx]
    rh_ = (np.minimum(1.0, sgO/sg0) if T3['rho'] == 'nested'
           else T3['rho'])
    cs_ = np.sqrt(1.0 - rh_*rh_)
    return (rh_*p['gn1'][idx] + cs_*p['h1'][idx],
            rh_*p['gn2'][idx] + cs_*p['h2'][idx])

T3_RANGE = {}

def eval_block_two(p, prj, D2, PLs, PLOs, UB, FB, FPM_G, SQ_G, fsq,
                   lpp=None, diag=None):
    """T3 two-epoch version of eval_block_g. Every model expression is
    copied verbatim from eval_block_g; S = the legacy vector (sigma_S,
    selection-side inflation fsq or the node itself if fsq is None),
    `keep` on S with the legacy ceiling; O = kernel at T_OBS, direction
    wd_O, sigma_O of the same picked pair, deviates at rho, inflation =
    the f_pm node; the histogram is filled from O. lpp (optional) =
    float64 array (fcomp, ffly, fpm, kw, sq, ws, s-bin, NV, NG) that
    receives log(pp) per histogram bin (NaN where a bin is skipped);
    diag = {'cells': set of (bi, fi, ki, pi, wi)} receives keep counts."""
    smag, vpar, vper = prj
    s_kau = smag/1e3
    out = np.zeros((len(FCOMP_GRID), len(FFLY_GRID), len(FPM_G),
                    len(KW_GRID), len(SQ_G), len(WS2_GRID)))
    n_out = 0; n_all = 0
    for bi, b in enumerate(SBINS):
        idx = np.where((s_kau>=b[0])&(s_kau<b[1]))[0]
        if len(idx) < 500 or len(PLs[bi]) == 0: continue
        vc = 2*np.pi*np.sqrt(p['M_s'][idx]/smag[idx])
        pk_ = p['pick'][bi][idx] % len(PLs[bi])
        sg0 = PLs[bi][pk_]/4.74047
        sgO = PLOs[bi][pk_]/4.74047
        g1_i, g2_i = p['gn1'][idx], p['gn2'][idx]
        d1_i, d2_i = _t3_deviates(p, idx, sg0, sgO)
        sk_i = s_kau[idx]
        gk_full = p['gs'][idx]
        for fi, fcm in enumerate(FCOMP_GRID):
            cvp = np.zeros(len(idx)); cvq = np.zeros(len(idx))
            cvpO = np.zeros(len(idx)); cvqO = np.zeros(len(idx))
            mh_tot = np.zeros(len(idx))
            for k in (1, 2):
                c = p['comp'][k]
                act = c['uc'][idx] < fcm
                mh_tot += act*c['mh'][idx]
                cvp += act*c['w'][idx]*c['wd'][idx,0]
                cvq += act*c['w'][idx]*c['wd'][idx,1]
                cvpO += act*c['wO'][idx]*c['wdO'][idx,0]
                cvqO += act*c['wO'][idx]*c['wdO'][idx,1]
            boost = np.sqrt(1+mh_tot/p['M_s'][idx])
            for ki, kwv in enumerate(KW_GRID):
                vp_a = vpar[idx] + kwv*cvp
                vq_a = vper[idx] + kwv*cvq
                vp_aO = vpar[idx] + kwv*cvpO
                vq_aO = vper[idx] + kwv*cvqO
                for pi, fpm in enumerate(FPM_G):
                    fs_ = fpm if fsq is None else fsq
                    for wi, ws in enumerate(WS2_GRID):
                        if ws == 0.0:
                            vp_n = vp_a*boost + g1_i*sg0*fs_
                            vq_n = vq_a*boost + g2_i*sg0*fs_
                            vp_nO = vp_aO*boost + d1_i*sgO*fpm
                            vq_nO = vq_aO*boost + d2_i*sgO*fpm
                        else:
                            sig_eff = np.sqrt((sg0*fs_)**2
                                              + (ws/4.74047)**2)
                            vp_n = vp_a*boost + g1_i*sig_eff
                            vq_n = vq_a*boost + g2_i*sig_eff
                            sig_effO = np.sqrt((sgO*fpm)**2
                                               + (ws/4.74047)**2)
                            vp_nO = vp_aO*boost + d1_i*sig_effO
                            vq_nO = vq_aO*boost + d2_i*sig_effO
                        vmag = np.hypot(vp_n, vq_n)
                        keep = vmag*4.74047 <= (V0_CEIL/np.sqrt(sk_i)
                                                + CS_CEIL*sg0*4.74047)
                        vmagO = np.hypot(vp_nO, vq_nO)
                        vtn = (vmagO/vc)[keep]
                        gmn = np.degrees(np.arccos(np.clip(
                            np.abs(vp_nO[keep])
                            / np.maximum(vmagO[keep], 1e-12), 0, 1)))
                        gk = gk_full[keep]
                        if diag is not None and \
                                (bi, fi, ki, pi, wi) in diag['cells']:
                            diag[(bi, fi, ki, pi, wi)] = int(keep.sum())
                        for si, sqv in enumerate(SQ_G):
                            vts = vtn*np.exp(sqv*gk)
                            n_out += int(np.count_nonzero(
                                (vts < VE[0]) | (vts > VE[-1])))
                            n_all += vts.size
                            h,_,_ = np.histogram2d(
                                np.clip(vts,0.021,5.9), gmn,
                                bins=[VE, GE])
                            p0 = np.maximum(h/max(h.sum(),1), 1e-5)
                            p0 /= p0.sum()
                            for yi, ff in enumerate(FFLY_GRID):
                                wch = min(FC0*SC2[bi], 0.5)
                                wfl = min(ff*SC2[bi], 0.5)
                                wtot = min(wch+wfl, 0.6)
                                mixc = (wch*UB[bi]
                                        + wfl*FB[bi])/(wch+wfl)
                                pp = (1-wtot)*p0 + wtot*mixc
                                lg_ = np.log(pp)
                                out[fi, yi, pi, ki, si, wi] += \
                                    np.sum(D2[bi]*lg_)
                                if lpp is not None:
                                    lpp[fi, yi, pi, ki, si, wi, bi] = lg_
    T3_RANGE['out'] = T3_RANGE.get('out', 0) + n_out
    T3_RANGE['all'] = T3_RANGE.get('all', 0) + n_all
    return out

def eval_pp_cell_two(p, prj, PLs, PLOs, UB, FB, cell, fsq):
    """T3 two-epoch version of eval_pp_cell (the synthetic-sky pp at
    ONE cell, ws = 0): keep on S, histogram from O (verbatim forms)."""
    fi, yi, fpm, ki, sqv = cell
    fcm = FCOMP_GRID[fi]; kwv = KW_GRID[ki]; ff = FFLY_GRID[yi]
    smag, vpar, vper = prj
    s_kau = smag/1e3
    pps = []
    for bi, b in enumerate(SBINS):
        idx = np.where((s_kau>=b[0])&(s_kau<b[1]))[0]
        if len(idx) < 500 or len(PLs[bi]) == 0:
            pps.append(None); continue
        vc = 2*np.pi*np.sqrt(p['M_s'][idx]/smag[idx])
        pk_ = p['pick'][bi][idx] % len(PLs[bi])
        sg0 = PLs[bi][pk_]/4.74047
        sgO = PLOs[bi][pk_]/4.74047
        g1_i, g2_i = p['gn1'][idx], p['gn2'][idx]
        d1_i, d2_i = _t3_deviates(p, idx, sg0, sgO)
        sk_i = s_kau[idx]
        gk_full = p['gs'][idx]
        cvp = np.zeros(len(idx)); cvq = np.zeros(len(idx))
        cvpO = np.zeros(len(idx)); cvqO = np.zeros(len(idx))
        mh_tot = np.zeros(len(idx))
        for k in (1, 2):
            c = p['comp'][k]
            act = c['uc'][idx] < fcm
            mh_tot += act*c['mh'][idx]
            cvp += act*c['w'][idx]*c['wd'][idx,0]
            cvq += act*c['w'][idx]*c['wd'][idx,1]
            cvpO += act*c['wO'][idx]*c['wdO'][idx,0]
            cvqO += act*c['wO'][idx]*c['wdO'][idx,1]
        boost = np.sqrt(1+mh_tot/p['M_s'][idx])
        vp_a = vpar[idx] + kwv*cvp
        vq_a = vper[idx] + kwv*cvq
        vp_aO = vpar[idx] + kwv*cvpO
        vq_aO = vper[idx] + kwv*cvqO
        fs_ = fpm if fsq is None else fsq
        vp_n = vp_a*boost + g1_i*sg0*fs_
        vq_n = vq_a*boost + g2_i*sg0*fs_
        vp_nO = vp_aO*boost + d1_i*sgO*fpm
        vq_nO = vq_aO*boost + d2_i*sgO*fpm
        vmag = np.hypot(vp_n, vq_n)
        keep = vmag*4.74047 <= (V0_CEIL/np.sqrt(sk_i)
                                + CS_CEIL*sg0*4.74047)
        vmagO = np.hypot(vp_nO, vq_nO)
        vtn = (vmagO/vc)[keep]
        gmn = np.degrees(np.arccos(np.clip(
            np.abs(vp_nO[keep])
            / np.maximum(vmagO[keep], 1e-12), 0, 1)))
        gk = gk_full[keep]
        vts = vtn*np.exp(sqv*gk)
        h,_,_ = np.histogram2d(np.clip(vts,0.021,5.9), gmn,
                               bins=[VE, GE])
        p0 = np.maximum(h/max(h.sum(),1), 1e-5)
        p0 /= p0.sum()
        wch = min(FC0*SC2[bi], 0.5)
        wfl = min(ff*SC2[bi], 0.5)
        wtot = min(wch+wfl, 0.6)
        mixc = (wch*UB[bi] + wfl*FB[bi])/(wch+wfl)
        pp = (1-wtot)*p0 + wtot*mixc
        pps.append(pp)
    return pps

if T3['two'] and os.environ.get('T3GATES') == '1':
    exec(open('calcs/dr4_t3_gates_b.py', encoding='utf-8').read())
    raise SystemExit(0)

t0 = time.time()
P("9I THE FINE-ALPHA DROP SCAN (pre-reg committed BEFORE any run; "
  "decider-adjacent — movement by the pre-signed map ONLY)")
P("")

def a_hat_g(prof, grid):
    i = int(np.argmax(prof))
    ah = float(grid[i]); edge = (i == 0 or i == len(grid)-1)
    if not edge:
        x3, y3 = grid[i-1:i+2], prof[i-1:i+2]
        c2_, c1_, _ = np.polyfit(x3, y3, 2)
        if c2_ < 0:
            aa = -c1_/(2*c2_)
            if grid[i-1] <= aa <= grid[i+1]:
                ah = float(aa)
    return ah, edge, i

def lse_cells(T, axes, ncells):
    return logsumexp(T, axis=axes) - math.log(ncells)
_T = np.log(np.array([[1.0, 2.0], [3.0, 4.0]]))
_v = float(lse_cells(_T, (0, 1), 4))
g1_ok = abs(_v - math.log(2.5)) < 1e-12
P(f"G9I-1 combiner analytic unit check: lse = {_v:.12f} vs "
  f"ln(2.5) = {math.log(2.5):.12f} -> {'PASS' if g1_ok else 'FAIL'}")
P("")

NC_STD = 6*4
if T3TWO:
    NC_STD = len(FPM_G9)*len(SQ_GRID)   # T3: the f_pm nodes incl. T3_FPMX
NC_SHR = 2*3*2
NA = len(A_FINE)

def marg_config(STDz, strata):
    lnZ = np.zeros(NA)
    for ai in range(NA):
        S = LNPI[:, None, None, None].copy()
        for qi in strata:
            S = S + lse_cells(STDz[ai, qi], (2, 4), NC_STD)
        lnZ[ai] = logsumexp(S) - math.log(NC_SHR)
    return lnZ

def summarize(lnZ):
    w = np.exp(lnZ - logsumexp(lnZ))
    am = float(np.sum(w*A_FINE))
    p0 = float(w[0])
    p01 = float(w[0] + w[1])
    dn = float((logsumexp(lnZ[1:]) - math.log(NA-1)) - lnZ[0])
    return w, am, p0, p01, dn

# synthetic truth cell (pre-registered): alpha = 0.3 (A_FINE idx 3);
# fcomp = 0.20 (fi 2), ffly = 0.05 (yi 0), kw = 1.0 (ki 1), ws = 0;
# per-stratum (fpm, sq): Q1 (2.1, 0.0), Q2 (1.8, 0.1), Q3 (1.8, 0.1)
AI_TRUE = 3
TRUTH = {0: (2, 0, 2.1, 1, 0.0),
         1: (2, 0, 1.8, 1, 0.1),
         2: (2, 0, 1.8, 1, 0.1)}

g0_ok = g2_ok = g3_ok = True
rows = []
power = {}
# T3: the legacy lineage gates (G9I-0 vs the 9F archive, G9I-3 vs the 7J
# archive cube) run in the legacy mode and at the identity point with the
# legacy (eta, wr) derivation; elsewhere they are skipped (disclosed)
T3_LG = (not T3['two']) or (T3['ident'] and T3['etawr'] is None)
for seed in SEEDS:
    if T3['two'] and T3['cells'] is not None \
            and seed not in [c_[0] for c_ in T3['cells']]:
        continue
    pf = build_pop(seed)
    for law, TAB in (('simple', TAB_S), ('BE', TAB_B)):
        if T3['two'] and T3['cells'] is not None \
                and (seed, law) not in T3['cells']:
            continue
        if not T3['two'] or T3['etawr'] is None:
            c9 = np.load(f'data/stage7j_cube_full_lker_{seed}_{law}.npy')
            pri = (prior_eta.reshape((1, 2) + (1,)*7)
                   + LNPI.reshape((1, 1, 1, 6, 1, 1, 1, 1, 1)))
            bx = np.unravel_index(np.nanargmax(c9 + pri), c9.shape)
            al_map = A_GRID5[bx[0]]; eta = E_GRID[bx[1]]
            wr = WR_GRID[bx[2]]
            sh = ship[(law, seed)]
            assert all(abs(v-sh[k]) < 1e-9 for v, k in
                       ((al_map, 'alpha'), (wr, 'wr'))), (bx, sh)
        else:
            # T3: (eta, w_rad) = the DR4 full-sample maximum, supplied
            al_map = None; eta, wr = T3['etawr']
        e_f = e_of_x(pf, eta, wr)
        if T3_LG:
            z9f = np.load(f'data/stage9f_tables_{seed}_{law}.npz')
            STD9F = z9f['STD']
        STD = np.zeros((NA, 4, 6, 2, 6, 3, 4, 2))
        SYN = np.zeros((NA, 3, 6, 2, 6, 3, 4, 2))
        if T3['two']:
            # T3: the f_pm axis carries T3_FPMX; the per-bin model
            # log-probabilities (float64; NaN = skipped bin)
            STD = np.zeros((NA, 4, 6, 2, len(FPM_G9), 3, 4, 2))
            SYN = np.zeros((NA, 3, 6, 2, len(FPM_G9), 3, 4, 2))
            LPP = np.full(STD.shape + (len(SBINS), NV, NG), np.nan)
            T3_RANGE.clear()
        syn_D2 = None
        prj_by_ai = {}
        for ai, al in enumerate(A_FINE):
            tab_a = 1.0 + al*(TAB-1.0)
            vp_f = vp_c(pf, e_f, tab_a)
            o_f = run(pf['a_s'], e_f, pf['psi0'], pf['f_ip'],
                      pf['M_s'], pf['uph'], 8, 2500, 5, a0=A0_CAN,
                      tab=tab_a, lny0=LNY0, dlny=DLNY, vp=vp_f)
            prj = project(pf, o_f)
            for qi in range(4):
                if T3['two']:
                    STD[ai, qi] = eval_block_two(
                        pf, prj, STRATA[qi][0], STRATA[qi][1],
                        STRATA_O[qi], STRATA[qi][2], STRATA[qi][3],
                        FPM_G9, SQ_GRID, _t3_fs(qi), lpp=LPP[ai, qi])
                    continue
                STD[ai, qi] = eval_block_g(pf, prj, *STRATA[qi][:4],
                                           FPM_GRID, SQ_GRID)
            if ai == AI_TRUE:
                rng9 = np.random.default_rng(9)
                syn_D2 = []
                for qi in range(3):
                    if T3['two']:
                        pps = eval_pp_cell_two(pf, prj, STRATA[qi][1],
                                               STRATA_O[qi],
                                               STRATA[qi][2],
                                               STRATA[qi][3], TRUTH[qi],
                                               _t3_fs(qi))
                    else:
                        pps = eval_pp_cell(pf, prj, STRATA[qi][1],
                                           STRATA[qi][2], STRATA[qi][3],
                                           TRUTH[qi])
                    D2s = []
                    for bi in range(len(SBINS)):
                        nd = int(STRATA[qi][0][bi].sum())
                        pp = pps[bi]
                        draw = rng9.multinomial(nd, pp.ravel()
                                                / pp.sum())
                        D2s.append(draw.reshape(NV, NG)
                                   .astype(float))
                    syn_D2.append(D2s)
                    ok2 = sum(int(h.sum()) for h in D2s) == \
                        sum(int(h.sum()) for h in STRATA[qi][0])
                    g2_ok &= ok2
                P(f"[{law} {seed}] G9I-2 synthetic census "
                  f"(counts == ND, 3 strata) -> "
                  f"{'PASS' if g2_ok else 'FAIL'}")
            if T3_LG and abs(al - al_map) < 1e-9:
                if T3['two']:
                    # T3 identity point: the two-epoch evaluator on the
                    # full sample at the legacy f_pm grid
                    blk_u = eval_block_two(pf, prj, data_2d, noise_pool,
                                           NOISE_O, UNI_B, FLY_B,
                                           FPM_GRID, SQ_GRID, None)
                else:
                    blk_u = eval_block_g(pf, prj, data_2d, noise_pool,
                                         UNI_B, FLY_B, FPM_GRID,
                                         SQ_GRID)
                sl = np.squeeze(c9[bx[0], bx[1], bx[2]], axis=1)
                dmax = float(np.max(np.abs(blk_u[..., 0] - sl)))
                # A8 cond-15 inversion: the comparator cube is the
                # PRE-FIX archive; under corrections #22/#23 the
                # corrected world must DIFFER (bar 100, measured ~1e3).
                ok3 = dmax >= 100.0
                g3_ok &= ok3
                P(f"[{law} {seed}] G9I-3 cube lineage-BREAK vs pre-fix "
                  f"archive: max|d| = {dmax:.2e} (bar >= 1e2) -> "
                  f"{'PASS' if ok3 else 'FAIL'}")
            prj_by_ai[ai] = prj
        # synthetic tables at every alpha (Q1-Q3)
        for ai in range(NA):
            for qi in range(3):
                if T3['two']:
                    SYN[ai, qi] = eval_block_two(
                        pf, prj_by_ai[ai],
                        syn_D2[qi], STRATA[qi][1], STRATA_O[qi],
                        STRATA[qi][2], STRATA[qi][3], FPM_G9, SQ_GRID,
                        _t3_fs(qi))
                    continue
                SYN[ai, qi] = eval_block_g(
                    pf, prj_by_ai[ai],
                    syn_D2[qi], STRATA[qi][1], STRATA[qi][2],
                    STRATA[qi][3], FPM_GRID, SQ_GRID)
        del prj_by_ai
        if T3_LG:
            # G9I-0, A8 cond-15 inversion: the 9F tables are PRE-FIX
            # archive; corrections #22/#23 require a lineage BREAK
            # (bar 100 at both shared alphas; measured ~3.2e2).
            # (T3: compared on the legacy f_pm nodes only)
            d00 = float(np.max(np.abs(STD[0][:, :, :, :NFPM0]
                                      - STD9F[0])))
            d05 = float(np.max(np.abs(STD[5][:, :, :, :NFPM0]
                                      - STD9F[1])))
            ok0 = (d00 >= 100.0) and (d05 >= 100.0)
            g0_ok &= ok0
            P(f"[{law} {seed}] G9I-0 lineage-BREAK vs 9F archive: "
              f"d(a=0.0) = {d00:.2e}, d(a=0.5) = {d05:.2e} (bar >= 1e2) "
              f"-> {'PASS' if ok0 else 'FAIL'}  "
              f"({(time.time()-t0)/60:.1f} min)")
        else:
            P(f"[{law} {seed}] G9I-0 / G9I-3 lineage gates SKIPPED "
              f"(T3MODE=two off the identity point or T3_ETAWR given; "
              f"no 9F product read)  ({(time.time()-t0)/60:.1f} min)")
        np.savez(f'data/stage9i_tables{TAGS}_{seed}_{law}.npz',
                 STD=STD, SYN=SYN, A_FINE=A_FINE, LNPI=LNPI,
                 eta=eta, wr=wr,
                 synD2=np.array([[syn_D2[qi][bi] for bi in
                                  range(4)] for qi in range(3)]),
                 **({} if not T3['two'] else dict(
                     FPM=FPM_G9, SQ=SQ_GRID,
                     D2=np.array([[STRATA[qi][0][bi] for bi in range(4)]
                                  for qi in range(4)]))))
        if T3['two']:
            # T3: STD[ai, qi, f, y, p, k, s, w] = 0.0 + sum over s-bins
            # bi (in order, skipping NaN bins) of
            # np.sum(D2[qi, bi]*LPP[ai, qi, f, y, p, k, s, w, bi]);
            # SYN the same with synD2[qi] (qi < 3)
            lpath = f'data/stage9i_lpp{TAGS}_{seed}_{law}.npy'
            np.save(lpath, LPP)
            fr_ = T3_RANGE.get('out', 0)/max(T3_RANGE.get('all', 0), 1)
            P(f"T3 [{law} {seed}] log-prob table {lpath} float64 "
              f"shape {LPP.shape} ({LPP.nbytes/1e6:.0f} MB); kept model "
              f"draws outside the histogram range: {fr_:.3e} of "
              f"{T3_RANGE.get('all', 0)}")
            del LPP
        # reads
        zdrop = marg_config(STD, [0, 1, 2])
        zstd = marg_config(STD, [0, 1, 2, 3])
        zsyn = marg_config(SYN, [0, 1, 2])
        wd_, am_d, p0_d, p01_d, dn_d = summarize(zdrop)
        ws_, am_s, p0_s, p01_s, dn_s = summarize(zstd)
        wy_, am_y, p0_y, p01_y, dn_y = summarize(zsyn)
        curve = zdrop - zdrop[0]
        P(f"[{law} {seed}] M-DROP lnZ(a)-lnZ(0) = "
          + "/".join(f"{x:+.1f}" for x in curve))
        P(f"[{law} {seed}] M-DROP fine: w(a) = "
          + "/".join(f"{x:.3f}" for x in wd_)
          + f"; a_marg = {am_d:.3f}, P(a=0) = {p0_d:.3f}, "
            f"P(a<=0.1) = {p01_d:.3f}, dN = {dn_d:+.1f}")
        P(f"[{law} {seed}] M-STD  fine: w(a) = "
          + "/".join(f"{x:.3f}" for x in ws_)
          + f"; a_marg = {am_s:.3f}, P(a=0) = {p0_s:.3f}, "
            f"dN = {dn_s:+.1f}")
        for qi in range(4):
            lnq = np.zeros(NA)
            for ai in range(NA):
                lnq[ai] = float(logsumexp(
                    STD[ai, qi]
                    + LNPI.reshape(6, 1, 1, 1, 1, 1))
                    - math.log(NC_STD*NC_SHR))
            wq = np.exp(lnq - logsumexp(lnq))
            amq = float(np.sum(wq*A_FINE))
            P(f"    Q{qi+1}-alone: w(a) = "
              + "/".join(f"{x:.2f}" for x in wq)
              + f"; a_marg = {amq:.3f}")
        prof_d = np.array([float(np.max(
            sum(STD[ai, qi].max(axis=(2, 4)) for qi in (0, 1, 2))
            + LNPI.reshape(6, 1, 1, 1))) for ai in range(NA)])
        ah_d, ed_d, _ = a_hat_g(prof_d, A_FINE)
        P(f"[{law} {seed}] profile a_hat(drop, fine) = {ah_d:.3f}"
          + (" EDGE" if ed_d else ""))
        okp = (am_y >= 0.15) and (p0_y <= 0.35)
        power[(law, seed)] = okp
        P(f"[{law} {seed}] G9I-P power (truth a=0.3): w(a) = "
          + "/".join(f"{x:.3f}" for x in wy_)
          + f"; recovered a_marg = {am_y:.3f}, P(a=0) = {p0_y:.3f} "
            f"-> {'PASS' if okp else 'FAIL'}")
        rows.append(dict(law=law, seed=seed, am=am_d, p0=p0_d,
                         p01=p01_d, pw=okp))
        P("")

if not (g0_ok and g1_ok and g2_ok and g3_ok):
    P("GATES FAILED (G9I-0 " + ('PASS' if g0_ok else 'FAIL')
      + ", G9I-1 " + ('PASS' if g1_ok else 'FAIL')
      + ", G9I-2 " + ('PASS' if g2_ok else 'FAIL')
      + ", G9I-3 " + ('PASS' if g3_ok else 'FAIL')
      + ") - STOP; DO NOT QUOTE; verdict WITHHELD")
else:
    P("GATES: G9I-0 4/4, G9I-1, G9I-2 4/4, G9I-3 4/4 - ALL PASS")
    if not T3_LG:
        P("T3: G9I-0 and G9I-3 were SKIPPED (off the identity point); "
          "the line above counts them as passed only by convention")
    P("")
    npf = sum(1 for r in rows if not r['pw'])
    n2 = sum(1 for r in rows if (0.10 <= r['am'] <= 0.45
                                 and r['p0'] <= 0.35))
    n3 = sum(1 for r in rows if (r['p01'] >= 0.60 and r['pw']))
    P(f"I-bars: POWER-FAIL rows {npf}/4; SMALL-ALPHA rows {n2}/4; "
      f"NEWTON-FLAT rows {n3}/4")
    if npf >= 2:
        P("==> 9I VERDICT (locked grammar): POWER-FAIL-CARRIED - "
          "the machinery cannot recover the injected small alpha; "
          "null letters BLOCKED; rows stand as measurements.")
        P("    CREDENCE (pre-signed map): HOLD 53.")
    elif n2 >= 3:
        P("==> 9I VERDICT (locked grammar): I-SMALL-ALPHA - the "
          "clean-quartile kinematics ALLOW a small interior boost; "
          "the fitted channel and the model-light core reconcile "
          "at deflated amplitude.")
        P("    CREDENCE (pre-signed map): anomaly-real 53 -> 56.")
    elif n3 >= 3:
        P("==> 9I VERDICT (locked grammar): I-NEWTON-FLAT - the "
          "clean-quartile kinematics exclude even small boosts at "
          "fitted grade (power demonstrated); the fitted channel "
          "is fully quality-carried.")
        P("    CREDENCE (pre-signed map): anomaly-real 53 -> 50.")
    else:
        P("==> 9I VERDICT (locked grammar): I-GRAY-CARRIED - rows "
          "stand as measurements.")
        P("    CREDENCE (pre-signed map): HOLD 53.")
P(f"\ndone ({(time.time()-t0)/60:.1f} min)")

with open(f'data/stage9i_finealpha{TAGS}.txt', 'w') as f:
    f.write("\n".join(L_) + "\n")
print(f"\nsaved: data/stage9i_finealpha{TAGS}.txt")
