"""
Paper 1, facts for draft 0.23 (the numbers to be printed after the outside
reads of 2026-12-15/16), recomputed from committed inputs. CPU only.

Run from the repository root:  py -X utf8 calcs/paper1_c28_facts.py
Output: data/paper1_c28_facts.txt (env P1C28_OUT overrides; an existing
output file is never overwritten: the script stops).

Rows C28-xx:
  1  the turn of the east/north axes between the two stars (correction 27):
     the exact formula coded here independently against the loader's
     _triad_turn, the first-order form against the exact one, and the size
     of the removed term per separation bin;
  2  the Cookson-proxy selection: stored mask and stored output, and a
     re-run of calcs/stage7l_cookmask.py's own source (exec, with its save
     line replaced by nothing and its catalogue read replaced by the table
     already open; no line of its cut logic changed);
  3  the companion shares of the stratified fits' draw law (lines copied
     verbatim from calcs/stage9i_finealpha.py, references at each block;
     the fit script is not imported, importing it would run it) and the
     normalized weights of its companion prior;
  4  the model's selection-edge form applied to the data pairs with the
     plain proper-motion difference and with the turn removed;
  5  the mass error, read from data/stage3j_summary.txt (the stored output
     of calcs/stage3j_massbudget.py; not recomputed: that script is a
     top-level script that writes its own output);
  6  RUWE of the 14,071 pairs (pair maximum) and the quartile edges, checked
     against the strata of the shared loader's t3_strata (the verbatim copy
     of the stratified fits' quartile rule).
Data: the pairs come only through calcs/dr4_t3_loader.py (EDR3).
"""
import os
import re
import sys

import numpy as np
from astropy.io import fits

sys.path.insert(0, 'calcs')
import dr4_t3_loader as L  # noqa: E402

OUT = os.environ.get('P1C28_OUT', 'data/paper1_c28_facts.txt')
if os.path.exists(OUT):
    raise SystemExit(f"{OUT} exists; set P1C28_OUT to a new path")

LINES = []
NCHK = [0, 0]


def P(s=''):
    print(s)
    LINES.append(s)


def row(rid, label, value):
    P(f"{rid} | {label} | {value}")


def check(rid, label, ok, detail):
    NCHK[0] += 1
    NCHK[1] += bool(ok)
    P(f"{rid} | CHECK {'PASS' if ok else 'FAIL'} | {label} | {detail}")


P("Paper 1, facts for draft 0.23 (calcs/paper1_c28_facts.py); EDR3 "
  "through calcs/dr4_t3_loader.py; no DR4 table read")
P("row | quantity | value")

d = fits.open(L.CATALOGUE, memmap=False)[1].data

# ---------------------------------------------------------------------------
# 1. the turn of the axes
# ---------------------------------------------------------------------------
_old = os.environ.get('T3_ROT')
os.environ['T3_ROT'] = ''
A0 = L._arrays(d)
os.environ['T3_ROT'] = '1'
A1 = L._arrays(d)
if _old is None:
    del os.environ['T3_ROT']
else:
    os.environ['T3_ROT'] = _old
ok = A1['ok']
row('C28-01', 'pairs', int(ok.sum()))
f = lambda c: np.asarray(d[c], np.float64)[ok]  # noqa: E731
a1, a2 = np.deg2rad(f('ra1')), np.deg2rad(f('ra2'))
d1, d2 = np.deg2rad(f('dec1')), np.deg2rad(f('dec2'))
m1a, m1d, m2a, m2d = f('pmra1'), f('pmdec1'), f('pmra2'), f('pmdec2')
plx = A1['plx'][ok]
# printed formula: e_i, n_i unit east/north vectors; m_i = mu_a*,i e_i +
# mu_d,i n_i; t = 1/2[(m1.e2 - mu_a*1, m1.n2 - mu_d1) + (mu_a*2 - m2.e1,
# mu_d2 - m2.n1)], dot products in closed form with Da = a2 - a1
da = a2 - a1
e1e2 = np.cos(da)
n1e2 = np.sin(d1)*np.sin(da)
e1n2 = -np.sin(d2)*np.sin(da)
n1n2 = np.cos(d1)*np.cos(d2) + np.sin(d1)*np.sin(d2)*np.cos(da)
v1e2 = m1a*e1e2 + m1d*n1e2
v1n2 = m1a*e1n2 + m1d*n1n2
v2e1 = m2a*e1e2 + m2d*e1n2
v2n1 = m2a*n1e2 + m2d*n1n2
tx = 0.5*((v1e2 - m1a) + (m2a - v2e1))
ty = 0.5*((v1n2 - m1d) + (m2d - v2n1))
# first order: Da sin(d_bar) (mu_d_bar, -mu_a*_bar), Da wrapped to +-180 deg
dah = np.deg2rad(((f('ra2') - f('ra1') + 180.0) % 360.0) - 180.0)
sdm = np.sin(0.5*(d1 + d2))
tx1 = dah*sdm*0.5*(m1d + m2d)
ty1 = -dah*sdm*0.5*(m1a + m2a)
spx, spy = L._triad_turn(d, d)
spx, spy = spx[ok], spy[ok]
dmax = max(np.max(np.abs(tx - spx)), np.max(np.abs(ty - spy)))
check('C28-02', 'exact formula against the loader turn, largest |difference| '
      '[mas/yr], mark 1e-9', dmax < 1e-9, f"{dmax:.2e}")
# velocities: perspective term as in the loader block (dr4_t3_loader.py
# L162-178), rebuilt here to compose the printed equation
dec_m = 0.5*(d1 + d2)
dra = ((f('ra2') - f('ra1') + 180.0) % 360.0) - 180.0
sx = dra*np.cos(dec_m)
sy = f('dec2') - f('dec1')
sn = np.maximum(np.hypot(sx, sy), 1e-12)
_pick = A1['pick']
r1 = _pick('radial_velocity1', 'dr2_radial_velocity1', 'rv1')[ok]
r2 = _pick('radial_velocity2', 'dr2_radial_velocity2', 'rv2')[ok]
er1 = _pick('radial_velocity_error1', 'dr2_radial_velocity_error1')[ok]
er2 = _pick('radial_velocity_error2', 'dr2_radial_velocity_error2')[ok]
h1, h2 = np.isfinite(r1), np.isfinite(r2)
w1 = np.where(h1, 1.0/np.maximum(er1, 0.5)**2, 0.0)
w2 = np.where(h2, 1.0/np.maximum(er2, 0.5)**2, 0.0)
rvs = (np.where(h1, r1, 0.0)*w1 + np.where(h2, r2, 0.0)*w2) \
    / np.maximum(w1 + w2, 1e-12)
th = f('sep_AU')/(2.06265e8/plx)
pmc = rvs*th*plx/4.74047
s_d = A1['s_d']
vc = 0.9417*np.sqrt(A1['Mtot_d']/s_d)


def vt_of(TX, TY):
    vx = m2a - m1a - TX + pmc*sx/sn
    vy = m2d - m1d - TY + pmc*sy/sn
    return 4.74047/plx*np.hypot(vx, vy)/vc


vt_ex, vt_fo, vt_off = vt_of(tx, ty), vt_of(tx1, ty1), vt_of(0.0, 0.0)
dv = np.max(np.abs(vt_ex - A1['vt_d']))
check('C28-03', 'scaled velocity from the printed equation against the loader '
      '(T3_ROT=1), largest |difference|, mark 1e-9', dv < 1e-9, f"{dv:.2e}")
dv0 = np.max(np.abs(vt_off - A0['vt_d']))
check('C28-04', 'same with the turn term set to zero against the loader '
      '(T3_ROT unset), mark 1e-12', dv0 < 1e-12, f"{dv0:.2e}")
dfo = np.max(np.abs(vt_fo - vt_ex))
rel = np.max(np.hypot(tx1 - tx, ty1 - ty)
             / np.maximum(np.hypot(tx, ty), 1e-30))
row('C28-05', 'first-order form against the exact one: largest |difference| '
    'in the scaled velocity; largest share of the term',
    f"{dfo:.2e}; {rel:.4f}")
T = 4.74047/plx*np.hypot(spx, spy)
PRINTED = (0.0002, 0.002, 0.010, 0.060)
meds = []
for bi, b in enumerate(L.SBINS):
    m = (s_d >= b[0]) & (s_d < b[1])
    q = T[m]/vc[m]
    meds.append(np.median(q))
    row(f'C28-06.{bi+1}', f'removed term at {b[0]}-{b[1]} kAU (N {int(m.sum())}): '
        'km/s median, p90; over the velocity scale median, p90',
        f"{np.median(T[m]):.4f}, {np.percentile(T[m], 90):.4f}; "
        f"{np.median(q):.4f}, {np.percentile(q, 90):.4f}")
rnd = [float(f"{x:.1g}") for x in meds]
check('C28-07', 'medians over the velocity scale reproduce the printed '
      '0.0002 / 0.002 / 0.010 / 0.060 (one significant digit)',
      all(abs(r_ - p_) < 1e-12 for r_, p_ in zip(rnd, PRINTED)),
      f"{' / '.join(f'{x:.4f}' for x in meds)}")

# ---------------------------------------------------------------------------
# 2. the Cookson-proxy selection
# ---------------------------------------------------------------------------
mask_st = np.load('data/stage7l_cookmask.npy')
r1a = np.asarray(d['dr2_radial_velocity1'], np.float64)
r2a = np.asarray(d['dr2_radial_velocity2'], np.float64)
fill = (np.abs(r1a) >= 1e19) & (np.abs(r2a) >= 1e19)
both = (np.abs(r1a) < 1e19) & (np.abs(r2a) < 1e19)
n_sel, n_fill, n_two = int(mask_st.sum()), int((mask_st & fill).sum()), \
    int((mask_st & both).sum())
row('C28-08', 'stored mask data/stage7l_cookmask.npy: selected; fill value '
    '1e20 in both RV columns; two catalogue RVs', f"{n_sel}; {n_fill}; {n_two}")
txt = open('data/stage4qe_modelfree.txt', encoding='utf-8').read()
mm = re.search(r"of its (\d+) -> \d+ pairs, (\d+) -> \d+ have the fill value"
               r".*?and (\d+) -> \d+ have two", txt)
stored = tuple(int(x) for x in mm.groups()) if mm else None
check('C28-09', 'the counts equal the stored line of data/stage4qe_modelfree.txt',
      stored == (n_sel, n_fill, n_two), f"stored {stored}")
src = open('calcs/stage7l_cookmask.py', encoding='utf-8').read()
S_READ = "d = fits.open('data/edr3_binaries.fits.gz', memmap=False)[1].data"
S_SAVE = "np.save('data/stage7l_cookmask.npy', cook)"
assert src.count(S_READ) == 1 and src.count(S_SAVE) == 1
ns = {'_D': d, '__name__': 'stage7l_cookmask_rerun'}
_so = sys.stdout
sys.stdout = open(os.devnull, 'w')
try:
    exec(src.replace(S_READ, "d = _D").replace(S_SAVE, "pass"), ns)
finally:
    sys.stdout.close()
    sys.stdout = _so
cook = ns['cook']
check('C28-10', 're-run of calcs/stage7l_cookmask.py (save line removed, '
      'catalogue passed in): same rows as the stored mask',
      np.array_equal(cook, mask_st),
      f"{int(cook.sum())} selected, {int((cook & fill).sum())} fill, "
      f"{int((cook & both).sum())} two RVs")
row('C28-11', 'ratio 1421 / pairs with two RVs', f"{1421/n_two:.3f}")

# ---------------------------------------------------------------------------
# 3. companion shares (draw law of calcs/stage9i_finealpha.py)
# ---------------------------------------------------------------------------
MG_T, MS_T, SBINS = L.MG_T, L.MS_T, L.SBINS
N = 500_000                                   # stage9i L255
FCOMP_GRID = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70])   # stage9i L260
noise_pool = [A1['sig_c'][ok][(s_d >= b[0]) & (s_d < b[1])] for b in SBINS]
check('C28-12', 'pool sizes per bin (they set the draws of p[pick] and so the '
      'random stream)', [len(x) for x in noise_pool] == [9950, 2684, 1223, 214],
      str([len(x) for x in noise_pool]))


def build_pop(seed):
    # verbatim from calcs/stage9i_finealpha.py L286-L337, the two T3 blocks
    # (no draws from rng) left out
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
        wd = rng.normal(size=(N,3)); wd /= np.linalg.norm(wd,axis=1,keepdims=True)
        p['comp'][k] = dict(w=w, wd=wd, uc=rng.random(N),
                            mh=q*M_h*valid, P=P_yr)
    return p


for seed in (31, 101):
    p = build_pop(seed)
    vs = [float(np.mean(p['comp'][k]['mh'] > 0)) for k in (1, 2)]
    row(f'C28-13.{seed}', f'seed {seed}: share of drawn slots inside the '
        'validity limits (slot 1, slot 2)', f"{vs[0]:.4f}, {vs[1]:.4f}")
    for fcm in (0.10, 0.20, 0.35):
        act = [p['comp'][k]['uc'] < fcm for k in (1, 2)]   # stage9i L421
        val = [p['comp'][k]['mh'] > 0 for k in (1, 2)]
        any_ = act[0] | act[1]
        anyv = (act[0] & val[0]) | (act[1] & val[1])
        bth = act[0] & act[1]
        row(f'C28-14.{seed}.{int(round(fcm*100)):02d}',
            f'seed {seed}, f_c {fcm:.2f}: pairs with >=1 drawn companion; '
            '>=1 inside the validity limits; both stars drawn',
            f"{any_.mean():.4f}; {anyv.mean():.4f}; {bth.mean():.4f}")
    del p
# the prior: verbatim from calcs/stage9i_finealpha.py L272-L284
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
wpr = np.exp(LNPI - LNPI.max()); wpr /= wpr.sum()
row('C28-15', 'companion prior of the stratified fits, normalized weights on '
    'f_c nodes ' + ' / '.join(f"{x:.2f}" for x in FCOMP_GRID),
    ' / '.join(f"{x:.4f}" for x in wpr))

# ---------------------------------------------------------------------------
# 4. the selection-edge form on the two kinds of velocity
# ---------------------------------------------------------------------------
V0_CEIL, CS_CEIL = 2.106, 2.0      # stage9i L27-L28 (present form)
sig = A1['sig_c'][ok]
dx, dy = m2a - m1a, m2d - m1d
v_pl = 4.74047/plx*np.hypot(dx, dy)
v_tr = 4.74047/plx*np.hypot(dx - spx, dy - spy)
cut = V0_CEIL/np.sqrt(s_d) + CS_CEIL*sig
for bi, b in enumerate(SBINS + [(0.2, 50)]):
    m = (s_d >= b[0]) & (s_d < b[1])
    row(f'C28-16.{bi+1}', f'{b[0]}-{b[1]} kAU (N {int(m.sum())}), no radial-velocity '
        'term in either: above the edge with the plain difference; with the '
        'turn removed; inside->outside; outside->inside',
        f"{int((v_pl[m] > cut[m]).sum())}; {int((v_tr[m] > cut[m]).sum())}; "
        f"{int(((v_pl[m] <= cut[m]) & (v_tr[m] > cut[m])).sum())}; "
        f"{int(((v_pl[m] > cut[m]) & (v_tr[m] <= cut[m])).sum())}")

# ---------------------------------------------------------------------------
# 5. the mass error (stored output of calcs/stage3j_massbudget.py)
# ---------------------------------------------------------------------------
t3j = open('data/stage3j_summary.txt', encoding='utf-8').read()
m1 = re.search(r"per-star sigma_lnM: median ([\d.]+) \(16-84%: \[([\d.]+), ([\d.]+)\]\)", t3j)
m2 = re.search(r"sigma_lnMtot per pair: median ([\d.]+)", t3j)
m3 = re.search(r"sigma_m\(mass\) = 0.5\*sigma_lnMtot: median ([\d.]+) "
               r"\(16-84%: \[([\d.]+), ([\d.]+)\]\)", t3j)
m4 = re.search(r"MS robust width sigma\(M_G\|color\): ([\d.]+) mag", t3j)
check('C28-17', 'the four lines found in data/stage3j_summary.txt (read, not '
      'recomputed)', all(x is not None for x in (m1, m2, m3, m4)), '')
row('C28-18', 'main-sequence width sigma(M_G | colour) [mag]', m4.group(1))
row('C28-19', 'fractional mass error per star: median (16th, 84th percentile)',
    f"{m1.group(1)} ({m1.group(2)}, {m1.group(3)})")
row('C28-20', 'fractional error of the pair total mass: median', m2.group(1))
row('C28-21', 'fractional error of the velocity scale (half the above): median '
    '(16th, 84th percentile)', f"{m3.group(1)} ({m3.group(2)}, {m3.group(3)})")

# ---------------------------------------------------------------------------
# 6. RUWE
# ---------------------------------------------------------------------------
LD = L.t3_load(d=d)
qual = LD['qual']
row('C28-22', 'pairs with pair-maximum RUWE > 1.4: number, share',
    f"{int((qual > 1.4).sum())}, {(qual > 1.4).mean():.4f}")
row('C28-23', 'pairs with pair-maximum RUWE > 2: number, share; maximum',
    f"{int((qual > 2).sum())}, {(qual > 2).mean():.4f}; {qual.max():.2f}")
qe = np.percentile(qual, [25, 50, 75])
row('C28-24', 'quartile edges of pair-maximum RUWE',
    ' / '.join(f"{x:.4f}" for x in qe))
ST = L.t3_strata(LD)
mine = [qual <= qe[0], (qual > qe[0]) & (qual <= qe[1]),
        (qual > qe[1]) & (qual <= qe[2]), qual > qe[2]]
check('C28-25', 'these edges give the same four strata as the loader\'s '
      't3_strata (the stratified fits\' rule)',
      all(np.array_equal(a, b) for a, b in zip(mine, ST['qmasks'])),
      'stratum sizes ' + ' / '.join(str(int(x.sum())) for x in ST['qmasks']))
row('C28-26', 'largest pair-maximum RUWE in the three cleaner quartiles',
    f"{qual[~ST['qmasks'][3]].max():.4f}")

P(f"checks: {NCHK[1]} of {NCHK[0]} PASS")
with open(OUT, 'w', encoding='utf-8') as fo:
    fo.write('\n'.join(LINES) + '\n')
