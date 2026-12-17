"""dr4_boost_tables.py -- boost tables in which amplitude 1 IS the
Cadoni-Tuveri prediction (occupation law nu = 1/(1 - exp(-sqrt(y))),
a0 = c H0 / 2 pi), for a DR4 test to be registered. No data read, no fit,
no GPU; moves no credence.

Format of the stored tables (data/efe_boost_{simple,be}_g1p2.npy): one
float64 array of shape (2, 512), no header: row 0 = y = 1/r^2 for the
solver grid r = np.logspace(-2, 3, 512) (descending), row 1 = the angle-
averaged radial boost (calcs/qumond_efe_solver.py L13, L63, L89-90). The fit
scripts (stage9i_finealpha.py L137-143, stage9j_stdext.py L120-126) read
`LNY_U, TAB_S = load_tab(simple)` and `_, TAB_B = load_tab(be)`: the ln-y
grid of the BE file is DISCARDED, the simple file's grid is used for both,
and the lookup is np.interp(np.log(gN/A0_CAN), LNY_U, tab, right=1.0) with
the scripts' fixed A0_CAN = 7.99e-7 AU/yr^2.

The a0 issue, solved without any edit of the fit scripts: the new file's
row 0 is BIT-IDENTICAL to the stored y row, read as y_code = gN/A0_CAN,
and row 1 holds the boost at the physical y = y_code * A0_CAN / a0_new.
This is done exactly (no interpolation) by running the project's solver on
the radius grid r * s with s = sqrt(a0_new / A0_CAN): in solver units
(GM = 1, a0 = a0_new) its nodes sit at y_phys = 1/(r s)^2 = y_code A0_CAN/a0_new.
A uniform rescaling of the radius grid is a change of length unit only.

Outputs (refuse to overwrite): data/efe_boost_be_h674.npy,
data/efe_boost_be_h730.npy, data/dr4_boost_tables.txt.
"""
import os, sys, json, hashlib
import numpy as np

OUTS = ['data/efe_boost_be_h674.npy', 'data/efe_boost_be_h730.npy',
        'data/dr4_boost_tables.txt']
for o in OUTS:
    if os.path.exists(o):
        sys.exit(f'{o} exists; refusing to overwrite')

L = []
def P(s=''):
    print(s, flush=True); L.append(s)

# ---- constants: identical to calcs/dr4_prediction_table.py (v2) ----
C = 2.99792458e8; MPC = 3.0856775814913673e22; KPC = MPC/1e3
AU = 1.495978707e11; GMSUN = 1.32712440018e20
# The fit scripts' units: GM = 4 pi^2 AU^3/yr^2 per Msun, so their year is
# the Gaussian year 2 pi sqrt(AU^3 / GM_sun).
YR_G = 2*np.pi*np.sqrt(AU**3/GMSUN)
GM = 4*np.pi**2; A0_CAN = 7.99e-7                  # stage9i L135
A0_CAN_SI = A0_CAN*AU/YR_G**2
GSUN = (233e3)**2/(8.2*KPC)

# ---- the fit scripts' reader, verbatim (stage9i L137-140) ----
def load_tab(path):
    t = np.load(path); y, b = t[0][::-1], t[1][::-1]
    lny = np.log(y); lny_u = np.linspace(lny[0], lny[-1], 512)
    return lny_u, np.interp(lny_u, lny, b)

# ---- the project's solver, exec'd as calcs/stage3r_gext_tables.py does ----
SRC = open('calcs/qumond_efe_solver.py').read()
GRID_LINE = 'r  = np.logspace(-2, 3, NR)'
RES_LINE = 'NR, NMU, LMAX = 512, 96, 16'
assert SRC.count(GRID_LINE) == 1 and SRC.count(RES_LINE) == 1
def load_solver(scale, double=False):
    s = SRC.replace(GRID_LINE, GRID_LINE + '*SCALE_R')
    if double:
        s = s.replace(RES_LINE, 'NR, NMU, LMAX = 1024, 192, 32')
    ns = {'SCALE_R': scale}
    exec(s.split("y = 1.0/r**2")[0], ns)
    return ns

def nu_be(y):
    x = np.sqrt(y); return 1.0/(1.0 - np.exp(-x))
def K_be(y):
    x = np.sqrt(y); return -(x/2.0)/np.expm1(x)
def y_newton_from_total(ytot):          # same bisection as the v2 script
    lo, hi = 1e-8, 1e8
    for _ in range(200):
        mid = np.sqrt(lo*hi)
        if mid*nu_be(mid) < ytot: lo = mid
        else: hi = mid
    return np.sqrt(lo*hi)

STORED = np.load('data/efe_boost_be_g1p2.npy')
Y_ROW = STORED[0].copy()

P('dr4_boost_tables.py -- boost tables with amplitude 1 = the Cadoni-Tuveri')
P('prediction; no data read, no fit, no GPU; moves no credence.')
P(f'solver: calcs/qumond_efe_solver.py, {RES_LINE} (r grid logspace(-2,3,NR)')
P('  times s = sqrt(a0/A0_CAN)); boost = angle-averaged radial force / (GM/r^2)')
P(f'fit-script a0: A0_CAN = {A0_CAN} AU/yr^2 = {A0_CAN_SI:.6e} m/s^2 '
  f'(Gaussian year {YR_G:.1f} s)')
P(f'Sun field V^2/R = {GSUN:.6e} m/s^2, read as TOTAL; Newtonian e_N from '
  'y nu(y) = g/a0')
P()

# ---- 1. rebuild of the stored g1p2 table by the same path (s = 1) ----
ns1 = load_solver(1.0)
b_re = ns1['solve'](ns1['nu_be'], 1.2)
y_re = 1.0/ns1['r']**2
d_re = np.max(np.abs(b_re/STORED[1] - 1))
P('1. REBUILD of data/efe_boost_be_g1p2.npy (a0 = A0_CAN, e_N = 1.2 a0, s = 1):')
P(f'   y row bit-identical: {np.array_equal(y_re, Y_ROW)}; boost bit-identical: '
  f'{np.array_equal(b_re, STORED[1])}; max |rel diff| {d_re:.2e}')
P('   (the original pinned it at "0.00%": data/stage4k_quadrupole.txt L9)')
ok_re = np.array_equal(y_re, Y_ROW) and d_re < 1e-4
P()

# ---- 2. the two new tables ----
NEW = {}
P('2. NEW TABLES')
for H0, path in ((67.4, OUTS[0]), (73.0, OUTS[1])):
    a0 = C*H0*1e3/MPC/(2*np.pi)
    s = np.sqrt(a0/A0_CAN_SI)
    eN = y_newton_from_total(GSUN/a0)
    ns = load_solver(s)
    b = ns['solve'](ns['nu_be'], eN)
    y_phys = 1.0/ns['r']**2
    node = np.max(np.abs(y_phys*a0/A0_CAN_SI/Y_ROW - 1))
    tab = np.stack([Y_ROW, b])
    NEW[H0] = dict(a0=a0, s=s, eN=eN, tab=tab, path=path)
    P(f'   H0 = {H0}: a0 = {a0:.6e} m/s^2 = {a0/A0_CAN_SI:.6f} A0_CAN; '
      f'g/a0 = {GSUN/a0:.5f}; e_N = {eN:.5f} a0 = {eN*a0:.5e} m/s^2; s = {s:.6f}')
    P(f'     node map y_phys*a0/A0_CAN vs stored y row: max rel {node:.1e}')
    # doubled resolution
    ns2 = load_solver(s, double=True)
    b2 = ns2['solve'](ns2['nu_be'], eN)
    yv2 = 1.0/ns2['r']**2
    b2i = np.interp(np.log(y_phys), np.log(yv2[::-1]), b2[::-1])
    dd = np.abs(b2i/b - 1)
    ycode = Y_ROW
    win = (ycode > 3e-3) & (ycode < 4e3)
    NEW[H0]['dd_all'] = float(dd.max()); NEW[H0]['dd_win'] = float(dd[win].max())
    P(f'     doubled NR, NMU, LMAX (1024, 192, 32): max |boost change| '
      f'{100*dd.max():.3f}% over the whole table, {100*dd[win].max():.3f}% '
      f'for y_code in 3e-3..4e3 (pairs 0.2-50 kAU, 0.2-3.2 Msun); '
      f'at y_code {ycode[np.argmax(dd)]:.3g}')
P()

# ---- 3. the check through the scripts' own lookup path ----
P('3. CHECK through the scripts\' path: LNY_U from load_tab(simple g1p2) (the')
P('   grid the scripts use), TAB from load_tab(new file), bst = np.interp(')
P('   np.log(gN/A0_CAN), LNY_U, TAB, right=1.0), gN = GM M / r^2 (AU, yr);')
P('   v/v_N = sqrt(bst) against data/dr4_prediction_table_v2.json (BE, total,')
P('   same H0) at r = 2..20 kAU and the analytic plateau sqrt(nu_e(1+K_e/3))')
P('   at 50 kAU; pass at 0.002.')
LNY_U, _ = load_tab('data/efe_boost_simple_g1p2.npy')
J = json.load(open('data/dr4_prediction_table_v2.json'))
worst = 0.0
SHA = {}
for H0, d in NEW.items():
    tmp_dir = None
    np.save(d['path'], d['tab'])
    _, TAB = load_tab(d['path'])
    lnyb, _tb = load_tab(d['path'])
    same_grid = np.array_equal(lnyb, LNY_U)
    pl = np.sqrt(nu_be(d['eN'])*(1 + K_be(d['eN'])/3))
    P(f'   H0 = {H0}: new file ln-y grid identical to the simple table\'s: {same_grid}')
    for M in (1.0, 1.5, 2.0):
        row = f'     M={M:.1f}'
        for rk in (2, 6, 10, 20, 50):
            gN = GM*M/(rk*1e3)**2
            v = float(np.sqrt(np.interp(np.log(gN/A0_CAN), LNY_U, TAB, right=1.0)))
            ref = J[f'BE|{H0}|total|{M}|{rk}']['sqrt_mean'] if rk != 50 else pl
            worst = max(worst, abs(v - ref))
            row += f'  {rk}k {v:.4f}/{ref:.4f}'
        P(row)
    P(f'     plateau: table at the lowest node sqrt(B) = {np.sqrt(TAB[0]):.4f}, '
      f'analytic {pl:.4f}')
    SHA[d['path']] = hashlib.sha256(open(d['path'], 'rb').read()).hexdigest()
ok_chk = worst < 0.002
P(f'   largest |difference| {worst:.5f} -> {"PASS" if ok_chk else "FAIL"}')
P()
ok_dd = all(d['dd_win'] < 0.003 for d in NEW.values())
P(f'self-checks: rebuild {"PASS" if ok_re else "FAIL"}; doubled resolution '
  f'(< 0.3% in the window) {"PASS" if ok_dd else "FAIL"} (whole table: '
  + ', '.join(f'{100*d["dd_all"]:.3f}%' for d in NEW.values()) + f'); '
  f'lookup check {"PASS" if ok_chk else "FAIL"}')
P()
P('SHA-256')
for p, h in SHA.items():
    P(f'   {h}  {p}')
P()
P('To point a fit run at a new table without editing the fit scripts, a')
P('wrapper replaces ONE source line (stage9i_finealpha.py L142, identical in')
P('stage9j_stdext.py L125):')
P("   _,     TAB_B = load_tab('data/efe_boost_be_g1p2.npy')")
P("-> _,     TAB_B = load_tab('data/efe_boost_be_h674.npy')   (or _h730)")
P('The simple-law line (L141) must stay: it supplies LNY_U, the grid that the')
P('new files share bit for bit. Note: the law is then still labelled "BE" in')
P('the outputs.')
with open(OUTS[2], 'w', encoding='utf-8') as f:
    f.write('\n'.join(L) + '\n')
print(f'saved {OUTS[2]}')
