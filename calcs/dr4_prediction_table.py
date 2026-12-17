"""dr4_prediction_table.py -- what amplitude 1 of the EDR3 fits predicts.

Describes the forward model of the EDR3 fits (calcs/stage9i_finealpha.py,
calcs/stage9j_stdext.py); no data read, no DR4 file, no fit, no GPU; moves
no credence.

A. From the STORED boost tables data/efe_boost_{simple,be}_g1p2.npy, read
   exactly as the fit scripts read them (load_tab: reversed, resampled to
   512 uniform ln y nodes; np.interp(ln(gN/A0_CAN), LNY_U, tab, right=1.0)),
   the force factor B_A = 1 + A (B - 1) and v/v_N = sqrt(B_A) at A = 1, 0.5
   for M = 1.0, 1.5, 2.0 Msun and r = 0.5 ... 50 kAU (g_N = G M / r^2, r
   taken as the 3D separation).
B. Analytic comparisons from the formulas: (i) no external field, nu(y);
   (ii) external-field-dominated QUMOND limit, angle-averaged radial force:
   v/v_N = sqrt(nu_e (1 + K_e/3)), K = dln nu / dln y at the Newtonian
   external field y_e; for e_N = 1.2 a0 (the tables) and for the observed
   field at the Sun V^2/R (V = 233 km/s, R = 8.2 kpc) read as TOTAL (solve
   y nu(y) = g/a0) and as NEWTONIAN; a0 = c H0 / 2 pi (H0 67.4, 73.0) and
   the code's a0.
C. Per separation bin of the fits, the range of v/v_N at A = 1 for M = 1.5.
Output: data/dr4_prediction_table.txt (refuses to overwrite).

v2 (run with argument `v2`; 2026-12-16, added after the first output was
written; sections A-C and the self-checks are unchanged and printed again):
D. The project's own QUMOND solver (calcs/qumond_efe_solver.py, its `solve`
   machinery exec'd as calcs/stage3r_gext_tables.py does, and a copy of
   `solve` that also returns the multipole coefficients so the radial force
   can be evaluated at mu = -1, 0, +1) solved at the Newtonian external
   field that corresponds to the Sun's observed field V^2/R for each law and
   each a0 = c H0 / 2 pi (H0 67.4, 73.0), read once as TOTAL (y nu(y) = g/a0)
   and once as NEWTONIAN. Grid: M = 1.0, 1.5, 2.0; r = 2, 6, 10, 20 kAU.
   Printed: sqrt(<F>) (the pipeline's convention: angle-averaged radial
   force), <sqrt F> over solid angle, the radial force factor with the
   internal Newtonian pull along the field (mu = -1), against it (mu = +1)
   and across it (mu = 0); the analytic EFE limit beside it.
E. Amplitude of the present stored tables (a0 1.2e-10, e_N 1.2 a0) that
   the Cadoni-Tuveri prediction corresponds to: A = (F_CT - 1)/(B_tab - 1).
Extra self-checks: S6 the copy of `solve` reproduces `solve` bit for bit;
S7 EFE-limit identities of the solver at y = 1e-4 (axis nu_e, across
nu_e (1 + K/2), mean nu_e (1 + K/3)) within 1 per cent; S8 convergence of
one solve at doubled NR, NMU, LMAX (printed, pass at 0.5 per cent in v).
Output v2: data/dr4_prediction_table_v2.txt and .json (refuse to overwrite).
"""
import os, sys, json
import numpy as np

V2 = 'v2' in sys.argv[1:]
OUT = 'data/dr4_prediction_table_v2.txt' if V2 else 'data/dr4_prediction_table.txt'
if os.path.exists(OUT):
    sys.exit(f'{OUT} exists; refusing to overwrite')

L = []
def P(s=''):
    print(s); L.append(s)

# ---- the fit scripts' constants and table reader (stage9i L135-143) ----
GM = 4*np.pi**2; A0_CAN = 7.99e-7          # AU^3/yr^2/Msun ; AU/yr^2
def load_tab(path):
    t = np.load(path); y, b = t[0][::-1], t[1][::-1]
    lny = np.log(y); lny_u = np.linspace(lny[0], lny[-1], 512)
    return lny_u, np.interp(lny_u, lny, b)
LNY_U, TAB_S = load_tab('data/efe_boost_simple_g1p2.npy')
_,     TAB_B = load_tab('data/efe_boost_be_g1p2.npy')
TABS = {'simple': TAB_S, 'BE': TAB_B}

AU = 1.495978707e11; YR = 3.15576e7         # m ; Julian year s
A0_SI_CODE = A0_CAN*AU/YR**2
C = 2.99792458e8; MPC = 3.0856775814913673e22; KPC = MPC/1e3

def nu_simple(y): return 0.5 + np.sqrt(0.25 + 1.0/y)
def nu_be(y):
    x = np.sqrt(y); return 1.0/(1.0 - np.exp(-x))
def K_simple(y):   # dln nu / dln y
    return -(1.0/y)/(2.0*np.sqrt(0.25 + 1.0/y)*nu_simple(y))
def K_be(y):
    x = np.sqrt(y); return -(x/2.0)/np.expm1(x)
NU = {'simple': (nu_simple, K_simple), 'BE': (nu_be, K_be)}

def boost_tab(law, gN):       # gN in AU/yr^2, the fit's lookup
    return np.interp(np.log(gN/A0_CAN), LNY_U, TABS[law], right=1.0)

def efe_limit(law, yN):
    nu, K = NU[law]
    return nu(yN)*(1.0 + K(yN)/3.0)

def y_newton_from_total(law, ytot):
    nu = NU[law][0]
    lo, hi = 1e-8, 1e8
    for _ in range(200):
        mid = np.sqrt(lo*hi)
        if mid*nu(mid) < ytot: lo = mid
        else: hi = mid
    return np.sqrt(lo*hi)

P('dr4_prediction_table.py -- describes the forward model of the EDR3 fits;')
P('no data read, no DR4 file, no fit; moves no credence.')
P(f'code a0 = A0_CAN = {A0_CAN} AU/yr^2 = {A0_SI_CODE:.4e} m/s^2 (Julian yr)')
P('tables: data/efe_boost_{simple,be}_g1p2.npy = QUMOND solver at Newtonian')
P(f'  external field e_N = 1.2 a0 = {1.2*A0_SI_CODE:.3e} m/s^2; boost = angle-')
P('  averaged radial internal force / G M r^-2 (calcs/qumond_efe_solver.py L63)')
P('amplitude: tab_a = 1 + A (TAB - 1) (stage9i L878, stage9j L797), linear,')
P('  also above A = 1 (nodes 0.7..1.2 of 9J).')
P()

# ---- self-checks ----
P('SELF-CHECKS')
ok1 = all(abs(TABS[l][-1] - 1.0) < 1e-3 for l in TABS) and \
      all(abs(boost_tab(l, 1e4*A0_CAN*10) - 1.0) == 0 for l in TABS)
P(f'  S1 table at y = 1e4 within 1e-3 of 1, and right=1.0 above: '
  f'{TAB_S[-1]:.6f} {TAB_B[-1]:.6f} -> {"PASS" if ok1 else "FAIL"}')
yy = 1e-8
r2 = [nu_simple(yy)*np.sqrt(yy), nu_be(yy)*np.sqrt(yy)]
ok2 = all(abs(v - 1) < 1e-3 for v in r2)
P(f'  S2 no-EFE nu(y) sqrt(y) at y=1e-8: simple {r2[0]:.6f}, BE {r2[1]:.6f} '
  f'-> {"PASS" if ok2 else "FAIL"}')
ok3 = abs(A0_SI_CODE/1.2e-10 - 1) < 2e-3
P(f'  S3 code a0 in SI = 1.20e-10 within 0.2%: {A0_SI_CODE:.5e} -> '
  f'{"PASS" if ok3 else "FAIL"}')
traw = {l: np.load(f'data/efe_boost_{f}_g1p2.npy') for l, f in
        (('simple', 'simple'), ('BE', 'be'))}
dev = max(np.max(np.abs(boost_tab(l, traw[l][0][::7]*A0_CAN)/traw[l][1][::7]-1))
          for l in TABS)
ok4 = dev < 2e-3
P(f'  S4 fit lookup reproduces raw table nodes (every 7th): max dev '
  f'{dev:.2e} -> {"PASS" if ok4 else "FAIL"}')
# S5: analytic K by finite difference
yt = np.array([0.3, 1.2, 5.0]); h = 1e-6
kfd = {l: (np.log(NU[l][0](yt*(1+h))) - np.log(NU[l][0](yt*(1-h))))/
          (np.log(1+h) - np.log(1-h)) for l in NU}
ok5 = all(np.max(np.abs(kfd[l] - NU[l][1](yt))) < 1e-6 for l in NU)
P(f'  S5 K = dln nu/dln y analytic vs finite difference: '
  f'{"PASS" if ok5 else "FAIL"}')
P()

# ---- A + B(i) ----
MS = (1.0, 1.5, 2.0)
SK = (0.5, 1, 2, 4, 6, 10, 20, 50)
P('A. STORED TABLES (e_N = 1.2 a0 Newtonian, a0 = 1.2e-10): force factor B and')
P('   v/v_N = sqrt(B_A) at A = 1 and A = 0.5; B(i) = nu(y) with no external')
P('   field (same a0), shown as v/v_N; y = g_N/a0 internal.')
for law in ('simple', 'BE'):
    P(f'  law {law}')
    P(f'   {"M":>4} {"s/kAU":>6} {"y_int":>9} {"B(A=1)":>8} {"v/vN A=1":>9} '
      f'{"v/vN A=.5":>9} {"noEFE v/vN":>10}')
    for M in MS:
        for s in SK:
            gN = GM*M/(s*1e3)**2
            y = gN/A0_CAN
            B = float(boost_tab(law, gN))
            P(f'   {M:>4.1f} {s:>6g} {y:>9.4f} {B:>8.4f} {np.sqrt(B):>9.4f} '
              f'{np.sqrt(1+0.5*(B-1)):>9.4f} {np.sqrt(NU[law][0](y)):>10.4f}')
P()

# ---- B(ii) ----
P('B(ii). EXTERNAL-FIELD-DOMINATED QUMOND LIMIT, angle-averaged radial force:')
P('   v/v_N = sqrt(nu_e (1 + K_e/3)), independent of M and s (valid for y_int << y_e)')
H = {'H0=67.4': 67.4, 'H0=73.0': 73.0}
A0S = {f'cH0/2pi {k}': C*v*1e3/MPC/(2*np.pi) for k, v in H.items()}
A0S['code 1.2e-10'] = A0_SI_CODE
gsun = (233e3)**2/(8.2*KPC)
P(f'   observed field at the Sun V^2/R = {gsun:.4e} m/s^2')
P(f'   {"a0 choice":>20} {"a0 m/s2":>10} {"field":>24} {"law":>6} '
  f'{"y_e(N)":>7} {"nu_e":>6} {"K_e":>7} {"v/vN":>7}')
BII_TAB = {}
for law in ('simple', 'BE'):
    BII_TAB[law] = efe_limit(law, 1.2)
    P(f'   {"tables":>20} {A0_SI_CODE:>10.4e} {"e_N = 1.2 a0 (Newtonian)":>24} '
      f'{law:>6} {1.2:>7.4f} {NU[law][0](1.2):>6.4f} {NU[law][1](1.2):>7.4f} '
      f'{np.sqrt(BII_TAB[law]):>7.4f}')
for name, a0 in A0S.items():
    for kind in ('total', 'Newtonian'):
        for law in ('simple', 'BE'):
            yg = gsun/a0
            ye = y_newton_from_total(law, yg) if kind == 'total' else yg
            P(f'   {name:>20} {a0:>10.4e} {"Sun V2/R as "+kind:>24} {law:>6} '
              f'{ye:>7.4f} {NU[law][0](ye):>6.4f} {NU[law][1](ye):>7.4f} '
              f'{np.sqrt(efe_limit(law, ye)):>7.4f}')
P()
P('   tables vs B(ii) at the same e_N = 1.2 a0 (v/v_N, A = 1):')
for law in ('simple', 'BE'):
    P(f'   {law:>6}: y_int  table  B(ii)  table/B(ii)-1')
    for y in (1e-6, 1e-4, 1e-2, 0.05, 0.1, 0.3, 1.0):
        vt = np.sqrt(float(boost_tab(law, y*A0_CAN)))
        vb = np.sqrt(BII_TAB[law])
        P(f'          {y:>7.0e} {vt:.4f} {vb:.4f} {100*(vt/vb-1):+.2f}%')
P()

# ---- C ----
P('C. PER SEPARATION BIN, M = 1.5 Msun, A = 1: range of v/v_N over the bin')
P('   (r = s; 2000 log-spaced points per bin)')
BINS = ((0.2, 2), (2, 6), (6, 20), (20, 50))
for lo, hi in BINS:
    s = np.logspace(np.log10(lo), np.log10(hi), 2000)
    gN = GM*1.5/(s*1e3)**2
    row = f'   {lo:>4g}-{hi:<3g} kAU (y_int {gN[-1]/A0_CAN:.3f}-{gN[0]/A0_CAN:.2f}):'
    for law in ('simple', 'BE'):
        v = np.sqrt(boost_tab(law, gN))
        vh = np.sqrt(1 + 0.5*(boost_tab(law, gN) - 1))
        row += f'  {law} {v.min():.4f}-{v.max():.4f} (A=.5 {vh.min():.4f}-{vh.max():.4f})'
    P(row)
P()
CHECKS = [ok1, ok2, ok3, ok4, ok5]

if V2:
    GMSUN = 1.32712440018e20
    SOLVER_SRC = open('calcs/qumond_efe_solver.py').read()

    # copy of solve() L30-64 of calcs/qumond_efe_solver.py, verbatim except
    # that it also returns the multipole coefficients A, B, nuE
    SOLVE_FULL = '''
def solve_full(nu, eN):
    gr = -1.0/R**2 + eN*MU
    gt = -eN*ST
    f = nu(np.hypot(gr, gt)) - 1.0
    Ar, At = f*gr, f*gt
    dAr = np.gradient(R**2*Ar, np.log(r), axis=0)/R**3
    dAt = -np.gradient(ST*At, mu, axis=1)/R
    S = -(dAr + dAt)
    Sl = np.array([(2*l+1)/2*np.sum(wmu*S*Pl[l], axis=1) for l in range(LMAX+1)])
    A = np.zeros((LMAX+1, NR)); B = np.zeros((LMAX+1, NR))
    dr = np.diff(r)
    for l in range(LMAX+1):
        g_in = Sl[l]*r
        for i in range(NR-1):
            q = (r[i]/r[i+1])**(l+1)
            A[l, i+1] = A[l, i]*q + 0.5*dr[i]*(g_in[i]*q + g_in[i+1])
        g_out = Sl[l]*r
        for i in range(NR-2, -1, -1):
            q = (r[i]/r[i+1])**l
            B[l, i] = B[l, i+1]*q + 0.5*dr[i]*(g_out[i] + g_out[i+1]*q)
    phi_l = -(A+B)/(2*np.arange(LMAX+1)[:,None]+1)
    lv = np.arange(LMAX+1)[:,None]
    gph_r = -(( (lv+1)*A - lv*B )/(r[None,:]*(2*lv+1)))
    g_r = gr + np.tensordot(gph_r, Pl, axes=(0,0))
    g_t = gt - (ST/R)*np.tensordot(-(A+B)/(2*lv+1), dPl, axes=(0,0))
    nuE = nu(np.array([max(eN, 1e-14)]))[0] if eN > 0 else 0.0
    if eN > 0:
        g_r -= nuE*eN*MU
        g_t -= -nuE*eN*ST
    boost = np.sum(wmu*(-g_r), axis=1)/2/(1.0/r**2)
    return boost, g_r, gph_r, nuE
'''
    def load_solver(src):
        ns = {}
        exec(src.split("y = 1.0/r**2")[0], ns)
        exec(SOLVE_FULL, ns)
        return ns
    NS = load_solver(SOLVER_SRC)
    from numpy.polynomial.legendre import legval
    P('EXTRA SELF-CHECKS (v2)')

    def solver_factors(ns, law, eN):
        nu = ns['nu_simple'] if law == 'simple' else ns['nu_be']
        boost, g_r, gph_r, nuE = ns['solve_full'](nu, eN)
        r_ = ns['r']; y_ = 1.0/r_**2
        gn = 1.0/r_**2
        def F_at(m):    # radial force factor at mu = m
            Pm = np.array([legval(m, np.eye(ns['LMAX']+1)[l])
                           for l in range(ns['LMAX']+1)])
            grm = -gn + eN*m + Pm @ gph_r - nuE*eN*m
            return -grm/gn
        # The solver's g_r carries an odd (l = 1, ~mu) residual of the
        # subtracted uniform response nu_E e_N (the radial integrals end at
        # r = 1e3); it cancels in the angle average, which is all `solve`
        # returns, but not at a single mu. Only the part even in mu is used
        # here: F_sym(mu) = [F(mu) + F(-mu)]/2 (odd physical terms, second
        # order in the EFE regime, are dropped with it).
        Fn = -g_r/gn[:, None]                       # per mu node
        Fs = 0.5*(Fn + Fn[:, ::-1])                 # leggauss nodes symmetric
        msq = np.sum(ns['wmu']*np.sqrt(np.maximum(Fs, 0)), axis=1)/2
        Fm1, Fp1 = F_at(-1.0), F_at(1.0)
        return dict(y=y_, mean=boost, msqrt=msq, Faxis=0.5*(Fm1+Fp1),
                    F0=F_at(0.0), odd=0.5*(Fp1-Fm1))

    def at_y(res, key, y):
        return float(np.interp(np.log(y), np.log(res['y'][::-1]),
                               res[key][::-1]))

    # S6: copy reproduces solve bit for bit
    b_ref = NS['solve'](NS['nu_be'], 1.2)
    b_cpy = NS['solve_full'](NS['nu_be'], 1.2)[0]
    ok6 = np.array_equal(b_ref, b_cpy)
    P(f'  S6 copy of solve() reproduces solve() bit for bit at e_N = 1.2 (BE): '
      f'{"PASS" if ok6 else "FAIL"}')

    H0S = (67.4, 73.0); MSv = (1.0, 1.5, 2.0); RSv = (2, 6, 10, 20)
    gsun = (233e3)**2/(8.2*KPC)
    RES = {}; OUTJ = {}
    t_s = __import__('time').time()
    for H0 in H0S:
        a0 = C*H0*1e3/MPC/(2*np.pi)
        for kind in ('total', 'Newtonian'):
            for law in ('BE', 'simple'):
                yg = gsun/a0
                eN = y_newton_from_total(law, yg) if kind == 'total' else yg
                RES[(H0, kind, law)] = (a0, eN, solver_factors(NS, law, eN))
    P(f'  ({len(RES)} solves in '
      f'{__import__("time").time()-t_s:.0f} s)')
    # S7: EFE-limit identities at y = 1e-4 (BE and simple, H0 67.4 total)
    ok7 = True
    for law in ('BE', 'simple'):
        a0, eN, res = RES[(67.4, 'total', law)]
        nu_, K_ = NU[law]; ne, ke = nu_(eN), K_(eN)
        got = [at_y(res, k, 1e-4) for k in ('Faxis', 'F0', 'mean')]
        want = [ne, ne*(1+ke/2), ne*(1+ke/3)]
        dv = max(abs(g/w-1) for g, w in zip(got, want))
        ok7 &= dv < 0.01
        P(f'  S7 {law}: solver at y=1e-4 F(axis, across, mean) = '
          + ' '.join(f'{g:.4f}' for g in got) + '  limit nu_e, '
          f'nu_e(1+K/2), nu_e(1+K/3) = ' + ' '.join(f'{w:.4f}' for w in want)
          + f'  [odd residual (F(+1)-F(-1))/2 = {at_y(res, "odd", 1e-4):.1f}'
          ' at this y: an artefact, not used]'
          + f'  max dev {100*dv:.2f}% -> {"PASS" if dv < 0.01 else "FAIL"}')
    # S8: convergence at doubled resolution, one case
    NS2 = load_solver(SOLVER_SRC.replace('NR, NMU, LMAX = 512, 96, 16',
                                         'NR, NMU, LMAX = 1024, 192, 32'))
    a0, eN, res1 = RES[(67.4, 'total', 'BE')]
    res2 = solver_factors(NS2, 'BE', eN)
    dmax = 0.0
    for M in MSv:
        for rk in RSv:
            y = GMSUN*M/(rk*1e3*AU)**2/a0
            for k in ('mean', 'msqrt', 'Faxis', 'F0'):
                dmax = max(dmax, abs(np.sqrt(at_y(res2, k, y)/at_y(res1, k, y))-1))
    ok8 = dmax < 0.005
    P(f'  S8 doubled NR, NMU, LMAX (BE, H0 67.4, total): max change of '
      f'sqrt(F) over the grid and the four readings {100*dmax:.3f}% -> '
      f'{"PASS" if ok8 else "FAIL"}')
    CHECKS += [ok6, ok7, ok8]
    P()

    P('D. PROJECT QUMOND SOLVER at the Newtonian field matching the Sun\'s observed')
    P('   field V^2/R = %.4e m/s^2; a0 = c H0 / 2 pi; test particle in the field of' % gsun)
    P('   total mass M (r = 3D separation). Each cell: sqrt(<F>) (pipeline')
    P('   convention) | <sqrt F> over solid angle (even part) | radial force')
    P('   factor F on the field axis (mean of the two poles) / F across the field.')
    P('   The along-versus-against split is NOT available from this solver (see')
    P('   S7: its odd part is dominated by a boundary residual).')
    for kind in ('total', 'Newtonian'):
        for law in ('BE', 'simple'):
            for H0 in H0S:
                a0, eN, res = RES[(H0, kind, law)]
                P(f'  {law} H0={H0} field read as {kind}: a0 = {a0:.5e}, '
                  f'g/a0 = {gsun/a0:.4f}, e_N = {eN:.4f} a0; limit '
                  f'v/vN {np.sqrt(efe_limit(law, eN)):.4f}, F axis '
                  f'{NU[law][0](eN):.4f}, across '
                  f'{NU[law][0](eN)*(1+NU[law][1](eN)/2):.4f}')
                for M in MSv:
                    row = f'   M={M:.1f}'
                    for rk in RSv:
                        y = GMSUN*M/(rk*1e3*AU)**2/a0
                        vals = {k: at_y(res, k, y) for k in
                                ('mean', 'msqrt', 'Faxis', 'F0')}
                        OUTJ[f'{law}|{H0}|{kind}|{M}|{rk}'] = dict(
                            y=y, **vals, sqrt_mean=float(np.sqrt(vals['mean'])),
                            noefe=float(np.sqrt(NU[law][0](y))))
                        row += (f'  {rk:>2}k: {np.sqrt(vals["mean"]):.4f} '
                                f'{vals["msqrt"]:.4f} {vals["Faxis"]:.3f}/'
                                f'{vals["F0"]:.3f}')
                    P(row)
    P()
    P('E. AMPLITUDE OF THE PRESENT STORED TABLES (a0 1.2e-10, e_N 1.2 a0) THAT THE')
    P('   CADONI-TUVERI PREDICTION (BE, a0 = cH0/2pi, Sun field read as total,')
    P('   solver) CORRESPONDS TO: A = (F_CT - 1)/(B_tab - 1), B_tab = stored BE')
    P('   table at the same pair; same for the simple law against its table.')
    for law in ('BE', 'simple'):
        for H0 in H0S:
            a0, eN, res = RES[(H0, 'total', law)]
            Fpl = efe_limit(law, eN); Bpl = TABS[law][0]
            row = (f'  {law:>6} H0={H0}: plateau A = {(Fpl-1)/(Bpl-1):.3f};')
            for M in MSv:
                row += f' M={M:.1f}:'
                for rk in RSv:
                    y = GMSUN*M/(rk*1e3*AU)**2/a0
                    Fct = at_y(res, 'mean', y)
                    Bt = float(boost_tab(law, GMSUN*M/(rk*1e3*AU)**2
                                         / A0_SI_CODE*A0_CAN))
                    row += f' {(Fct-1)/(Bt-1):.3f}'
            P(row)
    P('   (columns r = 2, 6, 10, 20 kAU for each M)')
    P()
    with open(OUT.replace('.txt', '.json'), 'w', encoding='utf-8') as f:
        json.dump(OUTJ, f, indent=0)

P(f'self-checks: {"ALL PASS" if all(CHECKS) else "SOME FAIL"}')

with open(OUT, 'w', encoding='utf-8') as f:
    f.write('\n'.join(L) + '\n')
print(f'saved {OUT}')
