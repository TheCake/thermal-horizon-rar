# -*- coding: utf-8 -*-
"""reviewgrok_battery3.py -- verification of the Grok round-10 code audit
(2026-10-09, the author's paste; full report not yet in hand). Verify-then-
adopt: nothing in the papers or stages is touched by this script; it only
measures. BARS PRE-STATED below, written before any part ran.

CLAIM 1 (the selection cut): the model acceptance envelope
  v_kms <= 2.978/sqrt(s_kAU) + 2*sqrt(2)*sigma_pair
(stage3o lineage, grep census in PART A) uses the ESCAPE speed of a 5 Msun
pair, while El-Badry's catalog construction allegedly cut at the CIRCULAR
speed (0.44 mas/yr form) + 2 sigma. The repo already contains BOTH readings:
stage3o_v7fit.py line 87 asserts escape; dr4_dryrun_adql.py line 300 derives
0.444 = circular and says it "reproduces the El-Badry & Rix 2018 coefficient".

  PART B (decisive, catalog-empirical): measure the EBRH21 catalog's own
  hard edge. R_circ = dmu / (0.4446*plx^1.5/sqrt(theta) + 2*sigma_dmu),
  R_esc = dmu / (sqrt(2)*0.4446*plx^1.5/sqrt(theta) + 2*sigma_dmu).
    BAR CONFIRM-CIRCULAR: P(R_circ > 1.02) < 1e-4 of rows and the R_circ
      distribution terminates at ~1.0 (low-sigma subset included), while
      R_esc terminates near ~0.71.
    BAR CONFIRM-ESCAPE (refutes Grok): R_circ mass extends continuously
      past 1.1 toward ~1.41 (then our envelope was right all along).
    Anything between: graded on the printed table.

CLAIM 2 (the integrator): stage2b's fixed-step RK4 (dt = P/spo) breaks
near-parabolic orbits at the operative settings (8 orbits x spo=2500,
exactly the call in stage3o/7J/9I). Stage2b's own validation gate only
ever tested e = 0.5.

  PART C (direct, GPU, Newton mode = exact invariant available):
  e-ladder x N=4000, a=10 kAU, M=1.2, the verbatim kernel.
    BAR CONFIRM: unbound fraction >= 0.50 somewhere in e in [0.97, 0.98]
      at spo=2500 while the spo=60000 control stays < 0.01 unbound.
    BAR REFUTE: spo=2500 clean (unbound <= 0.01 and median |dE/E| <= 1e-2)
      through e = 0.99.
  PART C2 (exposure): fraction of the OPERATIVE population (a_s power law,
  e_of with w_rad=0.20, eta=1.3; the 3O/7J draw) that is unbound or
  separation-inflated (rmax/a > 1.5) after (8, 2500). Grok claims ~15%
  of the 9I population carries badly inflated separations.

NOT TESTED TONIGHT (needs the fix + pre-registered refit, GPU batch):
Grok's downstream deltas (per-quartile lnL shifts, census joint-P 0.065-
0.077, the Q-ladder flip +9.4 -> -16.2, joint-alpha rebuild). Those are
claims about the CORRECTED pipeline and are only checkable by building it.

Run: py -X utf8 calcs/reviewgrok_battery3.py   -> data/reviewgrok_battery3.txt
"""
import io, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
OUT = io.open('data/reviewgrok_battery3.txt', 'w', encoding='utf-8')
def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s); OUT.write(s + '\n'); OUT.flush()

P('reviewgrok_battery3 -- run', time.strftime('%Y-%m-%d %H:%M'))
P('=' * 72)

# ---------------------------------------------------------------- PART A
P('\nPART A: the code census (grep-grade, recorded for the file)')
P('  model acceptance constant 2.978/sqrt(s) + 2.8284*sigma found in:')
P('    stage3o/3p/3q/3s (v7 lineage), stage7j_marginal, stage7jz6/z8,')
P('    stage7ka_median, stage7kb_census, stage7l_step, stage8h/i/j/la/lb/')
P('    m/n/r/t/u, stage9a, stage9d, stage9f, stage9i, stage9j, stage9l*,')
P('    stage9p, paper1_figures  (Grok named 7J/7KB/9F/9I/9L/8M: CONFIRMED,')
P('    and the census is wider than his list)')
P('  stage3o_v7fit.py:87-89 asserts the cut is ESCAPE of 5 Msun ("El-Badry')
P('    Dmu_orbit cut: escape velocity of an assumed 5 Msun pair").')
P('  dr4_dryrun_adql.py:300-304 derives 0.444 from v=29.8*sqrt(M/s), the')
P('    CIRCULAR speed, and notes it "reproduces the El-Badry & Rix 2018')
P('    coefficient independently". The two readings are inconsistent;')
P('    PART B asks the catalog itself.')
P('  integrator: stage2b_population.py fixed-step RK4, dt = P/spo; the')
P('    operative calls are (n_orbits=8, spo=2500) in stage3o:236,')
P('    stage7j_marginal:837/890/894/924/928/1050, stage9i_finealpha:459.')
P('    stage2b validation block tests e = 0.5 ONLY; production 2B pop')
P('    capped e at 0.95; the e>0.95 radial arm arrived later (3N).')

# ---------------------------------------------------------------- PART B
P('\nPART B: the EBRH21 catalog edge (the construction cut, measured)')
from astropy.io import fits as _fits
t0 = time.time()
with _fits.open('data/edr3_binaries.fits.gz', memmap=False) as hd:
    d = hd[1].data
    cols = hd[1].columns.names
    get = lambda n: np.asarray(d[n], dtype=np.float64)
    plx1, plx2 = get('parallax1'), get('parallax2')
    pmra1, pmra2 = get('pmra1'), get('pmra2')
    pmde1, pmde2 = get('pmdec1'), get('pmdec2')
    e1a, e2a = get('pmra_error1'), get('pmra_error2')
    e1d, e2d = get('pmdec_error1'), get('pmdec_error2')
    sep = get('sep_AU')
    Rch = get('R_chance_align')
nrow = len(sep)
P(f'  rows: {nrow}  (load {time.time()-t0:.0f} s)')

dra, dde = pmra1 - pmra2, pmde1 - pmde2
dmu = np.hypot(dra, dde)
plxb = 0.5 * (plx1 + plx2)
ok = np.isfinite(dmu) & np.isfinite(plxb) & (plxb > 0) & (sep > 0) \
     & np.isfinite(e1a + e2a + e1d + e2d)
theta = sep * plxb / 1000.0          # arcsec
mu_circ = 0.4446 * plxb**1.5 / np.sqrt(np.maximum(theta, 1e-12))
# sigma of the pm difference: (i) full quadrature, (ii) projected along dmu
sig_full = np.sqrt(e1a**2 + e2a**2 + e1d**2 + e2d**2)
sig_proj = np.sqrt(np.maximum(
    (dra**2 * (e1a**2 + e2a**2) + dde**2 * (e1d**2 + e2d**2)), 0.0)) \
    / np.maximum(dmu, 1e-12)

for tag, sig in (('sigma=FULL-QUAD', sig_full), ('sigma=PROJECTED', sig_proj)):
    Rc = (dmu / (mu_circ + 2.0 * sig))[ok]
    Re = (dmu / (np.sqrt(2.0) * mu_circ + 2.0 * sig))[ok]
    qs = [50, 90, 99, 99.9, 99.99, 100]
    P(f'  [{tag}]')
    P('    R_circ pct ' + ' '.join(f'{q}:{np.percentile(Rc,q):.4f}' for q in qs))
    P('    R_esc  pct ' + ' '.join(f'{q}:{np.percentile(Re,q):.4f}' for q in qs))
    for thr in (1.0, 1.01, 1.02, 1.05, 1.10, 1.20):
        P(f'    frac R_circ > {thr:.2f}: {np.mean(Rc > thr):.2e}'
          f'   (count {int(np.sum(Rc > thr))})')
# the sharpest subset: cut dominated by the orbit term (low sigma)
lowsig = ok & (2.0 * sig_full < 0.10 * mu_circ)
Rc_low = (dmu / (mu_circ + 2.0 * sig_full))[lowsig]
P(f'  low-sigma subset (2*sig < 0.1*mu_circ): n={lowsig.sum()}')
if lowsig.sum() > 100:
    P('    R_circ pct ' + ' '.join(
        f'{q}:{np.percentile(Rc_low,q):.4f}' for q in [50, 99, 99.9, 100]))
    P(f'    frac > 1.02: {np.mean(Rc_low > 1.02):.2e}'
      f'   frac in (1.05, 1.45): {np.mean((Rc_low > 1.05) & (Rc_low < 1.45)):.2e}')
# occupancy between the two forms: if construction were ESCAPE, the zone
# (1.0, 1.41) in R_circ units would be continuously occupied.
Rc_all = (dmu / (mu_circ + 2.0 * sig_full))[ok]
inzone = np.mean((Rc_all > 1.05) & (Rc_all < 1.40))
P(f'  dead-zone occupancy, all rows, R_circ in (1.05, 1.40): {inzone:.2e}')
P('  VERDICT B: ' + (
    'CONSTRUCTION = CIRCULAR FORM (Grok CONFIRMED)'
    if (np.mean(Rc_all > 1.02) < 1e-4 and inzone < 1e-4)
    else ('CONSTRUCTION = ESCAPE FORM (Grok REFUTED)'
          if inzone > 1e-2 else 'INTERMEDIATE -- read the table')))

del d, dra, dde, dmu, plx1, plx2, pmra1, pmra2, pmde1, pmde2
del e1a, e2a, e1d, e2d, sig_full, sig_proj, Rc_all

# ---------------------------------------------------------------- PART C
P('\nPART C: the integrator at the operative step policy (GPU, Newton)')
import cupy as cp  # noqa: E402
src = io.open('calcs/stage2b_population.py', encoding='utf-8').read()
ns = {}
exec(src.split('# ---------- validation')[0], ns)   # the 3O import idiom
run = ns['run']
GM = 4.0 * np.pi**2

ELAD = [0.90, 0.93, 0.95, 0.96, 0.97, 0.98, 0.99, 0.995]
NE = 4000
rng = np.random.default_rng(777)
a = np.full(NE, 1.0e4); M = np.full(NE, 1.2)
psi0 = rng.random(NE) * 2 * np.pi
fip = np.zeros(NE); uph = rng.random(NE)
P('  a=10 kAU, M=1.2 Msun, N=4000/point; call = run(..., 8, spo, newton=1)')
P('  e      spo=2500: unbound  med|dE|/|E0|  med rmax/a   '
  'spo=60000: unbound  med rmax/a')
conf_c = False
for e in ELAD:
    ev = np.full(NE, e)
    rows = []
    for spo in (2500, 60000):
        o = run(a, ev, psi0, fip, M, uph, 8, spo, 1)
        r = np.hypot(o[:, 0], o[:, 1])
        v2 = o[:, 2]**2 + o[:, 3]**2
        E = 0.5 * v2 - GM * M / r
        E0 = -GM * M / (2 * a)
        ub = float(np.mean(E >= 0))
        dE = float(np.median(np.abs((E - E0) / E0)))
        rma = float(np.median(o[:, 6] / a))
        rows.append((ub, dE, rma))
    (u1, d1, m1), (u2, d2, m2) = rows
    P(f'  {e:5.3f}        {u1:7.3f}   {d1:9.2e}    {m1:7.2f}'
      f'            {u2:7.3f}    {m2:7.2f}')
    if 0.965 <= e <= 0.985 and u1 >= 0.50 and u2 < 0.01:
        conf_c = True
P('  VERDICT C: ' + ('INTEGRATOR BREAKS AT OPERATIVE SETTINGS '
                     '(Grok CONFIRMED)' if conf_c else
                     'bars not met as stated -- read the table'))

# ---------------------------------------------------------------- PART C2
P('\nPART C2: exposure of the operative population draw (w_rad=0.20)')
NP2 = 200_000
rng = np.random.default_rng(888)
u = rng.random(NP2); lo, hi, g = 0.15, 60.0, -0.6
a_s = ((lo**g + u * (hi**g - lo**g))**(1 / g)) * 1e3
u_e = rng.random(NP2); u_mix = rng.random(NP2)
al = np.interp(np.log10(a_s), np.log10([100, 500, 1000, 50000]),
               [0.6, 1.0, 1.3, 1.3])
e_pow = 0.95 * u_e**(1 / (1 + al))
e_rad = 0.9 + 0.095 * u_e
e_s = np.where(u_mix < 0.20, e_rad, e_pow)
psi0 = rng.random(NP2) * 2 * np.pi
fip = np.zeros(NP2); uph = rng.random(NP2)
M_s = 0.6 + 1.8 * rng.random(NP2)
o = run(a_s, e_s, psi0, fip, M_s, uph, 8, 2500, 1)
r = np.hypot(o[:, 0], o[:, 1])
E = 0.5 * (o[:, 2]**2 + o[:, 3]**2) - GM * M_s / r
ub = E >= 0
infl = (o[:, 6] / a_s) > 1.5 * (1 + e_s)   # beyond apoapsis by 50%
P(f'  N={NP2}: unbound {np.mean(ub):.4f}; rmax beyond 1.5x apoapsis '
  f'{np.mean(infl):.4f}; either {np.mean(ub | infl):.4f}')
P(f'  e>=0.95 share of draw: {np.mean(e_s >= 0.95):.4f}; '
  f'unbound within e>=0.95: {np.mean(ub[e_s >= 0.95]):.4f}')
P(f'  (Grok claim for comparison: ~15% of the 9I population with badly')
P(f'   inflated separations)')

P('\ndone.')
OUT.close()
