"""
STAGE 4QC: how much of the wide-pair excess of the scaled velocity is
geometry? (EDR3 catalogue only, velocities with the axis turn removed,
loader env T3_ROT=1.)

The relative velocity of a wide pair carries three geometric terms of first
order in the angular separation theta: (1) the radial-velocity part
(corrected with the catalogue RV where one exists), (2) the turn of the
east/north axes (removed by T3_ROT=1), (3) the depth term -(dz/d) * (systemic
tangential velocity), which cannot be removed per pair. Its scale in units of
the velocity scale is kappa_geo * zeta, kappa_geo = v_t*theta/v_c, zeta =
dz/s.

Part 1 (observed, no model): in bins of x = s / r_M, the median scaled
velocity u of the halves above / below the bin's median systemic proper
motion (and, second table, median kappa_geo).
Part 2 (injection, "Newton plus geometry"): the (u, gamma) of the pairs at
0.2-2 kAU as the intrinsic template, plus the depth term (zeta = cot(inc),
p(inc) ~ sin(inc)^beta, truncated at 3-D separation r_max) and, for pairs
without a usable RV, the radial-velocity term; draws above the sample's own
selection ceiling dropped.

Gates (pass marks fixed before the run):
  G1 T3_ROT=1 velocities reproduce stage 4QB "after": pairs above LDR.VE[15]
     by separation bin 178, 100, 39, 5 and ratio of medians 1.0600.
  G2 injection with both terms off: ratio of medians within 0.004 of 1, bin
     medians within 0.004 of the template median.
  G3 zeta sampler without truncation, beta = 1.6: mean zeta^2 within 5% of
     B(0.3, 1.5)/B(1.3, 0.5), 2e6 draws.
  G4 usable-RV fractions by separation bin 0.710, 0.783, 0.777, 0.836.

run from the repo root:  py -X utf8 calcs/stage4qc_geometry.py
writes data/stage4qc_geometry.txt
"""
import datetime
import os
import sys
import time

import numpy as np
from scipy.special import beta as Bfun

for _k in ('T3_SRC', 'T3_VEL', 'T3_PULLDIR'):
    if _k in os.environ:
        sys.exit(f"stage 4QC is EDR3 only: unset {_k} and run again")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from astropy.io import fits  # noqa: E402
import dr4_t3_loader as LDR  # noqa: E402

OUT = 'data/stage4qc_geometry.txt'
V0_CEIL, CS_CEIL = 2.106, 2.0      # calcs/stage9i_finealpha.py L27-28, non-legacy
K = 400
NREP = 200
BETA0, RMAX0 = 1.6, 200.0
XB = [(0.03, 0.3), (0.3, 0.85), (0.85, 1.5), (1.5, 3.0), (3.0, 10.0)]
lines = []
T0 = time.time()


def out(s=''):
    print(s, flush=True)
    lines.append(s)


def load(d, rot):
    old = os.environ.get('T3_ROT')
    if rot:
        os.environ['T3_ROT'] = '1'
    else:
        os.environ.pop('T3_ROT', None)
    try:
        return LDR.t3_load('edr3', 'scale:1', d=d)
    finally:
        if old is None:
            os.environ.pop('T3_ROT', None)
        else:
            os.environ['T3_ROT'] = old


stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
    '%Y-%m-%d %H:%M:%S UTC')
d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
L0 = load(d, False)
L1 = load(d, True)
ok = L1['ok']
assert np.array_equal(ok, L0['ok']) and L1['rot'] is True
f8 = lambda k_: np.asarray(d[k_], dtype=np.float64)[ok]  # noqa: E731
s, M, u, gam = L1['s_d'], L1['Mtot_d'], L1['vt_d'], L1['gam_d']
sigS = L1['sig_S']
plx = 0.5*(f8('parallax1') + f8('parallax2'))
mu = 0.5*np.hypot(f8('pmra1') + f8('pmra2'), f8('pmdec1') + f8('pmdec2'))
theta = f8('sep_AU')*plx/2.06265e8
vc = 0.9417*np.sqrt(M/s)
kgeo = (4.74047/plx*mu)*theta/vc
dist = 1000.0/plx                                     # pc
FILL = 1e19
r1, r2 = f8('dr2_radial_velocity1'), f8('dr2_radial_velocity2')
e1, e2 = f8('dr2_radial_velocity_error1'), f8('dr2_radial_velocity_error2')
us1 = np.isfinite(r1) & (np.abs(r1) < FILL)
us2 = np.isfinite(r2) & (np.abs(r2) < FILL)
hasrv = us1 | us2
w1 = np.where(us1, 1.0/np.maximum(np.where(us1, e1, 1.0), 0.5)**2, 0.0)
w2 = np.where(us2, 1.0/np.maximum(np.where(us2, e2, 1.0), 0.5)**2, 0.0)
rvsys = (np.where(us1, r1, 0.0)*w1 + np.where(us2, r2, 0.0)*w2) \
    / np.maximum(w1 + w2, 1e-300)
G_MSUN, AU = 1.32712440018e20, 1.495978707e11
rM_check = np.sqrt(G_MSUN/1.2e-10)/AU/1e3
rM = 7.03*np.sqrt(M)
x = s/rM
ceil_u = (V0_CEIL/np.sqrt(s) + CS_CEIL*sigS)/vc
gates = {}

out("STAGE 4QC: how much of the wide-pair excess of the scaled velocity u is")
out("geometry (radial-velocity term, depth term)? EDR3 catalogue only,")
out(f"velocities with T3_ROT=1 (axis turn removed). Run {stamp}")
out(f"kept pairs: {int(ok.sum())}; sqrt(G*Msun/a0), a0 = 1.2e-10 m/s^2: "
    f"{rM_check:.4f} kAU (r_M uses 7.03 kAU * sqrt(Mtot))")
out(f"selection ceiling u > ({V0_CEIL}/sqrt(s) + {CS_CEIL}*sig_S)/v_c "
    f"(stage9i_finealpha.py L27-28, non-legacy)")

# ---------------------------------------------------------------- gates G1, G4
SB = LDR.SBINS
E = LDR.VE[15]
cnt = [int(((s >= lo) & (s < hi) & (u > E)).sum()) for lo, hi in SB]
ANCH = (s >= 0.2) & (s < 2)
WIDE = (s >= 6) & (s < 30)
rng11 = np.random.default_rng(11)


def boots_ratio(a, b, n=400):
    ra_ = [np.median(rng11.choice(a, len(a)))/np.median(rng11.choice(b, len(b)))
           for _ in range(n)]
    return np.percentile(ra_, [16, 84])


# consume rng11 in stage 4QB's order (the 'before' vt first) to reproduce
# its interval
boots_ratio(L0['vt_d'][WIDE], L0['vt_d'][ANCH])
r_obs = float(np.median(u[WIDE])/np.median(u[ANCH]))
r_lo, r_hi = boots_ratio(u[WIDE], u[ANCH])
gates['G1'] = cnt == [178, 100, 39, 5] and f"{r_obs:.4f}" == "1.0600"
out(f"\nG1 pairs above VE[15] = {E:.4f} by separation bin {cnt} (mark "
    f"[178, 100, 39, 5]); ratio of medians 6-30 / 0.2-2 kAU {r_obs:.4f} "
    f"(68%: {r_lo:.4f} to {r_hi:.4f}; mark 1.0600) -> "
    f"{'PASS' if gates['G1'] else 'FAIL'}")
fr = [float(hasrv[(s >= lo) & (s < hi)].mean()) for lo, hi in SB]
gates['G4'] = [f"{v:.3f}" for v in fr] == ['0.710', '0.783', '0.777', '0.836']
out("G4 usable-RV fractions by separation bin " + ', '.join(
    f"{v:.3f}" for v in fr) + " (mark 0.710, 0.783, 0.777, 0.836) -> "
    f"{'PASS' if gates['G4'] else 'FAIL'}")


# ---------------------------------------------------------------- zeta sampler
def sample_zeta(inc_min, k, beta, rng):
    """zeta = cot(inc) >= 0, p(inc) ~ sin(inc)^beta on (inc_min, pi/2]
    (the symmetric half of (0, pi); the sign is absorbed by the uniform
    phase phi). inc_min per row, shape (n,); returns (n, k). Rejection
    sampling, exact."""
    n = inc_min.size
    res = np.empty((n, k))
    todo = np.ones((n, k), bool)
    lo = np.broadcast_to(inc_min[:, None], (n, k))
    while todo.any():
        nt = int(todo.sum())
        l_ = lo[todo]
        inc = l_ + (0.5*np.pi - l_)*rng.random(nt)
        acc = rng.random(nt) < np.sin(inc)**beta
        idx = np.flatnonzero(todo)[acc]
        res.flat[idx] = 1.0/np.tan(inc[acc])
        todo.flat[idx] = False
    return res


rng3 = np.random.default_rng(3)
zz = sample_zeta(np.zeros(1), 2_000_000, 1.6, rng3)[0]**2
ez2 = Bfun(0.3, 1.5)/Bfun(1.3, 0.5)
m_all = float(zz.mean())
m_bat = float(np.median(zz.reshape(20, -1).mean(1)))
gates['G3'] = abs(m_all/ez2 - 1) < 0.05
out(f"G3 zeta sampler, no truncation, beta 1.6, 2e6 draws: mean zeta^2 "
    f"{m_all:.4f} vs B(0.3,1.5)/B(1.3,0.5) = {ez2:.4f} (ratio "
    f"{m_all/ez2:.4f}, mark within 5%; gate on the plain mean; median of 20 "
    f"batch means {m_bat:.4f}, information) -> "
    f"{'PASS' if gates['G3'] else 'FAIL'}")

# ---------------------------------------------------------------- Part 1
out("\nPART 1 (observed, no model): x = s/r_M bins split at the bin's median "
    "of the split variable;")
out("bootstrap 68% intervals, 2,000 resamples, seed 2. A ratio upper/lower "
    "of 1 = u does not depend on the split variable at fixed x.")
rng2 = np.random.default_rng(2)
NB = 2000


def boot_med(a):
    return np.median(a[rng2.integers(0, a.size, (NB, a.size))], axis=1)


cells = {}       # (split, xbin) -> (lower mask, upper mask, obs ratio)
pooled = {}
for split_name, sv in (('mu_sys', mu), ('kappa_geo', kgeo)):
    out(f"\nsplit at the bin's median {split_name}")
    out("  x bin      | half  pairs  median u (68%)            median s "
        "[kAU]  Mtot  x      kappa_geo  dist [pc]")
    lnr = {True: [], False: []}
    for xl, xh in XB:
        mb = (x >= xl) & (x < xh)
        med = np.median(sv[mb])
        lo_m, hi_m = mb & (sv <= med), mb & (sv > med)
        out(f"  [{xl}, {xh}): {int(mb.sum())} pairs, median {split_name} "
            f"{med:.4g}")
        bm = {}
        for nm, mm in (('lower', lo_m), ('upper', hi_m)):
            bm[nm] = boot_med(u[mm])
            p16, p84 = np.percentile(bm[nm], [16, 84])
            out(f"    {nm:5s} {int(mm.sum()):5d}  {np.median(u[mm]):.4f} "
                f"({p16:.4f}-{p84:.4f})   {np.median(s[mm]):8.3f}       "
                f"{np.median(M[mm]):.3f} {np.median(x[mm]):.3f}  "
                f"{np.median(kgeo[mm]):.4f}     {np.median(dist[mm]):.1f}")
        rat = float(np.median(u[hi_m])/np.median(u[lo_m]))
        br = bm['upper']/bm['lower']
        q16, q84 = np.percentile(br, [16, 84])
        out(f"    ratio upper/lower {rat:.4f} ({q16:.4f}-{q84:.4f})")
        sig = 0.5*(np.log(q84) - np.log(q16))
        lnr[xl >= 0.85].append((np.log(rat), sig))
        cells[(split_name, (xl, xh))] = (lo_m, hi_m, rat, q16, q84)
    for big, lab in ((True, 'x >= 0.85'), (False, 'x < 0.85 (control)')):
        a = np.array(lnr[big])
        w = 1.0/a[:, 1]**2
        mln = float(np.sum(w*a[:, 0])/np.sum(w))
        se = float(1.0/np.sqrt(np.sum(w)))
        pooled[(split_name, big)] = (mln, se)
        out(f"  pooled ({lab}), inverse-variance mean of ln(ratio): ratio "
            f"{np.exp(mln):.4f} ({np.exp(mln - se):.4f}-{np.exp(mln + se):.4f})")

# ---------------------------------------------------------------- Part 2
out("\nPART 2 (injection, Newton plus geometry): template = (u cos gamma, "
    "u sin gamma) of the pairs at 0.2-2 kAU, random signs;")
out(f"K = {K} draws per pair with s >= 2 kAU, {NREP} repetitions of the "
    "whole injection (new draws each; the template is fixed, so the spread "
    "is Monte Carlo only).")
out("A ratio observed/predicted of 1 = geometry plus the template accounts "
    "for the observed excess.")
TA = (s >= 0.2) & (s < 2)
tu, tg = u[TA], np.deg2rad(gam[TA])
tpar, tper = tu*np.cos(tg), tu*np.sin(tg)
tmed = float(np.median(tu))
INJ = s >= 2
iidx = np.flatnonzero(INJ)
N = iidx.size
s_i, kg_i, th_i, vc_i, cu_i = s[iidx], kgeo[iidx], theta[iidx], vc[iidx], \
    ceil_u[iidx]
norv_i = ~hasrv[iidx]
rvpool = rvsys[hasrv]
out(f"template pairs {tu.size}, template median u {tmed:.4f}; injected "
    f"pairs {N}, of them without a usable RV {int(norv_i.sum())}; RV pool "
    f"{rvpool.size} systemic RVs (weighted mean of usable values), "
    f"median |RV| {np.median(np.abs(rvpool)):.2f} km/s")
PB = [(2, 6), (6, 20), (20, 50)]
pb_m = [(s_i >= lo) & (s_i < hi) for lo, hi in PB]
w630 = (s_i >= 6) & (s_i < 30)
cell_keys = [k_ for k_ in cells if k_[1][0] >= 0.85]
cmiss = sum(int((cells[k_][0] & ~INJ).sum() + (cells[k_][1] & ~INJ).sum())
            for k_ in cell_keys)
out(f"pairs with s < 2 kAU inside the Part 1 cells with x >= 0.85: {cmiss}")
pos = np.full(s.size, -1)
pos[iidx] = np.arange(N)
cell_i = {k_: (pos[cells[k_][0] & INJ], pos[cells[k_][1] & INJ])
          for k_ in cell_keys}


def inject(depth, rv, beta, rmax, rng, do_cells):
    j = rng.integers(0, tu.size, (N, K))
    sg1 = rng.integers(0, 2, (N, K))*2 - 1
    sg2 = rng.integers(0, 2, (N, K))*2 - 1
    vpar = tpar[j]*sg1
    vper = tper[j]*sg2
    if depth:
        imin = np.arcsin(np.minimum(s_i/rmax, 1.0))
        z = sample_zeta(imin, K, beta, rng)*kg_i[:, None]
        ph = rng.random((N, K))*2*np.pi
        vpar = vpar + z*np.cos(ph)
        vper = vper + z*np.sin(ph)
    if rv:
        nr = int(norv_i.sum())
        rvd = rvpool[rng.integers(0, rvpool.size, (nr, K))]
        vpar[norv_i] += rvd*(th_i[norv_i]/vc_i[norv_i])[:, None]
    uu = np.hypot(vpar, vper)
    keep = uu <= cu_i[:, None]

    def med(mask_rows):
        a, k_ = uu[mask_rows], keep[mask_rows]
        return float(np.median(a[k_]))
    r = dict(bins=[med(m_) for m_ in pb_m], ratio=med(w630)/tmed,
             drop=1.0 - keep.mean())
    if do_cells:
        r['cells'] = {k_: med(ih)/med(il) for k_, (il, ih) in cell_i.items()}
    return r


def run(depth, rv, beta=BETA0, rmax=RMAX0, nrep=NREP, seed=4, cells_=True):
    rng = np.random.default_rng(seed)
    R = [inject(depth, rv, beta, rmax, rng, cells_) for _ in range(nrep)]
    return R


t1 = time.time()
R_off = run(False, False, seed=5, cells_=False)
off_ratio = np.median([r['ratio'] for r in R_off])
off_bins = np.median([r['bins'] for r in R_off], axis=0)
gates['G2'] = abs(off_ratio - 1) <= 0.004 and \
    bool(np.all(np.abs(off_bins - tmed) <= 0.004))
out(f"\nG2 both terms off ({NREP} repetitions, median): ratio {off_ratio:.4f} "
    f"(mark within 0.004 of 1); bin medians " + ', '.join(
        f"{v:.4f}" for v in off_bins) + f" vs template {tmed:.4f} (mark within "
    f"0.004) -> {'PASS' if gates['G2'] else 'FAIL'}  ({time.time() - t1:.0f} s)")

obs_bins = [float(np.median(u[(s >= lo) & (s < hi)])) for lo, hi in SB]
SC = {}
for nm, dp_, rv_ in (('depth only', True, False), ('RV only', False, True),
                     ('both', True, True)):
    t1 = time.time()
    SC[nm] = run(dp_, rv_, seed=6)
    print(f"  {nm}: {time.time() - t1:.0f} s", flush=True)

out(f"\npredicted median u by separation bin (beta {BETA0}, r_max {RMAX0:.0f} "
    f"kAU; median over {NREP} repetitions; 0.2-2 = template itself)")
out("  bin [kAU] | observed | " + ' | '.join(SC))
for b, (lo, hi) in enumerate(SB):
    row = [f"{obs_bins[b]:.4f}"]
    for nm in SC:
        row.append(f"{tmed:.4f}" if b == 0 else
                   f"{np.median([r['bins'][b - 1] for r in SC[nm]]):.4f}")
    out(f"  {lo:>4}-{hi:<4}  | " + ' | '.join(row))
out("  fraction of draws dropped at the ceiling: " + ', '.join(
    f"{nm} {np.median([r['drop'] for r in SC[nm]]):.4f}" for nm in SC))

out(f"\nratio of medians 6-30 kAU over 0.2-2 kAU: observed {r_obs:.4f} "
    f"({r_lo:.4f} to {r_hi:.4f}, stage 4QB method)")
out("  case       | predicted 16% / 50% / 84% | observed / predicted (50%)")
for nm in SC:
    p = np.percentile([r['ratio'] for r in SC[nm]], [16, 50, 84])
    out(f"  {nm:10s} | {p[0]:.4f} / {p[1]:.4f} / {p[2]:.4f}    | "
        f"{r_obs/p[1]:.4f}")

out("\nPart 1 cells with x >= 0.85: ratio upper/lower half, observed (68%) "
    "vs predicted (median over repetitions)")
out("  split, x bin        | observed               | " + ' | '.join(SC))
for k_ in cell_keys:
    lo_m, hi_m, rat, q16, q84 = cells[k_]
    out(f"  {k_[0]:9s} [{k_[1][0]}, {k_[1][1]}) | {rat:.4f} ({q16:.4f}-"
        f"{q84:.4f}) | " + ' | '.join(
            f"{np.median([r['cells'][k_] for r in SC[nm]]):.4f}" for nm in SC))

out("\nsensitivity, case 'both': predicted ratio of medians 6-30 / 0.2-2 kAU "
    "(16% / 50% / 84%)")
out(f"  beta {BETA0}, r_max {RMAX0:.0f}: " + ' / '.join(
    f"{v:.4f}" for v in np.percentile([r['ratio'] for r in SC['both']],
                                      [16, 50, 84])))
for bt in (1.6, 2.5):
    for rmx in (100.0, 300.0):
        t1 = time.time()
        R = run(True, True, beta=bt, rmax=rmx, seed=7, cells_=False)
        p = np.percentile([r['ratio'] for r in R], [16, 50, 84])
        out(f"  beta {bt}, r_max {rmx:.0f}: {p[0]:.4f} / {p[1]:.4f} / "
            f"{p[2]:.4f}; observed / predicted {r_obs/p[1]:.4f}")
        print(f"    ({time.time() - t1:.0f} s)", flush=True)

allp = all(gates.values())
out(f"\nruntime {time.time() - T0:.0f} s")
out("gates: " + ', '.join(f"{g} {'PASS' if gates[g] else 'FAIL'}"
                          for g in ('G1', 'G2', 'G3', 'G4')))
out(f"gates {'PASS' if allp else 'FAIL'}")
with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(lines) + '\n')
sys.exit(0 if allp else 1)
