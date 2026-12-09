"""
STAGE 4QB: the turn of the east/north triad between the two stars of a pair
(EDR3 catalogue only).

The proper motion of each star is given in its own local east/north frame
(pmra* along east, pmdec along north). Between two sky positions that frame
turns, so two stars moving together through space have DIFFERENT (pmra*,
pmdec) components. The pipeline (calcs/dr4_t3_loader.py, _arrays) forms the
relative proper motion as the plain difference of components (2 minus 1), so
a co-moving pair carries a spurious term, to first order
    (spx, spy) = dalpha * sin(dec) * (pmdec, -pmra),
dalpha the difference in right ascension [rad], dec the mean declination,
(pmra, pmdec) the pair's mean proper motion. The term grows with the angular
separation and with the proper motion; its direction is set by the proper
motion, not by the separation, so (unlike the radial-velocity part) it is not
confined to the radial component in the (vt, gamma) plane.
The radial-velocity part of the perspective effect (-RV*theta along the
separation) was stage 4Q (calcs/stage4q_perspective.py) and is in the
pipeline already. This stage uses the exact symmetric term (the mean of star
1's velocity seen in star 2's triad and star 2's seen in star 1's, minus the
components), now the env switch T3_ROT=1 of the loader.

Gates (pass marks fixed before the run):
  G1  switch off: the loader's vt_d equals this script's own naive
      recomputation (max |difference| = 0).
  G2  first-order formula against the exact term: median relative
      difference < 1e-5.
  G3  slope through the origin of the pipeline's relative proper motion
      along the predicted direction on the predicted size, 6-50 kAU, with a
      bootstrap 68% interval (400 resamples, seed 1): before the correction
      the whole interval inside [0.5, 1.5]; after, inside [-0.5, 0.5].
  G4  the loader with T3_ROT=1 gives this script's corrected vt (max
      |difference| <= 1e-12).

run from the repo root:  py -X utf8 calcs/stage4qb_rotation.py
writes data/stage4qb_rotation.txt
"""
import os
import sys

import numpy as np

for k in ('T3_SRC', 'T3_VEL', 'T3_PULLDIR'):
    if k in os.environ:
        sys.exit(f"stage 4QB is EDR3 only: unset {k} and run again")
if os.environ.get('T3_ROT', '') != '':
    sys.exit("stage 4QB starts with the switch off: unset T3_ROT")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from astropy.io import fits  # noqa: E402
import dr4_t3_loader as LDR  # noqa: E402

OUT = 'data/stage4qb_rotation.txt'
lines = []


def out(s=''):
    print(s)
    lines.append(s)


d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
L0 = LDR.t3_load('edr3', 'scale:1', d=d)
ok = L0['ok']
cn = list(d.columns.names)


def pick(*names):
    for n in names:
        if n in cn:
            return np.asarray(d[n], dtype=np.float64)
    raise KeyError(names)


f8 = lambda k: np.asarray(d[k], dtype=np.float64)  # noqa: E731
ra1, de1, ra2, de2 = f8('ra1'), f8('dec1'), f8('ra2'), f8('dec2')
pa1, pd1, pa2, pd2 = f8('pmra1'), f8('pmdec1'), f8('pmra2'), f8('pmdec2')
plx = 0.5*(f8('parallax1') + f8('parallax2'))

# ---- naive recomputation of the loader's velocity (switch off)
dec_m = np.deg2rad(0.5*(de1 + de2))
dra = (ra2 - ra1 + 180.0) % 360.0 - 180.0
sx_ = dra*np.cos(dec_m); sy_ = de2 - de1
sn_ = np.maximum(np.hypot(sx_, sy_), 1e-12)
sux_, suy_ = sx_/sn_, sy_/sn_
r1_ = pick('radial_velocity1', 'dr2_radial_velocity1', 'rv1')
r2_ = pick('radial_velocity2', 'dr2_radial_velocity2', 'rv2')
er1_ = pick('radial_velocity_error1', 'dr2_radial_velocity_error1')
er2_ = pick('radial_velocity_error2', 'dr2_radial_velocity_error2')
h1_, h2_ = np.isfinite(r1_), np.isfinite(r2_)
w1_ = np.where(h1_, 1.0/np.maximum(er1_, 0.5)**2, 0.0)
w2_ = np.where(h2_, 1.0/np.maximum(er2_, 0.5)**2, 0.0)
rvs_ = (np.where(h1_, r1_, 0.0)*w1_ + np.where(h2_, r2_, 0.0)*w2_) \
    / np.maximum(w1_ + w2_, 1e-12)
th_ = f8('sep_AU')/(2.06265e8/plx)
pmcor_ = rvs_*th_*plx/4.74047
vx = pa2 - pa1 + pmcor_*sux_
vy = pd2 - pd1 + pmcor_*suy_
s_d, M = L0['s_d'], L0['Mtot_d']
vs = 0.9417*np.sqrt(M/s_d)
k = 4.74047/plx[ok]
vt = k*np.hypot(vx[ok], vy[ok])/vs

gates = {}
out("STAGE 4QB: the turn of the east/north triad between the two stars")
out("(EDR3 catalogue only; the radial-velocity part of the perspective")
out("effect is stage 4Q and already in the pipeline)")
out("spurious (2 minus 1) term of a co-moving pair, first order:")
out("  dalpha * sin(dec) * (pmdec, -pmra); exact symmetric form used")
out(f"kept pairs: {int(ok.sum())}")
g1 = float(np.max(np.abs(vt - L0['vt_d'])))
gates['G1'] = g1 == 0.0
out(f"\nG1 loader vt_d (switch off) vs own naive recomputation: max |diff| "
    f"{g1:.3e} -> {'PASS' if gates['G1'] else 'FAIL'}")


# ---- exact symmetric term (own implementation, kept rows)
def triad(ra, de):
    a, b = np.deg2rad(ra), np.deg2rad(de)
    p = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], 1)
    q = np.stack([-np.sin(b)*np.cos(a), -np.sin(b)*np.sin(a), np.cos(b)], 1)
    return p, q


p1, q1 = triad(ra1[ok], de1[ok]); p2, q2 = triad(ra2[ok], de2[ok])
V1 = pa1[ok][:, None]*p1 + pd1[ok][:, None]*q1
V2 = pa2[ok][:, None]*p2 + pd2[ok][:, None]*q2
s12x = np.sum(V1*p2, 1) - pa1[ok]; s12y = np.sum(V1*q2, 1) - pd1[ok]
s21x = pa2[ok] - np.sum(V2*p1, 1); s21y = pd2[ok] - np.sum(V2*q1, 1)
spx, spy = 0.5*(s12x + s21x), 0.5*(s12y + s21y)
sp = np.hypot(spx, spy)
dal = np.deg2rad(dra[ok]); sd = np.sin(dec_m[ok])
fx = dal*sd*0.5*(pd1 + pd2)[ok]; fy = -dal*sd*0.5*(pa1 + pa2)[ok]
g2 = float(np.median(np.hypot(spx - fx, spy - fy)/np.maximum(sp, 1e-30)))
gates['G2'] = g2 < 1e-5
out(f"G2 first-order formula vs exact term: median relative difference "
    f"{g2:.3e} (mark < 1e-5) -> {'PASS' if gates['G2'] else 'FAIL'}")

vxo, vyo = vx[ok], vy[ok]
vxc, vyc = vxo - spx, vyo - spy
vt2 = k*np.hypot(vxc, vyc)/vs

# ---- G3: is the term in the data?
out("\nG3 slope of (relative proper motion along the predicted direction) on")
out("   (predicted size), through the origin; 1 = term present, 0 = absent;")
out("   bootstrap 68% interval, 400 resamples, seed 1 (same resamples before")
out("   and after)")
rng1 = np.random.default_rng(1)


def slope_ci(m):
    x = sp[m]
    yb = (vxo[m]*spx[m] + vyo[m]*spy[m])/sp[m]
    ya = (vxc[m]*spx[m] + vyc[m]*spy[m])/sp[m]
    sl = [np.sum(x*y)/np.sum(x*x) for y in (yb, ya)]
    bs = [[], []]
    for _ in range(400):
        i = rng1.integers(0, x.size, x.size)
        for j, y in enumerate((yb, ya)):
            bs[j].append(np.sum(x[i]*y[i])/np.sum(x[i]*x[i]))
    return [(sl[j], *np.percentile(bs[j], [16, 84])) for j in (0, 1)]


g3 = None
for lo, hi in ((6, 50),) + tuple(LDR.SBINS):
    m = (s_d >= lo) & (s_d < hi) & (sp > 0)
    (b0, b0l, b0h), (a0, a0l, a0h) = slope_ci(m)
    tag = 'GATE' if (lo, hi) == (6, 50) else 'info'
    x2 = np.sort(sp[m]**2)
    out(f"  {lo:>4}-{hi:<4} kAU ({tag}) pairs {int(m.sum()):5d}: before "
        f"{b0:+.3f} ({b0l:+.3f} to {b0h:+.3f}), after {a0:+.3f} "
        f"({a0l:+.3f} to {a0h:+.3f}); the 5 largest predicted terms carry "
        f"{x2[-5:].sum()/x2.sum():.2f} of the sum of squares")
    if (lo, hi) == (6, 50):
        g3 = (0.5 <= b0l and b0h <= 1.5, -0.5 <= a0l and a0h <= 0.5)
gates['G3'] = all(g3)
out(f"G3 before: interval inside [0.5, 1.5] {g3[0]}; after: inside "
    f"[-0.5, 0.5] {g3[1]} -> {'PASS' if gates['G3'] else 'FAIL'}")

# ---- G4: the loader switch
os.environ['T3_ROT'] = '1'
try:
    L1 = LDR.t3_load('edr3', 'scale:1', d=d)
finally:
    os.environ.pop('T3_ROT', None)
same_ok = bool(np.array_equal(L1['ok'], ok))
g4 = float(np.max(np.abs(L1['vt_d'] - vt2))) if same_ok else np.inf
gates['G4'] = same_ok and g4 <= 1e-12 and L1['rot'] is True
out(f"G4 loader T3_ROT=1 vs own corrected vt: same pairs {same_ok}, max "
    f"|diff| {g4:.3e} (mark <= 1e-12), rot flag {L1['rot']} -> "
    f"{'PASS' if gates['G4'] else 'FAIL'}")

# ---- report
E = LDR.VE[15]
kap = k*sp/vs
# the slope above is carried by few pairs (weights = predicted size squared);
# the same question without that weighting, as information: for the pairs
# whose predicted term exceeds a share of the velocity scale, the ratio
# (observed along the predicted direction) / (predicted size), 1 if present
out("\nthe same without the weighting (information): ratio (relative proper "
    "motion along the predicted direction) / (predicted size), before the "
    "correction, 16% / median / 84%")
yb_all = (vxo*spx + vyo*spy)/np.maximum(sp, 1e-30)
for thr in (0.1, 0.2, 0.5):
    mk = (kap > thr) & (sp > 0)
    if mk.sum() >= 5:
        r16, r50, r84 = np.percentile(yb_all[mk]/sp[mk], [16, 50, 84])
        out(f"  kappa above {thr:.1f}: {int(mk.sum()):4d} pairs: {r16:+.2f} / "
            f"{r50:+.2f} / {r84:+.2f}")
    else:
        out(f"  kappa above {thr:.1f}: {int(mk.sum())} pairs, not printed")
out(f"\nthreshold for 'fast' = LDR.VE[15] = {E:.4f}; kappa = |term| / "
    f"velocity scale")
out("separation bin: pairs | kappa 50/84/97.5% | median vt before -> after "
    "| above threshold before -> after (left, entered)")
for lo, hi in LDR.SBINS:
    m = (s_d >= lo) & (s_d < hi)
    pc = np.percentile(kap[m], [50, 84, 97.5])
    a0, a1 = vt[m] > E, vt2[m] > E
    out(f"  {lo:>4}-{hi:<4} {int(m.sum()):6d} | {pc[0]:.4f} {pc[1]:.4f} "
        f"{pc[2]:.4f} | {np.median(vt[m]):.4f} -> {np.median(vt2[m]):.4f} | "
        f"{int(a0.sum())} -> {int(a1.sum())} ({int((a0 & ~a1).sum())}, "
        f"{int((~a0 & a1).sum())})")

# ratio of medians and its interval: stage 4Q's definition and its
# bootstrap (400 resamples of each bin, 16/84 percent, rng seed 11)
rng11 = np.random.default_rng(11)


def boots_ratio(a, b, n=400):
    ra_ = [np.median(rng11.choice(a, len(a)))/np.median(rng11.choice(b, len(b)))
           for _ in range(n)]
    return np.percentile(ra_, [16, 84])


ANCH = (s_d >= 0.2) & (s_d < 2)
WIDE = (s_d >= 6) & (s_d < 30)


def split(vxa, vya):
    """vt, vt_perp, vt_rad of stage 4Q from relative proper motions
    [mas/yr] of the kept pairs (pipeline velocity incl. the 4Q term)"""
    dvx, dvy = k*vxa, k*vya
    ux, uy = sux_[ok], suy_[ok]
    vrad = dvx*ux + dvy*uy
    vper = np.abs(dvx*uy - dvy*ux)
    return dict(vt=np.hypot(dvx, dvy)/vs, vt_perp=vper/vs,
                vt_rad=np.abs(vrad)/vs)


out("\nratio of medians 6-30 kAU over 0.2-2 kAU (stage 4Q definition and "
    "bootstrap, 68%)")
out("  quantity   before (68%)             after (68%)")
SB, SA = split(vxo, vyo), split(vxc, vyc)
for nm in ('vt', 'vt_perp', 'vt_rad'):
    row = []
    for S in (SB, SA):
        a, w = S[nm][ANCH], S[nm][WIDE]
        lo_, hi_ = boots_ratio(w, a)
        row.append(f"{np.median(w)/np.median(a):.4f} ({lo_:.4f}-{hi_:.4f})")
    out(f"  {nm:<9}  {row[0]:<23}  {row[1]}")
out(f"  (vt here = loader vt_d: max |diff| before "
    f"{np.max(np.abs(SB['vt'] - vt)):.1e}, after "
    f"{np.max(np.abs(SA['vt'] - vt2)):.1e})")

out("\nEDR3 ruwe quartile x wide bin: pairs | above threshold before -> after")
Q = LDR.t3_strata(L0)['qmasks']
for q in range(4):
    row = []
    for lo, hi in LDR.SBINS[2:]:
        m = Q[q] & (s_d >= lo) & (s_d < hi)
        row.append(f"{lo}-{hi}: {int(m.sum())} | {int((vt[m] > E).sum())} -> "
                   f"{int((vt2[m] > E).sum())}")
    out(f"  Q{q + 1}  " + '   '.join(row))

# ---- radial-velocity coverage
FILL = 1e19
u1 = np.isfinite(r1_) & (np.abs(r1_) < FILL)
u2 = np.isfinite(r2_) & (np.abs(r2_) < FILL)
fill1 = int((np.abs(r1_[ok]) >= FILL).sum())
fill2 = int((np.abs(r2_[ok]) >= FILL).sum())
nt1 = pick('dr2_rv_nb_transits1') if 'dr2_rv_nb_transits1' in cn else None
out("\nradial-velocity coverage (column "
    f"{[n for n in ('radial_velocity1', 'dr2_radial_velocity1', 'rv1') if n in cn][0]})")
out(f"  missing values are stored as the fill value "
    f"{float(np.max(r1_[ok])):.6e}, not NaN: NaN count star 1/2 "
    f"{int(np.isnan(r1_[ok]).sum())}/{int(np.isnan(r2_[ok]).sum())}, fill "
    f"count {fill1}/{fill2} of {int(ok.sum())}")
out("  so np.isfinite (the loader's test) counts every star as having an RV")
if nt1 is not None:
    out(f"  cross-check: rows with fill value == rows with "
        f"dr2_rv_nb_transits1 == 0: "
        f"{bool(np.array_equal(~u1[ok], nt1[ok] == 0))}")
none = ~(u1 | u2)[ok]
out(f"  effect on the 4Q term: pairs with no usable RV: max |systemic RV| "
    f"used {np.max(np.abs(rvs_[ok][none])):.1e} km/s, max |4Q term| "
    f"{np.max(np.abs(pmcor_[ok][none])):.1e} mas/yr (fill-value weights "
    f"1e-40); pairs with one usable RV: max |RV used - the usable RV| "
    f"{np.max(np.abs(np.where(u1, r1_, r2_)[ok][(u1 ^ u2)[ok]] - rvs_[ok][(u1 ^ u2)[ok]])):.1e} km/s")
out("  separation bin: pairs | usable RV for at least one star (fraction) "
    "| both")
for lo, hi in LDR.SBINS:
    m = (s_d >= lo) & (s_d < hi)
    a1 = (u1 | u2)[ok][m]; ab = (u1 & u2)[ok][m]
    out(f"  {lo:>4}-{hi:<4} {int(m.sum()):6d} | {int(a1.sum())} "
        f"({a1.mean():.3f}) | {int(ab.sum())}")

allp = all(gates.values())
out("\ngates: " + ', '.join(f"{g} {'PASS' if v else 'FAIL'}"
                            for g, v in gates.items()))
out(f"gates {'PASS' if allp else 'FAIL'}")
with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(lines) + '\n')
sys.exit(0 if allp else 1)
