# -*- coding: utf-8 -*-
"""stage12a_august_pair.py -- 12A, context only: what the August pair of
fits (stage 8L-b) says about the companion fraction.

In August the leakage curve was measured against the older transfer rule
on one pair of fits per cell: the baseline (older rule; the slice
ein = 1.0, erf = 0.95 of the `esec` cubes) and the leakage-curve cube
(tag _lker), both before the October corrections to the selection model.
The August reader (calcs/stage8lb_read.py) printed the amplitude, its
log-likelihood over Newton and the posteriors of the leakage cube.  This
script adds one thing: the kinematics cost of pinning the companion
fraction at each of its nodes, for both cubes, in the form
calcs/paper1_figures.py uses for its pin cost (the cube with the eta
prior; its largest value minus the largest value inside the pinned
slice).  No companion prior enters that number.

Check: the amplitude and the log-likelihood over Newton of both cubes,
read in the form of the August reader, must reproduce the line that
reader printed for the cell (data/stage8lb_read.txt).

Last block, an illustration and not a forecast: the August changes of
the cost are added to the costs of today's cubes (tag photow3, the cubes
Paper 1 prints from, where the fitted node is 0.20), to show what bar B5
of the pre-registration would read if the leakage curve acted on today's
fit as it acted in August.  The August fit differed from today's in the
selection model, in the eccentricity sector and in where it sat, so the
real change can differ in size and in sign.

The `esec` cubes are archival files of 4 MB each that the repository does
not carry; the _lker and photow3 cubes are in the repository.  Existing
files only: nothing is built, and no cube of stage 12A is opened.

Usage:  py calcs/stage12a_august_pair.py  -> data/stage12a_august_pair.txt
"""
import io, os
import numpy as np

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUTP = 'data/stage12a_august_pair.txt'
LINES = []
def P(s=''):
    print(s, flush=True); LINES.append(str(s))

A_GRID = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
E_GRID = np.array([1.05, 1.3])
FCOMP = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70])
prior_eta = -0.5*((E_GRID-1.3)/0.3)**2
# the companion prior, as calcs/stage8lb_read.py builds it (used by the
# check only)
pz = np.load('data/stage7jz_prior.npz', allow_pickle=True)
fg, lp = pz['fh_grid'], pz['lnpi_host']
sup = lp > -1e8
gband = pz['conv_band']/0.30
GS = np.linspace(float(gband[0]), float(gband[1]), 25)
fhmin, fhmax = fg[sup].min(), fg[sup].max()
LNPI = np.full(len(FCOMP), -1e9)
for gi in GS:
    fh_eq = FCOMP/gi
    m = (fh_eq >= fhmin) & (fh_eq <= fhmax)
    cand = np.full(len(FCOMP), -1e9)
    cand[m] = np.interp(fh_eq[m], fg, lp)
    LNPI = np.maximum(LNPI, cand)

def refine(x, y):
    i = int(np.nanargmax(y)); v = x[i]
    if 0 < i < len(x)-1:
        c2, c1, _ = np.polyfit(x[i-1:i+2], y[i-1:i+2], 2)
        if c2 < 0:
            v = -c1/(2*c2)
    return v

def read9(cb):
    m0 = np.nanmax(cb)
    ex = np.exp(np.nan_to_num(cb-m0, nan=-np.inf))
    lm = np.log(np.maximum(ex.sum(axis=tuple(range(1, 9))), 1e-300)) + m0
    return refine(A_GRID, lm), float(lm.max()-lm[0])

def costs(c):
    ck = c + prior_eta.reshape((1, 2) + (1,)*7)
    g = float(np.nanmax(ck))
    return [g - float(np.nanmax(ck[:, :, :, k:k+1])) for k in range(len(FCOMP))]

AUG = io.open('data/stage8lb_read.txt', encoding='utf-8').read()
pri = (prior_eta.reshape((1, 2) + (1,)*7)
       + LNPI.reshape((1, 1, 1, 6, 1, 1, 1, 1, 1)))
P("stage12a_august_pair.py: the August pair of fits (stage 8L-b), the "
  "kinematics cost of pinning the companion fraction")
P("nodes: " + " / ".join(f"{v:.2f}" for v in FCOMP)
  + "; cost = largest log-likelihood of the cube minus the largest inside "
  "the pinned slice (no companion prior)")
ok = True
rise20, rise35 = [], []
for law in ('simple', 'BE'):
    for seed in (31, 101):
        e = np.load(f'data/stage7j_cube_full_esec_{seed}_{law}.npy')[:, :, :, 1, 2]
        c = np.load(f'data/stage7j_cube_full_lker_{seed}_{law}.npy')
        assert e.shape == c.shape, (e.shape, c.shape)
        a0, d0 = read9(e + pri); a1, d1 = read9(c + pri)
        want = (f"[{law} {seed}] CORRECTED: a={a1:.2f} dN={d1:+.1f} "
                f"(baseline a={a0:.2f} dN={d0:+.1f};")
        same = AUG.count(want) == 1
        ok &= same
        ce, cc = costs(e), costs(c)
        assert min(ce) == 0.0 and min(cc) == 0.0
        P(f"[{law} {seed}] older rule {a0:.2f}/{d0:+.1f}, leakage curve "
          f"{a1:.2f}/{d1:+.1f}: "
          f"{'reproduces' if same else 'DIFFERS FROM'} the August line")
        P(f"[{law} {seed}]   cost, older rule:    "
          + " / ".join(f"{v:.1f}" for v in ce)
          + f"  (preferred node {FCOMP[int(np.argmin(ce))]:.2f})")
        P(f"[{law} {seed}]   cost, leakage curve: "
          + " / ".join(f"{v:.1f}" for v in cc)
          + f"  (preferred node {FCOMP[int(np.argmin(cc))]:.2f})")
        P(f"[{law} {seed}]   change of the cost relative to the 0.10 node: "
          f"at 0 {(cc[0]-cc[1])-(ce[0]-ce[1]):+.1f}, at 0.20 "
          f"{(cc[2]-cc[1])-(ce[2]-ce[1]):+.1f}, at 0.35 "
          f"{(cc[3]-cc[1])-(ce[3]-ce[1]):+.1f}")
        rise20.append((cc[2]-cc[1])-(ce[2]-ce[1]))
        rise35.append((cc[3]-cc[1])-(ce[3]-ce[1]))
P(f"check against data/stage8lb_read.txt: {'PASS' if ok else 'FAIL'}")
P(f"summary: under the leakage curve the cost of the 0.20 node relative to "
  f"the 0.10 node rose by {min(rise20):.1f} to {max(rise20):.1f}, and that "
  f"of the 0.35 node by {min(rise35):.1f} to {max(rise35):.1f} "
  f"(log-likelihood, four cells)")
P("illustration, not a forecast: the August changes added to today's costs "
  "(tag photow3, six-node noise grid; today's fitted node is 0.20, so "
  "costs are relative to it)")
r10, r35 = [], []
for i, (law, seed) in enumerate((l, s) for l in ('simple', 'BE')
                                for s in (31, 101)):
    t = costs(np.load(f'data/stage7j_cube_full_photow3_{seed}_{law}.npy'))
    assert t[2] == 0.0
    n10 = t[1] - rise20[i]
    n35 = t[3] + (rise35[i] - rise20[i])
    r10.append(n10/t[1]); r35.append(n35/t[3])
    P(f"[{law} {seed}]   today: 0.10 costs {t[1]:.2f}, 0.35 costs {t[3]:.2f}; "
      f"with the August changes: 0.10 would cost {n10:.2f} (ratio "
      f"{n10/t[1]:.2f}), 0.35 would cost {n35:.2f} (ratio {n35/t[3]:.2f})")
P(f"illustration, summary: ratios {min(r10):.2f} to {max(r10):.2f} at 0.10 "
  f"({sum(v < 0.5 for v in r10)} of 4 cells below one half) and "
  f"{min(r35):.2f} to {max(r35):.2f} at 0.35 "
  f"({sum(v > 2.0 for v in r35)} of 4 cells above two)")
io.open(OUTP, 'w', encoding='utf-8', newline='\n').write("\n".join(LINES) + "\n")
print(f"saved: {OUTP}")
assert ok
