# -*- coding: utf-8 -*-
"""dr4_t0_sample.py -- the frozen EDR3 sample as the Test 0 lookup will see it.

EDR3 side only: no DR4 table is read.  Input to the Test 0 counting rule
(DR4.md Sections 4.4-4.6 and 9A.3).  The catalogue loader and the cut ladder
are the construction of calcs/paper1_figures.py lines 57-71 (the 14,071-pair
mask), copied expression for expression.

Reported:
  * the 28,142 component source ids (EDR3) and how many are distinct;
  * per-component G magnitude, distance, RUWE, and the pair's angular
    separation, as percentiles and as shares per band (the quantities a
    detection efficiency for an astrometric companion depends on);
  * the share of pairs closer than 4 arcsec on the sky (the stated upper
    separation of the DR4 resolved-pair table);
  * per-component EDR3 proper motion, and the perspective acceleration it
    implies at two assumed radial velocities (both added after the release).

Outputs: data/dr4_t0_sample.txt (the report)
         data/dr4_t0_ids.csv   (pair index, EDR3 source ids, G, parallax,
                                RUWE and angular separation per pair)
"""
import io, os
import numpy as np
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
OUT = os.path.join(ROOT, "data", "dr4_t0_sample.txt")
IDS = os.path.join(ROOT, "data", "dr4_t0_ids.csv")
_buf = io.StringIO()
def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); _buf.write(s + "\n")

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
n = int(ok.sum())
P("dr4_t0_sample.py -- EDR3 side only; no DR4 table read")
P(f"pairs passing the Paper 1 cut ladder: {n} (expect 14071)")
assert n == 14071

id1 = np.asarray(d['source_id1'], dtype=np.int64)[ok]
id2 = np.asarray(d['source_id2'], dtype=np.int64)[ok]
ids = np.concatenate([id1, id2])
P(f"component source ids: {ids.size}; distinct: {np.unique(ids).size}")

g = np.concatenate([G1m[ok], G2m[ok]]).astype(float)
dist = 1e3/np.concatenate([plx1[ok], plx2[ok]]).astype(float)
ruwe = np.concatenate([d['ruwe1'][ok], d['ruwe2'][ok]]).astype(float)
mg = np.concatenate([MG1[ok], MG2[ok]]).astype(float)
theta = (sep[ok]/(1e3/plx[ok])).astype(float)          # arcsec = AU / pc
QS = [1, 5, 16, 50, 84, 95, 99]
def pct(name, x, fmt="{:.3g}"):
    x = x[np.isfinite(x)]
    P(f"  {name:28s} pct {'/'.join(str(q) for q in QS)} = "
      + " / ".join(fmt.format(v) for v in np.percentile(x, QS))
      + f"   (min {fmt.format(x.min())}, max {fmt.format(x.max())})")
def band(name, x, edges, fmt="{:g}"):
    x = x[np.isfinite(x)]
    sh = [float(((x >= a) & (x < b)).mean()) for a, b in zip(edges[:-1], edges[1:])]
    P(f"  {name} share per band [" + ", ".join(fmt.format(e) for e in edges) + "] = "
      + " | ".join(f"{s:.3f}" for s in sh))
P("per component (28,142 stars):")
pct("G [mag]", g, "{:.2f}")
band("G", g, [0, 6, 9, 11, 13, 15, 17, 19, 30])
pct("distance [pc]", dist, "{:.1f}")
band("distance", dist, [0, 25, 50, 75, 100, 125, 150, 175, 200.0001])
pct("absolute G [mag]", mg, "{:.2f}")
pct("RUWE (EDR3)", ruwe, "{:.3f}")
band("RUWE", ruwe, [0, 1.0, 1.1, 1.2, 1.4, 2.0, 1e9])
P(f"  RUWE not finite: {int((~np.isfinite(ruwe)).sum())};"
  f" RUWE >= 1.4: {int((ruwe >= 1.4).sum())} of {ruwe.size}"
  f" ({(ruwe >= 1.4).mean():.4f}); RUWE >= 1.25: {(ruwe >= 1.25).mean():.4f}")
# EDR3 proper motion: the DR4 table dr3_neighbourhood shifts a DR4 position by
# -1.5 yr of proper motion before comparing it with DR3; 40 mas/yr moves a star
# by 60 mas (its probable-match radius) in that time
pm = np.concatenate([np.hypot(d['pmra1'][ok], d['pmdec1'][ok]),
                     np.hypot(d['pmra2'][ok], d['pmdec2'][ok])]).astype(float)
pct("proper motion [mas/yr]", pm, "{:.1f}")
P(f"  proper motion above 40 mas/yr: {int((pm > 40).sum())} of {pm.size}"
  f" ({(pm > 40).mean():.4f}); above 80 mas/yr: {(pm > 80).mean():.4f};"
  f" above 1333 mas/yr (2 arcsec in 1.5 yr): {int((pm > 1333).sum())}")
# perspective acceleration: 2.05e-6 x proper motion [arcsec/yr] x parallax
# [arcsec] x radial velocity [km/s], in arcsec/yr^2; per star at two assumed
# radial velocities (EDR3 proper motions and parallaxes only)
kp = 2.05e-6*(pm/1e3)*(1.0/dist)*1e3                   # mas/yr^2 per km/s
for vr in (30.0, 100.0):
    ap = kp*vr
    P(f"  perspective acceleration at {vr:.0f} km/s [mas/yr^2]: median {np.median(ap):.3g},"
      f" max {ap.max():.4f}; stars at or above 0.01: {int((ap >= 0.01).sum())},"
      f" 0.03: {int((ap >= 0.03).sum())}, 0.1: {int((ap >= 0.1).sum())}")
ip = int(np.argmax(kp))
P(f"  largest: the star with {pm[ip]:.0f} mas/yr at {dist[ip]:.1f} pc;"
  f" 0.1 mas/yr^2 there needs {0.1/kp[ip]:.0f} km/s")
P("per pair (14,071):")
pct("angular separation [arcsec]", theta, "{:.2f}")
band("angular separation", theta, [0, 1, 2, 4, 8, 20, 60, 1e9])
P(f"  pairs closer than 4 arcsec: {int((theta < 4).sum())} ({(theta < 4).mean():.4f});"
  f" closer than 2 arcsec: {int((theta < 2).sum())}")
pct("pair velocity error [km/s]", sigv[ok].astype(float), "{:.4f}")
# joint G-distance table: the cells an astrometric detection efficiency is binned on
ge = [0, 9, 11, 13, 15, 17, 30]; de = [0, 50, 100, 150, 200.0001]
P("share of components per (G band, distance band); rows G, columns distance "
  + str(de[:-1] + [200]))
for a, b in zip(ge[:-1], ge[1:]):
    row = [float(((g >= a) & (g < b) & (dist >= c) & (dist < e)).mean())
           for c, e in zip(de[:-1], de[1:])]
    P(f"  G {a:>2}-{b:<2}: " + " | ".join(f"{r:.3f}" for r in row))
with io.open(IDS, "w", encoding="utf-8", newline="\n") as f:
    f.write("pair,source_id1,source_id2,g1,g2,parallax1,parallax2,ruwe1,ruwe2,theta_arcsec\n")
    r1 = d['ruwe1'][ok]; r2 = d['ruwe2'][ok]; p1 = plx1[ok]; p2 = plx2[ok]
    a1 = G1m[ok]; a2 = G2m[ok]
    for i in range(n):
        f.write(f"{i},{id1[i]},{id2[i]},{a1[i]:.4f},{a2[i]:.4f},{p1[i]:.4f},"
                f"{p2[i]:.4f},{r1[i]:.3f},{r2[i]:.3f},{theta[i]:.3f}\n")
P(f"wrote {os.path.relpath(IDS, ROOT)} ({n} rows)")
P("END dr4_t0_sample.py")
io.open(OUT, "w", encoding="utf-8", newline="\n").write(_buf.getvalue())
