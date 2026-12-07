# -*- coding: utf-8 -*-
"""dr4_t3_dtstar.py -- Test 3 on DR4: the per-star shift DT_star of the mean observing epoch
between the EDR3 astrometry and the DR4 astrometric solution, from the forecast scanning law.

Model and EDR3 side only: no DR4 table is read and no network request is made.

Why: the two-epoch model of Test 3 uses one value DT = 1.43 yr for every star (the difference
of the calendar midpoints of the two spans, calcs/dr4_t3_epochs.py).  The real shift of the
mean epoch differs from star to star with the scanning law; this script gives its distribution.

calcs/dr4_t0_scans.py cannot be imported without running its body (it has no main guard and
writes its outputs at import), so the expressions needed are COPIED from it, unchanged:
  the cut ladder and id check (its L52-77), the gap table and rev2jd / in_gap (L83-104),
  the windows (L107-117), the pixel assignment and the transit column (L126-127), the window
  masks (L144-147).  Gate D1 checks that the counts so obtained equal data/dr4_t0_scans.csv.

Per star, in each window: n transits, t_mean, t_rms (about t_mean), span (last minus first),
and ratio = t_rms / (nominal window span / sqrt(12)).
Primary reading (the one of calcs/dr4_t0_scans.py reading B): EDR3 window with the listed gaps
removed except the first two rows; DR4 window (5.28 yr) with all listed gaps removed.
The no-gaps reading is printed beside it.

Needs healpy, so it is run inside Linux (the gaiamock venv):
  python -I calcs/dr4_t3_dtstar.py        (from the repository root, as calcs/dr4_t0_scans.py)
Outputs: data/dr4_t3_dtstar.txt (report), data/dr4_t3_dtstar.csv (per star).
Exits 1 if a gate fails.
"""
import datetime, io, os, sys
import numpy as np
from astropy.io import fits
import astropy.units as u
from astropy.coordinates import SkyCoord
import healpy as hp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
SCAN = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.expanduser('~'), '.gaiamock', 'healpix_scans')
OUT, CSV = 'data/dr4_t3_dtstar.txt', 'data/dr4_t3_dtstar.csv'
YEAR = 365.25
LINES = []
def P(s=''):
    print(s, flush=True); LINES.append(str(s))

# ---- the frozen sample (copied from calcs/dr4_t0_scans.py L52-77) ----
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
assert int(ok.sum()) == 14071
def both(name, dtype=float):
    return np.concatenate([np.asarray(d[name + '1'])[ok], np.asarray(d[name + '2'])[ok]]).astype(dtype)
ids = both('source_id', np.int64)
ref = np.genfromtxt('data/dr4_t0_ids.csv', delimiter=',', names=True, dtype=None, encoding='utf-8')
assert np.array_equal(ids, np.concatenate([ref['source_id1'], ref['source_id2']]).astype(np.int64))
ra, dec = both('ra'), both('dec')
N = ids.size
NP = N // 2
del d

P("dr4_t3_dtstar.py -- per-star shift of the mean observing epoch, EDR3 -> DR4 (forecast scanning law;")
P("model and EDR3 side only, no DR4 table read)")
P(f"stars: {N}, pairs: {NP} (ids equal to data/dr4_t0_ids.csv; star i and star i+{NP} form pair i)")

# ---- gaps and windows (copied from calcs/dr4_t0_scans.py L83-117) ----
GAPS = [(1078.380, 1316.490), (1316.490, 1389.113), (1397.003, 1413.505), (1424.315, 1444.200),
        (1471.942, 1472.238), (1623.571, 1624.217), (1650.166, 1651.835), (1653.800, 1672.000),
        (1776.937, 1777.242), (1820.900, 1849.150), (1951.340, 1951.600), (2094.000, 2099.000),
        (2179.125, 2195.218), (2238.000, 2242.000), (2322.300, 2401.559), (2405.967, 2408.642),
        (2408.934, 2409.968), (2574.640, 2575.672), (2922.120, 2923.060), (2954.200, 2970.000),
        (3045.110, 3061.000), (3236.263, 3254.286), (3603.250, 3605.227), (3646.800, 3679.000),
        (4074.209, 4087.621), (4112.463, 4180.000), (4271.755, 4289.267), (4477.441, 4498.572),
        (4512.502, 4532.490), (4545.144, 4560.000), (4795.372, 4795.804), (5017.782, 5018.617),
        (5078.547, 5080.600), (5260.855, 5310.375), (5406.214, 5409.454), (5606.393, 5607.604),
        (6280.013, 6349.999), (6480.997, 6482.803), (6675.642, 6676.257), (6690.827, 6692.147),
        (7221.900, 7225.114), (7447.699, 7449.454), (7657.165, 7659.606), (7729.645, 7729.903),
        (7786.411, 7798.411), (7930.800, 7947.310), (7969.000, 7971.130), (8283.412, 8298.029),
        (8345.761, 8361.010), (8545.100, 8545.530), (8549.190, 8550.177)]
def rev2jd(r):                        # equation 2 of the paper
    return 2457023.75 + (np.asarray(r, dtype=float) - 1717.6256)/4.0
G = np.array(GAPS)
assert G.shape == (51, 2) and np.all(G[:, 1] > G[:, 0]) and np.all(G[1:, 0] >= G[:-1, 1])
GJ = rev2jd(G)
EDGES = GJ.ravel()                    # b0, e0, b1, e1, ...: odd position of searchsorted = inside a gap
EDGES3 = GJ[2:].ravel()               # the same without the first two rows (see the EDR3 gate)
def in_gap(t, edges=EDGES):
    return (np.searchsorted(edges, t, side='right') % 2) == 1
JD_AGIS0, JD_END = float(rev2jd(1389.11)), float(rev2jd(9100.29))     # aa62345, p. 4
def utc2jd(*a):
    return (datetime.datetime(*a, tzinfo=datetime.timezone.utc)
            - datetime.datetime(1970, 1, 1, tzinfo=datetime.timezone.utc)).total_seconds()/86400.0 + 2440587.5
JD_E3_0, JD_E3_1 = utc2jd(2014, 7, 25, 10, 30), utc2jd(2017, 5, 28, 8, 44)
SPAN_E3, SPAN_D4 = JD_E3_1 - JD_E3_0, JD_END - JD_AGIS0
P(f"EDR3 window JD {JD_E3_0:.4f} to {JD_E3_1:.4f} = {SPAN_E3:.3f} d; DR4 astrometric window JD {JD_AGIS0:.4f} "
  f"to {JD_END:.4f} = {SPAN_D4:.3f} d = {SPAN_D4/YEAR:.4f} yr")

# ---- per-window statistics ----
def stats(t):
    """n, t_mean, t_rms about t_mean, span (last - first); t sorted, in days."""
    if t.size == 0:
        return (0, np.nan, np.nan, np.nan)
    m = t.mean()
    return (t.size, m, np.sqrt(np.mean((t - m)**2)), t[-1] - t[0])

# ---- gate D2: uniform coverage of the two nominal spans ----
def uni(a, b, k=2000001):
    return stats(np.linspace(a, b, k))
u_e3, u_d4 = uni(JD_E3_0, JD_E3_1), uni(JD_AGIS0, JD_END)
DT_UNI = (u_d4[1] - u_e3[1])/YEAR
DT_CAL = 1.4309                       # data/dr4_t3_epochs.txt
D2 = abs(DT_UNI - DT_CAL) <= 0.0005
P()
P(f"GATE D2: uniform coverage of the two nominal spans gives DT = {DT_UNI:.5f} yr "
  f"(data/dr4_t3_epochs.txt: {DT_CAL}); |difference| = {abs(DT_UNI - DT_CAL):.5f} yr, pass mark 0.0005 -> "
  f"{'PASS' if D2 else 'FAIL'}")
P(f"  (check of the rms function: uniform rms / (span/sqrt 12) = {u_e3[2]/(SPAN_E3/np.sqrt(12)):.6f} (EDR3), "
  f"{u_d4[2]/(SPAN_D4/np.sqrt(12)):.6f} (DR4))")

# ---- forecast transits per pixel (copied path of calcs/dr4_t0_scans.py L126-147) ----
TCOL = 'ObservationTimeAtBarycentre[BarycentricJulianDateInTCB]'
pix = hp.ang2pix(64, np.radians(90.0 - dec), np.radians(ra), nest=False)
upix = np.unique(pix)
# readings: name -> (window, gap edges or None)
RD = [('E3',    JD_E3_0, JD_E3_1, None),       # EDR3, no gaps removed        (csv E3_n)
      ('E3g3',  JD_E3_0, JD_E3_1, EDGES3),     # EDR3, gaps except first two  (csv E3_n_gaps3)
      ('D4',    JD_AGIS0, JD_END, None),       # DR4 5.28 yr, no gaps         (csv W528_n)
      ('D4g',   JD_AGIS0, JD_END, EDGES)]      # DR4 5.28 yr, all gaps        (csv W528_n_gaps)
PS = {}
for p in upix:
    tab = fits.getdata(os.path.join(SCAN, 'healpix_64_%d.fits' % p), 1)
    t = np.sort(np.asarray(tab[TCOL], dtype=float))
    row = []
    for k, a, b, ed in RD:
        m = (t >= a) & (t <= b)
        if ed is not None:
            m = m & ~in_gap(t, ed)
        row.append(stats(t[m]))
    PS[int(p)] = row
S = {k: np.array([PS[int(p)][j] for p in pix]) for j, (k, _, _, _) in enumerate(RD)}   # (N, 4) each
P(f"sky positions used: {upix.size} HEALPix pixels (nside 64)")

# ---- gate D1: counts equal data/dr4_t0_scans.csv ----
sc = np.genfromtxt('data/dr4_t0_scans.csv', delimiter=',', names=True, dtype=None, encoding='utf-8')
assert np.array_equal(sc['source_id'].astype(np.int64), ids) and np.array_equal(sc['pixel'], pix)
D1 = True
P()
P("GATE D1: forecast transit counts against data/dr4_t0_scans.csv (exact):")
for k, col in (('E3', 'E3_n'), ('E3g3', 'E3_n_gaps3'), ('D4', 'W528_n'), ('D4g', 'W528_n_gaps')):
    nd = int(np.sum(S[k][:, 0].astype(int) != sc[col]))
    D1 &= nd == 0
    P(f"  {k:5s} vs {col:12s}: {nd} stars differ -> {'PASS' if nd == 0 else 'FAIL'}")
P(f"  D1 -> {'PASS' if D1 else 'FAIL'}")

# ---- per-star quantities ----
def per(ke3, kd4):
    e, w = S[ke3], S[kd4]
    dt = (w[:, 1] - e[:, 1])/YEAR
    re = e[:, 2]/(SPAN_E3/np.sqrt(12)); rw = w[:, 2]/(SPAN_D4/np.sqrt(12))
    return dt, re, rw
DT, RE3, RD4 = per('E3g3', 'D4g')            # primary reading
DT0, RE30, RD40 = per('E3', 'D4')            # no gaps removed
assert np.all(np.isfinite(DT)) and np.all(np.isfinite(DT0))
def pairs(x):
    return 0.5*(x[:NP] + x[NP:]), np.abs(x[:NP] - x[NP:])
DTP, DTD = pairs(DT)
DTP0, DTD0 = pairs(DT0)

ecl = SkyCoord(ra=ra*u.deg, dec=dec*u.deg, frame='icrs').barycentricmeanecliptic
beta = ecl.lat.deg

HDR = "mean / median / rms / p5 / p16 / p84 / p95 / min / max"
def dist(name, x, fmt="{:.4f}"):
    x = np.asarray(x, dtype=float)
    v = [x.mean(), np.median(x), x.std()] + list(np.percentile(x, [5, 16, 84, 95])) + [x.min(), x.max()]
    P(f"  {name:44s} " + " / ".join(fmt.format(q) for q in v))

P()
P("DISTRIBUTIONS (" + HDR + "; rms = about the mean)")
P(" primary reading: EDR3 window, gaps removed except the first two rows; DR4 5.28 yr window, all gaps removed")
dist("DT_star over stars [yr]", DT)
dist("DT_pair (mean of the two stars) over pairs [yr]", DTP)
dist("rms ratio EDR3 over stars", RE3)
dist("rms ratio DR4 over stars", RD4)
dist("rms ratio EDR3 over pairs (mean of two)", pairs(RE3)[0])
dist("rms ratio DR4 over pairs (mean of two)", pairs(RD4)[0])
dist("n transits EDR3 over stars", S['E3g3'][:, 0], "{:.1f}")
dist("n transits DR4 over stars", S['D4g'][:, 0], "{:.1f}")
dist("span (last - first) EDR3 [yr]", S['E3g3'][:, 3]/YEAR)
dist("span (last - first) DR4 [yr]", S['D4g'][:, 3]/YEAR)
for lab, x in (("stars", DT), ("pairs", DTP)):
    P(f"  share of {lab} with |DT - 1.43| > 0.1 / 0.2 / 0.3 yr: "
      + " / ".join(f"{np.mean(np.abs(x - 1.43) > c):.4f}" for c in (0.1, 0.2, 0.3)))
P(f"  correlation of DT_star with |ecliptic latitude|: {np.corrcoef(DT, np.abs(beta))[0, 1]:+.3f} "
  f"(with signed latitude: {np.corrcoef(DT, beta)[0, 1]:+.3f})")
for lo, hi in ((0, 15), (15, 30), (30, 45), (45, 60), (60, 90.01)):
    m = (np.abs(beta) >= lo) & (np.abs(beta) < hi)
    P(f"    |beta| {lo:4.0f} to {min(hi, 90):3.0f} deg: {int(m.sum()):6d} stars, DT median {np.median(DT[m]):.4f}, "
      f"p5 {np.percentile(DT[m], 5):.4f}, p95 {np.percentile(DT[m], 95):.4f}, share |DT-1.43|>0.2: "
      f"{np.mean(np.abs(DT[m] - 1.43) > 0.2):.4f}")
P()
P(" no-gaps reading (no listed gap removed in either window), for comparison")
dist("DT_star over stars [yr]", DT0)
dist("DT_pair over pairs [yr]", DTP0)
dist("rms ratio EDR3 over stars", RE30)
dist("rms ratio DR4 over stars", RD40)
P(f"  share of stars with |DT - 1.43| > 0.1 / 0.2 / 0.3 yr: "
  + " / ".join(f"{np.mean(np.abs(DT0 - 1.43) > c):.4f}" for c in (0.1, 0.2, 0.3)))
P(f"  correlation of DT_star with |ecliptic latitude|: {np.corrcoef(DT0, np.abs(beta))[0, 1]:+.3f}")
P(f"  primary minus no-gaps, over stars: mean {np.mean(DT - DT0):+.4f} yr, rms {np.std(DT - DT0):.4f} yr")

# ---- gate D3: within-pair agreement ----
P()
fr = np.mean(DTD < 0.05)
D3 = fr >= 0.99
same = pix[:NP] == pix[NP:]
P(f"GATE D3: |DT_star(1) - DT_star(2)| < 0.05 yr for {fr:.5f} of the pairs (pass mark 0.99) -> {'PASS' if D3 else 'FAIL'}")
P(f"  largest within-pair difference: {DTD.max():.4f} yr (primary), {DTD0.max():.4f} yr (no gaps); "
  f"pairs in the same pixel: {int(same.sum())} of {NP}; largest difference among them: "
  f"{(DTD[same].max() if same.any() else 0):.4f} yr; among pairs straddling pixels: "
  f"{(DTD[~same].max() if (~same).any() else 0):.4f} yr")
bad = np.where(DTD >= 0.05)[0]
if bad.size:
    P(f"  pairs at or above 0.05 yr: {bad.size}; all straddle two pixels: {bool(np.all(~same[bad]))}; worst five:")
    for i in bad[np.argsort(-DTD[bad])][:5]:
        P(f"    pair {i}: pixels {pix[i]} / {pix[i + NP]}, DT {DT[i]:.4f} / {DT[i + NP]:.4f}, "
          f"n EDR3 {int(S['E3g3'][i, 0])} / {int(S['E3g3'][i + NP, 0])}, n DR4 {int(S['D4g'][i, 0])} / {int(S['D4g'][i + NP, 0])}")
P()
P(f"VERDICT: D1 {'PASS' if D1 else 'FAIL'}, D2 {'PASS' if D2 else 'FAIL'}, D3 {'PASS' if D3 else 'FAIL'}")

io.open(OUT, 'w', encoding='utf-8', newline='\n').write("\n".join(LINES) + "\n")
with io.open(CSV, 'w', encoding='utf-8', newline='\n') as f:
    f.write("star,pair,source_id,pixel,ecl_lat_deg,E3_n,E3_tmean_jd,E3_trms_d,E3_span_d,E3_rms_ratio,"
            "D4_n,D4_tmean_jd,D4_trms_d,D4_span_d,D4_rms_ratio,DT_star_yr,DT_star_nogaps_yr\n")
    for i in range(N):
        e, w = S['E3g3'][i], S['D4g'][i]
        f.write(f"{i},{i % NP},{ids[i]},{pix[i]},{beta[i]:.4f},{int(e[0])},{e[1]:.5f},{e[2]:.4f},{e[3]:.4f},{RE3[i]:.5f},"
                f"{int(w[0])},{w[1]:.5f},{w[2]:.4f},{w[3]:.4f},{RD4[i]:.5f},{DT[i]:.5f},{DT0[i]:.5f}\n")
print(f"saved: {OUT}, {CSV}")
sys.exit(0 if (D1 and D2 and D3) else 1)
