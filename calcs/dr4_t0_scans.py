# -*- coding: utf-8 -*-
"""dr4_t0_scans.py -- how often Gaia was forecast to scan each star of the frozen
sample inside the time spans the DR4 pipelines used (Test 0, efficiency side).

Model and EDR3 side only: no DR4 table is read and no network request is made.

Why: the DR4 papers print minimum numbers of transits and of visibility
periods for the companion solutions (DR4-T0-PAPERS.md, Sections 4.1, 4.2, 4.6),
and the binary and exoplanet pipelines used 5.14 yr of data where the
astrometric solution used 5.28 yr (its Section 6.1).  Whether a star of the
sample could reach those minimum numbers is a question of the scanning law at
its position, which can be answered before any DR4 table is read.

Inputs:
  * data/edr3_binaries.fits.gz (El-Badry et al. 2021): positions and the EDR3
    counts of transits and visibility periods of the 28,142 stars; the cut
    ladder is the one of calcs/dr4_t0_sample.py, copied expression for
    expression, and the ids are checked against data/dr4_t0_ids.csv;
  * the scanning-law files of gaiamock 1.0.0 (forecast field-of-view transits
    at 49,152 sky positions, HEALPix nside 64, ring order), which that package
    downloads on first use; default location ~/.gaiamock/healpix_scans, or the
    first argument;
  * the gaps of the astrometric solution, Table 2 on page 4 of the paper on
    the astrometric solution (aa62345 in DR4-T0-PAPERS.md), in revolutions of
    the on-board time, with the paper's equation 2 for the Julian Date.

What is computed, per star: the forecast transits and the visibility periods
(groups of observations separated by gaps of at least four days) in three
windows, with and without the listed gaps.  The EDR3 window is a gate: the
forecast is compared with the counts EDR3 published for the same stars.

Needs healpy (no Windows wheel), so it is run inside Linux:
  python -I calcs/dr4_t0_scans.py [directory of the scanning-law files]
Outputs: data/dr4_t0_scans.txt (the report)
         data/dr4_t0_scans.csv (per star: pixel, forecast counts per window)
"""
import datetime, io, os, sys
import numpy as np
from astropy.io import fits
import healpy as hp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
SCAN = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.expanduser('~'), '.gaiamock', 'healpix_scans')
OUT, CSV = 'data/dr4_t0_scans.txt', 'data/dr4_t0_scans.csv'
LINES = []
def P(s=''):
    print(s, flush=True); LINES.append(str(s))

# ---- the frozen sample (cut ladder of calcs/dr4_t0_sample.py, lines 37-51) ----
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
ra, dec, gmag = both('ra'), both('dec'), both('phot_g_mean_mag')
e3_mt, e3_amt, e3_vp = both('matched_transits', int), both('astrometric_matched_transits', int), \
    both('visibility_periods_used', int)
N = ids.size
del d

P("dr4_t0_scans.py -- forecast scans of the frozen sample; model and EDR3 side only, no DR4 table read")
P(f"stars: {N} (ids equal to data/dr4_t0_ids.csv, in its order: first components, then second components)")

# ---- the gaps of the astrometric solution (aa62345, Table 2, p. 4), on-board time in revolutions ----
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

# ---- the windows (Julian Dates) ----
JD_AGIS0, JD_END = float(rev2jd(1389.11)), float(rev2jd(9100.29))     # aa62345, p. 4
JD_NSS0 = 2456991.4814814813                                          # 216, p. 11
# EDR3: "data collected between 25 July 2014 (10:30 UTC) and 28 May 2017 (08:44 UTC), spanning a period
# of 34 months" (ESA, https://www.cosmos.esa.int/web/gaia/earlydr3, read 2026-12-02)
def utc2jd(*a):
    return (datetime.datetime(*a, tzinfo=datetime.timezone.utc)
            - datetime.datetime(1970, 1, 1, tzinfo=datetime.timezone.utc)).total_seconds()/86400.0 + 2440587.5
JD_E3_0, JD_E3_1 = utc2jd(2014, 7, 25, 10, 30), utc2jd(2017, 5, 28, 8, 44)
WIN = [('E3',   'EDR3 astrometry',                      JD_E3_0,  JD_E3_1),
       ('W528', 'DR4 astrometric solution, 5.28 yr',    JD_AGIS0, JD_END),
       ('W514', 'DR4 binary and exoplanet pipelines, 5.14 yr', JD_NSS0, JD_END)]
P()
P("windows (Julian Date, from the paper's equation 2 where a revolution number is given):")
for k, lab, a, b in WIN:
    gl = float(np.clip(np.minimum(GJ[:, 1], b) - np.maximum(GJ[:, 0], a), 0, None).sum())
    P(f"  {k:5s} {lab:46s} {a:.4f} to {b:.4f} = {b - a:7.1f} d = {(b - a)/365.25:.2f} yr; "
      f"listed gaps inside: {gl:6.1f} d = {100*gl/(b - a):.1f}%")

# ---- forecast transits per star ----
TCOL = 'ObservationTimeAtBarycentre[BarycentricJulianDateInTCB]'
pix = hp.ang2pix(64, np.radians(90.0 - dec), np.radians(ra), nest=False)
upix = np.unique(pix)
P()
P(f"sky positions of the forecast used: {upix.size} of 49,152 (the nearest centre of a HEALPix pixel, nside 64)")
def nvp(t):
    return 0 if t.size == 0 else 1 + int((np.diff(t) >= 4.0).sum())
cnt = {}
t_first, t_last, offs = [], [], []
for p in upix:
    tab = fits.getdata(os.path.join(SCAN, 'healpix_64_%d.fits' % p), 1)
    t = np.sort(np.asarray(tab[TCOL], dtype=float))
    t_first.append(t[0]); t_last.append(t[-1])
    th, ph = hp.pix2ang(64, int(p), nest=False)
    offs.append(float(hp.rotator.angdist([th, ph], [np.pi/2 - float(tab['dec[rad]'][0]), float(tab['ra[rad]'][0])])[0]))
    g, g3 = in_gap(t), in_gap(t, EDGES3)
    row = []
    for k, lab, a, b in WIN:
        m = (t >= a) & (t <= b)
        row += [int(m.sum()), nvp(t[m]), int((m & ~g).sum()), nvp(t[m & ~g])]
    m = (t >= JD_E3_0) & (t <= JD_E3_1)
    row += [int((m & ~g3).sum()), nvp(t[m & ~g3])]
    cnt[int(p)] = row
offs, t_first, t_last = np.array(offs), np.array(t_first), np.array(t_last)
A = np.array([cnt[int(p)] for p in pix])            # per star: 4 numbers per window, then 2 for the EDR3 gate
# Most files sit at their pixel centre.  A few hold the forecast of another position nearby, under
# another target number, and end with the DR4 data; they are used as they are and counted here.
off = offs > 1e-6
assert offs.max() < np.radians(2.0), "a scanning-law file is more than 2 degrees from its pixel centre"
OFFSTAR = np.isin(pix, upix[off])
P(f"forecast files: {int((~off).sum())} sit at their pixel centre; {int(off.sum())} hold a position "
  f"{np.degrees(offs[off].min()):.2f} to {np.degrees(offs[off].max()):.2f} deg away ({int(OFFSTAR.sum())} stars use them)")
P(f"  first transit in a file: earliest JD {t_first.min():.2f}, median {np.median(t_first):.2f}, latest "
  f"{t_first.max():.2f}; last transit: earliest JD {t_last.min():.2f} (the end of the DR4 data is JD {JD_END:.2f})")
COL = {}
for i, (k, lab, a, b) in enumerate(WIN):
    COL[k] = dict(n=A[:, 4*i], vp=A[:, 4*i + 1], ng=A[:, 4*i + 2], vpg=A[:, 4*i + 3])
E3N3, E3VP3 = A[:, 12], A[:, 13]
QS = [1, 5, 16, 50, 84, 95, 99]
def pct(name, x, fmt="{:.0f}"):
    x = np.asarray(x, dtype=float); x = x[np.isfinite(x)]
    P(f"  {name:58s} pct {'/'.join(str(q) for q in QS)} = "
      + " / ".join(fmt.format(v) for v in np.percentile(x, QS)) + f"   (min {fmt.format(x.min())}, "
      f"max {fmt.format(x.max())}, mean {x.mean():.2f})")

# ---- gate: the forecast against what EDR3 published for the same stars ----
# The gap table is that of the DR4 solution.  Its first two rows (the first weeks, up to revolution
# 1389.113) are data that the DR4 solution did not use; what EDR3 used of them is not in the DR4 papers.
# The gate is therefore printed under both readings: all rows removed, and all but the first two.
P()
P("GATE at EDR3 (forecast in the EDR3 window against the EDR3 columns of the same stars):")
e = COL['E3']
pct("forecast transits, no gaps removed", e['n'])
pct("forecast transits, gaps removed except the first two rows", E3N3)
pct("forecast transits, all listed gaps removed", e['ng'])
pct("EDR3 matched_transits", e3_mt)
pct("EDR3 astrometric_matched_transits", e3_amt)
pct("forecast visibility periods, no gaps removed", e['vp'])
pct("forecast visibility periods, gaps except the first two", E3VP3)
pct("forecast visibility periods, all listed gaps removed", e['vpg'])
pct("EDR3 visibility_periods_used", e3_vp)
def rat(name, a, b):
    m = b > 0
    pct(name, a[m]/b[m], "{:.3f}")
for lab, fn, fv in (("gaps except the first two", E3N3, E3VP3), ("all listed gaps", e['ng'], e['vpg'])):
    P(f"  -- forecast with {lab} removed:")
    rat("matched_transits / forecast", e3_mt, fn)
    rat("astrometric_matched_transits / forecast", e3_amt, fn)
    rat("visibility_periods_used / forecast", e3_vp, fv)
    dv = e3_vp - fv
    pct("visibility_periods_used minus forecast", dv)
    P(f"  share of stars with |difference| <= 1: {np.mean(np.abs(dv) <= 1):.3f}; <= 2: {np.mean(np.abs(dv) <= 2):.3f}; "
      f"<= 3: {np.mean(np.abs(dv) <= 3):.3f}; EDR3 above the forecast: {np.mean(dv > 0):.3f}; below: {np.mean(dv < 0):.3f}")
    P(f"  correlation of visibility_periods_used with the forecast, star by star: {np.corrcoef(e3_vp, fv)[0, 1]:.3f}; "
      f"of astrometric_matched_transits: {np.corrcoef(e3_amt, fn)[0, 1]:.3f}")
    for lo, hi in [(0, 11), (11, 13), (13, 15), (15, 17), (17, 30)]:
        m = (gmag >= lo) & (gmag < hi) & (fn > 0)
        P(f"  G {lo:2d} to {hi:2d}: {int(m.sum()):6d} stars; median astrometric_matched_transits / forecast = "
          f"{np.median(e3_amt[m]/fn[m]):.3f}; median visibility-period difference = {np.median(dv[m]):+.0f}")

# ---- the DR4 windows: forecast counts and the printed minimum numbers ----
P()
P("DR4 windows, forecast (the two readings below are options, not a choice):")
P("  reading A = the forecast with the listed gaps removed;")
P("  reading B = the star's own EDR3 count times (forecast in the DR4 window / forecast in the EDR3 window),")
P("              both forecasts with the listed gaps removed (in the EDR3 window: except the first two rows)")
PRED = {}
for k in ('W528', 'W514'):
    w = COL[k]
    sc_n = np.where(E3N3 > 0, e3_amt*w['ng']/np.maximum(E3N3, 1), np.nan)
    sc_vp = np.where(E3VP3 > 0, e3_vp*w['vpg']/np.maximum(E3VP3, 1), np.nan)
    PRED[k] = dict(nA=w['ng'].astype(float), vpA=w['vpg'].astype(float), nB=sc_n, vpB=sc_vp)
    P(f"  window {k}:")
    pct("transits, no gaps removed", w['n'])
    pct("transits, reading A", PRED[k]['nA'])
    pct("transits, reading B", sc_n, "{:.1f}")
    pct("visibility periods, no gaps removed", w['vp'])
    pct("visibility periods, reading A", PRED[k]['vpA'])
    pct("visibility periods, reading B", sc_vp, "{:.1f}")
P()
P("share of the 28,142 stars that would NOT reach a printed minimum number (reading A | reading B):")
def fail(label, k, cond):
    a = cond(PRED[k]['nA'], PRED[k]['vpA']); b = cond(PRED[k]['nB'], PRED[k]['vpB'])
    P(f"  {label:92s} {k}: {100*np.mean(a):6.2f}% | {100*np.nanmean(np.where(np.isfinite(PRED[k]['vpB']), b, np.nan)):6.2f}%")
REQ = [("distance-limited input list: more than 12 visibility periods (216, Appendix A)", lambda n, v: ~(v > 12)),
       ("acceleration passed on by the astrometric solution: more than 11 periods (aa62345, p. 26)", lambda n, v: ~(v > 11)),
       ("JerkColour: more than 11 transits (216, Appendix B)", lambda n, v: ~(n > 11)),
       ("Orbital, processing: more than 13 transits and at least 13 periods (216, Appendix B)", lambda n, v: ~((n > 13) & (v >= 13))),
       ("exoplanet pipeline, published compilation: at least 21 periods (223, p. 7)", lambda n, v: ~(v >= 21)),
       ("Orbital, publication: at least 25 periods available (216, Appendix B)", lambda n, v: ~(v >= 25))]
for label, cond in REQ:
    for k in ('W528', 'W514'):
        fail(label, k, cond)
P()
P("how the last two depend on the number itself (share below the threshold, window W514, reading A | B):")
for thr in (19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30):
    a = PRED['W514']['vpA'] < thr; b = PRED['W514']['vpB']
    P(f"  fewer than {thr:2d} visibility periods: {100*np.mean(a):6.2f}% | {100*np.mean(b[np.isfinite(b)] < thr):6.2f}%")
dl = COL['W528']['vpg'] - COL['W514']['vpg']
P()
P(f"visibility periods lost by starting 49.86 d later (W528 minus W514, reading A): none for "
  f"{100*np.mean(dl == 0):.1f}% of the stars, one for {100*np.mean(dl == 1):.1f}%, two or more for "
  f"{100*np.mean(dl >= 2):.1f}%; transits lost: median {np.median(COL['W528']['ng'] - COL['W514']['ng']):.0f}, "
  f"mean {np.mean(COL['W528']['ng'] - COL['W514']['ng']):.2f}")

io.open(OUT, 'w', encoding='utf-8', newline='\n').write("\n".join(LINES) + "\n")
with io.open(CSV, 'w', encoding='utf-8', newline='\n') as f:
    f.write("star,source_id,pixel," + ",".join(f"{k}_{c}" for k, _, _, _ in WIN for c in ('n', 'vp', 'n_gaps', 'vp_gaps'))
            + ",E3_n_gaps3,E3_vp_gaps3\n")
    for i in range(N):
        f.write(f"{i},{ids[i]},{pix[i]}," + ",".join(str(int(v)) for v in A[i]) + "\n")
print(f"saved: {OUT}, {CSV}")
