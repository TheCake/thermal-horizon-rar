# -*- coding: utf-8 -*-
"""dr4_road_counts.py: how many more pairs a larger sample could hold.

A planning count for a possible new pair sample: further rows of the
catalogue of El-Badry, Rix and Heintz (2021) under the cuts of Paper 1's
Table 1, with the precision cut taken on errors of the size DR4 gives.
It is a forecast, not a test. No DR4 proper motion, parallax or velocity
is read and no archive is asked.

What it does
  1. Identity check. The eight counts of Paper 1's Table 1 (1,817,594 down
     to 14,071) are reproduced and asserted, against the numbers typed here
     from the table, the table in papers/paper1_wide_binaries.md and the
     ladder in data/paper1_figs.txt. The ladder's steps are written out
     once, in ladder_steps() (expressions of calcs/paper1_figures.py
     L118-131), because the shared loader holds the cuts as one expression.
     They are tied to the loader: their conjunction must equal the loader's
     mask row for row, with the precision cut and without it.
  2. Every count after that comes from the loader's own cut expression
     (dr4_t3_loader._arrays), called on the catalogue with columns
     replaced: the four proper-motion errors set to zero (every cut except
     the precision cut), or multiplied by the DR4 to EDR3 ratio (the
     precision cut on DR4-size errors), or, for the distance shells, the
     parallaxes, their errors and the proper-motion errors multiplied by
     far/200 and the magnitudes shifted by 5 log10 of it, which moves the
     distance cut from 200 pc to `far` and leaves every other cut where it
     is. ladder_steps() with the parallax limit as a parameter is run
     beside it as a cross-check.
  3. The pairs that fail only the precision cut, by separation bin
     (0.2-2, 2-6, 6-20, 20-50 kAU), and how far they are from passing: the
     precision statistic over the cut value.
  4. The ratio of DR4 to EDR3 formal proper-motion errors for the stars of
     the 14,070 pairs of the descriptive read, by EDR3 G magnitude. DR4
     side: columns pmra_error and pmdec_error of data/dr4_t3_pull/pullA.vot
     (pull A of 2026-12-08, single-star astrometry rows), matched to the
     stars by calcs/dr4_t3_build.py build() under T3_MATCH=src, with no
     pull B given, so no velocity of any kind is formed. EDR3 side:
     pmra_error1/2 and pmdec_error1/2 of the catalogue. Only error columns
     enter the ratio; the match itself uses positions, G and flags of pull A.
  5. The forecast: every star's EDR3 errors times the median ratio of its
     magnitude bin, then the loader's cuts. A bin with fewer than MIN_STARS
     matched stars takes the ratio of the nearest bin that has them, so
     stars fainter than the matched sample are given the ratio of its
     faintest measured bin. That is the assumption of the forecast. Beside
     it: the count with one ratio for all stars, and with every star given
     the ratios of a matched star of its bin drawn at random (the scatter
     of the ratio; SCATTER_DRAWS draws, seed SCATTER_SEED).
  6. The same counts beyond the distance cut, to 300, 400 and 600 pc.

Magnitude bins, MIN_STARS and the thresholds printed were fixed in this
file before its first run.

Sources: data/edr3_binaries.fits.gz (Zenodo 4435257),
data/dr4_t3_pull/pullA.vot with data/dr4_t3_jobs.json (job identifiers),
data/dr4_t0_ids.csv (the frozen pairs).

Usage (repository root):
  py -X utf8 calcs/dr4_road_counts.py     -> data/dr4_road_counts.txt
"""
import hashlib
import io
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)
import dr4_t3_loader as LDR                                   # noqa: E402
import dr4_t3_build as BLD                                    # noqa: E402
from dr4_t3_loader import SBINS, CATALOGUE                    # noqa: E402

OUT = 'data/dr4_road_counts.txt'
PULL_A = 'data/dr4_t3_pull/pullA.vot'
JOBS = 'data/dr4_t3_jobs.json'
PAPER = 'papers/paper1_wide_binaries.md'
FIGS = 'data/paper1_figs.txt'
TABLE1 = (1817594, 1148051, 111391, 100432, 95019, 78789, 74502, 14071)
CUT = 0.03                     # km/s, the precision cut of the ladder
FAR0 = 200.0                   # pc, the ladder's distance cut (5 mas)
SHELLS = (300.0, 400.0, 600.0)
G_EDGES = (0, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 22)
MIN_STARS = 100                # matched stars a bin needs to be "measured"
TIGHTER = (0.03, 0.02, 0.015, 0.01)
SCATTER_SEED, SCATTER_DRAWS = 20261214, 20
ERR = ('pmra_error', 'pmdec_error')
W = 50                         # width of the label column

L_ = []


def P(s=''):
    print(s, flush=True)
    L_.append(s)


class ColView:
    """the catalogue with some columns replaced, row for row; the loader
    reads columns by name and the list of column names, nothing else"""

    def __init__(self, d, repl):
        self._d, self._r, self.columns = d, repl, d.columns

    def __getitem__(self, name):
        return self._r[name] if name in self._r else self._d[name]

    def __len__(self):
        return len(self._d)


def loader_mask(d, far=FAR0, fac=None, zero=False):
    """the loader's cut expression on the catalogue with columns replaced.
    zero: the four proper-motion errors set to 0 (the precision cut always
    passes). fac: {column: factor per row} on the four proper-motion
    errors. far: the distance cut in pc; far = 200 replaces nothing more,
    another value multiplies parallaxes, parallax errors and proper-motion
    errors by k = far/200 and subtracts 5 log10(k) from the magnitudes
    (parallax cut at 5/k mas; signal to noise, consistency, separation,
    absolute magnitudes and the precision statistic unchanged)."""
    k = far/FAR0
    repl = {}
    for i in '12':
        for a in ERR:
            e = d[a + i]
            if zero:
                e = np.zeros_like(e)
            elif fac is not None:
                e = e*fac[a + i]
            if k != 1.0:
                e = e*k
            if zero or fac is not None or k != 1.0:
                repl[a + i] = e
        if k != 1.0:
            repl['parallax' + i] = d['parallax' + i]*k
            repl['parallax_error' + i] = d['parallax_error' + i]*k
            repl['phot_g_mean_mag' + i] = np.asarray(
                d['phot_g_mean_mag' + i], dtype=np.float64) - 5.0*np.log10(k)
    with np.errstate(all='ignore'):
        return LDR._arrays(ColView(d, repl) if repl else d, vel=False)['ok']


def sigv_of(d, e=None, fac=None):
    """the ladder's precision statistic [km/s] (dr4_t3_loader.py L141-142,
    expression copied; tied to the loader's mask in check I3). e = mapping
    with the four proper-motion errors (default the catalogue's), fac =
    factors per row on them."""
    e = d if e is None else e
    f = {a + i: (1.0 if fac is None else fac[a + i]) for a in ERR
         for i in '12'}
    plx = 0.5*(d['parallax1']+d['parallax2'])
    with np.errstate(all='ignore'):
        return 4.74047/plx*np.sqrt((e['pmra_error1']*f['pmra_error1'])**2
                                   + (e['pmdec_error1']*f['pmdec_error1'])**2
                                   + (e['pmra_error2']*f['pmra_error2'])**2
                                   + (e['pmdec_error2']*f['pmdec_error2'])**2)


def ladder_steps(d, plx_min=5.0, sigv=None):
    """Table 1's eight steps, expressions of calcs/paper1_figures.py
    L118-131 with the parallax limit as a parameter. Used for the per-step
    counts and as a cross-check; no forecast count is taken from it."""
    plx1, plx2 = d['parallax1'], d['parallax2']
    eplx1, eplx2 = d['parallax_error1'], d['parallax_error2']
    sep, Rch = d['sep_AU'], d['R_chance_align']
    G1m, G2m = d['phot_g_mean_mag1'], d['phot_g_mean_mag2']
    with np.errstate(all='ignore'):
        MG1 = G1m+5*np.log10(np.maximum(plx1, 1e-6))-10
        MG2 = G2m+5*np.log10(np.maximum(plx2, 1e-6))-10
        if sigv is None:
            sigv = sigv_of(d)
        return [
            ("catalogue rows", np.ones(len(sep), dtype=bool)),
            ("chance-alignment probability below 0.01", Rch < 0.01),
            (f"both parallaxes above {plx_min:.4g} mas",
             (plx1 > plx_min) & (plx2 > plx_min)),
            ("parallax signal to noise above 20, both stars",
             (plx1/np.maximum(eplx1, 1e-6) > 20)
             & (plx2/np.maximum(eplx2, 1e-6) > 20)),
            ("parallaxes consistent within 3 sigma",
             np.abs(plx1-plx2) < 3*np.hypot(eplx1, eplx2)),
            ("projected separation 200 AU to 50 kAU",
             (sep > 200) & (sep < 50000)),
            ("both stars on the main sequence (2.6 < M_G < 14.2)",
             (MG1 > 2.6) & (MG1 < 14.2) & (MG2 > 2.6) & (MG2 < 14.2)),
            ("pair velocity precision below 0.03 km/s", sigv < CUT),
        ]


def conj(steps, upto):
    m = np.ones(len(steps[0][1]), dtype=bool)
    for _, s in steps[:upto]:
        m &= s
    return m


def table1_of_paper():
    """the eight counts of Table 1 as printed in the paper"""
    t = io.open(PAPER, encoding='utf-8').read()
    a = t.index('*Table 1.')
    rows = re.findall(r'^\|[^|\n]*\|\s*([\d,]+)\s*\|\s*$', t[a:a + 2000],
                      flags=re.M)
    return tuple(int(r.replace(',', '')) for r in rows[:8])


def ladder_of_figs():
    """the eight counts of the ladder printed by calcs/paper1_figures.py"""
    t = io.open(FIGS, encoding='utf-8').read().split('\n')
    a = t.index('cut ladder (sequential):')
    return tuple(int(s.rsplit(':', 1)[1]) for s in t[a + 1:a + 9])


def by_sep(mask, s_kau):
    return [int(np.count_nonzero(mask & (s_kau >= b[0]) & (s_kau < b[1])))
            for b in SBINS]


def row(label, vals):
    return f"  {label:<{W}}" + ''.join(f"{v:>10}" for v in vals) \
        + f"{sum(vals):>10}"


def main():
    from astropy.io import fits
    P("dr4_road_counts.py: candidate pairs for a larger sample. A planning "
      "forecast, not a test.")
    P("No DR4 proper motion, parallax or velocity is read; no archive is "
      "asked.")
    d = fits.open(CATALOGUE, memmap=False)[1].data
    n = len(d)
    s_kau = np.asarray(d['sep_AU'], dtype=np.float64)/1e3
    head = f"  {'':<{W}}" + ''.join(f"{f'{b[0]:g}-{b[1]:g}':>10}"
                                   for b in SBINS) + f"{'all':>10}"

    # ------------------------------------------------ 1. identity checks
    P()
    P("1. IDENTITY CHECKS (each one asserted; the script stops at the first "
      "that fails)")
    steps = ladder_steps(d)
    seq = tuple(int(conj(steps, i + 1).sum()) for i in range(8))
    P("  the ladder of Paper 1's Table 1, cuts applied in sequence:")
    for (nm, _), c, t in zip(steps, seq, TABLE1):
        P(f"    {nm:<52}{c:>10,}   Table 1: {t:>10,}   "
          f"{'equal' if c == t else 'DIFFERENT'}")
    assert seq == TABLE1, (seq, TABLE1)
    tp, tf = table1_of_paper(), ladder_of_figs()
    assert tp == TABLE1, tp
    assert tf == TABLE1, tf
    P(f"  I1 the eight counts equal the table in {PAPER} and the ladder in "
      f"{FIGS}: True")
    ok = loader_mask(d)
    same2 = bool(np.array_equal(conj(steps, 8), ok))
    P(f"  I2 the loader's mask (dr4_t3_loader._arrays) holds {int(ok.sum()):,}"
      f" pairs and equals the conjunction of the eight steps row for row: "
      f"{same2}")
    assert same2 and int(ok.sum()) == TABLE1[7]
    noprec = loader_mask(d, zero=True)
    sigv = sigv_of(d)
    same3 = bool(np.array_equal(conj(steps, 7), noprec))
    same3b = bool(np.array_equal(noprec & (sigv < CUT), ok))
    P(f"  I3 the loader's mask with the four proper-motion errors set to "
      f"zero holds {int(noprec.sum()):,} pairs, equals the conjunction of "
      f"the first seven steps row for row: {same3}; cutting it at a "
      f"precision statistic below {CUT} gives the loader's mask back row "
      f"for row: {same3b}")
    assert same3 and same3b and int(noprec.sum()) == TABLE1[6]
    okf = BLD.frozen(d)
    same4 = bool(np.array_equal(okf, ok))
    P(f"  I4 the same mask through dr4_t3_build.frozen(), whose source "
      f"identifiers equal data/dr4_t0_ids.csv: {same4}")
    assert same4
    unread = noprec & ~ok
    P(f"  pairs that pass every cut except the precision cut: "
      f"{int(noprec.sum()):,}; of these Paper 1 kept {int(ok.sum()):,}; "
      f"fail only the precision cut: {int(unread.sum()):,}")
    assert int(unread.sum()) == TABLE1[6] - TABLE1[7] == 60431
    for nm in ('parallax1', 'parallax_error1', 'pmra_error1', 'pmdec_error1',
               'phot_g_mean_mag1', 'sep_AU'):
        P(f"    column {nm}: stored as {d[nm].dtype}")

    # ------------------------------ 2. the pairs failing only precision
    P()
    P("2. PAIRS INSIDE 200 PC THAT FAIL ONLY THE PRECISION CUT (EDR3 "
      "errors), by projected separation [kAU]")
    P(head)
    P(row("every cut except precision", by_sep(noprec, s_kau)))
    P(row("kept by Paper 1 (precision below 0.03)", by_sep(ok, s_kau)))
    P(row("fail only the precision cut", by_sep(unread, s_kau)))
    x = sigv/CUT
    P("  how far from passing: the precision statistic over the cut value "
      "(1 = at the cut), pairs failing only that cut")
    P(f"  {'':<{W}}" + ''.join(f"{f'{b[0]:g}-{b[1]:g}':>10}" for b in SBINS)
      + f"{'all':>10}")
    sel = [unread & (s_kau >= b[0]) & (s_kau < b[1]) for b in SBINS] + [unread]
    for q, nm in ((25, 'first quartile'), (50, 'median'),
                  (75, 'third quartile'), (100, 'largest')):
        P(f"  {nm:<{W}}" + ''.join(f"{np.percentile(x[m], q):>10.2f}"
                                  for m in sel))
    for lo, hi, nm in ((1, 2, 'within a factor 2 of the cut'),
                       (1, 3, 'within a factor 3'),
                       (1, 4, 'within a factor 4'),
                       (4, np.inf, 'beyond a factor 4')):
        P(row(nm, by_sep(unread & (x >= lo) & (x < hi), s_kau)))

    # ----------------------------------- 3. DR4 to EDR3 error ratio
    P()
    P("3. RATIO OF DR4 TO EDR3 FORMAL PROPER-MOTION ERRORS, stars of the "
      "pairs of the descriptive read")
    os.environ['T3_MATCH'] = 'src'
    for v in ('T3_QMEM', 'T3_PLX', 'T3_ROT', 'T3_VEL'):
        os.environ.pop(v, None)
    A = BLD._read_one(PULL_A)
    sha = hashlib.sha256(io.open(PULL_A, 'rb').read()).hexdigest()
    assert not any(c in A for c in ('pmra', 'pmdec', 'parallax')), \
        'pull A is expected to hold no proper motion and no parallax'
    rep = []
    with np.errstate(all='ignore'):
        Ld = BLD.build(d, {'A': A, 'B': None}, out=rep.append, vel='pull')
    assert Ld['has_vel'] is False and Ld['vt_d'] is None \
        and Ld['vel_source'] is None
    ok70 = Ld['ok']
    P(f"  DR4 side: {PULL_A} (sha256 {sha[:16]}), columns pmra_error and "
      f"pmdec_error [mas/yr]; its {len(A['star']):,} rows hold the columns "
      f"{', '.join(sorted(A))}")
    P("  matched by calcs/dr4_t3_build.py build() with T3_MATCH=src and no "
      "pull B: velocities formed: " + str(Ld['has_vel']))
    P("  " + [s for s in rep if s.startswith('DR4 build')][0])
    assert int(ok70.sum()) == 14070 and not np.any(ok70 & ~ok)
    jobs = json.load(io.open(JOBS, encoding='utf-8'))
    st = [j for j in jobs if j.get('result_file') == PULL_A]
    assert len(st) == 1 and st[0]['result_sha256'] == sha, \
        'pull A differs from its record in ' + JOBS
    P(f"  archive jobs of pull A ({JOBS}; the file's sha256 equals its "
      f"record there). Error and quality columns (all-source astrometry), "
      f"then G (gaia_source); identifier, creation time UTC:")
    for pre in ('pullA1_part', 'pullA2_part'):
        for j in jobs:
            if j['name'].startswith(pre) and j.get('phase') == 'COMPLETED':
                P(f"    {j['name']}  {j['job_id']}  {j['creation_time']}")
    P("  EDR3 side: pmra_error1/2 and pmdec_error1/2 of " + CATALOGUE)
    g2 = {i: np.asarray(d['phot_g_mean_mag' + i], dtype=np.float64)
          for i in '12'}
    R = {}
    for a in ERR:
        R[a] = np.concatenate([
            np.asarray(Ld['rows'][a + i][ok70], dtype=np.float64)
            / np.asarray(d[a + i][ok70], dtype=np.float64) for i in '12'])
        assert np.all(np.isfinite(R[a])) and np.all(R[a] > 0)
    gs = np.concatenate([g2[i][ok70] for i in '12'])
    assert np.all(np.isfinite(gs))
    assert gs.min() >= G_EDGES[0] and gs.max() < G_EDGES[-1]
    both = np.concatenate([R[a] for a in ERR])
    P(f"  {gs.size:,} stars of {int(ok70.sum()):,} pairs. Ratio DR4 / EDR3, "
      f"all stars: median {np.median(R['pmra_error']):.3f} in right "
      f"ascension, {np.median(R['pmdec_error']):.3f} in declination, "
      f"{np.median(both):.3f} both; 16th to 84th percentile "
      f"{np.percentile(both, 16):.3f} to {np.percentile(both, 84):.3f}; "
      f"share of ratios above 1: {np.mean(both > 1):.4f}")
    nb = len(G_EDGES) - 1
    bi = np.digitize(gs, G_EDGES[1:-1])
    cnt = np.bincount(bi, minlength=nb)
    med = {a: np.array([np.median(R[a][bi == k]) if cnt[k] else np.nan
                        for k in range(nb)]) for a in ERR}
    meas = cnt >= MIN_STARS
    assert meas.any()
    near = np.array([min(np.nonzero(meas)[0], key=lambda j: (abs(j - k), j))
                     for k in range(nb)])
    use = {a: med[a][near] for a in ERR}
    P(f"  by EDR3 G magnitude (a bin is 'measured' with at least "
      f"{MIN_STARS} matched stars; another bin takes the ratio of the "
      f"nearest measured bin):")
    P(f"    {'G':>7} {'stars':>7} {'median RA':>10} {'median Dec':>11} "
      f"{'16th-84th, both':>17}   ratio used (RA, Dec)")
    for k in range(nb):
        m = bi == k
        if cnt[k]:
            b2 = np.concatenate([R[a][m] for a in ERR])
            mid = (f"{med['pmra_error'][k]:>10.3f} {med['pmdec_error'][k]:>11.3f}"
                   f" {np.percentile(b2, 16):>8.3f}-{np.percentile(b2, 84):<8.3f}")
        else:
            mid = f"{'':>10} {'':>11} {'':>17}"
        P(f"    {G_EDGES[k]:>3}-{G_EDGES[k + 1]:<3} {cnt[k]:>7} {mid}   "
          f"{use['pmra_error'][k]:.3f}, {use['pmdec_error'][k]:.3f}"
          + ('' if meas[k] else f"   (not measured: taken from "
             f"{G_EDGES[near[k]]}-{G_EDGES[near[k] + 1]})"))
    # the pair statistic of the loader on both sides
    sS, sO = Ld['sig_S'], Ld['sig_O']
    sd4 = sigv_of(d, e=Ld['rows'])
    assert np.allclose(sd4[ok70], np.sqrt(2.0)*sO, rtol=1e-5, atol=0)
    s70 = s_kau[ok70]
    P(f"  per pair, the loader's error per axis [km/s]: EDR3 median "
      f"{np.median(sS):.4f}, DR4 median {np.median(sO):.4f} (LOG.md L276 "
      f"gives 0.0043), median of DR4 / EDR3 {np.median(sO/sS):.3f}; by "
      f"separation bin "
      + ', '.join(f"{np.median((sO/sS)[(s70 >= b[0]) & (s70 < b[1])]):.3f}"
                  for b in SBINS))
    P(f"  the ladder's precision statistic of these pairs on their DR4 "
      f"errors [km/s]: median {np.median(sd4[ok70]):.4f}, 84th percentile "
      f"{np.percentile(sd4[ok70], 84):.4f}, 95th {np.percentile(sd4[ok70], 95):.4f}"
      f", largest {sd4[ok70].max():.4f}; pairs at or above {CUT}: "
      f"{int(np.sum(sd4[ok70] >= CUT))} (LOG.md L271: a cut on the DR4 "
      f"error drops 69 pairs); the same statistic on their EDR3 errors: "
      f"median {np.median(sigv[ok70]):.4f}, 84th percentile "
      f"{np.percentile(sigv[ok70], 84):.4f}")

    # ------------------------------------------------ 4. the forecast
    kb = {i: np.digitize(g2[i], G_EDGES[1:-1]) for i in '12'}
    fac = {a + i: use[a][kb[i]] for a in ERR for i in '12'}
    extr = (~meas)[kb['1']] | (~meas)[kb['2']]
    unm = ', '.join(f"{G_EDGES[k]}-{G_EDGES[k + 1]}" for k in range(nb)
                    if not meas[k])
    sp = sigv_of(d, fac=fac)
    rr = sp[ok70]/sd4[ok70]
    P()
    P("4. FORECAST: THE PRECISION CUT ON DR4-SIZE ERRORS, pairs inside "
      "200 pc")
    P("  Each star's EDR3 errors are multiplied by the median ratio of its "
      "magnitude bin, then the loader's cuts are applied. ASSUMPTION: a star "
      "of a pair not yet observed in DR4 improves like the matched stars of "
      "its magnitude, and stars fainter than the measured bins like the "
      "faintest measured bin. No DR4 error of these pairs has been read.")
    P(f"  check of the recipe on the {int(ok70.sum()):,} matched pairs "
      f"(forecast over true DR4 statistic): median {np.median(rr):.3f}, 16th "
      f"to 84th percentile {np.percentile(rr, 16):.3f} to "
      f"{np.percentile(rr, 84):.3f}")
    ok4 = loader_mask(d, fac=fac)
    assert bool(np.array_equal(noprec & (sp < CUT), ok4))
    assert not np.any(ok4 & ~noprec)
    new = ok4 & ~ok
    P(f"  of the {int(ok.sum()):,} pairs Paper 1 kept, {int((ok & ok4).sum()):,}"
      f" pass on the scaled errors as well")
    P(head)
    P(row("fail only the precision cut (EDR3)", by_sep(unread, s_kau)))
    P(row("of these pass on DR4-size errors (forecast)", by_sep(new, s_kau)))
    P(row("  with a star in a bin not measured", by_sep(new & extr, s_kau)))
    P(row("still fail on DR4-size errors", by_sep(unread & ~ok4, s_kau)))
    a_, b_ = by_sep(new, s_kau), by_sep(ok, s_kau)
    P(f"  {'new pairs over the pairs Paper 1 kept':<{W}}"
      + ''.join(f"{u/v:>10.2f}" for u, v in zip(a_, b_))
      + f"{sum(a_)/sum(b_):>10.2f}")
    P(f"  magnitude bins not measured: G {unm}")
    P("  how well measured the new pairs would be: forecast DR4 statistic "
      "[km/s] of the pairs in the row 'of these pass on DR4-size errors'")
    seln = [new & (s_kau >= b[0]) & (s_kau < b[1]) for b in SBINS] + [new]
    for q, nm in ((25, 'first quartile'), (50, 'median'),
                  (75, 'third quartile')):
        P(f"  {'  ' + nm:<{W}}" + ''.join(f"{np.percentile(sp[m], q):>10.4f}"
                                        for m in seln))
    P(f"  for scale, the pairs already read: median {np.median(sd4[ok70]):.4f}"
      f" on their DR4 errors, {np.median(sigv[ok70]):.4f} on their EDR3 "
      f"errors. On this forecast the new pairs would be measured in DR4 "
      f"about as well as the present pairs were in EDR3, and less well than "
      f"the present pairs are in DR4.")
    P("  the same with one ratio for every star and both coordinates "
      "(how much the forecast leans on the ratio):")
    lo = float(min(np.nanmin(med[a][meas]) for a in ERR))
    hi = float(max(np.nanmax(med[a][meas]) for a in ERR))
    for r, nm in ((lo, 'smallest measured bin median'),
                  (hi, 'largest measured bin median'),
                  (1/4.0, 'gain of 4 (DR4.md L450, upper)'),
                  (1/2.7, 'gain of 2.7 (DR4.md L450, lower)'),
                  (0.5, 'ratio 0.5'), (1.0, 'ratio 1: no gain (check)')):
        f1 = {a + i: r for a in ERR for i in '12'}
        m1 = loader_mask(d, fac=f1) & ~ok
        if r == 1.0:
            assert not m1.any()
        P(row(f"ratio {r:.3f}: {nm}", by_sep(m1, s_kau)))
    # the scatter of the ratio: each star takes the pair (RA, Dec) of
    # ratios of a matched star of its magnitude bin drawn at random
    rng = np.random.default_rng(SCATTER_SEED)
    members = {k: np.nonzero(bi == k)[0] for k in range(nb) if meas[k]}
    draws = []
    for _ in range(SCATTER_DRAWS):
        fd = {}
        for i in '12':
            src = near[kb[i]]
            pick = np.zeros(n, dtype=np.int64)
            for k, mem in members.items():
                m = src == k
                pick[m] = mem[rng.integers(0, len(mem), int(m.sum()))]
            for a in ERR:
                fd[a + i] = R[a][pick]
        draws.append(by_sep(loader_mask(d, fac=fd) & unread, s_kau))
    draws = np.array(draws)
    tot = draws.sum(axis=1)
    P(f"  the same with the scatter of the ratio: each star takes the ratios "
      f"of a matched star of its magnitude bin drawn at random "
      f"({SCATTER_DRAWS} draws, seed {SCATTER_SEED}); mean count and range "
      f"over the draws:")
    P(f"  {'  mean':<{W}}" + ''.join(f"{v:>10.0f}" for v in draws.mean(axis=0))
      + f"{tot.mean():>10.0f}")
    P(f"  {'  smallest and largest total':<{W}}" + f"{'':>40}"
      + f"{f'{tot.min()}-{tot.max()}':>10}")
    P("  a tighter cut on the forecast DR4 statistic, pairs failing only "
      "the EDR3 precision cut:")
    for t in TIGHTER:
        P(row(f"forecast DR4 statistic below {t:g} km/s",
              by_sep(unread & (sp < t), s_kau)))
    P("  as well measured in DR4 as the pairs already read (their true DR4 "
      "statistic):")
    for q, nm in ((50, 'median'), (84, '84th percentile'),
                  (95, '95th percentile'), (100, 'largest')):
        t = float(np.percentile(sd4[ok70], q))
        P(row(f"below their {nm}, {t:.4f} km/s",
              by_sep(unread & (sp < t), s_kau)))
    P("  stars of these pairs by magnitude bin (pairs failing only the "
      "EDR3 precision cut; of them the forecast new pairs):")
    for k in range(nb):
        P(f"    G {G_EDGES[k]:>2}-{G_EDGES[k + 1]:<2}: "
          f"{int(np.sum(kb['1'][unread] == k) + np.sum(kb['2'][unread] == k)):>7}"
          f" {int(np.sum(kb['1'][new] == k) + np.sum(kb['2'][new] == k)):>7}"
          f"   {'measured' if meas[k] else 'not measured'}")

    # ------------------------------------------------ 5. beyond 200 pc
    P()
    P("5. BEYOND THE DISTANCE CUT (both parallaxes above 5 mas = 200 pc): "
      "the same cuts with the distance cut moved out")
    P("  Parallax signal to noise, parallax consistency, chance-alignment "
      "probability and the main-sequence cut stay on EDR3 values; only the "
      "proper-motion errors are scaled. Counts are cumulative: both "
      "parallaxes above 1000/far mas.")
    cum = {}
    for far in (FAR0,) + SHELLS:
        m0 = loader_mask(d, far=far, zero=True)
        m3 = loader_mask(d, far=far)
        m4 = loader_mask(d, far=far, fac=fac)
        stp = ladder_steps(d, plx_min=1000.0/far)
        st4 = ladder_steps(d, plx_min=1000.0/far, sigv=sp)
        dif = (int(np.sum(m0 != conj(stp, 7))), int(np.sum(m3 != conj(stp, 8))),
               int(np.sum(m4 != conj(st4, 8))))
        cum[far] = (m0, m3, m4)
        P(f"  to {far:.0f} pc: every cut except precision {int(m0.sum()):,}; "
          f"precision on EDR3 errors {int(m3.sum()):,}; on DR4-size errors "
          f"{int(m4.sum()):,}; rows where the loader's mask and the "
          f"written-out ladder differ: {dif[0]}, {dif[1]}, {dif[2]}")
        assert dif == (0, 0, 0), dif
        if far == FAR0:
            assert np.array_equal(m0, noprec) and np.array_equal(m3, ok) \
                and np.array_equal(m4, ok4)
    P("  shells (pairs with at least one star beyond the inner limit), by "
      "projected separation [kAU]:")
    P(head)
    prev = FAR0
    tot_new = np.zeros(n, dtype=bool)
    for far in SHELLS:
        sh = [cum[far][j] & ~cum[prev][j] for j in range(3)]
        assert not np.any(sh[2] & ok)
        P(row(f"{prev:.0f}-{far:.0f} pc: every cut except precision",
              by_sep(sh[0], s_kau)))
        P(row(f"{prev:.0f}-{far:.0f} pc: precision on EDR3 errors",
              by_sep(sh[1], s_kau)))
        P(row(f"{prev:.0f}-{far:.0f} pc: on DR4-size errors (forecast)",
              by_sep(sh[2], s_kau)))
        P(row("  of these not in the EDR3-precision row",
              by_sep(sh[2] & ~sh[1], s_kau)))
        P(row("  with a star in a bin not measured",
              by_sep(sh[2] & extr, s_kau)))
        P(f"  {'  median forecast DR4 statistic [km/s]':<{W}}"
          + ''.join(f"{np.median(sp[m]):>10.4f}" for m in
                    [sh[2] & (s_kau >= b[0]) & (s_kau < b[1]) for b in SBINS]
                    + [sh[2]]))
        tot_new |= sh[2]
        prev = far
    P()
    P("6. SUMMARY (forecast; pairs whose DR4 velocities are unread)")
    P(head)
    P(row("inside 200 pc, new on DR4-size errors", by_sep(new, s_kau)))
    P(row("200 to 600 pc, on DR4-size errors", by_sep(tot_new, s_kau)))
    P(row("both", by_sep(new | tot_new, s_kau)))
    P(row("pairs Paper 1 kept (for scale)", by_sep(ok, s_kau)))
    a_ = by_sep(new | tot_new, s_kau)
    P(f"  {'both over the pairs Paper 1 kept':<{W}}"
      + ''.join(f"{u/v:>10.2f}" for u, v in zip(a_, b_))
      + f"{sum(a_)/sum(b_):>10.2f}")
    P(f"  median forecast DR4 statistic [km/s]: new pairs inside 200 pc "
      f"{np.median(sp[new]):.4f}, pairs of 200 to 600 pc "
      f"{np.median(sp[tot_new]):.4f}; pairs already read "
      f"{np.median(sd4[ok70]):.4f} (their true DR4 errors)")
    P("  These are counts of candidates under EDR3 selection: a pair must "
      "still be found in DR4, and its DR4 errors are forecast from its "
      "magnitude, not read.")
    io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(L_) + '\n')


if __name__ == '__main__':
    main()
