# -*- coding: utf-8 -*-
"""Correction 25 gates (2026-12-03): the numbers Paper 1 prints under its two transfer rules.

Every number that correction 25 put into papers/paper1_wide_binaries.md is derived here a second time,
from data/stage12a_kernel_read.txt (the registered re-measurement, PREREG-P1-TRANSFER.md) and from the
two rules' formulas, and the sentence that carries it is looked up in the paper.  This is a check of
the transcription and of the rounding, not a second measurement: the fits are those of stage 12A.

Rounding.  The result file prints two or three decimals and the paper fewer.  A printed value that ends
in a 5 at the place where the paper rounds is a tie the result file cannot decide.  Where a reader
script printed the shorter form itself, that form is taken (the two-realization means of the five-node
read: data/stage7jz_read.txt for the older rule, the reader's text inside the result file for the
newer; the older rule's pinned row: data/paper1_figs.txt).  Elsewhere both neighbours are accepted and
the gate's message names the tie.

Checks (each names what a failure vetoes):
  G25-0   the result file ends in the OUTSIDE verdict with three of five bars failed; which conditions
          the paper names as failed and as held                                  -> the correction's premise
  G25-1   five-node read: means and cells under both rules; the shifts; the scatter between the two
          realizations; what moved down                              -> abstract, Section 6.1, front note, App. A
  G25-2   extended noise grid: range, edge shares, what the extension cedes      -> Sections 4.1, 4.2, 6.1, 9.4
  G25-3   pinned companion fraction: amplitudes, kinematics costs, their ratios  -> Section 6.1, App. A
  G25-4   physical envelope: range, the shift of its lower end, the one cell at the threshold, the
          envelope fit's own two-realization means                               -> Section 6.1, App. A
  G25-5   unchanged quantities: classification, fitted nodes, anchor scan, width; the scale factor on the
          wobble now and in August; the registration's +12.5 and 0.25 as quoted  -> Section 6.1, App. A
  G25-6   the two rules against the period (formulas)                            -> Section 6.1
  G25-7   Table 4, Figure 3 caption, conclusion 5                                -> the tables and the summary
  G25-8   the registered forecast quoted whole, the correction count, the August measurement of the same
          difference (data/stage8lb_read.txt), the July test with the near-parabolic weight frozen
          (data/stage7i_verdict.txt), "roughly a third"; the times of the registration, of the run and of
          the result against the Gaia DR4 release hour (LOG.md; the commit times from git where the
          history is at hand)                                        -> Sections 3.3, 6.1, front note, App. A
  G25-9   the same numbers outside Paper 1: the companion paper (Section 7.2, Appendix A, front note),
          the README, the erratum E7 of PAPER.md, the four ledger rows bin-12a-*  -> those files

Usage: py data/corr25_gates.py [path to the paper]   (default: papers/paper1_wide_binaries.md)

2026-12-14, correction 27 (Paper 1 draft 0.22: the pair velocities recomputed with the turn of the east/north
axes between the two stars removed).  The result file of stage 12A holds the fits on the velocities as they
stood on 2026-12-02, and the paper no longer prints those values as its results: they stay in the paragraph of
Section 6.1 that reports the registered run, in the entry of correction 25 in Appendix A and in the draft line.
Every needle of this suite that looked up such a value in a sentence which now prints the corrected one is
RETIRED: its call of has() became a call of retired(), which looks nothing up and is counted in the last line of
the output.  The corrected values are checked by data/corr27_gates.py against the outputs of stage 4QE.  What
stays here: G25-0 (the verdict of the registered run), G25-6 (the two rules against the period), G25-8 (the
registered forecast and the times of the registration against the Gaia DR4 release hour), the internal
arithmetic of the result file, and every needle on the record of that run that the paper still carries.  A
needle whose sentence only changed its tense or its wording is advanced where it stands, with a dated comment.
G25-7 (Table 4, the Figure 3 caption, conclusion 5) had only needles of the first kind and is retired as a check;
the suite counts nine.
"""
import csv, datetime, io, itertools, math, os, re, subprocess, sys
from decimal import Decimal, ROUND_HALF_DOWN, ROUND_HALF_UP

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
rd = lambda *p: io.open(os.path.join(*p), encoding="utf-8").read()
P1 = rd(sys.argv[1]) if len(sys.argv) > 1 else rd(ROOT, "papers", "paper1_wide_binaries.md")
R = rd(HERE, "stage12a_kernel_read.txt")
RL = R.splitlines()
OLDA = rd(HERE, "stage7jz_read.txt")
FIGS = rd(HERE, "paper1_figs.txt")
PRE = rd(ROOT, "PREREG-P1-TRANSFER.md")
PREN = re.sub(r"\s+", " ", PRE)                              # the registration is wrapped
A8 = rd(HERE, "stage8lb_read.txt")                           # the August measurement of the same difference
LOG = rd(ROOT, "LOG.md")

P2 = rd(ROOT, "papers", "paper2_rar_coefficients.md")
README = re.sub(r"\s+", " ", rd(ROOT, "README.md"))         # wrapped as well
ERR = re.sub(r"\n> ?", " ", rd(ROOT, "PAPER.md"))          # the errata block is a wrapped block quote
LEDGER = rd(ROOT, "LEDGER.csv")

fails, NG = [], 9          # nine since 2026-12-14: G25-7 is retired (correction 27; see the docstring)
def gate(name, cond, msg=""):
    print(f"{name}: {'PASS' if cond else 'FAIL'} {msg}")
    if not cond: fails.append(name)

RETIRED = []
def retired(template, _text=None, **kw):
    """A needle retired on 2026-12-14 (correction 27): the sentence it looked up now prints the value on corrected
    pair velocities, which data/corr27_gates.py checks.  Nothing is looked up; the call keeps the template on
    record and is counted."""
    RETIRED.append(template)
    return True

MINUS = "−"
CELL = ("simple 31", "simple 101", "BE 31", "BE 101")
TAGS = ("older", "newer")

def rnd(s, d):
    """Admissible roundings of the printed decimal string s to d decimals (two of them at a tie)."""
    q = Decimal(1).scaleb(-d)
    x = Decimal(s.replace("+", ""))
    return sorted({str(x.quantize(q, rounding=ROUND_HALF_UP)), str(x.quantize(q, rounding=ROUND_HALF_DOWN))})

TIES = []
def has(template, _text=None, **kw):
    """True if the paper (or _text) holds the template with one admissible rounding of every value."""
    keys = list(kw)
    forms = [v if isinstance(v, list) else [v] for v in kw.values()]
    for k, f in zip(keys, forms):
        if len(f) > 1: TIES.append(f"{k}: {' or '.join(f)}")
    text = P1 if _text is None else _text
    found = [c for c in itertools.product(*forms) if template.format(**dict(zip(keys, c))) in text]
    if not found:
        print("   missing:", template.format(**{k: "|".join(f) for k, f in zip(keys, forms)})[:230])
    return bool(found)

def one(pred, what):
    c = [l for l in RL if pred(l)]
    assert len(c) == 1, (what, len(c))
    return c[0]
def cells(tag, key):
    l = one(lambda l: l.startswith(f"[{tag}] {key}"), (tag, key))
    out = {}
    for c in CELL:
        m = re.search(re.escape(c) + r" (-?[0-9.]+)/([+-][0-9.]+)", l)
        out[c] = (m.group(1), m.group(2))
    return out
def after(tag, t):
    i = [k for k, l in enumerate(RL) if l.startswith(f"[{tag}] {t} ")]
    return RL[i[-1] + 1]          # the last one: the statement under the tag's own rule
def lo_hi(vals, d):
    v = sorted(vals, key=float)
    return rnd(v[0], d), rnd(v[-1], d)

A = {t: cells(t, "A five-node read") for t in TAGS}
B = {t: cells(t, "B extended noise grid") for t in TAGS}
C10 = {t: cells(t, "C pinned at 0.10") for t in TAGS}
C35 = {t: cells(t, "C pinned at 0.35") for t in TAGS}
D = {t: cells(t, "D physical envelope") for t in TAGS}

# ---------------------------------------------------------------------------------------------- G25-0
last = RL[-1]
failed, held = re.findall(r"B(\d) FAIL", last), re.findall(r"B(\d) pass", last)
lst = lambda v: ", ".join(v[:-1]) + " and " + v[-1]
gate("G25-0", last == "==> 12A VERDICT: OUTSIDE  [B1 FAIL; B2 pass; B3 FAIL; B4 FAIL; B5 pass]"
     and "R0 PASS; R1 PASS" in R and len(failed) == 3 and len(held) == 2
     and "The result fell outside those conditions on three of the five." in P1
     and f"Conditions {lst(failed)} failed:" in P1 and f"Conditions {lst(held)} held." in P1,
     f"(conditions failed: {lst(failed)}; held: {lst(held)})")

# ---------------------------------------------------------------------------------------------- G25-1
means = {}
for t in TAGS:
    l = one(lambda l: l.startswith(f"[{t}] A means over the two realizations"), "means")
    m = re.search(r"simple a = ([0-9.]+), dN = ([+-][0-9.]+), P\(sq>0\) = ([0-9.]+); "
                  r"BE a = ([0-9.]+), dN = ([+-][0-9.]+), P\(sq>0\) = ([0-9.]+); deferral rule silent; "
                  r"class AMBIGUOUS-CARRIED", l)
    means[t] = m.groups()
# the readers' own one-decimal print of the means
def own(text):
    out = []
    for fam in ("simple", "BE"):
        m = re.search(r"^\s*" + fam + r" seed-mean @ LANDED-CONV: a_marg=([0-9.]+) dN=\+([0-9.]+) ", text, re.M)
        out += [m.group(1), m.group(2)]
    return out
ownm = {"older": own(OLDA), "newer": own(R[R.index("the four scripts' own text under the newer rule"):])}
ok1 = True
for t in TAGS:      # the readers' print is one of the admissible roundings of the result file's value
    ms = means[t]
    ok1 &= ownm[t][0] in rnd(ms[0], 2) and ownm[t][1] in rnd(ms[1], 1) \
        and ownm[t][2] in rnd(ms[3], 2) and ownm[t][3] in rnd(ms[4], 1)
nA, nNs, nB, nNb = ownm["newer"]
oA, oNs, oB, oNb = ownm["older"]
c = lambda t, k, d=2: rnd(A[t][k][0], d)
n = lambda t, k, d=1: rnd(A[t][k][1], d)
# retired 2026-12-14 (correction 27): the three sentences of Section 6.1 that state the amplitudes (the two means,
# the four cells, the older rule) now print the fits on corrected velocities (0.57 and 0.77 at 10.8 and 10.1;
# 0.42 and 0.62 at 4.8 and 6.8): data/corr27_gates.py, G27-4
ok1 &= retired("the fitted boost amplitude is α = {a} (simple family) and {b} (occupation family), at {c} and {d} "
               "log-likelihood units over Newton", a=nA, b=nB, c=nNs, d=nNb)
ok1 &= retired("the four cells individually give {a} and {b} at +{c} and +{d} (simple) and {e} and {f} at +{g} and "
               "+{h} (occupation)",
               a=c("newer", CELL[0]), b=c("newer", CELL[1]), c=n("newer", CELL[0]), d=n("newer", CELL[1]),
               e=c("newer", CELL[2]), f=c("newer", CELL[3]), g=n("newer", CELL[2]), h=n("newer", CELL[3]))
ok1 &= retired("Under the older rule the amplitudes are α = {a} and {b} at {c} and {d} units, individually {e} and {f} "
               "at +{g} and +{h} (simple) and {i} and {j} at +{k} and +{l} (occupation)", a=oA, b=oB, c=oNs, d=oNb,
               e=c("older", CELL[0]), f=c("older", CELL[1]), g=n("older", CELL[0]), h=n("older", CELL[1]),
               i=c("older", CELL[2]), j=c("older", CELL[3]), k=n("older", CELL[2]), l=n("older", CELL[3]))
ok1 &= has("The amplitudes rose from {e} and {f} to {a} and {b}, at {c} and {d} log-likelihood units over Newton "
           "against {g} and {h} before", a=nA, b=nB, c=nNs, d=nNb, e=oA, f=oB, g=oNs, h=oNb)   # the draft line (0.21)
# retired 2026-12-14 (correction 27): conclusion 5 and the abstract print the corrected means; the two-realization
# means against which the threshold is applied stand at +10.8 and +10.1 (data/corr27_gates.py, G27-4)
ok1 &= retired("On the five-node noise grid the full-sample means are {a} and {b} under the leakage curve against {e} "
               "and {f} under the older rule, a rise beyond the tolerance of 0.11 in the simple family",
               a=nA, b=nB, e=oA, f=oB)
ok1 &= retired("The full-sample amplitude ({a}–{b}; {e}–{f} before a fourth correction unified the companion-motion "
               "rule)", a=nA, b=nB, e=oA, f=oB)                                            # the abstract
ok1 &= has("the full-sample amplitudes rose from {e} and {f} to {a} and {b} (margins over Newton from +{g} and +{h} to "
           "+{c} and +{d})", a=nA, b=nB, c=nNs, d=nNb, e=oA, f=oB, g=oNs, h=oNb)           # Appendix A
ok1 &= retired("which stand at +{c} and +{d}", c=nNs, d=nNb)
# the shifts: the printed ones against the cells, then the sentences
sm = {}
for fam in ("simple", "BE"):
    l = one(lambda l: l.startswith(f"  A mean over the two realizations, {fam}:"), "mean shift")
    sm[fam] = re.search(r"d_alpha = ([+-][0-9.]+)", l).group(1)
ok1 &= abs(float(sm["simple"]) - (float(means["newer"][0]) - float(means["older"][0]))) < 1.1e-3
ok1 &= abs(float(sm["BE"]) - (float(means["newer"][3]) - float(means["older"][3]))) < 1.1e-3
sh = {}
for k in CELL:
    l = one(lambda l: l.startswith(f"  {k}: A "), "cell shift")
    m = re.search(r": A ([+-][0-9.]+)/\S+  B ([+-][0-9.]+)/", l)
    sh[k] = m.groups()
    ok1 &= abs(float(sh[k][0]) - (float(A["newer"][k][0]) - float(A["older"][k][0]))) < 1.1e-3
    ok1 &= abs(float(sh[k][1]) - (float(B["newer"][k][0]) - float(B["older"][k][0]))) < 1.1e-3
big_A = [k for k in CELL if abs(float(sh[k][0])) > 0.11]
big_B = [k for k in CELL if abs(float(sh[k][1])) > 0.11]
ok1 &= big_A == ["simple 31", "BE 31"] and big_B == ["simple 101", "BE 31"]
ok1 &= float(sm["simple"]) > 0.11 >= float(sm["BE"]) > 0
sgn = lambda s: s.replace("-", MINUS)
ok1 &= has("the mean amplitude of the simple family rose by {a} against a tolerance of 0.11 (occupation family: {b})",
           a=sm["simple"].lstrip("+"), b=sm["BE"].lstrip("+"))
ok1 &= has("by {a} and {b} on the five-node noise grid of the main fit (realization 31 of the simple and of the "
           "occupation family; the two "
           "realization-101 cells moved by {c} and {d}), and by {e} and {f} on the extended grid (simple family, "
           "realization 101; occupation family, realization 31)", a=sh["simple 31"][0], b=sh["BE 31"][0],
           c=sh["simple 101"][0], d=sgn(sh["BE 101"][0]), e=sh["simple 101"][1], f=sh["BE 31"][1])
ok1 &= has("the simple family's mean shift ({a} against 0.11)", a=sm["simple"].lstrip("+"))
over = Decimal(sm["simple"].lstrip("+")) - Decimal("0.11")
ok1 &= over > 0 and has("exceeding the tolerance by {a}", a=str(over))
# the scatter between the two realizations of a family, the scale the paper sets the shifts against
sc = {t: [abs(Decimal(A[t][f"{fam} 31"][0]) - Decimal(A[t][f"{fam} 101"][0])) for fam in ("simple", "BE")]
      for t in TAGS}
ok1 &= f"the two realizations of one family differ today by {sc['older'][0]} and {sc['older'][1]}" in PREN
so2, sn2 = [rnd(str(x), 2) for x in sc["older"]], [rnd(str(x), 2) for x in sc["newer"]]
# advanced 2026-12-14 (correction 27): the paragraph that reports the registered run is in the past tense now
# ("which was"); its numbers are those of the run and do not change
ok1 &= sn2[0] == sn2[1] and has("which was {a} and {b} under the older rule and {c} in both families under the leakage "
                                "curve", a=so2[0], b=so2[1], c=sn2[0])
ok1 &= has("({a} and {b} under the older rule)", a=so2[0], b=so2[1])
# what did not move toward a larger preference
ok1 &= sum(float(sh[k][0]) < 0 for k in CELL) == 1 and "one cell's amplitude fell" in P1
ok1 &= float(means["newer"][4]) < float(means["older"][4]) \
    and has("the occupation family's mean margin went from +{a} to +{b}", a=oNb, b=nNb)
gate("G25-1", ok1, f"(scatter between the realizations: older {sc['older'][0]} / {sc['older'][1]}, newer "
     f"{sc['newer'][0]} / {sc['newer'][1]}; the simple family's mean shift over the tolerance by {over})")

# ---------------------------------------------------------------------------------------------- G25-2
ok2 = True
rng = {}
for t in TAGS:
    rng[t] = lo_hi([B[t][k][0] for k in CELL], 2) + lo_hi([B[t][k][1] for k in CELL], 1)
# retired 2026-12-14 (correction 27): Section 6.1 prints the band on corrected velocities, 0.00–0.63 at +0.0 to +5.3
# (0.00–0.76 at +0.0 to +1.8): data/corr27_gates.py, G27-5
ok2 &= retired("the sensitivity band α = {a}–{b} at Δ lnL = +{c} to +{d} ({e}–{f} at +{g} to +{h})",
               a=rng["newer"][0], b=rng["newer"][1], c=rng["newer"][2], d=rng["newer"][3],
               e=rng["older"][0], f=rng["older"][1], g=rng["older"][2], h=rng["older"][3])
ok2 &= has("the top of the amplitude range on the extended noise grid (Section 4.2) rose from {f} to {b}, against the "
           "same tolerance", f=rng["older"][1], b=rng["newer"][1])
ok2 &= has("the top of the extended-grid range ({f} to {b}, against the same 0.11)", f=rng["older"][1],
           b=rng["newer"][1])
ok2 &= max(float(B["newer"][k][0]) for k in CELL) - max(float(B["older"][k][0]) for k in CELL) > 0.11
ok2 &= has("xtended-grid range went from {e}–{f} to {a}–{b}", a=rng["newer"][0], b=rng["newer"][1],
           e=rng["older"][0], f=rng["older"][1])
ok2 &= max(float(B["newer"][k][1]) for k in CELL) < max(float(B["older"][k][1]) for k in CELL) \
    and has("and the top of the margin range on the extended grid from +{h} to +{d}", h=rng["older"][3],
            d=rng["newer"][3])
zero = {t: [k for k in CELL if float(B[t][k][0]) == 0.0] for t in TAGS}
ok2 &= zero["older"] == zero["newer"] == ["simple 31"]
ok2 &= "one realization of the simple family sits exactly at zero under both rules" in P1
# the share of the posterior on the top node of the noise grid (four decimals in the shifts block)
l = one(lambda l: l.startswith("  B, P(fpm=3.0):"), "edge shares")
edge = {t: [] for t in TAGS}
for k in CELL:
    m = re.search(re.escape(k) + r" ([0-9.]+) -> ([0-9.]+)", l)
    edge["older"].append(m.group(1)); edge["newer"].append(m.group(2))
pct = {}
for t in TAGS:
    hi = [e for e in edge[t] if float(e) > 0.5]; lo = [e for e in edge[t] if float(e) <= 0.5]
    ok2 &= len(hi) == 3 and len(lo) == 1
    p = lambda e, d: rnd(str(Decimal(e)*100), d)
    hs = sorted(hi, key=float)
    pct[t] = (p(hs[0], 1), p(hs[-1], 1), p(lo[0], 0))
# retired 2026-12-14 (correction 27): the share of the posterior on the top noise node, Sections 4.1, 4.2 and 9.4.
# On corrected velocities it is 76.9–87.2% in three of four cells and 4% in the fourth under the leakage curve,
# and 98.3% and 99.8% in two of four with 33% and 36% in the other two under the older rule, so the older-rule
# sentences have a new form as well ("in two of the four"): data/corr27_gates.py, G27-5
ok2 &= retired("the real sky places {a}–{b}% at the edge in three of the four model realizations and {c}% in the "
               "fourth.", a=pct["newer"][0], b=pct["newer"][1], c=pct["newer"][2])
ok2 &= retired("the real sky places {d}–{e}% in three of the four model realizations and {f}% in the fourth",
               d=pct["older"][0], e=pct["older"][1], f=pct["older"][2])                    # Section 4.1
ok2 &= retired("The real sky places {a}–{b}% there in three of four reads.")                 # Section 4.2, older
ok2 &= retired("where the real sky puts {a}–{b}% in three of four reads")                    # Section 9.4, older
ok2 &= retired("nder the leakage curve the real sky places {a}–{b}% there in three of four")  # Section 4.2, newer
ok2 &= retired("nder the leakage curve the real sky puts {a}–{b}% there in three of four")    # Section 9.4, newer
# advanced 2026-12-14 (correction 27): Appendix A states the shares of the registered run as those of draft 0.21
# and names the cells ("In draft 0.21 the real-sky side was nearly the same under the two rules (... in three of
# four cells)")
ok2 &= has("({a}–{b}% against {d}–{e}% in three of four cells)", a=pct["newer"][0], b=pct["newer"][1],
           d=pct["older"][0], e=pct["older"][1])                     # Appendix A: the real-sky side under both rules
# the shares stand to one decimal wherever they are printed; the rounded forms of the earlier text are gone
ok2 &= all(float(e) >= 0.985 for t in TAGS for e in edge[t] if float(e) > 0.5) \
    and "99% or more" not in P1 and "before rounding" not in P1
# what the extension of the noise grid cedes (read A minus read B, means over the two realizations)
ced = {}
for t in TAGS:
    l = one(lambda l: l.startswith(f"[{t}] A minus B, means"), "A minus B")
    m = re.search(r"simple a ([+-][0-9.]+), dN ([+-][0-9.]+); BE a ([+-][0-9.]+), dN ([+-][0-9.]+)", l)
    ced[t] = lo_hi([m.group(1), m.group(3)], 1) + lo_hi([m.group(2), m.group(4)], 0)
ok2 &= ced["older"][0] == ced["newer"][0] and ced["older"][1] == ced["newer"][1]
# retired 2026-12-14 (correction 27): Section 4.2 prints 7–8 units (5–6 under the older rule) on corrected
# velocities: data/corr27_gates.py, G27-5
ok2 &= retired("ceding {c}–{d} log-likelihood units and {a}–{b} of the fitted amplitude in the two-realization means "
               "of the two families ({e}–{f} units and the same {a}–{b} under the older transfer rule of Section "
               "6.1)", a=ced["newer"][0], b=ced["newer"][1], c=ced["newer"][2], d=ced["newer"][3],
               e=ced["older"][2], f=ced["older"][3])
gate("G25-2", ok2)

# ---------------------------------------------------------------------------------------------- G25-3
ok3 = True
pin = {}
for t in TAGS:
    pin[t] = lo_hi([C10[t][k][0] for k in CELL], 2) + lo_hi([C10[t][k][1] for k in CELL], 0)
    ok3 &= all(float(C35[t][k][0]) == 0.0 for k in CELL)
# the older rule's upper end is a tie in the result file; the reader's own print decides it
# 2026-12-14 (correction 27), on data/paper1_figs.txt: this is the suite's one read of the figures' provenance text.
# It needs exactly one line that begins "operative fcomp-pinned table" and that carries the pinned table of the
# older-rule fits on the velocities of 2026-12-02 (simple 101 at 0.10: 0.91).  The provenance of the corrected
# figure run (data/stage4qe_figs/paper1_figs.txt) keeps that line unchanged, because the figure script prints its
# switch-off table first, and gives the corrected table on a separate line that begins "4QE Figure 3b"; so the
# check passes on either file (verified on both on 2026-12-14) and nothing here changes when data/paper1_figs.txt
# is replaced by the corrected provenance.  It would fail if a later figure run printed the corrected table on the
# line of that name.
figl = [l for l in FIGS.splitlines() if l.startswith("operative fcomp-pinned table")]
assert len(figl) == 1, ("pinned table of the figure script", len(figl))
m = re.search(r"\[simple 101\] 0\.10:([0-9.]+)/", figl[0])
ok3 &= m.group(1) in pin["older"][1]
pin["older"] = (pin["older"][0], [m.group(1)], pin["older"][2], pin["older"][3])
# retired 2026-12-14 (correction 27): Section 6.1 prints 0.77–0.86 at 24–32 units (0.74–0.85 at 21–27) on corrected
# velocities: data/corr27_gates.py, G27-5
ok3 &= retired("it rises to {a}–{b} at {c}–{d} units ({e}–{f} at {g}–{h})", a=pin["newer"][0], b=pin["newer"][1],
               c=pin["newer"][2], d=pin["newer"][3], e=pin["older"][0], f=pin["older"][1], g=pin["older"][2],
               h=pin["older"][3])
ok3 &= has("the range with the companion fraction pinned at 0.10 from {e}–{f} to {a}–{b}", a=pin["newer"][0],
           b=pin["newer"][1],
           e=pin["older"][0], f=pin["older"][1])
ok3 &= "the amplitude is exactly zero in every family and realization under both rules" in P1
ok3 &= "Pinned at 0.35, the amplitude stayed at zero in every cell" in P1
def costs(tag, grid):
    l = one(lambda l: l.startswith(f"[{tag}] kinematics cost of pinning") and f"{grid} noise grid" in l, "costs")
    out = {}
    for k in CELL:
        m = re.search(re.escape(k) + r" ([0-9.]+) / ([0-9.]+) / ([0-9.]+) / ([0-9.]+) / ", l)
        assert float(m.group(3)) == 0.0
        out[k] = (m.group(2), m.group(4))          # at 0.10, at 0.35
    return out
K = {(t, g): costs(t, g) for t in TAGS for g in ("six-node", "five-node")}
cr = lambda t, g, j: lo_hi([K[(t, g)][k][j] for k in CELL], 0)
n10, n35, o10, o35 = cr("newer", "six-node", 0), cr("newer", "six-node", 1), cr("older", "six-node", 0), cr("older", "six-node", 1)
# retired 2026-12-14 (correction 27): Section 6.1 prints 18–23 and 29–37 units (18–28 and 31–45) on corrected
# velocities: data/corr27_gates.py, G27-5
ok3 &= retired("{a}–{b} units at 0.10 and {c}–{d} units at 0.35 on the extended noise grid ({e}–{f} and {g}–{h})",
               a=n10[0], b=n10[1], c=n35[0], d=n35[1], e=o10[0], f=o10[1], g=o35[0], h=o35[1])
ok3 &= has("on which the costs are {e}–{f} and {g}–{h} under the older rule and {a}–{b} and {c}–{d} under the leakage "
           "curve", a=n10[0], b=n10[1], c=n35[0], d=n35[1], e=o10[0], f=o10[1], g=o35[0], h=o35[1])
f10 = cr("older", "five-node", 0)                  # the first range of the earlier drafts' sentence
ok3 &= has("The pin costs \"{a}–{b} units at 0.10 and {g}–{h} units at 0.35\" mixed two noise grids: the first range "
           "matches the five-node grid and the second is that of the extended grid", a=f10[0], b=f10[1],
           g=o35[0], h=o35[1])
ratios = [float(K[("newer", g)][k][j])/float(K[("older", g)][k][j])
          for g in ("six-node", "five-node") for k in CELL for j in (0, 1)]
ok3 &= has("the pin costs stayed within {a} to {b} of their older-rule values", a=f"{min(ratios):.2f}", b=f"{max(ratios):.2f}")
ok3 &= all(0.5 <= r <= 2.0 for r in ratios)
gate("G25-3", ok3, f"(ratios of the pin costs {min(ratios):.3f} to {max(ratios):.3f})")

# ---------------------------------------------------------------------------------------------- G25-4
ok4 = True
env = {t: lo_hi([D[t][k][0] for k in CELL], 2) + lo_hi([D[t][k][1] for k in CELL], 0) for t in TAGS}
# retired 2026-12-14 (correction 27): the three sentences of Section 6.1 on the envelope fit print the corrected
# values (0.62–0.79 at +15 to +29 (0.49–0.80 at +10 to +21); the one cell 0.70 at +28.5; means +22.0 and +20.9):
# data/corr27_gates.py, G27-5.  Their counterparts in Appendix A keep the run's values and stay below.
ok4 &= retired("the same fit reads α = {a}–{b} at Δ lnL = +{c} to +{d} ({e}–{f} at +{g} to +{h})",
               a=env["newer"][0], b=env["newer"][1], c=env["newer"][2], d=env["newer"][3],
               e=env["older"][0], f=env["older"][1], g=env["older"][2], h=env["older"][3])
ok4 &= has("the envelope range from {e}–{f} to {a}–{b}", a=env["newer"][0], b=env["newer"][1],
           e=env["older"][0], f=env["older"][1])
thr = {t: [k for k in CELL if float(D[t][k][0]) >= 0.5 and float(D[t][k][1]) >= 25.0] for t in TAGS}
ok4 &= thr["older"] == [] and thr["newer"] == ["simple 101"]
ok4 &= all(float(D["newer"][k][1]) < 25.0 for k in CELL if k != "simple 101")
ok4 &= retired("one of the four envelope cells (simple family, realization 101) gives {a} at +{b} and so meets both "
               "conditions of the detection threshold", a=rnd(D["newer"]["simple 101"][0], 2),
               b=rnd(D["newer"]["simple 101"][1], 1))
ok4 &= has("one envelope cell reaching {a} at +{b}", a=rnd(D["newer"]["simple 101"][0], 2),
           b=rnd(D["newer"]["simple 101"][1], 1))
ok4 &= "The other three envelope cells stay below +25" in P1
# the envelope fit's own means over the two realizations of a family: both below the threshold's +25
envm = [(Decimal(D["newer"][f"{fam} 31"][1]) + Decimal(D["newer"][f"{fam} 101"][1]))/2 for fam in ("simple", "BE")]
ok4 &= all(x < 25 for x in envm)
ok4 &= retired("the envelope fit's own two-realization means are +{a} and +{b}", a=rnd(str(envm[0]), 1),
               b=rnd(str(envm[1]), 1))
ok4 &= has("the envelope fit's own means are +{a} and +{b}", a=rnd(str(envm[0]), 1), b=rnd(str(envm[1]), 1))
# the lower end of the envelope range: its shift as the result file prints it, and that this bar held
l = one(lambda l: l.startswith("  B3 physical envelope:"), "envelope ends")
m = re.search(r"\(ends move ([+-][0-9.]+), ([+-][0-9.]+)\).* -> PASS$", l)
dlo = min(float(D["newer"][k][0]) for k in CELL) - min(float(D["older"][k][0]) for k in CELL)
ok4 &= m is not None and abs(float(m.group(1)) - dlo) < 1.1e-3 and abs(float(m.group(1))) <= 0.11
ok4 &= has("(its lower end moved by {a}, inside the tolerance)", a=m.group(1).lstrip("+"))
# no cell of the five-node read, of either rule, meets the threshold; the means do not either
ok4 &= not any(float(A[t][k][0]) >= 0.5 and float(A[t][k][1]) >= 25.0 for t in TAGS for k in CELL)
ok4 &= all(float(means[t][j]) < 25.0 for t in TAGS for j in (1, 4))
gate("G25-4", ok4, f"(envelope means over the two realizations: {envm[0]} / {envm[1]})")

# ---------------------------------------------------------------------------------------------- G25-5
ok5 = True
for t in TAGS:                                      # fitted companion fraction and near-parabolic weight
    for T in ("T1", "T5"):
        l = after(t, T)
        ok5 &= all(re.search(re.escape(k) + r" 0\.20 \(P ", l) for k in CELL)
# retired 2026-12-14 (correction 27): the sentence of Section 6.1 on the fitted companion fraction and the fitted
# near-parabolic weight has a new form ("... are common to both rules") and stands on the corrected fits:
# data/corr27_gates.py, G27-5.  The two checks of the result file above it stay.
ok5 &= retired("the fitted companion fraction (0.20 in every cell under both rules), the fitted near-parabolic weight "
               "(0.20 in every cell)")
ok5 &= "classified as ambiguous rather than as a detection" in P1
l = one(lambda l: l.startswith("  A, scan over the centre of the companion prior:"), "spans")
m = re.search(r"simple span ([0-9.]+) -> ([0-9.]+),.*BE span ([0-9.]+) -> ([0-9.]+),", l)
so, sn = max(m.group(1), m.group(3), key=float), max(m.group(2), m.group(4), key=float)
# retired 2026-12-14 (correction 27): on corrected velocities the anchor scan moves the amplitude by at most 0.002
# under either rule, and Section 6.1 says so in one clause: data/corr27_gates.py, G27-5.  Appendix A keeps the
# run's 0.013 and 0.003 (next needle).
ok5 &= retired("it moves by at most {a} as the anchor scans the plausible range, because the likelihood constrains "
               "the effective fraction; under the older rule by at most {b}", a=sn, b=so)
ok5 &= has("it is at most {b} under the older rule and at most {a} under the leakage curve", a=sn, b=so)
wid = {}
for t in TAGS:
    l = after(t, "T3")
    m = re.search(r"simple mean P\(width > 0\) ([0-9.]+); BE mean P\(width > 0\) ([0-9.]+);", l)
    wid[t] = lo_hi([m.group(1), m.group(2)], 2)
    ok5 &= all(re.search(re.escape(k) + r" 0\.1 \(P ", l) for k in CELL)
# retired 2026-12-14 (correction 27): 0.86–0.97 against 0.91–0.96 on corrected velocities: data/corr27_gates.py,
# G27-5
ok5 &= retired("posterior probability of s_q > 0 of {a}–{b}, against {c}–{d} under the older rule; localized at 0.1 "
               "under both", a=wid["newer"][0], b=wid["newer"][1], c=wid["older"][0], d=wid["older"][1])
node = {}
for t in TAGS:                                      # the scale factor on the companions' wobble
    l = one(lambda l: l.startswith(f"[{t}] A scale factor on the companions' wobble"), "scale")
    node[t] = {k: re.search(re.escape(k) + r" ([0-9.]+) \(P ([0-9.]+)\)", l).groups() for k in CELL}
ok5 &= all(node["older"][k][0] == "1" for k in CELL)
ok5 &= [k for k in CELL if node["newer"][k][0] == "0.7"] == ["simple 31", "BE 31"]
ok5 &= all(float(node["newer"][k][1]) > 0.5 for k in ("simple 31", "BE 31"))
# retired 2026-12-14 (correction 27): the two sentences of Section 6.1 on the scale factor of the wobble.  On
# corrected velocities the value 1 leads in all four leakage-curve cells (the lowest value holds 0.20 and 0.06 in
# the two cells where it held 0.55 and 0.57), and under the older rule it leads in three cells, the value 1.4 in
# the fourth: data/corr27_gates.py, G27-5.  The checks of the result file above them stay.
ok5 &= retired("put more than half of that posterior on the lowest value (probabilities {a} and {b})",
               a=rnd(node["newer"]["simple 31"][1], 2), b=rnd(node["newer"]["BE 31"][1], 2))
ok5 &= retired("Under the older rule the value 1 held the largest posterior in all four cells")
ok5 &= "with grid values 0.7, 1 and 1.4" in P1 and \
    {node[t][k][0] for t in TAGS for k in CELL} <= {"0.7", "1", "1.4"}
# the same two quantities in the August measurement (stage 8L-b, its leakage-curve fits): the scale factor on
# its lowest grid value and the companion fraction on the grid's second value, in all four cells
FIT = rd(ROOT, "calcs", "stage7j_marginal.py")
ok5 &= "KW_GRID = (np.array([0.7, 1.0, 1.4])" in FIT and "FCOMP_GRID = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70])" in FIT
map8 = re.findall(r"MAP cell: alpha=[0-9.]+, wr=[0-9.]+, fcomp=([0-9.]+), fpm=[0-9.]+, kw=([0-9.]+), sq=", A8)
ok5 &= len(map8) == 4 and all(m == ("0.1", "0.7") for m in map8)
ok5 &= A8.count("P(kw)=[1.0, 0.0, 0.0]") == 4 and A8.count("P(fcomp)=[0.0, 1.0, 0.0, 0.0, 0.0, 0.0]") == 4
ok5 &= "in the August measurement the leakage-curve fits put that posterior on 0.7 in all four cells (probability 1.0 " \
       "at the printed precision)" in P1
ok5 &= "its leakage-curve fits also preferred a companion fraction of 0.10 where the present fits prefer 0.20" in P1
# the registration's two numbers of its classification condition, as the paper quotes them
ok5 &= "the mean margin over Newton stays at or below +12.5 in both families (half the detection threshold of +25)" in PREN
ok5 &= all(float(means["newer"][j]) <= 12.5 for j in (1, 4))
ok5 &= "below the +12.5 that the registration had set as half the detection threshold" in P1 \
    and "stay at or below +12.5, half the detection threshold" in P1
ok5 &= "0.25 in amplitude. This is called the *deferral rule*" in PREN and "differ by more than 0.25" in P1 \
    and all(x <= Decimal("0.25") for x in sc["newer"])
ok5 &= "four of them are wider than the sentences they stand for" in PREN \
    and "Four of those statements are looser than the sentences they stand for" in P1 \
    and "Four of the seven statements of condition 5 are looser than the sentences they stand for" in P1
# advanced 2026-12-14 (correction 27): Appendix A now says "was registered" for "is computed" (the draft line of
# 0.22 reports that the test was stopped by its own stopping rule); the registration's words do not change
ok5 &= "which computes under both rules" in PREN and "The DR4 companion test was registered under both rules" in P1
gate("G25-5", ok5)

# ---------------------------------------------------------------------------------------------- G25-6
TFIT = 2.83
def Lk(P):
    u = np.pi*TFIT/np.asarray(P, float)
    return 3.0*(np.sin(u) - u*np.cos(u))/u**3
Sk = lambda P: np.minimum(1.0, np.asarray(P, float)/17.8)
ok6 = True
ok6 &= has("(0.36 against 0.17 at 3 yr, 0.92 against 0.56 at 10 yr)") \
    and [f"{float(Lk(3)):.2f}", f"{float(Sk(3)):.2f}", f"{float(Lk(10)):.2f}", f"{float(Sk(10)):.2f}"] == ["0.36", "0.17", "0.92", "0.56"]
lo = brentq(lambda p: float(Lk(p)) - float(Sk(p)), 2.1, 3.0)
hi = brentq(lambda p: float(Lk(p)) - float(Sk(p)), 10.0, 17.79)
ok6 &= has("Between {a} and {b} yr the leakage curve passes more of the motion", a=f"{lo:.1f}", b=f"{hi:.1f}")
Pm = np.linspace(lo, hi, 400001)[1:-1]
ok6 &= bool(np.all(Lk(Pm) > Sk(Pm)))
Pl = np.linspace(float(f"{hi:.1f}"), 2000.0, 2000001)
dmax = float(np.max(np.abs(Sk(Pl) - Lk(Pl))))
ok6 &= dmax < 0.025 and f"{dmax:.3f}" == "0.025" and float(f"{hi:.1f}") < hi \
    and has("The two rules agree to within 0.025 above {b} yr", b=f"{hi:.1f}")
ok6 &= abs(2*math.pi*TFIT - 17.8) < 0.02 and "its 17.8 yr equal 2π × 2.83 yr to three digits" in P1
ok6 &= abs(34/12 - TFIT) < 0.005 \
    and "The 2.83 yr are the 34 months of observations behind Gaia EDR3 (Lindegren et al. 2021)" in P1 \
    and "Lindegren, L., et al. 2021, A&A 649, A2" in P1
zero_L = brentq(lambda p: float(Lk(p)), 1.9, 2.1)
# below the lower crossing the SIZE of the leakage curve is what the fit uses (a wobble of random direction)
k_ = 3*17.8/(math.pi*TFIT)                         # |L| <= 3(1+u)/u^3 and S = pi T/(17.8 u)
ub = (k_ + math.sqrt(k_*k_ + 4*k_))/2              # so |L|/S < 1 for u > ub, that is for P < Pb
Pb = math.pi*TFIT/ub
Ps = np.linspace(0.999*Pb, lo, 4000001)
r = np.abs(Lk(Ps))/Sk(Ps)
edges = np.flatnonzero(np.diff((r > 1.0).astype(int)))
assert len(edges) == 2, len(edges)                 # into the window and out of it; the grid ends where the rules cross
f = lambda p: abs(float(Lk(p)))/float(Sk(p)) - 1.0
w0, w1 = (brentq(f, Ps[i], Ps[i + 1], xtol=1e-13) for i in edges)
inw = (Ps > w0) & (Ps < w1)
jm = int(np.argmax(np.where(inw, r, 0.0)))
ok6 &= bool(np.all(np.isfinite(r))) and bool(np.all(r[(Ps < w0) | (Ps > w1)] <= 1.0 + 1e-9)) and 1.0 < r[jm] < 1.01
ok6 &= w0 < zero_L < lo and bool(np.all(Lk(Ps[Ps > zero_L + 1e-6]) > 0))    # between the zero and the crossing the curve is positive
d15, e15 = f"{abs(float(Lk(1.5))):.4f}", f"{float(Sk(1.5)):.4f}"      # the printed example, inside the window
ok6 &= w0 < 1.5 < w1 and 1.0 < float(d15)/float(e15) < 1.01          # the printed pair keeps "less than 1%"
ok6 &= has("Below {a} yr it passes less: it falls to zero at {z} yr and oscillates about zero at shorter periods, where "
           "its absolute value enters the fit. That absolute value stays below the older rule's except between {b} "
           "and {c} yr, where it is larger by less than 1% ({d} against {e} at 1.5 yr)", a=f"{lo:.1f}",
           z=f"{zero_L:.2f}", b=f"{w0:.2f}", c=f"{w1:.2f}", d=d15, e=e15)
ok6 &= "L(u) = 3(sin u − u cos u)/u³ with u = π × 2.83 yr / P" in P1 and "S = min(1, P / 17.8 yr)" in P1
gate("G25-6", ok6, f"(crossings {lo:.3f} and {hi:.3f} yr; zero {zero_L:.3f} yr; size above the older rule only between "
     f"{w0:.3f} and {w1:.3f} yr, by at most {100*(r[jm] - 1):.2f}%; analytic bound below {Pb:.3f} yr; above {hi:.1f} yr the "
     f"rules differ by at most {dmax:.4f})")

# ---------------------------------------------------------------------------------------------- G25-7
# RETIRED as a check on 2026-12-14 (correction 27).  Its seven needles looked up the five full-sample rows of Table
# 4, the Figure 3 caption and conclusion 5 with the values of stage 12A.  All seven sites now print the fits on
# corrected pair velocities under both rules (and the fourth row of Table 4 says "face-value 0.35" for "measured
# 0.35"); none keeps a value of the registered run.  The same seven sites are checked against the outputs of stage
# 4QE by data/corr27_gates.py (G27-4 and G27-5).  The templates stay below for the record; G25-7 prints RETIRED
# and is not counted.
ok7 = True
ok7 &= retired("| full sample, physical Gaia error envelope (f_pm ≤ 1.8; proper-motion ceiling 1.37 with margin, Brandt "
           "2021) | {a}–{b} ({e}–{f}) | +{c} to +{d} (+{g} to +{h}) |", a=env["newer"][0], b=env["newer"][1],
           c=env["newer"][2], d=env["newer"][3], e=env["older"][0], f=env["older"][1], g=env["older"][2],
           h=env["older"][3])
ok7 &= retired("| full sample, five-node noise grid | {a} / {b} ({e} / {f}) | +{c} / +{d} (+{g} / +{h}) |",
           a=nA, b=nB, c=nNs, d=nNb, e=oA, f=oB, g=oNs, h=oNb)
ok7 &= retired("| full sample, extended noise grid (operative) | {a}–{b} ({e}–{f}) | +{c} to +{d} (+{g} to +{h}) |",
           a=rng["newer"][0], b=rng["newer"][1], c=rng["newer"][2], d=rng["newer"][3],
           e=rng["older"][0], f=rng["older"][1], g=rng["older"][2], h=rng["older"][3])
ok7 &= retired("| full sample, companion fraction pinned at the measured 0.35 | 0.00 in every cell (both rules) | +0.0 |")
ok7 &= retired("| full sample, companion fraction pinned at 0.10 | {a}–{b} ({e}–{f}) | +{c} to +{d} (+{g} to +{h}) |",
           a=pin["newer"][0], b=pin["newer"][1], c=pin["newer"][2], d=pin["newer"][3], e=pin["older"][0],
           f=pin["older"][1], g=pin["older"][2], h=pin["older"][3])
ok7 &= retired("under the leakage curve the amplitudes at the three fractions are {a}–{b}, {c}–{d} and zero",
           a=pin["newer"][0], b=pin["newer"][1], c=rng["newer"][0], d=rng["newer"][1])
one1 = lambda v: lo_hi(v, 1)
c5n, c5o, c5p = one1([B["newer"][k][0] for k in CELL]), one1([B["older"][k][0] for k in CELL]), \
    one1([C10["newer"][k][0] for k in CELL])
ok7 &= retired("{a}–{b} at the fitted fraction below it ({c}–{d} under the older transfer rule of Section 6.1), and "
           "{e}–{f} one further grid step down", a=c5n[0], b=c5n[1], c=c5o[0], d=c5o[1], e=c5p[0], f=c5p[1])
print("G25-7: RETIRED 2026-12-14 (correction 27: Table 4, the Figure 3 caption and conclusion 5 print the fits on "
      "corrected velocities; see data/corr27_gates.py G27-4 and G27-5)")

# ---------------------------------------------------------------------------------------------- G25-8
# the registration's forecast, quoted whole: every probability of its sentence stands in Appendix A
m = re.search(r"Rough probabilities, not exclusive of each other: B5 fails ([0-9.]+) \(T7 ([0-9.]+)\); B2 fails "
              r"([0-9.]+); B3 fails ([0-9.]+); B1 fails ([0-9.]+); B4 fails ([0-9.]+); the deferral rule fires or the "
              r"classification changes ([0-9.]+)\. WITHIN: ([0-9.]+)\.", PREN)
assert m is not None, "the forecast sentence of the registration"
b5, t7, b2, b3, b1, b4, dfr, win = m.groups()
ok8 = b2 == b3 and b1 == b4
ok8 &= (f"a result inside the tolerances {win}; condition 5 failing {b5} (through the pin costs changing by more than a "
        f"factor of two in some cell, {t7}); conditions 2 and 3 failing {b2} each; conditions 1 and 4 failing {b1} each; "
        f"the classification changing or being withheld {dfr}.") in P1
# the forecast's largest probability went to a condition that held; the mean shift had the smallest
ok8 &= float(b5) == max(map(float, (b5, b2, b3, b1, b4))) and "5" in held and "1" in failed
ok8 &= (f"had expected a result outside them with probability {1 - Decimal(win)}, chiefly through a condition that then "
        f"held; to a mean shift beyond 0.11 it had given {Decimal(b1).normalize()} (Appendix A).") in P1
# advanced 2026-12-14 (correction 27): the count is twenty-seven; the head of the draft line is 0.22 and the 0.21
# line persists unstarred
ok8 &= "twenty-seven are on record" in P1 and "twenty-five are on record" not in P1 \
    and "twenty-four are on record" not in P1
# advanced 2026-12-25 (correction 30): the head is 0.23; the 0.22 entry persists unstarred
ok8 &= "*Draft 0.23 (" in P1 and "*Draft 0.22 (" not in P1 and "Draft 0.22 (2026-12-14)" in P1
ok8 &= "*Draft 0.21 (" not in P1 and "Draft 0.21 (2026-12-03)" in P1 \
    and "correction 25" in P1 and "PREREG-P1-TRANSFER.md" in P1
# the August measurement of the same difference (stage 8L-b): the two family means as its read printed them
aug =[re.search(r"^SIGN \[" + fam + r"\]: d_alpha = ([+-][0-9.]+) -> WITHIN-SYSTEMATIC", A8, re.M).group(1)
       for fam in ("simple", "BE")]
ok8 &= all(abs(float(a)) <= 0.11 for a in aug)
ok8 &= "The 0.11 is inherited: it is the bar the August stage registered for this same comparison" in PREN
ok8 &= has("(amplitude shifts of {a} and {b})", a=aug[0], b=aug[1])
ok8 &= has("The shift measured then on the full-sample fit, {a} and {b} in the two family means, was inside the "
           "tolerance of 0.11 set for that comparison", a=aug[0], b=aug[1])
ok8 &= has("as shifts of the two family means of {a} and {b}, inside the tolerance of 0.11 set for that comparison",
           a=aug[0], b=aug[1])
# the two ranges of near-parabolic eccentricity: the leakage mode's own (August) and that of stage 12A
ok8 &= "ERF_GRID = np.array([0.95])" in FIT and "LKERF == '0.90'" in FIT \
    and "e_rad = erf+(0.995-erf)*p['u_e']" in FIT and "(0.95–0.995 against 0.9–0.995)" in P1
# the test of July 2026 with the near-parabolic weight frozen (stage 7I)
W7 = rd(HERE, "stage7i_verdict.txt")
m = re.search(r"BW verdict: CLOSED \(max\|D\|=([0-9.]+),", W7)
ok8 &= "W (w_rad frozen 0.21, external Hwang value" in W7 and float(m.group(1)) <= 0.01
ok8 &= "to the value implied by Hwang et al. (0.21) moved the fitted boost by at most 0.01 in a test of July 2026" in P1
ok8 &= "external check moved α by ≤ 0.01 (July 2026; Section 3.3)" in P1
# "roughly a third": the older-rule margins over Newton against the pre-correction ones (superseded ledger row)
l7 = [l for l in LEDGER.splitlines() if l.startswith("bin-7jz-anchored,SUPERSEDED,")]
assert len(l7) == 1, len(l7)
m = re.search(r"at dN = \+([0-9.]+)/\+([0-9.]+) ->", l7[0])
third = [float(means["older"][1])/float(m.group(1)), float(means["older"][4])/float(m.group(2))]
ok8 &= all(0.30 <= x <= 0.40 for x in third)
# retired 2026-12-14 (correction 27): "roughly a third" was the older-rule preference of the run of 2026-12-02 over
# the preference before corrections 22 and 23 (the ratio above, kept as arithmetic of the result file).  On
# corrected velocities the older-rule margins are +4.8 and +6.8, a fifth to three tenths of the 23.8 and 23.2;
# Section 6.1 now says "well below the 23.8 and 23.2 units" and Paper 2 "much smaller than before those
# corrections": data/corr27_gates.py, G27-4
ok8 &= retired("roughly a third of the pre-correction preference, which was measured under the same rule")
ok8 &= retired("roughly a third of its pre-correction size")                                # Paper 2
# the times the paper states against the Gaia DR4 release hour.  The release hour and the run's interval are those
# of the program log; the two commit times are read from the git history where it is at hand.
UTC = datetime.timezone.utc
day = lambda h, mi, s=0: datetime.datetime(2026, 12, 2, h, mi, s, tzinfo=UTC)
ok8 &= "2026-12-02 DR4 RELEASED (documentation online 11:00 UTC)" in LOG
t_rel = day(11, 0)
l12 = [l for l in LOG.splitlines() if l.startswith("2026-12-02 STAGE 12A")]
assert len(l12) == 1, ("the log line of stage 12A", len(l12))
m = re.search(r"5f4d3d3\): run (\d\d):(\d\d):(\d\d) to (\d\d):(\d\d):(\d\d) UTC", l12[0])
t_run0, t_run1 = day(*map(int, m.groups()[:3])), day(*map(int, m.groups()[3:]))
hours = (t_run1 - t_run0).total_seconds()/3600
ok8 &= has("took {a} hours", a=f"{hours:.1f}")
def committed(rev):
    try:
        out = subprocess.run(["git", "-C", ROOT, "log", "-1", "--format=%ct", rev], capture_output=True, text=True,
                             timeout=60)
        return datetime.datetime.fromtimestamp(int(out.stdout.strip()), UTC) if out.returncode == 0 else None
    except Exception:
        return None
t_reg, t_res = committed("5f4d3d3"), committed("c7090bc")
if t_reg is None or t_res is None:
    print("   note: no git history at hand; the two commit times of G25-8 are not checked here")
    tnote = "commit times not checked"
else:
    ok8 &= t_rel < t_reg < t_run0 < t_run1 < t_res                    # release, registration, run, result
    ok8 &= (t_run0 - t_reg).total_seconds() < 60                      # "began within a minute of the commit"
    ok8 &= 6.5 <= (t_reg - t_rel).total_seconds()/3600 <= 7.5         # "about seven hours"
    ok8 &= f"committed to the public repository at {t_reg:%H:%M} UTC that day (commit 5f4d3d3), about seven hours " \
           "after the release" in P1
    ok8 &= f"its result was committed at {t_res:%H:%M} UTC (commit c7090bc)" in P1
    ok8 &= f"commit 5f4d3d3, {t_reg:%H:%M} UTC" in P1
    tnote = (f"registration {t_reg:%H:%M:%S} UTC, {(t_reg - t_rel).total_seconds()/3600:.2f} h after the release; "
             f"result {t_res:%H:%M:%S} UTC")
ok8 &= f"Gaia DR4 was released at {t_rel:%H:%M} UTC on 2026-12-02" in P1 \
    and "The run began within a minute of the commit" in P1
ok8 &= P1.count("about seven hours after the Gaia DR4 release of the same day") == 2      # front note, Section 6.1
# advanced 2026-12-14 (correction 27): the second needle read "... and none has been queried as of this draft".
# That sentence is true of draft 0.21 and survives in the 0.21 entry of the draft line only, where it passed after
# the edit without checking the present text; Appendix A now reads "and queried none until 2026-12-08"
ok8 &= "we had queried no DR4 table" in P1 \
    and "we had queried no DR4 table, and queried none until 2026-12-08 (correction 27, below)" in P1
gate("G25-8", ok8, f"(August shifts {aug[0]} / {aug[1]}; older-rule margin over the pre-correction margin "
     f"{third[0]:.2f} / {third[1]:.2f}; run {hours:.2f} h; {tnote})")

# ---------------------------------------------------------------------------------------------- G25-9
ok9 = True
# the companion paper: Section 7.2 prints the margins over Newton under both rules
# retired 2026-12-14 (correction 27; Paper 2 draft 0.16): Section 7.2 of the companion paper quotes the margins
# on corrected velocities (4.8 and 6.8, 0.0 to 1.8; 10.8 and 10.1, 0.0 to 5.3): data/corr27_gates.py, G27-4 and
# G27-5.  Its Appendix A keeps the amplitudes of the registered run (the needle after the next one).
ok9 &= retired("{a} and {b} log-likelihood units for the two families on the five-node noise grid, and {c} to {d} on "
               "the extended grid. Those values were computed with the older of two rules", P2, a=oNs, b=oNb,
               c=rng["older"][2], d=rng["older"][3])
ok9 &= retired("Under the newer rule, which that paper now adopts (correction 25 in that paper's Appendix A), they are "
               "{a} and {b} units, and {c} to {d}.", P2, a=nNs, b=nNb, c=rng["newer"][2], d=rng["newer"][3])
ok9 &= "about seven hours after the Gaia DR4 release and before any DR4 table was queried" in P2
ok9 &= has("the full-sample amplitudes rose from {e} and {f} to {a} and {b}, outside those tolerances, and the fit "
           "remains classified as ambiguous", P2, a=nA, b=nB, e=oA, f=oB)
# advanced 2026-12-14 (P2 0.15: correction #26, section 8): the head of Paper 2's draft line is 0.15 and the 0.14
# line persists unstarred; Paper 2 carries twenty-six at both sites.  Paper 1 is not edited (draft 0.21 of
# 2026-12-03) and keeps "twenty-five are on record" (G25-8 above); the README needles follow with their own comment.
# advanced 2026-12-14 (correction #27; P1 0.22, P2 0.16): the head of Paper 2's draft line is 0.16 and the 0.15
# line persists unstarred; both papers and the README carry twenty-seven; the README reads "corrections 22 to 27".
# advanced 2026-12-25 (correction 30): the head is 0.17; the 0.16 entry persists unstarred
ok9 &= "*Draft 0.17 (" in P2 and "*Draft 0.16 (" not in P2 and "Draft 0.16 (2026-12-14" in P2
ok9 &= "*Draft 0.15 (" not in P2 and "Draft 0.15 (2026-12-14)" in P2 \
    and "Draft 0.14 (2026-12-03)" in P2 and "Draft 0.13 (2026-12-02)" in P2 and "twenty-four" not in P2.lower()
ok9 &= "Twenty-seven corrections logged during the program" in P2 \
    and "The program logged twenty-seven corrections" in P2
# the README: the count and the range of corrections the archived drafts predate
# advanced 2026-12-14 (correction #26, Paper 2 draft 0.15): the README now reads "corrections 22 to 26" and
# "Twenty-six corrections and counting." (the two needles the paper edit of the same day had left unchanged);
# its other needles below, on correction #25, are not touched.
ok9 &= "corrections 22 to 27" in README and "**Twenty-seven corrections and counting.**" in README \
    and "twenty-four" not in README.lower() and "twenty-six" not in README.lower()
# advanced 2026-12-14 (correction 27): the README's sentence on correction 25 is in the past tense now ("stayed"),
# since correction 27 follows it there; its four amplitudes are those of the registered run and do not change
ok9 &= has("the full-sample amplitude rose from {e} and {f} to {a} and {b}, outside those tolerances; the fit stayed "
           "classified as ambiguous", README, a=nA, b=nB, e=oA, f=oB)
ok9 &= "about seven hours after the Gaia DR4 release; no DR4 table had been queried" in README
ok9 &= "The program's lab notebook logs every retraction and correction, and Paper 1's Appendix A lists those that " \
       "changed the paper's conclusions." in README and "Appendix A logs every" not in README
# the erratum of the frozen record
ok9 &= has("the full-sample amplitudes are {a} / {b} at {c} / {d} log-likelihood units over Newton (older rule: "
           "{e} / {f} at {g} / {h})", ERR, a=nA, b=nB, c=nNs, d=nNb, e=oA, f=oB, g=oNs, h=oNb)
ok9 &= "OUTSIDE the registered tolerances on three of five counts" in ERR and "**E7 (correction #25" in ERR
ok9 &= "commit 5f4d3d3, 18:10 UTC on 2026-12-02, about seven hours after the Gaia DR4 release hour and before any DR4 " \
       "table was queried" in ERR
ok9 &= has("({a} / {b} on the amplitude, inside the 0.11 tolerance, before corrections #22/#23)", ERR,
           a=aug[0], b=aug[1])
# the ledger: four rows under the newer rule, their older-rule partners quoted beside them
ok9 &= has("a_marg = {a} (simple) / {b} (BE) seed-means at dN = +{c}/+{d}", LEDGER, a=nA, b=nB, c=nNs, d=nNb)
ok9 &= has("older rule {e}/{f} at +{g}/+{h}", LEDGER, e=oA, f=oB, g=oNs, h=oNb)
ok9 &= has("a_marg = {a}-{b} at dN = +{c}..+{d} (cells ", LEDGER, a=rng["newer"][0], b=rng["newer"][1],
           c=rng["newer"][2], d=rng["newer"][3])
env1 = {t: lo_hi([D[t][k][1] for k in CELL], 1) for t in TAGS}
ok9 &= has("a_marg = {a}-{b} at dN = +{c}..+{d} ({w}/{x}/{y}/{z} across law x seed); older rule {e}-{f} at +{g}..+{h}",
           LEDGER, a=env["newer"][0], b=env["newer"][1], c=env1["newer"][0], d=env1["newer"][1],
           w=D["newer"][CELL[0]][0], x=D["newer"][CELL[1]][0], y=D["newer"][CELL[2]][0], z=D["newer"][CELL[3]][0],
           e=env["older"][0], f=env["older"][1], g=env1["older"][0], h=env1["older"][1])
pin1 = {t: lo_hi([C10[t][k][1] for k in CELL], 1) for t in TAGS}      # the ledger prints one decimal here
ok9 &= has("pinned at 0.10: a = {a}-{b} at +{c}..+{d} over Newton (older rule {e}-{f} at +{g}..+{h})", LEDGER,
           a=pin["newer"][0], b=pin["newer"][1], c=pin1["newer"][0], d=pin1["newer"][1], e=pin["older"][0],
           f=pin["older"][1], g=pin1["older"][0], h=pin1["older"][1])
c1 = lambda t, g, j: lo_hi([K[(t, g)][k][j] for k in CELL], 1)
ok9 &= has("six-node noise grid {a}-{b} at 0.10 and {c}-{d} at 0.35 (older rule {e}-{f} and {g}-{h})", LEDGER,
           a=c1("newer", "six-node", 0)[0], b=c1("newer", "six-node", 0)[1], c=c1("newer", "six-node", 1)[0],
           d=c1("newer", "six-node", 1)[1], e=c1("older", "six-node", 0)[0], f=c1("older", "six-node", 0)[1],
           g=c1("older", "six-node", 1)[0], h=c1("older", "six-node", 1)[1])
ok9 &= has("pin costs {a}-{b} over both noise grids", LEDGER, a=f"{min(ratios):.2f}", b=f"{max(ratios):.2f}")
ok9 &= has("the simple family's mean shift exceeded the tolerance by {a} and the pin costs stayed within {b}-{c})",
           LEDGER, a=f"{float(sm['simple']) - 0.11:.3f}", b=f"{min(ratios):.2f}", c=f"{max(ratios):.2f}")
# advanced 2026-12-14 (correction 27): the four rows bin-12a-* were CURRENT.  They now hold the values of the
# registered run on the velocities of that day and are CO-QUOTED, each pointing at its successor on corrected
# velocities (bin-c27-operative, -extgrid, -phys, -fcomptrade), which is CURRENT; their older-rule partners
# bin-corr-* / bin-fix-fcomptrade stay CO-QUOTED and point at bin-c27-olderrule, itself CO-QUOTED beside
# bin-c27-operative.  The check follows the ledger as it stands; the texts of the four rows (above) do not change.
LROW = {r["id"]: r for r in csv.DictReader(io.StringIO(LEDGER))}
# advanced 2026-12-25 (correction 30; stage 4QK): all fits at non-zero boost made before 2026-12-17 are withdrawn in the
# ledger. The four rows bin-12a-*, their older-rule partners, bin-c27-olderrule and the four successors on corrected
# velocities are RETRACTED, with no pointer because no corrected fit replaces them; their values and texts stay as printed.
for old_id, new_id in (("bin-corr-operative", "bin-12a-operative"), ("bin-corr-extgrid", "bin-12a-extgrid"),
                       ("bin-corr-phys", "bin-12a-phys"), ("bin-fix-fcomptrade", "bin-12a-fcomptrade")):
    succ = new_id.replace("bin-12a-", "bin-c27-")
    for rid in (old_id, new_id, succ):
        ok9 &= LROW[rid]["status"] == "RETRACTED" and LROW[rid]["superseded_by"] == "" \
            and "correction #30" in LROW[rid]["note"]
    ok9 &= f"replaces {new_id}" in LROW[succ]["note"]
ok9 &= LROW["bin-c27-olderrule"]["status"] == "RETRACTED" and LROW["bin-c27-olderrule"]["superseded_by"] == ""
gate("G25-9", ok9)

print()
if TIES:
    print("ties in the result file's print (both neighbours accepted unless a reader's own print decided):")
    for t in sorted(set(TIES)): print("   " + t)
print(f"needles retired on 2026-12-14 (correction 27; their sites are checked by data/corr27_gates.py): {len(RETIRED)}")
print(f"CORRECTION 25 GATES: {NG - len(fails)}/{NG} PASS" + (f"  FAILED: {fails}" if fails else ""))
sys.exit(1 if fails else 0)
