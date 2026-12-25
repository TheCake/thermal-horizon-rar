# -*- coding: utf-8 -*-
"""Correction 27 gates (2026-12-14): the numbers Paper 1 prints on pair velocities with the turn of the
east/north axes between the two stars removed.

Every number that correction 27 put into papers/paper1_wide_binaries.md (draft 0.22) is read here from the
output of stage 4QE that carries it (through data/corr27_src.py), brought into the paper's rounding, and the
sentence that prints it is looked up: in the paper, in the README, in the companion paper where it quotes the
number, in erratum E9 of PAPER.md and in the ledger rows bin-c27-*.  No number of the recomputation is typed in
this file.  This is a check of the transcription and of the rounding, not a second measurement: the second
measurement is data/stage4qe_second.txt, whose agreement with the first is itself looked up (G27-1 to G27-3).

Where a sentence is looked up.  BODY is the paper without its draft line and without Appendix A, the two places
that keep the earlier values on record; a needle on a present value is looked up in BODY unless the check says
"draft line" or "Appendix A".

Rounding.  A value that ends in a 5 at the place where the paper rounds is a tie the output cannot decide; both
neighbours are accepted and the last lines of the output name the ties.

The STRATIFIED fits (Section 6.3, Table 3 columns 2 and 3, the clean-strata rows of Table 4, the limit itself)
are read from data/stage4qe_reads_c20.txt, column "2.0, corrected".  While that output does not exist, the
checks G27-S0 to G27-S4 FAIL with the message "waiting for data/stage4qe_reads_c20.txt"; nothing else waits.

Checks (each names what a failure vetoes):
  G27-0   the outputs this suite reads exist                                      -> everything below
  G27-1   the ratio of medians (with and without the radial-velocity term, the perpendicular component), its
          interval, the agreement of the second derivation     -> abstract, Sections 1, 6.4, 9.2, README, E9, ledger
  G27-2   the perpendicular census: counts, membership, probability               -> abstract, Sections 1, 8,
                                                                                     Figure 5, README, E9, ledger
  G27-3   Table 3, fourth column, and the noise factors beside it                 -> Section 6.3, E9, ledger
  G27-4   the full-sample five-node read under both rules: means, cells, margins, the withheld class, the
          difference between the rules         -> abstract, Section 6.1, Table 4, conclusion 5, Appendix A,
                                                  README, Paper 2, E9, ledger
  G27-5   the other full-sample reads under both rules: extended noise grid, edge shares, pinned companion
          fraction and its costs, physical envelope, anchor scan, width, wobble scale
                                               -> Sections 4.1, 4.2, 6.1, 9.4, Table 4, Figure 3, conclusions 1 and
                                                  5, Paper 2, ledger
  G27-6   the model side of the median (the second item of the correction) and the excess over it
                                               -> abstract, Sections 1, 6.4, conclusion 6, E9, ledger
  G27-7   the removed term (size, presence, the pairs with a radial velocity) and the second derivation's
          per-pair agreement                   -> draft line, Sections 2, 9.2, E9, ledger
  G27-8   no value of draft 0.21 that the correction replaced survives outside the draft line, Appendix A and
          the paragraph of correction 25, unless the same sentence gives its replacement (constant ALLOW_BESIDE;
          such sites are named in the line of evidence)                             -> the whole paper
  G27-9   the count of corrections is the same word in the three files that carry it; the draft heads
  G27-10  the abstract has at most 250 words
  G27-11  no sentence outside the draft line has more than 70 words
  G27-12  the six figures under papers/figs (PNG and PDF) equal the files of the corrected figure run, FIGDIR
  G27-S0  data/stage4qe_reads_c20.txt exists
  G27-S1  the clean-strata limit: amplitude, exclusion, the value at the converted rate
                                               -> abstract, Sections 1, 6.3, 10.1, Table 4, conclusion 5, draft
                                                  line, README, Paper 2, E9
  G27-S2  the other stratified numbers: Table 3 columns 2 and 3, the ladder, the envelope, the companion
          accounting, the noise posteriors, the weakest stratum    -> Sections 4.1, 6.3, Table 4
  G27-S3  the ledger rows bin-c27-strata and bin-c27-stratacomp
  G27-S4  no value of the earlier strata tables (column "1.4142, corrected") that the rerun replaced survives
          outside the draft line and Appendix A, unless the same sentence gives its replacement

Usage: py -X utf8 data/corr27_gates.py [path to the paper]   (default: papers/paper1_wide_binaries.md)
"""
import csv, hashlib, io, itertools, os, re, sys
from decimal import Decimal, ROUND_HALF_DOWN, ROUND_HALF_UP

# The directory of the corrected figure run.  ONE LINE TO CHANGE: it becomes "data/stage4qe_figs_c20" when the
# figures are drawn again on the strata tables of data/stage4qe_reads_c20.txt.  G27-12 names the directory it used.
FIGDIR = "data/stage4qe_figs_c20"
FIGSTEMS = ("fig1_vgamma", "fig2_dosecurve", "fig3_priorfamily", "fig4_census", "fig5_medians", "fig6_phantom")
CORRECTION = 27
# G27-8 and G27-S4.  A replaced value may stand outside the draft line, Appendix A and the paragraph of correction
# 25 only in a sentence that also gives its replacement (a statement of the change itself, "from X to Y"); the
# check names every such site in its line of evidence.  On 2026-12-14 there is one: line 99, Section 4.2, "lowered
# the share at the grid top from 98.6–99.7% to 76.9–87.2%".  Set this to False for the strict reading, under which
# such a sentence fails as well.
ALLOW_BESIDE = True

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import corr27_src as S  # noqa: E402

rd = lambda *p: io.open(os.path.join(*p), encoding="utf-8").read()
P1 = (rd(sys.argv[1]) if len(sys.argv) > 1 else rd(ROOT, "papers", "paper1_wide_binaries.md")).replace("\r\n", "\n")
P2 = rd(ROOT, "papers", "paper2_rar_coefficients.md").replace("\r\n", "\n")
README = re.sub(r"\s+", " ", rd(ROOT, "README.md"))         # wrapped
_ERR = re.sub(r"\n> ?", " ", rd(ROOT, "PAPER.md").replace("\r\n", "\n"))   # the errata block is a wrapped block quote
_i9 = _ERR.find(f"**E9 (correction #{CORRECTION}")
E9 = re.split(r"\*\*E1\d \(", _ERR[_i9:].split("\n", 1)[0])[0] if _i9 >= 0 else ""
LROW = {r["id"]: r for r in csv.DictReader(io.StringIO(rd(ROOT, "LEDGER.csv")))}

# ------------------------------------------------------------------------------------------ parts of the paper
PL = P1.split("\n")
_a0 = next(i for i, l in enumerate(PL) if l.startswith("## Appendix A"))
_a1 = next(i for i, l in enumerate(PL) if l.startswith("## Appendix B"))
_dr = [i for i, l in enumerate(PL) if l.startswith("*Draft ")]
_p25 = [i for i, l in enumerate(PL) if "The numbers of this paragraph are those of that run" in l]
assert len(_dr) == 1 and len(_p25) <= 1, ("draft line / paragraph of correction 25", len(_dr), len(_p25))
DRAFT, APPA = PL[_dr[0]], "\n".join(PL[_a0:_a1])
BODY = "\n".join(l for i, l in enumerate(PL) if i != _dr[0] and not _a0 <= i < _a1)
ZONE = set(_dr) | set(_p25) | set(range(_a0, _a1))          # where the values of draft 0.21 may stand (G27-8)
# advanced 2026-12-25 (correction 30): the abstract of draft 0.22, whose numbers are looked up below, stands in
# an appendix at the end; G27-10 counts the words of both abstracts
ABSTRACT = P1.split("## Appendix: abstract of version 0.22 (superseded; kept for the record)\n")[1].strip()
ABSTRACT_NOW = P1.split("## Abstract\n")[1].split("## 1.")[0].strip()
P2DRAFT = next(l for l in P2.split("\n") if l.startswith("*Draft "))
P2BODY = "\n".join(l for l in P2.split("\n") if not l.startswith("*Draft "))
_pred = re.sub(r"\s+", " ", rd(ROOT, "PREDICTIONS.md"))     # wrapped; the annotation of 2026-12-14 only
_ip = _pred.find("**4QE annotation (2026-12-14;")
TEXT = {"paper": BODY, "draft line": DRAFT, "Appendix A": APPA, "abstract": ABSTRACT, "README": README, "E9": E9,
        "Paper 2": P2BODY, "Paper 2 draft line": P2DRAFT, "PREDICTIONS": _pred[_ip:] if _ip >= 0 else "",
        "REPRO": re.sub(r"\s+", " ", rd(ROOT, "REPRO.md"))}


def table_row(prefix, text=None):
    """The one table line of the paper that begins with this cell."""
    c = [l for l in (BODY if text is None else text).split("\n") if l.startswith(prefix)]
    assert len(c) == 1, (prefix, len(c))
    return c[0]


def ledger(rid):
    r = LROW.get(rid)
    return "" if r is None else f"{r['quantity']} | {r['value']} | {r['note']}"


# --------------------------------------------------------------------------------------------- the gate itself
fails, npass, results = [], 0, []
def gate(name, cond, msg=""):
    global npass
    print(f"{name}: {'PASS' if cond else 'FAIL'} {msg}")
    results.append((name, bool(cond)))
    if cond: npass += 1
    else: fails.append(name)


def rnd(s, d):
    """Admissible roundings of the printed decimal string s to d decimals (two of them at a tie)."""
    q = Decimal(1).scaleb(-d)
    x = Decimal(str(s).replace("+", ""))
    return sorted({str(x.quantize(q, rounding=ROUND_HALF_UP)), str(x.quantize(q, rounding=ROUND_HALF_DOWN))})


def lo_hi(vals, d):
    v = sorted(vals, key=float)
    return rnd(v[0], d), rnd(v[-1], d)


TIES, MISS = [], []
def has(where, template, **kw):
    """True if the text named by `where` holds the template with one admissible rounding of every value."""
    keys = list(kw)
    forms = [v if isinstance(v, list) else [str(v)] for v in kw.values()]
    for k, f in zip(keys, forms):
        if len(f) > 1: TIES.append(f"{k}: {' or '.join(f)}")
    text = ledger(where[7:]) if where.startswith("ledger ") else TEXT[where]
    found = any(template.format(**dict(zip(keys, c))) in text for c in itertools.product(*forms))
    if not found:
        MISS.append(where)
        print(f"   missing [{where}]:", template.format(**{k: "|".join(f) for k, f in zip(keys, forms)})[:250])
    return found


sgn = lambda s: str(s).replace("-", "−")                      # the paper's minus sign
th = lambda n: f"{int(n):,}"                                  # 14071 -> 14,071
W = S.word


def ev(ok, text):
    """One line of evidence: what was read, and where the first miss was."""
    return f"({text})" if ok else f"({text}; first miss in: {MISS[-1] if MISS else 'a count or an identity'})"


# ============================================================================================== G27-0
need = [f"data/{n}" for n in S.OUTPUTS] + ["data/stage4qb_rotation.txt", "data/stage4qd_edr3_refit_a2c.txt",
                                           "LEDGER.csv", "PAPER.md", "README.md",
                                           "papers/paper2_rar_coefficients.md"]
absent = [n for n in need if not os.path.isfile(os.path.join(ROOT, n))]
gate("G27-0", not absent and bool(E9) and all(f"bin-c27-{x}" in LROW for x in ("anchor", "census", "operative")),
     f"({len(need) - len(absent)} of {len(need)} files on disk" + (f"; missing: {', '.join(absent)}" if absent else "")
     + f"; erratum E9 {'found' if E9 else 'NOT FOUND'}; ledger rows bin-c27-*: "
     f"{sum(k.startswith('bin-c27-') for k in LROW)})")
if absent:
    print(f"\nCORRECTION 27 GATES: stopped, {len(absent)} file(s) missing")
    sys.exit(1)

MF, SC, QB = S.text(S.F_MF), S.text(S.F_SC), rd(HERE, "stage4qb_rotation.txt")
GP = S.text(S.F_GP)
GL = [l.strip() for l in GP.splitlines()]
TAGS = ("older", "newer")
CELL = S.CELL


def one(pred, what, lines=GL):
    c = [l for l in lines if pred(l)]
    assert len(c) == 1, (what, len(c))
    return c[0]


def after(tag, t):
    i = [k for k, l in enumerate(GL) if l.startswith(f"[{tag}] {t} ")]
    assert len(i) == 1, (tag, t, len(i))
    return GL[i[0] + 1]


# ============================================================================================== G27-1
r_all = S.mf("P81", "ratio with the radial-velocity term (on record, stage 4QB)")
r_fig = S.mf("P84", "Figure 6, anchor ratio of the figure script")
r_raw = S.mf("P68", "ratio 6-30 over 0.2-2 kAU without the radial-velocity term (stage 4Q)")
r_perp = S.mf("P69", "perpendicular component, ratio 6-30 over 0.2-2 kAU (stage 4Q)")
m = re.search(r"\[([0-9.]+), ([0-9.]+)\] -> \[([0-9.]+), ([0-9.]+)\]", r_fig["note"])
ci_old, ci = m.groups()[:2], m.groups()[2:]
m = re.search(r"([0-9.]+)-([0-9.]+) -> ([0-9.]+)-([0-9.]+)", r_perp["note"])
pci_old, pci = m.groups()[:2], m.groups()[2:]
R, R_OLD = rnd(r_all["cor"], 3), r_all["printed"]
RAW, RAW_OLD, PERP, PERP_OLD = rnd(r_raw["cor"], 3), r_raw["printed"], r_perp["cor"], r_perp["printed"]
ok = True
# the second derivation gives the same ratio and the same interval with the figure's draw
m2 = re.search(r"^\[on \] \(2\) P67 ratio of medians.* = ([0-9.]+)\n.*\n\[on \]\s+the figure's draw \(default_rng\(11\), "
               r"2000 draws\): 68% \[([0-9.]+), ([0-9.]+)\]", SC, re.M)
ok &= m2 is not None and m2.group(1) == r_all["cor"] == r_fig["cor"] and m2.groups()[1:] == ci
ok &= has("paper", "is {r} (68% interval {a}–{b}) with both geometric terms of Section 9.2 removed, and {w} with the "
          "radial-velocity term left in", r=R, a=ci[0], b=ci[1], w=RAW)
ok &= has("paper", "is larger ({p}, 68% interval {a}–{b})", p=PERP, a=pci[0], b=pci[1])
ok &= has("abstract", "a model-light median ratio of {r} against", r=R)
ok &= has("paper", "(a ratio of {r} against a modeled", r=R)
ok &= has("paper", "against the observed {w}.", w=RAW)                                     # Section 9.2
ok &= has("paper", "moves the anchor to {r}.", r=R)
ok &= has("draft line", "The ratio of medians falls from {o} to {r}.", o=R_OLD, r=R)
ok &= has("README", "({r}, 68% interval {a}–{b})", r=R, a=ci[0], b=ci[1])
ok &= has("README", "the median ratio falls from {o} to {r}", o=R_OLD, r=R)
ok &= has("E9", "the ratio of medians is {w} without the radial-velocity term (was {wo}) and {r} ({a}–{b}) with it "
          "(was {o},", w=RAW, wo=RAW_OLD, r=R, a=ci[0], b=ci[1], o=R_OLD)
ok &= has("E9", "the perpendicular component gives {p} ({a}–{b}; was {po})", p=PERP, a=pci[0], b=pci[1], po=PERP_OLD)
r_2c = S.mf("P68", "the same, stage 2C (seed 3)")
ci2c = re.search(r"-> ([0-9.]+)-([0-9.]+)$", r_2c["note"]).groups()
ok &= r_2c["cor"] in RAW
ok &= has("PREDICTIONS", "the boost is {w} (68% interval {a}–{b}) without the radial-velocity term and {r} ({c}–{d}) "
          "with it, where the row gives {wo} and {o}", w=r_2c["cor"], a=ci2c[0], b=ci2c[1], r=R, c=ci[0], d=ci[1],
          wo=RAW_OLD, o=R_OLD)
ok &= has("REPRO", "The value the paper quotes is now {r}", r=R)
ok &= has("ledger bin-c27-anchor", "{r} (68% interval {a}-{b} with 2000 resamples", r=r_all["cor"], a=ci[0], b=ci[1])
ok &= has("ledger bin-c27-raw", "{w} (", w=r_raw["cor"])
ok &= has("ledger bin-c27-perp", "{p} ({a}-{b}); was {po} (", p=PERP, a=pci[0], b=pci[1], po=PERP_OLD)
gate("G27-1", ok, ev(ok, f"ratio {R_OLD} -> {R[0]} [{ci[0]}, {ci[1]}]; without the radial-velocity term {RAW[0]}; "
                         f"perpendicular {PERP} [{pci[0]}, {pci[1]}]; second derivation {m2.group(1) if m2 else '?'}"))

# ============================================================================================== G27-2
band = S.mf("P73", "band pairs [1.414, 1.67)")
over = S.mf("P73", "overshoot pairs [1.67, 2.2)")
beyond = S.mf("P73", "pairs beyond 2.2")
allb, allo = S.mf("P76", "band pairs at all separations"), S.mf("P76", "overshoot pairs at all separations")
PB, PB_OLD = S.dash(S.cor(S.F_GP, "P75p")), S.dash(S.row(S.F_GP, "P75p")["printed"])
EXP = S.dash(re.search(r"band ([0-9.]+-[0-9.]+) and overshoot", S.cor(S.F_GP, "P75")).group(1))
EXPO = S.dash(re.search(r"overshoot ([0-9.]+-[0-9.]+) expected", S.cor(S.F_GP, "P75")).group(1))
mem = {k: int(re.search(rf"^\s*{k}: (\d+)$", MF, re.M).group(1))
       for k in ("stay in the band", "leave the band", "enter the band")}
NB, NB_OLD, NO = int(band["cor"]), int(band["off"]), int(over["cor"])
ok = True
ok &= beyond["cor"] == "0" and mem["stay in the band"] + mem["enter the band"] == NB \
    and mem["stay in the band"] + mem["leave the band"] == NB_OLD
ok &= S.to_dash(S.ex("P75, P91", "probability of that many or more at the stored expectations 4.16 and 4.33")["cor"]) == PB
# the second derivation counts the same pairs
m2 = re.search(r"^\[on \] \(3\) P73 census .*: band \[1\.414, 1\.67\) = (\d+), overshoot \[1\.67, 2\.2\) = (\d+), "
               r"beyond 2\.2 = (\d+);", SC, re.M)
ok &= m2 is not None and tuple(map(int, m2.groups())) == (NB, NO, 0) \
    and "same pairs in the band and in the overshoot region as from the loader's arrays: True" in SC
ok &= has("abstract", "({n} against {e} expected, P = {p})", n=NB, e=EXP, p=PB)
ok &= has("paper", "({n} pairs against {e} expected, P = {p})", n=W(NB), e=EXP, p=PB)
ok &= has("paper", "With both geometric terms of Section 9.2 removed, {n} pairs of the column occupy", n=W(NB))
ok &= has("paper", "expects {e} band pairs against the {n} observed", e=EXP, n=W(NB))
ok &= has("paper", "and {e} overshoot pairs against the {n} observed", e=EXPO, n=W(NO))
ok &= has("paper", "the data hold {a} band and {b} overshoot pairs", a=allb["cor"], b=allo["cor"])
ok &= has("paper", "{a} of the {n} band pairs were members before it", a=W(mem["stay in the band"]), n=W(NB))
ok &= has("paper", "{a} are new, and {b} earlier members", a=W(mem["enter the band"]), b=W(mem["leave the band"]))
ok &= has("paper", "The perpendicular column holds {n} pairs", n=W(NB))                    # conclusion 6
ok &= has("paper", "against the observed ({a}, {b})", a=NB, b=NO)                           # Figure 5
ok &= has("draft line", "holds {n} band pairs where it held {o}", n=W(NB), o=W(NB_OLD))
ok &= has("draft line", "its probability against the fitted model is {p} where it was {q}", p=PB, q=PB_OLD)
ok &= has("README", "the census of fast perpendicular pairs from {o} to {n} with a third of its members changed",
          o=W(NB_OLD), n=W(NB))
ok &= has("E9", "holds {n} band pairs under either velocity convention", n=W(NB))
ok &= has("E9", "from {q} ({o} or more) to {p} ({n} or more)", q=PB_OLD, o=W(NB_OLD), p=PB, n=W(NB))
# the formal-noise reference of Section 8: on the velocities of the paper, and with the radial-velocity term left in
fn = re.search(r"Newtonian edge expects ([0-9.]+) in the band, probability of (\d+) or more ([0-9.e-]+); boosted edge "
               r"expects ([0-9.]+) and ([0-9.]+) beyond, probability of (\d+) or fewer ([0-9.]+), of (\d+) or more "
               r"beyond ([0-9.]+)", MF)
leak_raw = S.mf("P74", "probability of that count or more (stage 4J's own print, unrounded expectation)")
P_OWN, P_RAW = S.sci(f"{float(fn.group(3)):.0e}"), S.sci(f"{float(leak_raw['cor']):.0e}")
ok &= fn is not None and int(fn.group(2)) == int(fn.group(6)) == NB and int(fn.group(8)) == NO
ok &= has("paper", "the Poisson probability of {n} or more at that expectation is {p}.", n=W(NB), p=P_OWN)
ok &= has("paper", "expects {a} in the band and {b} beyond it, which puts the observed {n} at P = {c} and the observed "
          "{m} at P = {d}", a=rnd(fn.group(4), 1), b=rnd(fn.group(5), 1), n=W(NB), c=fn.group(7), m=W(NO),
          d=fn.group(9))
ok &= has("paper", "the formal-noise leakage probability is {p} on the velocities of this paper and {q} with the term "
          "left in", p=P_OWN, q=P_RAW)
ok &= has("E9", "leakage probability goes from {o} to {q}", o=S.sci(leak_raw["printed"]),
          q=S.sci(f"{float(leak_raw['cor']):.1e}"))
ok &= has("PREDICTIONS", "The census holds {n} pairs in the band", n=NB)
ok &= has("PREDICTIONS", "{a} pairs leave, all of them at 20–50 kAU, and {b} enter", a=mem["leave the band"],
          b=mem["enter the band"])
ok &= has("PREDICTIONS", "the probability of the observed count or more is {p}, where it was {q}", p=PB, q=PB_OLD)
ok &= has("ledger bin-c27-census", "band [1.414, 1.67): {n} pairs (was {o};", n=NB, o=NB_OLD)
ok &= has("ledger bin-c27-census", "P(>= {n}) = {p} (was P(>= {o}) = {q})", n=NB, o=NB_OLD,
          p=S.cor(S.F_GP, "P75p"), q=S.row(S.F_GP, "P75p")["printed"])
ok &= has("ledger bin-c27-census", "all separations {a} and {b}", a=allb["cor"], b=allo["cor"])
ok &= has("ledger bin-c27-ceilingpairs", "data/ceiling_pairs_rot.csv: {n} rows",
          n=S.mf("P78", "rows of the released list")["cor"])
gate("G27-2", ok, ev(ok, f"band {NB_OLD} -> {NB}, overshoot {NO}, beyond {beyond['cor']}; stay/leave/enter "
                         f"{mem['stay in the band']}/{mem['leave the band']}/{mem['enter the band']}; all separations "
                         f"{allb['cor']} and {allo['cor']}; P {PB_OLD} -> {PB} at {EXP} expected"))

# ============================================================================================== G27-3
QT = "Table 3 column 4, quartile {} (ratio of medians 6-50 over 0.2-2 kAU)"
b4 = [S.mf("P49", QT.format(q)) for q in (1, 2, 3, 4)]
B3 = [rnd(b["cor"], 3) for b in b4]
fw, fn = S.mf("P50", "worst over cleanest quartile, wide medians"), S.mf("P50", "worst over cleanest quartile, narrow medians")
dd = S.mf("P50", "D = B(Q4) - B(Q1 to Q3)")
pd0 = S.mf("P50", "bootstrap probability of D <= 0 (seed 71, 2000)")
ball = S.mf("P50", "ratio 6-50 over 0.2-2 kAU, all quartiles (stage 9E)")
ok = True
# the second derivation prints the same column
sec4 = re.findall(r"^\[on \]\s+Q([1-4]): wide arm 6-50 kAU ([0-9.]+) ", SC, re.M)
ok &= [v for _, v in sec4] == [b["cor"] for b in b4]
T3 = [table_row(p) for p in ("| Q1 (cleanest) |", "| Q2 |", "| Q3 |", "| Q4 (worst) |")]
ok &= all(any(l.rstrip().endswith(f"| {x} |") for x in b) for l, b in zip(T3, B3))
ok &= has("paper", "by a factor {a} against {b} from Q1 to Q4", a=fw["cor"], b=fn["cor"])
ok &= has("paper", "The value B(Q1) = {b} is therefore", b=B3[0])
ok &= has("paper", "D = +{d}, is not significant, with a bootstrap probability of {p} that it is zero or",
          d=rnd(dd["cor"], 3), p=rnd(pd0["cor"], 2))
ok &= has("Appendix A", "Table 3, fourth column: {a}, {b}, {c} and {d} to {e}, {f}, {g} and {h}",
          a=b4[0]["printed"], b=b4[1]["printed"], c=b4[2]["printed"], d=b4[3]["printed"],
          e=B3[0], f=B3[1], g=B3[2], h=B3[3])
ok &= has("E9", "B(Q1) goes from {o} to {n} and B(all) from {ao} to {an}", o=rnd(b4[0]["off"], 2),
          n=rnd(b4[0]["cor"], 2), ao=ball["off"], an=ball["cor"])
ok &= has("ledger bin-c27-mlquality", "B(Q1..Q4) = {a} / {b} / {c} / {d} (was {e} / {f} / {g} / {h})",
          a=b4[0]["cor"], b=b4[1]["cor"], c=b4[2]["cor"], d=b4[3]["cor"],
          e=b4[0]["off"], f=b4[1]["off"], g=b4[2]["off"], h=b4[3]["off"])
gate("G27-3", ok, ev(ok, f"column {', '.join(b['off'] for b in b4)} -> {', '.join(b['cor'] for b in b4)}; noise "
                         f"factors {fw['cor']} against {fn['cor']}; D {dd['cor']}, P(D <= 0) {pd0['cor']}; second "
                         f"derivation {', '.join(v for _, v in sec4)}"))

# ============================================================================================== G27-4
A = {t: S.cells(t, "A five-node read") for t in TAGS}
B = {t: S.cells(t, "B extended noise grid") for t in TAGS}
C10 = {t: S.cells(t, "C pinned at 0.10") for t in TAGS}
C35 = {t: S.cells(t, "C pinned at 0.35") for t in TAGS}
D = {t: S.cells(t, "D physical envelope") for t in TAGS}
means = {}
for t in TAGS:
    l = one(lambda l: l.startswith(f"[{t}] A means over the two realizations"), "means")
    means[t] = re.search(r"simple a = ([0-9.]+), dN = ([+-][0-9.]+), P\(sq>0\) = ([0-9.]+); "
                         r"BE a = ([0-9.]+), dN = ([+-][0-9.]+), P\(sq>0\) = ([0-9.]+); deferral rule (\w+); "
                         r"class (.*)$", l).groups()
# the readers' own two-decimal print of the means (the form the paper takes)
_io, _in = GP.index("THE READERS' OWN TEXT ON THE CORRECTED OLDER-RULE CUBES"), \
    GP.index("the four scripts' own text under the newer rule")
def own(text):
    out = []
    for fam in ("simple", "BE"):
        m = re.search(r"^\s*" + fam + r" seed-mean @ LANDED-CONV: a_marg=([0-9.]+) dN=\+([0-9.]+) ", text, re.M)
        out += [m.group(1), m.group(2)]
    return out
ownm = {"older": own(GP[_io:_in]), "newer": own(GP[_in:])}
# the readers' own print per cell (amplitude to two decimals, margin to one): it decides a tie of the unrounded line
def own_cells(pattern):
    out = {}
    for t, block in (("older", GP[_io:_in]), ("newer", GP[_in:])):
        out[t] = {k: re.search(r"\[" + re.escape(k) + r"\] " + pattern, block).groups() for k in CELL}
    return out
OWN_A = own_cells(r"LANDED-CONV: a_marg=([0-9.]+) dN=\+([0-9.]+)")
OWN_B = own_cells(r"GE0\(lineage-BREAK\) \S+ vs shipped \S+ PASS \| EXT: a_marg=([0-9.]+) dN=\+([0-9.]+)")
OWN_C = own_cells(r"0\.10:([0-9.]+)/\+([0-9.]+)")
OWN_D = own_cells(r"PHYS: a_marg=([0-9.]+) dN=\+([0-9.]+)")
UNDECIDED = []
def decided(adm, own_print, d):
    """The reader's own print where it has d decimals and is an admissible rounding; else every admissible one."""
    if len(own_print.split(".")[1]) != d:
        return adm
    if own_print not in adm:
        UNDECIDED.append((adm, own_print))
        return adm
    return [own_print]
def ends(X, OWN, t, j, d):
    """Smallest and largest of the four cells of a read (j = 0 amplitude, 1 margin) at d decimals."""
    ks = sorted(CELL, key=lambda k: float(X[t][k][j]))
    return tuple(decided(rnd(X[t][k][j], d), OWN[t][k][j], d) for k in (ks[0], ks[-1]))
ok = True
for t in TAGS:      # the readers' print is one of the admissible roundings of the unrounded line
    ms = means[t]
    ok &= ownm[t][0] in rnd(ms[0], 2) and ownm[t][1] in rnd(ms[1], 1) \
        and ownm[t][2] in rnd(ms[3], 2) and ownm[t][3] in rnd(ms[4], 1)
nA, nNs, nB, nNb = ownm["newer"]
oA, oNs, oB, oNb = ownm["older"]
ok &= means["newer"][6] == "silent" and means["newer"][7] == "AMBIGUOUS-CARRIED" \
    and means["older"][6] == "FIRES" and means["older"][7].startswith("NOT GIVEN")
c = lambda t, k: decided(rnd(A[t][k][0], 2), OWN_A[t][k][0], 2)
n = lambda t, k: decided(rnd(A[t][k][1], 1), OWN_A[t][k][1], 1)
# the values of the run of 2026-12-02 that the sentences of the change quote: row P95 of the output
m95 = re.search(r"amplitudes ([0-9.]+) and ([0-9.]+) to ([0-9.]+) and ([0-9.]+) \(margins \+([0-9.]+) and \+([0-9.]+) to "
                r"\+([0-9.]+) and \+([0-9.]+)\)", S.row(S.F_GP, "P95")["printed"])
o12A, o12B, n12A, n12B, o12Ns, o12Nb, n12Ns, n12Nb = m95.groups()
ok &= has("paper", "the fitted boost amplitude is α = {a} (simple family) and {b} (occupation family), at {c} and {d} "
          "log-likelihood units over Newton", a=nA, b=nB, c=nNs, d=nNb)
ok &= has("paper", "the four cells individually give {a} and {b} at +{c} and +{d} (simple) and {e} and {f} at +{g} and "
          "+{h} (occupation)",
          a=c("newer", CELL[0]), b=c("newer", CELL[1]), c=n("newer", CELL[0]), d=n("newer", CELL[1]),
          e=c("newer", CELL[2]), f=c("newer", CELL[3]), g=n("newer", CELL[2]), h=n("newer", CELL[3]))
ok &= has("paper", "Under the older rule the amplitudes are α = {a} and {b} at {c} and {d} units, individually {e} and "
          "{f} at +{g} and +{h} (simple) and {i} and {j} at +{k} and +{l} (occupation)", a=oA, b=oB, c=oNs, d=oNb,
          e=c("older", CELL[0]), f=c("older", CELL[1]), g=n("older", CELL[0]), h=n("older", CELL[1]),
          i=c("older", CELL[2]), j=c("older", CELL[3]), k=n("older", CELL[2]), l=n("older", CELL[3]))
ok &= has("abstract", "The full-sample amplitude (means {a}, {b}; older rule {e}, {f})", a=nA, b=nB, e=oA, f=oB)
ok &= has("paper", "On the five-node noise grid the full-sample means are {a} and {b} under the leakage curve, which is "
          "the paper's baseline, and {e} and {f} under the older rule.", a=nA, b=nB, e=oA, f=oB)
ok &= has("paper", "which stand at +{c} and +{d}", c=nNs, d=nNb)
ok &= has("paper", "| full sample, five-node noise grid | {a} / {b} ({e} / {f}) | +{c} / +{d} (+{g} / +{h}) |",
          a=nA, b=nB, c=nNs, d=nNb, e=oA, f=oB, g=oNs, h=oNb)
ok &= has("paper", "The older-rule fit misses the amplitude condition in the simple family (mean {a}) and the "
          "likelihood condition in both (margins of +{c} and +{d})", a=oA, c=oNs, d=oNb)
# the class that the older-rule fit no longer receives: the two realizations of the occupation family
sc = {t: [abs(Decimal(A[t][f"{fam} 31"][0]) - Decimal(A[t][f"{fam} 101"][0])) for fam in ("simple", "BE")]
      for t in TAGS}
sc2 = {t: [rnd(str(x), 2) for x in sc[t]] for t in TAGS}
ok &= sc["older"][1] > Decimal("0.25") >= sc["older"][0] and all(x <= Decimal("0.25") for x in sc["newer"])
ok &= one(lambda l: l.startswith("EXTENSION RULE FIRES (BE):"), "deferral").count(f"= {sc2['older'][1][0]} > 0.25") == 1
ok &= has("paper", "The two realizations of the occupation family differ there by {x}, more than the 0.25 at which the "
          "classification rule withholds a class", x=sc2["older"][1])
ok &= has("paper", "the two realizations of the occupation family differ by {x} ({a} and {b}), more than the 0.25",
          x=sc2["older"][1], a=c("older", "BE 31"), b=c("older", "BE 101"))        # conclusion 5
ok &= has("paper", "The scatter between the two realizations of a family is {a} and {b} under the older rule and {c} "
          "and {d} under the leakage curve.", a=sc2["older"][0], b=sc2["older"][1], c=sc2["newer"][0], d=sc2["newer"][1])
# the difference between the two rules on corrected velocities (a description, not a registered run)
sm = {fam: re.search(r"d_alpha = ([+-][0-9.]+)",
                     one(lambda l: l.startswith(f"A mean over the two realizations, {fam}:"), "shift")).group(1)
      for fam in ("simple", "BE")}
sh = {k: re.search(r": A ([+-][0-9.]+)/", one(lambda l: l.startswith(f"{k}: A "), "cell shift")).group(1) for k in CELL}
ok &= all(abs(float(sm[f]) - (float(means["newer"][j]) - float(means["older"][j]))) < 1.1e-3
          for f, j in (("simple", 0), ("BE", 3)))
ok &= all(abs(float(sh[k]) - (float(A["newer"][k][0]) - float(A["older"][k][0]))) < 1.1e-3 for k in CELL)
ok &= all(float(sm[f]) > 0.11 for f in sm)
ok &= has("paper", "the family means by {a} (simple) and {b} (occupation), both beyond 0.11, and the four cells of the "
          "five-node grid by {c}, {d}, {e} and {f}", a=sm["simple"], b=sm["BE"], c=sgn(sh[CELL[0]]),
          d=sgn(sh[CELL[1]]), e=sgn(sh[CELL[2]]), f=sgn(sh[CELL[3]]))
ok &= has("paper", "The two rules differ there by {a} and {b}, where the comparison registered on 2026-12-02 had set a "
          "tolerance of 0.11", a=sm["simple"].lstrip("+"), b=sm["BE"].lstrip("+"))      # conclusion 5
ok &= has("Appendix A", "Full-sample amplitudes: {e} and {f} under the older rule and {a} and {b} under the leakage "
          "curve (margins over Newton of +{g} and +{h} against +{c} and +{d}), so the two rules differ by {x} and {y}, "
          "both beyond 0.11", a=nA, b=nB, c=nNs, d=nNb, e=oA, f=oB, g=oNs, h=oNb, x=sm["simple"].lstrip("+"),
          y=sm["BE"].lstrip("+"))
# "well below" the preference before corrections 22 and 23 (superseded ledger row), where draft 0.21 had a third
l7 = LROW["bin-7jz-anchored"]
m7 = re.search(r"at dN = \+([0-9.]+)/\+([0-9.]+) ->", l7["value"])
ratio = [float(means["older"][1])/float(m7.group(1)), float(means["older"][4])/float(m7.group(2))]
ok &= l7["status"] == "SUPERSEDED" and all(x < 0.30 for x in ratio)
ok &= has("paper", "Its preference is well below the {a} and {b} units measured before corrections 22 and 23 under the "
          "same rule", a=m7.group(1), b=m7.group(2))
ok &= has("Paper 2", "is itself much smaller than before those corrections")
ok &= has("draft line", "The full-sample amplitudes move from {p} and {q} to {a} and {b} under the leakage curve, still "
          "classified as ambiguous, and from {r} and {s} to {e} and {f} under the older rule", p=n12A, q=n12B, a=nA,
          b=nB, r=o12A, s=o12B, e=oA, f=oB)
ok &= has("README", "the full-sample amplitudes move from {p} and {q} to {a} and {b} ({e} and {f} under the older rule "
          "of correction 25", p=n12A, q=n12B, a=nA, b=nB, e=oA, f=oB)
ok &= has("Paper 2", "{g} and {h} log-likelihood units for the two families on the five-node noise grid", g=oNs, h=oNb)
ok &= has("Paper 2", "Under the newer rule, which that paper now adopts (correction 25 in that paper's Appendix A), "
          "they are {c} and {d} units", c=nNs, d=nNb)
ok &= has("Paper 2", "the amplitudes are {e} and {f} under the older rule, where the fit no longer receives a "
          "classification, and {a} and {b} under the newer, where it stays ambiguous", a=nA, b=nB, e=oA, f=oB)
ok &= has("Paper 2 draft line", "now reads {g} and {h} log-likelihood units under the older of its two "
          "companion-motion rules and {c} and {d} under the newer", c=nNs, d=nNb, g=oNs, h=oNb)
ok &= has("E9", "from {p} / {q} at {pn} / {qn} to {a} / {b} at {c} / {d} under the leakage curve", p=n12A, q=n12B,
          pn=n12Ns, qn=n12Nb, a=nA, b=nB, c=nNs, d=nNb)
ok &= has("E9", "from {r} / {s} at {rn} / {sn} to {e} / {f} at {g} / {h} under the older rule", r=o12A, s=o12B,
          rn=o12Ns, sn=o12Nb, e=oA, f=oB, g=oNs, h=oNb)
ok &= has("ledger bin-c27-operative", "a_marg = {a} (simple) / {b} (BE) seed-means at dN = +{c}/+{d}", a=nA, b=nB,
          c=nNs, d=nNb)
ok &= has("ledger bin-c27-olderrule", "a_marg = {e} (simple) / {f} (BE) seed-means at dN = +{g}/+{h}", e=oA, f=oB,
          g=oNs, h=oNb)
gate("G27-4", ok, ev(ok, f"leakage curve {nA} / {nB} at +{nNs} / +{nNb}; older rule {oA} / {oB} at +{oNs} / +{oNb}; "
                         f"scatter between the realizations older {sc['older'][0]} / {sc['older'][1]}, newer "
                         f"{sc['newer'][0]} / {sc['newer'][1]}; the rules differ by {sm['simple']} / {sm['BE']}; "
                         f"older-rule margin over the pre-correction one {ratio[0]:.2f} / {ratio[1]:.2f}"))

# ============================================================================================== G27-5
ok = True
rng = {t: ends(B, OWN_B, t, 0, 2) + ends(B, OWN_B, t, 1, 1) for t in TAGS}
pin = {t: ends(C10, OWN_C, t, 0, 2) + ends(C10, OWN_C, t, 1, 0) for t in TAGS}
env = {t: ends(D, OWN_D, t, 0, 2) + ends(D, OWN_D, t, 1, 0) for t in TAGS}
# --- extended noise grid
ok &= has("paper", "the sensitivity band α = {a}–{b} at Δ lnL = +{c} to +{d} ({e}–{f} at +{g} to +{h})",
          a=rng["newer"][0], b=rng["newer"][1], c=rng["newer"][2], d=rng["newer"][3],
          e=rng["older"][0], f=rng["older"][1], g=rng["older"][2], h=rng["older"][3])
zero = {t: [k for k in CELL if float(B[t][k][0]) == 0.0] for t in TAGS}
ok &= zero["newer"] == ["simple 31"] and zero["older"] == ["simple 31", "BE 31"]
ok &= has("paper", "one realization of the simple family sits exactly at zero under both rules, and under the older rule "
          "one realization of the occupation family does as well")
ok &= has("paper", "The top of the amplitude range is now lower under the leakage curve ({b} against {f})",
          b=rng["newer"][1], f=rng["older"][1])
ok &= has("paper", "the top of the margin range is now higher (+{d} against +{h})", d=rng["newer"][3], h=rng["older"][3])
ok &= has("paper", "| full sample, extended noise grid (operative) | {a}–{b} ({e}–{f}) | +{c} to +{d} (+{g} to +{h}) |",
          a=rng["newer"][0], b=rng["newer"][1], c=rng["newer"][2], d=rng["newer"][3],
          e=rng["older"][0], f=rng["older"][1], g=rng["older"][2], h=rng["older"][3])
ok &= has("Paper 2", "on the five-node noise grid, and {g} to {h} on the extended grid. Those values were computed with "
          "the older of two rules", g=rng["older"][2], h=rng["older"][3])
ok &= has("Paper 2", "units, and {c} to {d}. All of these values are those of the companion paper's recomputation on "
          "corrected pair velocities (its correction 27).", c=rng["newer"][2], d=rng["newer"][3])
# --- the share of the posterior on the top node of the noise grid
l = one(lambda l: l.startswith("B, P(fpm=3.0):"), "edge shares")
edge = {t: {} for t in TAGS}
for k in CELL:
    m = re.search(re.escape(k) + r" ([0-9.]+) -> ([0-9.]+)", l)
    edge["older"][k], edge["newer"][k] = m.group(1), m.group(2)
pc = lambda e, d: rnd(str(Decimal(e)*100), d)
hi = {t: sorted((e for e in edge[t].values() if float(e) > 0.5), key=float) for t in TAGS}
lo = {t: sorted((e for e in edge[t].values() if float(e) <= 0.5), key=float) for t in TAGS}
ok &= len(hi["newer"]) == 3 and len(hi["older"]) == 2
ok &= [k for k in CELL if float(edge["older"][k]) > 0.5] == ["simple 31", "BE 31"]       # realization 31 of both
nlo, nhi, n4 = pc(hi["newer"][0], 1), pc(hi["newer"][-1], 1), pc(lo["newer"][0], 0)
oh, ol = [pc(e, 1) for e in hi["older"]], [pc(e, 0) for e in lo["older"]]
os31, ob31, os101, ob101 = pc(edge["older"]["simple 31"], 1), pc(edge["older"]["BE 31"], 1), \
    pc(edge["older"]["simple 101"], 0), pc(edge["older"]["BE 101"], 0)
ok &= has("paper", "the real sky places {a}% and {b}% in two of the four model realizations and {c}% and {d}% in the "
          "other two", a=oh[0], b=oh[1], c=ol[0], d=ol[1])                                 # Section 4.1
ok &= has("paper", "the real sky places {a}–{b}% at the edge in three of the four model realizations and {c}% in the "
          "fourth.", a=nlo, b=nhi, c=n4)
ok &= has("paper", "The real sky places {a}% and {b}% there in the two reads of the first of those realizations",
          a=os31, b=ob31)                                                                  # Section 4.2
ok &= has("paper", "and {a}% and {b}% in the two reads of the second", a=os101, b=ob101)
ok &= has("paper", "nder the leakage curve the real sky places {a}–{b}% there in three of four reads and {c}% in the "
          "fourth", a=nlo, b=nhi, c=n4)
ok &= has("paper", "The real sky puts {a}% and {b}% there in two of four reads", a=oh[0], b=oh[1])     # Section 9.4
ok &= has("paper", "nder the leakage curve the real sky puts {a}–{b}% there in three of four reads and {c}% in the "
          "fourth", a=nlo, b=nhi, c=n4)
ok &= has("paper", "in three of four model realizations under the leakage curve ({a}–{b}%) and in two of four under the "
          "older transfer rule of Section 6.1 ({c}% and {d}%; {e}% and {f}% in the other two)", a=nlo, b=nhi, c=oh[0],
          d=oh[1], e=ol[0], f=ol[1])                                                       # conclusion 1
ok &= has("paper", "where the real sky places {a}% and {b}%, and 31% in the other, where the real sky places {c}% and "
          "{d}%", a=oh[0], b=oh[1], c=ol[0], d=ol[1])                                      # Section 6.1
ok &= has("draft line", "The top noise node holds {a}–{b}% of the posterior in three of four cells under the leakage "
          "curve", a=nlo, b=nhi)
ok &= has("Appendix A", "Share of the posterior on the top noise node: {c}% and {d}% in two of four cells and {e}% and "
          "{f}% in the other two under the older rule; {a}–{b}% in three of four cells and {g}% in the fourth under the "
          "leakage curve", a=nlo, b=nhi, c=oh[0], d=oh[1], e=ol[0], f=ol[1], g=n4)
# --- what the extension of the noise grid cedes
ced = {}
for t in TAGS:
    l = one(lambda l: l.startswith(f"[{t}] A minus B, means"), "A minus B")
    m = re.search(r"simple a ([+-][0-9.]+), dN ([+-][0-9.]+); BE a ([+-][0-9.]+), dN ([+-][0-9.]+)", l)
    ced[t] = lo_hi([m.group(1), m.group(3)], 1) + lo_hi([m.group(2), m.group(4)], 0)
ok &= ced["older"][0] == ced["newer"][0] and ced["older"][1] == ced["newer"][1]
ok &= has("paper", "ceding {c}–{d} log-likelihood units and {a}–{b} of the fitted amplitude in the two-realization means "
          "of the two families ({e}–{f} units and the same {a}–{b} under the older rule)", a=ced["newer"][0],
          b=ced["newer"][1], c=ced["newer"][2], d=ced["newer"][3], e=ced["older"][2], f=ced["older"][3])
# --- pinned companion fraction and what the pins cost
ok &= all(float(C35[t][k][0]) == 0.0 for t in TAGS for k in CELL)
ok &= has("paper", "the amplitude is exactly zero in every family and realization under both rules")
ok &= has("paper", "it rises to {a}–{b} at {c}–{d} units ({e}–{f} at {g}–{h})", a=pin["newer"][0], b=pin["newer"][1],
          c=pin["newer"][2], d=pin["newer"][3], e=pin["older"][0], f=pin["older"][1], g=pin["older"][2],
          h=pin["older"][3])
def costs(tag, grid):
    l = one(lambda l: l.startswith(f"[{tag}] kinematics cost of pinning") and f"{grid} noise grid" in l, "costs")
    out = {}
    for k in CELL:
        m = re.search(re.escape(k) + r" ([0-9.]+) / ([0-9.]+) / ([0-9.]+) / ([0-9.]+) / ", l)
        assert float(m.group(3)) == 0.0
        out[k] = (m.group(2), m.group(4))          # at 0.10, at 0.35
    return out
K = {t: costs(t, "six-node") for t in TAGS}
cr = lambda t, j, d=0: lo_hi([K[t][k][j] for k in CELL], d)
n10, n35, o10, o35 = cr("newer", 0), cr("newer", 1), cr("older", 0), cr("older", 1)
ok &= has("paper", "{a}–{b} units at 0.10 and {c}–{d} units at 0.35 on the extended noise grid ({e}–{f} and {g}–{h})",
          a=n10[0], b=n10[1], c=n35[0], d=n35[1], e=o10[0], f=o10[1], g=o35[0], h=o35[1])
ratios = [float(K["newer"][k][j])/float(K["older"][k][j]) for k in CELL for j in (0, 1)]
ok &= has("Appendix A", "Pin costs on the extended grid: {e}–{f} and {g}–{h} under the older rule and {a}–{b} and "
          "{c}–{d} under the leakage curve, the latter within {x} to {y} of the former", a=n10[0], b=n10[1], c=n35[0],
          d=n35[1], e=o10[0], f=o10[1], g=o35[0], h=o35[1], x=f"{min(ratios):.2f}", y=f"{max(ratios):.2f}")
ok &= has("paper", "| full sample, companion fraction pinned at the face-value 0.35 | 0.00 in every cell (both rules) | "
          "+0.0 |")
ok &= has("paper", "| full sample, companion fraction pinned at 0.10 | {a}–{b} ({e}–{f}) | +{c} to +{d} (+{g} to +{h}) |",
          a=pin["newer"][0], b=pin["newer"][1], c=pin["newer"][2], d=pin["newer"][3], e=pin["older"][0],
          f=pin["older"][1], g=pin["older"][2], h=pin["older"][3])
ok &= has("paper", "where the amplitudes at the three fractions are {e}–{f}, {g}–{h} and zero; under the leakage curve "
          "they are {a}–{b}, {c}–{d} and zero", a=pin["newer"][0], b=pin["newer"][1], c=rng["newer"][0],
          d=rng["newer"][1], e=pin["older"][0], f=pin["older"][1], g=rng["older"][0], h=rng["older"][1])   # Figure 3
one1 = lambda v: lo_hi(v, 1)
c5n, c5o = one1([B["newer"][k][0] for k in CELL]), one1([B["older"][k][0] for k in CELL])
p5n, p5o = one1([C10["newer"][k][0] for k in CELL]), one1([C10["older"][k][0] for k in CELL])
ok &= has("paper", "{a}–{b} at the fitted fraction below it ({c}–{d} under the older transfer rule of Section 6.1), and "
          "{e}–{f} one further grid step down ({g}–{h} under the older rule)", a=c5n[0], b=c5n[1], c=c5o[0], d=c5o[1],
          e=p5n[0], f=p5n[1], g=p5o[0], h=p5o[1])                                          # conclusion 5
ok &= has("abstract", "zero at the face-value photometric rate, {e}–{f} one grid step below the fitted fraction",
          e=p5n[0], f=p5n[1])
ok &= has("paper", "reading exactly zero at the face-value photometric rate and {e}–{f} one grid step below the fitted "
          "fraction", e=p5n[0], f=p5n[1])                                                  # Section 1
ok &= has("README", "at the face-value photometric companion rate, {e}–{f} of the galactic value one", e=p5n[0],
          f=p5n[1])
# --- physical envelope
ok &= has("paper", "the same fit reads α = {a}–{b} at Δ lnL = +{c} to +{d} ({e}–{f} at +{g} to +{h})",
          a=env["newer"][0], b=env["newer"][1], c=env["newer"][2], d=env["newer"][3],
          e=env["older"][0], f=env["older"][1], g=env["older"][2], h=env["older"][3])
thr = {t: [k for k in CELL if float(D[t][k][0]) >= 0.5 and float(D[t][k][1]) >= 25.0] for t in TAGS}
ok &= thr["older"] == [] and thr["newer"] == ["simple 101"]
near = max((float(D["newer"][k][1]), k) for k in CELL if k != "simple 101")
ok &= near[0] < 25.0
ok &= has("paper", "one of the four envelope cells (simple family, realization 101) gives {a} at +{b} and so meets both "
          "conditions of the detection threshold", a=rnd(D["newer"]["simple 101"][0], 2),
          b=rnd(D["newer"]["simple 101"][1], 1))
ok &= has("paper", "The other three envelope cells stay below +25, the nearest at +{a}", a=rnd(D["newer"][near[1]][1], 1))
envm = [(Decimal(D["newer"][f"{fam} 31"][1]) + Decimal(D["newer"][f"{fam} 101"][1]))/2 for fam in ("simple", "BE")]
ok &= all(x < 25 for x in envm)
ok &= has("paper", "the envelope fit's own two-realization means are +{a} and +{b}", a=rnd(str(envm[0]), 1),
          b=rnd(str(envm[1]), 1))
ok &= has("paper", "| full sample, physical Gaia error envelope (f_pm ≤ 1.8; proper-motion ceiling 1.37 with margin, "
          "Brandt 2021) | {a}–{b} ({e}–{f}) | +{c} to +{d} (+{g} to +{h}) |", a=env["newer"][0], b=env["newer"][1],
          c=env["newer"][2], d=env["newer"][3], e=env["older"][0], f=env["older"][1], g=env["older"][2],
          h=env["older"][3])
# --- quantities that are common to both rules, the width, the wobble scale, the anchor scan
for t in TAGS:
    for T in ("T1", "T5"):
        ok &= all(re.search(re.escape(k) + r" 0\.20 \(P ", after(t, T)) for k in CELL)
ok &= has("paper", "The fitted companion fraction (0.20 in every cell), the fitted near-parabolic weight (0.20 in every "
          "cell), and the zero at the face-value companion rate are common to both rules.")
l = one(lambda l: l.startswith("A, scan over the centre of the companion prior:"), "spans")
m = re.search(r"simple span ([0-9.]+) -> ([0-9.]+),.*BE span ([0-9.]+) -> ([0-9.]+),", l)
so, sn = max(m.group(1), m.group(3), key=float), max(m.group(2), m.group(4), key=float)
ok &= so == sn
ok &= has("paper", "it moves by at most {a} as the anchor scans the plausible range, under either rule, because the "
          "likelihood constrains the effective fraction", a=sn)
ok &= has("Appendix A", "Anchor scan: at most {a} under both rules.", a=sn)
wid = {}
for t in TAGS:
    l = after(t, "T3")
    m = re.search(r"simple mean P\(width > 0\) ([0-9.]+); BE mean P\(width > 0\) ([0-9.]+);", l)
    wid[t] = lo_hi([m.group(1), m.group(2)], 2)
    ok &= all(re.search(re.escape(k) + r" 0\.1 \(P ", l) for k in CELL)
ok &= has("paper", "posterior probability of s_q > 0 of {a}–{b}, against {c}–{d} under the older rule; localized at 0.1 "
          "under both", a=wid["newer"][0], b=wid["newer"][1], c=wid["older"][0], d=wid["older"][1])
node = {}
for t in TAGS:
    l = one(lambda l: l.startswith(f"[{t}] A scale factor on the companions' wobble"), "scale")
    node[t] = {k: re.search(re.escape(k) + r" ([0-9.]+) \(P ([0-9.]+)\)", l).groups() for k in CELL}
ok &= all(node["newer"][k][0] == "1" for k in CELL)
ok &= [k for k in CELL if node["older"][k][0] != "1"] == ["BE 101"] and node["older"]["BE 101"][0] == "1.4"
low = re.search(r"^([0-9.]+) and ([0-9.]+) on 0\.7 \(simple 31, BE 31\)", S.cor(S.F_RD, "P31"))
ok &= has("paper", "Under the leakage curve the value 1 holds the largest posterior in all four cells (probabilities "
          "{a}, {b}, {c} and {d}), and the lowest value holds {e} and {f} in the two realization-31 cells",
          a=rnd(node["newer"][CELL[0]][1], 2), b=rnd(node["newer"][CELL[1]][1], 2),
          c=rnd(node["newer"][CELL[2]][1], 2), d=rnd(node["newer"][CELL[3]][1], 2), e=low.group(1), f=low.group(2))
ok &= has("paper", "Under the older rule the value 1 leads in three cells and the value 1.4, the top of the grid, in the "
          "fourth (occupation family, realization 101, probability {a})", a=rnd(node["older"]["BE 101"][1], 2))
# --- the ledger rows of these reads
c3 = lambda X, t: [X[t][k][0] for k in CELL]
ok &= has("ledger bin-c27-extgrid", "a_marg = {a}-{b} at dN = +{c}..+{d} (cells {w}/{x}/{y}/{z})", a=rng["newer"][0],
          b=rng["newer"][1], c=rng["newer"][2], d=rng["newer"][3], w=c3(B, "newer")[0], x=c3(B, "newer")[1],
          y=c3(B, "newer")[2], z=c3(B, "newer")[3])
ok &= has("ledger bin-c27-extgrid", "P(fpm=3.0) {a}-{b} in 3/4 cells vs {c} in the fourth", a=rnd(hi["newer"][0], 3),
          b=rnd(hi["newer"][-1], 3), c=rnd(lo["newer"][0], 3))
env1 = {t: ends(D, OWN_D, t, 1, 1) for t in TAGS}
ok &= has("ledger bin-c27-phys", "a_marg = {a}-{b} at dN = +{c}..+{d} ({w}/{x}/{y}/{z} across law x seed)",
          a=env["newer"][0], b=env["newer"][1], c=env1["newer"][0], d=env1["newer"][1], w=c3(D, "newer")[0],
          x=c3(D, "newer")[1], y=c3(D, "newer")[2], z=c3(D, "newer")[3])
pin1 = {t: ends(C10, OWN_C, t, 1, 1) for t in TAGS}
c1 = lambda t, j: cr(t, j, 1)
ok &= not UNDECIDED                   # every reader's own print is an admissible rounding of its unrounded line
ok &= has("ledger bin-c27-fcomptrade", "pinned at 0.10: a = {a}-{b} at +{c}..+{d} over Newton", a=pin["newer"][0],
          b=pin["newer"][1], c=pin1["newer"][0], d=pin1["newer"][1])
ok &= has("ledger bin-c27-fcomptrade", "six-node noise grid {a}-{b} at 0.10 and {c}-{d} at 0.35", a=c1("newer", 0)[0],
          b=c1("newer", 0)[1], c=c1("newer", 1)[0], d=c1("newer", 1)[1])
ok &= has("ledger bin-c27-olderrule", "extended noise grid {a}-{b} at +{c}..+{d} with two cells exactly at zero",
          a=rng["older"][0], b=rng["older"][1], c=rng["older"][2], d=rng["older"][3])
ok &= has("ledger bin-c27-olderrule", "physical envelope {a}-{b} at +{c}..+{d}", a=env["older"][0], b=env["older"][1],
          c=env1["older"][0], d=env1["older"][1])
ok &= has("ledger bin-c27-olderrule", "pinned at 0.10: {a}-{b} at +{c}..+{d}", a=pin["older"][0], b=pin["older"][1],
          c=pin1["older"][0], d=pin1["older"][1])
ok &= has("ledger bin-c27-olderrule", "pin costs on the six-node noise grid {a}-{b} at 0.10 and {c}-{d} at 0.35",
          a=c1("older", 0)[0], b=c1("older", 0)[1], c=c1("older", 1)[0], d=c1("older", 1)[1])
gate("G27-5", ok, ev(ok, f"extended grid {rng['newer'][0][0]}–{rng['newer'][1][0]} ({rng['older'][0][0]}–"
                         f"{rng['older'][1][0]}); top node {nlo[0]}–{nhi[0]}% in 3 of 4 (older rule {oh[0][0]}% and "
                         f"{oh[1][0]}% in 2 of 4); pinned at 0.10 {pin['newer'][0][0]}–{pin['newer'][1][0]} "
                         f"({pin['older'][0][0]}–{pin['older'][1][0]}); envelope {env['newer'][0][0]}–"
                         f"{env['newer'][1][0]} ({env['older'][0][0]}–{env['older'][1][0]}); pin costs over their "
                         f"older-rule values {min(ratios):.2f} to {max(ratios):.2f}"))

# ============================================================================================== G27-6
mo = S.ex("P70", "model ratio at the fitted Newtonian cell, reweighted")
ex_face = S.ex("P70, P91", "excess at reweighted face value = data ratio minus reweighted model ratio")
ex_all = S.ex("P70, P91", "excess after the scale-free allowance = data ratio minus (model ratio over scale-free "
              "control), both before the reweighting")
share = S.ex("P70", "share of the gap covered = (reweighted model ratio minus 1) over (data ratio minus 1)")
MODEL = S.to_dash(mo["cor"])
m = re.search(r"before the reweighting ([0-9.]+) to ([0-9.]+) -> ([0-9.]+) to ([0-9.]+)", mo["note"])
MODEL0_OLD, MODEL0 = f"{m.group(1)}–{m.group(2)}", f"{m.group(3)}–{m.group(4)}"
SHARE = S.to_dash(share["cor"])
step = Decimal(mo["cor"].split(" to ")[0]) - Decimal(mo["printed"].split(" to ")[0])
ok = True
ok &= S.ex("P70", "data ratio of medians 6-30 over 0.2-2 kAU")["cor"] == r_all["cor"]
ok &= has("abstract", "a model-light median ratio of {r} against {m} modeled", r=R, m=MODEL)
ok &= has("paper", "(a ratio of {r} against a modeled {m})", r=R, m=MODEL)
ok &= has("paper", "yields {a} before the selection reweighting and {b} after it", a=MODEL0, b=MODEL)
ok &= has("paper", "the absorbers cover {s} of the model-referenced gap", s=SHARE)
ok &= has("paper", "the unabsorbed excess is {a} after that allowance ({b} at reweighted face value)", a=ex_all["cor"],
          b=ex_face["cor"])
ok &= has("paper", "A model-light median excess of {a} (after the model's own scale-free allowance; {b} at face value, "
          "on a ratio of {r})", a=ex_all["cor"], b=ex_face["cor"], r=R)                    # conclusion 6
ok &= has("draft line", "is restated for the present model (a shift of {s})", s=str(step))
ok &= has("E9", "For the present model it is {a} and {b}.", a=MODEL0, b=MODEL)
ok &= has("E9", "over it is {b} at face value and {a} after the scale-free allowance, and the model covers {s} of the "
          "gap", a=ex_all["cor"], b=ex_face["cor"], s=SHARE)
ok &= has("ledger bin-c27-median", "share of the gap covered {s} per cent", s=share["cor"].replace(" to ", "-").rstrip("%"))
gate("G27-6", ok, ev(ok, f"model {mo['printed']} -> {mo['cor']} (shift {step}); excess {ex_face['cor']} at face value, "
                         f"{ex_all['cor']} after the allowance; share covered {share['cor']}"))

# ============================================================================================== G27-7
ok = True
kap = {m.group(1): m.groups()[2:] for m in re.finditer(
    r"^\s*(0\.2-2|2-6|6-20|20-50)\s+(\d+) \| ([0-9.]+) ([0-9.]+) ([0-9.]+) \|", QB, re.M)}
ok &= len(kap) == 4
npair = int(re.search(r"^kept pairs: (\d+)", QB, re.M).group(1))
ok &= npair == int(re.search(r"^kept pairs: (\d+)", MF, re.M).group(1))
rv = [int(x) for x in re.findall(r"^\s*(?:0\.2-2|2-6|6-20|20-50)\s+\d+ \| (\d+) \([0-9.]+\) \| \d+$", QB, re.M)]
ok &= len(rv) == 4
with_rv = Decimal(100*sum(rv))/Decimal(npair)
g3 = re.search(r"6-50\s+kAU \(GATE\) pairs\s+(\d+): before \+([0-9.]+) \(\+([0-9.]+) to \+([0-9.]+)\), after "
               r"(-[0-9.]+) \((-[0-9.]+) to (\+[0-9.]+)\); the 5 largest predicted terms carry ([0-9.]+)", QB)
worst = re.search(r"^\|d speed\| 50/90/99/99\.9/100%: .* / ([0-9.e+-]+); mean", SC, re.M).group(1)
WORST = S.sci(f"{float(worst):.1e}")
turn = re.search(r"turn angle \|chi\| \[arcsec\]: median ([0-9.]+), 90% ([0-9.]+), max (\d+)", SC)
marks = re.findall(r"^\((\d)\) (with|without): (PASS|FAIL)$", SC[SC.index("-- MARKS (fixed before the run)"):], re.M)
ok &= len(marks) == 8 and all(m[2] == "PASS" for m in marks)
ok &= has("draft line", "its median is {a} at 6–20 kAU and {b} at 20–50 kAU", a=rnd(kap["6-20"][0], 3),
          b=rnd(kap["20-50"][0], 3))
ok &= has("draft line", "recomputed on the same {n} pairs", n=th(npair))
ok &= has("draft line", "agrees per pair to {w} of the velocity scale at worst and in every printed digit", w=WORST)
ok &= has("paper", "the term has a median of {a} at 0.2–2 kAU, {b} at 2–6 kAU, {c} at 6–20 kAU and {d} at 20–50 kAU, "
          "and it exceeds {e} and {f} for the upper 2.5% of pairs in the two widest bins", a=kap["0.2-2"][0],
          b=rnd(kap["2-6"][0], 3), c=rnd(kap["6-20"][0], 3), d=rnd(kap["20-50"][0], 3),
          e=rnd(kap["6-20"][2], 2), f=rnd(kap["20-50"][2], 2))
ok &= has("paper", "(regression slope {a}, 68% interval {b}–{c}, over the {n} pairs at 6–50 kAU), and after removal the "
          "slope is {d} ({e} to {f})", a=rnd(g3.group(2), 2), b=rnd(g3.group(3), 2), c=rnd(g3.group(4), 2),
          n=th(g3.group(1)), d=[sgn(x) for x in rnd(g3.group(5), 2)], e=[sgn(x) for x in rnd(g3.group(6), 2)],
          f=["+" + x for x in rnd(g3.group(7), 2)])
ok &= has("paper", "The turn angle has a median of {a} arcseconds and a maximum of {b}", a=rnd(turn.group(1), 1),
          b=th(turn.group(3)))
ok &= has("paper", "which is the case for at least one star in {a}% of the pairs", a=rnd(str(with_rv), 1))
ok &= has("paper", "the {a}% of pairs", a=rnd(str(100 - with_rv), 1))
ok &= has("Appendix A", "Per pair it differs from the first by at most {w} of the velocity scale", w=WORST)
ok &= has("E9", "its median is {a} at 0.2–2 kAU, {c} at 6–20 kAU and {d} at 20–50 kAU", a=kap["0.2-2"][0],
          c=rnd(kap["6-20"][0], 3), d=rnd(kap["20-50"][0], 3))
ok &= has("E9", "the radial-velocity term of the {a}% of pairs without a catalogue radial velocity",
          a=rnd(str(100 - with_rv), 1))
ok &= has("E9", "(agreement per pair to {w} of the velocity scale at worst and in every printed digit)", w=WORST)
ok &= has("E9", "{n} pairs and with each old number first reproduced", n=th(npair))
ok &= has("README", "recomputed on the same {n} pairs", n=th(npair))
ok &= has("ledger bin-c27-turn", "{a} / {b} / {c} at 6-20, {d} / {e} / {f} at 20-50", a=kap["6-20"][0], b=kap["6-20"][1],
          c=kap["6-20"][2], d=kap["20-50"][0], e=kap["20-50"][1], f=kap["20-50"][2])
ok &= has("ledger bin-c27-second", "largest difference {w} of the velocity scale", w=f"{float(worst):.1e}")
ok &= has("ledger bin-c27-second", "{a} of {a} marks fixed before the run PASS", a=len(marks))
gate("G27-7", ok, ev(ok, f"term over the velocity scale, medians {kap['0.2-2'][0]} / {kap['2-6'][0]} / "
                         f"{kap['6-20'][0]} / {kap['20-50'][0]}; slope +{g3.group(2)} before, {g3.group(5)} after; "
                         f"{with_rv:.2f}% of {npair} pairs with a radial velocity; second derivation within {worst}, "
                         f"{len(marks)} marks PASS"))


# ============================================================================================== G27-8
def sentences(text):
    """Sentences of a line of prose (periods inside parentheses and in abbreviations do not end one)."""
    text = re.sub(r"\((?:[^()]*)\)", lambda m: m.group(0).replace(".", "․"), text)
    for a in ("et al.", "e.g.", "i.e.", "cf.", "vs.", "approx."):
        text = text.replace(a, a.replace(".", "․"))
    parts = re.split(r"(?<=[.!?])[*”\"]?\s+(?=[A-Z“\"(*\[]|\d)", text)
    return [p.replace("․", ".") for p in parts if p.strip()]


RANGE = re.compile(r"(?<![\w.])([+-]?\d+(?:\.\d+)?)(?:-| to )([+-]?\d+(?:\.\d+)?)(%?)")
FINE = re.compile(r"(?<![\d.])(?:[1-9]\d*\.\d{3,}|0\.\d{4,})(?!\d)")
def tokens(s):
    """The values of a column that can be told from other numbers of the paper: ranges ('a-b', 'a to b'), ratios
    with three or more decimals, and numbers below one with four or more.  A bare 0.018 or 0.003 is left out: the
    paper holds unrelated numbers of the same digits."""
    out = set()
    for a, b, p in RANGE.findall(s):
        out.add((a, b, p))
    rest = RANGE.sub(" ", s)
    out |= {(x,) for x in FINE.findall(rest)}
    return out


def same(old, new):
    """True if the new token gives the old one when rounded to the old one's digits (1.0157 for 1.016)."""
    if len(old) != len(new) or old[2:] != new[2:]:
        return False
    for a, b in zip(old[:2], new[:2]):
        d = len(a.split(".")[1]) if "." in a else 0
        if Decimal(a.replace("+", "")) not in [Decimal(x) for x in rnd(b, d)]:
            return False
    return True


def forms(tok):
    """How the paper may print a token: 'a–b', 'a to b', with the paper's minus sign."""
    if len(tok) == 1:
        return [tok[0]]
    a, b, p = tok
    return [f"{sgn(a)}–{sgn(b)}{p}", f"{sgn(a)} to {sgn(b)}{p}"]


BESIDE = set()             # old values that stand outside the zone in a sentence that also gives the new one
def survivors(pairs, zone):
    """Old values that stand outside `zone` in a sentence that does not give one of their replacements.
    pairs: (label, old column, new column).  Returns (number of old values looked for, list of findings)."""
    found, looked, seen = [], 0, set()
    for label, old, new in pairs:
        gone = [t for t in tokens(old) if not any(same(t, u) for u in tokens(new))]
        came = tokens(new) - tokens(old)
        newf = [f for t in came for f in forms(t)]
        for t in gone:
            looked += 1
            for f in forms(t):
                pat = re.compile(r"(?<![\d.–−+])" + re.escape(f) + r"(?![\d]|\.\d|–\d)")
                for i, line in enumerate(PL):
                    if i in zone or not pat.search(line):
                        continue
                    for s in sentences(line):
                        if not pat.search(s):
                            continue
                        beside = any(x in s for x in newf)
                        if beside:
                            BESIDE.add(f"'{f}' at line {i + 1}")
                        if not (beside and ALLOW_BESIDE) and (i, f, s) not in seen:
                            seen.add((i, f, s))      # one finding per sentence, whichever row named the value
                            found.append(f"L{i + 1} '{f}' ({label}): ..{s[max(0, s.find(f) - 60):s.find(f) + 60]}..")
    return looked, found


def rows_of(name):
    """(ID, {label: value}) of the rows of an output.  A row that describes Appendix A is left out: the values it
    prints stand in the entry of correction 25, which keeps them."""
    for l in S.text(name).splitlines():
        m = re.match(r"(P\d\d[a-z]?) \| ", l)
        if m and " | printed: " in l and " | Appendix A" not in l:
            yield m.group(1), S.row(name, m.group(1))


STRAT_IDS, C20_ERR = set(), []   # the rows that rest on the strata tables: known once the c20 output names them
def c20_new(pid):
    """The value for the paper of a stratified row, or None if that output cannot give it (G27-S0 to S4 say why)."""
    try:
        return S.c20(pid)
    except S.Waiting:
        return None
    except (KeyError, ValueError, AssertionError) as e:
        C20_ERR.append(f"{pid}: {e}")
        return None
if S.have_c20():
    try:
        STRAT_IDS = {pid for pid, r in rows_of(S.F_C20) if S.C20_LABEL in r}
    except AssertionError as e:
        C20_ERR.append(str(e))
pairs = []
for name in (S.F_MF, S.F_EX):
    pairs += [(f"{r['id']} of data/{name}", r["printed"] + " ; " + r["off"], r["cor"]) for r in S.table(name)
              if r["id"] != "information" and r["cor"] and not r["cor"].startswith(("not ", "no pair"))]
for name in (S.F_RD, S.F_GP):
    for pid, r in rows_of(name):
        new = next((r[k] for k in ("corrected", "corrected (present model)") if k in r), None)
        if new is None or new.startswith("WITHHELD"):
            continue
        if name == S.F_RD and pid in STRAT_IDS:
            new = c20_new(pid) or new              # the stratified rows: the value for the paper
        pairs.append((f"{pid} of data/{name}", r["printed"], new))
# the exclusion of amplitude 0.5 on the clean strata, draft 0.21: the joint drops of stage 4QD, before its correction
j4 = re.findall(r"joint (-[0-9.]+) -> (-[0-9.]+)", "\n".join(
    l for l in rd(HERE, "stage4qd_edr3_refit_a2c.txt").splitlines() if re.match(r"\s*\[(simple|BE) (31|101)\] Q1 ", l)))
old_exc = "-".join(x[0] for x in lo_hi([j[0].lstrip("-") for j in j4], 0))
ok = len(j4) == 4
pairs.append(("joint drops of data/stage4qd_edr3_refit_a2c.txt", old_exc, c20_new("P03") or ""))
looked, found = survivors(pairs, ZONE)
ok &= not found and looked > 60 and not C20_ERR
for e in C20_ERR[:4]:
    print(f"   data/{S.F_C20}: {e[:200]}")
for f in found[:12]:
    print("   " + f[:300])
ok &= len(_p25) == 1
gate("G27-8", ok, f"({looked} replaced values of draft 0.21 looked for outside line {_dr[0] + 1} (draft line), "
     f"line {_p25[0] + 1 if _p25 else 'NOT FOUND'} (the paragraph of correction 25) and lines {_a0 + 1}-{_a1} "
     f"(Appendix A), the earlier exclusion {old_exc.replace('-', '–')} among them; {len(found)} occurrence(s) found "
     f"without their replacement in the same sentence; beside their replacement: "
     f"{', '.join(sorted(BESIDE)) if BESIDE else 'none'})")
BESIDE.clear()

# ============================================================================================== G27-9
word = {"Paper 1, Appendix A": re.search(r"(\S+) are on record", P1),
        "Paper 2, Section 1": re.search(r"(\S+) corrections logged during the program", P2),
        "Paper 2, Appendix A": re.search(r"The program logged (\S+) corrections", P2),
        "Paper 2, draft line": re.search(r"The count of corrections logged by the program becomes (\S+?)\.", P2DRAFT),
        "README": re.search(r"\*\*(\S+) corrections and counting\.\*\*", README)}
got = {k: (m.group(1).lower() if m else None) for k, m in word.items()}
last = max(int(x) for x in re.findall(r"\(correction (\d+)[),]", APPA))
ok = set(got.values()) == {W(CORRECTION)} and last == CORRECTION
ok &= f"corrections 22 to {CORRECTION}" in README and f"correction {CORRECTION}" in README
# advanced 2026-12-25 (correction 30): the heads are 0.23 and 0.17; the 0.22 and 0.16 entries persist unstarred
ok &= DRAFT.startswith("*Draft 0.23 (2026-12-25): correction 30.") and P2DRAFT.startswith("*Draft 0.17 (")
ok &= f" Draft 0.22 (2026-12-14): correction {CORRECTION}." in DRAFT and " Draft 0.16 (2026-12-14" in P2DRAFT
ok &= f"**E9 (correction #{CORRECTION}, 2026-12-14" in _ERR and "See Paper 1 draft ≥ 0.22" in E9
gate("G27-9", ok, "(" + "; ".join(f"{k}: {v}" for k, v in got.items()) + f"; last correction of Appendix A: {last})")

# ============================================================================================== G27-10
nw, nw0 = len(ABSTRACT_NOW.split()), len(ABSTRACT.split())
gate("G27-10", 0 < nw <= 250 and 0 < nw0 <= 250, f"({nw} words; that of draft 0.22 {nw0})")

# ============================================================================================== G27-11
longest, in_refs = (0, 0, ""), False
nsent = 0
for i, ln in enumerate(PL):
    s = ln.strip()
    if s.startswith("## References"): in_refs = True
    if in_refs or not s or i in _dr or s.startswith(("#", "|", "!")):
        continue
    for t in sentences(re.sub(r"^- ", "", s).strip("*")):
        nsent += 1
        longest = max(longest, (len(t.split()), i + 1, t))
gate("G27-11", longest[0] <= 70, f"({nsent} sentences outside the draft line, tables and references, Appendix A and "
     f"captions included; longest {longest[0]} words, line {longest[1]}: '{longest[2][:60]}...')")

# ============================================================================================== G27-12
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
diff, nfile = [], 0
for stem in FIGSTEMS:
    for extn in ("png", "pdf"):
        a, b = os.path.join(ROOT, "papers", "figs", f"{stem}.{extn}"), os.path.join(ROOT, *FIGDIR.split("/"), f"{stem}.{extn}")
        nfile += 1
        if not (os.path.isfile(a) and os.path.isfile(b)):
            diff.append(f"{stem}.{extn} (missing)")
        elif sha(a) != sha(b):
            diff.append(f"{stem}.{extn}")
gate("G27-12", not diff, f"(directory used: {FIGDIR}; {nfile - len(diff)} of {nfile} files of the six figures under "
     f"papers/figs equal in every byte" + (f"; differ: {', '.join(diff)}" if diff else "") + ")")


# ============================================================================== G27-S0 to G27-S4: the stratified fits
def strat(name, fn):
    """A check on the stratified numbers: FAIL with the waiting message while their output does not exist."""
    try:
        ok, msg = fn()
    except S.Waiting:
        gate(name, False, f"({S.WAIT})")
        return
    except (KeyError, ValueError, AssertionError, AttributeError, IndexError, TypeError) as e:
        gate(name, False, f"(a row of data/{S.F_C20} could not be read in the form this check expects: "
             f"{type(e).__name__}: {str(e)[:200]})")
        return
    gate(name, ok, msg)


def s0():
    if not S.have_c20():
        raise S.Waiting(S.WAIT)
    ids = sorted(pid for pid, r in rows_of(S.F_C20) if S.C20_LABEL in r)
    need = ["P02", "P03", "P04", "P22", "P40", "P42", "P44", "P45", "P47", "P48", "P51", "P52", "P53", "P54", "P60",
            "P61", "P62", "P63", "P64"]
    miss = [p for p in need if p not in ids]
    src = f"data/{S.F_C20}" + (f", read from CORR27_C20 = {os.environ['CORR27_C20']} (a test)"
                               if os.environ.get("CORR27_C20") else "")
    return not miss, (f"({src}: {len(ids)} rows with the column '{S.C20_LABEL}'"
                      + (f"; missing: {', '.join(miss)}" if miss else "") + ")")


def s1():
    amp, exc, lad = S.dash(S.c20("P02")), S.dash(S.c20("P03")), S.dash(S.c20("P04"))
    exc_to = S.c20("P03").replace("-", " to ")
    amp_old, exc_old = S.dash(S.row(S.F_C20, "P02")["printed"]), S.dash(S.row(S.F_C20, "P03")["printed"])
    ok = S.c20("P60") == f"{S.c20('P02')}; {S.c20('P03')}" and S.dash(S.c20("P62").split("; ")[1]) == lad
    ok &= has("abstract", "(marginalized α of {a}) and exclude half the galactic calibration by {e} log-likelihood units "
              "over the measured companion prior ({l} at the converted effective rate)", a=amp, e=exc, l=lad)
    ok &= has("paper", "in units of the galactic calibration, by {e} log-likelihood units", e=exc)       # Section 1
    ok &= has("paper", "takes the marginalized clean-strata amplitude to {a} in every family and realization", a=amp)
    ok &= has("paper", "prefer Newton over any amplitude at or above 0.5 by {e} units", e=exc_to)
    ok &= has("paper", "the marginalized amplitude is {a}, and the mild interior preference", a=amp)
    ok &= has("paper", "the corrected pooled exclusion quoted above, {e} units, is the operative form", e=exc)
    t4 = table_row("| clean strata (Q1–Q3), measured prior |")
    ok &= f"| {amp};" in t4 and t4.rstrip().endswith(f"by {exc} |")
    ok &= has("paper", "on the clean strata by {e} log-likelihood units, the marginalized clean-strata amplitude is {a}",
              e=exc, a=amp)
    ok &= has("paper", "exclude half the galactic calibration by {e} log-likelihood units; the model-light statistics",
              e=exc)                                                                        # Section 10.1
    ok &= has("paper", "(marginalized amplitudes of {a}) and exclude boost amplitudes α ≥ 0.5 by {e} log-likelihood "
              "units over the measured companion prior, in every family and realization ({l} at a companion fraction "
              "of 0.10; Section 6.3)", a=amp, e=exc, l=lad)                                 # conclusion 5
    ok &= has("draft line", "the marginalized amplitude is {a} ({ao} before) and α ≥ 0.5 is excluded by {e} units ({eo} "
              "before)", a=amp, ao=amp_old, e=exc, eo=exc_old)
    ok &= has("README", "the upper limit on the cleanest strata stood at that time ({e} units where it was {eo})", e=exc, eo=exc_old)
    ok &= has("Paper 2", "(marginalized α of {a}) and exclude half the galactic calibration by {e} units", a=amp, e=exc)
    ok &= has("Paper 2 draft line", "the clean-strata amplitude {a}, and the exclusion of half the galactic calibration "
              "{e} units", a=amp, e=exc)
    ok &= has("E9", "α is {a} (was {ao}) and α ≥ 0.5 is excluded by {e} log-likelihood units (was {eo})", a=amp,
              ao=amp_old, e=exc, eo=exc_old)
    return ok, ev(ok, f"clean-strata amplitude {amp_old} -> {amp}; exclusion {exc_old} -> {exc}; at a companion "
                      f"fraction of 0.10 {lad}")


def s2():
    ok = True
    a47 = dict(x.split(" ", 1) for x in S.dash(S.c20("P47")).split("; "))             # column 2 of Table 3
    w48 = dict(x.split(" ", 1) for x in S.dash(S.c20("P48")).split("; "))             # column 3
    ok &= S.c20("P40") == S.c20("P47")
    for q, p in (("Q1", "| Q1 (cleanest) |"), ("Q2", "| Q2 |"), ("Q3", "| Q3 |"), ("Q4", "| Q4 (worst) |")):
        ok &= table_row(p).startswith(f"{p} {a47[q]} | {w48[q]} |")
    ok &= has("paper", "({a}, {b}, and {c}), and the worst rises to {d}", a=a47["Q1"], b=a47["Q2"], c=a47["Q3"],
              d=a47["Q4"])
    m42 = re.match(r"(\d+) to (\d+); negative in 8 of 8$", S.c20("P42"))
    ok &= m42 is not None and has("paper", "(by {a} to {b} log-likelihood units)", a=m42.group(1), b=m42.group(2))
    m44 = re.match(r"(\S+) at 0\.10; (\S+) at 0\.20; (\S+) at 0\.35; no companions: amplitude (\S+)$",
                   S.dash(S.c20("P44")))
    ok &= m44 is not None and has("paper", "{a} units at the 0.10 node", a=m44.group(1)) \
        and has("paper", "{b} at 0.20; {c} at 0.35; and with no companions at all the three cleaner quartiles prefer "
                "the full galactic amplitude (marginalized α of {d})", b=m44.group(2), c=m44.group(3), d=m44.group(4))
    m45 = re.match(r"([0-9.]+) \(", S.c20("P45"))
    ok &= m45 is not None and has("paper", "The weakest clean stratum disfavors it by {a} units", a=m45.group(1))
    m51 = re.match(r"amplitudes move by at most ([0-9.]+); exclusion (\S+)$", S.dash(S.c20("P51")))
    ok &= m51 is not None and has("paper", "by at most {a} and keeps the exclusion at {b} units", a=m51.group(1),
                                  b=m51.group(2))
    m52 = re.match(r"Q1 to Q3 best rate (\S+); no companions costs them (\d+) to (\d+); Q4 best rate ([0-9.]+), "
                   r"([0-9.]+) within (\S+); gain (\S+)$", S.dash(S.c20("P52")))
    ok &= m52 is not None and S.dash(S.c20("P54")) == m52.group(1)
    ok &= m52 is not None and has("paper", "place their rates at {a}, and a companion-free model now costs them {b} to "
                                  "{c} log-likelihood units each", a=m52.group(1), b=m52.group(2), c=m52.group(3)) \
        and has("paper", "riding the grid's top value of {a} with {b} within {c} units of it", a=m52.group(4),
                b=m52.group(5), c=m52.group(6)) \
        and has("paper", "improves the profiled fit by {a} units", a=m52.group(7))
    m53 = re.match(r"shared (\S+); independent (\S+); flat (\S+); below 0\.16: (yes|NO) \(largest ([0-9.]+)\)$",
                   S.dash(S.c20("P53")))
    ok &= m53 is not None and has("paper", "({a} at a shared rate, {b} under independent rates with the measured prior, "
                                  "{c} under a flat prior)", a=m53.group(1), b=m53.group(2), c=m53.group(3)) \
        and has("paper", "(largest value {a})", a=m53.group(5))
    m22 = re.match(r"(\S+); cleanest quartile (\S+)$", S.dash(S.c20("P22")))
    ok &= m22 is not None and has("paper", "E[f_pm] = {a} under the corrected selection model", a=m22.group(1)) \
        and has("paper", "the cleanest quartile among the highest ({b})", b=m22.group(2))
    for pid, prefix in (("P61", "| clean strata (Q1–Q3), physical envelope (f_pm ≤ 1.8) |"),
                        ("P62", "| clean strata (Q1–Q3), companion fraction pinned at 0.10 |"),
                        ("P63", "| clean strata (Q1–Q3), companion fraction pinned at 0.35 |"),
                        ("P64", "| clean strata (Q1–Q3), no companions |")):
        a, e = S.dash(S.c20(pid)).split("; ")
        t4 = table_row(prefix)
        ok &= f"| {a};" in t4 and t4.rstrip().endswith(f"by {e} |")
    return ok, ev(ok, f"Table 3 column 2: {', '.join(a47[q] for q in ('Q1', 'Q2', 'Q3', 'Q4'))}; ladder "
                      f"{S.dash(S.c20('P44'))}; weakest stratum {S.c20('P45')}; noise posteriors {S.dash(S.c20('P22'))}")


def s3():
    ok = True
    ok &= has("ledger bin-c27-strata", "Q-alone ladder: {a}", a=S.c20("P47").replace("; ", ", "))
    ok &= has("ledger bin-c27-strata", "per-quartile noise posterior means {a}", a=S.c20("P22").split(";")[0])
    lad = re.match(r"(.*); no companions: amplitude (\S+)$", S.c20("P44"))
    ok &= has("ledger bin-c27-stratacomp", "by companion node: {a}", a=lad.group(1).replace("; ", ", "))
    ok &= has("ledger bin-c27-stratacomp", "the clean strata prefer alpha {a}", a=lad.group(2))
    m53 = re.match(r"shared (\S+); independent (\S+); flat (\S+); below 0\.16: (yes|NO) \(largest ([0-9.]+)\)$",
                   S.c20("P53"))
    ok &= has("ledger bin-c27-stratacomp", "shared {a}, independent rates with the measured prior {b}, flat prior {c} "
              "(largest {d}", a=m53.group(1), b=m53.group(2), c=m53.group(3), d=m53.group(5))
    return ok, ev(ok, "rows bin-c27-strata and bin-c27-stratacomp against rows P22, P44, P47 and P53")


def s4():
    if not S.have_c20():
        raise S.Waiting(S.WAIT)
    stale = [(f"{pid} of data/{S.F_C20}, column '{S.C20_OLD_LABEL}'", r[S.C20_OLD_LABEL], r[S.C20_LABEL])
             for pid, r in rows_of(S.F_C20) if S.C20_LABEL in r and S.C20_OLD_LABEL in r]
    looked, found = survivors(stale, set(_dr) | set(range(_a0, _a1)))
    for f in found[:12]:
        print("   " + f[:300])
    return not found, (f"({looked} values of the earlier strata tables that the rerun replaced looked for outside the "
                       f"draft line and Appendix A; {len(found)} occurrence(s) found without their replacement in the "
                       f"same sentence; beside their replacement: {', '.join(sorted(BESIDE)) if BESIDE else 'none'})")


for name, fn in (("G27-S0", s0), ("G27-S1", s1), ("G27-S2", s2), ("G27-S3", s3), ("G27-S4", s4)):
    strat(name, fn)

print()
if TIES:
    print("ties in an output's print (both neighbours accepted):")
    for t in sorted(set(TIES)): print("   " + t)
waiting = [n for n in fails if n.startswith("G27-S")] if not S.have_c20() else []
print(f"CORRECTION 27 GATES: {npass}/{len(results)} PASS" + (f"  FAILED: {fails}" if fails else "")
      + (f"  ({len(waiting)} of the failures: {S.WAIT})" if waiting else ""))
sys.exit(1 if fails else 0)
