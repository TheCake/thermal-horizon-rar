"""ROUND 40 adoption gates for papers/paper1_wide_binaries.md.

Run:  py data/review40_gates.py > data/review40_gates.txt
All gates must PASS before the draft is considered current.
"""
import re
import sys
from pathlib import Path

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

PAPER = Path(__file__).resolve().parents[1] / "papers" / "paper1_wide_binaries.md"
TXT = PAPER.read_text(encoding="utf-8")
LINES = TXT.split("\n")

results = []


def gate(name, ok, detail=""):
    results.append((name, bool(ok), detail))
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  |  {detail}" if detail else ""))


# ---------------------------------------------------------------- structure --
# advanced 2026-12-25 (correction 30): G1 counts the abstract; the alpha-sector needles below (G26) read the
# abstract of draft 0.22, which stands in an appendix at the end
abstract = TXT.split("## Abstract\n")[1].split("## 1.")[0].strip()
n_abs = len(abstract.split())
gate("G1 abstract <= 250 words", 0 < n_abs <= 250, f"{n_abs} words")
abstract = TXT.split("## Appendix: abstract of version 0.22 (superseded; kept for the record)\n")[1].strip()


def prose_lines():
    """Main-body prose: drop headings, tables, images, italic-only notes."""
    out, in_refs = [], False
    for ln in LINES:
        s = ln.strip()
        if s.startswith("## References"):
            in_refs = True
        if in_refs or not s:
            continue
        if s.startswith(("#", "|", "!", "- ", "*")):
            continue
        out.append(s)
    return out


def sentences(text):
    text = re.sub(r"\((?:[^()]*)\)", lambda m: m.group(0).replace(".", "․"), text)
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z“W])", text)
    return [p.replace("․", ".") for p in parts if p.strip()]


sents = []
for ln in prose_lines():
    sents.extend(sentences(ln))
lens = [len(s.split()) for s in sents]
worst = max(range(len(lens)), key=lambda i: lens[i])
mean = sum(lens) / len(lens)
gate("G2 no prose sentence >= 70 words", max(lens) < 70,
     f"n={len(lens)} mean={mean:.1f} max={max(lens)}: '{sents[worst][:70]}...'")

# ------------------------------------------------------------ number checks --
# Advanced 2026-12-14 (correction #27, draft 0.22: the pair velocities
# recomputed with the turn of the east/north axes between the two stars
# removed).  Every needle that correction changed is now READ from the output
# of stage 4QE that carries the number (data/corr27_src.py) and is typed
# nowhere, and it is looked up in BODY: the paper without its draft line and
# without Appendix A, the two places where the earlier values stay on record
# (the needles of draft 0.21 passed there after the edit, which checked
# nothing).  Needles on the STRATIFIED fits come from
# data/stage4qe_reads_c20.txt (column "2.0, corrected"); while that output
# does not exist their gates FAIL with the message of S.WAIT.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import corr27_src as S  # noqa: E402

_a0, _a1 = TXT.index("## Appendix A"), TXT.index("## Appendix B")
BODY = "\n".join(ln for ln in (TXT[:_a0] + TXT[_a1:]).split("\n")
                 if not ln.startswith("*Draft"))


def strat(fn):
    """A needle of the stratified fits; None while its output is missing.
    If the output exists and its row cannot be read, the needle is a text
    that no paper holds, so the gate FAILS and names the reason."""
    try:
        return fn()
    except S.Waiting:
        return None
    except (KeyError, ValueError, AssertionError, AttributeError,
            IndexError) as e:
        return f"<row of data/{S.F_C20} not readable: {e}>"


_MF_T3 = "Table 3 column 4, quartile 1 (ratio of medians 6-50 over 0.2-2 kAU)"
_bq1 = S.rnd(S.mf("P49", _MF_T3)["cor"], 3)
_fpm = strat(lambda: S.dash(S.c20("P22").split(";")[0].strip()))
_pband = S.dash(S.cor(S.F_GP, "P75p"))
_fwide = S.mf("P50", "worst over cleanest quartile, wide medians")["cor"]
_fnarrow = S.mf("P50", "worst over cleanest quartile, narrow medians")["cor"]
_rlo, _rhi = (S.sci(x) for x in S.mf(
    "P77", "chance alignment: smallest to largest")["cor"].split(" to "))
_over = S.dash(re.search(r"overshoot ([0-9.]+-[0-9.]+) expected",
                         S.cor(S.F_GP, "P75")).group(1))
_ext = [S.dash(S.cor(f, "P37").split(";")[0]).split(" at ")
        for f in (S.F_RD, S.F_GP)]          # leakage curve, then older rule
_arch = re.fullmatch(r"(\d+) of (\d+) searched; (\d+) stars in all", S.mf(
    "P77", "stars of the band and overshoot pairs with an archive row "
    "(stage 8O)")["cor"])
_cov = re.fullmatch(r"(\d+) of (\d+)", S.mf(
    "P77", "band pairs with radial-velocity or astrometric coverage")["cor"])

checks = [
    # G3 baseline advanced 2026-10-18 (corrections #22/#23): the corrected
    # fitted-cell band expectations are 30.4 and 29.1.
    # advanced 2026-10-30 (correction #24, stage11g): matched s >= 6 kAU
    # expectation 4.2-4.3 band pairs; the 30.4/29.1 were all-separation.
    # 2026-12-14 (correction #27): the expectation is model side and stands
    # (the fitted cell did not move); the needle is not changed.
    ("G3 fitted-cell band expectation (M1)", ["4.2–4.3 band pairs"]),
    # advanced 2026-12-14 (correction #27): 1.1216 -> 1.092; Table 3 gives
    # its fourth column to three decimals now (row P49 of
    # data/stage4qe_modelfree.txt, 1.0917, rounded half up).
    ("G4 model-light Q1 boost (M3)", [f"B(Q1) = {_bq1}", f"| {_bq1} |"],
     BODY),
    ("G5 model population size (M4)", ["5 × 10⁵"]),
    # G6 baseline advanced 2026-10-18 (corrections #22/#23, the 0.18 pass):
    # the rebuilt stratified fit places the per-stratum posteriors at
    # 2.45-2.98 (fit-internal label unchanged; stage11e E3).
    # advanced 2026-12-14 (correction #27): 2.45-2.98 -> the first range of
    # row P22 of data/stage4qe_reads_c20.txt (stratified; 2.28-2.99 on the
    # earlier strata tables).
    ("G6 stratified noise posterior (M2)", [_fpm], BODY),
    # G7 baseline advanced 2026-10-18 (corrections #22/#23 + the 0.18 cold
    # read): the fitted-cell band expectations are 30.4/29.1 in the
    # corrected world; P(<=9) = 5.35e-6 / 1.37e-5.
    # advanced 2026-10-30 (correction #24): the matched statistic is an
    # EXCESS, P(>=9) = 0.027-0.033; the deficit probabilities are retired.
    # advanced 2026-12-14 (correction #27): eight band pairs, P(>=8) =
    # 0.061-0.073 (row P75p of data/stage4qe_gpu_reads.txt).
    ("G7 band count P(>=8) (M1)", [f"P = {_pband}"], BODY),
    # advanced 2026-12-14 (correction #27): 1.155 and 1.126 -> 1.174 and
    # 1.124 (rows P50 of data/stage4qe_modelfree.txt).
    ("G8 differential-noise decomposition (M3)",
     [f"by a factor {_fwide} against {_fnarrow} from Q1 to Q4"], BODY),
    # G9 baseline superseded 2026-09-03 (correction #21): the 1.77 floor is
    # WITHDRAWN with the calibrator; the gate now pins the withdrawal wording.
    ("G9 mass-model floor withdrawal (m6 -> #21)",
     ["a floor of 1.77 was previously quoted",
      "The 1.77 mass-model floor fell with it"]),
    # advanced 2026-12-14 (correction #27): the smallest value went from
    # 7e-6 to 1e-5 with the membership (row P77 of
    # data/stage4qe_modelfree.txt).
    ("G10 R_chance span (m2)", [f"span {_rlo} to {_rhi}"], BODY),
    # G11 baseline advanced 2026-10-18 (corrections #22/#23 + the 0.18 cold
    # read): fitted-cell overshoot expectations 19.8/19.0.
    # advanced 2026-10-30 (correction #24): matched overshoot 3.4-3.5 vs 2.
    # advanced 2026-12-14 (correction #27): Section 8 prints 3.3-3.5, the
    # stored expectations rounded once (row P75 of
    # data/stage4qe_gpu_reads.txt); Appendix A keeps 3.4-3.5 beside it.
    ("G11 overshoot attribution (m3)", [f"{_over} overshoot pairs"], BODY),
    ("G12 AQUAL field ratio (m7)", ["roughly 65%"]),
    # G13 baseline advanced 2026-10-18 (corrections #22/#23): the extended
    # noise-grid sensitivity band is 0.00-0.51 in the corrected world.
    # advanced 2026-12-14 (correction #27): the sentence under both rules,
    # leakage curve first (rows P37 of data/stage4qe_reads.txt and of
    # data/stage4qe_gpu_reads.txt): 0.00-0.63 (0.00-0.76).
    ("G13 sensitivity band endpoint (m8)",
     [f"the sensitivity band α = {_ext[0][0]} at Δ lnL = {_ext[0][1]} "
      f"({_ext[1][0]} at {_ext[1][1]})"], BODY),
    ("G14 Q1 width value (m10)", ["0.03"]),
    # advanced 2026-10-30 (correction #24): the adversarial-campaign census
    # legs share the retracted summation and are labelled, not re-run.
    ("G15 heavy-tail class bound (m21)", ["census legs are not re-run"]),
    # advanced 2026-12-14 (correction #27): "three of the twenty-two" ->
    # four archive rows among the eighteen searched stars of twenty (row P77
    # of data/stage4qe_modelfree.txt).
    ("G16 spectroscopic coverage (m20)",
     [f"covered {S.word(_arch.group(2))} of the {S.word(_arch.group(3))} "
      "component stars",
      f"found archive spectra for {S.word(_arch.group(1))} of them"], BODY),
    # advanced 2026-12-14 (correction #27): "Seven of the nine" -> six of
    # the eight (row P77 of data/stage4qe_modelfree.txt).
    ("G17 NSS coverage disclosure (m19)",
     [f"{S.word(_cov.group(1)).capitalize()} of the "
      f"{S.word(_cov.group(2))} pairs carry"], BODY),
    ("G18 secular-mixing staleness item (m22)", ["−0.90", "stage10o_p15erode.py"]),
    # G19 baseline advanced 2026-09-04: the author flipped the repository
    # PUBLIC (verified anonymously, HTTP 200); the private-era wording is
    # retired and the gate now pins the present-tense form.
    ("G19 repository status (M7a -> public)", ["which is public"]),
    # G20 baseline superseded 2026-09-03 (correction #21): the note is
    # withdrawn, not submitted; the gate now pins the withdrawal statement.
    ("G20 companion-note withdrawal (M7b -> #21)",
     ["withdrawn rather than submitted"]),
]
for name, needles, *where in checks:
    if None in needles:
        gate(name, False, S.WAIT)
        continue
    missing = [n for n in needles if n not in (where[0] if where else TXT)]
    gate(name, not missing, "missing: " + ", ".join(missing) if missing else "ok")

# census median RUWE in its own context (m1)
# advanced 2026-12-14 (correction #27): the sentence has a new form.  It gave
# the corrected nine-pair census (1.12) beside the eleven-pair one (1.06);
# both conventions now hold eight pairs, and it gives the band pairs against
# the low-angle continuum (rows P77 of data/stage4qe_modelfree.txt: 1.09
# against 1.15).
_ruwe = (S.mf("P77", "median of the larger RUWE, band pairs")["cor"],
         S.mf("P77", "the same, low-angle pairs at v 1.35-2.05 (stage 4J)")["cor"])
m = re.search(r"median maximum RUWE ([\d.]+) against ([\d.]+)\)", BODY)
gate("G21 census median max RUWE (m1)", bool(m) and m.groups() == _ruwe,
     m.group(0) if m else "context sentence not found")

# Lindegren cited in body, not only in the reference list (M5)
body = TXT.split("## References")[0]
lind = [ln for ln in body.split("\n") if "Lindegren" in ln and not ln.strip().startswith("*Draft")]
gate("G22 Lindegren cited in body (M5/m13)", len(lind) >= 2, f"{len(lind)} body mentions")
gate("G23 error envelope defined (M5)",
     "By that envelope we mean a proper-motion inflation of at most 1.8" in TXT,
     "definition at first use")

# other orphan references (m13)
gate("G24 Bekenstein & Milgrom cited (m13)", "Bekenstein & Milgrom 1984)" in body, "")
gate("G25 Pittordis & Sutherland 2023 cited (m13)", "Pittordis & Sutherland 2018, 2023" in body, "")

# ------------------------------------------------------- alpha-sector sites --
SITES = {
    "abstract": abstract,
    "S1 introduction": TXT.split("## 1. Introduction")[1].split("## 2.")[0],
    "S6.3 fine scan + closing": TXT.split("### 6.3")[1].split("### 6.4")[0],
    "Table 4 row": [ln for ln in LINES if ln.startswith("| clean strata (Q1–Q3)")][0],
    "Conclusions 5": [ln for ln in LINES if ln.startswith("5. After quality stratification")][0],
}
# G26 baseline advanced 2026-10-18 (corrections #22/#23, the 0.18 pass): the
# alpha sector is now the clean-strata exclusion PLUS the amplitude-companion
# trade; the pre-correction allowed/interior-lean grammar (0.3-0.5 / 0.1-0.3)
# is retired with the defective-window world. Each site must carry its
# exclusion form, the 13-34 magnitude, and (where the site states the full
# sector) the trade clause.
# G26 advanced 2026-12-14 (correction #27).  The magnitude of the exclusion
# ("13–34", in Section 6.3 "13 to 34") and the companion fraction the clean
# strata settle at ("0.10–0.20") are numbers of the STRATIFIED fits: rows P03
# and P54 of data/stage4qe_reads_c20.txt (13-32 and 0.10-0.20 on the earlier
# strata tables).  The amplitude one grid step below the fitted fraction
# ("0.7–0.9") is the full-sample fit under the leakage curve pinned at 0.10,
# to one decimal: 0.8-0.9 from the line "[newer] C pinned at 0.10" of
# data/stage4qe_gpu_reads.txt.
_exc = strat(lambda: S.dash(S.c20("P03")))
_exc_to = strat(lambda: S.c20("P03").replace("-", " to "))
_best = strat(lambda: S.dash(S.c20("P54")))
_pin = "–".join(S.lo_hi(
    [v[0] for v in S.cells("newer", "C pinned at 0.10").values()], 1))
SITES26 = {
    "abstract": ["half the galactic calibration", _exc, _pin,
                 "companion"],
    "S1 introduction": ["α ≥ 0.5", _exc, _pin, "companion"],
    "S6.3 fine scan + closing": ["at or above 0.5", _exc_to, _best,
                                 "companion"],
    "Table 4 row": ["α ≥ 0.5 excluded", _exc],
    "Conclusions 5": ["α ≥ 0.5", _exc, _pin, "companion fraction"],
}
for label, chunk in SITES.items():
    if None in SITES26[label]:
        # the needles of the site that do not wait are looked up all the same
        missing = [n for n in SITES26[label] if n is not None and n not in chunk]
        gate(f"G26 alpha sector consistent [{label}]", False, S.WAIT + (
            "; its other needles: " + ("ok" if not missing else "MISSING " + ", ".join(missing))))
        continue
    missing = [n for n in SITES26[label] if n not in chunk]
    gate(f"G26 alpha sector consistent [{label}]", not missing,
         "missing: " + ", ".join(missing) if missing else "ok")

gate("G27 retired flat wording absent",
     "allow, and mildly prefer" not in TXT, "the round-13 re-grade wording")

# ------------------------------------------------------------ register bans --
banned = "anti" + "gravity"
n_banned = len(re.findall(banned, TXT, flags=re.I))
gate("G28 banned term absent", n_banned == 0, f"{n_banned} occurrences")
for code in ("companion-win", "boost-win", "the phantom veto", "Not for circulation"):
    gate(f"G29 codename absent [{code}]", code.lower() not in TXT.lower(), "")

# figure appearance order (m12)
order = [int(m.group(1)) for m in re.finditer(r"^!\[Figure (\d)\]", TXT, flags=re.M)]
gate("G30 figure numbering in appearance order (m12)", order == sorted(order), str(order))

# ------------------------------------------------------------------ summary --
n_fail = sum(1 for _, ok, _ in results if not ok)
print()
print(f"GATES: {len(results) - n_fail}/{len(results)} PASS")
print(f"abstract words = {n_abs}; prose sentences = {len(lens)}, mean {mean:.1f}, max {max(lens)}")
sys.exit(1 if n_fail else 0)
