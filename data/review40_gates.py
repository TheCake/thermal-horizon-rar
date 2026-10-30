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
abstract = TXT.split("## Abstract")[1].split("## 1.")[0].strip()
n_abs = len(abstract.split())
gate("G1 abstract <= 250 words", n_abs <= 250, f"{n_abs} words")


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
checks = [
    # G3 baseline advanced 2026-10-18 (corrections #22/#23): the corrected
    # fitted-cell band expectations are 30.4 and 29.1.
    # advanced 2026-10-30 (correction #24, stage11g): matched s >= 6 kAU
    # expectation 4.2-4.3 band pairs; the 30.4/29.1 were all-separation.
    ("G3 fitted-cell band expectation (M1)", ["4.2–4.3 band pairs"]),
    ("G4 model-light Q1 boost (M3)", ["1.1216"]),
    ("G5 model population size (M4)", ["5 × 10⁵"]),
    # G6 baseline advanced 2026-10-18 (corrections #22/#23, the 0.18 pass):
    # the rebuilt stratified fit places the per-stratum posteriors at
    # 2.45-2.98 (fit-internal label unchanged; stage11e E3).
    ("G6 stratified noise posterior (M2)", ["2.45–2.98"]),
    # G7 baseline advanced 2026-10-18 (corrections #22/#23 + the 0.18 cold
    # read): the fitted-cell band expectations are 30.4/29.1 in the
    # corrected world; P(<=9) = 5.35e-6 / 1.37e-5.
    # advanced 2026-10-30 (correction #24): the matched statistic is an
    # EXCESS, P(>=9) = 0.027-0.033; the deficit probabilities are retired.
    ("G7 band count P(>=9) (M1)", ["0.027–0.033"]),
    ("G8 differential-noise decomposition (M3)", ["1.155", "1.126"]),
    # G9 baseline superseded 2026-09-03 (correction #21): the 1.77 floor is
    # WITHDRAWN with the calibrator; the gate now pins the withdrawal wording.
    ("G9 mass-model floor withdrawal (m6 -> #21)",
     ["a floor of 1.77 was previously quoted",
      "The 1.77 mass-model floor fell with it"]),
    ("G10 R_chance span (m2)", ["7 × 10⁻⁶", "6 × 10⁻³"]),
    # G11 baseline advanced 2026-10-18 (corrections #22/#23 + the 0.18 cold
    # read): fitted-cell overshoot expectations 19.8/19.0.
    # advanced 2026-10-30 (correction #24): matched overshoot 3.4-3.5 vs 2.
    ("G11 overshoot attribution (m3)", ["3.4–3.5 overshoot pairs"]),
    ("G12 AQUAL field ratio (m7)", ["roughly 65%"]),
    # G13 baseline advanced 2026-10-18 (corrections #22/#23): the extended
    # noise-grid sensitivity band is 0.00-0.51 in the corrected world.
    ("G13 sensitivity band endpoint (m8)", ["0.00–0.51"]),
    ("G14 Q1 width value (m10)", ["0.03"]),
    # advanced 2026-10-30 (correction #24): the adversarial-campaign census
    # legs share the retracted summation and are labelled, not re-run.
    ("G15 heavy-tail class bound (m21)", ["census legs are not re-run"]),
    ("G16 spectroscopic coverage (m20)", ["three of the twenty-two"]),
    ("G17 NSS coverage disclosure (m19)", ["Seven of the nine"]),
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
for name, needles in checks:
    missing = [n for n in needles if n not in TXT]
    gate(name, not missing, "missing: " + ", ".join(missing) if missing else "ok")

# census median RUWE in its own context (m1)
m = re.search(r"median maximum RUWE ([\d.]+) in the corrected nine-pair census, ([\d.]+) in the uncorrected", TXT)
gate("G21 census median max RUWE (m1)", bool(m) and m.group(1) == "1.12" and m.group(2) == "1.06",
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
SITES26 = {
    "abstract": ["half the galactic calibration", "13–34", "0.7–0.9",
                 "companion"],
    "S1 introduction": ["α ≥ 0.5", "13–34", "0.7–0.9", "companion"],
    "S6.3 fine scan + closing": ["at or above 0.5", "13 to 34", "0.10–0.20",
                                 "companion"],
    "Table 4 row": ["α ≥ 0.5 excluded", "13–34"],
    "Conclusions 5": ["α ≥ 0.5", "13–34", "0.7–0.9", "companion fraction"],
}
for label, chunk in SITES.items():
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
