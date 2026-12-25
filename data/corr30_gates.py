# -*- coding: utf-8 -*-
"""Correction 30 gates (2026-12-25): the corrected abstracts, status paragraphs and archive notes.

Every number looked up here is read from the output or the table that carries it, brought into the rounding of the
text, and then looked for in the text. This checks the transcription; it is no second measurement.

Checks (each names what a failure vetoes):
  C30-1  each new abstract stands under "## Abstract", begins with its status date and has at most 250 words
  C30-2  no sentence of the new texts has 70 words or more
  C30-3  the abstracts of drafts 0.22 and 0.16 stand unchanged (SHA-256) in the last section of each paper
  C30-4  the numbers of Paper 1's abstract: the DR4 margins, the pairs, the shares, the ratio of medians, 0.47
  C30-5  the numbers of Paper 2's abstract that come from its own tables and sections
  C30-6  the numbers of Paper 2's abstract that come from the outputs of correction 29 and from PREDICTIONS.md
  C30-7  the same numbers in erratum E13, the archive notes and the dated note of PAPER4-SEED.md
  C30-8  the places: status lines, headings of the conclusions, notice in the LaTeX copy, states in the README
  C30-9  the withdrawn claims do not stand in the new texts without the word that withdraws them

Not checked, because no output holds them as a number: that the two fits settle on
different scatter, so that the margin is not plainly one of speed (a reading, DR4-WB5-LOOK.md, look 1, item 4); that the photometry
prefers companions of nearly equal mass (Section 5.2 of Paper 1 is looked up for the statement only).

Usage: py -X utf8 data/corr30_gates.py
"""
import hashlib, io, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
rd = lambda *p: io.open(os.path.join(ROOT, *p), encoding="utf-8").read().replace("\r\n", "\n")
flat = lambda t: re.sub(r"\s+", " ", re.sub(r"\n> ?", " ", t))
P1, P2 = rd("papers", "paper1_wide_binaries.md"), rd("papers", "paper2_rar_coefficients.md")
P3, PF = rd("papers", "paper3_mechanism.md"), rd("papers", "paperF_hubble_meter.md")
REC, SEED, README = rd("PAPER.md"), rd("PAPER4-SEED.md"), flat(rd("README.md"))
READ, LOOK = rd("data", "dr4_wb5_read.txt"), rd("DR4-WB5-LOOK.md")
C29S, C29L, PRED = rd("data", "corr29_scale.txt"), rd("data", "corr29_lensing.txt"), flat(rd("PREDICTIONS.md"))
SUP = "(superseded; kept for the record)"
OLD_SHA = {"0.22": "132984086c1845c37eff8a5e7ada1dc6d2c285a03380f467361f65452a0a0fdb",
           "0.16": "1a01e4ceba25bc459f65d8b5d9e9982379db6204724cca0e9997e077636ec902"}


def between(t, a, b):
    assert t.count(a) == 1, (a, t.count(a))
    return t.split(a)[1].split(b)[0].strip()


A1, A2 = between(P1, "\n## Abstract\n", "\n## "), between(P2, "\n## Abstract\n", "\n## ")
S1, S2 = between(P1, "\n## Status of the conclusions\n", "\n## "), between(P2, "\n## Status of the conclusions\n", "\n## ")
N3 = next(l for l in P3.split("\n") if l.startswith("*Archived on "))
NF = next(l for l in PF.split("\n") if l.startswith("*Archived on "))
E13 = flat("\n" + between(REC, "**E13 (correction #30, 2026-12-25; the status of this record):**", "\n\n"))
NS = flat(between(SEED, "\nDated note to this file as a whole (", "\n\nThe star-cluster") + SEED.split("\n\nThe star-cluster")[1])
NEW = {"Paper 1, abstract": A1, "Paper 1, conclusions": S1, "Paper 2, abstract": A2, "Paper 2, conclusions": S2,
       "Paper 3, note": N3, "Paper F, note": NF, "E13": E13, "seed note": NS}

fails, n = [], 0


def gate(name, cond, msg=""):
    global n
    n += 1
    print(f"{name}: {'PASS' if cond else 'FAIL'} {msg}")
    if not cond:
        fails.append(name)


def has(where, *needles):
    ok = True
    for x in needles:
        if x not in NEW[where]:
            ok = False
            print(f"   missing [{where}]: {x}")
    return ok


def src(cond, what):
    if not cond:
        print(f"   not in the source: {what}")
    return bool(cond)


# ------------------------------------------------------------------------------------------------ C30-1, C30-2
w = {k: len(NEW[k].split()) for k in NEW}
gate("C30-1", all(0 < w[k] <= 250 and NEW[k].startswith("Status, 2026-12-25. ")
                  for k in ("Paper 1, abstract", "Paper 2, abstract")),
     f"({w['Paper 1, abstract']} and {w['Paper 2, abstract']} words)")
longest = max((len(s.split()), k) for k, t in NEW.items() for s in re.split(r"(?<=[.!?])\s+", t))
gate("C30-2", longest[0] < 70, f"(longest {longest[0]} words, {longest[1]})")

# ------------------------------------------------------------------------------------------------ C30-3
ok = True
for t, v in ((P1, "0.22"), (P2, "0.16")):
    h = f"\n## Appendix: abstract of version {v} {SUP}\n"
    ok &= t.count(h) == 1 and "\n## " not in t.split(h)[1] \
        and hashlib.sha256(t.split(h)[1].strip().encode("utf-8")).hexdigest() == OLD_SHA[v]
gate("C30-3", ok)

# ------------------------------------------------------------------------------------------------ C30-4
T = [abs(float(x)) for x in re.findall(r"^  H0 \d+ [AB]->[AB]: T (-[\d.]+);", READ, re.M)]
margin = f"{min(T):.0f} to {max(T):.0f} units of log-evidence"
shares = {s: [abs(float(x)) for x in v.split()] for s, v in re.findall(r"^     share (0\.\d\d) +((?:-[\d.]+ *){4})$", LOOK, re.M)}
span = [x for v in shares.values() for x in v]
ok = src(len(T) == 4 and "LETTER (rule V2G): LIMIT" in READ, "four readings and the outcome")
ok &= src(sorted(shares) == ["0.10", "0.15", "0.20", "0.25"], "the four shares")
ok &= src("38,727 kept pairs of 38,772, of which 11,348 lie at projected separations of 2 to 50 kAU" in rd("PREREG-DR4-WB2.md"), "pairs")
ok &= src("No pair or star is shared with them." in rd("PREREG-DR4-WB1.md"), "no pair shared")
ok &= src("It is the fifth registration on" in rd("PREREG-DR4-WB5.md"), "the fifth registration")
ok &= has("Paper 1, abstract", f"by {margin}", f"({min(span):.0f} to {max(span):.0f} for 10 to 25 per cent",
          "20 per cent very eccentric orbits", "38,727 pairs, none from this sample", "11,348 wide pairs",
          "It was the fifth test registered on them; four had stopped at their own checks", "14,071 Gaia EDR3 pairs")
n22 = next(l for l in P1.split("\n") if l.startswith("*Notice, 2026-12-22"))
lo, hi = re.search(r"with DR4 motions it is (1\.\d+) to 1\.\d+ with thermal", n22), re.search(r"and 1\.\d+ to (1\.\d+) with matched hidden", n22)
ratio = f"1.02 to {float(hi.group(1)):.2f}, depending on the eccentricities and hidden companions assumed"
ok &= src(lo.group(1).startswith("1.02") and "enlarged 4 to 12 times" in n22, "the notice's ratio (cut to two decimals) and 4 to 12")
b1, body = P1.index("\n## 1. Introduction"), P1.index("\n## References")
ok &= src("ρ = +0.47" in P1[b1:body] and "prefers a twin-concentrated law over a flat one" in P1[b1:body], "Section 5")
ok &= src("is 1.060 (68% interval" in P1[b1:body], "Section 6.4")
ok &= src(re.search(r"gives? a weight of 0\.30|give a weight of 0\.30", P1) is not None, "the share 0.30")
ok &= has("Paper 1, abstract", ratio, "errors enlarged 4 to 12 times", "(0.47, unequal colours)", "ratio of 1.060", "30 per cent of orbits")
ok &= has("Paper 1, conclusions", ratio)
gate("C30-4", ok, f"(margins {min(T)} to {max(T)}; by share {min(span)} to {max(span)})")

# ------------------------------------------------------------------------------------------------ C30-5
row = lambda p: next(l for l in P2.split("\n") if l.startswith(p))
g, h = re.search(r"\| (0\.\d\d \([^)]*\)) \|", row("| global M/L, profile |")), re.search(r"\| (0\.\d\d \([^)]*\)) \|", row("| hierarchical M/L, profile |"))
ok = has("Paper 2, abstract", f"is {g.group(1)} with one mass-to-light ratio for all and {h.group(1)} with one per galaxy")
ok &= src("at the conservative grade zero is disfavored, not excluded" in P2, "zero disfavoured, not excluded")
p = re.search(r"measurement is p = (0\.\d+) \(\+(0\.\d+)/−(0\.\d+)\)", P2)
ok &= has("Paper 2, abstract", f"is {float(p.group(1)):.2f} ± {max(float(p.group(2)), float(p.group(3))):.2f}")
sc = [float(x) for x in re.findall(r"(1\.\d{3}) \(", row("| hierarchical fits with measured distance"))]
ok &= src(len(sc) == 4, "four scales in Table 3")
ok &= has("Paper 2, abstract", f"Four functions give scales of {min(sc):.3f} to {max(sc):.3f} × 10⁻¹⁰ m s⁻²")
q = re.search(r"quarter-coefficient function's large apparent lead collapses once that channel is active, from Δ\(−2 lnL\) = \d+ to (\d+) ahead", P2)
ok &= has("Paper 2, abstract", f"a rival with coefficient ¼ fits better than that law by {q.group(1)} in −2 ln L")
r1 = re.search(r"With the bound raised to 10 and a₀ free, the gas-dominated rescaling settles at (3\.5) .*? at c₁ = (−0\.84)", P2)
r2 = re.search(r"With the rescaling held at 1 and a₀ free, the coefficient is c₁ = (−0\.05)", P2)
ok &= has("Paper 2, abstract", f"is withdrawn: {r2.group(1)} at the population mass-to-light ratio, {r1.group(2)} with disks {r1.group(1)} times heavier")
i3 = re.search(r"sits (0\.7)σ from their MOND-framework row and (0\.1)σ from their per-galaxy row, and (2\.3)σ from", P2)
ok &= has("Paper 2, conclusions", f"({i3.group(1)}σ and {i3.group(2)}σ) and differ from it by {i3.group(3)}σ in the third")
ok &= src("the acceleration-dependent term is no longer identifiable" in P2[:P2.index("\n## Status of the conclusions")], "Section 6.1 on the scatter")
ok &= has("Paper 2, conclusions", "the acceleration-dependent term is no longer identifiable")
gate("C30-5", ok)

# ------------------------------------------------------------------------------------------------ C30-6
ds = float(re.search(r"^de Sitter, H0 = 67\.4, Omega_Lambda = 0\.685:.*?/ 2 pi +([\d.]+)", C29S, re.M).group(1))
rows = re.findall(r"^  row 3, hierarchical fit.*?\d\.\d{3}  \S+ \(\S+ dex\)  \S+ \(\S+ dex\)  (\S+) \(\S+ dex\)  (\S+) \(\S+ dex\)", C29S, re.M)
pc = lambda k: [100 * (float(x[k]) - 1) for x in rows]
ok = src(len(rows) == 4, "four hierarchical fits")
ok &= has("Paper 2, abstract", f"{ds:.3f} × 10⁻¹⁰ m s⁻² at H₀ = 67.4",
          f"{min(pc(0)):.0f} to {max(pc(0)):.0f} per cent higher ({min(pc(1)):.0f} to {max(pc(1)):.0f} at 73.0)")
lens = re.search(r"RESULT: lensing over kinematic flat speed ([\d.]+) \+- ([\d.]+) \(statistical\) \+- ([\d.]+)", C29L)
band = re.search(r"the printed metric gives (0\.\d+) to (0\.\d+) \(first number", C29L)
ok &= has("Paper 2, abstract", f"speed ratio {lens.group(1)} ± {lens.group(2)} ± {lens.group(3)}, against {band.group(1)} to {band.group(2)}")
m = re.search(r"the two numbers are ([\d.]+) and ([\d.]+)\. With mass shifts .*? they are ([\d.]+) and ([\d.]+)\.", PRED)
d = [float(x) for x in m.groups()]
ok &= has("Paper 2, abstract", f"(by {d[0] - d[1]:.1f}, or {d[2] - d[3]:.1f} with mass uncertainties)")
ok &= src("that word came out in 98.2 to 99.8 per cent of tables in all five cases tried" in PRED, "undecided for nearly any truth")
ok &= has("Paper 2, abstract", "Two statements do not stand.", 'its rule returned "undecided", as in nearly all trials, flat or growing')
gate("C30-6", ok, f"(de Sitter scale {ds}; {d[0] - d[1]:.3f}, {d[2] - d[3]:.3f})")

# ------------------------------------------------------------------------------------------------ C30-7
ok = has("E13", margin, ratio, "38,727 pairs", "enlarged 4 to 12 times", "20 per cent very eccentric orbits", "(0.47) stands", "These claims on wide binaries do not stand:")
ok &= has("seed note", margin, "enlarged 4 to 12 times", "0.26 to 0.45")
f1 = re.search(r"H0 = ([\d.]+ \+- [\d.]+) \(stat\) (\+- [\d.]+) \(convergence\)", PF)
f2 = re.search(r"reads 65\.4 with today's rate reads ([\d.]+) with the de Sitter rate", C29S)
ok &= has("Paper F, note", f"H0 = {f1.group(1)} (statistical) {f1.group(2)} (convergence)", f"the same data read {f2.group(1)},", "65.4-70.4 across functions", "(to about 75)")
ok &= src(re.search(r"valid\s+to about 75", PF), "valid to about 75")
ok &= has("Paper 3, note", "not for circulation", "a factor of about 40")
ok &= src("a factor of about 40 below the exchange-rate requirement" in P3, "the factor of 40")
gate("C30-7", ok)

# ------------------------------------------------------------------------------------------------ C30-8
L1, L2 = P1.split("\n"), P2.split("\n")
ok = src(L1[2].startswith("*Status, 2026-12-25: ") and L2[2].startswith("*Status, 2026-12-25: "), "status lines under the titles")
ok &= src(L2[4].startswith('*Circulated until 2026-12-25 as: "'), "the old title of Paper 2")
ok &= src(P1.count("\n*Draft 0.23 (2026-12-25): correction 30.") == 1 and P2.count("\n*Draft 0.17 (2026-12-25). Correction 30:") == 1, "version heads")
ok &= src(f"\n## 11. Conclusions of version 0.22 {SUP}\n" in P1, "heading of Paper 1's conclusions")
ok &= src("\n## 11. Conclusions (kept for the record; read with the status paragraph above)\n" in P2, "heading of Paper 2's conclusions")
ok &= src(P3.split("\n")[2] == N3 and PF.split("\n")[2] == NF, "archive notes under the titles")
tex = rd("papers", "mnras", "paper1_mnras.tex")
ok &= src(tex.split("\\begin{abstract}\n")[1].startswith("\\textbf{Notice, 2026-12-25.} This LaTeX copy is of version 0.22"), "notice in the LaTeX copy")
ok &= src(all(x in README for x in ("wide binaries (version 0.23)", "galaxy coefficients (version 0.17", "falls short of the required rate by a factor of about 40",
                                     "Corrections 28 to 30 came after correction 27", "roughly 8 per cent, conditional on the low-acceleration anomaly being real"))
          and "The latest is correction 27" not in README, "the README's states")
ok &= src("Phys. Rev. D 100, 024029\n  (arXiv:1904.11835)" in PF and "99, 084042" not in PF, "journal reference in Paper F")
ok &= src("Conditional on the low-acceleration anomaly being real, the probability we assign" in P3, "the condition of the 8 per cent (Paper 3)")
gate("C30-8", ok)

# ------------------------------------------------------------------------------------------------ C30-9
ok = src("12–31" not in A1 + S1 and "4.7 to 9.3" not in A1 + S1, "Paper 1: no number of the withdrawn limit")
ok &= src("The limit was withdrawn on 2026-12-16" in A1 and "The excess is not established" in A1 and "Conclusion 5 is withdrawn." in S1, "Paper 1: the withdrawals")
ok &= src('is not "derived rather than fitted"' in A2 and "The reversed gas-dominated coefficient is withdrawn" in A2 and "gas-dominated galaxies is withdrawn" in S2, "Paper 2: the withdrawals")
gate("C30-9", ok)

print()
print(f"CORRECTION 30 GATES: {n - len(fails)}/{n} PASS" + (f"  FAILED: {fails}" if fails else ""))
sys.exit(1 if fails else 0)
