# -*- coding: utf-8 -*-
"""lit0901_gates.py -- gates for the 2026-09-01 pre-send delta-scan engagement.

  G1  P1 cites Boufourou 2608.24556 with the Sec-9.4 engagement          -> vetoes the P1 engagement
  G2  P1 engagement carries the NON-CONVERSION sentence (moment rule)    -> vetoes the estimator-convention discipline
  G3  P1 engagement states the error-inflation disagreement + DR4 meet   -> vetoes the collision statement
  G4  P2 rival family = FOUR incl. Escala 2608.10073, sign stated        -> vetoes the P2 engagement
  G5  P3 cites Rostami 2511.05632 with the no-occupation differentiation -> vetoes the P3 engagement
  G6  draft lines advanced: P1 0.9 / P2 0.9 / P3 0.11, dated 2026-09-01  -> vetoes the version record
  G7  reference entries present in all three papers                      -> vetoes the citation booking
  G8  P2 abstract unchanged (<= 252 words; no engagement leak)           -> vetoes the register contract
"""
import io, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
P1 = io.open(os.path.join(ROOT, "papers", "paper1_wide_binaries.md"), encoding="utf-8").read()
P2 = io.open(os.path.join(ROOT, "papers", "paper2_rar_coefficients.md"), encoding="utf-8").read()
P3 = io.open(os.path.join(ROOT, "papers", "paper3_mechanism.md"), encoding="utf-8").read()

fails = []
def gate(name, cond, msg=""):
    print(f"{name}: {'PASS' if cond else 'FAIL'} {msg}")
    if not cond: fails.append(name)

# G1 needle updated 2026-09-04 (R44-F3: the two estimators de-conflated and
# the statistical-only qualifier restored; the 16-sigma now quotes DlnL=129).
# G1 needle updated again 2026-09-28 (P1 0.15): Boufourou's own repository
# correction of 2026-09-08 identifies his analysed catalogue as a published
# Newtonian simulation and withdraws the observational interpretation and
# gravity-exclusion claims; Sec 9.4 now carries the dated withdrawal (the
# simulation-forensics demonstration kept; the error-inflation disagreement
# re-scoped to the two frozen DR4 protocols). The old 1.045/DlnL=129 needles
# are retired with the withdrawn measurement.
gate("G1", "Boufourou (2026)" in P1 and "arXiv:2608.24556" in P1
     and "recovers boost factors of 1.08–1.13" in P1
     and "repository correction dated 2026-09-08" in P1
     and "numerically identified as a published Newtonian simulation" in P1
     and "withdraws the affected observational interpretation and gravity-exclusion claims" in P1
     and "simulation-forensics demonstration is unaffected" in P1)
gate("G2", "We do not convert his fitted boost parameter into our median-ratio convention" in P1
     and "differently weighted moments" in P1)
gate("G3", "applies no inflation to the formal Gaia errors" in P1
     and "his time-stamped DR4 protocol and ours" in P1)
gate("G4", "at least four distinguishable cosmological predictions" in P2
     and "Escala" in P2 and "arXiv:2608.10073" in P2
     and "rising with redshift like the lock, from a different normalization" in P2)
gate("G5", "Rostami, Rezazadeh & Rostampour" in P3 and "arXiv:2511.05632" in P3
     and "no occupation number, no derived horizon lock" in P3)
# G6 baseline advanced 2026-09-18 (register/disclosure pass -> v1.3):
# P1 head 0.13, P2 head 0.11; earlier lines persist without the asterisk.
# G6 baseline advanced again 2026-09-28 (P1 0.14 text-integrity pass
# after the adversarial cold read; P2/P3 heads unchanged).
# G6 baseline advanced again 2026-09-28 second pass (P1 0.15: the
# Boufourou-withdrawal absorb + the process-vocabulary sweep).
# G6 baseline advanced again 2026-09-29 (P1 0.16: the verification
# battery absorbed -- Sec 9.1 re-scope to the cancelled-law ~900,
# Sec 4.2/6.1/6.3/7 additions, Sec 9.4 round-9 primary-file fixes).
# G6 baseline advanced again 2026-09-29 second pass (P1 0.17:
# cold-read adoptions -- three cross-consistency fixes + wording).
# G6 baseline advanced again 2026-10-18 (P1 0.18: corrections #22/#23 --
# the selection-window and integrator repair, full model-side rebuild,
# round 54; body, tables, figures, and conclusions rewritten to the
# corrected world; literature deltas folded in).
# G6 baseline advanced again 2026-10-30 (P2 0.12: the 0.18-wave pass --
# converged 4z/5m numbers, the 4s grid-edge disclosure, binary-side
# cross-references re-scoped to P1 0.18, Alcock 2026, count twenty-three,
# journal-queue register items; P1/P3 heads unchanged).
# G6 baseline advanced again 2026-10-30 (P1 0.19: correction #24, the
# companion-node ladder, the disclosures; the 0.18 line persists unstarred).
# G6 baseline advanced again 2026-12-02 (P1 0.20 / P2 0.13: the credence
# sentence states the value set before the Gaia DR4 release, 35; no number
# of either analysis changes; the 0.19 and 0.12 lines persist unstarred).
# G6 baseline advanced again 2026-12-03 (P1 0.21 / P2 0.14: correction #25,
# the full-sample fits printed under both transfer rules after the
# registered re-measurement of stage 12A; the 0.20 and 0.13 lines persist
# unstarred).
# G6 baseline advanced again 2026-12-14 (P2 0.15: correction #26, section 8;
# the 0.14 line persists unstarred; P1/P3 heads unchanged).
# G6 baseline advanced again 2026-12-14 (P1 0.22 / P2 0.16: correction #27,
# the pair velocities recomputed with the turn of the east/north axes
# between the two stars removed; Paper 2 follows in the numbers it quotes
# from Paper 1, its head reading "Draft 0.16 (2026-12-14, same day)"; the
# 0.21 and 0.15 lines persist unstarred; P3 head unchanged).
# advanced 2026-12-25 (correction 30): the heads are 0.23 and 0.17; 0.22 and 0.16 persist unstarred
gate("G6", "*Draft 0.23 (2026-12-25)" in P1 and "*Draft 0.22 (" not in P1
     and "Draft 0.22 (2026-12-14)" in P1 and "*Draft 0.21 (" not in P1
     and "Draft 0.21 (2026-12-03)" in P1 and "Draft 0.20 (2026-12-02)" in P1
     and "Draft 0.19 (2026-10-30)" in P1
     and "Draft 0.18 (2026-10-18)" in P1
     and "Draft 0.17 (2026-09-29" in P1 and "Draft 0.16 (2026-09-29" in P1
     and "Draft 0.15 (2026-09-28" in P1
     and "Draft 0.14 (2026-09-28)" in P1
     and "Draft 0.13 (2026-09-18)" in P1
     and "Draft 0.12 (2026-09-04)" in P1
     and "Draft 0.9 (2026-09-01)" in P1
     and "*Draft 0.17 (2026-12-25)" in P2 and "*Draft 0.16 (" not in P2
     and "Draft 0.16 (2026-12-14" in P2 and "*Draft 0.15 (" not in P2
     and "Draft 0.15 (2026-12-14)" in P2 and "Draft 0.14 (2026-12-03)" in P2
     and "Draft 0.13 (2026-12-02)" in P2
     and "Draft 0.12 (2026-10-30)" in P2
     and "Draft 0.11 (2026-09-18)" in P2
     and "Draft 0.10 (2026-09-03)" in P2
     and "*Draft 0.11 (2026-09-01)" in P3)
gate("G7", "- Boufourou, H. 2026, arXiv:2608.24556" in P1
     and "- Escala, A. 2026, arXiv:2608.10073" in P2
     and "- Rostami, A., Rezazadeh, K., & Rostampour, A. 2026" in P3)
i, j = P2.find("## Abstract"), P2.find("## 1.")
nw = len(P2[i:j].replace("## Abstract", "").split())
gate("G8", nw <= 252 and "Boufourou" not in P2[i:j] and "Escala" not in P2[i:j], f"({nw} words)")

print()
print(f"LIT0901 GATES: {8-len(fails)}/8 PASS" + (f"  FAILED: {fails}" if fails else ""))
sys.exit(1 if fails else 0)
