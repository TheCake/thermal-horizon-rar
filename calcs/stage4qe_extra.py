"""
STAGE 4QE, part E7: small numbers for the recomputed edition of Paper 1 that
no script printed so far (EDR3 catalogue only; CPU only; no archive asked).

What it prints (identity checks first, PASS or FAIL per line, then one block
per item):
  1. The numbers of six sites of the paper (P07, P12, P70, P75, P82, P91) and
     of the 'P about 0.09' of P77 that were hand arithmetic: the excess of
     the observed ratio of medians over the forward model's (at face value
     and after the model's own scale-free allowance), the share of the gap
     that the model covers, 'half again', the normal equivalent of the
     census probabilities, the census probabilities against the stored
     expectations of the boosted cells, the two sigma statements of Section
     9.3, the probability of two flagged pairs among seven. Each is defined
     from the paper's sentence, reproduced at the value as printed, and given
     on the corrected pair velocities. The model side is read from stored
     outputs and is NOT recomputed here.
  2. The EDR3 proper motions of stars brighter than G = 13 put on the frame
     of the faint stars: ratio of medians 6-30 over 0.2-2 kAU and the census
     counts without and with it, on the paper's 14,071 pairs with T3_ROT=1.
  3. The presence test of stage 4QB in the 20-50 kAU bin, recomputed, then
     without each of the five pairs of largest leverage, and without all
     five.
  4. The Cookson proxy selection: pairs without a catalogue radial velocity,
     how the fill value passes the cuts, and the step with those pairs left
     out.
  5. The three pairs at 20-50 kAU that leave the census under the correction.

Sources:
  velocities: calcs/dr4_t3_loader.py (_arrays; T3_ROT unset = as the paper
    was computed, T3_ROT=1 = the turn of the east/north axes removed). The
    removed term itself is the loader's _triad_turn; it is not written again.
  frame correction: the function cgb and the table CGB21 of
    calcs/dr4_t3_clean.py (the script of 2026-12-11), imported, not copied;
    its bootstrap recipe ratio() from calcs/dr4_t3_label_split.py.
  presence test: the lines of calcs/stage4qb_rotation.py (slope_ci and the
    uncorrected relative proper motion), copied, and checked against
    data/stage4qb_rotation.txt line for line.
  Cookson step: the data block of calcs/stage7l_step.py, on the loader's
    velocities, with the stored selection data/stage7l_cookmask.npy.
  model side (read only): data/stage7ka_median.txt (the forward median as
    printed) and, for its corrected values, data/stage7ka_median_rot4qe.txt
    with data/stage7ka_median_off4qe.txt (the model as it stands; see the
    note at F_7KA below); data/stage11g_censusmatched.txt,
    data/stage7l_step.txt; the pre-correction
    forward median from LEDGER.csv (row bin-7ka-median); the object-level
    counts from data/stage8kb_nss.txt and data/stage4qe_modelfree.txt.

Usage (repo root, T3_ROT unset):
  py -X utf8 calcs/stage4qe_extra.py
writes data/stage4qe_extra.txt (a rerun gives the same bytes)
"""
import csv
import hashlib
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))
sys.path.insert(0, HERE)

for _k in ('T3_SRC', 'T3_VEL', 'T3_PULLDIR', 'T3_MATCH', 'T3_PLX', 'T3_QMEM',
           'T3_MOCKMULT'):
    if _k in os.environ:
        sys.exit(f"stage 4QE extra is EDR3 only: unset {_k} and run again")
if os.environ.get('T3_ROT', '') != '':
    sys.exit("stage 4QE extra starts with the switch off: unset T3_ROT")

from astropy.io import fits  # noqa: E402
from scipy.stats import binom, norm, poisson  # noqa: E402
import dr4_t3_loader as LDR  # noqa: E402
import dr4_t3_clean as CL  # noqa: E402   (cgb, CGB21, PMK)
import dr4_t3_label_split as LS  # noqa: E402   (ratio, ratio_pair)

OUT = 'data/stage4qe_extra.txt'
F_4QB = 'data/stage4qb_rotation.txt'
F_MF = 'data/stage4qe_modelfree.txt'
F_7KA = 'data/stage7ka_median.txt'
# the forward median of the model as it stands (runs of
# calcs/stage4qe_gpu_runs.sh): the stored output above was written on
# 2026-10-11 with the noise term of the model's selection ceiling at 1.4142
# sigma; the model has had 2.0 since that evening, and the stored output is
# not reproduced by it (data/stage4qe_gpu_reads.txt). The numbers of the
# paper as printed are checked against the stored output; the corrected
# values are taken from the present model.
F_7KA_OFF = 'data/stage7ka_median_off4qe.txt'   # correction off
F_7KA_ROT = 'data/stage7ka_median_rot4qe.txt'   # cells of the corrected fits
F_11G = 'data/stage11g_censusmatched.txt'
F_7L = 'data/stage7l_step.txt'
F_MASK = 'data/stage7l_cookmask.npy'
F_8KB = 'data/stage8kb_nss.txt'
F_FIG = 'data/paper1_figs.txt'
F_CLEAN = 'data/dr4_t3_clean.txt'
F_LEDGER = 'LEDGER.csv'
STORED = [F_4QB, F_MF, F_7KA, F_7KA_OFF, F_7KA_ROT, F_11G, F_7L, F_MASK,
          F_8KB, F_FIG, F_CLEAN, F_LEDGER]

CHK, NFAIL = [], [0]
B1, B2, B3, B4, B5 = [], [], [], [], []


def check(name, good, a, b):
    CHK.append(f"{'PASS' if good else 'FAIL'}  {name}: {a} | {b}")
    print(CHK[-1], flush=True)
    if not good:
        NFAIL[0] += 1


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for blk in iter(lambda: f.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


def text(path):
    with open(path, encoding='utf-8-sig') as f:
        return f.read().replace('\r\n', '\n')


SHA0 = {p: sha(p) for p in STORED}

# ===========================================================================
# 0. the pairs, with the switch off and on (the one loader)
# ===========================================================================
d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
f8 = lambda k: np.asarray(d[k], dtype=np.float64)  # noqa: E731


def arrays(rot, pm=None):
    """the loader's block with T3_ROT unset (rot False) or '1' (rot True);
    pm = proper motions to use in place of the catalogue's"""
    old = os.environ.get('T3_ROT')
    if rot:
        os.environ['T3_ROT'] = '1'
    else:
        os.environ.pop('T3_ROT', None)
    try:
        return LDR._arrays(d, pm=pm)
    finally:
        if old is None:
            os.environ.pop('T3_ROT', None)
        else:
            os.environ['T3_ROT'] = old


def t3(rot):
    old = os.environ.get('T3_ROT')
    if rot:
        os.environ['T3_ROT'] = '1'
    else:
        os.environ.pop('T3_ROT', None)
    try:
        return LDR.t3_load('edr3', 'scale:1', d=d)
    finally:
        if old is None:
            os.environ.pop('T3_ROT', None)
        else:
            os.environ['T3_ROT'] = old


A0, A1 = arrays(False), arrays(True)
T0, T1 = t3(False), t3(True)
ok = A0['ok']
NP = int(ok.sum())
s_d, Mt = A0['s_d'], A0['Mtot_d']
V0, G0 = A0['vt_d'], A0['gam_d']
V1, G1 = A1['vt_d'], A1['gam_d']
sid1 = np.asarray(d['source_id1']).astype(np.int64)[ok]
sid2 = np.asarray(d['source_id2']).astype(np.int64)[ok]
ANCH = (s_d >= 0.2) & (s_d < 2)
WIDE = (s_d >= 6) & (s_d < 30)

check("the loader's block and its public entry t3_load give the same pairs "
      "and velocities, switch off and on",
      NP == 14071 and np.array_equal(A1['ok'], ok)
      and np.array_equal(T0['ok'], ok) and np.array_equal(T1['ok'], ok)
      and np.array_equal(T0['vt_d'], V0) and np.array_equal(T1['vt_d'], V1)
      and np.array_equal(T0['gam_d'], G0) and np.array_equal(T1['gam_d'], G1)
      and A0['rot'] is False and A1['rot'] is True,
      f"kept pairs {NP}, switch flags {A0['rot']} and {A1['rot']}",
      "expected 14071, False and True, equal arrays")


def census(v, g, s=None):
    """(band, overshoot) at s >= 6 kAU, then at all separations, angle >= 75
    deg; band [1.414, 1.67), overshoot [1.67, 2.2)"""
    s = s_d if s is None else s
    t, w = g >= 75, s >= 6
    b = (v >= 1.414) & (v < 1.67)
    o = (v >= 1.67) & (v < 2.2)
    return (int((t & w & b).sum()), int((t & w & o).sum()),
            int((t & b).sum()), int((t & o).sum()))


def perbin(v, g):
    t = g >= 75
    out = []
    for lo, hi in LDR.SBINS:
        m = t & (s_d >= lo) & (s_d < hi)
        out.append((int((m & (v >= 1.414) & (v < 1.67)).sum()),
                    int((m & (v >= 1.67) & (v < 2.2)).sum())))
    return out


def klass(v, g):
    if g < 75:
        return 'angle<75'
    return ('below' if v < 1.414 else 'band' if v < 1.67
            else 'overshoot' if v < 2.2 else 'beyond')


def fig_ci(v, n=2000):
    """the figure script's own draw (calcs/paper1_figures.py L148-156): seed
    11, n resamples of the wide and of the close pairs, 16 and 84 percent"""
    rng = np.random.default_rng(11)
    iw, inn = np.where(WIDE)[0], np.where(ANCH)[0]
    reps = []
    for _ in range(n):
        rw = v[rng.choice(iw, len(iw))]
        rn = v[rng.choice(inn, len(inn))]
        reps.append(np.median(rw)/np.median(rn))
    lo, hi = np.percentile(reps, [16, 84])
    return float(np.median(v[WIDE])/np.median(v[ANCH])), lo, hi


R0 = float(np.median(V0[WIDE])/np.median(V0[ANCH]))
R1 = float(np.median(V1[WIDE])/np.median(V1[ANCH]))
rp = LS.ratio_pair(V0, V1, ANCH, WIDE)
m4qb = re.search(r"^  vt\s+(\S+ \(\S+\))\s+(\S+ \(\S+\))$", text(F_4QB), re.M)
check("ratio of medians 6-30 over 0.2-2 kAU, switch off then on, with stage "
      "4QB's draw (seed 11, 400 resamples each, 68%), against "
      f"{F_4QB} line 37",
      m4qb is not None and rp == (m4qb.group(1), m4qb.group(2)),
      f"stored {m4qb.group(1)} and {m4qb.group(2)}" if m4qb else "not found",
      f"here {rp[0]} and {rp[1]}")
FC0, FC1 = fig_ci(V0), fig_ci(V1)
sfig = lambda c: f"{c[0]:.4f} [{c[1]:.3f}, {c[2]:.3f}]"  # noqa: E731
mfig = re.search(r"G-F1 anchor regression: B\(all\) = (\S+) vs .*68% CI "
                 r"(\[[^\]]+\])", text(F_FIG))
check("P67/P84 the same ratio with the figure script's draw (seed 11, 2000 "
      f"resamples), switch off, against {F_FIG} line 12",
      mfig is not None and sfig(FC0) == f"{mfig.group(1)} {mfig.group(2)}",
      f"stored {mfig.group(1)} {mfig.group(2)}" if mfig else "not found",
      f"here {sfig(FC0)}")
check("the same with the switch on, against the value of the first "
      f"derivation ({F_MF}, row P84)",
      f"[{FC0[1]:.3f}, {FC0[2]:.3f}] -> [{FC1[1]:.3f}, {FC1[2]:.3f}]"
      in text(F_MF) and f"{R1:.4f}" == '1.0600',
      "stored 1.0600 with [1.051, 1.102] -> [1.038, 1.082]",
      f"here {sfig(FC1)}")
C0, C1 = census(V0, G0), census(V1, G1)
m11 = re.search(r"s >= 6 kAU \(census range\): band (\d+), overshoot (\d+)"
                r"\s+\| all separations: band (\d+), overshoot (\d+)",
                text(F_11G))
check("P73/P76 census (band, overshoot) at s >= 6 kAU and at all "
      f"separations, switch off, against {F_11G} line 10",
      m11 is not None and C0 == tuple(int(x) for x in m11.groups())
      and C0 == (9, 2, 39, 23),
      f"stored {tuple(int(x) for x in m11.groups())}" if m11 else "not found",
      f"here {C0}")
check("the same with the switch on, against the first derivation "
      f"({F_MF}, rows P73 and P76: 8, 2, 37, 23)",
      C1 == (8, 2, 37, 23) and "loader arrays (8, 2, 37, 23)" in text(F_MF),
      "stored (8, 2, 37, 23)", f"here {C1}")
NB0, NB1 = C0[0], C1[0]

# ===========================================================================
# 2. the bright-star frame of EDR3 (function and table of the script of
#    2026-12-11, imported)
# ===========================================================================
pm0 = {k: f8(k) for k in CL.PMK}
Ap = arrays(True, pm0)
check("frame correction, identity point: the loader fed the catalogue's own "
      "proper motions through its argument pm gives the velocities and "
      "angles of T3_ROT=1 (mark: equal in every bit)",
      np.array_equal(Ap['vt_d'], V1) and np.array_equal(Ap['gam_d'], G1)
      and np.array_equal(Ap['ok'], ok),
      f"largest |velocity difference| "
      f"{float(np.max(np.abs(Ap['vt_d'] - V1))):.1e}, largest |angle "
      f"difference| {float(np.max(np.abs(Ap['gam_d'] - G1))):.1e} deg",
      "mark 0 and 0")
gmag = (f8('phot_g_mean_mag1'), f8('phot_g_mean_mag2'))
cor = tuple(CL.cgb(f8('ra' + c), f8('dec' + c), gmag[j])
            for j, c in ((0, '1'), (1, '2')))


def frame_arrays(scale=1.0):
    pmc = {k: v.copy() for k, v in pm0.items()}
    for j, c in ((0, '1'), (1, '2')):
        pmc['pmra' + c] -= scale*cor[j][0]
        pmc['pmdec' + c] -= scale*cor[j][1]
    return arrays(True, pmc)


Ac = frame_arrays(1.0)
VC, GC = Ac['vt_d'], Ac['gam_d']
br = (gmag[0][ok] < 13.0, gmag[1][ok] < 13.0)
CLS = [('both stars at G of 13 or fainter', ~br[0] & ~br[1]),
       ('both brighter than 13', br[0] & br[1]),
       ('one of each', br[0] ^ br[1])]
check("frame correction: zero for every star at G of 13 or fainter, and the "
      "pairs of two such stars keep their velocity in every bit",
      all(np.all(cor[j][i][ok][~br[j]] == 0.0) for j in (0, 1)
          for i in (0, 1))
      and np.array_equal(VC[CLS[0][1]], V1[CLS[0][1]])
      and np.array_equal(Ac['ok'], ok),
      f"pairs of two faint stars {int(CLS[0][1].sum())}, largest |velocity "
      f"difference| among them "
      f"{float(np.max(np.abs(VC[CLS[0][1]] - V1[CLS[0][1]]))):.1e}",
      "mark 0")
# regression against the record of 2026-12-11 (14,070 pairs matched to DR4,
# one pair fewer than here): the classes that hold the same pairs must give
# the record's strings (EDR3 velocities, same recipe, same order)
tcl = text(F_CLEAN)
rec, mine, same = {}, {}, []
for nm, g in CLS:
    mm = re.search(r"^  " + re.escape(nm) + r"\s+(\d+)\s+(\d+) \| (\S+ \(\S+\))"
                   r" \| (\S+ \(\S+\))$", tcl, re.M)
    rec[nm] = (int(mm.group(1)), int(mm.group(2)), mm.group(3), mm.group(4))
    mine[nm] = (int((g & ANCH).sum()), int((g & WIDE).sum()),
                LS.ratio(V1, g & ANCH, g & WIDE)[1],
                LS.ratio(VC, g & ANCH, g & WIDE)[1])
    same.append(rec[nm] == mine[nm])
dn = [(mine[nm][0] - rec[nm][0], mine[nm][1] - rec[nm][1]) for nm, _ in CLS]
check("frame correction against the record of 2026-12-11 "
      f"({F_CLEAN} lines 95-97; its sample is the 14,070 pairs matched to "
      "DR4, velocities from EDR3): the two brightness classes that hold the "
      "same pairs here give the record's ratios and intervals without and "
      "with the correction in every printed digit; the third differs by the "
      "one pair (mark: two classes equal, one pair more in the third)",
      sum(same) == 2 and sorted(dn) == [(0, 0), (0, 0), (1, 0)],
      "; ".join(f"{nm}: record {rec[nm][0]}/{rec[nm][1]} {rec[nm][2]} | "
                f"{rec[nm][3]}" for nm, _ in CLS),
      "; ".join(f"{nm}: here {mine[nm][0]}/{mine[nm][1]} {mine[nm][2]} | "
                f"{mine[nm][3]}" for nm, _ in CLS))

RC = float(np.median(VC[WIDE])/np.median(VC[ANCH]))
FCC = fig_ci(VC)
CC = census(VC, GC)
rng = np.random.default_rng(11)
iw_, in_ = np.where(WIDE)[0], np.where(ANCH)[0]
dd = []
for _ in range(2000):
    a_, b_ = rng.choice(iw_, len(iw_)), rng.choice(in_, len(in_))
    dd.append(np.median(VC[a_])/np.median(VC[b_])
              - np.median(V1[a_])/np.median(V1[b_]))
dlo, dhi = np.percentile(dd, [16, 84])
kk = 4.74047/A0['plx'][ok]
vs = 0.9417*np.sqrt(Mt/s_d)
dfr = kk*np.hypot((cor[1][0] - cor[0][0])[ok], (cor[1][1] - cor[0][1])[ok])/vs

src_cl = text('calcs/dr4_t3_clean.py').split('\n')
cite = ' '.join(x.lstrip('# ').strip() for x in src_cl[46:48])
B2.append("2. THE BRIGHT-STAR FRAME OF EDR3 (not applied in the paper; "
          f"{NP} pairs, T3_ROT=1 in both columns)")
B2.append("Formula and constants: function cgb and table CGB21 of "
          "calcs/dr4_t3_clean.py (the script of 2026-12-11), imported. That "
          f"script cites them as: \"{cite}\". The function describes itself "
          "as: \"" + ' '.join(CL.cgb.__doc__.split()) + "\". No other source "
          "is used here and the table was not compared with the publication "
          "again.")
B2.append("The correction is subtracted from pmra and pmdec of each star "
          "brighter than 13 before the difference of the two stars is "
          "formed (through the loader's argument pm, so the removed turn of "
          "the axes is computed from the same proper motions).")
B2.append(f"  stars of the kept pairs brighter than G = 13: "
          f"{int(br[0].sum()) + int(br[1].sum())} of {2*NP}; pairs: "
          + '; '.join(f"{nm} {int(g.sum())}" for nm, g in CLS))
B2.append("  quantity | without the frame correction | with it")
B2.append(f"  ratio of medians 6-30 over 0.2-2 kAU | {R1:.4f} | {RC:.4f} | "
          f"difference {RC - R1:+.4f}")
B2.append(f"    68% interval, the figure's draw (seed 11, 2000 resamples) | "
          f"[{FC1[1]:.3f}, {FC1[2]:.3f}] | [{FCC[1]:.3f}, {FCC[2]:.3f}]")
B2.append(f"    68% interval, the record's draw (seed 11, 400 resamples) | "
          f"{LS.ratio(V1, ANCH, WIDE)[1]} | {LS.ratio(VC, ANCH, WIDE)[1]}")
B2.append(f"    difference of the two ratios on the same resamples (seed 11, "
          f"2000): median {float(np.median(dd)):+.4f}, 16 to 84 percent "
          f"{dlo:+.4f} to {dhi:+.4f}; share of resamples with a difference "
          f"above zero {float(np.mean(np.array(dd) > 0)):.2f}")
for nm, m in (('0.2-2', ANCH), ('2-6', (s_d >= 2) & (s_d < 6)),
              ('6-20', (s_d >= 6) & (s_d < 20)),
              ('20-50', (s_d >= 20) & (s_d < 50)), ('6-30', WIDE)):
    B2.append(f"  median velocity, {nm:>5} kAU ({int(m.sum()):5d} pairs) | "
              f"{np.median(V1[m]):.4f} | {np.median(VC[m]):.4f}")
B2.append(f"  census at s >= 6 kAU, angle >= 75 deg: (band, overshoot) | "
          f"{C1[:2]} | {CC[:2]}")
B2.append(f"  census at all separations: (band, overshoot) | {C1[2:]} | "
          f"{CC[2:]}")
B2.append(f"  per bin 0.2-2, 2-6, 6-20, 20-50 kAU: (band, overshoot) | "
          f"{perbin(V1, G1)} | {perbin(VC, GC)}")
B2.append(f"  pairs beyond 2.2 at s >= 6 kAU, angle >= 75 deg | "
          f"{int(((s_d >= 6) & (G1 >= 75) & (V1 >= 2.2)).sum())} | "
          f"{int(((s_d >= 6) & (GC >= 75) & (VC >= 2.2)).sum())}")
FRAME_CEN = (C1[:2], CC[:2])
k1 = np.array([klass(V1[i], G1[i]) for i in range(NP)])
kc = np.array([klass(VC[i], GC[i]) for i in range(NP)])
big = np.isin(k1, ('band', 'overshoot', 'beyond')) \
    | np.isin(kc, ('band', 'overshoot', 'beyond'))
mv = np.where((k1 != kc) & big & (s_d >= 6))[0]
B2.append(f"  pairs at s >= 6 kAU that change class and are in the band or "
          f"above it before or after: {len(mv)}")
for i in mv:
    B2.append(f"    {sid1[i]} {sid2[i]}  s {s_d[i]:6.2f} kAU  G "
              f"{gmag[0][ok][i]:.2f}, {gmag[1][ok][i]:.2f}  v {V1[i]:.4f} -> "
              f"{VC[i]:.4f}  angle {G1[i]:5.2f} -> {GC[i]:5.2f} deg  "
              f"{k1[i]} -> {kc[i]}")
mva = np.where((k1 != kc) & big & (s_d < 6))[0]
B2.append(f"  the same below 6 kAU: {len(mva)}"
          + (' (' + '; '.join(f"s {s_d[i]:.2f} kAU v {V1[i]:.4f} -> "
                              f"{VC[i]:.4f} angle {G1[i]:.2f} -> {GC[i]:.2f} "
                              f"{k1[i]} -> {kc[i]}" for i in mva) + ')'
             if len(mva) else ''))
inb = (s_d >= 6) & (G1 >= 75) & (V1 >= 1.414) & (V1 < 2.2)
B2.append("  the band and overshoot pairs of the census, each: "
          + '; '.join(f"s {s_d[i]:.2f} kAU v {V1[i]:.4f} -> {VC[i]:.4f} "
                      f"angle {G1[i]:.2f} -> {GC[i]:.2f}"
                      for i in np.where(inb)[0]))
B2.append("  size of the correction (difference of the two stars' "
          "corrections over the pair's velocity scale): bin | median | 84% "
          "| largest")
for lo, hi in LDR.SBINS:
    m = (s_d >= lo) & (s_d < hi)
    q = np.percentile(dfr[m], [50, 84])
    B2.append(f"    {lo:>4}-{hi:<4} kAU | {q[0]:.4f} | {q[1]:.4f} | "
              f"{dfr[m].max():.4f}")
B2.append("  the correction scaled by a factor (information; the ratio of "
          "medians is not a smooth function of it): factor | ratio | census "
          "(band, overshoot) at s >= 6 kAU | at all separations")
for sc in (0.0, 0.5, 1.0, 1.5, 2.0):
    As = Ac if sc == 1.0 else Ap if sc == 0.0 else frame_arrays(sc)
    cs = census(As['vt_d'], As['gam_d'])
    B2.append(f"    {sc:.1f} | "
              f"{np.median(As['vt_d'][WIDE])/np.median(As['vt_d'][ANCH]):.4f}"
              f" | {cs[:2]} | {cs[2:]}")
B2.append("  on record for comparison (14,070 pairs matched to DR4, EDR3 "
          f"velocities, {F_CLEAN} line 93): "
          + re.search(r"^  all kept pairs\s+\d+\s+\d+ \| (.*)$", tcl,
                      re.M).group(1).replace(' | ', ' -> '))

# ===========================================================================
# 3. the presence test of stage 4QB at 20-50 kAU
# ===========================================================================
spx_a, spy_a = LDR._triad_turn(d, d)
spx, spy = spx_a[ok], spy_a[ok]
sp = np.hypot(spx, spy)
# ---- the uncorrected relative proper motion: lines of
# ---- calcs/stage4qb_rotation.py (L76-L98), themselves the loader's
cn = list(d.columns.names)


def pick(*names):
    for n in names:
        if n in cn:
            return np.asarray(d[n], dtype=np.float64)
    raise KeyError(names)


ra1, de1, ra2, de2 = f8('ra1'), f8('dec1'), f8('ra2'), f8('dec2')
pa1, pd1, pa2, pd2 = f8('pmra1'), f8('pmdec1'), f8('pmra2'), f8('pmdec2')
plx = 0.5*(f8('parallax1') + f8('parallax2'))
dec_m = np.deg2rad(0.5*(de1 + de2))
dra = (ra2 - ra1 + 180.0) % 360.0 - 180.0
sx_ = dra*np.cos(dec_m); sy_ = de2 - de1
sn_ = np.maximum(np.hypot(sx_, sy_), 1e-12)
sux_, suy_ = sx_/sn_, sy_/sn_
r1_ = pick('radial_velocity1', 'dr2_radial_velocity1', 'rv1')
r2_ = pick('radial_velocity2', 'dr2_radial_velocity2', 'rv2')
er1_ = pick('radial_velocity_error1', 'dr2_radial_velocity_error1')
er2_ = pick('radial_velocity_error2', 'dr2_radial_velocity_error2')
h1_, h2_ = np.isfinite(r1_), np.isfinite(r2_)
w1_ = np.where(h1_, 1.0/np.maximum(er1_, 0.5)**2, 0.0)
w2_ = np.where(h2_, 1.0/np.maximum(er2_, 0.5)**2, 0.0)
rvs_ = (np.where(h1_, r1_, 0.0)*w1_ + np.where(h2_, r2_, 0.0)*w2_) \
    / np.maximum(w1_ + w2_, 1e-12)
th_ = f8('sep_AU')/(2.06265e8/plx)
pmcor_ = rvs_*th_*plx/4.74047
vx = pa2 - pa1 + pmcor_*sux_
vy = pd2 - pd1 + pmcor_*suy_
k = 4.74047/plx[ok]
vxo, vyo = vx[ok], vy[ok]
vxc, vyc = vxo - spx, vyo - spy
kap = k*sp/vs
g1_ = float(np.max(np.abs(k*np.hypot(vxo, vyo)/vs - V0)))
g4_ = float(np.max(np.abs(k*np.hypot(vxc, vyc)/vs - V1)))
check("presence test, the relative proper motion used: its velocity equals "
      "the loader's with the switch off (stage 4QB gate G1, mark 0), and "
      "with the loader's own removed term subtracted equals the loader's "
      "with T3_ROT=1 (gate G4, mark 1e-12)",
      g1_ == 0.0 and g4_ <= 1e-12,
      f"largest |difference| off {g1_:.3e}, on {g4_:.3e}",
      "stage 4QB printed 0.000e+00 and 6.661e-16")


def slope_ci(m, rng_, n=400):
    """stage 4QB's slope through the origin of the relative proper motion
    along the predicted direction on the predicted size, before and after
    the correction, with its bootstrap (same resamples for both)"""
    x = sp[m]
    yb = (vxo[m]*spx[m] + vyo[m]*spy[m])/sp[m]
    ya = (vxc[m]*spx[m] + vyc[m]*spy[m])/sp[m]
    sl = [np.sum(x*y)/np.sum(x*x) for y in (yb, ya)]
    bs = [[], []]
    for _ in range(n):
        i = rng_.integers(0, x.size, x.size)
        for j, y in enumerate((yb, ya)):
            bs[j].append(np.sum(x[i]*y[i])/np.sum(x[i]*x[i]))
    return [(sl[j], *np.percentile(bs[j], [16, 84])) for j in (0, 1)], bs


rng1 = np.random.default_rng(1)
mine4 = []
for lo, hi in ((6, 50),) + tuple(LDR.SBINS):
    m = (s_d >= lo) & (s_d < hi) & (sp > 0)
    ((b0, b0l, b0h), (a0, a0l, a0h)), _ = slope_ci(m, rng1)
    tag = 'GATE' if (lo, hi) == (6, 50) else 'info'
    x2 = np.sort(sp[m]**2)
    mine4.append(f"  {lo:>4}-{hi:<4} kAU ({tag}) pairs {int(m.sum()):5d}: "
                 f"before {b0:+.3f} ({b0l:+.3f} to {b0h:+.3f}), after "
                 f"{a0:+.3f} ({a0l:+.3f} to {a0h:+.3f}); the 5 largest "
                 f"predicted terms carry {x2[-5:].sum()/x2.sum():.2f} of the "
                 f"sum of squares")
st4 = text(F_4QB).split('\n')[14:19]
check(f"presence test of stage 4QB, all five ranges in its own order and "
      f"with its own stream (seed 1, 400 resamples), against {F_4QB} lines "
      f"15-19",
      mine4 == st4, f"stored 5 lines, the last: {st4[-1].strip()}",
      f"equal {sum(a == b for a, b in zip(mine4, st4))} of 5; here the last: "
      f"{mine4[-1].strip()}")

M4 = (s_d >= 20) & (s_d < 50) & (sp > 0)
i4 = np.where(M4)[0]
lev = sp[i4]**2/np.sum(sp[i4]**2)
top = i4[np.argsort(-lev)][:5]
topl = np.sort(lev)[::-1][:5]
yb_all = (vxo*spx + vyo*spy)/np.maximum(sp, 1e-30)


def variant(drop, n, seed=1):
    m = M4.copy()
    m[list(drop)] = False
    r, bs = slope_ci(m, np.random.default_rng(seed), n)
    p95 = np.percentile(bs[1], [2.5, 97.5])
    neg = float(np.mean(np.array(bs[1]) < 0))
    return int(m.sum()), r, p95, neg


B3.append("3. THE PRESENCE TEST OF STAGE 4QB AT 20-50 kAU, AND THE PAIRS THAT "
          "CARRY IT")
B3.append("Slope through the origin of (relative proper motion along the "
          "predicted direction of the removed term) on (its predicted size): "
          "1 = term present, 0 = absent. After the correction the slope is "
          "the one before minus 1 exactly, in every resample. Leverage of a "
          "pair = its predicted size squared over the sum of squares in the "
          "bin.")
B3.append(f"  as stored (stage 4QB's stream, the fifth range drawn): "
          f"{mine4[-1].strip()}")
B3.append("  the five pairs of largest leverage (ids | s | leverage | "
          "removed term over the velocity scale | observed along the "
          "predicted direction over predicted, before | v before -> after | "
          "angle before -> after | class at s >= 6 kAU before -> after):")
for j, i in enumerate(top):
    B3.append(f"    {j + 1}. {sid1[i]} {sid2[i]} | {s_d[i]:.2f} kAU | "
              f"{topl[j]:.3f} | {kap[i]:.3f} | {yb_all[i]/sp[i]:+.2f} | "
              f"{V0[i]:.4f} -> {V1[i]:.4f} | {G0[i]:.2f} -> {G1[i]:.2f} deg "
              f"| {klass(V0[i], G0[i])} -> {klass(V1[i], G1[i])}")
B3.append(f"  leverage of the five together: {topl.sum():.3f}; of the other "
          f"{len(i4) - 5} pairs together: {1 - topl.sum():.3f}")
B3.append("  pairs left out | pairs | slope before (68%) | slope after "
          "(68%), seed 1, 400 resamples, a fresh stream per row | slope "
          "after, 10000 resamples: 68% | 95% | share of resamples below zero")
VAR = [('none', [])] + [(f"pair {j + 1}", [top[j]]) for j in range(5)] \
    + [('all five', list(top))]
VRES = {}
for nm, drop in VAR:
    n_, r4, _, _ = variant(drop, 400)
    _, rL, p95, neg = variant(drop, 10000)
    VRES[nm] = (r4, rL, p95, neg)
    B3.append(f"    {nm:<8} | {n_} | {r4[0][0]:+.3f} ({r4[0][1]:+.3f} to "
              f"{r4[0][2]:+.3f}) | {r4[1][0]:+.3f} ({r4[1][1]:+.3f} to "
              f"{r4[1][2]:+.3f}) | {rL[1][1]:+.3f} to {rL[1][2]:+.3f} | "
              f"{p95[0]:+.3f} to {p95[1]:+.3f} | {neg:.2f}")
B3.append("  change of the slope when a pair is left out (it is the same "
          "before and after the correction): "
          + '; '.join(f"{nm} {VRES[nm][0][1][0] - VRES['none'][0][1][0]:+.3f}"
                      for nm, _ in VAR[1:]))
B3.append("  the same question without the weighting (pairs of the bin whose "
          "removed term exceeds a share of the velocity scale: observed "
          "along the predicted direction over predicted, before the "
          "correction, 16% / median / 84%; 1 = present):")
for thr in (0.05, 0.1, 0.2, 0.5):
    mk = M4 & (kap > thr)
    if mk.sum() >= 5:
        q = np.percentile(yb_all[mk]/sp[mk], [16, 50, 84])
        B3.append(f"    above {thr:.2f}: {int(mk.sum()):3d} pairs: "
                  f"{q[0]:+.2f} / {q[1]:+.2f} / {q[2]:+.2f}")
    else:
        B3.append(f"    above {thr:.2f}: {int(mk.sum())} pairs, not printed")
m20 = (s_d >= 20) & (s_d < 50)
no5 = m20.copy()
no5[list(top)] = False
cen20 = lambda v, g, m: (  # noqa: E731
    int((m & (g >= 75) & (v >= 1.414) & (v < 1.67)).sum()),
    int((m & (g >= 75) & (v >= 1.67) & (v < 2.2)).sum()))
B3.append(f"  census at 20-50 kAU (band, overshoot), before -> after: all "
          f"{int(m20.sum())} pairs {cen20(V0, G0, m20)} -> "
          f"{cen20(V1, G1, m20)}; without the five "
          f"{cen20(V0, G0, no5)} -> {cen20(V1, G1, no5)}")

# ===========================================================================
# 5. the three pairs at 20-50 kAU that leave the census
# ===========================================================================
band0 = (s_d >= 6) & (G0 >= 75) & (V0 >= 1.414) & (V0 < 1.67)
band1 = (s_d >= 6) & (G1 >= 75) & (V1 >= 1.414) & (V1 < 1.67)
three = np.where(band0 & ~band1 & (s_d >= 20))[0]
three = three[np.argsort(s_d[three])]
tmf = text(F_MF)
l3 = [f"  {sid1[i]} {sid2[i]}  s {s_d[i]:6.2f} kAU  v {V0[i]:.4f} -> "
      f"{V1[i]:.4f}  angle {G0[i]:5.2f} -> {G1[i]:5.2f} deg  "
      f"{klass(V0[i], G0[i])} -> {klass(V1[i], G1[i])}  turn/scale "
      f"{kap[i]:.3f}" for i in three]
check("the three pairs at 20-50 kAU that leave the band: ids, separation, "
      "velocity, angle and removed term over the velocity scale, against "
      f"the first derivation ({F_MF} lines 168-170)",
      len(three) == 3 and all(x in tmf for x in l3),
      "stored 3 lines", f"equal {sum(x in tmf for x in l3)} of {len(l3)}")
rank = {int(i): int(np.where(i4[np.argsort(-lev)] == i)[0][0]) + 1
        for i in three}
thq = (f8('sep_AU')/(2.06265e8/plx))[ok]*206264.806
pmm = 0.5*np.hypot(pa1 + pa2, pd1 + pd2)[ok]
B5.append("5. THE THREE PAIRS AT 20-50 kAU THAT LEAVE THE CENSUS")
B5.append("v = scaled velocity, angle = between velocity and separation, "
          "before -> after the turn of the axes is removed; the census "
          "column asks for an angle of 75 deg or more and the band for v in "
          "[1.414, 1.67).")
for i in three:
    B5.append(f"  {sid1[i]} {sid2[i]}  s {s_d[i]:.2f} kAU")
    B5.append(f"    v {V0[i]:.4f} -> {V1[i]:.4f}; angle {G0[i]:.2f} -> "
              f"{G1[i]:.2f} deg; class {klass(V0[i], G0[i])} -> "
              f"{klass(V1[i], G1[i])}")
    B5.append(f"    removed term: {kap[i]:.3f} of the pair's velocity scale "
              f"({sp[i]:.4f} mas/yr = {k[i]*sp[i]:.4f} km/s; velocity scale "
              f"{vs[i]:.4f} km/s)")
    B5.append(f"    why it is large: angular separation {thq[i]:.0f} arcsec "
              f"({thq[i]/3600:.3f} deg), mean declination "
              f"{np.degrees(dec_m[ok][i]):+.2f} deg, proper motion "
              f"{pmm[i]:.1f} mas/yr, distance {1000.0/plx[ok][i]:.1f} pc")
    B5.append(f"    rank by leverage in the presence test of the bin: "
              f"{rank[int(i)]} of {len(i4)} (leverage "
              f"{sp[i]**2/np.sum(sp[i4]**2):.3f}); G {gmag[0][ok][i]:.2f}, "
              f"{gmag[1][ok][i]:.2f}; with the frame correction of block 2 "
              f"as well ({dfr[i]:.3f} of the velocity scale): v "
              f"{VC[i]:.4f}, angle {GC[i]:.2f} deg, class "
              f"{klass(VC[i], GC[i])}")
B5.append(f"  for comparison, the removed term over the velocity scale in "
          f"the bin ({int(m20.sum())} pairs): median "
          f"{np.median(kap[m20]):.4f}, 84% {np.percentile(kap[m20], 84):.4f}"
          f", 97.5% {np.percentile(kap[m20], 97.5):.4f}; pairs above 0.4: "
          f"{int((kap[m20] > 0.4).sum())}")
B5.append("  which of the two changes takes each pair out (in the order "
          "above): with the old angle and the new velocity the three would "
          "read "
          + ', '.join(klass(V1[i], G0[i]) for i in three)
          + "; with the new angle and the old velocity "
          + ', '.join(klass(V0[i], G1[i]) for i in three))

# ===========================================================================
# 4. the Cookson proxy selection and the fill value 1e20
# ===========================================================================
cook = np.load(F_MASK)
RM_AU = 7030.0
BA, BB = (0.05, 0.5), (1.0, 3.1)


def full(a):
    o = np.full(len(ok), np.nan)
    o[ok] = a
    return o


rrm = f8('sep_AU')/(RM_AU*np.sqrt(full(Mt)))
VF = {'off': full(V0), 'on': full(V1)}
rr1, rr2 = f8('dr2_radial_velocity1'), f8('dr2_radial_velocity2')
no1, no2 = np.abs(rr1) >= 1e19, np.abs(rr2) >= 1e19
none_, two_, one_ = no1 & no2, ~no1 & ~no2, no1 ^ no2


def cook_step(v, sel, n=400, seed=7, q=(16, 84)):
    """the data block of calcs/stage7l_step.py (L88-L96) on the velocity v
    and the pairs sel"""
    with np.errstate(invalid='ignore'):
        mA = sel & (rrm >= BA[0]) & (rrm < BA[1]) & (v < 2.5)
        mB = sel & (rrm >= BB[0]) & (rrm < BB[1]) & (v < 2.5)
    step = float(np.median(v[mB])/np.median(v[mA]))
    rng_ = np.random.default_rng(seed)
    va, vb = v[mA], v[mB]
    boots = [np.median(rng_.choice(vb, len(vb)))
             / np.median(rng_.choice(va, len(va))) for _ in range(n)]
    lo, hi = np.percentile(boots, q)
    return step, float(lo), float(hi), int(mA.sum()), int(mB.sum())


S_ALL = {m: cook_step(VF[m], cook) for m in ('off', 'on')}
line7l = (f"STAGE 7L L3: data step (cook mask, vt<2.5, r/rM {BB}/{BA}) = "
          f"{S_ALL['off'][0]:.3f} (68% CI {S_ALL['off'][1]:.3f}-"
          f"{S_ALL['off'][2]:.3f}; N = {S_ALL['off'][3]}/{S_ALL['off'][4]})")
st7l = text(F_7L).split('\n')[0]
check("P82 the stored selection: 1194 pairs, all among the kept pairs",
      int(cook.sum()) == 1194 and bool(np.all(ok[cook])),
      f"stored 1194 (N = 1194 in the paper)",
      f"here {int(cook.sum())}, all kept {bool(np.all(ok[cook]))}")
check("P82 step of the median velocity on the Cookson proxy selection, "
      f"switch off (seed 7, 400 resamples), against {F_7L} line 1",
      line7l == st7l and f"{S_ALL['off'][0]:.3f}" == '0.985',
      f"stored {st7l[st7l.index('= ') + 2:]}",
      f"here {line7l[line7l.index('= ') + 2:]}")
fmt = lambda s: f"{s[0]:.3f} ({s[1]:.3f}-{s[2]:.3f})"  # noqa: E731
check("P82 the same with the switch on, against the first derivation "
      f"({F_MF}, row P82: 0.996, 0.909-1.060 -> 0.904-1.055)",
      fmt(S_ALL['on']) == '0.996 (0.904-1.055)'
      and "| 0.985 | 0.985 | 0.996 | 0.909-1.060 -> 0.904-1.055" in tmf,
      "stored 0.996 (0.904-1.055)", f"here {fmt(S_ALL['on'])}")
with np.errstate(invalid='ignore'):
    stay = bool(np.all(VF['on'][cook] < 2.5))
n_none, n_two, n_one = (int((cook & x).sum()) for x in (none_, two_, one_))
check("the Cookson proxy selection: pairs with the fill value in both "
      "radial-velocity columns, with two catalogue values, with one, "
      f"against the first derivation ({F_MF} line 228: 589 and 605)",
      (n_none, n_two, n_one) == (589, 605, 0)
      and "589 -> 589 have the fill value 1e20 in BOTH" in tmf,
      "stored 589, 605", f"here {n_none}, {n_two}, {n_one}")
S_TWO = {m: cook_step(VF[m], cook & two_) for m in ('off', 'on')}
mm = re.search(r"the step is (\S+) \(N (\d+)/(\d+)\) -> (\S+) \(N (\d+)/(\d+)"
               r"\)", tmf)
check("the step on the pairs with two radial velocities, point values, "
      f"against the first derivation ({F_MF} line 228)",
      mm is not None
      and (f"{S_TWO['off'][0]:.3f}", str(S_TWO['off'][3]),
           str(S_TWO['off'][4]), f"{S_TWO['on'][0]:.3f}",
           str(S_TWO['on'][3]), str(S_TWO['on'][4])) == mm.groups(),
      f"stored {mm.group(1)} (N {mm.group(2)}/{mm.group(3)}) -> "
      f"{mm.group(4)} (N {mm.group(5)}/{mm.group(6)})" if mm else "not found",
      f"here {S_TWO['off'][0]:.3f} (N {S_TWO['off'][3]}/{S_TWO['off'][4]}) "
      f"-> {S_TWO['on'][0]:.3f} (N {S_TWO['on'][3]}/{S_TWO['on'][4]})")
src_ck = text('calcs/stage7l_cookmask.py').split('\n')
code_ok = (src_ck[45].strip() == "h1, h2 = np.isfinite(r1), np.isfinite(r2)"
           and "('both RVs finite', h1 & h2)," in src_ck[80]
           and "np.abs(np.where(h1, r1, 0)-np.where(h2, r2, 0)) < 10"
           in src_ck[81])
fin = bool(np.all(np.isfinite(rr1[cook & none_]))
           and np.all(np.isfinite(rr2[cook & none_]))
           and np.all(rr1[cook & none_] == rr2[cook & none_]))
check("how the fill value passes: lines 46, 81 and 82 of "
      "calcs/stage7l_cookmask.py read as quoted in block 4, and in the 589 "
      "pairs both columns are finite and equal",
      code_ok and fin, f"lines as quoted {code_ok}",
      f"both finite and equal in all {n_none}: {fin}")

B4.append("4. THE COOKSON PROXY SELECTION AND THE RADIAL VELOCITIES STORED AS "
          "1e20")
B4.append(f"  pairs of the selection: {int(cook.sum())}; with the fill value "
          f"{float(rr1[cook & none_].max()):.6e} in both radial-velocity "
          f"columns (no catalogue radial velocity for either star): {n_none};"
          f" with two catalogue radial velocities: {n_two}; with one: "
          f"{n_one}")
B4.append("  how the fill value passes the cuts (calcs/stage7l_cookmask.py): "
          "line 46 tests the two columns with np.isfinite, and 1e20 is "
          "finite; line 81 (the cut 'both RVs finite') therefore removes no "
          "pair; line 82 (the cut on the difference of the two radial "
          "velocities, below 10 km/s) sees 1e20 minus 1e20 = 0 for a pair "
          "with no radial velocity at all and keeps it, and removes a pair "
          "with one missing value. So the selection holds pairs with two "
          "radial velocities that agree within 10 km/s and pairs with none.")
B4.append("  the velocity cut of the selection (below 2.5) removes no "
          "selected pair on corrected velocities either: "
          f"{stay} (the first derivation, {F_MF} lines 227 and 229, found "
          "the same rows before and after)")
B4.append("  step = median velocity at 1.0 to 3.1 over median at 0.05 to 0.5 "
          "in normalized separation; 68% interval; N = pairs in the inner / "
          "outer range")
B4.append("  pairs | as printed | reproduced, switch off | corrected "
          "(T3_ROT=1) | corrected, 10000 resamples: 68% | 95%")
SUB = [('all of the selection (P82)', cook, '0.985 (0.909-1.060)'),
       ('with two radial velocities', cook & two_, 'not printed'),
       ('with no radial velocity', cook & none_, 'not printed')]
SRES = {}
for nm, sel, pr in SUB:
    a, b = cook_step(VF['off'], sel), cook_step(VF['on'], sel)
    c = cook_step(VF['on'], sel, n=10000)
    e = cook_step(VF['on'], sel, n=10000, q=(2.5, 97.5))
    SRES[nm] = (a, b, c, e)
    B4.append(f"    {nm} ({int(sel.sum())}) | {pr} | {fmt(a)}, N {a[3]}/"
              f"{a[4]} | {fmt(b)}, N {b[3]}/{b[4]} | {c[1]:.3f}-{c[2]:.3f} | "
              f"{e[1]:.3f}-{e[2]:.3f}")
B4.append("  (each row draws with seed 7; the 400-resample columns use the "
          "recipe of the paper's interval)")
a_, b_ = SRES['with two radial velocities'][1], S_ALL['on']
B4.append(f"  half-width of the 68% interval, corrected: all pairs "
          f"{(b_[2] - b_[1])/2:.3f}, pairs with two radial velocities "
          f"{(a_[2] - a_[1])/2:.3f}; the two subsets differ by "
          f"{SRES['with two radial velocities'][1][0] - SRES['with no radial velocity'][1][0]:+.3f}"
          f" in the corrected step")

# ===========================================================================
# 1. the numbers that were hand arithmetic
# ===========================================================================
H = 0.0005
def parse7(t7):
    S7 = {}
    for sd_, blk in re.findall(r"== seed (\d+) ==\n(.*?)(?=\n\n|\Z)", t7,
                               re.S):
        c_ = re.search(r"G0-iii scale-free control: R = ([\d.]+) nat / "
                       r"([\d.]+) rw", blk)
        b_ = re.search(r"G0-ii baseline noise:\s+R = ([\d.]+) nat / "
                       r"([\d.]+) rw", blk)
        n_ = re.search(r"^newton\s+alpha=0\.0 .*?: R = ([\d.]+) nat / "
                       r"([\d.]+) reweighted", blk, re.M)
        e_ = re.search(r"R_N \(reweighted\) = ([\d.]+) vs anchor ([\d.]+) "
                       r".*?unabsorbed excess = ([+-][\d.]+)", blk)
        # the lines of stage 4QE (corrected run only): unrounded values
        q_ = re.search(
            r"4QE seed \d+: data ratio ([\d.]+); model at the Newton-best "
            r"cell ([\d.]+) nat / ([\d.]+) reweighted; scale-free control "
            r"([\d.]+) nat; excess at reweighted face value \(data - model "
            r"reweighted\) = ([+-][\d.]+); excess after the scale-free "
            r"allowance \(data - model nat / control nat\) = ([+-][\d.]+); "
            r"share of the gap covered \(\(model reweighted - 1\)/\(data - "
            r"1\)\) = ([\d.]+)%", blk)
        S7[int(sd_)] = dict(c_nat=float(c_.group(1)), c_rw=float(c_.group(2)),
                            b_nat=float(b_.group(1)), b_rw=float(b_.group(2)),
                            n_nat=float(n_.group(1)), n_rw=float(n_.group(2)),
                            anchor=float(e_.group(2)), ex=e_.group(3),
                            q=[float(x) for x in q_.groups()] if q_ else None)
    return S7


S7 = parse7(text(F_7KA))           # stored (ceiling 1.4142; as printed)
S7O = parse7(text(F_7KA_OFF))      # present model, correction off
S7P = parse7(text(F_7KA_ROT))      # present model, cells of the corrected fits
SEEDS = sorted(S7)
D_OLD = S7[SEEDS[0]]['anchor']
D_NEW = float(f"{R1:.3f}")
rng2 = lambda v, f: f"{min(v):{f}} to {max(v):{f}}"  # noqa: E731

face = lambda D, s: D - s['n_rw']  # noqa: E731
allow = lambda D, s: D - s['n_nat']/s['c_nat']  # noqa: E731
share = lambda D, s: (s['n_rw'] - 1.0)/(D - 1.0)  # noqa: E731
face_br = lambda D, s: (D - (s['n_rw'] + H), D - (s['n_rw'] - H))  # noqa
allow_br = lambda D, s: (D - (s['n_nat'] + H)/(s['c_nat'] - H),  # noqa: E731
                         D - (s['n_nat'] - H)/(s['c_nat'] + H))
share_br = lambda D, s: ((s['n_rw'] - H - 1.0)/(D - 1.0),  # noqa: E731
                         (s['n_rw'] + H - 1.0)/(D - 1.0))


def both(fn, D, T=None):
    T = S7 if T is None else T
    return [fn(D, T[s]) for s in SEEDS]


def outer(fn, D):
    v = [x for s in SEEDS for x in fn(D, S7[s])]
    return min(v), max(v)


check(f"P70 the stored forward median ({F_7KA}): two realizations, data "
      "ratio 1.078, and its own printed excess is the data ratio minus the "
      "reweighted model ratio",
      SEEDS == [31, 101] and D_OLD == 1.078
      and all(f"{face(D_OLD, S7[s]):+.3f}" == S7[s]['ex'] for s in SEEDS),
      "stored " + ', '.join(S7[s]['ex'] for s in SEEDS),
      "here " + ', '.join(f"{face(D_OLD, S7[s]):+.3f}" for s in SEEDS))
f_old, f_sup, f_new = both(face, D_OLD), both(face, D_NEW), \
    both(face, D_NEW, S7P)
check("P70/P91 excess at reweighted face value, as printed +0.059 to 0.069 "
      "(data ratio as printed minus the stored reweighted model ratio)",
      rng2(f_old, '+.3f') == '+0.059 to +0.069', "printed +0.059 to +0.069",
      f"reproduced {rng2(f_old, '+.3f')}")
a_old, a_sup, a_new = both(allow, D_OLD), both(allow, D_NEW), \
    both(allow, D_NEW, S7P)
check("P70/P91 excess after the scale-free allowance, as printed +0.042 to "
      "0.046 (data ratio minus the model ratio divided by the model's "
      "scale-free control, both before the reweighting)",
      rng2(a_old, '+.3f') == '+0.042 to +0.046', "printed +0.042 to +0.046",
      f"reproduced {rng2(a_old, '+.3f')}")
s_old, s_sup, s_new = both(share, D_OLD), both(share, D_NEW), \
    both(share, D_NEW, S7P)
check("P70 share of the gap covered, as printed 12 to 24% ((reweighted "
      "model ratio minus 1) over (data ratio minus 1))",
      rng2([100*x for x in s_old], '.0f') == '12 to 24', "printed 12 to 24",
      f"reproduced {rng2([100*x for x in s_old], '.0f')}")
KEYS7 = ('n_nat', 'n_rw', 'c_nat', 'c_rw', 'b_nat', 'b_rw')
d7 = max(abs(S7P[s][k] - S7[s][k]) for s in SEEDS for k in ('n_nat', 'n_rw'))
check(f"P70 the forward median of the present model ({F_7KA_OFF}, "
      f"{F_7KA_ROT}; noise term of the selection ceiling 2.0 sigma): the "
      "Newton-best ratio and the controls are the same with the correction "
      "off and at the cells of the corrected fits (the cell did not move); "
      "against the stored output (1.4142 sigma) the controls are equal and "
      "the Newton-best ratios higher by at most 0.001",
      sorted(S7P) == SEEDS and sorted(S7O) == SEEDS
      and all(S7P[s][k] == S7O[s][k] for s in SEEDS for k in KEYS7)
      and all(S7P[s][k] == S7[s][k] for s in SEEDS
              for k in ('c_nat', 'c_rw', 'b_nat', 'b_rw'))
      and all(-1e-9 <= S7P[s][k] - S7[s][k] <= 0.001 + 1e-9 for s in SEEDS
              for k in ('n_nat', 'n_rw')) and d7 > 0,
      "stored " + ', '.join(f"{S7[s]['n_nat']:.3f} / {S7[s]['n_rw']:.3f}"
                            for s in SEEDS),
      "present " + ', '.join(f"{S7P[s]['n_nat']:.3f} / {S7P[s]['n_rw']:.3f}"
                             for s in SEEDS)
      + f"; largest difference {d7:.3f}")
U7 = {s: S7P[s]['q'] for s in SEEDS}
check("P70 the lines 4QE of the corrected run: its data ratio is the "
      "corrected ratio of this script, its unrounded model values print as "
      "its own lines, and its excess and share are the forms used here on "
      "those unrounded values",
      all(U7[s] is not None for s in SEEDS)
      and all(f"{U7[s][0]:.4f}" == f"{R1:.4f}"
              and f"{U7[s][1]:.3f}" == f"{S7P[s]['n_nat']:.3f}"
              and f"{U7[s][2]:.3f}" == f"{S7P[s]['n_rw']:.3f}"
              and f"{U7[s][3]:.3f}" == f"{S7P[s]['c_nat']:.3f}"
              and abs(U7[s][4] - (R1 - U7[s][2])) <= 6e-5
              and abs(U7[s][5] - (R1 - U7[s][1]/U7[s][3])) <= 6e-5
              and abs(U7[s][6] - 100*(U7[s][2] - 1)/(R1 - 1)) <= 0.06
              for s in SEEDS),
      "data ratio " + ', '.join(f"{U7[s][0]:.4f}" for s in SEEDS),
      "model " + ', '.join(f"{U7[s][1]:.6f} / {U7[s][2]:.6f}" for s in SEEDS))

# the candidate forms tried for the two numbers that the paper's sentence
# does not fix (all at the stored three decimals and the old data ratio)
CAND_A = [
    ("data minus (model / control), both before the reweighting",
     lambda D, s: D - s['n_nat']/s['c_nat']),
    ("data minus (model / control), both reweighted",
     lambda D, s: D - s['n_rw']/s['c_rw']),
    ("data minus (reweighted model / control before the reweighting)",
     lambda D, s: D - s['n_rw']/s['c_nat']),
    ("data minus model minus (1 minus control), both before the reweighting",
     lambda D, s: D - s['n_nat'] - (1.0 - s['c_nat'])),
    ("data minus reweighted model minus (1 minus control before the "
     "reweighting)", lambda D, s: D - s['n_rw'] - (1.0 - s['c_nat'])),
    ("data minus model minus (1 minus control), both reweighted",
     lambda D, s: D - s['n_rw'] - (1.0 - s['c_rw'])),
    ("(data times control) minus model, both before the reweighting",
     lambda D, s: D*s['c_nat'] - s['n_nat']),
]
CAND_S = [
    ("(reweighted model minus 1) over (data minus 1)",
     lambda D, s: (s['n_rw'] - 1.0)/(D - 1.0)),
    ("(model minus 1) over (data minus 1), before the reweighting",
     lambda D, s: (s['n_nat'] - 1.0)/(D - 1.0)),
    ("(reweighted model minus baseline) over (data minus baseline), "
     "baseline = the model's Newtonian ratio with baseline noise (the form "
     "of the superseded ledger row)",
     lambda D, s: (s['n_rw'] - s['b_rw'])/(D - s['b_rw'])),
    ("the same with baseline = the reweighted scale-free control",
     lambda D, s: (s['n_rw'] - s['c_rw'])/(D - s['c_rw'])),
]
hitA = [rng2(both(fn, D_OLD), '+.3f') == '+0.042 to +0.046'
        for _, fn in CAND_A]
hitS = [rng2([100*x for x in both(fn, D_OLD)], '.0f') == '12 to 24'
        for _, fn in CAND_S]
check("P70 the forms tried for the two numbers: exactly one reproduces "
      "each printed range at the stored three decimals, and it is the one "
      "used", hitA == [True] + [False]*6 and hitS == [True] + [False]*3,
      f"forms tried {len(CAND_A)} and {len(CAND_S)}",
      f"reproducing {sum(hitA)} and {sum(hitS)}")

# pre-correction forward median (before corrections 22 and 23), from the
# ledger row
led = None
with open(F_LEDGER, encoding='utf-8-sig', newline='') as f:
    for r in csv.reader(f):
        if r and r[0] == 'bin-7ka-median':
            led = ' '.join(r)
mled = re.search(r"R_N = ([\d.]+) \(seed 31\) / ([\d.]+) \(seed 101\) vs "
                 r"anchor ([\d.]+).*?unabsorbed excess \+([\d.]+)/\+([\d.]+)",
                 led or '')
pre_ok = mled is not None
if pre_ok:
    PRE_R = [float(mled.group(1)), float(mled.group(2))]
    PRE_D = float(mled.group(3))
    PRE_E = [float(mled.group(4)), float(mled.group(5))]
    half_old = [f_old[i]/PRE_E[i] for i in (0, 1)]
    half_new = [f_new[i]/PRE_E[i] for i in (0, 1)]
    pre_new = [D_NEW - PRE_R[i] for i in (0, 1)]
    half_alt = [f_new[i]/pre_new[i] for i in (0, 1)]
check("P70 'roughly half again its pre-correction size', face value: the "
      "excess as printed over the excess before corrections 22 and 23 "
      f"({F_LEDGER}, row bin-7ka-median: model 1.033 and 1.043 against "
      "1.078, excess +0.045 and +0.035); mark: both quotients between 1.4 "
      "and 1.7",
      pre_ok and PRE_E == [0.045, 0.035] and PRE_R == [1.033, 1.043]
      and all(1.4 <= x <= 1.7 for x in half_old),
      "printed 'roughly half again'",
      ("reproduced quotients " + ', '.join(f"{x:.2f}" for x in half_old))
      if pre_ok else "ledger row not found")

t11 = text(F_11G)
MAT = [(float(a), float(b), float(c), float(e)) for a, b, c, e in re.findall(
    r"MATCHED s>=6 \(PRIMARY\) landed\s+mu_band\s+([\d.]+) mu_hi\s+([\d.]+) "
    r"\| P_excess=P\(>=9\) ([\dEe.+-]+) P_deficit=P\(<=9\) [\dEe.+-]+ "
    r"P_cliff=P\(<=2\) ([\dEe.+-]+)", t11)]
BOO = [(law, float(al), float(mu), float(pe)) for law, al, mu, pe in
       re.findall(r"^\s+(simple|BE)\s+pinned a=(0\.5|1\.0) fc=0\.1\s+\(.*?\) "
                  r"mu_band\s+([\d.]+) mu_hi\s+[\d.]+ \| P_excess=P\(>=9\) "
                  r"([\dEe.+-]+)", t11, re.M)]
p_ge = lambda n, mu: float(poisson.sf(n - 1, mu))  # noqa: E731
p_le = lambda n, mu: float(poisson.cdf(n, mu))  # noqa: E731


def inside(stored, fn, n, mu):
    a, b = fn(n, mu - 0.005), fn(n, mu + 0.005)
    return min(a, b)*(1 - 1e-3) <= stored <= max(a, b)*(1 + 1e-3)


check(f"P75 the stored expectations of the fitted Newtonian cell ({F_11G}):"
      " 4.2 to 4.3 band and 3.4 to 3.5 overshoot pairs, and the stored "
      "probabilities of nine or more and of two or fewer lie in the range "
      "that the two decimals of the expectations allow",
      len(MAT) == 2
      and rng2([m[0] for m in MAT], '.1f') == '4.2 to 4.3'
      and rng2([m[1] for m in MAT], '.1f') in ('3.4 to 3.5', '3.3 to 3.5')
      and all(inside(m[2], p_ge, 9, m[0]) and inside(m[3], p_le, 2, m[1])
              for m in MAT),
      "stored " + '; '.join(f"{m[0]:.2f}: {m[2]:.3e}, {m[1]:.2f}: {m[3]:.3e}"
                            for m in MAT),
      "here " + '; '.join(f"{p_ge(9, m[0]):.3e}, {p_le(2, m[1]):.3e}"
                          for m in MAT))
P_OLD = [p_ge(NB0, m[0]) for m in MAT]
P_NEW = [p_ge(NB1, m[0]) for m in MAT]
check("P75 probability of nine or more as printed, 0.027 to 0.033",
      rng2(P_OLD, '.3f') == '0.027 to 0.033', "printed 0.027 to 0.033",
      f"reproduced {rng2(P_OLD, '.3f')} (at the stored expectations)")
Z_OLD = [float(norm.isf(p)) for p in P_OLD]
Z_NEW = [float(norm.isf(p)) for p in P_NEW]
Z2_OLD = [float(norm.isf(p/2)) for p in P_OLD]
Z2_NEW = [float(norm.isf(p/2)) for p in P_NEW]
check("P75 'about two standard deviations': the normal equivalent of the "
      "two probabilities, one-sided (mark: both round to 2)",
      all(f"{z:.0f}" == '2' for z in Z_OLD), "printed about two",
      f"reproduced {rng2(Z_OLD, '.2f')} one-sided "
      f"({rng2(Z2_OLD, '.2f')} two-sided)")
check(f"P75 the boosted cells at amplitudes 0.5 and 1 and companion "
      f"fraction 0.10 ({F_11G}): eight cells, expectations as printed 4.0 "
      "to 5.9, and each stored probability of nine or more lies in the "
      "range that its two decimals allow",
      len(BOO) == 8 and rng2([b[2] for b in BOO], '.1f') == '4.0 to 5.9'
      and all(inside(b[3], p_ge, 9, b[2]) for b in BOO),
      "printed 4.0 to 5.9; stored "
      + rng2([b[2] for b in BOO], '.2f') + ", probabilities "
      + rng2([b[3] for b in BOO], '.3f'),
      "here " + rng2([p_ge(9, b[2]) for b in BOO], '.3f'))

t7l = text(F_7L)
ST_NEWT = [float(x) for x in re.findall(r"^newton-best\s+alpha=0\.0: step = "
                                        r"([\d.]+)", t7l, re.M)]
ST_ZERO = [float(x) for x in re.findall(r"e-run Newton baseline .*?: step = "
                                        r"([\d.]+)", t7l)]
ST_BOO = [float(x) for x in re.findall(r"^boost-\S+\s+alpha=0\.5: step = "
                                       r"([\d.]+)", t7l, re.M)]
PB, PN, PZ = 1.08, 1.01, 1.00          # the steps as the paper prints them
SIG_T = 0.20/2.7                       # their sigma: 2.7 sigma for a 20% step
sig_b = {m: (S_ALL[m][2] - S_ALL[m][1])/2 for m in ('off', 'on')}
A_n, A_sep = (PB - PZ)/SIG_T, (PB - PN)/SIG_T
B_n = {m: (PB - PZ)/sig_b[m] for m in sig_b}
B_sep = {m: (PB - PN)/sig_b[m] for m in sig_b}
check(f"P82 the stored model steps ({F_7L}) round to the steps as printed "
      "(boosted 1.08, Newtonian 1.01, zero point 1.00)",
      len(ST_BOO) == 3 and len(ST_NEWT) == 2 and len(ST_ZERO) == 2
      and all(abs(x - PB) <= 0.0055 for x in ST_BOO)
      and all(f"{x:.2f}" == '1.01' for x in ST_NEWT)
      and all(f"{x:.2f}" == '1.00' for x in ST_ZERO),
      "printed 1.08, 1.01, 1.00",
      f"stored boosted {', '.join(f'{x:.3f}' for x in ST_BOO)}; Newtonian "
      f"{', '.join(f'{x:.3f}' for x in ST_NEWT)}; zero point "
      f"{', '.join(f'{x:.3f}' for x in ST_ZERO)}")
check("P82 'approximately 1.1 sigma' and 'below 1 sigma', at the steps as "
      "printed, in two readings of the sentence (A: their own sigma, 0.20 "
      "over 2.7; B: half the 68% interval of the step on our data, switch "
      "off): both readings give 1.1 and a separation below 1",
      f"{A_n:.1f}" == '1.1' and A_sep < 1 and f"{B_n['off']:.1f}" == '1.1'
      and B_sep['off'] < 1, "printed 1.1 and below 1",
      f"reproduced A {A_n:.2f} and {A_sep:.2f}; B {B_n['off']:.2f} and "
      f"{B_sep['off']:.2f}")

t8 = text(F_8KB)
m8 = re.search(r"census totals: COVERED (\d+)/(\d+), ACTIVE (\d+)/\d+", t8)
r8 = re.search(r"\[WIDE\] pair rates:.*RV-variable (\d+)/(\d+)", t8)
COV0, N90, ACT0 = (int(x) for x in m8.groups())
RATE = int(r8.group(1))/int(r8.group(2))
P9_B = float(binom.sf(ACT0 - 1, COV0, RATE))
P9_P = float(poisson.sf(ACT0 - 1, COV0*RATE))
check(f"P77 'P about 0.09' ({F_8KB}: two flagged among seven covered pairs "
      "of the nine, at the rate of the wide pairs 106/1437; the lab "
      "notebook gives it by hand): probability of two or more",
      (COV0, N90, ACT0) == (7, 9, 2) and f"{P9_B:.2f}" == '0.09'
      and f"{P9_P:.2f}" in ('0.09', '0.10'), "printed about 0.09",
      f"reproduced {P9_B:.3f} as a binomial tail, {P9_P:.3f} as a Poisson "
      f"tail")
secE = tmf[tmf.index("E. The band pairs after the correction"):
           tmf.index("4. INFORMATION")]
lnE = [x for x in secE.split('\n') if x.startswith('  s = ')]
COV1 = sum('-> COVERED' in x for x in lnE)
ACT1 = sum('ACTIVE' in x for x in lnE)
sE = sorted(f"{float(x.split()[2]):.2f}" for x in lnE)
sB = sorted(f"{x:.2f}" for x in s_d[band1])
check("P77 the pairs of the first derivation's object-level list "
      f"({F_MF}, part 3E) are the band pairs counted here with the switch "
      "on", len(lnE) == NB1 and sE == sB,
      f"stored separations {', '.join(sE)}", f"here {', '.join(sB)}")

# ---- block 1, the table
B1.append("1. NUMBERS THAT WERE HAND ARITHMETIC (six sites: P07, P12, P70, "
          "P75, P82, P91; and the 'P about 0.09' of P77)")
B1.append("The model side (forward median, census expectations, model "
          "steps) is read from outputs of other scripts and is not "
          "recomputed here; it was computed with the older transfer rule "
          "and stands where the cell it was evaluated at did not move (it "
          "did not: data/stage4qe_gpu_reads.txt).")
B1.append("The forward median is read twice. 'As printed' and 'reproduced' "
          f"use {F_7KA}, the output of 2026-10-11 from which the paper took "
          "its numbers. That output belongs to an earlier state of the "
          "model's selection ceiling (noise term 1.4142 sigma; 2.0 since "
          "that evening) and the present model does not give it again. The "
          f"corrected column therefore uses {F_7KA_ROT}, the run of the "
          "present model at the cells of the corrected fits; the value that "
          "the stored model ratio would give is printed beside it and "
          "marked superseded.")
B1.append("ID | line | quantity | as printed | reproduced, switch off | "
          "corrected | interval or note")
B1.append(f"P70 | 192 | data ratio of medians 6-30 over 0.2-2 kAU | 1.078 | "
          f"{R0:.4f} | {R1:.4f} | used below to three decimals, as stage "
          f"7K-a's own line does: {D_OLD:.3f} -> {D_NEW:.3f}")
B1.append("P70 | 192 | model ratio at the fitted Newtonian cell, reweighted "
          "| 1.009 to 1.019 | "
          + rng2([S7[s]['n_rw'] for s in SEEDS], '.3f') + " | "
          + rng2([S7P[s]['n_rw'] for s in SEEDS], '.3f')
          + " | present model (unrounded "
          + ', '.join(f"{U7[s][2]:.6f}" for s in SEEDS)
          + "); before the reweighting "
          + rng2([S7[s]['n_nat'] for s in SEEDS], '.3f') + " -> "
          + rng2([S7P[s]['n_nat'] for s in SEEDS], '.3f') + " (unrounded "
          + ', '.join(f"{U7[s][1]:.6f}" for s in SEEDS)
          + "); scale-free control "
          + rng2([S7[s]['c_nat'] for s in SEEDS], '.3f') + " -> "
          + rng2([S7P[s]['c_nat'] for s in SEEDS], '.3f') + " (unrounded "
          + ', '.join(f"{U7[s][3]:.6f}" for s in SEEDS) + ")")
B1.append(f"P70, P91 | 192, 285 | excess at reweighted face value = data "
          f"ratio minus reweighted model ratio | +0.059 to 0.069 | "
          f"{rng2(f_old, '+.3f')} | {rng2(f_new, '+.3f')} | per realization "
          f"(31, 101): {f_old[0]:+.3f}, {f_old[1]:+.3f} -> {f_new[0]:+.3f}, "
          f"{f_new[1]:+.3f}; from the unrounded model and data ratios "
          + ', '.join(f"{R1 - U7[s][2]:+.4f}" for s in SEEDS)
          + f"; superseded (stored model ratio): {rng2(f_sup, '+.3f')}")
B1.append(f"P70, P91 | 192, 285 | excess after the scale-free allowance = "
          f"data ratio minus (model ratio over scale-free control), both "
          f"before the reweighting | +0.042 to 0.046 | "
          f"{rng2(a_old, '+.3f')} | {rng2(a_new, '+.3f')} | per realization: "
          f"{a_old[0]:+.4f}, {a_old[1]:+.4f} -> {a_new[0]:+.4f}, "
          f"{a_new[1]:+.4f}; from the unrounded model and data ratios "
          + ', '.join(f"{R1 - U7[s][1]/U7[s][3]:+.4f}" for s in SEEDS)
          + f"; superseded (stored model ratio): {rng2(a_sup, '+.3f')}")
B1.append(f"P70 | 192 | share of the gap covered = (reweighted model ratio "
          f"minus 1) over (data ratio minus 1) | 12 to 24% | "
          f"{rng2([100*x for x in s_old], '.0f')}% | "
          f"{rng2([100*x for x in s_new], '.0f')}% | per realization: "
          f"{100*s_old[0]:.1f}, {100*s_old[1]:.1f} -> {100*s_new[0]:.1f}, "
          f"{100*s_new[1]:.1f}; from the unrounded model and data ratios "
          + ', '.join(f"{100*(U7[s][2] - 1)/(R1 - 1):.1f}" for s in SEEDS)
          + "; superseded (stored model ratio): "
          + rng2([100*x for x in s_sup], '.0f') + "%")
if pre_ok:
    B1.append(f"P70 | 192 | 'roughly half again its pre-correction size', "
              f"face value: excess over the excess before corrections 22 "
              f"and 23 (ledger row bin-7ka-median: {PRE_E[0]:+.3f}, "
              f"{PRE_E[1]:+.3f} against the data ratio {PRE_D:.3f}) | half "
              f"again | {rng2(half_old, '.2f')} times | "
              f"{rng2(half_new, '.2f')} times | the corrected excess is "
              f"larger than the pre-correction one by "
              f"{f_new[0] - PRE_E[0]:+.3f} and {f_new[1] - PRE_E[1]:+.3f}. "
              f"On the other basis, the pre-correction model ratio "
              f"({PRE_R[0]:.3f}, {PRE_R[1]:.3f}) set against the corrected "
              f"data ratio gives {pre_new[0]:+.3f}, {pre_new[1]:+.3f}, and "
              f"the corrected excess is {rng2(half_alt, '.2f')} times that. "
              f"The two bases are different comparisons.")
    B1.append("P70 | 192 | the same after the allowance ('either way') | "
              "half again | NOT REPRODUCED | not computed | the "
              "pre-correction scale-free control is in no stored output of "
              "the working tree (the ledger row gives the model ratio and "
              "a baseline of 0.986 and 0.992 only)")
B1.append(f"P07, P12 | 11, 21 | 'sharpen rather than remove', 'persists and "
          f"sharpened': the sentences carry no number; the excess at face "
          f"value behind them | (none) | before corrections 22 and 23 "
          + (f"{PRE_E[1]:+.3f} to {PRE_E[0]:+.3f}" if pre_ok else "n/a")
          + f", as printed in draft 0.21 {rng2(f_old, '+.3f')} | "
          f"{rng2(f_new, '+.3f')} | corrections 22 and 23 lowered the model "
          f"side; this correction lowers the data side by {R0 - R1:.4f}")
B1.append("P70 | 192 | forms tried for 'after that allowance' (old data "
          "ratio, stored three decimals; the first is the one used):")
for (nm, fn), hit in zip(CAND_A, hitA):
    B1.append(f"    {rng2(both(fn, D_OLD), '+.3f')} "
              f"{'= as printed' if hit else '(not as printed)'}; corrected "
              f"{rng2(both(fn, D_NEW, S7P), '+.3f')}: {nm}")
B1.append("P70 | 192 | forms tried for the share covered (the first is the "
          "one used):")
for (nm, fn), hit in zip(CAND_S, hitS):
    B1.append(f"    {rng2([100*x for x in both(fn, D_OLD)], '.0f')}% "
              f"{'= as printed' if hit else '(not as printed)'}; corrected "
              f"{rng2([100*x for x in both(fn, D_NEW, S7P)], '.0f')}%: "
              f"{nm}")
B1.append(f"P75 | 218 | band pairs at s >= 6 kAU, angle >= 75 deg | nine | "
          f"{NB0} | {NB1} | overshoot {C0[1]} -> {C1[1]}")
B1.append(f"P75, P91 | 218, 285 | probability of that many or more at the "
          f"stored expectations {MAT[1][0]:.2f} and {MAT[0][0]:.2f} | 0.027 "
          f"to 0.033 | {rng2(P_OLD, '.3f')} | {rng2(P_NEW, '.3f')} | per "
          f"realization (31, 101): {P_OLD[0]:.4f}, {P_OLD[1]:.4f} -> "
          f"{P_NEW[0]:.4f}, {P_NEW[1]:.4f}; the two decimals of the stored "
          f"expectations allow "
          f"{min(p_ge(NB1, m[0] - 0.005) for m in MAT):.3f} to "
          f"{max(p_ge(NB1, m[0] + 0.005) for m in MAT):.3f}; expectations "
          f"as stored")
B1.append(f"P75 | 218 | the same as a normal equivalent, one-sided | about "
          f"two standard deviations | {rng2(Z_OLD, '.2f')} | "
          f"{rng2(Z_NEW, '.2f')} | two-sided: {rng2(Z2_OLD, '.2f')} -> "
          f"{rng2(Z2_NEW, '.2f')}")
pb_old = [p_ge(NB0, b[2]) for b in BOO]
pb_new = [p_ge(NB1, b[2]) for b in BOO]
B1.append(f"P75 | 218 | boosted cells (amplitudes 0.5 and 1, companion "
          f"fraction 0.10), expected band pairs (stored) | 4.0 to 5.9 | "
          f"{rng2([b[2] for b in BOO], '.2f')} | not recomputed | eight "
          f"cells: two laws, two amplitudes, two realizations")
B1.append(f"P75 | 218 | probability of the band count or more at those "
          f"expectations | (not printed; 'do not reproduce the nine "
          f"either') | {rng2(pb_old, '.3f')} | {rng2(pb_new, '.3f')} | per "
          f"cell (law, amplitude, expectation: nine or more -> eight or "
          f"more): "
          + '; '.join(f"{b[0]} {b[1]:.1f} {b[2]:.2f}: {po:.3f} -> {pn:.3f}"
                      for b, po, pn in zip(BOO, pb_old, pb_new))
          + f". At the expectations as printed, 4.0 and 5.9: "
            f"{p_ge(NB0, 4.0):.3f} and {p_ge(NB0, 5.9):.3f} -> "
            f"{p_ge(NB1, 4.0):.3f} and {p_ge(NB1, 5.9):.3f}")
B1.append(f"P75 | 218 | for comparison, the fitted Newtonian cell in the "
          f"same terms | 0.027 to 0.033 | {rng2(P_OLD, '.3f')} | "
          f"{rng2(P_NEW, '.3f')} | cells of the boosted set with a larger "
          f"probability than the larger Newtonian one: "
          f"{sum(p > max(P_OLD) for p in pb_old)} of 8 -> "
          f"{sum(p > max(P_NEW) for p in pb_new)} of 8")
B1.append(f"P82 | 244 | step on the Cookson proxy selection | 0.985 "
          f"(0.909-1.060) | {fmt(S_ALL['off'])} | {fmt(S_ALL['on'])} | "
          f"width of the 68% interval {S_ALL['off'][2] - S_ALL['off'][1]:.3f}"
          f" -> {S_ALL['on'][2] - S_ALL['on'][1]:.3f}")
B1.append(f"P82 | 244 | 'approximately 1.1 sigma', reading A: (boosted step "
          f"1.08 minus zero point 1.00) over their sigma (0.20 over 2.7 = "
          f"{SIG_T:.4f}) | 1.1 | {A_n:.2f} | {A_n:.2f} | holds no pair "
          f"velocity of ours, so it cannot change; at the stored steps "
          + ', '.join(f"{(x - PZ)/SIG_T:.2f}" for x in ST_BOO)
          + f" (zero point 1.00) and "
          + ', '.join(f"{(x - ST_ZERO[0])/SIG_T:.2f}" for x in ST_BOO)
          + f" (zero point {ST_ZERO[0]:.3f})")
B1.append(f"P82 | 244 | the same, reading B: over half the 68% interval of "
          f"the step on our data | 1.1 | {B_n['off']:.2f} | {B_n['on']:.2f} "
          f"| half-interval {sig_b['off']:.4f} -> {sig_b['on']:.4f}; at the "
          f"stored steps "
          + ', '.join(f"{(x - PZ)/sig_b['on']:.2f}" for x in ST_BOO))
B1.append(f"P82 | 244 | 'below 1 sigma': (boosted 1.08 minus Newtonian "
          f"1.01) over sigma, reading A | below 1 | {A_sep:.2f} | "
          f"{A_sep:.2f} | at the stored steps "
          + ', '.join(f"{(x - ST_NEWT[0])/SIG_T:.2f}" for x in ST_BOO))
B1.append(f"P82 | 244 | the same, reading B | below 1 | {B_sep['off']:.2f} | "
          f"{B_sep['on']:.2f} | at the stored steps "
          + ', '.join(f"{(x - ST_NEWT[0])/sig_b['on']:.2f}" for x in ST_BOO)
          + "; 'on either statistic' names a second statistic (the "
            "likelihood read of the selection), which is model side and is "
            "not computed here")
B1.append(f"P77 | 222 | probability of two or more flagged pairs among the "
          f"covered at the rate of the wide pairs "
          f"({r8.group(1)}/{r8.group(2)}) | about 0.09 | {P9_B:.3f} "
          f"(binomial; Poisson {P9_P:.3f}); {ACT0} flagged of {COV0} covered"
          f" | no pair flagged: {ACT1} of {COV1} covered | probability of "
          f"none among {COV1} at that rate {(1 - RATE)**COV1:.2f}; the "
          f"object-level counts after the correction are those of the "
          f"first derivation ({F_MF}, part 3E)")
hw4 = [float(x) for x in re.match(r"\S+ \((\S+)-(\S+)\)", rp[1]).groups()]
B1.append(f"information | 192 | shift of the data ratio under the correction "
          f"against its own 68% half-width | | | {R0 - R1:.4f} against "
          f"{(FC1[2] - FC1[1])/2:.3f} (the figure's draw) and "
          f"{(hw4[1] - hw4[0])/2:.3f} (stage 4QB's draw) | the same pairs "
          f"before and after, so the two intervals are not independent")
B1.append(f"information | 218 | the census with the frame correction of "
          f"block 2 as well (not applied in the paper): (band, overshoot) "
          f"{FRAME_CEN[0]} -> {FRAME_CEN[1]} | | | probability of the band "
          f"count or more at the stored expectations "
          f"{rng2([p_ge(FRAME_CEN[1][0], m[0]) for m in MAT], '.3f')}; of "
          f"the overshoot count or fewer "
          f"{rng2([p_le(FRAME_CEN[1][1], m[1]) for m in MAT], '.3f')} "
          f"(without the frame correction: "
          f"{rng2([p_ge(C1[0], m[0]) for m in MAT], '.3f')} and "
          f"{rng2([m[3] for m in MAT], '.3f')}, the latter as stored) | "
          f"membership in block 2")

# ===========================================================================
# the file
# ===========================================================================
changed = [p for p in STORED if sha(p) != SHA0[p]]
check(f"stored outputs untouched (SHA-256 before and after, {len(STORED)} "
      "files)", not changed, f"changed: {', '.join(changed) or 'none'}",
      "expected none")
W = ["STAGE 4QE, part E7: numbers of Paper 1's recomputed edition that no "
     "script printed so far",
     "(EDR3 catalogue only; no GPU; no archive asked; script "
     "calcs/stage4qe_extra.py; corrected velocities from "
     "calcs/dr4_t3_loader.py, T3_ROT=1)",
     f"kept pairs: {NP}; identity checks: {len(CHK)}, failed: {NFAIL[0]}",
     "",
     "0. IDENTITY CHECKS (the switch-off point first; one line each, both "
     "values)"]
W += CHK
for blk in (B1, B2, B3, B4, B5):
    W += [''] + blk
W += ['', f"checks {'PASS' if NFAIL[0] == 0 else 'FAIL'} "
          f"({len(CHK) - NFAIL[0]} of {len(CHK)})"]
bad = [x for x in W if not x.isascii()]      # plain ASCII, no long dashes
assert not bad, bad
with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(W) + '\n')
print('\n'.join(W[len(CHK) + 5:]))
sys.exit(0 if NFAIL[0] == 0 else 1)
