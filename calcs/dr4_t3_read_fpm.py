"""DR4 Test 3, descriptive read: where the posterior of the noise factor
f_pm sits, by clean quartile and by companion fraction.

Written 2026-12-09 after the edge rule of Section 5 was printed for the
third time (grid ending at 16.5); the mode `tables` was written and made
public before it was run (calcs/dr4_t3_spec_D.md, addition of
2026-12-09). Test 3 has stopped: no letter fires and no credence moves.

    py -X utf8 calcs/dr4_t3_read_fpm.py lines
        the reader's own lines of the three rounds (letters files): which
        extended-grid configurations carry the top-node mass, and the
        posterior mean of the factor per clean quartile
        -> data/dr4_t3_read_fpm_lines.txt
    py -X utf8 calcs/dr4_t3_read_fpm.py tables
        the stored clean-strata tables of the round ending at 16.5, read
        with the reader's own combiners at every node of the companion
        fraction grid (the reader pins 0.10, 0.20 and 0.35 only); the
        grids ending at 8.4 and 11.8 are the sub-grids of the same tables
        -> data/dr4_t3_read_fpm_tables.txt
"""
import io
import json
import os
import re
import sys

import numpy as np
from scipy.special import logsumexp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dr4_t3_read as R  # noqa: E402

DESC = ("DESCRIPTIVE READ (dated addition of 2026-12-08 to "
        "PREREG-DR4-T3T4.md): Test 3 has stopped under its lost-pair rule "
        "and contributes 0; no letter fires and no credence moves.")
ROUNDS = (('8.4', 'data/dr4_t3_read_read_letters.txt'),
          ('11.8', 'data/dr4_t3_read_read_dx_letters.txt'),
          ('16.5', 'data/dr4_t3_read_read_dy_letters.txt'))
CFG = 'calcs/dr4_t3_cfg_read_dy.json'
KEY = r'^  \[(\S+)\s+(\d+) \| node (0\.\d\d) \| (\S+)\s*\| (\S+)\] '
TOP = re.compile(KEY + r'a_S .* f_pm top mass max (\d\.\d{3})\s*$')
QM = re.compile(KEY + r'posterior mean f_pm, clean quartiles: '
                r'Q1 (\S+) Q2 (\S+) Q3 (\S+) \| mean (\S+)')
EDGE = re.compile(r'^EDGE RULE .* in (\d+) extended-grid configurations '
                  r'\(max (\d\.\d{3})\)')
TOP_TOL = 0.0015       # the reader prints the share with three decimals

L = []


def P(s=''):
    print(s)
    L.append(s)


def parse(path):
    """-> tops {(option char, law, seed, node): share} of the extended-grid
    rows, qm {same key: (Q1, Q2, Q3)}, edge (count, largest share) or None"""
    tops, qm, edge = {}, {}, None
    for s in io.open(path, encoding='utf-8').read().split('\n'):
        m = TOP.match(s)
        if m and m.group(4) == 'ext':
            tops[(m.group(5)[-1], m.group(1), int(m.group(2)),
                  float(m.group(3)))] = float(m.group(6))
        m = QM.match(s)
        if m:
            qm[(m.group(5)[-1], m.group(1), int(m.group(2)),
                float(m.group(3)))] = tuple(float(m.group(i))
                                            for i in (6, 7, 8))
        m = EDGE.match(s)
        if m:
            edge = (int(m.group(1)), float(m.group(2)))
    return tops, qm, edge


def mmm(v):
    v = np.asarray(v, float)
    return f"{np.median(v):.2f} [{v.min():.2f}, {v.max():.2f}]"


def lines():
    ok = True
    P("DR4 Test 3, descriptive read: the reader's own lines on the noise "
      "factor f_pm, three rounds of the extended grid")
    P(DESC)
    for top, path in ROUNDS:
        tops, qm, edge = parse(path)
        P()
        P(f"GRID ENDING AT {top} ({path})")
        good = len(tops) == 36 and len(qm) == 36 and set(tops) == set(qm)
        ok &= good
        P(f"  extended-grid rows {len(tops)}, quartile lines {len(qm)}, "
          f"same keys: {set(tops) == set(qm)} -> "
          f"{'PASS' if good else 'FAIL'}")
        hot = {k: v for k, v in tops.items() if v > 0.5}
        mine = (len(hot), max(tops.values()))
        if edge is None:
            # the reader prints the line only when the rule fires
            good = not hot
            said = 'no EDGE RULE line'
        else:
            good = mine[0] == edge[0] and abs(mine[1] - edge[1]) < 1e-9
            said = f"{edge[0]}, {edge[1]:.3f}"
        ok &= good
        P(f"  more than half of the posterior on the top node: {mine[0]} of "
          f"36 configurations, largest share {mine[1]:.3f} (the reader's "
          f"line: {said}) -> {'PASS' if good else 'FAIL'}")
        nodes = sorted({k[3] for k in tops})
        P("  by companion node: " + '; '.join(
            f"{n:.2f}: {sum(1 for k in hot if k[3] == n)} of 12"
            for n in nodes))
        P("  by option: " + '; '.join(
            f"{o}: {sum(1 for k in hot if k[0] == o)} of 12"
            for o in ('n', '0', '1')))
        P("  posterior mean of the factor per clean quartile, median over "
          "the 12 configurations of a node [smallest, largest]:")
        for n in nodes:
            ks = [k for k in qm if k[3] == n]
            P(f"    node {n:.2f}: " + '  '.join(
                f"Q{q+1} {mmm([qm[k][q] for k in ks])}" for q in range(3))
              + f"  | largest top-node share "
              f"{max(tops[k] for k in ks):.3f}")
        P(f"  the third quartile has the largest mean in "
          f"{sum(1 for v in qm.values() if v[2] == max(v))} of 36 "
          f"configurations")
    P()
    P(f"checks of this script: {'PASS' if ok else 'FAIL'}")
    return ok, 'data/dr4_t3_read_fpm_lines.txt'


def tables():
    ok = True
    cfg = json.load(io.open(CFG, encoding='utf-8'))
    fg = [float(v) for v in cfg['fcomp_grid']]
    clean = list(cfg['clean'])
    ref = {top: parse(path)[0] for top, path in ROUNDS}
    sets, res, nq = [], {}, None
    for opt in cfg['options']:
        for law in cfg['laws']:
            for seed in cfg['seeds']:
                ALL, _, _, _, _, _, fpm = R.load_option(cfg, opt, law, seed)
                B = ALL[None]
                nq = ALL.shape[1]
                sets.append((opt[-1], law, seed))
                for top, _ in ROUNDS:
                    fsub = [i for i, v in enumerate(fpm)
                            if v <= float(top) + 1e-9]
                    assert abs(fpm[fsub[-1]] - float(top)) < 1e-9, (top, fpm)
                    for fi in range(len(fg)):
                        tj = R.fpm_top_strata(B, fi, clean, fsub)
                        mj = R.fpm_mean_strata(B, fi, clean, fsub, fpm)
                        res[(opt[-1], law, seed, top, fi)] = dict(
                            lzS=float(logsumexp(
                                R.lnz_strata(B, fi, clean, fsub)[0])),
                            lzq=[float(logsumexp(
                                R.lnz_strata(B, fi, (q,), fsub)[0]))
                                for q in range(nq)],
                            tj=[float(tj[q][0]) for q in clean],
                            mj=[float(mj[q][0]) for q in clean],
                            ts=[float(R.fpm_top_strata(
                                B, fi, (q,), fsub)[q][0]) for q in range(nq)],
                            ms=[float(R.fpm_mean_strata(
                                B, fi, (q,), fsub, fpm)[q][0])
                                for q in range(nq)])

    def share(s, top, fi):
        """the reader's number: largest top-node share over the joint clean
        fit and the single clean-quartile fits"""
        r = res[s + (top, fi)]
        return max(r['tj'] + [r['ts'][q] for q in clean])

    P("DR4 Test 3, descriptive read: the noise factor f_pm in the stored "
      "clean-strata tables of the round ending at 16.5, at every node of "
      "the companion fraction grid")
    P(DESC)
    P(f"config {CFG}; {len(sets)} table sets (options n, 0, 1; families "
      f"simple, BE; realizations 31, 101); companion fraction grid {fg}; "
      f"clean quartiles {[q + 1 for q in clean]} of {nq}; every lnZ is "
      f"marginal over the amplitude nodes with equal weights, as in the "
      f"reader's f_pm numbers")

    # the reader's printed shares of the three rounds, from these tables
    P()
    P("CHECK: the reader's top-node shares of the three rounds reproduced "
      "from the tables of the last round (sub-grids ending at 8.4 and "
      f"11.8); pass mark {TOP_TOL} on each of the 108 values")
    for top, _ in ROUNDS:
        worst, n, hot = 0.0, 0, 0
        for s in sets:
            for node in cfg['nodes']:
                fi = int(np.argmin(np.abs(np.asarray(fg) - node)))
                v = share(s, top, fi)
                worst = max(worst, abs(v - ref[top][s + (float(node),)]))
                n += 1
                hot += v > 0.5
        good = n == 36 and worst <= TOP_TOL
        ok &= good
        P(f"  grid ending at {top}: {n} values, largest difference "
          f"{worst:.4f}; configurations above 0.5: {hot} -> "
          f"{'PASS' if good else 'FAIL'}")

    top = ROUNDS[-1][0]
    best = {s: int(np.argmax([res[s + (top, fi)]['lzS']
                              for fi in range(len(fg))])) for s in sets}
    P()
    P(f"A. JOINT FIT OF THE CLEAN QUARTILES, grid ending at {top}, "
      "companion fraction pinned at each grid value (median over the 12 "
      "table sets [smallest, largest])")
    P("  fraction | lnZ minus the set's best | best in | mean f_pm Q1 | "
      "Q2 | Q3 | largest top-node share (joint and single clean fits) | "
      "sets above 0.5")
    for fi, fc in enumerate(fg):
        d = [res[s + (top, fi)]['lzS'] - res[s + (top, best[s])]['lzS']
             for s in sets]
        sh = [share(s, top, fi) for s in sets]
        P(f"  {fc:.2f} | {mmm(d)} | "
          f"{sum(1 for s in sets if best[s] == fi)} of 12 | "
          + ' | '.join(mmm([res[s + (top, fi)]['mj'][j] for s in sets])
                       for j in range(len(clean)))
          + f" | {max(sh):.3f} | {sum(1 for v in sh if v > 0.5)} of 12")

    P()
    P(f"B. EACH QUARTILE ALONE, grid ending at {top} (quartile 4 is not in "
      "the clean set; shown for comparison)")
    bq = {}
    for q in range(nq):
        bq[q] = {s: int(np.argmax([res[s + (top, fi)]['lzq'][q]
                                   for fi in range(len(fg))])) for s in sets}
        P(f"  quartile {q + 1}: fraction | lnZ minus the set's best | "
          "best in | mean f_pm | largest top-node share")
        for fi, fc in enumerate(fg):
            d = [res[s + (top, fi)]['lzq'][q]
                 - res[s + (top, bq[q][s])]['lzq'][q] for s in sets]
            P(f"    {fc:.2f} | {mmm(d)} | "
              f"{sum(1 for s in sets if bq[q][s] == fi)} of 12 | "
              f"{mmm([res[s + (top, fi)]['ms'][q] for s in sets])} | "
              f"{max(res[s + (top, fi)]['ts'][q] for s in sets):.3f}")

    P()
    P("C. BY GRID END: mean f_pm of the third quartile in the joint clean "
      "fit (median over the 12 table sets), largest top-node share, sets "
      "above 0.5")
    for fi, fc in enumerate(fg):
        P(f"  fraction {fc:.2f}: " + '; '.join(
            f"to {t}: {np.median([res[s + (t, fi)]['mj'][-1] for s in sets]):.2f}"
            f", {max(share(s, t, fi) for s in sets):.3f}"
            f", {sum(1 for s in sets if share(s, t, fi) > 0.5)} of 12"
            for t, _ in ROUNDS))

    # the three statements of the addition, counted
    P()
    P("COUNTS FOR THE STATEMENTS OF THE ADDITION (grid ending at "
      f"{top})")
    na = sum(1 for s in sets if fg[best[s]] >= 0.35 - 1e-9)
    ntop = sum(1 for s in sets if best[s] == len(fg) - 1)
    at = {s: share(s, top, best[s]) for s in sets}
    nb = sum(1 for v in at.values() if v > 0.5)
    sw = max(at, key=at.get)
    nc = sum(1 for s in sets
             if fg[bq[2][s]] > max(fg[bq[0][s]], fg[bq[1][s]]) + 1e-9)
    P(f"  (a) table sets whose joint clean fit prefers a companion "
      f"fraction of 0.35 or more: {na} of 12 (at the top of the fraction "
      f"grid, {fg[-1]}: {ntop} of 12)")
    P(f"  (b) table sets with a top-node share above 0.5 at their own "
      f"preferred fraction: {nb} of 12 (largest share {at[sw]:.3f}, option "
      f"{sw[0]}, {sw[1]} {sw[2]}, fraction {fg[best[sw]]:.2f})")
    P(f"  (c) table sets where the third quartile alone prefers a larger "
      f"fraction than the first alone and the second alone: {nc} of 12")
    P(f"  rule of the addition: a round with a node at 23.1 follows the "
      f"co-reads only if (b) is not 0 -> "
      f"{'no further round' if nb == 0 else 'the round follows'}")
    P()
    P(f"checks of this script: {'PASS' if ok else 'FAIL'}")
    return ok, 'data/dr4_t3_read_fpm_tables.txt'


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else ''
    if mode not in ('lines', 'tables'):
        print(__doc__)
        return 2
    ok, out = lines() if mode == 'lines' else tables()
    io.open(out, 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
