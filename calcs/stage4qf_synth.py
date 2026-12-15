# -*- coding: utf-8 -*-
"""
STAGE 4QF, part C: synthetic skies read by the same readers (plan:
calcs/stage4qf_spec.md, Part C; its lines are applied here mechanically).
EDR3 only, CPU only (numpy); no DR4 table is read; no GPU.

Tables. The stratified tables of tag c20 (ceiling term 2.0): cell
log-probabilities data/stage9i_lpp_t3c20_{seed}_{law}.npy and
data/stage9j_lpp_t3c20_{seed}_{law}.npy, grids from
data/stage9i_tables_t3c20_* and data/stage9j_tables_t3c20_*. The real
sky is the per-pair histogram of the 14,071 pairs on corrected velocities
(loader switch T3_ROT=1, set here before the reader is imported).
Tables = histogram x cell log-probabilities, by the functions of
calcs/dr4_t3_read.py (pairs, boot_hists with identity=True, strata_mats,
strata_from_hist: the strata part of its rebuild_tables).

Readers (none retyped):
  E   = -(lnZ(0.5) - lnZ(0)) on the clean strata Q1-Q3, companion fraction
        shared across the strata and marginalized over the measured
        companion prior LNPI: marg_shared and d05 of
        calcs/stage11b_r1read.py (taken from source by calcs/dr4_t3_read.py).
  E10 = the same with the companion fraction pinned at the node 0.10: the
        pinned-node ladder of calcs/stage11h_fcompladder.py (L125-131) as
        lnz_strata of calcs/dr4_t3_read.py (all six f_pm nodes).
  A   = the marginal amplitude of the clean strata: a_of(marg_shared(...))
        of calcs/stage11b_r1read.py.

Order:
  1 identity 1: the real corrected histogram through this path returns E,
    E10 and A of the four cells as committed in data/stage4qe_reads_c20.txt
    (rows U50, U02, U51, last column) to every printed digit;
  2 the truths (amplitude 0 and 0.5 at companion fractions 0.10, 0.20,
    0.35; other axes at the real sky's best node, per cell and stratum)
    and identity 2: the reader on the expected histogram of each truth puts
    its largest posterior on the truth's amplitude node;
  3 200 mock skies per cell and truth (multinomial per stratum and
    separation bin at the real counts), each read with the tables of its
    own realization and of the other realization of the same family;
  4 shares, percentiles and the plan's lines.

run from the repo root:  py -X utf8 calcs/stage4qf_synth.py
writes data/stage4qf_synth.txt (nothing else)
"""
import decimal
import io
import os
import re
import sys
import time

os.environ['T3_ROT'] = '1'           # corrected velocities (loader switch)
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
os.chdir(ROOT)

import numpy as np                    # noqa: E402
import dr4_t3_read as R               # noqa: E402  (chdir ROOT, no body run)

T0 = time.time()
OUTP = os.environ.get('S4QF_OUT', '') or 'data/stage4qf_synth.txt'  # test only
REF = 'data/stage4qe_reads_c20.txt'
NMOCK = int(os.environ.get('S4QF_NMOCK', '200'))
CHUNK = 50
SEED0 = 20261215
RUNS = [('simple', 31), ('simple', 101), ('BE', 31), ('BE', 101)]
OTHER = {31: 101, 101: 31}
CLEAN = (0, 1, 2)
TRUTH_A = (0.0, 0.5)
TRUTH_F = (0.10, 0.20, 0.35)
E_MARK = 12.0                        # the weakest E the paper prints
A_MARK = 0.01
SHARE_MARK = 0.05
TAG = 'c20'
SC = dict(tables=[f'data/stage9i_tables_t3{TAG}_{{seed}}_{{law}}.npz#STD#A_FINE',
                  f'data/stage9j_tables_t3{TAG}_{{seed}}_{{law}}.npz#STDX#A_EXT'],
          lpp=[f'data/stage9i_lpp_t3{TAG}_{{seed}}_{{law}}.npy',
               f'data/stage9j_lpp_t3{TAG}_{{seed}}_{{law}}.npy'])
CFG = dict(source='edr3')

marg_shared = R.C11B['marg_shared']
a_of = R.C11B['a_of']
d05 = R.C11B['d05']

lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(str(s))


def save():
    with io.open(OUTP, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{'PASS' if ok else 'FAIL'} {name}: {txt}")


def hup(x, nd):
    """x rounded half up to nd decimals, as a string"""
    q = decimal.Decimal(1).scaleb(-nd)
    return str(decimal.Decimal(repr(float(x))).quantize(
        q, rounding=decimal.ROUND_HALF_UP))


# ------------------------------------------------------------ the reader
def read(ALLb, gS, LNPI):
    """ALLb (B, A, NQ, FC, FF, FPM, KW, SQ, WS) -> dict of (B,) arrays:
    d (lnZ(0.5)-lnZ(0), LNPI-marginal), E = -d, A (marginal amplitude),
    d10 (pinned 0.10), E10 = -d10, pk (index of the largest posterior,
    LNPI-marginal), pkf (the same for each pinned node, dict)"""
    B = ALLb.shape[0]
    d = np.empty(B)
    A = np.empty(B)
    pk = np.empty(B, int)
    for b in range(B):
        lnZ = marg_shared(ALLb[b], LNPI, CLEAN, len(gS))
        d[b] = d05(lnZ, gS)
        A[b], w = a_of(lnZ, gS)
        pk[b] = int(np.argmax(w))
    i0 = int(np.argmin(np.abs(gS - 0.0)))
    i5 = int(np.argmin(np.abs(gS - 0.5)))
    fsub = list(range(ALLb.shape[5]))
    pkf = {}
    d10 = None
    for fi in (1, 2, 3):
        lz = R.lnz_strata(ALLb, fi, CLEAN, fsub)        # (B, A)
        pkf[fi] = np.argmax(lz, axis=1)
        if fi == 1:
            d10 = lz[:, i5] - lz[:, i0]
    return dict(d=d, E=-d, A=A, d10=d10, E10=-d10, pk=pk, pkf=pkf)


def read_hists(Hq, Rt):
    """Hq {q: (B, nb)} (clean strata are read) -> read() in chunks"""
    B = next(iter(Hq.values())).shape[0]
    parts = []
    for s in range(0, B, CHUNK):
        sub = {q: Hq[q][s:s + CHUNK] for q in CLEAN}
        Ab = R.strata_from_hist(sub, Rt['mats'], Rt['shp'])
        parts.append(read(Ab, Rt['gS'], Rt['LNPI']))
        del Ab
    res = {k: np.concatenate([p[k] for p in parts])
           for k in ('d', 'E', 'A', 'd10', 'E10', 'pk')}
    res['pkf'] = {fi: np.concatenate([p['pkf'][fi] for p in parts])
                  for fi in (1, 2, 3)}
    return res


def cn(c):
    return f"{c[0]} {c[1]}"


# ------------------------------------------------------------------ main
def main():
    out("STAGE 4QF part C: synthetic skies read by the same readers "
        f"({time.strftime('%Y-%m-%d %H:%M')})")
    out("plan: calcs/stage4qf_spec.md, Part C (lines fixed before any run). "
        "EDR3 only, CPU only, no DR4 table read; moves no credence.")
    out(f"tables of tag {TAG}: {SC['lpp'][0]}, {SC['lpp'][1]} (cell "
        "log-probabilities); grids from the matching *_tables_* files")
    out("pairs: calcs/dr4_t3_loader.py through pairs() of calcs/dr4_t3_read.py,"
        " T3_ROT=1 (corrected velocities)")
    out()

    # ---------------------------------------------------- pairs, tables
    pp = R.pairs(CFG)
    assert R.rot_on() and bool(pp['L']['rot']), 'T3_ROT not in effect'
    assert pp['same'], 'per-pair cells do not rebuild the loader histogram'
    H0f, H0q = R.boot_hists(pp, 1, [0, 1, 2, 3], identity=True)
    nsb = pp['shape'][0]
    cq_data = {q: pp['dq'][q].reshape(nsb, -1).sum(axis=1) for q in range(4)}
    out(f"pairs {pp['n']}; histogram shape (separation bin, velocity bin, "
        f"angle bin) = {pp['shape']}; pairs per stratum and separation bin "
        "(0.2-2, 2-6, 6-20, 20-50 kAU):")
    for q in range(4):
        out(f"  Q{q+1}: {cq_data[q].tolist()} (total {int(cq_data[q].sum())})")
    check("C00 corrected velocities in effect and pair count", pp['n'] == 14071
          and bool(pp['L']['rot']), f"n = {pp['n']}, rot = "
          f"{bool(pp['L']['rot'])}")

    G9I, _, _ = R.ast_take('calcs/stage9i_finealpha.py', consts=(
        'FCOMP_GRID', 'FFLY_GRID', 'FPM_GRID', 'KW_GRID', 'SQ_GRID',
        'WS2_GRID'))
    TB = {}
    for (law, seed) in RUNS:
        ALL_st, gS, LNPI = R.load_strata(SC, seed, law)
        mats, shp, skip = R.strata_mats(R.load_strata_lpp(SC, seed, law))
        assert shp == ALL_st.shape, (shp, ALL_st.shape)
        Areal = R.strata_from_hist(H0q, mats, shp)[0]
        z = np.load(SC['tables'][0].split('#')[0].format(seed=seed, law=law),
                    allow_pickle=True)
        TB[(law, seed)] = dict(mats=mats, shp=shp, skip=skip, gS=gS,
                               LNPI=LNPI, Areal=Areal, FPM=z['FPM'],
                               SQ=z['SQ'])
        out(f"  tables {cn((law, seed))} loaded ({time.time()-T0:.0f} s)")
    t = TB[RUNS[0]]
    out()
    out("AXES of a table (A, NQ, FC, FF, FPM, KW, SQ, WS), from "
        "load_strata of calcs/dr4_t3_read.py; grid values of FF, KW, WS from "
        "the source of calcs/stage9i_finealpha.py (not stored in the tables):")
    out(f"  0 A   amplitude, {len(t['gS'])} nodes: "
        + ' '.join(f'{v:.1f}' for v in t['gS']))
    out("  1 NQ  quality quartile Q1..Q4 (clean strata = Q1-Q3, indices 0-2)")
    out(f"  2 FC  companion fraction: {G9I['FCOMP_GRID'].tolist()} "
        "(shared across the clean strata in all three reads)")
    out(f"  3 FF  fly-by fraction f_fly: {G9I['FFLY_GRID'].tolist()} (shared)")
    out(f"  4 FPM f_pm, per stratum: {t['FPM'].tolist()} (source "
        f"{G9I['FPM_GRID'].tolist()})")
    out(f"  5 KW  kw (wobble scale factor): {G9I['KW_GRID'].tolist()} (shared)")
    out(f"  6 SQ  sq, per stratum: {t['SQ'].tolist()} (source "
        f"{G9I['SQ_GRID'].tolist()})")
    out(f"  7 WS  ws2: {G9I['WS2_GRID'].tolist()} (shared)")
    assert t['shp'][2:] == (len(G9I['FCOMP_GRID']), len(G9I['FFLY_GRID']),
                            len(G9I['FPM_GRID']), len(G9I['KW_GRID']),
                            len(G9I['SQ_GRID']), len(G9I['WS2_GRID'])), \
        t['shp']
    FCG = list(G9I['FCOMP_GRID'])
    assert FCG == list(R.FCOMP_GRID)
    out("  the measured companion prior LNPI over the FC nodes (ln weight; "
        "the same array in all four cells: "
        + str(all(np.array_equal(TB[c]['LNPI'], t['LNPI']) for c in RUNS))
        + "): " + ', '.join(f"{f:.2f}: {v:+.2f}" for f, v in
                            zip(FCG, t['LNPI'])))
    w = np.exp(t['LNPI'] - np.max(t['LNPI']))
    w = w/w.sum()
    out("  normalized prior weights: " + ', '.join(
        f"{f:.2f}: {v:.4f}" for f, v in zip(FCG, w)))
    out("  a truth fraction of 0.10, 0.20, 0.35 is the FC node of index 1, 2, "
        "3 exactly (one node, the same in every stratum); each lies inside "
        "the support of the prior")
    out()

    # ---------------------------------------------------- identity 1
    out("IDENTITY 1: the real corrected histogram through this path against "
        f"{REF} (rows U50 = lnZ(0.5)-lnZ(0) marginal, U02 = the same at the "
        "node 0.10, U51 = marginal amplitude; last column = 2.0, corrected)")
    txt = io.open(REF, encoding='utf-8').read().split('\n')
    refs = {}
    for key in ('U50', 'U02', 'U51'):
        l = next(x for x in txt if x.startswith(key + ' '))
        body = l.split(': ', 1)[1]
        for part in body.split('; '):
            m = re.match(r"(simple|BE) (\d+) (.*)$", part.strip())
            refs[(key, m.group(1), int(m.group(2)))] = \
                m.group(3).split(' | ')[-1].strip()
    REAL = {}
    for c in RUNS:
        Tt = TB[c]
        r = read(Tt['Areal'][None], Tt['gS'], Tt['LNPI'])
        REAL[c] = {k: float(r[k][0]) for k in ('d', 'E', 'A', 'd10', 'E10')}
        for key, val in (('U50', r['d'][0]), ('U02', r['d10'][0]),
                         ('U51', r['A'][0])):
            want = refs[(key, c[0], c[1])]
            nd = len(want.split('.')[1])
            got = hup(val, nd)
            check(f"I1 {key} {cn(c)}", got == want.lstrip('+'),
                  f"this path {got} (unrounded {val:.12f}), committed {want}")
    out("  real sky, own tables: " + '; '.join(
        f"{cn(c)} E {REAL[c]['E']:.2f} E10 {REAL[c]['E10']:.2f} "
        f"A {REAL[c]['A']:.4f}" for c in RUNS))
    if not all(ok for _, ok in CHECKS):
        out("STOP: identity 1 failed; nothing else is run")
        save()
        sys.exit(1)
    out()

    # ---------------------------------------------------- truths
    out("TRUTHS: amplitude node and FC node pinned; FF, KW, WS at the joint "
        "maximum of the clean strata of the REAL corrected sky in the "
        "generating cell (each clean stratum maximized over its own FPM, SQ), "
        "FPM and SQ of each stratum at its maximum given those (truth_cells "
        "of calcs/dr4_t3_read.py on the corrected real tables; flat priors on "
        "these axes, so the largest likelihood is the largest posterior). "
        "Q4 is drawn at its own best cell but enters none of E, E10, A.")
    truths = [(a, f) for a in TRUTH_A for f in TRUTH_F]
    CELLS = {}
    for c in RUNS:
        Tt = TB[c]
        for (ta, tf) in truths:
            ai = R._node(Tt['gS'], ta, 'truth amplitude')
            fi = R._node(FCG, tf, 'truth fraction')
            cells = R.truth_cells(Tt['Areal'], ai, fi, list(CLEAN))
            CELLS[(c, ta, tf)] = (ai, fi, cells)
            c0 = cells[0]
            out(f"  [{cn(c)}] a {ta:.1f} f {tf:.2f}: FF {G9I['FFLY_GRID'][c0[2]]:g}"
                f" KW {G9I['KW_GRID'][c0[4]]:g} WS {G9I['WS2_GRID'][c0[6]]:g}"
                " | FPM Q1-Q4 " + '/'.join(f"{Tt['FPM'][cells[q][3]]:g}"
                                           for q in range(4))
                + " | SQ Q1-Q4 " + '/'.join(f"{Tt['SQ'][cells[q][5]]:g}"
                                            for q in range(4)))
    out()

    # ---------------------------------------------------- identity 2
    out("IDENTITY 2: the reader on the EXPECTED histogram of each truth (real "
        "counts per stratum and separation bin x the truth cell's "
        "probabilities, expected_hists of calcs/dr4_t3_read.py), own tables: "
        "the amplitude node with the largest posterior (LNPI-marginal read, "
        "the read of E and A) must be the truth's. Printed beside it, as "
        "description: the same with the fraction pinned at the truth's node, "
        "and the cross read (tables of the other realization).")
    id2 = []
    for c in RUNS:
        Tt = TB[c]
        To = TB[(c[0], OTHER[c[1]])]
        for (ta, tf) in truths:
            ai, fi, cells = CELLS[(c, ta, tf)]
            Hx = R.expected_hists(Tt, cells, pp, list(CLEAN))
            ro = read_hists(Hx, Tt)
            rx = read_hists(Hx, To)
            g = Tt['gS']
            ok = int(ro['pk'][0]) == ai
            id2.append(ok)
            out(f"  {'PASS' if ok else 'FAIL'} [{cn(c)}] truth a {ta:.1f} f "
                f"{tf:.2f}: peak {g[ro['pk'][0]]:.1f} (truth {g[ai]:.1f}); "
                f"pinned-at-truth-fraction peak {g[ro['pkf'][fi][0]]:.1f}; "
                f"E {ro['E'][0]:.2f} E10 {ro['E10'][0]:.2f} A "
                f"{ro['A'][0]:.3f} | cross read: peak {g[rx['pk'][0]]:.1f}, "
                f"E {rx['E'][0]:.2f} E10 {rx['E10'][0]:.2f} A {rx['A'][0]:.3f}")
    out(f"  identity 2: {sum(id2)} of {len(id2)} truths peak at their own "
        "amplitude node" + ('' if all(id2) else
                            ' -- A FAILURE HERE IS A FINDING (not tuned)'))
    out()

    # ---------------------------------------------------- mocks
    out(f"MOCKS: {NMOCK} skies per cell and truth; multinomial per stratum "
        "(Q1-Q4) and separation bin at the real counts (draw_mocks of "
        "calcs/dr4_t3_read.py); a separation bin the truth cell skips (NaN "
        "in the fitter) gets no pairs and is counted as lost. Seed of cell "
        f"index ic (order {', '.join(cn(c) for c in RUNS)}) and truth index "
        f"it (order {', '.join(f'a{a:.1f}/f{f:.2f}' for a, f in truths)}): "
        f"{SEED0} + 100*ic + it (numpy default_rng).")
    RES = {}
    lost_all = 0
    t_m = time.time()
    for ic, c in enumerate(RUNS):
        Tt = TB[c]
        co = (c[0], OTHER[c[1]])
        To = TB[co]
        for it, (ta, tf) in enumerate(truths):
            seed = SEED0 + 100*ic + it
            rng = np.random.default_rng(seed)
            ai, fi, cells = CELLS[(c, ta, tf)]
            Hq = {}
            lost = 0
            for q in range(4):
                row = R.cell_row(Tt['shp'], cells[q])
                cq = np.where(Tt['skip'][q][row], 0, cq_data[q])
                lost += int(cq_data[q].sum() - cq.sum())
                lp = np.where(np.repeat(Tt['skip'][q][row],
                                        Tt['mats'][q].shape[1]//nsb),
                              -np.inf, Tt['mats'][q][row])
                Hq[q] = R.draw_mocks(rng, lp, cq, NMOCK, pp['shape'])
                assert np.all(Hq[q].reshape(NMOCK, nsb, -1).sum(axis=2)
                              == cq[None, :]), 'mock pair count'
            lost_all += lost
            RES[(c, ta, tf, 'own')] = read_hists(Hq, Tt)
            RES[(c, ta, tf, 'cross')] = read_hists(Hq, To)
            out(f"  [{cn(c)}] truth a {ta:.1f} f {tf:.2f}: seed {seed}, lost "
                f"pairs per sky {lost}, read own ({cn(c)}) and cross "
                f"({cn(co)}) ({time.time()-t_m:.0f} s)")
    out(f"  lost pairs over all cells and truths (per sky, summed): {lost_all}")
    out()

    # ---------------------------------------------------- table
    def pct(x):
        p = np.percentile(x, [5, 50, 95])
        return p

    out("TABLE per cell, truth and read: share(E >= 12), share(A <= 0.01); "
        "5th/50th/95th percentiles of E, E10, A")
    for c in RUNS:
        for (ta, tf) in truths:
            for rd in ('own', 'cross'):
                r = RES[(c, ta, tf, rd)]
                sE = float(np.mean(r['E'] >= E_MARK))
                sA = float(np.mean(r['A'] <= A_MARK))
                pE, p10, pA = pct(r['E']), pct(r['E10']), pct(r['A'])
                out(f"  [{cn(c):<10}] a {ta:.1f} f {tf:.2f} {rd:<5}: "
                    f"P(E>=12) {sE:.3f}  P(A<=0.01) {sA:.3f} | E "
                    f"{pE[0]:+7.2f} {pE[1]:+7.2f} {pE[2]:+7.2f} | E10 "
                    f"{p10[0]:+7.2f} {p10[1]:+7.2f} {p10[2]:+7.2f} | A "
                    f"{pA[0]:.3f} {pA[1]:.3f} {pA[2]:.3f}")
    out()

    # ---------------------------------------------------- the lines
    out("LINES of the plan (skies with a true amplitude of 0.5; a fraction "
        "is CALIBRATED only if every cell passes in both reads):")
    verdict = {}
    for tf in TRUTH_F:
        for qty, mark, cmp_, lab in (('E', E_MARK, '>=', 'E reaches 12'),
                                     ('A', A_MARK, '<=', 'A at most 0.01')):
            fails = []
            for c in RUNS:
                for rd in ('own', 'cross'):
                    x = RES[(c, 0.5, tf, rd)][qty]
                    s = float(np.mean(x >= mark if cmp_ == '>=' else
                                      x <= mark))
                    if s > SHARE_MARK:
                        fails.append((c, rd, s))
            v = 'CALIBRATED' if not fails else 'NOT CALIBRATED'
            verdict[(tf, qty)] = v
            txt_ = (f"  f {tf:.2f}, {qty} ({lab} in at most 5%): {v}")
            if fails:
                txt_ += ' -- fails: ' + '; '.join(
                    f"{cn(c)} {rd} read {s:.3f}" for c, rd, s in fails)
                if all(rd == 'cross' for _, rd, _ in fails):
                    txt_ += (" -- only the cross-realization read fails: the "
                             "difference between realizations manufactures "
                             "exclusions (the plan's sentence)")
            out(txt_)
    out()

    # ---------------------------------------------------- truth 0
    out("DESCRIPTION, skies with a true amplitude of 0 (median [5th, 95th] "
        "of E, E10, A; share with E >= 12; share with A <= 0.01):")
    for tf in TRUTH_F:
        for c in RUNS:
            for rd in ('own', 'cross'):
                r = RES[(c, 0.0, tf, rd)]
                pE, p10, pA = pct(r['E']), pct(r['E10']), pct(r['A'])
                out(f"  f {tf:.2f} [{cn(c):<10}] {rd:<5}: E {pE[1]:+.2f} "
                    f"[{pE[0]:+.2f}, {pE[2]:+.2f}]  E10 {p10[1]:+.2f} "
                    f"[{p10[0]:+.2f}, {p10[2]:+.2f}]  A {pA[1]:.3f} "
                    f"[{pA[0]:.3f}, {pA[2]:.3f}]  P(E>=12) "
                    f"{float(np.mean(r['E'] >= E_MARK)):.3f}  P(A<=0.01) "
                    f"{float(np.mean(r['A'] <= A_MARK)):.3f}")
    out()
    nf = sum(not ok for _, ok in CHECKS)
    out(f"checks: {len(CHECKS) - nf} of {len(CHECKS)} pass; identity 2: "
        f"{sum(id2)} of {len(id2)}")
    out(f"run time {time.time()-T0:.0f} s (CPU; mocks {time.time()-t_m:.0f} s)")
    out("Moves no credence; changes no wording by itself.")
    save()


if __name__ == '__main__':
    main()
