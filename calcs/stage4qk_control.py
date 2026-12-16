"""Stage 4QK, the control of the draft line of the plan, computed on the OLD
stored tables of stage 4QI (no new run), so that the line is tried before it
is committed.

Draft line, per family, from the cross product between the two single
populations 31 and 101 at the reference node of data/stage4qi_sep.txt
(nuisances held as in calcs/stage4qi_look.py):
    S(0, a) = sum over cells of N d31 d101 / pbar,
    d_p = p_p(a) - p_p(0), pbar = the mean of the two populations' tables at
    amplitude 0 (the only reference the two new runs will have; the
    six-population reference of calcs/stage4qi_look.py printed beside),
    q(a) = sqrt(S(0, a)) / a for a = 0.3, 0.4, ..., 1.0.
"SMOOTH if S(0, a) rises from each of these nodes to the next and
max q / min q is below 1.5, in both laws; NOT SMOOTH otherwise."
Expected on the old tables: NOT SMOOTH. Also printed: the same for each of
the ten three-and-three splits of the six old populations (as
calcs/stage4qi_look.py, six-population reference), and their mean.
A negative S at a node is reported (q undefined there; the line would then
need a different form); nothing is redesigned here.

Identity first: S(0, 0.1), S(0, 0.3), S(0, 0.5), mean over the ten splits,
against data/stage4qi_sep.txt (the values of calcs/stage4qi_look.py, bar
5e-4); stops on a failure.

Run from the repository root:  py -X utf8 calcs/stage4qk_control.py
Output data/stage4qk_control.txt (refuses to overwrite). Stored EDR3 tables
only; no fit; no GPU; no DR4 file; describes the forward model; moves no
credence.
"""
import datetime
import gc
import itertools
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
OUTP = os.path.join(ROOT, 'data', 'stage4qk_control.txt')
T0 = time.time()

# layout and reference node: copied from calcs/stage4qi_look.py L38-47
SHAPE = (13, 6, 2, 8, 4, 4, 4)          # (A, FC, FF, FPM, KW, SQ, WS)
AGRID = np.round(np.arange(13)*0.1, 1)
FC, FF, KW, WS = 1, 0, 2, 1
FPM = {0: 5, 1: 2, 2: 2}
SQ = {0: 0, 1: 1, 2: 2}
NQB = {0: [2203, 835, 399, 81], 1: [2372, 736, 356, 54], 2: [2635, 602, 242, 38]}
NSB, NV, NG = 4, 20, 6
NC = NSB*NV*NG
IDENT = {'simple': {1: 2.6776, 3: 8.7967, 5: 56.8630}, 'BE': {1: 2.2337, 3: 6.0142, 5: 31.5521}}
TOL_ID = 5e-4
LINE_NODES = list(range(3, 11))         # a = 0.3 ... 1.0
RATIO_BAR = 1.5
LINES = []


def out(s=''):
    print(s, flush=True)
    LINES.append(s)


def row(a, fc, ff, fpm, kw, sq, ws):
    return int(np.ravel_multi_index((a, fc, ff, fpm, kw, sq, ws), SHAPE))


def line_of(S):
    """S: dict node -> S(0, a) -> (q dict, ratio, rises, word, negatives)"""
    neg = [AGRID[i] for i in LINE_NODES if S[i] <= 0]
    q = {i: (np.sqrt(S[i])/AGRID[i] if S[i] > 0 else float('nan'))
         for i in LINE_NODES}
    rises = all(S[LINE_NODES[k + 1]] > S[LINE_NODES[k]]
                for k in range(len(LINE_NODES) - 1))
    qs = [q[i] for i in LINE_NODES]
    ratio = (max(qs)/min(qs)) if not neg else float('nan')
    smooth = (not neg) and rises and ratio < RATIO_BAR
    return q, ratio, rises, smooth, neg


def fmt_line(lab, S):
    q, ratio, rises, smooth, neg = line_of(S)
    out(f'  {lab}')
    out('    S(0,a): ' + '  '.join(f'{AGRID[i]:.1f} {S[i]:8.3f}' for i in LINE_NODES))
    out('    q(a):   ' + '  '.join(f'{AGRID[i]:.1f} {q[i]:8.3f}' for i in LINE_NODES))
    falls = [f'{AGRID[LINE_NODES[k]]:.1f}->{AGRID[LINE_NODES[k + 1]]:.1f}'
             for k in range(len(LINE_NODES) - 1)
             if not S[LINE_NODES[k + 1]] > S[LINE_NODES[k]]]
    out(f'    rises at every step: {"yes" if rises else "no (does not rise at " + ", ".join(falls) + ")"}; '
        f'max q / min q = {ratio:.3f} (bar {RATIO_BAR}); '
        f'{"NEGATIVE S at " + ", ".join(f"{x:.1f}" for x in neg) + "; " if neg else ""}'
        f'{"SMOOTH" if smooth else "NOT SMOOTH"} (this family)')
    return smooth, neg


def main():
    if os.path.exists(OUTP):
        raise SystemExit('output exists: ' + OUTP)
    out('STAGE 4QK, the control of the draft line on the OLD 4QI tables. Script '
        'calcs/stage4qk_control.py, run '
        + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC') + '.')
    out('Stored EDR3 tables only; no fit; no GPU; no DR4 file; describes the forward model; '
        'moves no credence. Nuisances held at the reference node of data/stage4qi_sep.txt.')
    import stage4qi_read as QI
    G2 = QI.G2
    Nw = np.concatenate([np.repeat(np.asarray(NQB[q], float), NV*NG) for q in QI.CLEAN])
    splits = [(x, tuple(p for p in QI.POPS if p not in x))
              for x in itertools.combinations(QI.POPS, 3) if QI.POPS[0] in x]
    assert len(splits) == 10
    word = {}
    anyneg = {}
    for law in QI.FAMS:
        Pp = {}
        for p in QI.POPS:
            tag = QI.tag_of(law, p)
            f = G2.files31(tag, law, 'data', seed=p)
            T = QI.load_single(dict(law=law, pop=p, tag=tag, f=f, w=QI.W_I, id='x', lab=tag))
            assert tuple(T['shp']) == (13, 4) + SHAPE[1:], T['shp']
            M = np.zeros((13, 3*NC))
            for k, q in enumerate(QI.CLEAN):
                m = T['mats'][q]
                assert m.shape == (int(np.prod(SHAPE)), NC), m.shape
                for a in range(13):
                    r = row(a, FC, FF, FPM[q], KW, SQ[q], WS)
                    assert not T['skip'][q][r].any()
                    M[a, k*NC:(k + 1)*NC] = np.exp(m[r])
            del T
            gc.collect()
            Pp[p] = M
        P6 = sum(Pp[p] for p in QI.POPS)/6.0
        w6 = Nw/P6[0]
        PX = [sum(Pp[p] for p in xs)/3.0 for xs, ys in splits]
        PY = [sum(Pp[p] for p in ys)/3.0 for xs, ys in splits]
        out('')
        out(f'==== [{law}] six populations loaded ({time.time() - T0:.0f} s)')
        # identity
        ok = True
        for ai, ref in IDENT[law].items():
            v = float(np.mean([np.sum(w6*(X[ai] - X[0])*(Y[ai] - Y[0])) for X, Y in zip(PX, PY)]))
            good = abs(v - ref) <= TOL_ID
            ok &= good
            out(f'  identity {"PASS" if good else "FAIL"}: S({AGRID[ai]:.1f}) mean over splits '
                f'{v:.5f}, data/stage4qi_sep.txt {ref:.4f}')
        if not ok:
            with open(OUTP, 'w', encoding='utf-8', newline='\n') as fo:
                fo.write('\n'.join(LINES) + '\n')
            raise SystemExit('identity failed; stopped')
        # the draft line: the single pair (31, 101)
        d31 = {i: Pp[31][i] - Pp[31][0] for i in range(13)}
        d101 = {i: Pp[101][i] - Pp[101][0] for i in range(13)}
        pbar2 = 0.5*(Pp[31][0] + Pp[101][0])
        assert np.all(pbar2 > 0)
        w2 = Nw/pbar2
        S2 = {i: float(np.sum(w2*d31[i]*d101[i])) for i in range(13)}
        S2b = {i: float(np.sum(w6*d31[i]*d101[i])) for i in range(13)}
        out('  THE DRAFT LINE, single pair (31, 101):')
        sm, ng = fmt_line('reference pbar = mean of 31 and 101 at amplitude 0 (the form for the new runs)', S2)
        word[law] = sm
        anyneg[law] = ng
        out('    all nodes 0.1-1.2, S(0,a): ' + '  '.join(f'{AGRID[i]:.1f} {S2[i]:.3f}' for i in range(1, 13)))
        fmt_line('the same with the six-population reference of calcs/stage4qi_look.py (comparison)', S2b)
        # the ten splits
        out('  comparison: the ten three-and-three splits (six-population reference)')
        Ssp = []
        nsm = 0
        for (xs, ys), X, Y in zip(splits, PX, PY):
            S = {i: float(np.sum(w6*(X[i] - X[0])*(Y[i] - Y[0]))) for i in range(13)}
            Ssp.append(S)
            q, ratio, rises, smooth, neg = line_of(S)
            nsm += smooth
            out(f'    {xs} x {ys}: q ' + ' '.join(f'{q[i]:.2f}' for i in LINE_NODES)
                + f'; rises {"yes" if rises else "no"}; ratio {ratio:.3f}; '
                + ('negative at ' + ','.join(f'{x:.1f}' for x in neg) + '; ' if neg else '')
                + ('SMOOTH' if smooth else 'NOT SMOOTH'))
        out(f'    splits SMOOTH: {nsm} of 10')
        Sm = {i: float(np.mean([S[i] for S in Ssp])) for i in range(13)}
        fmt_line('mean over the ten splits', Sm)
        del Pp, P6, PX, PY
        gc.collect()
    out('')
    out('THE DRAFT LINE ON THE OLD TABLES (pair 31, 101; pair reference): simple '
        f'{"SMOOTH" if word["simple"] else "NOT SMOOTH"}, BE {"SMOOTH" if word["BE"] else "NOT SMOOTH"} '
        f'-> {"SMOOTH" if all(word.values()) else "NOT SMOOTH"} (expected: NOT SMOOTH)'
        + ('' if not any(anyneg.values()) else
           '; NEGATIVE S at a node of the line: ' + '; '.join(f'{k} {v}' for k, v in anyneg.items() if v)
           + ' (the line would need a different form)'))
    out(f'({time.time() - T0:.0f} s)')
    with open(OUTP, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(LINES) + '\n')


if __name__ == '__main__':
    main()
