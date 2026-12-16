"""Stage 4QI, the expected separation: an independent recomputation of the deciding numbers
of data/stage4qi_sep.txt (written by the main session, not by the author of
calcs/stage4qi_sep.py; shares with it only the loader of calcs/stage4qi_read.py).

Part 1 (the check). With its own index arithmetic it rebuilds, at the reference node printed in
data/stage4qi_sep.txt, the amplitude steps 0 -> 0.3 and 0 -> 0.5 and the ten nuisance
directions, and recomputes: for the split X = {31, 202, 404}, Y = {101, 303, 505}, S(0.3),
S_free(0.3) and the held log-likelihood difference of a Newtonian sky of expected counts drawn
from one half and read with the other; and the mean over the ten splits of S(0.3) and
S_free(0.3). Compared with the values printed there (printed to three or four decimals).

Part 2 (description, added after the outcome had been seen; not in the plan). The same
matrices with only a part of the nuisances free: the seven noise directions free and the three
companion directions held, and the reverse. Asked for by a reader of the outcome, who pointed
out that the share one direction takes alone does not say what holding a group would return.

Run from the repository root:  py -X utf8 calcs/stage4qi_sep_check.py
Output data/stage4qi_sep_check.txt (refuses to overwrite). EDR3 stored tables only; no fit;
moves no credence."""
import datetime
import gc
import io
import itertools
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
OUTP = os.path.join(ROOT, 'data', 'stage4qi_sep_check.txt')
SEP = os.path.join(ROOT, 'data', 'stage4qi_sep.txt')

# the layout and the reference node, copied from data/stage4qi_sep.txt (lines NODE LAYOUT and
# REFERENCE NODE; the same node in both families)
SHAPE = (13, 6, 2, 8, 4, 4, 4)          # (A, FC, FF, FPM, KW, SQ, WS)
A0, A3, A5 = 0, 3, 5                     # amplitudes 0, 0.3, 0.5
FC, FF, KW, WS = 1, 0, 2, 1              # FC 0.1, FF index 0, KW index 2, WS 0.045
FPM = {0: 5, 1: 2, 2: 2}                 # Q1 3.0, Q2 1.8, Q3 1.8
SQ = {0: 0, 1: 1, 2: 2}
# real pairs per clean stratum and separation bin (the pair line of data/stage4qi_read.txt)
NQB = {0: [2203, 835, 399, 81], 1: [2372, 736, 356, 54], 2: [2635, 602, 242, 38]}
X, Y = (31, 202, 404), (101, 303, 505)
# order of the nuisance directions built below: fc, ff, kw, ws, fpm x3, sq x3
COMP = [0, 1, 2]                         # companion fractions and companion motion scale
NOISE = [3, 4, 5, 6, 7, 8, 9]            # second noise width, first noise factors, wide scales
LINES = []


def out(s=''):
    print(s)
    LINES.append(s)


def row(a, fc, ff, fpm, kw, sq, ws):
    return int(np.ravel_multi_index((a, fc, ff, fpm, kw, sq, ws), SHAPE))


def rows_of(q):
    """name -> row, for stratum q: the reference, the amplitude steps and both neighbours of
    every nuisance axis (None where the grid ends)"""
    ref = dict(a=A0, fc=FC, ff=FF, fpm=FPM[q], kw=KW, sq=SQ[q], ws=WS)
    r = {'ref': row(**ref), 'amp3': row(**dict(ref, a=A3)), 'amp5': row(**dict(ref, a=A5))}
    size = dict(fc=SHAPE[1], ff=SHAPE[2], fpm=SHAPE[3], kw=SHAPE[4], sq=SHAPE[5], ws=SHAPE[6])
    for ax in ('fc', 'ff', 'fpm', 'kw', 'sq', 'ws'):
        for sgn, nm in ((-1, 'lo'), (+1, 'hi')):
            i = ref[ax] + sgn
            r[ax + nm] = row(**dict(ref, **{ax: i})) if 0 <= i < size[ax] else None
    return r


def proj(Faa, Fan, Fnn, free):
    """the amplitude's squared distance with the nuisance directions `free` projected out"""
    if not free:
        return float(Faa)
    return float(Faa - Fan[free] @ np.linalg.solve(Fnn[np.ix_(free, free)], Fan[free]))


def main():
    if os.path.exists(OUTP):
        raise SystemExit('output exists: ' + OUTP)
    import stage4qi_read as QI
    G2 = QI.G2
    septxt = io.open(SEP, encoding='utf-8').read()
    out('STAGE 4QI, the expected separation: independent recomputation of the deciding numbers of '
        'data/stage4qi_sep.txt (calcs/stage4qi_sep_check.py; run '
        + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M UTC') + ')')
    out('EDR3 stored tables only; no fit; moves no credence. Part 2 is description added after the '
        'outcome had been seen (not in the plan).')
    splits = [(x, tuple(p for p in QI.POPS if p not in x))
              for x in itertools.combinations(QI.POPS, 3) if QI.POPS[0] in x]
    assert len(splits) == 10 and (X, Y) in splits
    nok = ntot = 0
    for law in QI.FAMS:
        P = {}                               # pop -> q -> name -> probabilities (480,)
        for p in QI.POPS:
            tag = QI.tag_of(law, p)
            f = G2.files31(tag, law, 'data', seed=p)
            T = QI.load_single(dict(law=law, pop=p, tag=tag, f=f, w=QI.W_I, id='x', lab=tag))
            assert tuple(T['shp']) == (13, 4) + SHAPE[1:], T['shp']
            P[p] = {}
            for q in QI.CLEAN:
                m = T['mats'][q]
                assert m.shape[0] == int(np.prod(SHAPE)), m.shape
                P[p][q] = {k: (np.exp(m[r]) if r is not None else None)
                           for k, r in rows_of(q).items()}
                for k, r in rows_of(q).items():
                    if r is not None:
                        assert not T['skip'][q][r].any()
            del T
            gc.collect()

        def comb(pops, q, k):
            return sum(P[p][q][k] for p in pops)/len(pops)

        def vecs(pops):
            """-> p0, p(0.3), p(0.5) (3*480,) and D (ten nuisance directions, 3*480)"""
            p0 = np.concatenate([comb(pops, q, 'ref') for q in QI.CLEAN])
            p3 = np.concatenate([comb(pops, q, 'amp3') for q in QI.CLEAN])
            p5 = np.concatenate([comb(pops, q, 'amp5') for q in QI.CLEAN])
            D = []

            def nd(q, ax):
                lo, hi = P[pops[0]][q][ax + 'lo'], P[pops[0]][q][ax + 'hi']
                if lo is not None and hi is not None:
                    return 0.5*(comb(pops, q, ax + 'hi') - comb(pops, q, ax + 'lo'))
                if hi is not None:
                    return comb(pops, q, ax + 'hi') - comb(pops, q, 'ref')
                return comb(pops, q, 'ref') - comb(pops, q, ax + 'lo')
            for ax in ('fc', 'ff', 'kw', 'ws'):                  # shared axes: all strata move
                D.append(np.concatenate([nd(q, ax) for q in QI.CLEAN]))
            for ax in ('fpm', 'sq'):                             # one direction per stratum
                for q in QI.CLEAN:
                    D.append(np.concatenate([nd(qq, ax) if qq == q else np.zeros(480)
                                             for qq in QI.CLEAN]))
            return p0, p3, p5, np.array(D)

        Nw = np.concatenate([np.repeat(np.asarray(NQB[q], float), 120) for q in QI.CLEAN])
        # reorder the directions to fc, ff, kw, ws, fpm x3, sq x3 (as COMP and NOISE assume)
        res = {a: [] for a in ('0.3', '0.5')}
        one = None
        for xs, ys in splits:
            p0x, p3x, p5x, DX = vecs(xs)
            p0y, p3y, p5y, DY = vecs(ys)
            pbar = 0.5*(p0x + p0y)
            assert np.all(pbar > 0)
            w = Nw/pbar
            Fnn = (DX*w) @ DY.T
            Fnn = 0.5*(Fnn + Fnn.T)
            for a, ax_, ay_ in (('0.3', p3x - p0x, p3y - p0y), ('0.5', p5x - p0x, p5y - p0y)):
                Faa = float(np.sum(w*ax_*ay_))
                Fan = 0.5*((DX*w) @ ay_ + (DY*w) @ ax_)
                res[a].append([Faa, proj(Faa, Fan, Fnn, COMP + NOISE), proj(Faa, Fan, Fnn, NOISE),
                               proj(Faa, Fan, Fnn, COMP)])
            if (xs, ys) == (X, Y):
                one = dict(S=res['0.3'][-1][0], Sf=res['0.3'][-1][1],
                           hxy=float(np.sum(Nw*p0x*(np.log(p0y) - np.log(p3y)))),
                           hyx=float(np.sum(Nw*p0y*(np.log(p0x) - np.log(p3x)))),
                           ev=float(np.linalg.eigvalsh(Fnn)[0]))
        R3, R5 = np.array(res['0.3']), np.array(res['0.5'])
        # the values printed by calcs/stage4qi_sep.py
        blk = septxt.split('==================== [' + law + ']')[1]
        m = re.search(re.escape('X [31, 202, 404], Y [101, 303, 505]:') +
                      r'.*?a 0\.3: S ([-\d.]+), S_free ([-\d.]+)', blk)
        ma = re.search(r'drawn from half A, read with half B: .*?a 0\.3: held ([-\d.]+)', blk)
        mb = re.search(r'drawn from half B, read with half A: .*?a 0\.3: held ([-\d.]+)', blk)
        ms = re.search(r'\n    a 0\.3: S ([-\d.]+) \+- [\d.]+; .*?\n\s+S_free ([-\d.]+) \+- ', blk)
        ref = [float(m.group(1)), float(m.group(2)), float(ma.group(1)), float(mb.group(1)),
               float(ms.group(1)), float(ms.group(2))]
        mine = [one['S'], one['Sf'], one['hxy'], one['hyx'], float(R3[:, 0].mean()),
                float(R3[:, 1].mean())]
        names = ['S(0.3), split X/Y', 'S_free(0.3), split X/Y',
                 'held lnL difference, drawn from A read with B',
                 'held lnL difference, drawn from B read with A',
                 'S(0.3), mean over the ten splits', 'S_free(0.3), mean over the ten splits']
        tols = [6e-4, 6e-4, 6e-5, 6e-5, 6e-5, 6e-5]
        out('[' + law + '] PART 1, the check')
        for nm, a, b, t in zip(names, mine, ref, tols):
            ok = abs(a - b) <= t
            nok += ok
            ntot += 1
            out('  %s %s: recomputed %.5f, printed %s, |difference| %.1e (bar %.0e)'
                % ('PASS' if ok else 'FAIL', nm, a, b, abs(a - b), t))
        out('  split X/Y: smallest eigenvalue of the nuisance matrix %.4g' % one['ev'])
        out('[' + law + '] PART 2, description (mean and standard deviation over the ten splits; the '
            'spread understates the scatter, see the stand-in test of data/stage4qi_sep.txt)')
        for a, RR in (('0.3', R3), ('0.5', R5)):
            mu, sd = RR.mean(axis=0), RR.std(axis=0, ddof=1)
            out('  a %s: S all held %.3f +- %.3f; all ten free %.3f +- %.3f; the seven noise directions '
                'free, companions held %.3f +- %.3f; the three companion directions free, noise held '
                '%.3f +- %.3f' % (a, mu[0], sd[0], mu[1], sd[1], mu[2], sd[2], mu[3], sd[3]))
            out('         square roots %.3f, %.3f, %.3f, %.3f; halves (expected log-likelihood '
                'difference) %.2f, %.2f, %.2f, %.2f'
                % (tuple(np.sqrt(np.maximum(mu, 0))) + tuple(0.5*mu)))
        del P
        gc.collect()
    out('checks: %d of %d PASS' % (nok, ntot))
    io.open(OUTP, 'w', encoding='utf-8', newline='\n').write('\n'.join(LINES) + '\n')


if __name__ == '__main__':
    main()
