"""Stage 4QI, the look at the uneven growth of the distance (plan: calcs/stage4qi_spec.md,
addition of 2026-12-16 22:29 UTC, public in commit c940ddc). Four questions, answered as
description; no line, no verdict word.

  0. identity: S(0.1), S(0.3), S(0.5) (nuisances held at the reference node, mean over the ten
     splits) against data/stage4qi_sep.txt to 5e-4; stops on a failure.
  1. shares of S per separation bin, velocity bin and angle group at 0.1, 0.3, 0.5.
  2. S from 0 to every node 0.1 ... 1.2 and between neighbouring nodes; the same own-squared.
  3. the model's cut on scaled speed, quoted from the code, against the velocity bin edges; the
     probability above the Newtonian bound sqrt(2) per node.
  4. S with near-empty cells left out; the expected log-likelihood difference of a Newtonian sky
     of expected counts beside S/2.

Cross products as in calcs/stage4qi_sep_check.py: split X = three populations (containing 31),
Y = the other three; S = sum N dX dY / pbar, pbar = the six-population reference table.

Run from the repository root:  py -X utf8 calcs/stage4qi_look.py
Output data/stage4qi_look.txt (refuses to overwrite). Stored EDR3 tables only; no fit; no GPU;
no DR4 file; describes the forward model, not the sky; moves no credence."""
import datetime
import gc
import io
import itertools
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
OUTP = os.path.join(ROOT, 'data', 'stage4qi_look.txt')
T0 = time.time()

# layout and reference node, copied from data/stage4qi_sep.txt (NODE LAYOUT, REFERENCE NODE),
# as in calcs/stage4qi_sep_check.py
SHAPE = (13, 6, 2, 8, 4, 4, 4)          # (A, FC, FF, FPM, KW, SQ, WS)
AGRID = np.round(np.arange(13)*0.1, 1)
FC, FF, KW, WS = 1, 0, 2, 1
FPM = {0: 5, 1: 2, 2: 2}
SQ = {0: 0, 1: 1, 2: 2}
NQB = {0: [2203, 835, 399, 81], 1: [2372, 736, 356, 54], 2: [2635, 602, 242, 38]}
NSB, NV, NG = 4, 20, 6
NC = NSB*NV*NG
# values to match (data/stage4qi_sep.txt, means over the ten splits)
IDENT = {'simple': {1: 2.6776, 3: 8.7967, 5: 56.8630}, 'BE': {1: 2.2337, 3: 6.0142, 5: 31.5521}}
TOL_ID = 5e-4
# velocity bin edges: the expression of calcs/stage9i_finealpha.py:201 and stage9j_stdext.py:184
VE = np.logspace(np.log10(0.02), np.log10(6.0), 21)
VE_SRC = 'VE = np.logspace(np.log10(0.02), np.log10(6.0), 21)'
SBN = ['0.2-2', '2-6', '6-20', '20-50']
LAWN = {'simple': 'simple', 'BE': 'occupation (BE)'}
LINES = []


def out(s=''):
    print(s, flush=True)
    LINES.append(s)


def row(a, fc, ff, fpm, kw, sq, ws):
    return int(np.ravel_multi_index((a, fc, ff, fpm, kw, sq, ws), SHAPE))


def quote(path, pats, maxn=40):
    """print file:line for every line of `path` containing one of `pats`"""
    n = 0
    with io.open(os.path.join(ROOT, path), encoding='utf-8') as f:
        for i, ln in enumerate(f, 1):
            if any(p in ln for p in pats):
                out('    %s:%d: %s' % (path, i, ln.rstrip()))
                n += 1
                if n >= maxn:
                    out('    (... stopped after %d lines)' % maxn)
                    return


def main():
    if os.path.exists(OUTP):
        raise SystemExit('output exists: ' + OUTP)
    out('STAGE 4QI, a look at the uneven growth of the distance (plan: calcs/stage4qi_spec.md, '
        'addition of 2026-12-16 22:29 UTC, plan commit c940ddc). Script calcs/stage4qi_look.py. Run '
        + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC') + '.')
    out('Stored EDR3 tables only; no fit; no GPU; no DR4 file. Describes the forward model, not the '
        'sky; moves no credence. Description only, no verdict word.')
    out('Notation: S(a, b) = sum over cells of N dX dY / pbar with dX = pX(b) - pX(a) (X = three '
        'populations), dY the same for the other three, pbar = six-population table at the '
        'reference node, amplitude 0; N = real pairs of the stratum and separation bin; mean over '
        'the ten splits (X contains population 31). "own" = the six-population table squared with '
        'itself (contains the sampling term). Nuisances held at the reference node throughout.')
    # the source lines of the bin edges
    for pth in ('calcs/stage9i_finealpha.py', 'calcs/stage9j_stdext.py'):
        txt = io.open(os.path.join(ROOT, pth), encoding='utf-8').read().splitlines()
        hits = [i + 1 for i, l in enumerate(txt) if l.strip() == VE_SRC]
        assert len(hits) == 1, (pth, hits)
        out('velocity bin edges from %s:%d: %s' % (pth, hits[0], VE_SRC))
    out('  scaled speed = projected relative speed / (0.9417 sqrt(M/s)) on the data side '
        '(stage9i_finealpha.py:192), |v|/vc with vc = 2 pi sqrt(M/s) on the model side (:411, :442); '
        'values are clipped to [0.021, 5.9] before binning (:239, :450), so speeds above 6.0 fall '
        'in the last bin')
    for i in range(NV):
        out('  v%02d [%.4f, %.4f)' % (i + 1, VE[i], VE[i + 1]))

    import stage4qi_read as QI
    G2, R = QI.G2, QI.R
    # real pairs per cell (as calcs/stage4qi_sep.py:356-363)
    pp = R.pairs({'source': 'edr3'})
    assert R.rot_on() and bool(pp['L']['rot'])
    _, H0q = R.boot_hists(pp, 1, [0, 1, 2, 3], identity=True)
    Hreal = np.concatenate([np.asarray(H0q[q][0], float) for q in QI.CLEAN])
    assert Hreal.size == 3*NC
    for k, q in enumerate(QI.CLEAN):
        nsb = Hreal[k*NC:(k + 1)*NC].reshape(NSB, -1).sum(axis=1)
        assert np.allclose(nsb, NQB[q]), (q, nsb)
    out('real pairs per cell rebuilt (R.pairs, T3_ROT=1); totals per stratum and separation bin '
        'equal the pair line of data/stage4qi_sep.txt; clean pairs %d' % int(Hreal.sum()))
    Nw = np.concatenate([np.repeat(np.asarray(NQB[q], float), NV*NG) for q in QI.CLEAN])
    splits = [(x, tuple(p for p in QI.POPS if p not in x))
              for x in itertools.combinations(QI.POPS, 3) if QI.POPS[0] in x]
    assert len(splits) == 10
    # cell labels in the concatenated vector (stratum, sep bin, v bin, angle group)
    lab = np.array([(k, sb, v, g) for k in range(3) for sb in range(NSB) for v in range(NV)
                    for g in range(NG)])
    RES = {}
    for law in QI.FAMS:
        P = {}                                  # pop -> (13, 1440) probabilities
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
            P[p] = M
        P6 = sum(P[p] for p in QI.POPS)/6.0
        pbar = P6[0]
        assert np.all(pbar > 0)
        w = Nw/pbar
        PX = [sum(P[p] for p in xs)/3.0 for xs, ys in splits]
        PY = [sum(P[p] for p in ys)/3.0 for xs, ys in splits]
        RES[law] = dict(P6=P6, PX=PX, PY=PY, w=w)
        del P
        gc.collect()
        out('[%s] six populations loaded (%.0f s)' % (law, time.time() - T0))

    def cellS(law, a, b, mask=None, weight=None):
        """per-split vectors of per-cell contributions to S(a, b) -> (10, 1440)"""
        D = RES[law]
        ww = D['w'] if weight is None else weight
        C = np.array([ww*(X[b] - X[a])*(Y[b] - Y[a]) for X, Y in zip(D['PX'], D['PY'])])
        if mask is not None:
            C = C*mask
        return C

    def ownS(law, a, b, mask=None):
        D = RES[law]
        d = D['P6'][b] - D['P6'][a]
        c = D['w']*d*d
        return float(np.sum(c if mask is None else c*mask))

    # ---------------- 0. identity
    out('')
    out('==== 0. IDENTITY (S from amplitude 0, nuisances held, mean over the ten splits, against '
        'data/stage4qi_sep.txt, bar %.0e)' % TOL_ID)
    allok = True
    for law in QI.FAMS:
        for ai, ref in IDENT[law].items():
            v = float(cellS(law, 0, ai).sum(axis=1).mean())
            ok = abs(v - ref) <= TOL_ID
            allok &= ok
            out('  %s [%s] S(%.1f): %.5f, printed %.4f, |difference| %.1e'
                % ('PASS' if ok else 'FAIL', law, AGRID[ai], v, ref, abs(v - ref)))
    out('IDENTITY overall: %s' % ('PASS' if allok else 'FAIL'))
    if not allok:
        io.open(OUTP, 'w', encoding='utf-8', newline='\n').write('\n'.join(LINES) + '\n')
        raise SystemExit('identity failed; stopped')

    # ---------------- 1. shares
    out('')
    out('==== 1. WHERE S COMES FROM: shares of S(0, a) (mean over splits) per separation bin, '
        'velocity bin and angle group (strata summed; shares can be negative in single groups)')
    for law in QI.FAMS:
        for ai in (1, 3, 5):
            c = cellS(law, 0, ai).mean(axis=0)
            S = c.sum()
            out('  [%s] a %.1f: S %.4f' % (law, AGRID[ai], S))
            sb = [c[lab[:, 1] == i].sum()/S for i in range(NSB)]
            out('    separation bin (kAU)  ' + '  '.join('%s %.3f' % (n, x) for n, x in zip(SBN, sb)))
            vb = [c[lab[:, 2] == i].sum()/S for i in range(NV)]
            out('    velocity bin  ' + '  '.join('v%02d %.3f' % (i + 1, x) for i, x in enumerate(vb)))
            gb = [c[lab[:, 3] == i].sum()/S for i in range(NG)]
            out('    angle group (deg) ' + '  '.join('%d-%d %.3f' % (15*i, 15*i + 15, x)
                                                     for i, x in enumerate(gb)))
            st = [c[lab[:, 0] == i].sum()/S for i in range(3)]
            out('    stratum (not asked) ' + '  '.join('Q%d %.3f' % (i + 1, x) for i, x in enumerate(st)))
        # the step 0.3 -> 0.5 itself: which cells carry the increase
        c3 = cellS(law, 0, 3).mean(axis=0)
        c5 = cellS(law, 0, 5).mean(axis=0)
        dc = c5 - c3
        out('  [%s] increase S(0,0.5) - S(0,0.3) = %.3f: by separation bin %s; by velocity bin %s'
            % (law, dc.sum(), ' '.join('%s %.2f' % (n, dc[lab[:, 1] == i].sum()) for i, n in enumerate(SBN)),
               ' '.join('v%02d %.2f' % (i + 1, dc[lab[:, 2] == i].sum()) for i in range(NV)
                        if abs(dc[lab[:, 2] == i].sum()) >= 0.05)))
        o = np.argsort(-c5)[:12]
        P6 = RES[law]['P6']
        out('    the twelve cells with the largest share of S(0, 0.5) (stratum, sep bin, v bin, angle '
            'group): share of S(0,0.5); share of S(0,0.3); p at a 0 / 0.3 / 0.5 (six combined); real pairs')
        for j in o:
            k, s_, v, g = lab[j]
            out('      Q%d %s v%02d g%d: %.3f; %.3f; %.2e / %.2e / %.2e; %d'
                % (k + 1, SBN[s_], v + 1, g + 1, c5[j]/c5.sum(), c3[j]/c3.sum(),
                   P6[0][j], P6[3][j], P6[5][j], int(Hreal[j])))
        cum = np.cumsum(np.sort(c5)[::-1])/c5.sum()
        out('    number of cells (of 1440) that carry half / 80 per cent / 95 per cent of S(0,0.5): %d / %d / %d;'
            ' of S(0,0.3): %s' % (np.searchsorted(cum, 0.5) + 1, np.searchsorted(cum, 0.8) + 1,
                                  np.searchsorted(cum, 0.95) + 1,
                                  ' / '.join(str(np.searchsorted(np.cumsum(np.sort(c3)[::-1])/c3.sum(), t) + 1)
                                             for t in (0.5, 0.8, 0.95))))

    # ---------------- 2. continuity
    out('')
    out('==== 2. IS THE GROWTH CONTINUOUS: S(0, a) and S between neighbouring nodes, mean +- sd over '
        'the ten splits (the sd understates the scatter: the splits share the six tables), sqrt beside; '
        '"own" = six-population table squared with itself')
    for law in QI.FAMS:
        out('  [%s] from amplitude 0' % law)
        for ai in range(1, 13):
            s = cellS(law, 0, ai).sum(axis=1)
            o_ = ownS(law, 0, ai)
            out('    S(0, %.1f) %9.3f +- %7.3f  sqrt %6.3f  sqrt/a %6.2f   own %9.3f sqrt %6.3f'
                % (AGRID[ai], s.mean(), s.std(ddof=1), np.sqrt(max(s.mean(), 0)),
                   np.sqrt(max(s.mean(), 0))/AGRID[ai], o_, np.sqrt(o_)))
        out('  [%s] between neighbouring nodes (weight 1/pbar at amplitude 0, the plan\'s form; '
            'ALTERNATIVE, marked: weight 1/p6 at the lower node of the step)' % law)
        for ai in range(12):
            s = cellS(law, ai, ai + 1).sum(axis=1)
            o_ = ownS(law, ai, ai + 1)
            wl = Nw/RES[law]['P6'][ai]
            s2 = cellS(law, ai, ai + 1, weight=wl).sum(axis=1)
            out('    S(%.1f, %.1f) %8.3f +- %6.3f  sqrt %6.3f   own %8.3f sqrt %6.3f   ALT(lower-node '
                'weight) %8.3f sqrt %6.3f'
                % (AGRID[ai], AGRID[ai + 1], s.mean(), s.std(ddof=1), np.sqrt(max(s.mean(), 0)), o_,
                   np.sqrt(o_), s2.mean(), np.sqrt(max(s2.mean(), 0))))
        # per separation bin: neighbour steps (not asked, helps locate a jump)
        out('  [%s] neighbour steps per separation bin (mean over splits; not asked, to locate a step)' % law)
        for ai in range(12):
            c = cellS(law, ai, ai + 1).mean(axis=0)
            out('    %.1f->%.1f  ' % (AGRID[ai], AGRID[ai + 1])
                + '  '.join('%s %7.3f' % (n, c[lab[:, 1] == i].sum()) for i, n in enumerate(SBN)))

    # ---------------- 3. the cut and the edges
    out('')
    out('==== 3. A HARD EDGE OF THE MODEL AGAINST THE HISTOGRAM EDGES')
    out('  the model-side lines (selection ceiling, its constants, the boost table, the eccentricity '
        'law with eta, the floor of the cell probability):')
    for pth in ('calcs/stage9i_finealpha.py', 'calcs/stage9j_stdext.py'):
        quote(pth, ['V0_CEIL =', 'CS_CEIL =', 'keep = vmag', '+ CS_CEIL*sg0', 'vtn = (vmag',
                    'np.clip(vts', 'p0 = np.maximum(h', 'tab_a = 1.0 + al', 'bst = np.interp',
                    'def e_of_x', "[0.6, 1.0, eta, eta]", 'e_pow = 0.95', 'e_rad = erf',
                    "np.where(p['u_mix'] < wr", 'A_EXT = np.array', 'A_FINE = np.array'])
    out('  reading: the ceiling compares |v| (model velocity after companions and noise) with '
        'V0_CEIL/sqrt(s_kAU) + CS_CEIL*sigma in km/s; its threshold contains no amplitude, but which '
        'model pairs pass depends on the amplitude through |v| (the boost table tab_a = 1 + a(TAB-1) '
        'enters the orbital speed). The cut is applied BEFORE the speed scatter exp(sq*g) (the SQ axis) '
        'and before clipping into [0.021, 5.9]. eta (T3_ETAWR = 1.05, 0.15) is the power of the '
        'eccentricity law beyond 1000 AU (p(e) ~ e^eta via e = 0.95 u^(1/(1+eta))), and 0.15 the '
        'weight of the e 0.95-0.995 component: neither is a cut on speed.')
    # the ceiling in scaled speed (noise term left out): 2.106 / (0.94187 sqrt(M)), M in [0.6, 2.4]
    k_sc = 2.106/(4.74047*2*np.pi/np.sqrt(1000.0))
    out('  the ceiling in scaled speed without its noise term: %.4f/sqrt(M_s), M_s uniform 0.6-2.4 '
        '(stage9i_finealpha.py:295): from %.4f (M 2.4) to %.4f (M 0.6); at M 1.5 %.4f. The noise term '
        '2 sigma/vc adds to it, pair by pair.' % (k_sc, k_sc/np.sqrt(2.4), k_sc/np.sqrt(0.6),
                                                  k_sc/np.sqrt(1.5)))
    out('  edges near the bound: sqrt(2) = %.4f lies inside v15 [%.4f, %.4f); the next edges are %.4f, '
        '%.4f, %.4f; 1.5 is not an edge.' % (np.sqrt(2), VE[14], VE[15], VE[15], VE[16], VE[17]))
    above = np.arange(NV)[VE[:-1] >= np.sqrt(2)]          # v16..v20 (lower edge >= sqrt 2)
    above2 = np.arange(NV)[VE[1:] > np.sqrt(2)]           # ALTERNATIVE: v15..v20
    out('  "above sqrt(2)" read literally as the velocity bins whose lower edge is at least sqrt(2): '
        'v%02d-v20 (from %.4f); ALTERNATIVE (marked): also the bin that contains sqrt(2), v%02d-v20 '
        '(from %.4f)' % (above[0] + 1, VE[above[0]], above2[0] + 1, VE[above2[0]]))
    for law in QI.FAMS:
        P6 = RES[law]['P6']
        for nm, sel in (('lower edge >= sqrt(2)', above), ('ALTERNATIVE, from v15', above2)):
            msk = np.isin(lab[:, 2], sel)
            out('  [%s] total model probability per separation bin in %s, six combined, strata '
                'averaged (per stratum in the next lines), by amplitude:' % (law, nm))
            T = np.zeros((13, 3, NSB))
            for ai in range(13):
                for k in range(3):
                    for s_ in range(NSB):
                        mm = msk & (lab[:, 0] == k) & (lab[:, 1] == s_)
                        T[ai, k, s_] = P6[ai][mm].sum()
            for ai in range(13):
                out('    a %.1f  ' % AGRID[ai] + '  '.join(
                    '%s %.2e (Q1 %.2e Q2 %.2e Q3 %.2e)' % (SBN[s_], T[ai, :, s_].mean(), *T[ai, :, s_])
                    for s_ in range(NSB)))
            for thr in (1e-4, 1e-3):
                fa = []
                for s_ in range(NSB):
                    t = T[:, :, s_].mean(axis=1)
                    hit = np.nonzero(t > thr)[0]
                    fa.append('%s %s' % (SBN[s_], ('%.1f' % AGRID[hit[0]]) if hit.size else 'never'))
                out('    first amplitude at which the total exceeds %.0e (strata averaged): %s'
                    % (thr, '  '.join(fa)))
        # floor: the smallest cell probability per separation bin at a 0 (the 1e-5 floor, then mixing)
        out('  [%s] smallest cell probability at amplitude 0 per separation bin (six combined; the code '
            'floors each cell at 1e-5 before renormalizing and mixing with the contaminant templates): %s'
            % (law, '  '.join('%s %.2e' % (SBN[s_], P6[0][lab[:, 1] == s_].min()) for s_ in range(NSB))))
        # ALTERNATIVE (the plan's wording "cells that hold next to none at amplitude 0"): per cell
        for thr in (1e-4, 1e-3):
            emp = P6[0] < thr
            out('  [%s] ALTERNATIVE per cell: %d cells hold below %.0e at amplitude 0; the amplitude at '
                'which they first exceed %.0e: %s' % (
                    law, int(emp.sum()), thr, thr,
                    ', '.join('%.1f: %d' % (AGRID[ai], int(np.sum(emp & (P6[ai] >= thr)
                                                                   & np.all(P6[:ai] < thr, axis=0))))
                              for ai in range(1, 13))))
            if emp.any():
                vs = lab[emp, 2]
                out('    their velocity bins: ' + ' '.join('v%02d:%d' % (v + 1, int(np.sum(vs == v)))
                                                          for v in range(NV) if np.sum(vs == v)))

    # ---------------- 4. near-empty cells and the log-likelihood form
    out('')
    out('==== 4. NEAR-EMPTY CELLS AND THE SQUARED FORM')
    for law in QI.FAMS:
        P6 = RES[law]['P6']
        for thr in (None, 1e-4, 1e-3):
            msk = np.ones(3*NC) if thr is None else (P6[0] >= thr).astype(float)
            drop = (msk == 0)
            vals = []
            for ai in (1, 3, 5):
                s = cellS(law, 0, ai, mask=msk).sum(axis=1)
                vals.append('S(%.1f) %.3f +- %.3f sqrt %.3f' % (AGRID[ai], s.mean(), s.std(ddof=1),
                                                                 np.sqrt(max(s.mean(), 0))))
            out('  [%s] %s: cells dropped %d of %d, real pairs in them %d; %s'
                % (law, 'all cells' if thr is None else 'reference p < %.0e left out' % thr,
                   int(drop.sum()), 3*NC, int(Hreal[drop].sum()), '; '.join(vals)))
        out('  [%s] expected log-likelihood difference of a Newtonian sky of expected counts, held at '
            'the reference node: sum N p0 (ln p0 - ln pa), p0 from X and logs from Y, mean over the ten '
            'splits both ways (H), beside S/2; own = six-population table with itself (N KL)' % law)
        D = RES[law]
        for ai in range(1, 13):
            h = []
            for X, Y in zip(D['PX'], D['PY']):
                h.append(float(np.sum(Nw*X[0]*(np.log(Y[0]) - np.log(Y[ai])))))
                h.append(float(np.sum(Nw*Y[0]*(np.log(X[0]) - np.log(X[ai])))))
            h = np.array(h)
            s = cellS(law, 0, ai).sum(axis=1).mean()
            own = float(np.sum(Nw*P6[0]*(np.log(P6[0]) - np.log(P6[ai]))))
            # not asked: the same H with near-empty cells' terms left out (terms, not renormalized)
            h4 = np.mean([float(np.sum((Nw*X[0]*(np.log(Y[0]) - np.log(Y[ai])))[P6[0] >= 1e-4]))
                          for X, Y in zip(D['PX'], D['PY'])])
            out('    a %.1f: H %8.3f +- %6.3f   S/2 %8.3f   H/(S/2) %5.2f   own %8.3f   (not asked: H '
                'over cells with reference p >= 1e-4, X->Y only, %8.3f)'
                % (AGRID[ai], h.mean(), h.std(ddof=1), s/2, h.mean()/(s/2), own, h4))
    out('')
    out('run time %.0f s' % (time.time() - T0))
    io.open(OUTP, 'w', encoding='utf-8', newline='\n').write('\n'.join(LINES) + '\n')
    print('saved: ' + OUTP)


if __name__ == '__main__':
    main()
