"""WX looks, step K: the reads without pairs of nearly equal masses (DR4-OPEN-READ.md,
seventeenth dated addition, 2026-12-22). Descriptive; no test, no letter, no archive query.

IMPORTS calcs/dr4_wx_rad.py (step J), dr4_wx_idx.py (step I) and through them dr4_wx_read.py,
dr4_wx_common.py, dr4_wx_e3.py, dr4_wx_match.py, dr4_wx_p1pairs.py, dr4_wx_noise.py, unchanged.

Modes (repository root):
  py -X utf8 calcs/dr4_wx_uneq.py selftest        unit checks on simulated skies
  py -X utf8 calcs/dr4_wx_uneq.py gates           gates (a), (b); scatters and slopes per part; K3
  py -X utf8 calcs/dr4_wx_uneq.py sky --synthetic the code path of `sky` on simulated velocities
  py -X utf8 calcs/dr4_wx_uneq.py sky             THE REAL READ (once, after the commit; reads the gates record)
Every mode but `sky` without --synthetic removes the measured velocities at loading.
A real run leaves data/dr4_wx_uneq_sky_started.txt while it runs and, if it does not complete,
data/dr4_wx_uneq_sky_stopped_<time>.txt; either blocks a further real run unless --after-stop.

Definitions.
 Parts: split (a) of step I (dr4_wx_idx.property_splits): "equal" = min(m1, m2)/max(m1, m2)
 >= 0.9, "unequal" = the rest, "all" = every pair; close and wide pairs alike.
 A part is a dr4_wx_match.Samp on the part's rows of the same reference: tables, index fit,
 mass-distance cells (terciles of the part's own close pairs) and reference medians are the
 part's own. Cells with fewer than 30 close pairs are dropped on both sides, as in
 dr4_wx_match; the dropped share is printed.
 Number, J1 (folded angle below 30 degrees, reference at 1.6 in every bin) and tilt (six cells,
 no matching, reference at the part's fitted index, slope per 90 degrees): dr4_wx_rad.
 Simulated skies are drawn for all pairs of a sample and then split. Gates (a), (b): index of
 the truth (1.6, 2.1, 1.3, 0.8), as in step J; slopes and K3: (1.6, 1.6, 1.3, 0.8). In K3 the
 index is fitted on each sky, companions included, as on the sky.
"""
import argparse
import json
import os
import sys
import time
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import dr4_wx_rad as J        # noqa: E402
import dr4_wx_idx as X        # noqa: E402
import dr4_wx_match as M      # noqa: E402  (asserts the hashes of dr4_wx_read and dr4_wx_common)
import dr4_wx_read as WXR     # noqa: E402

warnings.filterwarnings('ignore', message='.*(empty slice|All-NaN|Degrees of freedom).*')
NAMES, BINS, WIDE, OBJ = M.NAMES, M.BINS, (1, 2, 3), J.OBJ
PARTS = ('unequal', 'equal')
TXT = {'all': 'all pairs', 'unequal': 'UNEQUAL MASSES (ratio below 0.9)', 'equal': 'NEARLY EQUAL MASSES (ratio 0.9 or more; a description)'}
DATA = os.path.join(ROOT, 'data')
OUT = {k: os.path.join(DATA, f'dr4_wx_uneq_{k}.txt') for k in ('selftest', 'gates', 'sky', 'skytest')}
MARK = os.path.join(DATA, 'dr4_wx_uneq_sky_started.txt')
STOPPED = 'dr4_wx_uneq_sky_stopped'
START = 16
TIMES = (1, 2, 4)
HALF = (0.07, 0.10, 0.06)                  # half the sky's slope in the three closer bins (plan)
# record of step J, both as one / both together: J1 at start 1.6 (2-6, 6-20 kAU); slopes of the four bins
J_REAL = ((0.9589, 0.9698), (0.1380, 0.1969, 0.1275, 0.1192), 'data/dr4_wx_rad_sky.txt')
J_SYN = ((1.0118, 1.0285), (0.0457, -0.0369, -0.0152, -0.0595), 'data/dr4_wx_rad_skytest.txt')
Stop = X.Stop


class Part:
    """one part of both samples with its contrasts, J1 readers and tilt readers"""
    def __init__(self, D, name):
        self.name, self.full, self.idx, self.S = name, D, {}, {}
        for nm, S in D.items():
            if name == 'all':
                i = np.arange(S.n)
            else:
                k = PARTS[::-1].index(name)               # property_splits: ratio >= 0.9 first
                i = np.sort(np.concatenate([S.pos[s][x[k]] for s, x in enumerate(X.property_splits(S)['a'])]))
            P = {}
            for key in ('stratum', 'g1_e', 'g2_e', 'plx', 'mtot', 'dist_pc', 'sigv_kms', 's_kau'):
                a = np.asarray(S.Pm[key])
                P[key] = np.zeros(S.ref.N, a.dtype)
                P[key][S.rows] = a
            self.idx[nm] = i
            self.S[nm] = M.Samp(nm, P, S.ref, S.rows[i], label=nm if name == 'all' else f'{nm} {name}')
        self.Dn, self.con, self.rad, self.tilt = J.build(self.S)

    def set(self):
        """take over the sky now set on the full samples"""
        for nm, S in self.S.items():
            S.set_sky(self.full[nm].ln[self.idx[nm]], self.full[nm].gam[self.idx[nm]])
        self.ia = J.fitted(self.S, self.Dn)

    def j1(self, k, b):
        r = self.rad[k][b]
        r.select(*J.RANGES[J.LOW])
        return np.exp(r.ln(J.same(START))) if min(len(x) for x in r.sel) else np.nan

    def read(self):
        """points per object: numbers (3), J1 (3), slopes (4)"""
        self.set()
        return {k: (X.numbers_at(self.con[k], self.ia[k]), np.array([self.j1(k, b) for b in WIDE]),
                    np.array([J.slope(t.d(self.ia[k])) for t in self.tilt[k]])) for k in OBJ}


def line(m, e, f='.4f'):
    return ' | '.join(f'{x:{f}} ({y:.4f})' for x, y in zip(m, e))


def guard(out, mark, folder, after_stop):
    """reason why a real run is refused, or None"""
    if os.path.exists(out):
        return f'{os.path.basename(out)} exists; the read is made once'
    left = [f for f in sorted(os.listdir(folder)) if f.startswith(STOPPED)] + ([os.path.basename(mark)] if os.path.exists(mark) else [])
    if left and not after_stop:
        return f'an earlier real run did not complete ({", ".join(left)}); a further one needs --after-stop'
    return None


# ------------------------------------------------------------------ selftest
def selftest(args, log):
    res = []

    def ck(ok, txt):
        res.append(bool(ok))
        log(f'  [{"PASS" if ok else "FAIL"}] {txt}')
    D = M.load_samples(False, log)
    sim = M.Simulator(D)
    for nm in NAMES:
        J.mock(sim, D[nm], 8200, 0)
    Q = {p: Part(D, p) for p in ('all',) + PARTS}
    log('(i) the split')
    for nm in NAMES:
        S = D[nm]
        a, b = Q['unequal'].idx[nm], Q['equal'].idx[nm]
        ck(np.array_equal(np.sort(np.concatenate([a, b])), np.arange(S.n)), f'{nm}: the two parts partition the sample ({len(a)} unequal, {len(b)} equal)')
        q = np.minimum(S.Pm['m1'], S.Pm['m2'])/np.maximum(S.Pm['m1'], S.Pm['m2'])
        ck(q[a].max() < 0.9 <= q[b].min(), f'{nm}: mass ratio below 0.9 in one, 0.9 or more in the other')
        ck(all(np.array_equal(Q[p].S[nm].cov[c], S.cov[c][Q[p].idx[nm]]) for p in Q for c in S.cov), f'{nm}: covariates of the parts are those of their pairs')
    log('(ii) mask "all pairs" against dr4_wx_rad on the full samples, bit for bit')
    al = Q['all']
    al.set()
    Dn, con, rad, tilt = J.build(D)
    ia = J.fitted(D, Dn)
    ck(ia == al.ia, 'fitted indices')
    bs, c1, c2 = M.Counts(30), {}, {}
    for k in OBJ:
        ck(np.array_equal(X.numbers_at(con[k], ia[k]), X.numbers_at(al.con[k], al.ia[k])), f'{k}: numbers')
        ck(all(np.exp(rad[k][b].ln(J.same(START))) == al.j1(k, b) for b in WIDE), f'{k}: J1')
        ck(all(np.array_equal(tilt[k][s].d(ia[k]), al.tilt[k][s].d(ia[k])) for s in range(4)), f'{k}: tilt')
        ck(np.array_equal(rad[k][1].lnb(J.same(START), bs, c1), al.rad[k][1].lnb(J.same(START), bs, c2))
           and np.array_equal(tilt[k][1].db(ia[k], bs, c1), al.tilt[k][1].db(ia[k], bs, c2)), f'{k}: resamples of J1 and of the tilt at 2-6 kAU')
    log('(iii) a part against a direct computation')
    for p in PARTS:
        Q[p].set()
        for nm in NAMES:
            S, T = D[nm], Q[p].S[nm]
            g = WXR.Tables(S.ref, S.rows[Q[p].idx[nm]], M.SPECS)
            cnt = np.bincount(T.sb*18 + X.cells18(T), minlength=72).reshape(4, 18).astype(float)
            ck([E['alpha'][4] for E in WXR.fit_alpha(cnt, g)] == T.ia, f'{p}, {nm}: index == fit_alpha on tables of the part\'s rows')
            d = []
            for s in (1, 0):
                i = Q[p].idx[nm][T.pos[s]]
                w, _ = S.ref.weights(M.SPECS[START], 0, S.rows[i])
                m = S.ref.c0[S.rows[i]] < 6
                d.append(np.median(S.ln[i][S.gam[i] < 30]) - M.wmed(S.ref.l0[S.rows[i]][m].astype(float), w[m]))
            y = np.log(Q[p].j1(nm, 1))
            ck(abs(d[0] - d[1] - y) < 0.004, f'{p}, {nm}: J1 at 2-6 kAU {y:+.5f}, direct count of draws {d[0] - d[1]:+.5f} (within 0.004)')
    log('(iv) guard')
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        o, m = os.path.join(td, 'sky.txt'), os.path.join(td, 'mark.txt')
        g = [guard(o, m, td, False)]
        open(m, 'w').close()
        g += [guard(o, m, td, False), guard(o, m, td, True)]
        os.remove(m)
        open(os.path.join(td, STOPPED + '_x.txt'), 'w').close()
        g += [guard(o, m, td, False), guard(o, m, td, True)]
        open(o, 'w').close()
        g += [guard(o, m, td, True)]
    ck([x is None for x in g] == [True, False, True, False, True, False], 'marker and stopped record block, --after-stop frees, a finished record blocks always')
    log(f'SELFTEST: {sum(res)} of {len(res)} PASS')


# ------------------------------------------------------------------ gates
def gates(args, log):
    t0 = time.time()
    Dcat = M.load_samples(False, log)
    D = {'wb5': Dcat['wb5'], 'p1': X.P1(False, log, names=('main',), cat=False).S['rv4']['main']}
    sim = M.Simulator(D)
    Q = {p: Part(D, p) for p in ('all',) + PARTS}
    share = X.shares_from_records(log)
    ns = args.nsky
    for p in Q:
        log(f'  {p}: ' + '; '.join(f'{nm} {S.n} pairs, bins {"/".join(str(len(x)) for x in S.pos)}' for nm, S in Q[p].S.items()))
    log(f'setup {time.time() - t0:.1f} s; {ns} skies per truth; the paper\'s pairs with DR4 radial velocities; bins ' + ' | '.join(BINS))
    R = {}

    def run(tag, seed, parts, **kw):
        t = time.time()
        for i in range(ns):
            for nm in NAMES:
                a = dict(kw)
                if 'times' in a:
                    a['share'] = [a['times']*x for x in share[nm]]
                    del a['times']
                J.mock(sim, D[nm], seed, i, **a)
            for p in parts:
                for k, v in Q[p].read().items():
                    for q, x in zip(('num', 'j1', 'slope'), v):
                        R.setdefault((tag, p, k, q), []).append(x)
        log(f'  (skies "{tag}": {time.time() - t:.0f} s)')
    run('a', 9700, Q, alpha=J.TRUTH)
    run('b', 9700, Q, alpha=J.TRUTH, kap=J.KAPPA)
    run('base', 9800, Q, alpha=J.COMMON)
    for m in TIMES:
        run(f'x{m}', 9800, ('all', 'unequal'), alpha=J.COMMON, times=m)
    R = {k: np.array(v) for k, v in R.items()}

    def mean(*k):
        return np.nanmean(R[k], 0)

    def sd(*k):
        return np.nanstd(R[k], 0, ddof=1)
    okb = {}
    for p in PARTS:
        log('')
        log(f'GATES, {TXT[p]}: J1 (reference at 1.6), mean (s.e.); (a) Newtonian, within 0.01 of 1; (b) wide speeds x {J.KAPPA}, within 0.01 of {J.KAPPA}; columns '
            + ' | '.join(BINS[1:]))
        for g, aim in (('a', 1.0), ('b', J.KAPPA)):
            okb[p, g] = np.ones(3, bool)
            for k in OBJ:
                m = mean(g, p, k, 'j1')
                ok = np.abs(m - aim) <= 0.01
                okb[p, g] &= ok
                log(f'  ({g}) {k:>4s}: ' + ' | '.join(f'{x:.4f} ({e:.4f}) {"PASS" if o else "FAILED"}' for x, e, o in zip(m, sd(g, p, k, 'j1')/np.sqrt(ns), ok))
                    + f'; number, all angles {J.cols(mean(g, p, k, "num"))} (information)')
    log('')
    log('SCATTER PER SKY, no pass mark; mean (scatter)')
    for p in Q:
        log(f'  {p}')
        for k in OBJ:
            log(f'    {k:>4s} skies of (a): number {line(mean("a", p, k, "num"), sd("a", p, k, "num"))}; J1 {line(mean("a", p, k, "j1"), sd("a", p, k, "j1"))}')
            log(f'         skies with index {J.COMMON}: number {line(mean("base", p, k, "num"), sd("base", p, k, "num"))}; J1 '
                + line(mean('base', p, k, 'j1'), sd('base', p, k, 'j1')))
            log(f'         slope with a right index (fitted), {" | ".join(BINS)}: {line(mean("base", p, k, "slope"), sd("base", p, k, "slope"), "+.4f")}')
    log('')
    log('K3, simulated skies only: unseen companions in the truth at 1, 2, 4 times the matched shares, none in the reference, index fitted on each sky; mean (s.e.)')
    for p in ('all', 'unequal'):
        for k in OBJ:
            log(f'  {p}, {k if k != "both" else "both together"}: slope without companions ' + J.cols(mean('base', p, k, 'slope'), '+.4f'))
            for m in TIMES:
                s = R[f'x{m}', p, k, 'slope']
                d1, dn = (R[f'x{m}', p, k, q] - R['base', p, k, q] for q in ('j1', 'num'))
                log(f'    x{m}: slope {line(np.nanmean(s, 0), sd(f"x{m}", p, k, "slope")/np.sqrt(ns), "+.4f")}; shift of J1 '
                    f'{line(np.nanmean(d1, 0), np.nanstd(d1, 0, ddof=1)/np.sqrt(ns), "+.4f")}; shift of the number {J.cols(np.nanmean(dn, 0), "+.4f")}')
    log('')
    for (tag, p, k, q), v in R.items():
        log('REC ' + json.dumps([tag, p, k, q, [round(float(x), 5) for x in np.nanmean(v, 0)], [round(float(x), 5) for x in np.nanstd(v, 0, ddof=1)]]))
    for p in PARTS:
        for b in WIDE:
            log(f'K GATE {p} {BINS[b]}: ' + ', '.join(f'{g} {"PASS" if okb[p, g][b - 1] else "FAILED"}' for g in 'ab'))
    log('GATES SUMMARY: ' + '; '.join(f'{p} {g} {"PASS" if okb[p, g].all() else "FAILED"}' for p in PARTS for g in 'ab') + ' (they count bin by bin, lines K GATE)')


class Record:
    """the gates record of this version of the program"""
    def __init__(self):
        if not os.path.exists(OUT['gates']):
            raise Stop('gates record data/dr4_wx_uneq_gates.txt absent; run mode gates first')
        L = open(OUT['gates'], encoding='ascii').read().splitlines()
        sha = [x.split()[-1] for x in L if x.startswith('program calcs/dr4_wx_uneq.py SHA-256')]
        self.summ = [x for x in L if x.startswith('GATES SUMMARY')]
        if sha[:1] != [WXR.sha256(os.path.abspath(__file__))] or not self.summ:
            raise Stop('the gates record is incomplete or was made by another version of the program; run mode gates again')
        self.ok, self.r = {}, {}
        for x in L:
            if x.startswith('K GATE '):
                h, v = x[7:].split(': ')
                p, b = h.split(' ', 1)
                self.ok[p, BINS.index(b)] = v == 'a PASS, b PASS'
            elif x.startswith('REC '):
                a = json.loads(x[4:])
                self.r[tuple(a[:4])] = np.array(a[4]), np.array(a[5])


# ------------------------------------------------------------------ sky
def sky(args, log, simulated):
    t0 = time.time()
    tag = 'SIMULATED SKY, NOT DATA' if simulated else 'REAL SKY'
    R = Record()
    log(f'gates record data/dr4_wx_uneq_gates.txt (this version of the program): {R.summ[-1]}')
    Dc = M.load_samples(not simulated, log)
    p1 = X.P1(not simulated, log, names=('main',), cat=False)
    S4 = p1.S['rv4']['main']
    if simulated:                                         # the sky of data/dr4_wx_match_skytest.txt, as in dr4_wx_rad
        sim = M.Simulator(Dc)
        coff = M.common_offset(Dc)
        sim.Q['p1']['has_rv4'] = Dc['p1'].Pm['has_rv4'].astype(bool)
        with X.rv4_mode():
            sim.sky('p1', [4242], alpha=M.ALPHA_P1, comp=0.10)
        s4 = (Dc['p1'].ln + coff['p1'], Dc['p1'].gam)
        for nm in NAMES:
            sim.sky(nm, [4242], alpha=M.ALPHA_TRUE if nm == 'wb5' else M.ALPHA_P1, comp=0.10)
            Dc[nm].sky = (Dc[nm].ln + coff[nm], Dc[nm].gam)
        log('SIMULATED: the sky of data/dr4_wx_match_skytest.txt (seed 4242), the paper\'s pairs read twice')
    else:
        P = p1.P['rv4']
        s4 = (np.log(np.asarray(P['vt'], float)[S4.rows]), np.asarray(P['gam'], float)[S4.rows])
    if not all(np.all(np.isfinite(x)) for x in s4):
        raise Stop('non-finite velocities')
    for nm in NAMES:
        Dc[nm].set_sky(*Dc[nm].sky)
    # ---- identity, all pairs kept
    log('')
    log(f'IDENTITY [{tag}], all pairs kept, through the code of the parts; numbers to 4 decimals, index to 1; the run stops here if a line fails')
    rec, jrec = (X.SYN_REC, J_SYN) if simulated else (X.REAL_REC, J_REAL)
    good = True

    def same4(name, got, want, src, f='.4f'):
        nonlocal good
        a, b = (', '.join(f'{v:{f}}' for v in x) for x in (got, want))
        good &= a == b
        log(f'  {name}: {a}; recorded {b} ({src})  {"PASS" if a == b else "FAIL"}')
    A = Part(Dc, 'all')
    A.set()
    for k in OBJ:
        x, a, src = rec[k]
        same4(f'{k:>4s}, catalogue\'s radial velocities, number', X.numbers_at(A.con[k], A.ia[k]), x, src)
        same4(f'{k:>4s}, index', [j/10 for j in next(iter(A.ia[k].values()))], a, src, '.1f')
    S4.set_sky(*s4)
    D = {'wb5': Dc['wb5'], 'p1': S4}
    A = Part(D, 'all')
    A.set()
    same4('both as one, DR4 radial velocities, J1 (start 1.6) at 2-6 and 6-20 kAU', [A.j1('both', b) for b in (1, 2)], jrec[0], jrec[2])
    same4('both together, slope of the tilt, four bins', [J.slope(t.d(A.ia['both'])) for t in A.tilt['both']], jrec[1], jrec[2], '+.4f')
    if not good:
        raise Stop('the identity failed; no new number was computed')
    del A
    lab = {'wb5': 'WB5 clean pairs', 'p1': 'the paper\'s clean pairs (DR4 radial velocities)', 'both': 'both as one, matched in mass and distance'}
    bs = M.Counts(args.nboot)
    Q = {p: Part(D, p) for p in PARTS}
    # ---- K1
    log('')
    log(f'K1 [{tag}]: THE NUMBER (all angles, the part\'s own fitted index) AND J1 (folded angle below 30 degrees, reference at 1.6); {args.nboot} resamples, '
        '[5th, 95th], index held; mock = mean and scatter per sky on the Newtonian skies of (a); columns ' + ' | '.join(BINS[1:]))
    KJ, caches = {}, {}
    for p in PARTS:
        q = Q[p]
        q.set()
        cache = caches[p] = {}
        log(f'  {TXT[p]}')
        for k in OBJ:
            for b in WIDE:
                q.con[k][b].set_boot(bs)
            n = [f'{len(q.con[k][b].g[0].cell)} wide, {len(q.con[k][b].g[1].cell)} close' for b in WIDE]
            log(f'    {lab[k]}; fitted index {X.jtxt(next(iter(q.ia[k].values())))}; pairs {" | ".join(n)}')
            c = [(np.exp(q.con[k][b].ln(q.ia[k])), np.exp(q.con[k][b].lnb(q.ia[k]))) for b in WIDE]
            m, s = R.r['a', p, k, 'num']
            log('      number: ' + ' | '.join(f'{x:.4f} {J.pct(y)}' for x, y in c) + f'; mock {line(m, s)}')
            cells = []
            for b in WIDE:
                if p == 'unequal' and not R.ok[p, b]:
                    cells.append('not read: gate failed')
                    continue
                x = q.j1(k, b)
                if not np.isfinite(x):
                    cells.append('no pair in range')
                    continue
                r = q.rad[k][b]
                y = np.exp(r.lnb(J.same(START), bs, cache))
                KJ[p, k, b] = x, y
                cells.append(f'{x:.4f} {J.pct(y)} ({len(r.sel[0])} wide, {len(r.sel[1])} close in range' + ('' if k != 'both' else f'; {int(r.u.sum())} of '
                             f'{r.c.nc} cells, wide pairs dropped {np.mean(~r.u[r.c.g[0].cell[r.sel[0]]]):.3f}') + ')'
                             + ('' if R.ok[p, b] else ' GATE FAILED, DESCRIPTION ONLY'))
            m, s = R.r['a', p, k, 'j1']
            log('      J1    : ' + ' | '.join(cells) + f'; mock {line(m, s)}')
            if k == 'both':
                o = [q.con[k][b].support() for b in WIDE]
                log('      cells of the number: ' + ' | '.join(f'{x["usable"]} of {x["cells"]} usable, wide pairs dropped {x["dropA"]:.3f}' for x in o))
    log(f'  (K1 done at {time.time() - t0:.0f} s)')
    # ---- K2
    log('')
    log(f'K2 [{tag}]: THE TILT, ln of the median v~, sky minus reference at the part\'s own fitted index, by folded angle; {args.nboot} resamples, [5th, 95th]; '
        'slope per 90 degrees; mock = mean and scatter of the slope with a right index (fitted)')
    SL = {}
    for p in PARTS:
        q = Q[p]
        log(f'  {TXT[p]}')
        for k in OBJ:
            log(f'    {lab[k] if k != "both" else "both samples together, not matched"}: 0-15 | 15-30 | 30-45 | 45-60 | 60-75 | 75-90 degrees')
            m, sc = R.r['base', p, k, 'slope']
            for s in range(4):
                t = q.tilt[k][s]
                d, db = t.d(q.ia[k]), t.db(q.ia[k], bs, caches[p])
                n = np.bincount(J.angles_of(t.G), minlength=6)
                bad = ~np.isfinite(db).all(1)
                SL[p, k, s] = J.slope(d)
                log(f'      {BINS[s]:>9s} (index {next(iter(q.ia[k].values()))[s]/10:.1f}; pairs {"/".join(map(str, n))}): '
                    + ' | '.join(f'{x:+.4f} {J.pct(y, "+")}' if c else 'no pair' for x, y, c in zip(d, db.T, n)))
                log('                ' + (f'slope {SL[p, k, s]:+.4f} {J.pct(J.slope(db), "+")}' if n.min() else 'slope not formed: an empty cell')
                    + f'; mock {m[s]:+.4f} ({sc[s]:.4f})' + (f'; {int(bad.sum())} resamples with an empty cell left out' if bad.any() and n.min() else ''))
    log(f'  (K2 done at {time.time() - t0:.0f} s)')
    # ---- readings
    log('')
    log(f'READINGS OF K [{tag}], both samples')
    m, sc = R.r['base', 'unequal', 'both', 'slope']
    z = [(SL['unequal', 'both', s] - m[s])/sc[s] for s in range(3)]
    inside = [abs(x) <= 2 for x in z]
    log('  (1) tilt of the pairs of unequal masses, both together: ' + '; '.join(
        f'{BINS[s]} {SL["unequal", "both", s]:+.4f}, mock {m[s]:+.4f} scatter {sc[s]:.4f}, {z[s]:+.2f} scatters: {"within" if inside[s] else "beyond"} twice' for s in range(3)))
    log('      => ' + ('"the tilt belongs to the pairs of nearly equal masses"' if all(inside) else '"the form is wrong for the pairs of unequal masses too"' if not any(inside)
        else 'mixed: within in ' + ', '.join(BINS[s] for s in range(3) if inside[s]) + '; beyond in ' + ', '.join(BINS[s] for s in range(3) if not inside[s])
        + '; nothing is concluded'))
    log('  (2) J1 of the pairs of unequal masses, both as one, against its mean on Newtonian skies')
    m, sc = R.r['a', 'unequal', 'both', 'j1']
    for b in (1, 2):
        if ('unequal', 'both', b) not in KJ:
            log(f'      {BINS[b]:>9s}: not read: gate failed')
            continue
        x, y = KJ['unequal', 'both', b]
        w = (x - m[b - 1])/sc[b - 1]
        log(f'      {BINS[b]:>9s}: {x:.4f} {J.pct(y)}; mock mean {m[b - 1]:.4f}, scatter {sc[b - 1]:.4f}; {w:+.2f} scatters => '
            + ('it does not differ from 1' if abs(w) <= 2 else f'it differs from 1, {"above" if w > 0 else "below"}'))
    log('  (3) K3, simulated skies (gates record): slope of all pairs, both together, with companions at 1, 2, 4 times the matched share, against '
        + ', '.join(f'{x:.2f}' for x in HALF) + ' in the three closer bins')
    first, need = {}, None
    for t in TIMES:
        v = R.r[f'x{t}', 'all', 'both', 'slope'][0][:3]
        hit = [a >= h for a, h in zip(v, HALF)]
        for s in range(3):
            if hit[s]:
                first.setdefault(s, t)
        need = t if need is None and all(hit) else need
        log(f'      x{t}: ' + ', '.join(f'{a:+.4f} ({"reached" if h else "not reached"})' for a, h in zip(v, hit)))
    log('      smallest share that reaches it, bin by bin: ' + ', '.join(f'{BINS[s]} ' + (f'x{first[s]}' if s in first else 'none') for s in range(3)))
    log('      => ' + (f'"unseen companions can make the tilt", at {need} times the matched share' if need else
                       '"companions at up to four times the matched share do not" (all three bins are asked)'))
    log(f'{tag}: done in {time.time() - t0:.0f} s')


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['selftest', 'gates', 'sky'])
    ap.add_argument('--synthetic', action='store_true', help='with sky: simulated velocities, no measured one')
    ap.add_argument('--after-stop', action='store_true', help='allow a real run after one that did not complete')
    ap.add_argument('--nsky', type=int, default=200)
    ap.add_argument('--nboot', type=int, default=2000)
    args = ap.parse_args()
    name = 'skytest' if args.mode == 'sky' and args.synthetic else args.mode
    real = name == 'sky'
    if real:
        why = guard(OUT['sky'], MARK, DATA, args.after_stop)
        if why:
            raise SystemExit('STOP: ' + why)
        try:
            Record()                                      # before the marker: a missing gates record is not a started read
        except Stop as e:
            raise SystemExit(f'STOP: {e}')
        with open(MARK, 'a', encoding='ascii', newline='\n') as f:
            f.write(f'real run of calcs/dr4_wx_uneq.py started {WXR.utcnow()}\n')
    lines, t = [], time.time()

    def log(s):
        print(s, flush=True)
        lines.append(s)
    log(f'dr4_wx_uneq.py mode {args.mode}{" --synthetic" if args.synthetic else ""}{" --after-stop" if args.after_stop else ""}; started {WXR.utcnow()} '
        '(UTC, from the clock)')
    log(f'program calcs/dr4_wx_uneq.py SHA-256 {WXR.sha256(os.path.abspath(__file__))}')
    for f in ('rad', 'idx', 'read', 'common', 'e3', 'match', 'p1pairs', 'noise'):
        log(f'imported calcs/dr4_wx_{f}.py SHA-256 {WXR.sha256(os.path.join(HERE, f"dr4_wx_{f}.py"))}' + (' (asserted)' if f in ('read', 'common') else ''))
    out, done = OUT[name], False
    try:
        {'selftest': lambda: selftest(args, log), 'gates': lambda: gates(args, log), 'sky': lambda: sky(args, log, args.synthetic)}[args.mode]()
        done = True
    except Stop as e:
        log(f'STOP: {e}')
        raise SystemExit(1)
    finally:
        log(f'finished {WXR.utcnow()}; total run time {time.time() - t:.1f} s' + ('' if done else '; THE RUN DID NOT COMPLETE'))
        if not done:
            out = os.path.join(DATA, f'{STOPPED}_{time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())}.txt') if real else out.replace('.txt', '_incomplete.txt')
        with open(out, 'w', encoding='ascii', newline='\n') as f:
            f.write('\n'.join(lines) + '\n')
        print(f'written {os.path.basename(out)}')
        if real and done:
            os.remove(MARK)


if __name__ == '__main__':
    main()
