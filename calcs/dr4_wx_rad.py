"""WX looks, step J: pairs moving along the line joining them (DR4-OPEN-READ.md, thirteenth
dated addition, 2026-12-22). Descriptive; no test, no letter, no archive query.

IMPORTS calcs/dr4_wx_idx.py (step I) and through it dr4_wx_read.py, dr4_wx_common.py,
dr4_wx_e3.py, dr4_wx_match.py, dr4_wx_p1pairs.py, dr4_wx_noise.py, all unchanged.

Modes (repository root):
  py -X utf8 calcs/dr4_wx_rad.py selftest        unit checks on simulated skies
  py -X utf8 calcs/dr4_wx_rad.py gates           gates (a), (b); shifts (c) to (e); scatter (f); slopes of J2
  py -X utf8 calcs/dr4_wx_rad.py sky --synthetic the code path of `sky` on simulated velocities
  py -X utf8 calcs/dr4_wx_rad.py sky             THE REAL READ (once, after the commit; reads the gates record)
Every mode but `sky` without --synthetic removes the measured velocities at loading.
A real run leaves data/dr4_wx_rad_sky_started.txt while it runs and, if it does not complete,
also data/dr4_wx_rad_sky_stopped*.txt; either file blocks a further real run unless
--after-stop is given. data/dr4_wx_rad_sky.txt is never overwritten.

Definitions.
 Folded angle: 0 = relative motion along the line joining the stars, 90 = across it. Cells of
 15 degrees; J1 uses the first two (below 30), the descriptions the other two couples.
 J1: exp(D_wide - D_close), D = median ln v~ of the sky's pairs in the angle range minus the
 median of the reference DRAWS in the range; the draws are those of ALL pairs of the group,
 each selected by its own angle, not only of the pairs the sky puts in the range.
 Both as one: mass-distance cells of dr4_wx_match (its edges); the factor of a cell = (share of
 the wide pairs in range) / (share of the close pairs in range), usable cells = at least 30
 close pairs in range; the same factor goes on the close pairs and on the close pairs' draws.
 J2: no matching; the pairs of a separation bin with equal weights; for both as one the two
 samples' pairs of the bin together. Slope: least squares, equal weights, over the six cells
 at 7.5, 22.5, ... 82.5 degrees, per 90 degrees.
 Resamples: pairs within each sample; index, cell edges, usable cells held; reference medians
 from per-pair histograms shifted to the exact point value, as in dr4_wx_read.bootstrap.
"""
import argparse
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import dr4_wx_idx as X        # noqa: E402
import dr4_wx_match as M      # noqa: E402  (asserts the hashes of dr4_wx_read and dr4_wx_common)
import dr4_wx_read as WXR     # noqa: E402

NAMES, BINS, SPECS, WIDE = M.NAMES, M.BINS, M.SPECS, (1, 2, 3)
OBJ = ('wb5', 'p1', 'both')
DATA = os.path.join(ROOT, 'data')
OUT = {k: os.path.join(DATA, f'dr4_wx_rad_{k}.txt') for k in ('selftest', 'gates', 'sky', 'skytest')}
MARK = os.path.join(DATA, 'dr4_wx_rad_sky_started.txt')
STOPPED = 'dr4_wx_rad_sky_stopped'
COMMON, TRUTH, STARTS, KAPPA = X.COMMON, X.TRUTH21, X.STARTS, X.KAPPA
RANGES = {'below 30': (0, 2), '30 to 60': (2, 4), '60 to 90': (4, 6)}
LOW = 'below 30'
XC = (np.arange(6) + 0.5)/6                # cell centres in units of 90 degrees
NV = X.K1 - X.K0
CLO = WXR.LOC + X.K0*WXR.DLC
Stop = X.Stop


def same(j):
    return {nm: [j]*4 for nm in NAMES}


def slope(y):
    """least-squares slope over the six cells (last axis), per 90 degrees"""
    x = XC - XC.mean()
    return np.asarray(y) @ x/np.sum(x*x)


def cell6(S):
    return X.cells18(S)//3


# ------------------------------------------------------------------ groups of pairs by angle
def fine_by_cell(G, nc, ia, cache):
    """reference of a dr4_wx_match.Grp: (mass-distance cell, angle cell, fine ln v~), unit pair weights"""
    k0 = (id(G), G.key(ia))
    if k0 not in cache:
        h = np.zeros(nc*6*WXR.NB)
        for k, (S, s, loc) in enumerate(G.parts):
            rr = S.rows[S.pos[s][loc]]
            w, _ = S.ref.weights(SPECS[ia[S.name][s]], 0, rr)
            c = G.cell[G.ends[k]:G.ends[k + 1], None]
            key = (c*6 + S.ref.c0[rr].astype(np.int64)//3)*WXR.NB + WXR.fine_bin(S.ref.l0[rr])
            h += np.bincount(key.ravel(), w.ravel(), len(h))
        cache[k0] = h.reshape(nc, 6, WXR.NB)
    return cache[k0]


def pair_cells(S, s, j, cache):
    """(pairs, 6, coarse ln v~) reference histogram per pair"""
    k = (S.label, s, j)
    if k not in cache:
        H = X.pair_joint(S, s, j, {})
        cache[k] = H.reshape(len(H), 6, 3, NV).sum(2)
    return cache[k]


def coarse(G, W, ia, a, b, cache):
    """pooled coarse histogram (resamples, coarse ln v~) of the draws in the angle cells a..b-1"""
    h = 0.0
    for k, (S, s, loc) in enumerate(G.parts):
        H = pair_cells(S, s, ia[S.name][s], cache)
        assert len(H) == len(loc)
        h = h + np.asarray(W[:, G.ends[k]:G.ends[k + 1]], np.float32) @ H[:, a:b].sum(1)
    return np.asarray(h, np.float64)


def angles_of(G):
    return np.concatenate([cell6(S)[S.pos[s][loc]] for S, s, loc in G.parts])


class Rad:
    """the number of a dr4_wx_match.Contrast from the pairs and draws of a range of angles"""
    def __init__(self, con):
        self.c, self.fine = con, {}

    def select(self, a, b):
        """positions in range and usable cells for the sky now set"""
        A, B = self.c.g
        self.sel = [np.nonzero((x >= a) & (x < b))[0] for x in (angles_of(A), angles_of(B))]
        n = np.bincount(B.cell[self.sel[1]], minlength=self.c.nc)
        self.u = n >= M.MIN_CLOSE if self.c.nc > 1 else np.ones(1, bool)

    def factors(self, CA, CB):
        """factor per cell on the close pairs, from the multiplicities of the pairs in range"""
        A, B = self.c.g
        a, b = (M.cellcount(C[:, s], G.cell[s], self.c.nc)*self.u for C, s, G in ((CA, self.sel[0], A), (CB, self.sel[1], B)))
        return M.ratio(a/a.sum(1, keepdims=True), b/b.sum(1, keepdims=True))

    def ln(self, ia, r=LOW):
        a, b = RANGES[r] if isinstance(r, str) else r
        self.select(a, b)
        A, B = self.c.g
        f = self.factors(np.ones((1, A.n)), np.ones((1, B.n)))[0]
        self.pt, d = [], []
        for G, s, w in ((A, self.sel[0], self.u*1.0), (B, self.sel[1], f)):
            h = np.tensordot(w, fine_by_cell(G, self.c.nc, ia, self.fine)[:, a:b].sum(1), 1)
            self.pt.append(float(M.hq(h[None])[0]))
            d.append(M.wmed(G.vals()[s], w[G.cell[s]]) - self.pt[-1])
        return d[0] - d[1]

    def lnb(self, ia, bs, cache, r=LOW):
        """resamples; ln() is called first for the point values"""
        a, b = RANGES[r] if isinstance(r, str) else r
        self.ln(ia, (a, b))
        C = [G.C(bs) for G in self.c.g]
        one = [np.ones((1, G.n), np.float32) for G in self.c.g]
        F, F1 = self.factors(*C), self.factors(*one)
        d = []
        for i, G in enumerate(self.c.g):
            s, v = self.sel[i], G.vals()
            W, W1 = ((x*self.u[G.cell] if i == 0 else x*f[:, G.cell]) for x, f in ((C[i], F), (one[i], F1)))
            o = s[np.argsort(v[s], kind='stable')]
            base = WXR.hist_quantile(coarse(G, W1, ia, a, b, cache), 0.5, CLO, WXR.DLC)[0]
            ref = self.pt[i] + WXR.hist_quantile(coarse(G, W, ia, a, b, cache), 0.5, CLO, WXR.DLC) - base
            d.append(M.wmed_rows(v[o], W[:, o]) - ref)
        return d[0] - d[1]


class Tilt:
    """sky minus reference per angle cell for the pairs of one separation bin, equal weights"""
    def __init__(self, Ss, s):
        self.G, self.fine = M.Grp([(S, s, None) for S in Ss], np.zeros(sum(len(S.pos[s]) for S in Ss), int)), {}

    def ref(self, ia):
        return WXR.hist_quantile(fine_by_cell(self.G, 1, ia, self.fine)[0], 0.5)

    def d(self, ia):
        c, v = angles_of(self.G), self.G.vals()
        return np.array([np.median(v[c == k]) if np.any(c == k) else np.nan for k in range(6)]) - self.ref(ia)

    def db(self, ia, bs, cache):
        c, v, C = angles_of(self.G), self.G.vals(), self.G.C(bs)
        out = np.full((len(C), 6), np.nan)
        r = self.ref(ia)
        one = np.ones((1, self.G.n), np.float32)
        for k in range(6):
            o = np.nonzero(c == k)[0]
            o = o[np.argsort(v[o], kind='stable')]
            if len(o) == 0:
                continue
            q, q1 = (WXR.hist_quantile(coarse(self.G, w, ia, k, k + 1, cache), 0.5, CLO, WXR.DLC) for w in (C, one))
            m = M.wmed_rows(v[o], C[:, o])
            out[:, k] = np.where(C[:, o].sum(1) > 0, m, np.nan) - (r[k] + q - q1[0])
        return out


def build(D):
    """contrasts, J1 readers and J2 readers of the three objects"""
    Dn = M.Design(D, variants=False)
    con = {'wb5': Dn.U['wb5'], 'p1': Dn.U['p1'], 'both': Dn.PO}
    rad = {k: {b: Rad(con[k][b]) for b in WIDE} for k in OBJ}
    tilt = {k: [Tilt([D[k]] if k != 'both' else [D[nm] for nm in NAMES], s) for s in range(4)] for k in OBJ}
    return Dn, con, rad, tilt


def fitted(D, Dn):
    return {'wb5': {'wb5': D['wb5'].ia}, 'p1': {'p1': D['p1'].ia}, 'both': Dn.ia_common()}


def mock(sim, S, seed, i, alpha=TRUTH, share=(0.0,)*4, kap=1.0, vr=35.0, Q=None):
    """one simulated sky bin by bin (dr4_wx_read.sim_sky), own seed per bin; kap on the wide bins"""
    ln, gam = np.empty(S.n), np.empty(S.n)
    Q = sim.Q[S.name] if Q is None else Q
    for s in range(4):
        st = dict(WXR.STD_TRUTH, alpha=np.array(alpha), comp=share[s], kappa=kap if s else 1.0, vr_sig=vr)
        q = dict(WXR.qsub(Q, S.pos[s]), n=len(S.pos[s]))
        v, g, _ = WXR.sim_sky(q, sim.B, sim.samp, st, np.random.default_rng([seed, i, NAMES.index(S.name), s]))
        ln[S.pos[s]], gam[S.pos[s]] = np.log(v), g
    S.set_sky(ln, gam)


def pct(x, sign='', d=4):
    lo, hi = np.nanpercentile(x, [5, 95])
    return f'[{lo:{sign}.{d}f}, {hi:{sign}.{d}f}]'


def cols(x, fmt='.4f'):
    return ' | '.join(f'{v:{fmt}}' for v in x)


def se(x):
    return np.std(x, 0, ddof=1)/np.sqrt(len(x))


# ------------------------------------------------------------------ the guard of the real run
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
        mock(sim, D[nm], 8100, 0)
    Dn, con, rad, tilt = build(D)
    ia = fitted(D, Dn)
    bs = M.Counts(40)
    log('(i) all angles kept: the standard number')
    for k in OBJ:
        dev = [abs(rad[k][b].ln(ia[k], (0, 6)) - con[k][b].ln(ia[k])) for b in WIDE]
        ck(max(dev) < 1e-12, f'{k}: J1 with cells 0 to 5 == Contrast.ln, largest difference {max(dev):.1e}')
        g = D[k].est['s']['gamma_c'][1:] if k != 'both' else None
        if g is not None:
            x = [np.exp(rad[k][b].ln(ia[k], (0, 6))) for b in WIDE]
            ck(np.max(np.abs(x - g)) < 1e-12, f'{k}: and == dr4_wx_read.estimate, largest difference {np.max(np.abs(x - g)):.1e}')
    cache = {}
    for k in OBJ:
        dv = []
        for b in WIDE:
            con[k][b].set_boot(bs)
            dv.append(np.max(np.abs(rad[k][b].lnb(ia[k], bs, cache, (0, 6)) - con[k][b].lnb(ia[k]))))
        ck(max(dv) < 1e-5, f'{k}: resamples with all angles == Contrast.lnb, largest difference {max(dv):.1e}')
    log('(ii) the six cells')
    for nm in NAMES:
        c = cell6(D[nm])
        ck(c.min() >= 0 and c.max() <= 5 and np.bincount(c, minlength=6).sum() == D[nm].n and np.array_equal(c < 2, D[nm].gam < 30),
           f'{nm}: every pair in one cell; cells 0 and 1 == folded angle below 30 degrees')
        n = [[len(rad[nm][b].sel[i]) for r in RANGES if not rad[nm][b].select(*RANGES[r])] for b in WIDE for i in (0, 1)]
        ck(all(sum(x) == len(D[nm].pos[s]) for x, s in zip(n, (1, 0, 2, 0, 3, 0))), f'{nm}: the three ranges partition the pairs of each group')
    t = tilt['both'][1]
    h = fine_by_cell(t.G, 1, ia['both'], t.fine)
    ck(abs(h.sum() - t.G.n) < 1e-6, f'the draws\' weights over the six cells add up to the number of pairs ({h.sum():.6f}, {t.G.n})')
    log('(iii) J1 against a direct count of draws (no histogram)')
    for nm in NAMES:
        S, r = D[nm], rad[nm][1]
        d = []
        for s in (1, 0):
            p = S.pos[s]
            rr = S.rows[p]
            w, _ = S.ref.weights(SPECS[S.ia[s]], 0, rr)
            m = S.ref.c0[rr] < 6
            d.append(np.median(S.ln[p][S.gam[p] < 30]) - M.wmed(S.ref.l0[rr][m].astype(float), w[m]))
        x = r.ln(ia[nm])
        ck(abs(d[0] - d[1] - x) < 0.003, f'{nm}, 2-6 kAU: {x:+.5f} against {d[0] - d[1]:+.5f} (within 0.003)')
        y = t2 = tilt[nm][1].d(ia[nm])
        z = np.median(S.ln[S.pos[1]][(S.gam[S.pos[1]] >= 75)])
        rr = S.rows[S.pos[1]]
        w, _ = S.ref.weights(SPECS[S.ia[1]], 0, rr)
        m = S.ref.c0[rr] >= 15
        ck(abs(y[5] - (z - M.wmed(S.ref.l0[rr][m].astype(float), w[m]))) < 0.003, f'{nm}, J2, 75 to 90 degrees: {t2[5]:+.5f}, the direct count agrees within 0.003')
    log('(iv) resampling at unit multiplicities; slope; guard')

    class One:
        nb = 1

        def of(self, S):
            return np.ones((1, S.n), np.uint8)
    for k in OBJ:
        a = max(abs(rad[k][b].lnb(ia[k], One(), cache)[0] - rad[k][b].ln(ia[k])) for b in WIDE)
        e = max(np.max(np.abs(tilt[k][s].db(ia[k], One(), cache)[0] - tilt[k][s].d(ia[k]))) for s in range(4))
        ck(a < 1e-6 and e < 1e-6, f'{k}: J1 and J2 return their point values ({a:.1e}, {e:.1e})')
    ck(abs(slope(0.3 - 0.07*XC) + 0.07) < 1e-12, 'slope of a straight line of -0.07 per 90 degrees')
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        o, m = os.path.join(td, 'sky.txt'), os.path.join(td, 'mark.txt')
        g0 = guard(o, m, td, False)
        open(m, 'w').close()
        g1, g2 = guard(o, m, td, False), guard(o, m, td, True)
        os.remove(m)
        open(os.path.join(td, STOPPED + '_x.txt'), 'w').close()
        g3, g4 = guard(o, m, td, False), guard(o, m, td, True)
        open(o, 'w').close()
        g5 = guard(o, m, td, True)
    ck(g0 is None and g1 and g2 is None and g3 and g4 is None and g5,
       'guard: free at first; blocked by the marker and by a stopped record; freed by --after-stop; a finished record blocks always')
    log(f'SELFTEST: {sum(res)} of {len(res)} PASS')


# ------------------------------------------------------------------ gates
def gates(args, log):
    t0 = time.time()
    Dcat = M.load_samples(False, log)
    D = {'wb5': Dcat['wb5'], 'p1': X.P1(False, log, names=('main',), cat=False).S['rv4']['main']}
    sim = M.Simulator(D)
    Dn, con, rad, tilt = build(D)
    ns = args.nsky
    Qn = {nm: WXR.prep(S.Pm, 1.25*S.km, S.kEm) for nm, S in D.items()}
    share = X.shares_from_records(log)
    log(f'setup {time.time() - t0:.1f} s; {ns} skies per truth, the same seeds in (a) to (e); index of the truth {TRUTH}; the paper\'s pairs with DR4 '
        'radial velocities; bins ' + ' | '.join(BINS))
    log('')
    log('THE REFERENCE ALONE: median v~ by folded angle (0-15, 15-30, ..., 75-90 degrees); no velocity of any sky')
    for nm in NAMES:
        for s in range(4):
            for j in (10, 16, 21, 24):
                log(f'  {nm:>4s} {BINS[s]:>9s} index {j/10:.1f}: ' + ', '.join(f'{np.exp(x):.3f}' for x in tilt[nm][s].ref(same(j))))
    cases = {'a': {}, 'b': dict(kap=KAPPA), 'c': dict(share=True), 'd': dict(noise=True), 'e': dict(vr=70.0)}
    V, F = {}, {}
    for g, kw in cases.items():
        t = time.time()
        for i in range(ns):
            for nm in NAMES:
                a = {k: v for k, v in kw.items() if k in ('kap', 'vr')}
                mock(sim, D[nm], 9500, i, share=share[nm] if 'share' in kw else (0.0,)*4, Q=Qn[nm] if 'noise' in kw else None, **a)
            ia = fitted(D, Dn)
            for k in OBJ:
                F.setdefault((g, k), []).append(X.numbers_at(con[k], ia[k]))
                for r in RANGES if g == 'a' else (LOW,):
                    for j in STARTS + ('fit',):
                        x = ia[k] if j == 'fit' else same(j)
                        V.setdefault((g, k, r, j), []).append([np.exp(rad[k][b].ln(x, r)) for b in WIDE])
        log(f'  (skies of ({g}): {time.time() - t:.0f} s)')
    V, F = {k: np.array(v) for k, v in V.items()}, {k: np.array(v) for k, v in F.items()}
    okb = {}
    for g, aim, txt in (('a', 1.0, 'Newtonian skies; pass: mean J1 within 0.01 of 1'), ('b', KAPPA, f'wide pairs\' speeds times {KAPPA}; pass: mean J1 within 0.01 of {KAPPA}')):
        log('')
        log(f'GATE ({g}): {txt}; every start, each sample and both as one; columns ' + ' | '.join(BINS[1:]))
        okb[g] = np.ones(3, bool)
        for k in OBJ:
            for j in STARTS:
                v = V[g, k, LOW, j]
                ok = np.abs(v.mean(0) - aim) <= 0.01
                okb[g] &= ok
                log(f'  ({g}) {k:>4s}, start {j/10:.1f}: ' + ' | '.join(f'{m:.4f} (s.e. {e:.4f}) {"PASS" if o else "FAILED"}' for m, e, o in zip(v.mean(0), se(v), ok)))
            v = V[g, k, LOW, 'fit']
            log(f'  ({g}) {k:>4s}, fitted   : ' + ' | '.join(f'{m:.4f} (s.e. {e:.4f})' for m, e in zip(v.mean(0), se(v)))
                + ' (information); number with all angles and the fitted index ' + cols(F[g, k].mean(0)))
    log('')
    log('  information, Newtonian skies: mean number from the other angles')
    for r in ('30 to 60', '60 to 90'):
        for k in OBJ:
            log(f'    {r} degrees, {k:>4s}: ' + '; '.join(f'start {j/10:.1f} {cols(V["a", k, r, j].mean(0))}' for j in STARTS))
    for g, txt in (('c', 'unseen companions at the matched share in the truth, none in the reference'), ('d', 'true DR4 noise 1.25 times the reference\'s'),
                   ('e', 'line-of-sight dispersion 70 km/s in the truth, 35 in the reference')):
        log('')
        log(f'({g}) SHIFT of J1, {txt}; mean change against the skies of (a), same seeds (s.e.); no pass mark')
        for k in OBJ:
            for j in (16, 'fit'):
                x = V[g, k, LOW, j] - V['a', k, LOW, j]
                log(f'  ({g}) {k:>4s}, {"start 1.6" if j == 16 else "fitted   "}: ' + ' | '.join(f'{m:+.4f} ({e:.4f})' for m, e in zip(x.mean(0), se(x))))
            x = F[g, k] - F['a', k]
            log(f'  ({g}) {k:>4s}, all angles, fitted index: ' + ' | '.join(f'{m:+.4f} ({e:.4f})' for m, e in zip(x.mean(0), se(x))))
    log('')
    log('(f) SCATTER per sky on the skies of (a)')
    for k in OBJ:
        log(f'  (f) {k:>4s}: J1 ' + '; '.join(f'start {j/10:.1f} {cols(V["a", k, LOW, j].std(0, ddof=1))}' for j in STARTS)
            + f'; all angles with the fitted index {cols(F["a", k].std(0, ddof=1))}')
        x = V['a', k, LOW, 16] - F['a', k]
        log(f'      J1 (start 1.6) minus that number: mean {cols(x.mean(0), "+.4f")}; scatter {cols(x.std(0, ddof=1))}')
    # ---- J2
    log('')
    log(f'J2, SLOPES per 90 degrees of sky minus reference, reference at {COMMON}: truth equal to it, 0.5 above it, 0.5 below it in every bin; mean (scatter per '
        'sky); "fitted" = truth equal to it, reference at the fitted index; columns ' + ' | '.join(BINS))
    ref = {nm: [int(round(10*a)) for a in COMMON] for nm in NAMES}
    P = {}
    for h, tag in ((0.0, 'equal'), (0.5, 'above'), (-0.5, 'below')):
        for i in range(ns):
            for nm in NAMES:
                mock(sim, D[nm], 9600, i, alpha=tuple(a + h for a in COMMON))
            for k in OBJ:
                P.setdefault((k, tag), []).append([slope(t.d(ref)) for t in tilt[k]])
            if h == 0.0:
                ia = fitted(D, Dn)
                for k in OBJ:
                    P.setdefault((k, 'fitted'), []).append([slope(t.d(ia[k])) for t in tilt[k]])
    for (k, tag), v in P.items():
        v = np.array(v)
        log(f'SLOPE {k} {tag}: ' + ' | '.join(f'{m:+.4f} ({x:.4f})' for m, x in zip(np.nanmean(v, 0), np.nanstd(v, 0, ddof=1))))
    log('')
    for b in WIDE:
        log(f'J1 GATE {BINS[b]}: a {"PASS" if okb["a"][b - 1] else "FAILED"}, b {"PASS" if okb["b"][b - 1] else "FAILED"}')
    log('GATES SUMMARY: ' + '; '.join(f'{g} {"PASS" if okb[g].all() else "FAILED"}' for g in 'ab') + ' (they count bin by bin, lines J1 GATE)')


class Record:
    """the gates record of this version of the program"""
    def __init__(self):
        if not os.path.exists(OUT['gates']):
            raise Stop('gates record data/dr4_wx_rad_gates.txt absent; run mode gates first')
        L = open(OUT['gates'], encoding='ascii').read().splitlines()
        sha = [x.split()[-1] for x in L if x.startswith('program calcs/dr4_wx_rad.py SHA-256')]
        self.summ = [x for x in L if x.startswith('GATES SUMMARY')]
        if sha[:1] != [WXR.sha256(os.path.abspath(__file__))] or not self.summ:
            raise Stop('the gates record is incomplete or was made by another version of the program; run mode gates again')
        self.ok = {BINS.index(b): v == 'a PASS, b PASS' for b, v in (x[8:].split(': ') for x in L if x.startswith('J1 GATE '))}
        self.sl = {tuple(x.split(': ')[0].split()[1:]): re.findall(r'([+-][\d.]+) \(([\d.]+)\)', x) for x in L if x.startswith('SLOPE ')}


# ------------------------------------------------------------------ sky
def sky(args, log, simulated):
    t0 = time.time()
    tag = 'SIMULATED SKY, NOT DATA' if simulated else 'REAL SKY'
    R = Record()
    log(f'gates record data/dr4_wx_rad_gates.txt (this version of the program): {R.summ[-1]}')
    Dc = M.load_samples(not simulated, log)
    p1 = X.P1(not simulated, log, names=('main',), cat=False)
    S4 = p1.S['rv4']['main']
    if simulated:                                         # the sky of data/dr4_wx_match_skytest.txt, as in dr4_wx_idx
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
    Dk = M.Design(Dc, variants=False)
    # ---- identity
    log('')
    log(f'IDENTITY [{tag}], the paper\'s pairs with the catalogue\'s radial velocities; numbers to 4 decimals, index to 1; the run stops here if a line fails')
    rec = X.SYN_REC if simulated else X.REAL_REC
    com = Dk.ia_common()
    got = {nm: (Dc[nm].est['s']['gamma_c'][1:], Dc[nm].ia) for nm in NAMES}
    got['both'] = X.numbers_at(Dk.PO, com), com['p1']
    good = True
    for k in OBJ:
        x, a, src = rec[k]
        ok = X.fours(got[k][0]) == X.fours(x) and X.jtxt(got[k][1]) == ', '.join(f'{v:.1f}' for v in a)
        good &= ok
        log(f'  {k:>4s}: {X.fours(got[k][0])}; index {X.jtxt(got[k][1])}; recorded {X.fours(x)}; {", ".join(map(str, a))} ({src})  {"PASS" if ok else "FAIL"}')
    if not good:
        raise Stop('the identity failed; no new number was computed')
    # ---- J1
    S4.set_sky(*s4)
    D = {'wb5': Dc['wb5'], 'p1': S4}
    Dn, con, rad, tilt = build(D)
    ia = fitted(D, Dn)
    bs = M.Counts(args.nboot)
    lab = {'wb5': 'WB5 clean pairs', 'p1': 'the paper\'s clean pairs (DR4 radial velocities)', 'both': 'both as one, matched in mass and distance'}
    log('')
    log(f'J1 [{tag}]: THE NUMBER BY RANGE OF THE FOLDED ANGLE; {args.nboot} resamples, [5th, 95th], index held; columns ' + ' | '.join(BINS[1:]))
    for k in OBJ:
        for b in WIDE:
            con[k][b].set_boot(bs)
    J = {}
    for j in STARTS + ('fit',):
        cache = {}
        for k in OBJ:
            a = ia[k] if j == 'fit' else same(j)
            for r in RANGES:
                for b in WIDE:
                    if r == LOW and not R.ok.get(b):
                        continue
                    xb = np.exp(rad[k][b].lnb(a, bs, cache, r))
                    J[k, r, j, b] = np.exp(rad[k][b].ln(a, r)), xb
    fit = {(k, b): (np.exp(con[k][b].ln(ia[k])), np.exp(con[k][b].lnb(ia[k]))) for k in OBJ for b in WIDE}
    for k in OBJ:
        log(f'  {lab[k]}; fitted index {X.jtxt(next(iter(ia[k].values())))}')
        log(f'    {"all angles, fitted index":>38s}: ' + ' | '.join(f'{fit[k, b][0]:.4f} {pct(fit[k, b][1])}' for b in WIDE))
        for r in RANGES:
            n, us = [], []
            for b in WIDE:
                rad[k][b].select(*RANGES[r])
                n.append(f'{len(rad[k][b].sel[0])} wide, {len(rad[k][b].sel[1])} close')
                us.append(f'{int(rad[k][b].u.sum())} of {con[k][b].nc}')
            log(f'    {r} degrees{"" if r == LOW else " (description)"}: pairs {" | ".join(n)}' + (f'; usable cells {" | ".join(us)}' if k == 'both' else ''))
            for j in STARTS + ('fit',):
                name = 'fitted index' if j == 'fit' else f'index {j/10:.1f} in every bin'
                log(f'    {name:>38s}: ' + ' | '.join(f'{J[k, r, j, b][0]:.4f} {pct(J[k, r, j, b][1])}' if (k, r, j, b) in J else 'not read: gate failed' for b in WIDE))
    log(f'  (J1 done at {time.time() - t0:.0f} s)')
    # ---- J2
    log('')
    log(f'J2 [{tag}]: THE TILT; ln of the median v~, sky minus reference at the fitted index, by folded angle; {args.nboot} resamples, [5th, 95th]; no matching; '
        'a description')
    log('  slope per 90 degrees; beside it the mean slope on simulated skies whose true index is 0.5 above / 0.5 below the reference\'s, and the scatter per '
        'sky when it is right and fitted (gates record)')
    cache = {}
    for k in OBJ:
        log(f'  {lab[k] if k != "both" else "both samples together, not matched"}: 0-15 | 15-30 | 30-45 | 45-60 | 60-75 | 75-90 degrees')
        for s in range(4):
            t = tilt[k][s]
            d, db = t.d(ia[k]), t.db(ia[k], bs, cache)
            n = np.bincount(angles_of(t.G), minlength=6)
            lost = int(np.sum(~np.isfinite(db).all(1)))
            log(f'    {BINS[s]:>9s} (index {next(iter(ia[k].values()))[s]/10:.1f}; pairs {"/".join(map(str, n))}): '
                + ' | '.join(f'{x:+.4f} {pct(y, "+")}' for x, y in zip(d, db.T)))
            up, dn, ft = (R.sl[k, x][s] for x in ('above', 'below', 'fitted'))
            log(f'              slope {slope(d):+.4f} {pct(slope(db), "+")}; simulated: {up[0]} / {dn[0]}; right index, fitted: {ft[0]}, scatter {ft[1]}'
                + (f'; {lost} resamples with an empty cell left out' if lost else ''))
    log(f'  (J2 done at {time.time() - t0:.0f} s)')
    # ---- reading
    log('')
    log(f'READING OF J [{tag}], both samples as one; N10 = the fitted-index number of the tenth addition' + (' (here the simulated sky\'s own)' if simulated else ''))
    n10 = rec['both'][0]
    for b in WIDE:
        if not R.ok.get(b):
            log(f'  {BINS[b]:>9s}: J1 not read: gate failed')
            continue
        v = [J['both', LOW, j, b] for j in STARTS]
        x = [y[0] for y in v]
        sp = max(x) - min(x)
        log(f'  {BINS[b]:>9s}: J1 ' + '; '.join(f'start {j/10:.1f} {y[0]:.4f} {pct(y[1])}' for j, y in zip(STARTS, v)))
        log(f'             the three starts span {sp:.4f}: ' + ('within 0.01: J1 is the read that does not depend on the index, quoted beside the '
            'fitted-index number from now on' if sp <= 0.01 else 'more than 0.01: J1 is NOT called independent of the index in this bin'))
        d = x[1] - n10[b - 1]
        db = v[1][1] - fit['both', b][1]
        log(f'             J1 (start 1.6) minus N10 ({n10[b - 1]:.4f}): {d:+.4f}; range of J1 minus the fitted-index number with DR4 radial velocities '
            f'({fit["both", b][0]:.4f}) over the resamples {pct(db, "+")}: ' + ('more than 0.02: the bin depends on the form assumed for the eccentricities; '
            'J2 is the place to look for why' if abs(d) > 0.02 else 'not more than 0.02'))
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
            f.write(f'real run of calcs/dr4_wx_rad.py started {WXR.utcnow()}\n')
    lines, t = [], time.time()

    def log(s):
        print(s, flush=True)
        lines.append(s)
    log(f'dr4_wx_rad.py mode {args.mode}{" --synthetic" if args.synthetic else ""}{" --after-stop" if args.after_stop else ""}; started {WXR.utcnow()} '
        '(UTC, from the clock)')
    log(f'program calcs/dr4_wx_rad.py SHA-256 {WXR.sha256(os.path.abspath(__file__))}')
    for f in ('idx', 'read', 'common', 'e3', 'match', 'p1pairs', 'noise'):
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
