"""WX looks, step M: the anchor matched in mass and distance (DR4-OPEN-READ.md,
dated addition of 2026-12-22, 17:07 UTC). Descriptive; no test, no letter.

IMPORTS calcs/dr4_wx_read.py, calcs/dr4_wx_common.py, calcs/dr4_wx_e3.py (its
function load only) and calcs/dr4_wx_p1pairs.py unchanged. DR4 motions only.

Modes (repository root):
  py -X utf8 calcs/dr4_wx_match.py selftest           simulated skies: gate (a), unit checks
  py -X utf8 calcs/dr4_wx_match.py gates [--nsky N]   simulated skies: gates (a) to (f)
  py -X utf8 calcs/dr4_wx_match.py sky --synthetic    the code path of `sky` on one simulated sky per sample
  py -X utf8 calcs/dr4_wx_match.py sky                THE REAL READ (once, after the commit)
Every mode but `sky` without --synthetic removes the measured velocities from
the pair dicts at loading.

Definitions.
 Offset of a group of pairs with weights w: D = weighted median of ln v~ minus
 the median of the pooled reference draws, each pair's draws carrying the same
 w. Step R: number = exp(D_wide - D_close) with w = 1. The reference (orbits,
 noise, cut) and the eccentricity index per separation bin are those of step R
 (Ref, Tables, estimate of dr4_wx_read), fitted on the sample's own angles,
 never reweighted.
 Matching: close pair in cell c gets (share of the wide group's pairs in c) /
 (share of the close pairs in c), shares over usable cells (>= 30 close
 pairs); pairs in unusable cells are dropped on both sides.
 Correction = ln(unmatched / matched) = D_close,weighted - D_close when no
 wide pair is dropped; that form is what is printed first, since it holds no
 wide velocity.
 Weighted median: mean of the two middle values when the cumulative weight
 meets one half exactly (relative tolerance 1e-9), so uniform weights give
 numpy.median and integer weights give dr4_wx_read.weighted_median_rows.
 Resampling: pairs drawn with replacement within each sample (independently in
 the two samples, which share no pair); edges, usable cells and the
 eccentricity index held; weights, medians, fits recomputed. Reference medians
 per resample come from the per-pair histograms of dr4_wx_read.PairHists,
 shifted to the exact point value, as in its bootstrap.
 Shift: d_un = ln(unmatched p1) - ln(unmatched wb5); d_M1 = the same with M1;
 S = d_M1 - d_un. The wide medians cancel in S when no wide pair is dropped,
 so S depends on the close pairs' velocities and the wide pairs' masses and
 distances only.

Readings, as changed before the look (gate (e) failed): readings 1 to 3 on the
difference d of M3 and reading 5 are WITHDRAWN; M3 and M5 are description.
Readings 1' to 3' on S replace them, with gate (e'); reading 4 asks for the
gates a, b, c, d, f and e'.
"""
import argparse
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import dr4_wx_e3 as E3        # noqa: E402  (asserts the two hashes below at import)
import dr4_wx_read as WXR     # noqa: E402

SHA_READ = 'aa5a2525c6da6aa8ee4e44074e2e53edc169c2a0d65d8e7e73b69ede2380ace2'
SHA_COMMON = '9d2aae6c52f46f9a0823794efbfcd80cfcf01730c7e354f708412fa0b75d758a'
sha256 = WXR.sha256
assert sha256(os.path.join(HERE, 'dr4_wx_read.py')) == SHA_READ, 'calcs/dr4_wx_read.py changed'
assert sha256(os.path.join(HERE, 'dr4_wx_common.py')) == SHA_COMMON, 'calcs/dr4_wx_common.py changed'

KFILE = os.path.join(ROOT, 'data', 'dr4_wx_factors_kke.txt')
GATES_REC = os.path.join(ROOT, 'data', 'dr4_wx_match_gates.txt')
NAMES = ('wb5', 'p1')
BINS = ('0.2-2 kAU', '2-6 kAU', '6-20 kAU', '20-50 kAU')
RECORDED = {'wb5': (0.9658, 0.9907, 0.9042), 'p1': (1.0607, 0.9841, 1.0178)}   # dr4_wx_sky.txt, dr4_wx_e3_sky_p1.txt
MIN_CLOSE = 30              # close pairs per usable cell (plan)
MIN_WIDE_M3 = 5             # M3 only: wide pairs of each sample per usable cell (choice; the plan is silent)
ALPHA_TRUE = (1.6, 1.5, 1.3, 0.9)                     # step E on DR4 (wb5), truth of the gate skies
ALPHA_P1 = (1.5, 2.1, 1.3, 0.6)                       # the p1 main sample's own fit (information line, synthetic sky)
OFF_L, OFF_H, OFF_N, OFF_F = 0.11, 0.04, 0.03, -0.03  # gate (b): lighter, heavier, nearer, farther
BOOT_SEED = {'wb5': 909, 'p1': 910}
SPECS = WXR.ref_specs()
MAIN_AXES = (('mtot', 3), ('dist', 3))
VARIANTS = (('mass alone', (('mtot', 3),)), ('distance alone', (('dist', 3),)),
            ('abs. mag. of fainter star x distance', (('mgf', 3), ('dist', 3))),
            ('mass x distance x velocity error', (('mtot', 3), ('dist', 3), ('sigv', 2))))


# ------------------------------------------------------------------ weighted quantiles
def wmed_rows(vals, W, chunk=250):
    """weighted median of the sorted values vals (n,) for every row of W (nb, n)"""
    out = np.empty(len(W))
    n = len(vals)
    for a in range(0, len(W), chunk):
        cs = np.cumsum(W[a:a + chunk], 1, dtype=np.float64)
        T = cs[:, -1:]
        i1 = np.sum(cs < T/2 - 1e-9*T, 1)
        i2 = np.sum(cs <= T/2 + 1e-9*T, 1)
        out[a:a + chunk] = 0.5*(vals[np.minimum(i1, n - 1)] + vals[np.minimum(i2, n - 1)])
    return out


def wmed(v, w=None):
    o = np.argsort(v, kind='stable')
    return float(wmed_rows(v[o], np.ones((1, len(v))) if w is None else np.asarray(w, float)[o][None])[0])


def count_quantile_rows(vals, C, q):
    """numpy.percentile (linear) of the sorted values with integer multiplicities C (nb, n)"""
    cs = np.cumsum(C, 1, dtype=np.float64)
    pos = q*(cs[:, -1:] - 1)
    lo = np.floor(pos)
    hi = np.minimum(lo + 1, cs[:, -1:] - 1)
    a = vals[np.minimum(np.sum(cs <= lo, 1), len(vals) - 1)]
    b = vals[np.minimum(np.sum(cs <= hi, 1), len(vals) - 1)]
    return a + (pos - lo)[:, 0]*(b - a)


# ------------------------------------------------------------------ samples
class Samp:
    """a main sample: reference, covariates, positions per separation bin"""
    def __init__(self, name, P, ref, rows, label=None):
        self.name, self.label, self.ref = name, label or name, ref
        self.rows = np.asarray(rows)
        r = self.rows
        self.n = len(r)
        self.sb, self.gb = ref.sb[r], ref.gb[r]
        self.pos = [np.nonzero(self.sb == s)[0] for s in range(4)]
        self.stratum = np.asarray(P['stratum'])[r].astype(int)
        mg = np.maximum(np.asarray(P['g1_e'])[r], np.asarray(P['g2_e'])[r]) + 5*np.log10(np.asarray(P['plx'])[r]) - 10
        self.cov = dict(mtot=np.asarray(P['mtot'], float)[r], dist=np.asarray(P['dist_pc'], float)[r],
                        mgf=mg, sigv=np.asarray(P['sigv_kms'], float)[r], s=np.asarray(P['s_kau'], float)[r])
        self.T = WXR.Tables(ref, self.rows, SPECS)
        self.groups = WXR.merge_groups(np.bincount(self.gb, minlength=7))
        self.ph = WXR.PairHists(ref, self.rows)
        self.mu_cache = {}
        self.ln = None

    def set_sky(self, lnvt, gam):
        self.ln, self.gam = np.asarray(lnvt), np.asarray(gam)
        self.est = WXR.estimate(self.T, self.ln, self.gam, self.sb, self.gb, self.groups)
        self.ia, self.ia_m = [int(j) for j in self.est['ia_c']], [int(j) for j in self.est['ia_m']]
        self.counts = np.bincount(self.sb*18 + np.minimum((self.gam/5).astype(int), 17), minlength=72).reshape(4, 18).astype(float)

    def shift(self, d):
        """add an offset per pair to ln v~ of the sky in place (the angles, hence the index, unchanged;
        the matched-companion fields of est are then stale and are not used by the gates)"""
        self.ln = self.ln + d

    def mu(self, s, j):
        """median of each pair's own reference draws, weights of spec j"""
        if (s, j) not in self.mu_cache:
            rr = self.rows[self.pos[s]]
            w, _ = self.ref.weights(SPECS[j], 0, rr)
            l = self.ref.l0[rr].astype(np.float64)
            o = np.argsort(l, 1)
            cs = np.cumsum(np.take_along_axis(w, o, 1), 1)
            i = np.minimum(np.sum(cs < 0.5*cs[:, -1:], 1), l.shape[1] - 1)
            self.mu_cache[(s, j)] = np.take_along_axis(l, o, 1)[np.arange(len(rr)), i]
        return self.mu_cache[(s, j)]


class Counts:
    """resampling multiplicities per sample, drawn once"""
    def __init__(self, nb):
        self.nb, self.c = nb, {}

    def of(self, S):
        if S.label not in self.c:
            rng = np.random.default_rng(BOOT_SEED[S.name])
            self.c[S.label] = np.stack([np.bincount(rng.integers(0, S.n, S.n), minlength=S.n)
                                        for _ in range(self.nb)]).astype(np.uint8)
        return self.c[S.label]


class Grp:
    """pairs of one or several samples, each part inside one separation bin"""
    def __init__(self, parts, cells):
        self.parts = [(S, s, np.arange(len(S.pos[s])) if loc is None else np.asarray(loc)) for S, s, loc in parts]
        self.cell = np.asarray(cells)
        self.ends = np.cumsum([0] + [len(p[2]) for p in self.parts])
        self.n = int(self.ends[-1])
        assert len(self.cell) == self.n

    def cov(self, k):
        return np.concatenate([S.cov[k][S.pos[s][loc]] for S, s, loc in self.parts])

    def vals(self):
        return np.concatenate([S.ln[S.pos[s][loc]] for S, s, loc in self.parts])

    def C(self, bs):
        return np.concatenate([bs.of(S)[:, S.pos[s][loc]] for S, s, loc in self.parts], 1).astype(np.float32)

    def key(self, ia):
        return tuple(ia[S.name][s] for S, s, _ in self.parts)

    def fine(self, w, ia, comp=0):
        """pooled fine histogram of the reference with pair weights w, in the arithmetic of
        dr4_wx_read.Tables (same order of additions, summed over the g bins last)"""
        h = np.zeros(WXR.NB)
        for k, (S, s, loc) in enumerate(self.parts):
            rr = S.rows[S.pos[s][loc]]
            ww, _ = S.ref.weights(SPECS[ia[S.name][s]], comp, rr)
            lb = WXR.fine_bin((S.ref.l1 if comp else S.ref.l0)[rr])
            key = (S.gb[S.pos[s][loc]][:, None]*WXR.NB + lb).ravel()
            pw = np.asarray(w, float)[self.ends[k]:self.ends[k + 1]]
            h = h + np.bincount(key, (ww*pw[:, None]).ravel(), 7*WXR.NB).reshape(7, WXR.NB).sum(0)
        return h

    def coarse(self, W, ia, comp=0):
        h = 0.0
        for k, (S, s, loc) in enumerate(self.parts):
            H = S.ph.H(s, ia[S.name][s], comp)
            if len(loc) != len(H):
                H = H[loc]
            h = h + np.asarray(W[:, self.ends[k]:self.ends[k + 1]], np.float32) @ H
        return np.asarray(h, dtype=np.float64)


def cellcount(C, cell, nc):
    return np.stack([C[:, cell == c].sum(1, dtype=np.float64) for c in range(nc)], 1)


def ratio(a, b):
    return np.where(b > 0, a/np.where(b > 0, b, 1.0), 0.0)


def hq(h, q=0.5, coarse=False):
    return WXR.hist_quantile(h, q, WXR.LOC, WXR.DLC) if coarse else WXR.hist_quantile(h, q)


class Weighted:
    """groups with a common rule giving each group's pair weights from the
    pairs' multiplicities; medians with caching of the reference part"""
    def __init__(self, groups, rule):
        self.g, self.rule = groups, rule
        self.w1 = rule([np.ones((1, G.n)) for G in groups])
        self.bs, self.wb, self.cache = None, None, {}

    def set_boot(self, bs):
        if self.bs is not bs:
            self.bs = bs
            self.wb = [np.asarray(W, np.float32) for W in self.rule([G.C(bs) for G in self.g])]
            self.cache = {k: v for k, v in self.cache.items() if k[0] == 'pt'}

    def ref_pt(self, i, ia, q=0.5):
        k = ('pt', i, self.g[i].key(ia), q)
        if k not in self.cache:
            self.cache[k] = float(hq(self.g[i].fine(self.w1[i][0], ia)[None], q)[0])
        return self.cache[k]

    def ref_bt(self, i, ia, q=0.5):
        k = ('bt', i, self.g[i].key(ia), q)
        if k not in self.cache:
            base = hq(self.g[i].coarse(self.w1[i], ia), q, True)[0]
            self.cache[k] = self.ref_pt(i, ia, q) + hq(self.g[i].coarse(self.wb[i], ia), q, True) - base
        return self.cache[k]

    def _sorted(self, i):
        v = self.g[i].vals()
        o = np.argsort(v, kind='stable')
        return v[o], o

    def D(self, i, ia):
        v, o = self._sorted(i)
        return float(wmed_rows(v, self.w1[i][:, o])[0]) - self.ref_pt(i, ia)

    def Db(self, i, ia):
        v, o = self._sorted(i)
        return wmed_rows(v, self.wb[i][:, o]) - self.ref_bt(i, ia)

    # reference with companions, their share per group matched to the tail v~ > 1.7
    def _mix(self, h0, h1, tl, it):
        f = WXR.match_f(tl, WXR.tail_share(h0, it), WXR.tail_share(h1, it))
        return f, (1 - f)[:, None]*WXR.norm(h0) + f[:, None]*WXR.norm(h1)

    def D_comp(self, i, iam):
        G, w = self.g[i], self.w1[i]
        v = G.vals()
        tl = np.array([w[0][v > WXR.LN_TAIL].sum()/w[0].sum()])
        f, h = self._mix(G.fine(w[0], iam, 0)[None], G.fine(w[0], iam, 1)[None], tl, WXR.ITAIL)
        return wmed(v, w[0]) - float(hq(h)[0]), float(f[0])

    def Db_comp(self, i, iam):
        G, W = self.g[i], self.wb[i]
        v, o = self._sorted(i)
        m, f = self.D_comp(i, iam)
        ref = wmed(G.vals(), self.w1[i][0]) - m
        b0, b1 = G.coarse(self.w1[i], iam, 0), G.coarse(self.w1[i], iam, 1)
        base = hq((1 - f)*WXR.norm(b0) + f*WXR.norm(b1), 0.5, True)[0]
        tl = W[:, G.vals() > WXR.LN_TAIL].sum(1, dtype=np.float64)/W.sum(1, dtype=np.float64)
        _, h = self._mix(G.coarse(W, iam, 0), G.coarse(W, iam, 1), tl, WXR.ITAILC)
        return wmed_rows(v, W[:, o]) - (ref + hq(h, 0.5, True) - base)


class Contrast(Weighted):
    """number of group A (0) against group B (1), B reweighted to A's cells"""
    def __init__(self, A, B, nc):
        self.nc = nc
        self.nA, self.nB = np.bincount(A.cell, minlength=nc), np.bincount(B.cell, minlength=nc)
        self.usable = (self.nB >= MIN_CLOSE) if nc > 1 else np.ones(1, bool)
        u = self.usable

        def rule(Cs):
            CA, CB = Cs
            a, b = cellcount(CA, A.cell, nc)*u, cellcount(CB, B.cell, nc)*u
            fac = ratio(a/a.sum(1, keepdims=True), b/b.sum(1, keepdims=True))
            return [CA*u[A.cell], CB*fac[:, B.cell]]
        super().__init__([A, B], rule)

    def ln(self, ia):
        return self.D(0, ia) - self.D(1, ia)

    def lnb(self, ia):
        return self.Db(0, ia) - self.Db(1, ia)

    def ln_comp(self, iam):
        return self.D_comp(0, iam)[0] - self.D_comp(1, iam)[0]

    def lnb_comp(self, iam):
        return self.Db_comp(0, iam) - self.Db_comp(1, iam)

    def support(self):
        w = self.w1[1][0]
        A, B = self.g
        wa = self.w1[0][0]
        act = self.usable & (self.nA + self.nB > 0)
        o = dict(cells=int(np.sum(self.nA + self.nB > 0)), usable=int(act.sum()),
                 dropA=1 - self.nA[self.usable].sum()/A.n, dropB=1 - self.nB[self.usable].sum()/B.n,
                 neff=w.sum()**2/np.sum(w*w), wmax=w.max()/w[w > 0].mean(), nB=B.n)
        for k in ('mtot', 'dist'):
            la, lb = np.log(A.cov(k)), np.log(B.cov(k))
            o[k] = (np.sum(wa*la)/wa.sum(), np.sum(w*lb)/w.sum(), lb.mean())
        return o


class Pairing(Weighted):
    """M3 in one wide bin: groups wide 1, close 1, wide 2, close 2, all brought
    to the pooled occupancy of the usable cells by the two wide groups"""
    def __init__(self, A1, B1, A2, B2, nc):
        G = [A1, B1, A2, B2]
        self.cnt = [np.bincount(g.cell, minlength=nc) for g in G]
        u = self.usable = ((self.cnt[1] >= MIN_CLOSE) & (self.cnt[3] >= MIN_CLOSE)
                           & (self.cnt[0] >= MIN_WIDE_M3) & (self.cnt[2] >= MIN_WIDE_M3))
        self.nc = nc

        def rule(Cs):
            n = [cellcount(C, g.cell, nc)*u for C, g in zip(Cs, G)]
            t = n[0] + n[2]
            t = t/t.sum(1, keepdims=True)
            return [C*ratio(t, x/x.sum(1, keepdims=True))[:, g.cell] for C, x, g in zip(Cs, n, G)]
        super().__init__(G, rule)
        self.keep = [float(c[u].sum()/c.sum()) for c in self.cnt]

    def lns(self, ia):
        D = [self.D(i, ia) for i in range(4)]
        return D[0] - D[1], D[2] - D[3]

    def lnsb(self, ia):
        D = [self.Db(i, ia) for i in range(4)]
        return D[0] - D[1], D[2] - D[3]


# ------------------------------------------------------------------ building the contrasts
def edges_of(vals, q):
    return np.percentile(vals, [100.0*i/q for i in range(1, q)])


def cells_of(covs, edges):
    """covs, edges: lists over the axes; returns the cell index"""
    c = np.zeros(len(covs[0]), int)
    for v, e in zip(covs, edges):
        c = c*(len(e) + 1) + np.searchsorted(e, v, side='left')
    return c


def scheme(S, axes):
    """cell of every pair of S; edges = quantiles of S's close pairs"""
    p0 = S.pos[0]
    ed = [edges_of(S.cov[k][p0], q) for k, q in axes]
    return cells_of([S.cov[k] for k, _ in axes], ed), int(np.prod([q for _, q in axes])), ed


def contrast(S, b, cell, nc, close=None):
    p0 = S.pos[0]
    loc = np.arange(len(p0)) if close is None else np.nonzero(close[p0])[0]
    return Contrast(Grp([(S, b, None)], cell[S.pos[b]]), Grp([(S, 0, loc)], cell[p0[loc]]), nc)


def m4_contrast(S, cell, nc):
    p0 = S.pos[0]
    out = S.cov['s'][p0] > np.median(S.cov['s'][p0])
    a, b = np.nonzero(out)[0], np.nonzero(~out)[0]
    return Contrast(Grp([(S, 0, a)], cell[p0[a]]), Grp([(S, 0, b)], cell[p0[b]]), nc)


class Design:
    """every contrast of the plan for the two samples"""
    def __init__(self, D, variants=True):
        self.S = D
        self.U, self.M, self.M4, self.V, self.edges = {}, {}, {}, {}, {}
        for nm in NAMES:
            S = D[nm]
            one = np.zeros(S.n, int)
            cell, nc, self.edges[nm] = scheme(S, MAIN_AXES)
            self.U[nm] = {b: contrast(S, b, one, 1) for b in (1, 2, 3)}
            self.M[nm] = {b: contrast(S, b, cell, nc) for b in (1, 2, 3)}
            self.M4[nm] = m4_contrast(S, cell, nc)
            if variants:
                V = self.V[nm] = {}
                for lab, axes in VARIANTS:
                    c, k, _ = scheme(S, axes)
                    V[lab] = {b: contrast(S, b, c, k) for b in (1, 2, 3)}
                V['close pairs above 1e-8 m/s^2 only'] = {b: contrast(S, b, cell, nc, close=S.gb == 0) for b in (1, 2, 3)}
        # common cells of the two samples: terciles of the pooled close pairs
        ks = [k for k, _ in MAIN_AXES]
        self.cedges = [edges_of(np.concatenate([D[nm].cov[k][D[nm].pos[0]] for nm in NAMES]), q) for k, q in MAIN_AXES]
        self.nc = int(np.prod([q for _, q in MAIN_AXES]))
        cc = {nm: cells_of([D[nm].cov[k] for k in ks], self.cedges) for nm in NAMES}
        self.M3, self.PO = {}, {}

        def G(nms, b):
            return Grp([(D[nm], b, None) for nm in nms], np.concatenate([cc[nm][D[nm].pos[b]] for nm in nms]))
        for b in (1, 2, 3):
            self.M3[b] = Pairing(G(['p1'], b), G(['p1'], 0), G(['wb5'], b), G(['wb5'], 0), self.nc)
            self.PO[b] = Contrast(G(NAMES, b), G(NAMES, 0), self.nc)

    def ia(self):
        return {nm: self.S[nm].ia for nm in NAMES}

    def shift(self, b, boot=False):
        """(d_un, S) in wide bin b, points or resamples (set_boot done on U and M)"""
        ia = self.ia()
        u, m = ([(X[nm][b].lnb(ia) if boot else X[nm][b].ln(ia)) for nm in ('p1', 'wb5')] for X in (self.U, self.M))
        return u[0] - u[1], (m[0] - m[1]) - (u[0] - u[1])

    def ia_swapped(self):
        return {'wb5': self.S['p1'].ia, 'p1': self.S['wb5'].ia}

    def ia_common(self):
        """one index per bin: the maximum of the summed log likelihood of the two samples' angles"""
        grid = [SPECS.index(('a', float(a))) for a in WXR.ALPHAS]
        out = []
        for s in range(4):
            L = sum(WXR.lnl_cells(self.S[nm].counts[s][None], WXR.norm(self.S[nm].T.ang[0, grid, s])) for nm in NAMES)
            out.append(int(grid[int(np.argmax(L))]))
        return {nm: out for nm in NAMES}


# ------------------------------------------------------------------ M2
def lad(X, y, C, iters=60):
    """median regression by iteratively reweighted least squares for every row of
    multiplicities C (nb, n); returns (nb, p). Checked against linear programming in selftest."""
    p = X.shape[1]
    XX = (X[:, :, None]*X[:, None, :]).reshape(len(X), p*p)
    Xy = X*y[:, None]
    W = np.asarray(C, dtype=np.float64)
    be = np.linalg.solve((W @ XX).reshape(-1, p, p), (W @ Xy)[..., None])[..., 0]
    for k in range(iters):
        eps = max(0.1*0.8**k, 1e-6)
        w = W/np.maximum(np.abs(y - be @ X.T), eps)
        be = np.linalg.solve((w @ XX).reshape(-1, p, p), (w @ Xy)[..., None])[..., 0]
    return be


def m2_xy(S, s, cen):
    lm = np.log(S.cov['mtot'][S.pos[s]]) - cen[0]
    ld = np.log(S.cov['dist'][S.pos[s]]) - cen[1]
    return np.stack([np.ones(len(lm)), lm, ld, lm*ld], 1), S.ln[S.pos[s]] - S.mu(s, S.ia[s])


def m2(S, bs=None, iters=60):
    """per wide bin: ln number with the fit, ln number against the close pairs' plain median, raw median
    residual; the coefficients; with bs the resampled versions"""
    cen = [np.log(S.cov[k][S.pos[0]]).mean() for k in ('mtot', 'dist')]
    X0, y0 = m2_xy(S, 0, cen)
    wide = {b: m2_xy(S, b, cen) for b in (1, 2, 3)}
    be = lad(X0, y0, np.ones((1, len(y0))), 2*iters)
    m0 = np.median(y0)
    pt = dict(coef=be[0], close=m0, fit={b: float(np.median(y - X @ be[0])) for b, (X, y) in wide.items()},
              nofit={b: float(np.median(y) - m0) for b, (X, y) in wide.items()},
              raw={b: float(np.median(y)) for b, (X, y) in wide.items()})
    if bs is None:
        return pt, None
    C = bs.of(S)
    nb = len(C)
    o0 = np.argsort(y0, kind='stable')
    C0 = C[:, S.pos[0]].astype(np.float32)
    mc = wmed_rows(y0[o0], C0[:, o0])
    bb = np.concatenate([lad(X0, y0, C0[a:a + 250], iters) for a in range(0, nb, 250)])
    bt = dict(coef=bb, fit={}, nofit={})
    for b, (X, y) in wide.items():
        Cw = C[:, S.pos[b]].astype(np.float32)
        o = np.argsort(y, kind='stable')
        bt['nofit'][b] = wmed_rows(y[o], Cw[:, o]) - mc
        R = y - bb @ X.T
        oo = np.argsort(R, 1)
        R, Cw = np.take_along_axis(R, oo, 1), np.take_along_axis(Cw, oo, 1)
        bt['fit'][b] = np.array([wmed_rows(R[i], Cw[i:i + 1])[0] for i in range(nb)])
    return pt, bt


# ------------------------------------------------------------------ M5
QS = (0.25, 0.5, 0.75, 0.9)
QUADS = (('lighter, nearer', 1, 1), ('heavier, nearer', 0, 1), ('lighter, farther', 1, 0), ('heavier, farther', 0, 0))


def m5_offsets(S, loc, bs):
    """offsets of the four percentiles for close pairs loc: point (4,), resamples (nb, 4)"""
    ia = {S.name: S.ia}
    G = Grp([(S, 0, loc)], np.zeros(len(loc), int))
    v = np.sort(G.vals())
    o = np.argsort(G.vals(), kind='stable')
    one = np.ones((1, G.n))
    hf, hc = G.fine(one[0], ia)[None], G.coarse(one, ia)
    C = G.C(bs)
    hb = G.coarse(C, ia)
    pt, bt = np.empty(4), np.empty((bs.nb, 4))
    for i, q in enumerate(QS):
        r = hq(hf, q)[0]
        pt[i] = np.percentile(v, 100*q) - r
        bt[:, i] = count_quantile_rows(v, C[:, o], q) - (r + hq(hb, q, True) - hq(hc, q, True)[0])
    return pt, bt


def m5(S, bs):
    p0 = S.pos[0]
    lm, ld = S.cov['mtot'][p0], S.cov['dist'][p0]
    light, near = lm <= np.median(lm), ld <= np.median(ld)
    st = S.stratum[p0]
    out = {'all close pairs': (np.arange(len(p0)),)}
    for q in sorted(set(st)):
        out[f'quality quartile {q + 1}'] = (np.nonzero(st == q)[0],)
    for sq in [None] + sorted(set(st)):
        for nm, l, n in QUADS:
            m = (light == bool(l)) & (near == bool(n)) & (True if sq is None else st == sq)
            out[nm + ('' if sq is None else f', quartile {sq + 1}')] = (np.nonzero(m)[0],)
    return {k: (len(v[0]),) + m5_offsets(S, v[0], bs) for k, v in out.items()}


def reading5(ex):
    """ex: median's minus 25th percentile's lighter-minus-heavier difference, nearer and farther half;
    either name needs its condition in both halves"""
    if all(abs(x) <= 0.02 for x in ex):
        return '"a mass scale"'
    return '"added motion" (companions)' if all(x >= 0.03 for x in ex) else 'neither'


class Quads:
    """the four quadrants of the close pairs, point values of reading 5 only (gates)"""
    def __init__(self, S):
        p0 = S.pos[0]
        lm, ld = S.cov['mtot'][p0], S.cov['dist'][p0]
        light, near = lm <= np.median(lm), ld <= np.median(ld)
        loc = [np.nonzero((light == bool(l)) & (near == bool(n)))[0] for _, l, n in QUADS]
        self.S = S
        self.w = Weighted([Grp([(S, 0, x)], np.zeros(len(x), int)) for x in loc], lambda Cs: Cs)

    def excess(self):
        ia = {self.S.name: self.S.ia}
        d = [np.percentile(G.vals(), 50) - self.w.ref_pt(i, ia, 0.5) - np.percentile(G.vals(), 25) + self.w.ref_pt(i, ia, 0.25)
             for i, G in enumerate(self.w.g)]
        return d[0] - d[1], d[2] - d[3]


# ------------------------------------------------------------------ loading and simulated skies
def load_samples(keep, log, K=200, subs=False):
    k5, kE5 = WXR.read_factors(KFILE)
    log(f'factor file data/dr4_wx_factors_kke.txt sha256 {sha256(KFILE)}: k {k5}, kE {kE5} (by angular slice)')
    Bref = WXR.bank(1_000_000, 101)
    out, rowsets = {}, {}
    for nm in NAMES:
        P, src, _ = E3.load(nm, keep_velocities=keep)
        if not keep:
            assert not any(k in P for k in WXR.VEL_KEYS + E3.P1_VEL_KEYS)
        if nm == 'wb5':                                   # the superset of the recorded run: Q1 + Q2
            P = WXR.subset(P, np.isin(P['stratum'], (0, 1)))
        k, kE = WXR.k_from_theta(P['theta_arcsec'], k5), WXR.k_from_theta(P['theta_arcsec'], kE5)
        ref = WXR.Ref(P, Bref, K=K, seed=303, k=k, kE=kE)
        rows = np.nonzero(WXR.main_mask(P))[0]
        S = Samp(nm, P, ref, rows)
        S.Pm = WXR.subset(P, rows)
        S.km, S.kEm = k[rows], kE[rows]
        S.sky = (np.log(np.asarray(P['vt'], float)[rows]), np.asarray(P['gam'], float)[rows]) if keep else None
        if subs:
            S.subs = {q: Samp(nm, P, ref, rows[S.stratum == q], label=f'{nm} Q{q + 1}') for q in (0, 1)}
        out[nm] = S
        rowsets[nm] = np.asarray(P['catalogue_row'])[rows]
        log(f'sample {nm}: {src}{"" if keep else " (properties only; measured velocities removed)"}; main sample {S.n} pairs; '
            f'bins {"/".join(str(len(p)) for p in S.pos)}; pairs without a surviving reference draw {S.T.lost[0].max()}')
    log(f'pairs in both samples: {len(np.intersect1d(rowsets["wb5"], rowsets["p1"]))}')
    return out


class Simulator:
    def __init__(self, D):
        self.B = WXR.bank(1_000_000, 202)
        self.samp = WXR.TruthSampler(self.B, 1.6)
        self.Q = {nm: WXR.prep(S.Pm, S.km, S.kEm) for nm, S in D.items()}
        self.D = D

    def sky(self, nm, seed, kappa=1.0, alpha=ALPHA_TRUE, comp=0.0):
        st = dict(WXR.STD_TRUTH, alpha=np.array(alpha), kappa=kappa, comp=comp)
        vt, gam, nl = WXR.sim_sky(self.Q[nm], self.B, self.samp, st, np.random.default_rng(seed + [NAMES.index(nm)]))
        self.D[nm].set_sky(np.log(vt), gam)
        return nl


def stellar_offset(S, mm, md):
    return (np.where(S.cov['mtot'] <= mm, OFF_L, OFF_H) + np.where(S.cov['dist'] <= md, OFF_N, OFF_F))


def own_offset(S):
    return stellar_offset(S, np.median(S.cov['mtot']), np.median(S.cov['dist']))


def common_offset(D):
    mm, md = (np.median(np.concatenate([D[nm].cov[k] for nm in NAMES])) for k in ('mtot', 'dist'))
    return {nm: stellar_offset(D[nm], mm, md) for nm in NAMES}


# ------------------------------------------------------------------ readings
def iv(a):
    return np.percentile(a, [5, 95])


def reading123(d1, i1, i2):
    """readings 1 to 3 on d at 2-6 kAU (its interval i1) and the interval i2 at 6-20 kAU"""
    in1, in2 = i1[0] <= 0 <= i1[1], i2[0] <= 0 <= i2[1]
    if in1 and abs(d1) <= 0.04 and in2:
        return 1
    if abs(d1) >= 0.07 and not in1:
        return 2
    return 3


def conditions_shift(dun, S, i):
    """the conditions of readings 1' and 2'"""
    return bool(dun > 0 and S <= -0.5*dun), bool(i[0] >= -0.03 and i[1] <= 0.03)


def reading_shift(dun, S, i):
    """1' before 2' (both can hold only for d_un below 0.06), else 3'"""
    a, b = conditions_shift(dun, S, i)
    return 1 if a else 2 if b else 3


TXT = {1: 'reading 1\', "composition accounts for the gap"', 2: 'reading 2\', "composition does not account for it"',
       3: 'reading 3\', undecided'}
WITHDRAWN5 = ('reading 5 is withdrawn before the look: this count shows that it cannot recognise a pure mass-scale offset')


# ------------------------------------------------------------------ gates
def spread(x):
    return f'{np.median(x):+.4f} ({np.percentile(x, 16):+.4f} to {np.percentile(x, 84):+.4f})'


def gate_a(Dn, D, log):
    """uniform weights against dr4_wx_read.estimate, bit for bit, on the skies now set"""
    ok = True
    for nm in NAMES:
        S = D[nm]
        ia, iam = {nm: S.ia}, {nm: S.ia_m}
        for lab, key, got in (('without companions', 'gamma_c', [Dn.U[nm][b].ln(ia) for b in (1, 2, 3)]),
                              ('matched companions', 'gamma_m', [Dn.U[nm][b].ln_comp(iam) for b in (1, 2, 3)])):
            want = S.est['s'][key][1:]
            g = np.exp(got)
            e = bool(np.array_equal(g, want))
            if key == 'gamma_c':
                ok &= e
            log(f'  {nm} {lab}: M1 uniform {", ".join(f"{x:.10f}" for x in g)}; step R {", ".join(f"{x:.10f}" for x in want)}; '
                f'{"equal" if e else f"max difference {np.max(np.abs(g - want)):.1e}"}'
                + ('' if key == 'gamma_c' else ' (information)'))
    return ok


def print_support(Dn, log):
    log('  sample bin | cells (usable) | share dropped wide, close | n close, effective n after weighting, largest weight over '
        'mean | mean ln mass: bin, anchor weighted, anchor unweighted | mean ln distance: the same')
    for nm in NAMES:
        for b in (1, 2, 3):
            o = Dn.M[nm][b].support()
            log(f'  {nm:>3s} {BINS[b]:>9s} | {o["cells"]} ({o["usable"]}) | {o["dropA"]:.4f}, {o["dropB"]:.4f} | {o["nB"]}, '
                f'{o["neff"]:.0f}, {o["wmax"]:.2f} | ' + ' | '.join(', '.join(f'{x:+.4f}' for x in o[k]) for k in ('mtot', 'dist')))
    log(f'  M3, common cells (edges: terciles of the pooled close pairs; mass {np.round(Dn.cedges[0], 3)}, distance '
        f'{np.round(Dn.cedges[1], 1)} pc; usable: >= {MIN_CLOSE} close and >= {MIN_WIDE_M3} wide pairs in BOTH samples):')
    for b in (1, 2, 3):
        m = Dn.M3[b]
        nf = [w[0].sum()**2/np.sum(w[0]**2) for w in m.w1]
        log(f'      {BINS[b]:>9s}: usable {int(m.usable.sum())} of {m.nc}; share kept p1 wide {m.keep[0]:.4f} close {m.keep[1]:.4f}, '
            f'wb5 wide {m.keep[2]:.4f} close {m.keep[3]:.4f}; effective n p1 {nf[0]:.0f}/{m.g[0].n}, {nf[1]:.0f}/{m.g[1].n}; '
            f'wb5 {nf[2]:.0f}/{m.g[2].n}, {nf[3]:.0f}/{m.g[3].n}')


def kept26(Dn):
    """share of each sample's pairs at 2-6 kAU in usable cells: the smaller of M1's and M3's"""
    return {'wb5': (1 - Dn.M['wb5'][1].support()['dropA'], Dn.M3[1].keep[2]),
            'p1': (1 - Dn.M['p1'][1].support()['dropA'], Dn.M3[1].keep[0])}


def gates(args, log):
    t0 = time.time()
    D = load_samples(False, log)
    Dn = Design(D, variants=False)
    sim = Simulator(D)
    ns, ne = args.nsky, args.nsky_e or args.nsky
    log(f'truth of the skies: Newton, index per bin {ALPHA_TRUE} in both samples, separation law 1.6, no companions, k and kE of '
        f'the factor file, the catalogue cut; {ns} skies per truth ({ne} in gate (e), {args.nboot_e} resamples per sky, the same '
        'multiplicities for every sky)')
    log(f'setup {time.time() - t0:.1f} s')
    log('support of the real pairs (properties only):')
    print_support(Dn, log)
    res = {}

    def verdict(g, ok, txt=''):
        res[g] = res.get(g, True) and bool(ok)
        return 'PASS' if ok else 'FAILED'

    def points(nm, with_m2=False):
        S = D[nm]
        ia = {nm: S.ia}
        o = dict(U=[Dn.U[nm][b].ln(ia) for b in (1, 2, 3)], M=[Dn.M[nm][b].ln(ia) for b in (1, 2, 3)],
                 M4=Dn.M4[nm].ln(ia))
        if with_m2:
            o['r5'] = reading5(quads[nm].excess())
            pt, _ = m2(S)
            o['M2'], o['M2n'] = [pt['fit'][b] for b in (1, 2, 3)], [pt['nofit'][b] for b in (1, 2, 3)]
        return o

    def stack(L, k):
        return np.array([x[k] for x in L])
    log('')
    log('GATE (a): uniform weights against the unchanged functions of step R (one simulated sky per sample)')
    for nm in NAMES:
        sim.sky(nm, [7000, 0])
    log('  ' + verdict('a', gate_a(Dn, D, log)))
    # -------- (b), (f), and the paired skies of (d)
    off = {nm: own_offset(D[nm]) for nm in NAMES}
    quads = {nm: Quads(D[nm]) for nm in NAMES}
    R = {}

    def run(tag, seed, kap, offs=(False, True), alpha=ALPHA_TRUE, with_m2=False):
        t = time.time()
        for nm in NAMES:
            kv = kap(D[nm])
            a = alpha[nm] if isinstance(alpha, dict) else alpha
            for i in range(ns):
                sim.sky(nm, [seed, i], kv, alpha=a)
                if False in offs:
                    R.setdefault((tag, nm, 0), []).append(points(nm))
                if True in offs:
                    D[nm].shift(off[nm])
                    R.setdefault((tag, nm, 1), []).append(points(nm, with_m2))
        log(f'  ran {tag}: {time.time() - t:.0f} s')
    log('')
    run('null', 7100, lambda S: 1.0, with_m2=True)
    run('null, own index', 7100, lambda S: 1.0, alpha={'wb5': ALPHA_TRUE, 'p1': ALPHA_P1})
    for f in (1.05, 1.10):
        run(f'c{f:.2f}', 7200 + int(round(100*f)), lambda S, f=f: np.where(S.sb > 0, f, 1.0), offs=(True,))
    # g_N in log10 as dr4_wx_read.logg; 1 above -8, 1.10 below -10, linear between
    run('d', 7100, lambda S: 1 + 0.10*np.clip((-8 - WXR.logg(S.Pm))/2, 0, 1))

    def med(tag, nm, o, k):
        return np.median(np.exp(stack(R[(tag, nm, o)], k)), 0)
    log('')
    log(f'GATE (b): Newtonian skies with the offset in ln v~ ({OFF_L:+.2f} lighter, {OFF_H:+.2f} heavier, {OFF_N:+.2f} nearer, '
        f'{OFF_F:+.2f} farther; halves at the medians of the sample\'s main pairs); median over skies of M1 within 0.02 of 1')
    for nm in NAMES:
        m, u, m2f, m2n = (med('null', nm, 1, k) for k in ('M', 'U', 'M2', 'M2n'))
        m0, u0 = med('null', nm, 0, 'M'), med('null', nm, 0, 'U')
        x, xu = np.exp(stack(R[('null', nm, 1)], 'M')), np.exp(stack(R[('null', nm, 1)], 'U'))
        own = med('null, own index', nm, 1, 'M')
        for i in range(3):
            log(f'  {nm:>3s} {BINS[i + 1]:>9s}: M1 {m[i]:.4f} (scatter {x[:, i].std():.4f}) {verdict("b", abs(m[i] - 1) <= 0.02)}; '
                f'unmatched {u[i]:.4f} (scatter {xu[:, i].std():.4f}); M2 {m2f[i]:.4f}, without its fit {m2n[i]:.4f}; without the '
                f'offset M1 {m0[i]:.4f}, unmatched {u0[i]:.4f}'
                + (f'; truth index {ALPHA_P1}: M1 {own[i]:.4f}' if nm == 'p1' else ''))
    for nm in NAMES:
        r5 = [x['r5'] for x in R[('null', nm, 1)]]
        log(f'  information, reading 5 on these skies (true: an offset common to all percentiles), {nm}: ' + ', '.join(
            f'{k} {np.mean([x == k for x in r5]):.3f}' for k in ('"a mass scale"', '"added motion" (companions)', 'neither')))
    log(f'  {WITHDRAWN5}')
    log('  the gap an offset of the size seen on the close pairs opens (these skies, thresholds of each sample\'s own; no pass mark): '
        'median (16-84) over skies')
    for i in range(3):
        u, m = (stack(R[('null', 'p1', 1)], k)[:, i] - stack(R[('null', 'wb5', 1)], k)[:, i] for k in 'UM')
        log(f'    {BINS[i + 1]:>9s}: d_un {spread(u)}; S {spread(m - u)}')
    log('')
    log('GATE (c): a factor on the orbital velocity beyond 2 kAU on top of the offset; M1 within 0.02, 0.02, 0.03 (wb5), 0.03, '
        '0.03, 0.04 (p1)')
    for f in (1.05, 1.10):
        for nm in NAMES:
            m, u = med(f'c{f:.2f}', nm, 1, 'M'), med(f'c{f:.2f}', nm, 1, 'U')
            for i in range(3):
                tol = ((0.02, 0.02, 0.03) if nm == 'wb5' else (0.03, 0.03, 0.04))[i]
                log(f'  factor {f:.2f} {nm:>3s} {BINS[i + 1]:>9s}: M1 {m[i]:.4f} ({m[i] - f:+.4f}) {verdict("c", abs(m[i] - f) <= tol)}; '
                    f'unmatched {u[i]:.4f}')
    log('')
    log('GATE (d): a factor of acceleration only, on every pair; M1 with the offset within 0.02 of M1 on the same skies without '
        'it. Share removed: 1 - (ln M1 factor - ln M1 Newton)/(ln unmatched factor - ln unmatched Newton), paired skies, no offset')
    for nm in NAMES:
        a, b = np.exp(stack(R[('d', nm, 0)], 'M')), np.exp(stack(R[('d', nm, 1)], 'M'))
        df = np.median(b, 0) - np.median(a, 0)
        gm = np.median(stack(R[('d', nm, 0)], 'M') - stack(R[('null', nm, 0)], 'M'), 0)
        gu = np.median(stack(R[('d', nm, 0)], 'U') - stack(R[('null', nm, 0)], 'U'), 0)
        for i in range(3):
            log(f'  {nm:>3s} {BINS[i + 1]:>9s}: M1 without offset {np.median(a[:, i]):.4f}, with offset {np.median(b[:, i]):.4f}, '
                f'difference {df[i]:+.4f} (median per sky {np.median(b[:, i] - a[:, i]):+.4f}) {verdict("d", abs(df[i]) <= 0.02)}; '
                f'gain in ln: matched {gm[i]:+.4f}, unmatched {gu[i]:+.4f}, share removed by matching {1 - gm[i]/gu[i]:+.3f}')
    # -------- (e)
    log('')
    bs = Counts(args.nboot_e)
    coff = common_offset(D)
    mm = [Dn.M3[1], Dn.M3[2]]
    for m in mm:
        m.set_boot(bs)
    for tag, want in (('common stellar offset, no other difference', 1), ('no offset, p1 at 2-6 kAU x 1.10 (orbital velocity)', 2)):
        t = time.time()
        rd, ds, din, m4, du = [], [], [], [], []
        for i in range(ne):
            for nm in NAMES:
                S = D[nm]
                sim.sky(nm, [7300 + want, i], np.where(S.sb == 1, 1.10, 1.0) if (want == 2 and nm == 'p1') else 1.0)
                if want == 1:
                    S.shift(coff[nm])
            ia = Dn.ia()
            d, I = [], []
            for m in mm:
                a, b = m.lns(ia)
                A, B = m.lnsb(ia)
                d.append(a - b)
                I.append(iv(A - B))
            rd.append(reading123(d[0], I[0], I[1]))
            ds.append(d)
            du.append([Dn.U['p1'][b].ln(ia) - Dn.U['wb5'][b].ln(ia) for b in (1, 2)])
            din.append([I[0][0] <= 0 <= I[0][1], I[1][0] <= 0 <= I[1][1], I[0][1] - I[0][0], I[1][1] - I[1][0]])
            m4.append([np.exp(Dn.M4[nm].ln({nm: D[nm].ia})) for nm in NAMES])
        rd, ds, din, m4, du = map(np.array, (rd, ds, din, m4, du))
        share = [float(np.mean(rd == k)) for k in (1, 2, 3)]
        m4ok = np.all((m4 >= 0.95) & (m4 <= 1.05), 1)
        if want == 1:
            log('GATE (e): the readings on two-sample skies (before reading 4); the wanted reading in at least 90 per cent')
        log(f'  {tag}: reading 1 {share[0]:.3f}, reading 2 {share[1]:.3f}, undecided {share[2]:.3f} of {ne} skies; reading {want} '
            f'{verdict("e", share[want - 1] >= 0.90)} ({time.time() - t:.0f} s)')
        log(f'      d at 2-6 kAU: median {np.median(ds[:, 0]):+.4f}, scatter {ds[:, 0].std():.4f}, mean half width of the 5-95 interval '
            f'{din[:, 2].mean()/2:.4f} ({din[:, 2].mean()/2/ds[:, 0].std():.2f} sigma; 1.64 expected); at 6-20 kAU {np.median(ds[:, 1]):+.4f}, '
            f'{ds[:, 1].std():.4f}, {din[:, 3].mean()/2:.4f} ({din[:, 3].mean()/2/ds[:, 1].std():.2f} sigma)')
        log(f'      clauses one by one: |d| <= 0.04 {np.mean(np.abs(ds[:, 0]) <= 0.04):.3f}, |d| >= 0.07 {np.mean(np.abs(ds[:, 0]) >= 0.07):.3f}, '
            f'interval holds 0 at 2-6 kAU {din[:, 0].mean():.3f}, at 6-20 kAU {din[:, 1].mean():.3f}; M4 inside 0.95-1.05 in both samples '
            f'{m4ok.mean():.3f} (reading 4 would block the others)')
        log(f'      information, d without any matching at 2-6 kAU: median {np.median(du[:, 0]):+.4f}, scatter {du[:, 0].std():.4f}, '
            f'|d| <= 0.04 {np.mean(np.abs(du[:, 0]) <= 0.04):.3f}, |d| >= 0.07 {np.mean(np.abs(du[:, 0]) >= 0.07):.3f}; at 6-20 kAU '
            f'{np.median(du[:, 1]):+.4f}, {du[:, 1].std():.4f}')
        if want == 1:
            log(f'      COVERAGE of the M3 interval (truth 0; 0.90 nominal): 2-6 kAU {din[:, 0].mean():.3f}, 6-20 kAU {din[:, 1].mean():.3f}')
    log('  GATE (e) RESULT: ' + ('PASS' if res['e'] else 'FAILED') + '; readings 1 to 3 withdrawn before the look; M3 is description only')
    # -------- (e')
    log('')
    log("GATE (e'): readings 1' to 3' on the shift S = d_M1 - d_un at 2-6 kAU")
    con = [X[nm][1] for X in (Dn.U, Dn.M) for nm in NAMES]
    for c in con:
        c.set_boot(bs)
    na = False
    for part in 'AB':
        t = time.time()
        x = []
        for i in range(ne):
            for nm in NAMES:
                S = D[nm]
                sim.sky(nm, [7400 + 'AB'.index(part), i], np.where(S.sb == 1, 1.10, 1.0) if (part == 'B' and nm == 'p1') else 1.0)
                if part == 'A':
                    S.shift(5*coff[nm])
            d, s = Dn.shift(1)
            I = iv(Dn.shift(1, True)[1])
            x.append([d, s, reading_shift(d, s, I), I[0], I[1], *conditions_shift(d, s, I)])
        x = np.array(x)
        if part == 'A':
            log('  part A: Newtonian skies, the offset of gate (b) times 5, thresholds common to both samples')
            y = x[x[:, 0] > 0.03]
            log(f'      skies with d_un > 0.03: {len(y)} of {ne}; all skies: d_un {spread(x[:, 0])}, S {spread(x[:, 1])}'
                + (f'; qualifying skies: median d_un {np.median(y[:, 0]):+.4f}, median S {np.median(y[:, 1]):+.4f}, median S/d_un '
                   f'{np.median(y[:, 1]/y[:, 0]):+.3f}' if len(y) else ''))
            na = len(y) < 0.25*ne
            if na:
                log('      an offset of this form does not open a gap between the samples: part A NOT APPLICABLE')
            v = '' if na else verdict("e'", np.mean(y[:, 2] == 1) >= 0.90)
        else:
            y = x
            log('  part B: no offset, p1 at 2-6 kAU x 1.10 (orbital velocity)')
            log(f'      d_un {spread(x[:, 0])}, S {spread(x[:, 1])}')
            v = verdict("e'", np.mean(y[:, 2] == 2) >= 0.90)
        if len(y):
            log(f"      reading 1' {np.mean(y[:, 2] == 1):.3f}, reading 2' {np.mean(y[:, 2] == 2):.3f}, undecided {np.mean(y[:, 2] == 3):.3f} "
                f'of {len(y)} skies; both conditions at once {np.mean((y[:, 5] == 1) & (y[:, 6] == 1)):.3f}; mean half width of the 5-95 '
                f'interval of S {np.mean(y[:, 4] - y[:, 3])/2:.4f}; wanted reading {1 if part == "A" else 2}\': '
                f'{v or "not applicable"} ({time.time() - t:.0f} s)')
    log('')
    log('GATE (f): M4 (outer against inner half of the close bin, matched) on the Newtonian skies of (b); median within 0.02 of 1')
    for nm in NAMES:
        x0, x1 = np.exp(stack(R[('null', nm, 0)], 'M4')), np.exp(stack(R[('null', nm, 1)], 'M4'))
        log(f'  {nm:>3s}: without offset {np.median(x0):.4f} {verdict("f", abs(np.median(x0) - 1) <= 0.02)}; with the offset {np.median(x1):.4f} '
            f'{verdict("f", abs(np.median(x1) - 1) <= 0.02)}; scatter {x0.std():.4f}; share of skies inside 0.95-1.05 '
            f'{np.mean((x0 >= 0.95) & (x0 <= 1.05)):.3f}')
        log(f'       share of Newtonian skies in which M4 LEAVES 0.95-1.05: {np.mean((x0 < 0.95) | (x0 > 1.05)):.3f} without offset, '
            f'{np.mean((x1 < 0.95) | (x1 > 1.05)):.3f} with it')
    k26 = kept26(Dn)
    log('')
    log('for reading 4: share of pairs at 2-6 kAU in usable cells (M1 cells, M3 cells): ' + '; '.join(
        f'{nm} {k26[nm][0]:.4f}, {k26[nm][1]:.4f}' for nm in NAMES))
    log('GATES SUMMARY: ' + '; '.join(f'{g} {"PASS" if res[g] else "FAILED"}' for g in ('a', 'b', 'c', 'd', 'e', "e'", 'f'))
        + ("; part A of e' not applicable" if na else ''))
    log(f'gates total {time.time() - t0:.0f} s')


# ------------------------------------------------------------------ selftest
def selftest(log):
    ok = True

    def chk(name, c, msg):
        nonlocal ok
        ok &= bool(c)
        log(f'  [{"PASS" if c else "FAILED"}] {name}: {msg}')
    rng = np.random.default_rng(5)
    log('unit checks')

    def brute(v, w):
        """minimizers of sum w |v - m| among the values; the middle of the minimizing set"""
        c = np.abs(v[:, None] - v[None]).T @ w
        m = v[c <= c.min()*(1 + 1e-10)]
        return 0.5*(m.min() + m.max())
    d = []
    for i in range(400):
        n = int(rng.integers(2, 60))
        v = rng.normal(size=n)
        w = rng.exponential(size=n) if i % 2 else rng.integers(0, 4, n).astype(float)
        if w.sum() == 0:
            continue
        d.append(abs(wmed(v, w) - brute(v, w)))
    chk('weighted median against brute force (400 draws, real and integer weights)', max(d) < 1e-12, f'max difference {max(d):.1e}')
    e = [wmed(v) == np.median(v) for v in (rng.normal(size=int(n)) for n in rng.integers(1, 300, 300))]
    chk('uniform weights == numpy.median', all(e), f'{sum(e)} of {len(e)} equal')
    v = np.sort(rng.normal(size=501))
    C = np.stack([np.bincount(rng.integers(0, 501, 501), minlength=501) for _ in range(300)])
    chk('integer weights == dr4_wx_read.weighted_median_rows', np.array_equal(wmed_rows(v, C), WXR.weighted_median_rows(v, C)), '300 resamples')
    q = max(np.max(np.abs(count_quantile_rows(v, C, p) - [np.percentile(np.repeat(v, c), 100*p) for c in C])) for p in QS)
    chk('percentiles with multiplicities against numpy.percentile', q < 1e-12, f'max difference {q:.1e}')
    from scipy.optimize import linprog
    n = 1500
    X = np.c_[np.ones(n), rng.normal(size=(n, 2))]
    X = np.c_[X, X[:, 1]*X[:, 2]]
    y = X @ [0.05, -0.1, 0.03, 0.02] + 0.5*rng.gumbel(size=n)
    C = np.stack([np.ones(n)] + [np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(5)])
    be = lad(X, y, C)
    dd, do = [], []
    for c, b in zip(C, be):
        r = linprog(np.r_[np.zeros(4), c, c], A_eq=np.c_[X, np.eye(n), -np.eye(n)], b_eq=y,
                    bounds=[(None, None)]*4 + [(0, None)]*(2*n), method='highs')
        dd.append(np.max(np.abs(r.x[:4] - b)))
        do.append(np.sum(c*np.abs(y - X @ b))/r.fun - 1)
    chk('median regression against linear programming (6 fits, n 1500)', max(do) < 1e-5 and max(dd) < 3e-3,
        f'largest coefficient difference {max(dd):.1e}, relative excess of the loss {max(do):.1e}')
    log('GATE (a) on simulated skies, 3 per sample (one of them with companions 0.10)')
    D = load_samples(False, log)
    Dn = Design(D, variants=False)
    sim = Simulator(D)
    for i in range(3):
        for nm in NAMES:
            sim.sky(nm, [7000, 10 + i], comp=0.10 if i == 2 else 0.0)
        chk(f'gate (a), sky {i}', gate_a(Dn, D, log), 'M1 with uniform weights == dr4_wx_read.estimate, bit for bit')
    bs = Counts(200)
    S = D['wb5']
    b0 = WXR.bootstrap(S.ref, S.rows, S.est, S.ln, S.sb, S.gb, nboot=200, seed=909)['s']['draws_c'][:, 1:]
    mine = []
    for b in (1, 2, 3):
        Dn.U['wb5'][b].set_boot(bs)
        mine.append(np.exp(Dn.U['wb5'][b].lnb({'wb5': S.ia})))
    dm = np.max(np.abs(np.array(mine).T - b0))
    chk('uniform weights, 200 resamples against dr4_wx_read.bootstrap (same seed)', dm < 1e-5, f'max difference {dm:.1e}')
    log('support of the real pairs (properties only):')
    print_support(Dn, log)
    log(f'SELFTEST {"PASS" if ok else "NOT ALL PASS"}')


# ------------------------------------------------------------------ sky
def num(x, b):
    lo, hi = iv(b)
    return f'{np.exp(x):.4f} [{np.exp(lo):.4f}, {np.exp(hi):.4f}]'


def lnum(x, b):
    lo, hi = iv(b)
    return f'{x:+.4f} [{lo:+.4f}, {hi:+.4f}]'


def alpha_of(ia):
    return ', '.join(f'{SPECS[j][1]:.1f}' for j in ia)


def gates_status(path, log):
    """the summary line of the gates record; False if absent, failed or of another program version"""
    if not os.path.exists(path):
        log(f'  gates record {os.path.basename(path)}: ABSENT, counted as not passed')
        return False
    L = open(path, encoding='ascii').read().splitlines()
    sha = [x.split()[-1] for x in L if x.startswith('program calcs/dr4_wx_match.py SHA-256')]
    summ = [x for x in L if x.startswith('GATES SUMMARY')]
    same = bool(sha) and sha[0] == sha256(os.path.abspath(__file__))
    st = dict(x.split()[:2] for x in summ[-1].split(': ', 1)[1].split('; ') if not x.startswith('part')) if summ else {}
    need = ('a', 'b', 'c', 'd', "e'", 'f')                # gate (e) belongs to the withdrawn readings
    ok = all(st.get(g) == 'PASS' for g in need)
    log(f'  gates record data/{os.path.basename(path)}: {summ[-1] if summ else "no summary line"}; made by '
        f'{"this version of the program" if same else "ANOTHER VERSION of the program (counted as not passed)"}')
    return ok and same


def sky(args, log, simulated):
    t0 = time.time()
    tag = 'SIMULATED SKY, NOT DATA' if simulated else 'REAL SKY'
    D = load_samples(not simulated, log, subs=True)
    if simulated:
        sim = Simulator(D)
        coff = common_offset(D)
        for nm in NAMES:
            sim.sky(nm, [4242], alpha=ALPHA_TRUE if nm == 'wb5' else ALPHA_P1, comp=0.10)
            S = D[nm]
            S.sky = (S.ln + coff[nm], S.gam)
        log('SIMULATED: Newton, own index per sample, companions 0.10, the offset of gate (b) with common thresholds, seed 4242')
    for nm in NAMES:
        S = D[nm]
        S.set_sky(*S.sky)
        for q, Sq in S.subs.items():
            m = S.stratum == q
            Sq.set_sky(S.sky[0][m], S.sky[1][m])
    Dn = Design(D)
    bs = Counts(args.nboot)
    ia = Dn.ia()
    log(f'{tag}: {args.nboot} resamples (index per bin held; an index refitted in every resample widened the 16-84 interval of the '
        'unmatched wb5 numbers by 1.2 to 1.3, data/dr4_wx_sky.txt); every [ , ] is [5th, 95th]')
    for nm in NAMES:
        log(f'  index per bin fitted on the angles, {nm}: {alpha_of(ia[nm])}; with companions {alpha_of(D[nm].ia_m)}; '
            + '; '.join(f'Q{q + 1} {alpha_of(Sq.ia)}' for q, Sq in D[nm].subs.items()))
    # ---- (i)
    log('')
    log(f'(i) IDENTITY [{tag}]: the unmatched number of step R (dr4_wx_read.estimate) against the recorded one, 4 decimals')
    if simulated:
        log('    (a simulated sky cannot reproduce the recorded numbers: FAIL is expected here)')
    idok = True
    for nm in NAMES:
        g = D[nm].est['s']['gamma_c'][1:]
        ok = all(f'{x:.4f}' == f'{y:.4f}' for x, y in zip(g, RECORDED[nm]))
        idok &= ok
        log(f'  {nm:>3s}: ' + ', '.join(f'{x:.4f}' for x in g) + '; recorded ' + ', '.join(f'{x:.4f}' for x in RECORDED[nm])
            + f'  {"PASS" if ok else "FAIL"}')
    aok = gate_a(Dn, D, log)
    log(f'  M1 with uniform weights == step R, bit for bit: {"PASS" if aok else "FAIL"}')
    # ---- (ii)
    log('')
    log('(ii) SUPPORT')
    for nm in NAMES:
        log(f'  edges {nm}: mass {np.round(Dn.edges[nm][0], 3)} Msun, distance {np.round(Dn.edges[nm][1], 1)} pc (terciles of the close pairs)')
    print_support(Dn, log)
    k26 = kept26(Dn)
    # ---- contrasts and labels, resamples of the unmatched close anchor
    subU, subM = {}, {}
    for nm in NAMES:
        subU[nm], subM[nm] = {}, {}
        for q, Sq in D[nm].subs.items():
            one = np.zeros(Sq.n, int)
            c, nc, _ = scheme(Sq, MAIN_AXES)
            subU[nm][q] = {b: contrast(Sq, b, one, 1) for b in (1, 2, 3)}
            subM[nm][q] = {b: contrast(Sq, b, c, nc) for b in (1, 2, 3)}

    def rows_of(nm):
        """(label, contrasts, the unmatched contrasts, index dict, companions)"""
        a, am = {nm: D[nm].ia}, {nm: D[nm].ia_m}
        yield 'M1, mass x distance (primary)', Dn.M[nm], Dn.U[nm], a, False
        for lab, V in Dn.V[nm].items():
            yield lab, V, Dn.U[nm], a, False
        for q, Sq in D[nm].subs.items():
            yield f'quality quartile {q + 1} alone', subM[nm][q], subU[nm][q], {nm: Sq.ia}, False
        yield 'reference with matched companions', Dn.M[nm], Dn.U[nm], am, True
    # ---- (iii)
    log('')
    log('(iii) THE CORRECTION ln(unmatched/matched) = offset of the reweighted close pairs minus offset of all close pairs; close pairs '
        'and the wide pairs\' covariates only; where wide pairs are dropped (share in brackets) their removal is not in it. A positive '
        'value means that matching lowers the number')
    for nm in NAMES:
        log(f'  {nm}: columns ' + ' | '.join(BINS[1:]))
        for lab, M, U, a, comp in rows_of(nm):
            cells = []
            for b in (1, 2, 3):
                M[b].set_boot(bs)
                U[b].set_boot(bs)
                if comp:
                    x, xb = M[b].D_comp(1, a)[0] - U[b].D_comp(1, a)[0], M[b].Db_comp(1, a) - U[b].Db_comp(1, a)
                else:
                    x, xb = M[b].D(1, a) - U[b].D(1, a), M[b].Db(1, a) - U[b].Db(1, a)
                cells.append(lnum(x, xb) + f' ({M[b].support()["dropA"]:.3f})')
            log(f'    {lab:>40s}: ' + ' | '.join(cells))
    # ---- (iv)
    log('')
    log('(iv) M1, THE MATCHED NUMBER (1 = Newtonian reference relative to the close pairs)')
    keep = {}
    for nm in NAMES:
        log(f'  {nm}: columns ' + ' | '.join(BINS[1:]))
        x = [(Dn.U[nm][b].ln({nm: D[nm].ia}), Dn.U[nm][b].lnb({nm: D[nm].ia})) for b in (1, 2, 3)]
        keep[nm] = x
        log(f'    {"unmatched (step R)":>40s}: ' + ' | '.join(num(*y) for y in x))
        for lab, M, U, a, comp in rows_of(nm):
            if lab.startswith('quality') or comp:
                y = [((U[b].ln_comp(a), U[b].lnb_comp(a)) if comp else (U[b].ln(a), U[b].lnb(a))) for b in (1, 2, 3)]
                log(f'    {lab + " (no matching)":>40s}: ' + ' | '.join(num(*z) for z in y))
            y = [((M[b].ln_comp(a), M[b].lnb_comp(a)) if comp else (M[b].ln(a), M[b].lnb(a))) for b in (1, 2, 3)]
            log(f'    {lab:>40s}: ' + ' | '.join(num(*z) for z in y))
    # ---- (v)
    log('')
    log('(v) M2: median over the pairs of ln v~ minus the median of the pair\'s own reference draws')
    for nm in NAMES:
        pt, bt = m2(D[nm], bs)
        log(f'  {nm}: columns ' + ' | '.join(BINS[1:]))
        log(f'    {"minus the close pairs median, no fit":>40s}: ' + ' | '.join(num(pt['nofit'][b], bt['nofit'][b]) for b in (1, 2, 3)))
        log(f'    {"minus the fit on the close pairs (M2)":>40s}: ' + ' | '.join(num(pt['fit'][b], bt['fit'][b]) for b in (1, 2, 3)))
        log(f'    raw median residual (ln): close {pt["close"]:+.4f}; wide ' + ', '.join(f'{pt["raw"][b]:+.4f}' for b in (1, 2, 3)))
        log('    coefficients (covariates centred on the close pairs): ' + '; '.join(
            f'{l} {lnum(pt["coef"][i], bt["coef"][:, i])}' for i, l in enumerate(('constant', 'ln mass', 'ln distance', 'product'))))
    # ---- (vi)
    log('')
    log('(vi) M3: both samples at the common composition; d = ln(p1) - ln(wb5), joint resamples. DESCRIPTION ONLY: '
        'readings 1 to 3 on d were withdrawn before the look (gate (e) FAILED)')
    swap, com = Dn.ia_swapped(), Dn.ia_common()
    log(f'  common index per bin (pooled fit): {alpha_of(com["p1"])}')
    for b in (1, 2, 3):
        m = Dn.M3[b]
        m.set_boot(bs)
        up, uw = keep['p1'][b - 1], keep['wb5'][b - 1]
        log(f'  {BINS[b]}: unmatched p1 {num(*up)}, wb5 {num(*uw)}, d {lnum(up[0] - uw[0], up[1] - uw[1])}')
        for lab, a in (('own index (primary)', ia), ('index exchanged', swap), ('one common index', com)):
            x, w = m.lns(a)
            X, W = m.lnsb(a)
            log(f'      {lab:>20s}: p1 {num(x, X)}, wb5 {num(w, W)}, d {lnum(x - w, X - W)}')
        for lab, a in (('exchanged', swap), ('common', com)):
            y, yb = [Dn.U[nm][b].ln({nm: a[nm]}) for nm in ('p1', 'wb5')], [Dn.U[nm][b].lnb({nm: a[nm]}) for nm in ('p1', 'wb5')]
            log(f'      unmatched d with the index {lab}: {lnum(y[0] - y[1], yb[0] - yb[1])}')
    log('')
    log('(vi, continued) THE SHIFT S = d_M1 - d_un that matching produces in the difference ln(p1) - ln(wb5); M1 cells of each sample')
    log('  S depends on the close pairs\' velocities and the wide pairs\' masses and distances only')
    sres = {}
    for b in (1, 2, 3):
        (d, s), (db, sb) = Dn.shift(b), Dn.shift(b, True)
        close = [Dn.M[nm][b].D(1, ia) - Dn.U[nm][b].D(1, ia) for nm in ('p1', 'wb5')]
        sres[b] = (d, s, iv(sb))
        log(f'  {BINS[b]:>9s}: d_un {lnum(d, db)}, d_M1 {lnum(d + s, db + sb)}, S {lnum(s, sb)}, S/d_un {s/d:+.3f}; S from the close pairs '
            f'alone {close[1] - close[0]:+.4f}' + ('' if b == 1 else '  (no reading)'))
    # ---- (vii)
    log('')
    log('(vii) M4: outer against inner half of the close bin in separation, the inner half matched in mass and distance')
    m4v = {}
    for nm in NAMES:
        c = Dn.M4[nm]
        c.set_boot(bs)
        a = {nm: D[nm].ia}
        m4v[nm] = float(np.exp(c.ln(a)))
        o = c.support()
        S = D[nm]
        log(f'  {nm}: {num(c.ln(a), c.lnb(a))}; split at {np.median(S.cov["s"][S.pos[0]]):.3f} kAU; usable cells {o["usable"]} of {o["cells"]}, '
            f'dropped {o["dropA"]:.4f} outer, {o["dropB"]:.4f} inner')
    # ---- (viii)
    log('')
    log('(viii) M5, close pairs alone: percentile of ln v~ minus the same percentile of the reference; halves at the close pairs\' medians. '
        'DESCRIPTION ONLY: reading 5 was withdrawn before the look')
    for nm in NAMES:
        O = m5(D[nm], bs)
        log(f'  {nm}: columns 25th | 50th | 75th | 90th')
        for k, (n, pt, bt) in O.items():
            log(f'    {k:>32s} n {n:5d}: ' + ' | '.join(lnum(pt[i], bt[:, i]) for i in range(4)))
        for half in ('nearer', 'farther'):
            _, a, ab = O[f'lighter, {half}']
            _, h, hb = O[f'heavier, {half}']
            df, dfb = a - h, ab - hb
            log(f'    lighter minus heavier, {half}: ' + ' | '.join(lnum(df[i], dfb[:, i]) for i in range(4))
                + f'; median minus 25th {lnum(df[1] - df[0], dfb[:, 1] - dfb[:, 0])}')
    # ---- (ix)
    log('')
    log('(ix) BOTH SAMPLES AS ONE, matched in the common cells, one common index per bin; beside 1')
    for b in (1, 2, 3):
        c = Dn.PO[b]
        c.set_boot(bs)
        o = c.support()
        log(f'  {BINS[b]:>9s}: {num(c.ln(com), c.lnb(com))}  (1); with each sample\'s own index {num(c.ln(ia), c.lnb(ia))}; '
            f'n wide {c.g[0].n}, close {c.g[1].n}, usable cells {o["usable"]}, wide dropped {o["dropA"]:.4f}')
    log('  Orientation only, not a comparison: the law\'s values of step L, 1.05, 1.10, 1.08, belong to the unmatched statistic on wb5')
    # ---- (x)
    log('')
    log(f'(x) THE READINGS [{tag}]')
    log('  Reading 4 (conditions), first:')
    c1 = gates_status(args.gates, log)
    c2 = all(min(v) >= 0.90 for v in k26.values())
    c3 = all(0.95 <= x <= 1.05 for x in m4v.values())
    log(f"    gates a, b, c, d, e', f passed: {'yes' if c1 else 'NO'}")
    log('    share of the pairs at 2-6 kAU in usable cells >= 0.90 (M1 cells, M3 cells): ' + '; '.join(
        f'{nm} {k26[nm][0]:.4f}, {k26[nm][1]:.4f}' for nm in NAMES) + f': {"yes" if c2 else "NO"}')
    log('    M4 inside 0.95 to 1.05: ' + '; '.join(f'{nm} {m4v[nm]:.4f}' for nm in NAMES) + f': {"yes" if c3 else "NO"}')
    go = c1 and c2 and c3
    log(f'    => {"the readings below are interpreted" if go else "READING 4 HOLDS: NOTHING IS INTERPRETED; the lines below are the formal outcome of the wording only"}')
    if not (idok and aok):
        log('    (and the identity lines of (i) did not all pass)')
    pre = '' if go else '[not interpreted] '
    d, s, I = sres[1]
    log(f"  {pre}Readings 1' to 3' at 2-6 kAU: d_un {d:+.4f}, S {s:+.4f} [{I[0]:+.4f}, {I[1]:+.4f}] (1': d_un > 0 and S <= {-0.5*d:+.4f}; "
        f"2': interval inside -0.03 to +0.03) => {TXT[reading_shift(d, s, I)]}")
    if all(conditions_shift(d, s, I)):
        log("    (the conditions of 1' and 2' both hold: the gap is too small to tell them apart)")
    log('  Readings 1 to 3 on d of M3 and reading 5: withdrawn before the look')
    log(f'{tag}: done in {time.time() - t0:.0f} s')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['selftest', 'gates', 'sky'])
    ap.add_argument('--synthetic', action='store_true', help='with sky: one simulated sky per sample, no measured velocity')
    ap.add_argument('--nsky', type=int, default=200)
    ap.add_argument('--nsky_e', type=int, default=None, help='skies of gate (e); default nsky')
    ap.add_argument('--nboot_e', type=int, default=1000)
    ap.add_argument('--nboot', type=int, default=2000)
    ap.add_argument('--gates', default=GATES_REC, help='gates record used by reading 4')
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    name = {'selftest': 'selftest', 'gates': 'gates', 'sky': 'skytest' if args.synthetic else 'sky'}[args.mode]
    out = args.out or os.path.join(ROOT, 'data', f'dr4_wx_match_{name}.txt')
    if name == 'sky' and os.path.exists(out):
        raise SystemExit(f'STOP: {os.path.basename(out)} exists; the read is made once')
    lines, t = [], time.time()

    def log(s):
        print(s, flush=True)
        lines.append(s)
    log(f'dr4_wx_match.py mode {args.mode}{" --synthetic" if args.synthetic else ""}; started {WXR.utcnow()} (UTC, from the clock)')
    log(f'program calcs/dr4_wx_match.py SHA-256 {sha256(os.path.abspath(__file__))}')
    for f in ('dr4_wx_read.py', 'dr4_wx_common.py', 'dr4_wx_p1pairs.py', 'dr4_wx_e3.py'):
        log(f'imported calcs/{f} SHA-256 {sha256(os.path.join(HERE, f))}'
            + (' (asserted)' if f in ('dr4_wx_read.py', 'dr4_wx_common.py') else ''))
    if args.mode == 'selftest':
        selftest(log)
    elif args.mode == 'gates':
        gates(args, log)
    else:
        sky(args, log, args.synthetic)
    log(f'finished {WXR.utcnow()}; total run time {time.time() - t:.1f} s')
    with open(out, 'w', encoding='ascii', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')
    print(f'written {os.path.basename(out)}')


if __name__ == '__main__':
    main()
