"""WX looks, step F: a two-part reference fitted on counts and speeds (DR4-OPEN-READ.md,
twenty-first dated addition and its amendment). Descriptive; no test, no letter, no archive
query.

IMPORTS calcs/dr4_wx_uneq.py (step K), dr4_wx_rad.py (J), dr4_wx_idx.py (I) and through them
the earlier programs, unchanged. The tables over the grid of the form and the refits in the
resamples run on the GPU (cupy).

Modes (repository root):
  py -X utf8 calcs/dr4_wx_form.py selftest        unit checks on simulated skies
  py -X utf8 calcs/dr4_wx_form.py gates           gates (a), (a2), (b), F4; (c) the old method; (d); (e)
  py -X utf8 calcs/dr4_wx_form.py sky --synthetic the code path of `sky` on simulated velocities
  py -X utf8 calcs/dr4_wx_form.py sky             THE REAL READ (once, after the commit; reads the gates record)
Every mode but `sky` without --synthetic removes the measured velocities at loading.
A real run leaves data/dr4_wx_form_sky_started.txt while it runs and, if it does not complete,
data/dr4_wx_form_sky_stopped_<time>.txt; either blocks a further real run unless --after-stop.

Definitions.
 Form: f(e) = (1 - w) (a + 1) e^a / E^a + w box, E = 0.995, box = uniform on 0.95 to 0.995, in the
 normalisation of dr4_wx_read.ecc_weight (relative to the bank's uniform e); a = 0.0 (0.1) 3.0,
 w = 0.00 (0.02) 0.40, one (a, w) per separation bin. a = 1.05 is a further row of the tables,
 beside the grid, used only for the restricted fit. The weights of a pair's draws add up to 1.
 dr4_wx_read.ecc_weight is wrapped at run time so that a spec ('m', code) means a form; its
 specs ('a', ...) and ('t', ...) go to the original function.
 Fit of a sample in a bin: least of T = G + Q over the six cells of the folded angle.
 G = 2 sum n_k ln(n_k / (N p_k)), n_k the counts, p_k the reference's shares: the multinomial
 likelihood of the earlier fits up to a constant, on six cells. Q = c' C^-1 c, c_k = (ln median
 v~ of the sky minus that of the reference in cell k) minus its mean over the cells. C:
 covariance of the sky's centred medians over the resamples of the pairs. The six c_k add up
 to zero, so the sixth is dropped from c and C; Q does not depend on which one is dropped.
 Both together: the sum of the two samples' T at one common form.
 Pearson's chi-square of the counts (dr4_wx_read.chi6) is printed beside G.
 Half-unit range: values of one parameter with T <= least T + 1, the other left free.
 Number, J1, tilt: as in steps J and K with the fitted form in every bin.
 Refit: in each resample counts, medians and the reference are formed again from the
 resampled pairs and the form is fitted again; C is held.
 F4: D = (star 2 minus star 1) proper motion in EDR3 minus that in DR4, along and across the
 line joining the stars, each over the root of the diagonal element of the rotated C_E - C_D
 (formal errors). Pairs with a diagonal element not positive are left out. Width = half the
 16th to 84th percentile range.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import dr4_wx_uneq as K       # noqa: E402
import dr4_wx_rad as J        # noqa: E402
import dr4_wx_idx as X        # noqa: E402
import dr4_wx_e3 as E3        # noqa: E402
import dr4_wx_match as M      # noqa: E402  (asserts the hashes of dr4_wx_read and dr4_wx_common)
import dr4_wx_read as WXR     # noqa: E402
import cupy as cp             # noqa: E402

NAMES, BINS, WIDE, OBJ, SPECS = M.NAMES, M.BINS, (1, 2, 3), J.OBJ, M.SPECS
DATA = os.path.join(ROOT, 'data')
OUT = {k: os.path.join(DATA, f'dr4_wx_form_{k}.txt') for k in ('selftest', 'gates', 'sky', 'skytest')}
MARK = os.path.join(DATA, 'dr4_wx_form_sky_started.txt')
STOPPED = 'dr4_wx_form_sky_stopped'
Stop = X.Stop
AS = np.append(WXR.ALPHAS, WXR.TAB_INDEX)  # rows 0..30: the grid; row 31: a = 1.05
WS = WXR.SHARES
NA, NW, NG = len(AS), len(WS), len(WXR.ALPHAS)
TWO = ((1.0, 0.10), (1.0, 0.10), (1.0, 0.04), (1.0, 0.00))        # truth of gate (a)
OFF = ((1.25, 0.13), (0.85, 0.05), (1.15, 0.09), (0.95, 0.03))    # truth of gate (a2)
ONE = tuple((a, 0.0) for a in X.COMMON)                            # truth of gate (b)
F2_REAL = ((0.9881, 0.9886, 0.9356), 'data/dr4_wx_idx_sky.txt')    # both as one, DR4 RV, one power law
F2_SYN = ((0.9867, 1.0045, 0.9691), 'data/dr4_wx_idx_skytest.txt')
NV, NB = X.K1 - X.K0, WXR.NB
TERMS = ('total', 'counts', 'medians')
TH = (0.0, 2.0, 4.0, 10.0, 30.0, np.inf)
SLICES = ('below 2', '2 to 4', '4 to 10', '10 to 30', 'above 30')
LAB = {'wb5': 'WB5 clean pairs', 'p1': 'the paper\'s clean pairs (DR4 radial velocities)', 'both': 'both samples together'}


# ------------------------------------------------------------------ the form in the machinery of dr4_wx_read
_ECC = WXR.ecc_weight


def form_weight(e, a, w):
    pl = _ECC(e, ('a', float(a)))
    box = ((e >= 0.95) & (e <= WXR.E_MAX))*WXR.E_MAX/(WXR.E_MAX - 0.95)
    return (1 - w)*pl + w*box


def code(a, w):
    """one integer for a (two decimals) and w (three decimals)"""
    c = int(round(100*a))*1000 + int(round(1000*w))
    assert abs(c//1000/100 - a) < 1e-9 and abs(c % 1000/1000 - w) < 1e-9
    return c


def ecc_weight(e, spec, sb=None):
    if spec[0] == 'm':
        c = int(spec[1])
        return form_weight(e, c//1000/100, c % 1000/1000)
    return _ECC(e, spec, sb)


WXR.ecc_weight = ecc_weight
_ID, ALL = {}, []                          # registered forms; every Samp in use


def spec_id(i, j):
    """position in the shared list of specs of the form (AS[i], WS[j]); w = 0 on the grid is the power law itself"""
    if j == 0 and i < NG:
        return int(i)
    if (i, j) not in _ID:
        SPECS.append(('m', code(AS[i], WS[j])))
        _ID[i, j] = len(SPECS) - 1
    return _ID[i, j]


def ids(k, form):
    """spec ids per sample and bin of a form per bin, for the functions of steps J and M"""
    v = [spec_id(*f) for f in form]
    for S in ALL:
        S.ph.specs = SPECS
    return {nm: v for nm in (NAMES if k == 'both' else (k,))}


def make(D, name):
    q = K.Part(D, name)
    ALL.extend(q.S.values())
    return q


class Sampler(WXR.TruthSampler):
    """draws the bank by the form `cur` when it is set"""
    cur = None

    def sample(self, sb, specs, m, rng):
        return super().sample(sb, specs if self.cur is None else [self.cur]*4, m, rng)


def mock(sim, S, seed, i, truth, kap=1.0):
    """one simulated sky bin by bin, own seed per bin; truth = (a, w) per bin; kap: factor on the orbital
    speeds of the wide bins, applied by dr4_wx_read.observe before noise, geometry and the cut"""
    ln, gam = np.empty(S.n), np.empty(S.n)
    for s in range(4):
        sim.samp.cur = ('m', code(*truth[s]))
        st = dict(WXR.STD_TRUTH, kappa=kap if s else 1.0)
        q = dict(WXR.qsub(sim.Q[S.name], S.pos[s]), n=len(S.pos[s]))
        v, g, _ = WXR.sim_sky(q, sim.B, sim.samp, st, np.random.default_rng([seed, i, NAMES.index(S.name), s]))
        ln[S.pos[s]], gam[S.pos[s]] = np.log(v), g
    sim.samp.cur = None
    S.set_sky(ln, gam)


# ------------------------------------------------------------------ GPU helpers
def median_h(h, lo, dl):
    """dr4_wx_read.hist_quantile at 0.5 on the GPU, last axis"""
    c = cp.cumsum(h, -1, dtype=cp.float64)
    t = c[..., -1:]*0.5
    j = cp.minimum(cp.sum(c < t, -1, keepdims=True), h.shape[-1] - 1)
    prev = cp.where(j > 0, cp.take_along_axis(c, cp.maximum(j - 1, 0), -1), 0.0)
    hj = cp.take_along_axis(h, j, -1).astype(cp.float64)
    frac = cp.where(hj > 0, (t - prev)/cp.maximum(hj, 1e-300), 0.5)
    return (lo + (j + frac)*dl)[..., 0]


def median_counts(v, C):
    """median of the sorted values v for each row of multiplicities C (mean of the two middle ones)"""
    cs = cp.cumsum(C, 1, dtype=cp.int32)
    T = cs[:, -1:]
    m = len(v) - 1
    i1, i2 = (cp.minimum(cp.sum(cs < r, 1), m) for r in ((T + 1)//2, T//2 + 1))
    return cp.where(T[:, 0] > 0, 0.5*(v[i1] + v[i2]), cp.nan)


class Draws:
    """the reference draws of one sample in one separation bin, on the GPU"""
    def __init__(self, S, s):
        rr = S.rows[S.pos[s]]
        r = S.ref
        self.n, self.K = len(rr), r.K
        self.e = cp.asarray(r.e[rr])
        self.base = cp.asarray(r.ws[rr]*r.p0[rr])
        self.V = self.base*((self.e >= 0.95) & (self.e <= WXR.E_MAX))*WXR.E_MAX/(WXR.E_MAX - 0.95)
        self.VB = self.V.sum(1)
        self.c = cp.asarray(r.c0[rr].astype(np.int64)//3)
        self.vf = cp.asarray(WXR.fine_bin(r.l0[rr]))
        self.vc = cp.asarray(np.clip(((r.l0[rr] - WXR.LOC)/WXR.DLC).astype(np.int64), X.K0, X.K1 - 1) - X.K0)
        self.key = ((cp.arange(self.n)[:, None]*6 + self.c)*NV + self.vc).ravel()

    def row(self, i):
        a = float(AS[i])
        self.U = self.base*(a + 1)*self.e**a/WXR.E_MAX**a
        self.UA = self.U.sum(1)

    def weights(self, j):
        w = float(WS[j])
        d = (1 - w)*self.UA + w*self.VB
        return ((1 - w)*self.U + w*self.V)*cp.where(d > 0, 1/cp.where(d > 0, d, 1.0), 0.0)[:, None]


# ------------------------------------------------------------------ the fit
class Forms:
    """tables over the grid of the form for a dr4_wx_uneq.Part, the fits, the numbers"""
    def __init__(self, part, wide=WIDE):
        self.q, self.wide = part, tuple(wide)
        S = part.S
        self.D = {(nm, s): Draws(S[nm], s) for nm in NAMES for s in range(4)}
        self.lp = {k: np.empty((NA, NW, 6)) for k in self.D}                       # ln shares of the cells
        self.m6 = {(k, s): np.empty((NA, NW, 6)) for k in OBJ for s in range(4)}   # medians of the cells
        self.mt = {(k, b, i): np.empty((NA, NW)) for k in OBJ for b in WIDE for i in (0, 1)}   # median of a contrast's group
        self.po = {b: part.con['both'][b] for b in WIDE}
        self.nc = self.po[1].nc
        for s in range(4):
            g, bs = (0, (s,)) if s else (1, WIDE)
            G = self.po[bs[0]].g[g]
            cell = {}
            for x, nm in enumerate(NAMES):
                cell[nm] = cp.asarray(G.cell[G.ends[x]:G.ends[x + 1]])[:, None]
                assert G.parts[x][0] is S[nm] and len(cell[nm]) == self.D[nm, s].n
            f = {b: cp.asarray(self.cell_weight(b, g)) for b in bs}
            for i in range(NA):
                for nm in NAMES:
                    self.D[nm, s].row(i)
                for j in range(NW):
                    h = {}
                    for nm in NAMES:
                        d = self.D[nm, s]
                        k = (cell[nm]*6 + d.c)*NB + d.vf
                        h[nm] = cp.bincount(k.ravel(), d.weights(j).ravel(), self.nc*6*NB).reshape(self.nc, 6, NB)
                        p = h[nm].sum((0, 2))
                        self.lp[nm, s][i, j] = cp.asnumpy(cp.log(cp.maximum(p/p.sum(), 1e-300)))
                        t = float(median_h(h[nm].sum((0, 1)), WXR.LO, WXR.DL))
                        for b in bs:
                            self.mt[nm, b, g][i, j] = t
                    h['both'] = h['wb5'] + h['p1']
                    for o in OBJ:
                        self.m6[o, s][i, j] = cp.asnumpy(median_h(h[o].sum(0), WXR.LO, WXR.DL))
                    hc = h['both'].sum(1)
                    for b, w in f.items():
                        self.mt['both', b, g][i, j] = float(median_h(w @ hc, WXR.LO, WXR.DL))

    def cell_weight(self, b, i):
        """pair weight per mass-distance cell of group i of the matched contrast"""
        c = self.po[b]
        out = np.zeros(self.nc)
        out[c.g[i].cell] = c.w1[i][0]
        return out

    # ---- the sky's side
    def sky(self, C):
        """counts, medians, covariance and resampled medians of the sky now set; C: multiplicities per sample (GPU)"""
        self.n6, self.d6, self.Ci, self.bn, self.bd = {}, {}, {}, {}, {}
        for nm in NAMES:
            S = self.q.S[nm]
            c6 = J.cell6(S)
            for s in range(4):
                p = S.pos[s]
                o = np.lexsort((S.ln[p], c6[p]))
                n = np.bincount(c6[p], minlength=6)
                e = np.concatenate([[0], np.cumsum(n)])
                v = S.ln[p][o]
                self.n6[nm, s] = n.astype(float)
                self.d6[nm, s] = np.array([np.median(v[e[k]:e[k + 1]]) if n[k] else np.nan for k in range(6)])
                W, vg = C[nm][:, cp.asarray(p[o])], cp.asarray(v)
                bd, bn = cp.full((len(W), 6), cp.nan), cp.zeros((len(W), 6))
                for k in range(6):
                    if n[k]:
                        w = W[:, e[k]:e[k + 1]]
                        bd[:, k] = median_counts(vg[e[k]:e[k + 1]], w)
                        bn[:, k] = w.sum(1)
                self.bd[nm, s], self.bn[nm, s] = bd, bn
                x = cp.asnumpy(bd)
                x = x[np.isfinite(x).all(1)]
                x = x - x.mean(1, keepdims=True)
                self.Ci[nm, s] = np.linalg.inv(np.cov(x[:, :5].T)) if len(x) > 20 and n.min() > 0 else np.full((5, 5), np.nan)

    def terms(self, nm, s):
        """(G, Q) over the grid"""
        d = self.d6[nm, s] - self.m6[nm, s]
        c = (d - d.mean(-1, keepdims=True))[..., :5]
        n = self.n6[nm, s]
        g0 = float(np.sum(n[n > 0]*np.log(n[n > 0]/n.sum())))
        return 2*(g0 - self.lp[nm, s] @ n), np.einsum('...i,ij,...j->...', c, self.Ci[nm, s], c)

    def fit(self, k, s):
        """the free fit and the two restricted ones for a sample or both together"""
        ns = NAMES if k == 'both' else (k,)
        T = {nm: self.terms(nm, s) for nm in ns}
        L = sum(a + b for a, b in T.values())
        out = {}
        for name, rows, cols in (('free', slice(0, NG), slice(None)), ('w = 0', slice(0, NG), slice(0, 1)), ('a = 1.05', slice(NG, NA), slice(None))):
            l = L[rows, cols]
            if not np.isfinite(l).all():
                raise Stop(f'the fit of {k} in {BINS[s]} is not finite (an empty cell of angle)')
            i, j = np.unravel_index(int(np.argmin(l)), l.shape)
            ok = l <= l.min() + 1
            ra, rw = AS[rows][ok.any(1)], WS[cols][ok.any(0)]
            i, j = int(i + rows.start), int(j)
            out[name] = dict(i=i, j=j, a=AS[i], w=WS[j], ra=(ra.min(), ra.max()), rw=(rw.min(), rw.max()), chi=sum(self.chi6(nm, s, i, j) for nm in ns),
                             counts=float(sum(T[nm][0][i, j] for nm in ns)), medians=float(sum(T[nm][1][i, j] for nm in ns)), total=float(l.min()))
        return out

    def chi6(self, nm, s, i, j):
        n = self.n6[nm, s]
        e = np.exp(self.lp[nm, s][i, j])*n.sum()
        return float(np.sum((n - e)**2/e))

    def number(self, k, b, form):
        """the number at the form (i, j) of every bin, reference medians from the tables"""
        c = self.q.con[k][b]
        m = []
        for g, s in ((0, b), (1, 0)):
            v, o = c._sorted(g)
            m.append(float(M.wmed_rows(v, c.w1[g][:, o])[0]) - self.mt[k, b, g][form[s]])
        return np.exp(m[0] - m[1])

    def cells(self, k, s):
        """the sky's ln median v~ per cell; both: the samples together, not matched"""
        G = self.q.tilt[k][s].G
        c, v = J.angles_of(G), G.vals()
        return np.array([np.median(v[c == x]) if np.any(c == x) else np.nan for x in range(6)])

    def tilt(self, k, s, f):
        """sky minus reference per cell at the form f"""
        return self.cells(k, s) - self.m6[k, s][f]

    # ---- resamples
    def boot(self, C, nb):
        """the reference of every resample at every form: ln shares and medians of the cells, medians of the contrasts' groups.
        Needs set_boot() on the contrasts of the bins in self.wide"""
        self.blp = {k: cp.empty((NA, NW, nb, 6), cp.float32) for k in self.D}
        self.bm6 = {(k, s): cp.empty((NA, NW, nb, 6), cp.float32) for k in OBJ for s in range(4)}
        self.bmt = {}
        lo = WXR.LOC + X.K0*WXR.DLC
        for s in range(4):
            cw = {}
            for nm in NAMES:                                                       # row 0: unit multiplicities
                w = C[nm][:, cp.asarray(self.q.S[nm].pos[s])].astype(cp.float32)
                cw[nm] = cp.concatenate([cp.ones((1, w.shape[1]), cp.float32), w])
            tg, g = {}, 0 if s else 1
            for b in ((s,) if s in self.wide else () if s else self.wide):
                c = self.po[b]
                W = np.concatenate([np.asarray(c.w1[g], np.float32), c.wb[g]])
                tg[b] = {nm: cp.asarray(W[:, c.g[g].ends[x]:c.g[g].ends[x + 1]]) for x, nm in enumerate(NAMES)}
            for b in tg:
                for o in OBJ:
                    self.bmt[o, b, g] = cp.empty((NA, NW, nb), cp.float32)
            for i in range(NA):
                for nm in NAMES:
                    self.D[nm, s].row(i)
                for j in range(NW):
                    hs, tot = 0.0, {b: 0.0 for b in tg}
                    for nm in NAMES:
                        d = self.D[nm, s]
                        H = cp.bincount(d.key, d.weights(j).ravel(), d.n*6*NV).astype(cp.float32).reshape(d.n, 6*NV)
                        h = (cw[nm] @ H).reshape(-1, 6, NV)
                        hs = hs + h
                        p = h.sum(2)
                        self.blp[nm, s][i, j] = cp.log(cp.maximum(p/p.sum(1, keepdims=True), 1e-30))[1:]
                        q = median_h(h, lo, WXR.DLC)
                        self.bm6[nm, s][i, j] = cp.asarray(self.m6[nm, s][i, j]) + q[1:] - q[:1]
                        if tg:
                            q = median_h(h.sum(1), lo, WXR.DLC)
                            Ht = H.reshape(d.n, 6, NV).sum(1)
                            for b in tg:
                                self.bmt[nm, b, g][i, j] = self.mt[nm, b, g][i, j] + q[1:] - q[0]
                                tot[b] = tot[b] + tg[b][nm] @ Ht
                    q = median_h(hs, lo, WXR.DLC)
                    self.bm6['both', s][i, j] = cp.asarray(self.m6['both', s][i, j]) + q[1:] - q[:1]
                    for b in tg:
                        q = median_h(tot[b], lo, WXR.DLC)
                        self.bmt['both', b, g][i, j] = self.mt['both', b, g][i, j] + q[1:] - q[0]

    def refit(self, k, s):
        """(i, j) of the free fit in every resample"""
        L = 0.0
        for nm in NAMES if k == 'both' else (k,):
            d = self.bd[nm, s] - self.bm6[nm, s][:NG]
            c = (d - d.mean(-1, keepdims=True))[..., :5]
            L = L - 2*cp.sum(self.blp[nm, s][:NG]*self.bn[nm, s], -1) + cp.sum((c @ cp.asarray(self.Ci[nm, s]))*c, -1)
        L = cp.where(cp.isfinite(L), L, cp.inf).reshape(NG*NW, -1)
        return np.stack(np.divmod(cp.asnumpy(cp.argmin(L, 0)), NW), 1)

    def number_boot(self, k, b, F):
        """resamples of the number; F: (nb, 4, 2) forms per resample"""
        c = self.q.con[k][b]
        r = cp.arange(len(F))
        m = []
        for g, s in ((0, b), (1, 0)):
            v, o = c._sorted(g)
            m.append(M.wmed_rows(v, c.wb[g][:, o]) - cp.asnumpy(self.bmt[k, b, g][cp.asarray(F[:, s, 0]), cp.asarray(F[:, s, 1]), r]))
        return np.exp(m[0] - m[1])

    def tilt_boot(self, k, s, C, F):
        """resamples of sky minus reference per cell"""
        G = self.q.tilt[k][s].G
        c, v = J.angles_of(G), G.vals()
        W = cp.concatenate([C[S.name][:, cp.asarray(S.pos[s])] for S, _, _ in G.parts], 1)
        x = cp.full((len(W), 6), cp.nan)
        for y in range(6):
            o = np.nonzero(c == y)[0]
            if len(o):
                o = o[np.argsort(v[o], kind='stable')]
                x[:, y] = median_counts(cp.asarray(v[o]), W[:, cp.asarray(o)])
        return cp.asnumpy(x - self.bm6[k, s][cp.asarray(F[:, s, 0]), cp.asarray(F[:, s, 1]), cp.arange(len(F))])


def gpu_counts(bs, part):
    return {nm: cp.asarray(bs.of(S)) for nm, S in part.S.items()}


def ftxt(form):
    return ' | '.join(f'{AS[i]:.2f}'.rstrip('0').ljust(3, '0') + f', {WS[j]:.2f}' for i, j in form)


# ------------------------------------------------------------------ F4: the direction of the errors
class Errors:
    """all pairs of one sample: formal errors of D along and across, slices"""
    def __init__(self, nm, keep):
        k5, kE5 = WXR.read_factors(M.KFILE)
        P, _, _ = E3.load(nm, keep_velocities=keep)
        if not keep:
            assert not any(k in P for k in WXR.VEL_KEYS + E3.P1_VEL_KEYS)
        self.nm, self.P = nm, (X.with_rv4(P) if nm == 'p1' else P)
        self.n = len(P['pair'])
        self.k, self.kE = (WXR.k_from_theta(P['theta_arcsec'], x) for x in (k5, kE5))
        V = WXR.rot_to_sep(WXR.pm_cov(P, 'e') - WXR.pm_cov(P, 'd'), P['pa_deg'])
        v = np.stack([V[:, 0, 0], V[:, 1, 1]], 1)
        self.good = (v > 0).all(1) & np.isfinite(v).all(1)
        self.err = np.sqrt(np.where(v > 0, v, np.nan))
        self.sl = np.searchsorted(np.array(TH[1:-1]), P['theta_arcsec'], side='right')
        self.clean = WXR.main_mask(P)

    def measured(self):
        """D of the real releases in formal errors (along, across); called by the real sky only"""
        P = self.P
        r = {x: np.stack([np.asarray(P[f'pm{a}2_{x}'], float) - np.asarray(P[f'pm{a}1_{x}'], float) for a in ('ra', 'dec')], 1) for x in 'ed'}
        return WXR.rot_to_sep(r['e'] - r['d'], P['pa_deg'])/self.err

    def prepare(self):
        self.Q = WXR.prep(self.P, self.k, self.kE)
        self.f = WXR.K474/np.asarray(self.P['plx'])/np.asarray(self.P['vc_kms'])       # mas/yr -> scaled units

    def simulated(self, B, samp, rng, m=4):
        """D of simulated releases (dr4_wx_e3.observe_both), one draw per pair that passes the catalogue's cut"""
        out, todo = np.empty((self.n, 2)), np.arange(self.n)
        specs = [('a', a) for a in X.COMMON]
        for _ in range(60):
            q = WXR.qsub(self.Q, todo)
            uO, uOE, uE = E3.observe_both(q, B, samp.sample(q['sb'], specs, m, rng), rng)
            ok = WXR.passes(q, uE)
            j, r = np.argmax(ok, 1), np.arange(len(todo))
            out[todo] = uOE[r, j] - uO[r, j]
            todo = todo[~ok.any(1)]
            if len(todo) == 0:
                break
        return out/self.f[:, None]/self.err

    def widths(self, z, m):
        p = np.percentile(z[m], [16, 84], axis=0)
        return 0.5*(p[1] - p[0])

    def groups(self):
        """(name, slice, mask) of all pairs and of the clean ones"""
        for g, c in (('all', np.ones(self.n, bool)), ('clean', self.clean)):
            for s in range(5):
                yield g, s, c & (self.sl == s) & self.good, int(np.sum(c & (self.sl == s) & ~self.good))


def ratio_boot(z, nb, seed, chunk=100):
    """resamples of width along / width across; the pairs are drawn, both components together"""
    rng = np.random.default_rng(seed)
    out = []
    for a in range(0, nb, chunk):
        i = rng.integers(0, len(z), (min(chunk, nb - a), len(z)))
        w = [np.diff(np.percentile(z[i, c], [16, 84], axis=1), axis=0)[0] for c in (0, 1)]
        out.append(w[0]/w[1])
    return np.concatenate(out)


# ------------------------------------------------------------------ selftest
def selftest(args, log):
    res = []

    def ck(ok, txt):
        res.append(bool(ok))
        log(f'  [{"PASS" if ok else "FAIL"}] {txt}')
    log('(i) the form against dr4_wx_read.ecc_weight')
    e = np.random.default_rng(3).uniform(0, WXR.E_MAX, 200000)
    ck(max(np.max(np.abs(form_weight(e, a, 0.0) - _ECC(e, ('a', a)))) for a in (0.0, 0.7, 1.6, 3.0)) < 1e-12, 'w = 0 is the spec (a) at a = 0.0, 0.7, 1.6, 3.0')
    ck(max(np.max(np.abs(form_weight(e, 1.05, w) - _ECC(e, ('t', w)))) for w in (0.0, 0.1, 0.4)) < 1e-12, 'a = 1.05 is the spec (t) at w = 0.0, 0.1, 0.4')
    ck(np.array_equal(ecc_weight(e, ('m', code(0.85, 0.05))), form_weight(e, 0.85, 0.05)), 'the coded spec carries a = 0.85, w = 0.05')
    D = M.load_samples(False, log)
    q = make(D, 'all')
    sim = M.Simulator(D)
    sim.samp = Sampler(sim.B, 1.6)
    for nm in NAMES:
        mock(sim, D[nm], 8300, 0, TWO)
    q.set()
    t = time.time()
    F = Forms(q)
    log(f'  (tables of the grid: {time.time() - t:.1f} s)')
    nb = 200
    bs = M.Counts(nb)
    for k in OBJ:
        for b in WIDE:
            q.con[k][b].set_boot(bs)
    C = gpu_counts(bs, q)
    F.sky(C)
    log('(ii) GPU tables against the CPU functions of steps M and J')
    for form in ([(16, 0)]*4, [(10, 5), (12, 3), (8, 11), (0, 20)], [(31, 4)]*4):
        for k in OBJ:
            ia = ids(k, form)
            a = np.array([F.number(k, b, form) for b in WIDE]) - X.numbers_at(q.con[k], ia)
            d = [np.nanmax(np.abs(F.tilt(k, s, form[s]) - q.tilt[k][s].d(ia))) for s in range(4)]
            ck(np.max(np.abs(a)) < 1e-9 and max(d) < 1e-9, f'{k}, a, w = {ftxt(form)}: number and tilt, largest difference {np.max(np.abs(a)):.1e}, {max(d):.1e}')
    ck(all(np.max(np.abs(np.exp(F.lp[nm, s][:NG, 0]) - X.fold(WXR.norm(D[nm].T.ang[0, :NG, s]), 6))) < 1e-9 for nm in NAMES for s in range(4)),
       'shares of the cells at w = 0 == dr4_wx_read.Tables')
    log('(iii) the fit')
    fr = F.fit('both', 1)
    L = sum(sum(F.terms(nm, 1)) for nm in NAMES)
    ck(abs(fr['free']['total'] - L[:NG].min()) < 1e-9 and abs(fr['free']['total'] - fr['free']['counts'] - fr['free']['medians']) < 1e-9
       and fr['free']['total'] <= fr['w = 0']['total'], 'the free fit is the least total of the grid and the sum of its two terms')
    n = F.n6['wb5', 1]
    lp = F.lp['wb5', 1]
    ck(np.max(np.abs((F.terms('wb5', 1)[0] - F.terms('wb5', 1)[0][0, 0]) + 2*((lp @ n) - (lp @ n)[0, 0]))) < 1e-6, 'G == -2 ln likelihood of the counts up to a constant')
    S, s = D['wb5'], 1
    x = cp.asnumpy(F.bd['wb5', s])
    P = np.linalg.pinv(np.cov((x - x.mean(1, keepdims=True)).T), rcond=1e-10)
    c = F.d6['wb5', s] - F.m6['wb5', s][12, 3]
    c = c - c.mean()
    ck(abs(c @ P @ c - F.terms('wb5', s)[1][12, 3]) < 1e-6, f'Q with the sixth cell dropped == Q with the pseudo-inverse of all six ({c @ P @ c:.6f})')
    p = S.pos[s]
    c6 = J.cell6(S)[p]
    cpu = np.array([[M.wmed(S.ln[p][c6 == k], bs.of(S)[r][p][c6 == k]) for k in range(6)] for r in range(5)])
    ck(np.max(np.abs(cpu - x[:5])) < 1e-12, 'medians of the resampled cells: GPU == CPU')
    log('(iv) resamples')
    t = time.time()
    F.boot(C, nb)
    cp.cuda.Stream.null.synchronize()
    log(f'  (reference of {nb} resamples at every form: {time.time() - t:.1f} s)')
    form = [(10, 5), (12, 3), (8, 11), (0, 20)]
    held = np.broadcast_to(np.array(form), (nb, 4, 2))
    for k in OBJ:
        ia = ids(k, form)
        a = max(np.max(np.abs(np.log(F.number_boot(k, b, held)) - q.con[k][b].lnb(ia))) for b in WIDE)
        b_ = max(np.nanmax(np.abs(F.tilt_boot(k, s, C, held) - q.tilt[k][s].db(ia, bs, {}))) for s in (0, 1, 2))
        ck(a < 1e-4 and b_ < 1e-4, f'{k}: resamples with the form held == Contrast.lnb and dr4_wx_rad.Tilt.db ({a:.1e}, {b_:.1e})')
    i, j = F.refit('wb5', 1)[0]
    loc = np.repeat(np.arange(S.n), bs.of(S)[0])
    rr = S.rows[loc[S.sb[loc] == 1]]
    w, _ = S.ref.weights(('m', code(AS[i], WS[j])), 0, rr)
    cc = S.ref.c0[rr]//3
    p = np.bincount(cc.ravel(), w.ravel(), 6)
    ck(np.max(np.abs(p/p.sum() - np.exp(cp.asnumpy(F.blp['wb5', 1][i, j, 0])))) < 1e-5, 'shares of the cells in resample 0 at its fitted form == direct count')
    m = [M.wmed(S.ref.l0[rr][cc == k].astype(float), w[cc == k]) for k in range(6)]
    dv = np.max(np.abs(np.array(m) - cp.asnumpy(F.bm6['wb5', 1][i, j, 0])))
    ck(dv < 0.004, f'medians of the cells in resample 0 at its fitted form: direct count within 0.004 ({dv:.4f})')
    log('(v) the drawing of a two-part sky')
    sh = []
    for w in (0.10, 0.0):
        sim.samp.cur = ('m', code(1.0, w))
        sh.append(np.mean(sim.B['e'][sim.samp.sample(np.zeros(200000, int), None, 1, np.random.default_rng(1))[:, 0]] >= 0.95))
    sim.samp.cur = None
    ck(sh[0] > sh[1] + 0.05, f'share of orbits drawn at e >= 0.95 (separation law included): {sh[0]:.3f} at w = 0.10, {sh[1]:.3f} at 0')
    log('(vi) F4')
    E = Errors('p1', False)
    E.prepare()
    z = E.simulated(sim.B, sim.samp, np.random.default_rng(4))
    f = {}
    # rows of U: the east and north unit vectors in the (along, across) frame; the inverse rotation is their dot product with D
    U = [WXR.rot_to_sep(np.tile(u, (E.n, 1)), E.P['pa_deg']) for u in np.eye(2)]
    for a, u in zip(('ra', 'dec'), U):
        v = np.sum(u*z*E.err, 1)
        f[f'pm{a}2_e'], f[f'pm{a}1_e'], f[f'pm{a}2_d'], f[f'pm{a}1_d'] = v + 3.0, np.full(E.n, 1.0), np.full(E.n, 2.0), np.zeros(E.n)
    E.P = dict(E.P, **f)
    ck(np.nanmax(np.abs(E.measured() - z)) < 1e-6, 'measured() on proper motions made from a simulated D returns that D (rotation, sign EDR3 minus DR4, star 2 minus star 1)')
    g = np.random.default_rng(6).normal(size=(4000, 2))*[1.3, 1.0]
    r = ratio_boot(g, 400, 1)
    ck(np.percentile(r, 5) < 1.3 < np.percentile(r, 95), f'widths 1.3 and 1.0: ratio range {J.pct(r)}')
    log(f'SELFTEST: {sum(res)} of {len(res)} PASS')


# ------------------------------------------------------------------ gates
def gates(args, log):
    t0 = time.time()
    Dcat = M.load_samples(False, log)
    D = {'wb5': Dcat['wb5'], 'p1': X.P1(False, log, names=('main',), cat=False).S['rv4']['main']}
    q = make(D, 'all')
    sim = M.Simulator(D)
    sim.samp = Sampler(sim.B, 1.6)
    F = Forms(q)
    C = gpu_counts(M.Counts(args.nboot), q)
    ns = args.nsky
    log(f'setup {time.time() - t0:.1f} s; {ns} skies per truth in every gate; covariance of the cells from {args.nboot} resamples of every sky (the same '
        'multiplicities); the paper\'s pairs with DR4 radial velocities; bins ' + ' | '.join(BINS))
    R = {}
    TR = (('a', TWO, 1.0), ('a x1.05', TWO, X.KAPPA), ('a2', OFF, 1.0), ('b', ONE, 1.0))
    for tag, truth, kap in TR:
        t = time.time()
        for i in range(ns):
            for nm in NAMES:
                mock(sim, D[nm], 9900, i, truth, kap)
            q.set()
            F.sky(C)
            for k in OBJ:
                fit = [F.fit(k, s) for s in range(4)]
                fr = [f['free'] for f in fit]
                form = [(f['i'], f['j']) for f in fr]
                for key, v in (('aw', [[f['a'], f['w']] for f in fr]), ('fit', [[f[x] for x in TERMS] for f in fr]),
                               ('fit0', [[f['w = 0'][x] for x in TERMS] for f in fit]), ('num', [F.number(k, b, form) for b in WIDE]),
                               ('slope', [J.slope(F.tilt(k, s, form[s])) for s in range(4)]), ('old', X.numbers_at(q.con[k], q.ia[k])),
                               ('oldia', [j/10 for j in next(iter(q.ia[k].values()))]), ('oldslope', [J.slope(x.d(q.ia[k])) for x in q.tilt[k]])):
                    R.setdefault((tag, k, key), []).append(v)
        log(f'  (skies "{tag}": {time.time() - t:.0f} s)')
    R = {k: np.array(v) for k, v in R.items()}
    okfit, oknum = {b: True for b in range(3)}, {b: True for b in WIDE}

    def ms(v, f='.4f'):
        return ' | '.join(f'{m:{f}} ({s:.4f})' for m, s in zip(v.mean(0), v.std(0, ddof=1)))
    log('')
    log(f'THE FITS, {ns} skies per truth: mean a (s.e.; scatter), mean w (s.e.; scatter), correlation of a and w, share of fits at an edge of the grid (a = 0.0 or '
        '3.0, w = 0.00 or 0.40; of these at w = 0.00). GATE (a): both together, three closer bins: mean a within 0.1, mean w within 0.03 of the truth')
    for tag, truth, kap in TR:
        log(f'  skies "{tag}", truth a, w = ' + ' | '.join(f'{a:.2f}, {w:.2f}' for a, w in truth))
        for k in OBJ:
            v = R[tag, k, 'aw']
            for s in range(4):
                a, w = v[:, s].T
                m, sd = v[:, s].mean(0), v[:, s].std(0, ddof=1)
                edge = (a < 0.05) | (a > 2.95) | (w < 0.01) | (w > 0.39)
                r = np.corrcoef(a, w)[0, 1] if sd.min() > 0 else np.nan
                txt = ''
                if tag == 'a' and k == 'both' and s < 3:
                    g = abs(m[0] - truth[s][0]) <= 0.1 and abs(m[1] - truth[s][1]) <= 0.03
                    okfit[s] &= bool(g)
                    txt = '  PASS' if g else '  FAILED'
                log(f'    {k:>4s} {BINS[s]:>9s}: a {m[0]:.3f} ({sd[0]/np.sqrt(ns):.3f}; {sd[0]:.3f}), w {m[1]:.4f} ({sd[1]/np.sqrt(ns):.4f}; {sd[1]:.4f}), '
                    f'correlation {r:+.2f}, at an edge {edge.mean():.3f} (w = 0: {np.mean(w < 0.01):.3f}){txt}')
    log('')
    log(f'GATES ON THE NUMBER with the fitted form, {ns} skies each, mean (s.e.); (a) and (a2) two-part skies, (b) power-law skies {X.COMMON}: within 0.01 of 1; (a x1.05) '
        f'orbital speeds of the wide pairs x {X.KAPPA} before noise, geometry and cut: within 0.01 of {X.KAPPA}; columns ' + ' | '.join(BINS[1:]))
    for tag, truth, kap in TR:
        for k in OBJ:
            v = R[tag, k, 'num']
            g = np.abs(v.mean(0) - kap) <= 0.01
            for b in WIDE:
                oknum[b] &= bool(g[b - 1])
            log(f'  ({tag}) {k:>4s}: ' + ' | '.join(f'{m:.4f} ({e:.4f}) {"PASS" if x else "FAILED"}' for m, e, x in zip(v.mean(0), v.std(0, ddof=1)/np.sqrt(ns), g)))
    log('')
    log('(c) TWO-PART SKIES READ THE OLD WAY, one power law fitted on the counts; mean (scatter per sky); no pass mark')
    for tag in ('a', 'a2', 'b'):
        for k in OBJ:
            log(f'  (c) skies "{tag}", {k:>4s}: fitted index ' + ms(R[tag, k, 'oldia'], '.3f'))
            log('        number ' + ms(R[tag, k, 'old']) + '; minus the number with the two-part form ' + ms(R[tag, k, 'old'] - R[tag, k, 'num'], '+.4f'))
            log(f'        slope of the tilt ({" | ".join(BINS)}) ' + ms(R[tag, k, 'oldslope'], '+.4f'))
    log('')
    log('(d) THE NUMBER WITH THE FITTED FORM, mean (scatter per sky), and the slope of the tilt left')
    for tag, _, _ in TR:
        for k in OBJ:
            log(f'  (d) skies "{tag}", {k:>4s}: {ms(R[tag, k, "num"])}; slope left {ms(R[tag, k, "slope"], "+.4f")}')
    log('')
    log('(e) THE LEAST CHI-SQUARE AND ITS TWO TERMS, skies of (a): median, 95th percentile of the total, of the counts\' term G, of the medians\' term Q')
    for k in OBJ:
        for name, key in (('two-part', 'fit'), ('w = 0', 'fit0')):
            v = R['a', k, key]
            log(f'  (e) {k:>4s}, {name:>8s}: ' + ' | '.join(', '.join(f'{np.median(v[:, s, x]):.1f}, {np.percentile(v[:, s, x], 95):.1f}' for x in range(3)) for s in range(4)))
        v = R['a', k, 'fit']
        q95 = np.percentile(v, 95, axis=0)
        log(f'       share of these skies with all three below their 95th percentile: ' + ', '.join(f'{np.mean((v[:, s] < q95[s]).all(1)):.3f}' for s in range(4))
            + '; of the skies of (b): ' + ', '.join(f'{np.mean((R["b", k, "fit"][:, s] < q95[s]).all(1)):.3f}' for s in range(4))
            + '; of the skies of (a), fitted with w = 0: ' + ', '.join(f'{np.mean((R["a", k, "fit0"][:, s] < q95[s]).all(1)):.3f}' for s in range(4)))
    # ---- F4
    log('')
    t = time.time()
    log(f'GATE F4: {ns} simulated pairs of releases; ratio of the robust widths of D along and across the line joining the stars, in formal errors; mean (s.e.; scatter); '
        'pass, all pairs: mean within 0.02 of 1; the clean samples are information')
    ok4 = {}
    for x, nm in enumerate(NAMES):
        E = Errors(nm, False)
        E.prepare()
        G = [(g, s, m, bad) for g, s, m, bad in E.groups() if m.sum() >= 20]
        V = []
        for i in range(ns):
            z = E.simulated(sim.B, sim.samp, np.random.default_rng([9950, i, x]))
            w = np.array([E.widths(z, m) for _, _, m, _ in G])
            V.append(np.concatenate([w, (w[:, 0]/w[:, 1])[:, None]], 1))
        V = np.array(V)
        for y, (g, s, m, bad) in enumerate(G):
            r = V[:, y, 2]
            good = abs(r.mean() - 1) <= 0.02
            if g == 'all':
                ok4[nm, s] = good
            log(f'  {nm:>4s}, {g:>5s} pairs, {SLICES[s]:>8s} arcsec: n {int(m.sum()):5d} ({bad} without a positive variance left out); widths along {V[:, y, 0].mean():.3f}, across '
                f'{V[:, y, 1].mean():.3f}; ratio {r.mean():.4f} ({r.std(ddof=1)/np.sqrt(ns):.4f}; {r.std(ddof=1):.4f})' + (f'  {"PASS" if good else "FAILED"}' if g == 'all' else ''))
        del E
    log(f'  ({time.time() - t:.0f} s)')
    log('')
    for k in OBJ:
        for key in ('num', 'slope', 'old', 'oldslope'):
            v = R['a', k, key]
            log('REC ' + json.dumps([k, key, [round(float(x), 6) for x in v.mean(0)], [round(float(x), 6) for x in v.std(0, ddof=1)]]))
        log('REC ' + json.dumps([k, 'p95', np.round(np.percentile(R['a', k, 'fit'], 95, axis=0), 6).tolist(), []]))
    for (nm, s), g in ok4.items():
        log(f'F4 GATE {nm} {s}: {"PASS" if g else "FAILED"}')
    for b in range(4):
        a = okfit.get(b, True)
        log(f'F GATE {BINS[b]}: {"PASS" if a and oknum.get(b, True) else "FAILED"} (fit {"no mark" if b == 3 else "PASS" if a else "FAILED"}, numbers '
            f'{"none" if b == 0 else "PASS" if oknum[b] else "FAILED"})')
    log('GATES SUMMARY: ' + '; '.join(f'{BINS[b]} {"PASS" if okfit.get(b, True) and oknum.get(b, True) else "FAILED"}' for b in range(4))
        + '; F4 ' + ('PASS' if all(ok4.values()) else 'FAILED in ' + ', '.join(f'{nm} {SLICES[s]}' for (nm, s), g in ok4.items() if not g)))


class Record:
    """the gates record of this version of the program"""
    def __init__(self):
        if not os.path.exists(OUT['gates']):
            raise Stop('gates record data/dr4_wx_form_gates.txt absent; run mode gates first')
        L = open(OUT['gates'], encoding='ascii').read().splitlines()
        sha = [x.split()[-1] for x in L if x.startswith('program calcs/dr4_wx_form.py SHA-256')]
        self.summ = [x for x in L if x.startswith('GATES SUMMARY')]
        if sha[:1] != [WXR.sha256(os.path.abspath(__file__))] or not self.summ:
            raise Stop('the gates record is incomplete or was made by another version of the program; run mode gates again')
        self.ok = {BINS.index(x[7:].split(': ')[0]): x.split(': ')[1].startswith('PASS') for x in L if x.startswith('F GATE ')}
        self.ok4 = {(x.split()[2], int(x.split()[3][:-1])): x.endswith('PASS') for x in L if x.startswith('F4 GATE ')}
        self.r = {tuple(a[:2]): (np.array(a[2]), np.array(a[3])) for a in (json.loads(x[4:]) for x in L if x.startswith('REC '))}


# ------------------------------------------------------------------ sky
def analyse(q, F, C, bs, R, log, name):
    """F1 and F2 for one part; returns the fits and the numbers"""
    nb = bs.nb
    wide = [b for b in WIDE if R.ok[b]]
    for k in OBJ:
        for b in wide:
            q.con[k][b].set_boot(bs)
    F.boot(C, nb)
    fits, RF, out = {}, {}, {}
    log(f'  FIT ({name}): a, w at the best fit (half-unit ranges) [5th, 95th over {nb} resamples]; least chi-square = counts\' term G + medians\' term Q (Pearson\'s '
        'chi-square of the counts); then the restricted fits')
    for k in OBJ:
        log(f'    {LAB[k]}')
        RF[k] = np.stack([F.refit(k, s) for s in range(4)], 1)
        for s in range(4):
            f = fits[k, s] = F.fit(k, s)
            r = RF[k][:, s]
            x = f['free']
            log(f'      {BINS[s]:>9s}: a {x["a"]:.1f} ({x["ra"][0]:.1f}-{x["ra"][1]:.1f}) {J.pct(AS[r[:, 0]], d=1)}, w {x["w"]:.2f} ({x["rw"][0]:.2f}-{x["rw"][1]:.2f}) '
                f'{J.pct(WS[r[:, 1]], d=2)}; {x["total"]:.1f} = {x["counts"]:.1f} + {x["medians"]:.1f} ({x["chi"]:.1f})'
                + (' AT AN EDGE OF THE GRID' if x['a'] >= 3.0 or x['w'] >= 0.40 or x['a'] <= 0.0 or x['w'] <= 0.0 else '')
                + ''.join(f' | {n}: ' + (f'a {y["a"]:.1f}' if n == 'w = 0' else f'w {y["w"]:.2f} ({y["rw"][0]:.2f}-{y["rw"][1]:.2f})')
                          + f'; {y["total"]:.1f} = {y["counts"]:.1f} + {y["medians"]:.1f} ({y["chi"]:.1f})' for n, y in f.items() if n != 'free'))
    log(f'  MEDIAN v~ BY FOLDED ANGLE ({name}): sky / reference of the fitted form; 0-15 | 15-30 | 30-45 | 45-60 | 60-75 | 75-90 degrees')
    for k in OBJ:
        for s in range(4):
            x = fits[k, s]['free']
            log(f'    {k:>4s} {BINS[s]:>9s}: ' + ' | '.join(f'{a:.3f} / {b:.3f}' for a, b in zip(np.exp(F.cells(k, s)), np.exp(F.m6[k, s][x['i'], x['j']]))))
    log(f'  NUMBER ({name}), all angles, reference of the fitted form in every bin; columns ' + ' | '.join(BINS[1:]))
    cache = {}
    no = 'not read: gate failed'
    for k in OBJ:
        form = [(fits[k, s]['free']['i'], fits[k, s]['free']['j']) for s in range(4)]
        held = np.broadcast_to(np.array(form), (nb, 4, 2))
        a, h, old, j1 = [], [], [], []
        for b in WIDE:
            if b not in wide:
                for x in (a, h, old, j1):
                    x.append(no)
                continue
            v, rf = F.number(k, b, form), F.number_boot(k, b, RF[k])
            out[k, b] = v, rf
            a.append(f'{v:.4f} {J.pct(rf)}')
            h.append(J.pct(F.number_boot(k, b, held)))
            old.append(f'{np.exp(q.con[k][b].ln(q.ia[k])):.4f}')
            r, ia = q.rad[k][b], ids(k, form)
            y = np.exp(r.lnb(ia, bs, cache))
            j1.append(f'{np.exp(r.ln(ia)):.4f} {J.pct(y)}')
        log(f'    {LAB[k] if k != "both" else "both as one, matched in mass and distance"}; form {ftxt(form)}')
        log('      number, form refitted in the resamples: ' + ' | '.join(a))
        log('      its range with the form held:           ' + ' | '.join(h))
        log('      one power law on the counts (as so far): ' + ' | '.join(old))
        log('      J1 at the fitted form (form held):      ' + ' | '.join(j1))
        sl = [f'{J.slope(F.tilt(k, s, form[s])):+.4f} {J.pct(J.slope(F.tilt_boot(k, s, C, RF[k])), "+")}' for s in range(4)]
        log(f'      slope of the tilt left{", samples together, not matched" if k == "both" else ""} ({" | ".join(BINS)}): ' + ' | '.join(sl))
    return fits, out


def f4(log, R, nb, simulated, tag):
    log(f'F4 [{tag}]: THE DIRECTION OF THE ERRORS; D = EDR3 minus DR4 relative proper motion; robust widths in formal errors, along and across the line joining the '
        f'stars; ratio [5th, 95th over {nb} resamples]')
    if simulated:
        B, samp = WXR.bank(1_000_000, 202), None
        samp = WXR.TruthSampler(B, 1.6)
        log('  SIMULATED releases (dr4_wx_e3.observe_both); the measured proper motions are not loaded')
    read = []
    for x, nm in enumerate(NAMES):
        E = Errors(nm, not simulated)
        if simulated:
            E.prepare()
            z = E.simulated(B, samp, np.random.default_rng([4242, x]))
        else:
            z = E.measured()
        for g, s, m, bad in E.groups():
            head = f'  {nm:>4s}, {g + " pairs" + ("" if g == "all" else " (description)"):>27s}, {SLICES[s]:>8s} arcsec: n {int(m.sum()):5d} ({bad} left out)'
            if m.sum() < 20:
                log(head + ': fewer than 20 pairs, not formed')
                continue
            if not R.ok4.get((nm, s)):
                log(head + ': not read: gate failed')
                if g == 'all':
                    read.append(f'  {nm:>4s}, {SLICES[s]:>8s} arcsec: not read: gate failed')
                continue
            w = E.widths(z, m)
            r = ratio_boot(z[m], nb, 911 + s)
            lo, hi = np.percentile(r, [5, 95])
            log(head + f': along {w[0]:.3f}, across {w[1]:.3f}, ratio {w[0]/w[1]:.4f} [{lo:.4f}, {hi:.4f}]')
            if g == 'all':
                read.append(f'  {nm:>4s}, {SLICES[s]:>8s} arcsec: {w[0]/w[1]:.4f} [{lo:.4f}, {hi:.4f}] => ' + (
                    '"the errors point along the line in this slice"' if lo > 1.05 else '"across it"' if hi < 0.95 else '"no preferred direction is seen"'))
        del E
    return read


def sky(args, log, simulated):
    t0 = time.time()
    tag = 'SIMULATED SKY, NOT DATA' if simulated else 'REAL SKY'
    R = Record()
    log(f'gates record data/dr4_wx_form_gates.txt (this version of the program): {R.summ[-1]}')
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
        log('SIMULATED: the sky of data/dr4_wx_match_skytest.txt (seed 4242), power laws in the truth, the paper\'s pairs read twice')
    else:
        P = p1.P['rv4']
        s4 = (np.log(np.asarray(P['vt'], float)[S4.rows]), np.asarray(P['gam'], float)[S4.rows])
    if not all(np.all(np.isfinite(x)) for x in s4):
        raise Stop('non-finite velocities')
    for nm in NAMES:
        Dc[nm].set_sky(*Dc[nm].sky)
    # every Samp is built before a form is registered in the list of specs
    A = make(Dc, 'all')
    A.set()
    cat = {k: (X.numbers_at(A.con[k], A.ia[k]), next(iter(A.ia[k].values()))) for k in OBJ}
    del A
    ALL.clear()
    S4.set_sky(*s4)
    D = {'wb5': Dc['wb5'], 'p1': S4}
    Q = {p: make(D, p) for p in ('all', 'unequal')}
    for q in Q.values():
        q.set()
    # ---- identity
    log('')
    log(f'IDENTITY [{tag}]; numbers to 4 decimals, index to 1; the run stops here if a line fails')
    rec, f2 = (X.SYN_REC, F2_SYN) if simulated else (X.REAL_REC, F2_REAL)
    good = True

    def same4(name, got, want, src, f='.4f'):
        nonlocal good
        a, b = (', '.join(f'{v:{f}}' for v in x) for x in (got, want))
        good &= a == b
        log(f'  {name}: {a}; recorded {b} ({src})  {"PASS" if a == b else "FAIL"}')
    for k in OBJ:
        x, a, src = rec[k]
        same4(f'{k:>4s}, catalogue\'s radial velocities, number', cat[k][0], x, src)
        same4(f'{k:>4s}, index', [j/10 for j in cat[k][1]], a, src, '.1f')
    t = time.time()
    wide = [b for b in WIDE if R.ok[b]]
    F = Forms(Q['all'], wide)
    com = [(j, 0) for j in Q['all'].ia['both']['p1']]
    same4('both as one, DR4 radial velocities, tables of the form at w = 0 and a = the fitted index', [F.number('both', b, com) for b in WIDE], *f2)
    log(f'  (tables of the grid {time.time() - t:.0f} s)')
    if not good:
        raise Stop('the identity failed; no new number was computed')
    # ---- F1, F2
    bs = M.Counts(args.nboot)
    log('')
    log(f'F1 AND F2 [{tag}], all pairs; {args.nboot} resamples, the form refitted in each')
    C = gpu_counts(bs, Q['all'])
    F.sky(C)
    fits, num = analyse(Q['all'], F, C, bs, R, log, 'all pairs')
    log(f'  (done at {time.time() - t0:.0f} s)')
    del F, C
    cp.get_default_memory_pool().free_all_blocks()
    # ---- F3
    log('')
    log(f'F3 [{tag}], A DESCRIPTION: the pairs of unequal masses (ratio below 0.9)')
    F = Forms(Q['unequal'], wide)
    C = gpu_counts(bs, Q['unequal'])
    F.sky(C)
    analyse(Q['unequal'], F, C, bs, R, log, 'unequal masses')
    log(f'  (done at {time.time() - t0:.0f} s)')
    # ---- F4
    log('')
    read4 = f4(log, R, args.nboot, simulated, tag)
    log(f'  (done at {time.time() - t0:.0f} s)')
    # ---- readings
    log('')
    log(f'READINGS OF F [{tag}], both samples together, all pairs')
    p95 = R.r['both', 'p95'][0]
    valid = {}
    log('  the form: least chi-square and its two terms against their 95th percentiles on the skies of gate (a)')
    for s in range(3):
        x = [fits['both', s]['free'][y] for y in TERMS]
        bad = [y for y, a, b in zip(TERMS, x, p95[s]) if not a < b]
        valid[s] = not bad
        log(f'    {BINS[s]:>9s}: ' + ', '.join(f'{y} {a:.2f} (95th {b:.2f})' for y, a, b in zip(TERMS, x, p95[s])) + ' => ' + (
            '"no discrepancy is detected between the two-part form and the counts and speeds by angle in this bin"' if not bad else
            f'"the two-part form does not describe this bin": {", ".join(bad)}') + ('' if R.ok[s] else ' (the gate on the fit FAILED in this bin)'))
    m, sc = R.r['both', 'num']
    for b in WIDE:
        if ('both', b) not in num:
            log(f'  the number, {BINS[b]:>9s}: not read: gate failed')
            continue
        v, r = num['both', b]
        z = (v - m[b - 1])/sc[b - 1]
        note = [BINS[s] for s in (0, b) if s in valid and not valid[s]]
        log(f'  the number, {BINS[b]:>9s}: {v:.4f} {J.pct(r)}; Newtonian skies of (a): mean {m[b - 1]:.4f}, scatter {sc[b - 1]:.4f}; distance {z:+.2f} scatters => '
            + ('it does not differ from 1' if abs(z) <= 2 else f'it differs from 1, {"above" if z > 0 else "below"}')
            + (f'; it rests on a form not validated in: {", ".join(note)}' if note else ''))
    log('  the direction of the errors, all pairs of each sample')
    for x in read4:
        log('  ' + x)
    log(f'{tag}: done in {time.time() - t0:.0f} s')


# ------------------------------------------------------------------ main
def guard(out, mark, folder, after_stop):
    """reason why a real run is refused, or None"""
    if os.path.exists(out):
        return f'{os.path.basename(out)} exists; the read is made once'
    left = [f for f in sorted(os.listdir(folder)) if f.startswith(STOPPED)] + ([os.path.basename(mark)] if os.path.exists(mark) else [])
    if left and not after_stop:
        return f'an earlier real run did not complete ({", ".join(left)}); a further one needs --after-stop'
    return None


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
        cp.zeros(1).sum().item()                          # and a GPU that does not answer
        with open(MARK, 'a', encoding='ascii', newline='\n') as f:
            f.write(f'real run of calcs/dr4_wx_form.py started {WXR.utcnow()}\n')
    lines, t = [], time.time()

    def log(s):
        print(s, flush=True)
        lines.append(s)
    log(f'dr4_wx_form.py mode {args.mode}{" --synthetic" if args.synthetic else ""}{" --after-stop" if args.after_stop else ""}; started {WXR.utcnow()} '
        '(UTC, from the clock)')
    log(f'program calcs/dr4_wx_form.py SHA-256 {WXR.sha256(os.path.abspath(__file__))}')
    for f in ('uneq', 'rad', 'idx', 'read', 'common', 'e3', 'match', 'p1pairs', 'noise'):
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
