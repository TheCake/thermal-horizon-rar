"""WX looks, step S: where the two-part form of step F fails (DR4-OPEN-READ.md, dated addition of
2026-12-23, step S). Descriptive; no test, no letter, no archive query.

IMPORTS calcs/dr4_wx_form.py (step F) and through it dr4_wx_uneq.py (K), dr4_wx_rad.py (J),
dr4_wx_idx.py (I), dr4_wx_e3.py (X) and the earlier programs, unchanged. Runs on the GPU (cupy).

Modes (repository root):
  py -X utf8 calcs/dr4_wx_share.py selftest        unit checks on simulated skies
  py -X utf8 calcs/dr4_wx_share.py gates           gates (a) to (f), power, companions (S6)
  py -X utf8 calcs/dr4_wx_share.py sky --synthetic the code path of `sky` on simulated velocities
  py -X utf8 calcs/dr4_wx_share.py sky             THE REAL READ (once, after the commit; reads the gates record)
Every mode but `sky` without --synthetic removes the measured velocities at loading.
A real run leaves data/dr4_wx_share_sky_started.txt while it runs and, if it does not complete,
data/dr4_wx_share_sky_stopped_<time>.txt; either blocks a further real run unless --after-stop.

Definitions.
 Form: f(e) = (1 - w) (a + 1) e^a / E^a + w box, E = 0.995, box = uniform on e1 to 0.995; a and w on
 the grids of step F, e1 = 0.60, 0.70, 0.80, 0.90, 0.95, 0.98. The reference is the bank of step F
 (200 orbits per pair, e uniform on 0 to 0.995) with new weights; nothing is drawn again. At
 e1 = 0.95 the tables are those of dr4_wx_form.Forms.
 Fit, chi-square T = G + Q, resamples: dr4_wx_form. The best e1 has the least T; a best fit with
 w = 0 is the same form at every edge and is counted as e1 = 0.95. Fall = T(0.95) - least T.
 S1: residual = (n - N p)/sqrt(N p (1 - p)); both together: sums over the samples at one form.
 S3: medians per sample and bin over the clean pairs; part 1 = at or below the median, or the
 named kind. (1) theta_arcsec; (2) dist_pc; (3) sig_scaled, the formal DR4 error of the relative
 velocity over the circular speed 0.9417 sqrt(mtot/s_kau); (4) (s/d) times the speed of the
 pair's mean proper motion, over the same circular speed; (5) mtot; (6) s_kau; (7) the larger of
 the two EDR3 G; (8) min(m1, m2)/max(m1, m2) >= 0.9; (9) DR4 radial velocity with an error for
 both stars (the pulls of the loaders); (10) the lower quartile of the larger ruwe of the two
 stars; (11) |D|, D = EDR3 minus DR4 relative proper motion along and across the line joining the
 stars, each over its formal error (dr4_wx_form.Errors: roots of the diagonal of the rotated
 C_E - C_D; pairs with a diagonal element not positive are in neither part). On simulated skies D
 is that of the same draw of the two releases (dr4_wx_e3.observe_both), and the median is taken
 anew on every sky.
 Difference of w = part 1 minus part 2; its unit is its scatter over the skies of gate (b); the
 mean there is printed, not subtracted.
 Lead: |difference| > 3 scatters in one sample, or > 2 in both with one sign.
 S4: weight of a WB5 pair = (share of the paper's pairs in its cell)/(share of the WB5 pairs); weights
 held in the resamples. G is formed from the weighted shares times the effective number (sum of
 weights)^2/(sum of squares); medians, their covariance and the reference carry the weights.
 Its scatter: skies in which the pairs of both samples are drawn with replacement within the bin,
 every copy gets its own orbit and noise, edges and weights are formed again.
 S5: the number of step R with the reference of the best (a, w, e1) in the close and in the wide
 bin, per object; in the resamples a, w and e1 are fitted again.
 S6: excess = ln median v~ of the pairs of a bin minus ln median of the fitted reference (e1 = 0.95),
 pairs with equal weights, both together not matched. Companions: velocity kicks of
 dr4_wx_read.kicks on a share of the pairs; the companion's mass is NOT added to the pair's mass.
 S7: samples and references of dr4_wx_match.load_samples built in dr4_wx_e3.e3_mode(); velocities
 of dr4_wx_e3 (WB5: its builder; the paper's pairs: vt_e, gam_e, the catalogue's radial velocities).
"""
import argparse
import contextlib
import copy
import json
import os
import sys
import time
from types import SimpleNamespace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import dr4_wx_form as FM      # noqa: E402
import dr4_wx_rad as J        # noqa: E402
import dr4_wx_idx as X        # noqa: E402
import dr4_wx_e3 as E3        # noqa: E402
import dr4_wx_match as M      # noqa: E402  (asserts the hashes of dr4_wx_read and dr4_wx_common)
import dr4_wx_read as WXR     # noqa: E402
import dr4_wb1_data as WBD    # noqa: E402
import cupy as cp             # noqa: E402

NAMES, BINS, WIDE, OBJ, TERMS, AS, WS = FM.NAMES, FM.BINS, FM.WIDE, FM.OBJ, FM.TERMS, FM.AS, FM.WS
NG, NW = FM.NG, FM.NW
DATA = os.path.join(ROOT, 'data')
OUT = {k: os.path.join(DATA, f'dr4_wx_share_{k}.txt') for k in ('selftest', 'gates', 'sky', 'skytest')}
MARK = os.path.join(DATA, 'dr4_wx_share_sky_started.txt')
STOPPED = 'dr4_wx_share_sky_stopped'
Stop = X.Stop
E1 = (0.60, 0.70, 0.80, 0.90, 0.95, 0.98)
I0 = E1.index(0.95)
TWO, ONE = FM.TWO, FM.ONE                                                # truths of gates (b) and (e)
C80 = ((1.0, 0.16), (1.0, 0.16), (1.0, 0.06), (1.0, 0.00))               # gate (c), e1 = 0.80
C60 = ((1.0, 0.30), (1.0, 0.30), (1.0, 0.10), (1.0, 0.00))               # gate (c), e1 = 0.60
F12 = ((1.0, 0.20), (1.0, 0.20), (1.0, 0.08), (1.0, 0.00))               # gate (f), second part: index 12
STEEP = 12.0
PW4 = {'wb5': ((1.0, 0.08), (1.0, 0.08)) + TWO[2:], 'p1': ((1.0, 0.16), (1.0, 0.16)) + TWO[2:]}     # power of S4
HI, NO = ((1.0, 0.20), (1.0, 0.20)) + TWO[2:], ((1.0, 0.00), (1.0, 0.00)) + TWO[2:]                 # power of S3
CLOSER, READ5, TIMES = (0, 1), (1, 2), (1, 2, 4)
PROPS = ('angular separation', 'distance', 'noise / circular speed', 'depth term / circular speed', 'total mass', 'projected separation',
         'G of the fainter star', 'mass ratio >= 0.9', 'DR4 RV for both stars', 'lower ruwe quartile', 'change between releases')
NP, ND = len(PROPS), len(PROPS) - 1                                      # position of property (11)
PSPLIT = 1                                                               # the property used in the power run of S3
SCHEMES = ('mass x distance', 'separation x distance')
POWER_MIN = 0.80
LAB = FM.LAB


# ------------------------------------------------------------------ the form with a free edge
_EW = WXR.ecc_weight                                                     # the wrapper of dr4_wx_form


def edge_weight(e, a, w, e1):
    pl = _EW(e, ('a', float(a)))
    box = ((e >= e1) & (e <= WXR.E_MAX))*WXR.E_MAX/(WXR.E_MAX - e1)
    return (1 - w)*pl + w*box


def code3(a, w, e1):
    return FM.code(a, w)*1000 + int(round(1000*e1))


def ecc_weight(e, spec, sb=None):
    if spec[0] == 'n':
        c = int(spec[1])
        return edge_weight(e, c//1000000/100, c//1000 % 1000/1000, c % 1000/1000)
    if spec[0] == 'q':                                                   # gate (f)
        c = int(spec[1])
        w = c % 1000/1000
        return (1 - w)*_EW(e, ('a', c//1000/100)) + w*_EW(e, ('a', STEEP))
    return _EW(e, spec, sb)


WXR.ecc_weight = ecc_weight

RV = {}                                                                  # EDR3 ids of a pair -> DR4 RV for both stars
_RVV = WBD.rv_view


def rv_view(d, rows, st_rows, B, rule):
    """dr4_wb1_data.rv_view; keeps which pairs have a DR4 radial velocity with an error for both stars"""
    out = _RVV(d, rows, st_rows, B, rule)
    if rule == 'dr4':
        h = [np.isfinite(np.asarray(B['radial_velocity'], float)[st_rows[c]]) & np.isfinite(np.asarray(B['radial_velocity_error'], float)[st_rows[c]])
             for c in '12']
        RV.update(zip(zip(np.asarray(d['source_id1'])[rows].tolist(), np.asarray(d['source_id2'])[rows].tolist()), (h[0] & h[1]).tolist()))
    return out


WBD.rv_view = rv_view


def draw_sky(sim, S, seed, i, truth, spec, kap=1.0, src=None):
    """dr4_wx_form.mock with another form in the truth, spec(a, w) -> spec; src: position of the pair
    whose properties each place carries. Returns (ln v~, folded angle)"""
    ln, gam = np.empty(S.n), np.empty(S.n)
    for s in range(4):
        sim.samp.cur = spec(*truth[s])
        st = dict(WXR.STD_TRUTH, kappa=kap if s else 1.0)
        q = dict(WXR.qsub(sim.Q[S.name], S.pos[s] if src is None else src[S.pos[s]]), n=len(S.pos[s]))
        v, g, _ = WXR.sim_sky(q, sim.B, sim.samp, st, np.random.default_rng([seed, i, NAMES.index(S.name), s]))
        ln[S.pos[s]], gam[S.pos[s]] = np.log(v), g
    sim.samp.cur = None
    return ln, gam


def edge_spec(e1):
    return lambda a, w: ('n', code3(a, w, e1))


def steep_spec(a, w):
    return 'q', FM.code(a, w)


class Change:
    """|D| of property (11) for the clean pairs, simulated with the sky or measured"""
    def __init__(self, D, keep):
        self.E, self.row, self.good, self.v = {}, {}, {}, {}
        for nm in NAMES:
            E = self.E[nm] = FM.Errors(nm, keep)
            r = self.row[nm] = np.searchsorted(E.P['pair'], D[nm].Pm['pair'])
            assert np.array_equal(np.asarray(E.P['pair'])[r], np.asarray(D[nm].Pm['pair']))
            self.good[nm] = E.good[r]
            self.v[nm] = np.zeros((D[nm].n, 2))

    def attach(self, sim):
        """keeps the scaled difference of the two releases for every draw of the simulator"""
        self.f = {}
        for nm in NAMES:
            E = self.E[nm]
            E.prepare()
            self.f[nm] = E.f[self.row[nm]]
            sim.Q[nm]['ix'] = np.arange(len(self.row[nm]))

    @contextlib.contextmanager
    def record(self, nm):
        """while active dr4_wx_read.observe also stores EDR3 minus DR4 of the draw sim_sky accepts"""
        orig = WXR.observe

        def observe(Q, B, idx, rng, kappa=1.0, vr_sig=35.0):
            uO, uOE, uE = E3.observe_both(Q, B, idx, rng, kappa, vr_sig)
            j, r = np.argmax(WXR.passes(Q, uE), 1), np.arange(len(idx))
            self.v[nm][Q['ix']] = (uOE - uO)[r, j]
            return uO, uE
        WXR.observe = observe
        try:
            yield
        finally:
            WXR.observe = orig

    def norm(self, nm):
        z = self.v[nm]/self.f[nm][:, None]/self.E[nm].err[self.row[nm]]
        return np.hypot(z[:, 0], z[:, 1])

    def measured(self, nm):
        """called by the real sky only"""
        z = self.E[nm].measured()[self.row[nm]]
        return np.hypot(z[:, 0], z[:, 1])

    def split(self, nm, p, d):
        """(part 1, part 2) of the positions p"""
        g = self.good[nm][p]
        m = d[p] <= np.median(d[p][g])
        return p[g & m], p[g & ~m]


@contextlib.contextmanager
def window(e1, base):
    """dr4_wx_form.Forms built with the box from e1; the arrays of the draws are shared through `base`"""
    orig = FM.Draws

    def f(S, s):
        k = S.name, s
        if k not in base:
            base[k] = orig(S, s)
        d = copy.copy(base[k])
        d.V = d.base*((d.e >= e1) & (d.e <= WXR.E_MAX))*WXR.E_MAX/(WXR.E_MAX - e1)
        d.VB = d.V.sum(1)
        return d
    FM.Draws = f
    try:
        yield
    finally:
        FM.Draws = orig


@contextlib.contextmanager
def fixed_sums():
    """while active the weighted counts are summed on the CPU in a fixed order; on the GPU the order, hence
    the last bit of a sum, changes from one call to the next"""
    orig = cp.bincount
    cp.bincount = lambda x, w=None, n=0: cp.asarray(np.bincount(cp.asnumpy(x), None if w is None else cp.asnumpy(w), n))
    try:
        yield
    finally:
        cp.bincount = orig


def twins(q):
    """dr4_wx_form.Forms and the tables of this program at e1 = 0.95, both with fixed_sums()"""
    with fixed_sums():
        a = FM.Forms(q)
        with window(0.95, {}):
            b = FM.Forms(q)
    return a, b


def gap(u, v):
    """largest difference of two sets of tables"""
    return max(np.max(np.abs(getattr(u, a)[k] - getattr(v, a)[k])) for a in ('lp', 'm6', 'mt') for k in getattr(v, a))


def forms(q, wide=WIDE):
    base, out = {}, []
    for e1 in E1:
        with window(e1, base):
            out.append(FM.Forms(q, wide))
    return out


# ------------------------------------------------------------------ parts of a bin
class View:
    """a sample with other lists of positions in place of the four separation bins, and its own sky if given"""
    def __init__(self, S, pos, ln=None, gam=None):
        self.S, self.pos, self.name, self.rows, self.ref, self.n, self._l, self._g = S, pos, S.name, S.rows, S.ref, S.n, ln, gam

    ln = property(lambda self: self.S.ln if self._l is None else self._l)
    gam = property(lambda self: self.S.gam if self._g is None else self._g)


def neff(f):
    return f.sum()**2/np.sum(f*f)


def wmed_gpu(v, W):
    """dr4_wx_match.wmed_rows on the GPU"""
    v = cp.asarray(v)
    cs = cp.cumsum(W, 1, dtype=cp.float64)
    T = cs[:, -1:]
    i1, i2 = cp.sum(cs < T/2 - 1e-9*T, 1), cp.sum(cs <= T/2 + 1e-9*T, 1)
    n = len(v) - 1
    return cp.where(T[:, 0] > 0, 0.5*(v[cp.minimum(i1, n)] + v[cp.minimum(i2, n)]), cp.nan)


class Parts(FM.Forms):
    """the two-part fit of step F for up to four lists of pairs per sample; fac: weights of the pairs"""
    def __init__(self, V, fac=None, tables=True):
        self.q = SimpleNamespace(S=V)
        self.lp, self.m6, self.fac = {}, {}, fac
        for nm in V if tables else ():
            for x, p in enumerate(V[nm].pos):
                self.lp[nm, x], self.m6[nm, x] = np.full((FM.NA, NW, 6), np.nan), np.full((FM.NA, NW, 6), np.nan)
                if len(p) == 0:
                    continue
                d = FM.Draws(V[nm], x)
                k = (d.c*WXR.NB + d.vf).ravel()
                f = 1.0 if fac is None else cp.asarray(fac[nm][x])[:, None]
                for i in range(FM.NA):
                    d.row(i)
                    for j in range(NW):
                        h = cp.bincount(k, (d.weights(j)*f).ravel(), 6*WXR.NB).reshape(6, WXR.NB)
                        r = h.sum(1)
                        self.lp[nm, x][i, j] = cp.asnumpy(cp.log(cp.maximum(r/r.sum(), 1e-300)))
                        self.m6[nm, x][i, j] = cp.asnumpy(FM.median_h(h, WXR.LO, WXR.DL))

    def sky(self, C):
        if self.fac is None:
            super().sky(C)
            self.bn = self.bd = None
            return
        self.n6, self.d6, self.Ci = {}, {}, {}
        for nm, S in self.q.S.items():
            c6 = J.cell6(S)
            for x, p in enumerate(S.pos):
                if len(p) == 0:
                    continue
                f, n6, d6, bd = self.fac[nm][x], np.zeros(6), np.full(6, np.nan), np.full((len(C[nm]), 6), np.nan)
                for k in range(6):
                    o = np.nonzero(c6[p] == k)[0]
                    if len(o) and f[o].sum() > 0:
                        o = o[np.argsort(S.ln[p][o], kind='stable')]
                        n6[k], d6[k] = f[o].sum(), M.wmed_rows(S.ln[p][o], f[o][None])[0]
                        bd[:, k] = cp.asnumpy(wmed_gpu(S.ln[p][o], C[nm][:, cp.asarray(p[o])]*cp.asarray(f[o])))
                self.n6[nm, x], self.d6[nm, x] = n6/f.sum()*neff(f), d6
                y = bd[np.isfinite(bd).all(1)]
                y = y - y.mean(1, keepdims=True)
                self.Ci[nm, x] = np.linalg.inv(np.cov(y[:, :5].T)) if len(y) > 20 and n6.min() > 0 else np.full((5, 5), np.nan)

    def free(self, nm, x):
        """a, w, G, Q of the free fit (nan where a cell of angle is empty)"""
        G, Q = self.terms(nm, x)
        T = (G + Q)[:NG]
        if not np.isfinite(T).all():
            self.at = None
            return [np.nan]*4
        i, j = self.at = np.unravel_index(int(np.argmin(T)), T.shape)
        return [AS[i], WS[j], G[i, j], Q[i, j]]

    def resid(self, nm, x):
        """counts and residuals of S1 at the last free fit"""
        n, p = self.n6[nm, x], np.exp(self.lp[nm, x][self.at])
        return n, (n - n.sum()*p)/np.sqrt(n.sum()*p*(1 - p))


def batch_tables(S, s, W, lp0, m0):
    """tables of the reference (a, w, rows, 6) for every row of pair weights W (rows, pairs of the bin s),
    e1 = 0.95, as dr4_wx_form.Forms.boot: coarse histograms per pair, medians shifted by the exact value of
    the whole bin"""
    d = FM.Draws(S, s)
    lo = WXR.LOC + X.K0*WXR.DLC
    W = cp.concatenate([cp.ones((1, d.n), cp.float32), cp.asarray(W, cp.float32)])
    lp, m6 = (np.empty((NG, NW, len(W) - 1, 6)) for _ in range(2))
    for i in range(NG):
        d.row(i)
        for j in range(NW):
            H = cp.bincount(d.key, d.weights(j).ravel(), d.n*6*FM.NV).astype(cp.float32).reshape(d.n, 6*FM.NV)
            h = (W @ H).reshape(-1, 6, FM.NV)
            p = h.sum(2)
            q = FM.median_h(h, lo, WXR.DLC)
            lp[i, j] = cp.asnumpy(cp.log(cp.maximum(p/p.sum(1, keepdims=True), 1e-30)))[1:]
            m6[i, j] = cp.asnumpy(cp.asarray(m0[i, j]) + q[1:] - q[:1])
    return lp, m6


def props(S, s):
    """part 1 of the first ten divisions, over the pairs S.pos[s]"""
    P, p = S.Pm, S.pos[s]
    g = {k: np.asarray(P[k], float)[p] for k in ('theta_arcsec', 'dist_pc', 'sig_scaled', 's_kau', 'vc_kms', 'mtot', 'vtan_ra', 'vtan_dec', 'g1_e', 'g2_e')}
    depth = g['s_kau']*WXR.KAU_PC/g['dist_pc']*np.hypot(g['vtan_ra'], g['vtan_dec'])/g['vc_kms']
    out = [x <= np.median(x) for x in (g['theta_arcsec'], g['dist_pc'], g['sig_scaled'], depth, g['mtot'], g['s_kau'], np.maximum(g['g1_e'], g['g2_e']))]
    m = np.zeros(len(p), bool)
    m[X.property_splits(S)['a'][s][0]] = True
    ids = zip(np.asarray(P['source_id1_e'])[p].tolist(), np.asarray(P['source_id2_e'])[p].tolist())
    return out + [m, np.array([RV[i] for i in ids], bool), S.stratum[p] == 0]


def s4_weights(c5, cp1):
    """weights of the WB5 pairs, occupation of the nine cells per sample, edges; c5, cp1: the two covariates"""
    ed = [M.edges_of(v, 3) for v in cp1]
    c = [M.cells_of(v, ed) for v in (c5, cp1)]
    n = [np.bincount(x, minlength=9).astype(float) for x in c]
    return M.ratio(n[1]/n[1].sum(), n[0]/n[0].sum())[c[0]], n, ed


def s4_cov(S, p, y):
    return [S.cov[k][p] for k in (('mtot', 'dist'), ('s', 'dist'))[y]]


class Step:
    """everything of step S that is fitted on a sky"""
    def __init__(self, D, q, wide=WIDE, parts=True):
        self.D, self.q, self.pm, self.wide = D, q, {}, tuple(wide)
        self.F = forms(q, wide)
        self.F0 = self.F[I0]
        if parts:
            self.mask = {(nm, s): props(D[nm], s) for nm in NAMES for s in CLOSER}
            self.H = []
            for y in range(ND):
                self.H.append(Parts({nm: View(q.S[nm], [D[nm].pos[s][m] for s in CLOSER for m in (self.mask[nm, s][y], ~self.mask[nm, s][y])]) for nm in NAMES}))

    def sky(self, C):
        self.C = C
        self.F0.sky(C)
        for F in self.F:
            F.n6, F.d6, F.Ci, F.bn, F.bd = self.F0.n6, self.F0.d6, self.F0.Ci, self.F0.bn, self.F0.bd

    def quick(self, only0=False):
        """free fits of dr4_wx_form.Forms.fit: per object and bin (position of the best e1, fits at every e1)"""
        out = {}
        for s in range(4):
            T = {(nm, e): F.terms(nm, s) for e, F in enumerate(self.F) if e == I0 or not only0 for nm in NAMES}
            for k in OBJ:
                ns, f = NAMES if k == 'both' else (k,), [None]*len(E1)
                for e in range(len(E1)):
                    if (ns[0], e) not in T:
                        continue
                    L = sum(a + b for a, b in (T[nm, e] for nm in ns))[:NG]
                    if not np.isfinite(L).all():
                        raise Stop(f'the fit of {k} in {BINS[s]} is not finite (an empty cell of angle)')
                    i, j = (int(x) for x in np.unravel_index(int(np.argmin(L)), L.shape))
                    f[e] = dict(i=i, j=j, a=AS[i], w=WS[j], counts=float(sum(T[nm, e][0][i, j] for nm in ns)), medians=float(sum(T[nm, e][1][i, j] for nm in ns)),
                                total=float(L.min()))
                b = I0 if only0 else int(np.argmin([x['total'] for x in f]))
                out[k, s] = (b if f[b]['j'] else I0), f
        return out

    def number(self, k, b, best):
        """best: (e, i, j) per bin; the number of step R at the form of each bin"""
        c = self.q.con[k][b]
        m = []
        for g, s in ((0, b), (1, 0)):
            v, o = c._sorted(g)
            e, i, j = best[s]
            m.append(float(M.wmed_rows(v, c.w1[g][:, o])[0]) - self.F[e].mt[k, b, g][i, j])
        return np.exp(m[0] - m[1])

    # ---- resamples; the reference of a resample does not depend on the sky
    def set_boot(self, bs, C, skip=()):
        for k in OBJ:
            for b in self.wide:
                self.q.con[k][b].set_boot(bs)
        for e, F in enumerate(self.F):
            if e not in skip:
                F.boot(C, bs.nb)
        self.wb = {(k, b, g): cp.asarray(self.q.con[k][b].wb[g]) for k in OBJ for b in self.wide for g in (0, 1)}

    def refit(self):
        """per object and bin (e, i, j) of the best fit in every resample; dr4_wx_form.Forms.refit with its least value"""
        out = {}
        for s in range(4):
            val, pos = {k: [] for k in OBJ}, {k: [] for k in OBJ}
            for F in self.F:
                L = {}
                for nm in NAMES:
                    d = F.bd[nm, s] - F.bm6[nm, s][:NG]
                    c = (d - d.mean(-1, keepdims=True))[..., :5]
                    L[nm] = -2*cp.sum(F.blp[nm, s][:NG]*F.bn[nm, s], -1) + cp.sum((c @ cp.asarray(F.Ci[nm, s]))*c, -1)
                L['both'] = L['wb5'] + L['p1']
                for k in OBJ:
                    x = cp.where(cp.isfinite(L[k]), L[k], cp.inf).reshape(NG*NW, -1)
                    a = cp.argmin(x, 0)
                    pos[k].append(cp.asnumpy(a))
                    val[k].append(cp.asnumpy(cp.take_along_axis(x, a[None], 0)[0]))
            for k in OBJ:
                v, a = np.array(val[k]), np.array(pos[k])
                r = np.arange(v.shape[1])
                e = np.argmin(v, 0)
                e = np.where(a[e, r] % NW == 0, I0, e)
                out[k, s] = np.stack([e, *np.divmod(a[e, r], NW)], 1)
        return out

    def number_boot(self, k, b, RF):
        c, m = self.q.con[k][b], []
        for g, s in ((0, b), (1, 0)):
            v, o = c._sorted(g)
            e, i, j = RF[k, s].T
            ref = np.empty(len(e))
            for x in np.unique(e):
                r = np.nonzero(e == x)[0]
                ref[r] = cp.asnumpy(self.F[x].bmt[k, b, g][cp.asarray(i[r]), cp.asarray(j[r]), cp.asarray(r)])
            m.append(cp.asnumpy(wmed_gpu(v, self.wb[k, b, g][:, cp.asarray(o)])) - ref)
        return np.exp(m[0] - m[1])

    # ---- S1, S6
    def cells(self, k, s, f):
        """counts, expected counts, residuals at the two-part form (i, j)"""
        n = e = v = 0.0
        for nm in NAMES if k == 'both' else (k,):
            x, p = self.F0.n6[nm, s], np.exp(self.F0.lp[nm, s][f])
            n, e, v = n + x, e + x.sum()*p, v + x.sum()*p*(1 - p)
        return n, e, (n - e)/np.sqrt(v)

    def ref_median(self, k, s, f):
        """ln median of the reference of all pairs of the bin, equal weights"""
        if (k, s, f) not in self.pm:
            h = 0.0
            for nm in NAMES if k == 'both' else (k,):
                d = self.F0.D[nm, s]
                d.row(f[0])
                h = h + cp.bincount(d.vf.ravel(), d.weights(f[1]).ravel(), WXR.NB)
            self.pm[k, s, f] = float(FM.median_h(h, WXR.LO, WXR.DL))
        return self.pm[k, s, f]

    def level(self, k, s):
        return float(np.median(np.concatenate([self.q.S[nm].ln[self.q.S[nm].pos[s]] for nm in (NAMES if k == 'both' else (k,))])))

    def read(self, only6=False):
        """arrays per object: S1, S2, S5, S6 on the sky now set"""
        o, Fq = {}, self.quick(only6)
        for k in OBJ:
            f3 = [Fq[k, s] for s in range(4)]
            two = [(I0, f[I0]['i'], f[I0]['j']) for _, f in f3]
            o[k] = dict(lev=[self.level(k, s) for s in range(4)])
            o[k]['exc'] = [o[k]['lev'][s] - self.ref_median(k, s, two[s][1:]) for s in range(4)]
            if only6:
                continue
            best = [(e, f[e]['i'], f[e]['j']) for e, f in f3]
            o[k].update(e=[e for e, _ in f3], aw=[[f[e]['a'], f[e]['w']] for e, f in f3], t3=[[f[e][x] for x in TERMS] for e, f in f3],
                        t2=[[f[I0][x] for x in TERMS] for _, f in f3], all=[[x['total'] for x in f] for _, f in f3],
                        num=[self.number(k, b, best) for b in WIDE], num2=[self.number(k, b, two) for b in WIDE], res=[self.cells(k, s, two[s][1:])[2] for s in range(4)])
        return o

    def s3(self):
        """first ten properties: (sample, closer bin, property, part, [a, w, G, Q]) with room for the eleventh"""
        out = np.full((2, 2, NP, 2, 4), np.nan)
        for y, H in enumerate(self.H):
            H.sky(self.C)
            for x, nm in enumerate(NAMES):
                for s in CLOSER:
                    for part in (0, 1):
                        out[x, s, y, part] = H.free(nm, 2*s + part)
        return out


def leads(d, sd):
    """d: differences of w (..., sample, closer bin, property); sd the scatters; the rule of S3"""
    with np.errstate(invalid='ignore'):
        z = d/sd
        a, b = z[..., 0, :, :], z[..., 1, :, :]
        return (np.abs(a) > 3) | (np.abs(b) > 3) | ((np.abs(a) > 2) & (np.abs(b) > 2) & (a*b > 0))


# ------------------------------------------------------------------ setting up
def simulated_samples(log):
    Dcat = M.load_samples(False, log)
    D = {'wb5': Dcat['wb5'], 'p1': X.P1(False, log, names=('main',), cat=False).S['rv4']['main']}
    return D, FM.make(D, 'all')


def sampler(D):
    sim = M.Simulator(D)
    sim.samp = FM.Sampler(sim.B, 1.6)
    return sim


def composition(D, log):
    log('COMPOSITION of the clean samples (properties only), medians per bin: ' + ' | '.join(BINS))
    for nm in NAMES:
        S = D[nm]
        for key, f in (('dist_pc', '.0f'), ('theta_arcsec', '.1f'), ('mtot', '.2f'), ('sigv_kms', '.4f'), ('sig_scaled', '.4f')):
            log(f'  {nm:>4s} {key:>12s}: ' + ' | '.join(f'{np.median(np.asarray(S.Pm[key], float)[p]):{f}}' for p in S.pos))
        d = np.asarray(S.Pm['dist_pc'], float)
        log(f'  {nm:>4s} pairs {"/".join(str(len(p)) for p in S.pos)}; distance {d.min():.0f} to {d.max():.0f} pc, beyond 200 pc {np.mean(d > 200):.3f} of the pairs')


def s4_parts(D, V, src=None):
    """dr4_wx_share.Parts without tables for S4: WB5 with the weights of the two schemes in the two closer bins
    (order: scheme 0 bin 0, scheme 0 bin 1, scheme 1 bin 0, scheme 1 bin 1); the paper's pairs with weights of 1"""
    at = {(nm, s): D[nm].pos[s] if src is None else src[nm][D[nm].pos[s]] for nm in NAMES for s in CLOSER}
    f = [s4_weights(s4_cov(D['wb5'], at['wb5', s], y), s4_cov(D['p1'], at['p1', s], y)) for y in (0, 1) for s in CLOSER]
    fac = {'wb5': [x[0] for x in f], 'p1': [np.ones(len(D['p1'].pos[s])) for s in CLOSER]}
    return Parts(V, fac, tables=src is None), f


def s4_view(D, sky=None):
    a = {nm: (None, None) if sky is None else sky[nm] for nm in NAMES}
    return {'wb5': View(D['wb5'], [D['wb5'].pos[s] for _ in (0, 1) for s in CLOSER], *a['wb5']), 'p1': View(D['p1'], [D['p1'].pos[s] for s in CLOSER], *a['p1'])}


def e3_samples(log):
    """S7: the samples of dr4_wx_match with the EDR3 reference; no velocity"""
    with E3.e3_mode():
        return M.load_samples(False, log)


def e3_measured(De):
    """measured EDR3 velocities of the clean pairs (ln v~, folded angle); called by the real sky only"""
    out = {}
    for nm in NAMES:
        P, _, vel = E3.load(nm, keep_velocities=True)
        v, g = E3.edr3_velocities(P, vel) if nm == 'wb5' else (P['vt_e'], P['gam_e'])
        out[nm] = e3_rows(De[nm], P, v, g)
    return out


def e3_rows(S, P, v, g):
    r = np.searchsorted(P['pair'], S.Pm['pair'])
    assert np.array_equal(np.asarray(P['pair'])[r], np.asarray(S.Pm['pair']))
    return np.log(np.asarray(v, float)[r]), np.asarray(g, float)[r]


def e3_sky(De, sky, C):
    """the two-part fit on the EDR3 velocities, closer bins"""
    H = Parts({nm: View(De[nm], [De[nm].pos[s] for s in CLOSER], *sky[nm]) for nm in NAMES}, {nm: [np.ones(len(De[nm].pos[s])) for s in CLOSER] for nm in NAMES})
    H.sky(C)
    return H


# ------------------------------------------------------------------ selftest
def selftest(args, log):
    res = []

    def ck(ok, txt):
        res.append(bool(ok))
        log(f'  [{"PASS" if ok else "FAIL"}] {txt}')
    log('(i) the form')
    e = np.random.default_rng(3).uniform(0, WXR.E_MAX, 200000)
    ck(all(np.array_equal(edge_weight(e, a, w, 0.95), FM.form_weight(e, a, w)) for a in (0.0, 1.0, 1.6) for w in (0.0, 0.1, 0.4)), 'e1 = 0.95 is dr4_wx_form.form_weight, bit for bit')
    ck(np.array_equal(ecc_weight(e, ('n', code3(0.85, 0.06, 0.70))), edge_weight(e, 0.85, 0.06, 0.70)), 'the coded spec carries a = 0.85, w = 0.06, e1 = 0.70')
    ck(all(abs(np.mean(edge_weight(e, 1.0, 0.16, x)) - 1) < 0.02 for x in E1) and abs(np.mean(ecc_weight(e, steep_spec(1.0, 0.2))) - 1) < 0.02,
       'the weights have mean 1 for every e1 and for the second part of index 12 (normalisation), within 0.02')
    D, q = simulated_samples(log)
    composition(D, log)
    sim = sampler(D)
    for nm in NAMES:
        FM.mock(sim, D[nm], 8400, 0, TWO)
    a = [(D[nm].ln, D[nm].gam) for nm in NAMES]
    b = [draw_sky(sim, D[nm], 8400, 0, TWO, edge_spec(0.95)) for nm in NAMES]
    ck(all(np.array_equal(x, y) for u, v in zip(a, b) for x, y in zip(u, v)), 'a sky drawn with e1 = 0.95 == dr4_wx_form.mock, bit for bit')
    ch = Change(D, False)
    ch.attach(sim)
    b = []
    for nm in NAMES:
        with ch.record(nm):
            b.append(draw_sky(sim, D[nm], 8400, 0, TWO, edge_spec(0.95)))
    ck(all(np.array_equal(x, y) for u, v in zip(a, b) for x, y in zip(u, v)), 'the same sky while the difference of the two releases is kept: unchanged')
    for nm in NAMES:
        with E3.e3_mode():
            v3, _ = draw_sky(sim, D[nm], 8400, 0, TWO, edge_spec(0.95))
        d = np.hypot(*ch.v[nm].T)
        ck(np.all(np.abs(np.exp(v3) - np.exp(D[nm].ln)) <= d + 1e-12) and d.min() > 0, f'{nm}: |v~ EDR3 - v~ DR4| of the same draw is not larger than the kept |difference|')
        z = ch.norm(nm)
        log(f'    {nm}: |D| in formal errors on this simulated sky, median {np.median(z[ch.good[nm]]):.2f}; {int((~ch.good[nm]).sum())} clean pairs without a positive variance')
    q.set()
    log('(ii) THE BANK, per bin: draws per pair in the window e1 to 0.995; share of pairs without one; effective number of draws (sum of weights)^2/(sum of squares) of the box; '
        'share of the weight in the box at a = 1.0, w = 0.10, mean over the pairs; last: that share in the simulator\'s bank of 1,000,000 orbits, no selection')
    for e1 in E1:
        for nm in NAMES:
            S, cells = q.S[nm], []
            for s in range(4):
                rr = S.rows[S.pos[s]]
                r = S.ref
                base = r.ws[rr]*r.p0[rr]
                box = base*(r.e[rr] >= e1)*WXR.E_MAX/(WXR.E_MAX - e1)
                pl = base*WXR.ecc_weight(r.e[rr], ('a', 1.0))
                n, bx, p_ = (box > 0).sum(1), box.sum(1), pl.sum(1)
                cells.append(f'{n.mean():.1f}, {np.mean(n == 0):.3f}, {neff(box.ravel()):.0f}, {np.mean(0.1*bx/(0.9*p_ + 0.1*bx)):.4f}')
            x = sim.B['x']**0.6
            u, v = np.sum(x*(sim.B['e'] >= e1))*WXR.E_MAX/(WXR.E_MAX - e1), np.sum(x*WXR.ecc_weight(sim.B['e'], ('a', 1.0)))
            log(f'    e1 {e1:.2f} {nm:>4s}: ' + ' | '.join(cells) + f'; {0.1*u/(0.9*v + 0.1*u):.4f}')
    log('(iii) e1 = 0.95 against dr4_wx_form.Forms')
    t = time.time()
    Z = Step(D, q)
    cp.cuda.Stream.null.synchronize()
    log(f'  (tables of six e1 and of the parts of ten properties: {time.time() - t:.0f} s)')
    t = time.time()
    A, B = twins(q)
    ck(gap(A, B) == 0, f'tables of the grid, bit for bit, both summed in a fixed order ({time.time() - t:.0f} s)')
    F, F1 = FM.Forms(q), FM.Forms(q)
    log(f'    as run, sums on the GPU in no fixed order: largest difference of the tables {gap(Z.F0, F):.1e}; dr4_wx_form.Forms built twice differs from itself by {gap(F1, F):.1e}')
    ck(gap(Z.F0, F) < 1e-12, 'as run: tables equal within 1e-12')
    nb = 200
    bs = M.Counts(nb)
    C = FM.gpu_counts(bs, q)
    for u in (F, A, B):
        u.sky(C)
    Z.sky(C)
    ck(all(np.array_equal(F.Ci[k], Z.F0.Ci[k]) and np.array_equal(F.d6[k], Z.F0.d6[k]) for k in F.Ci), 'medians and covariance of the sky')
    fa, fb, f1, f2 = ({(k, s): u.fit(k, s) for k in OBJ for s in range(4)} for u in (F, Z.F0, A, B))
    ck(f1 == f2, 'every fit (free and restricted), bit for bit, sums in a fixed order')
    ck(all(fa[k][n][x] == fb[k][n][x] for k in fa for n in fa[k] for x in 'ij'), 'as run: a and w of every fit')
    fm = {k: [(f1[k, s]['free']['i'], f1[k, s]['free']['j']) for s in range(4)] for k in OBJ}
    ck(all(A.number(k, b, fm[k]) == B.number(k, b, fm[k]) for k in OBJ for b in WIDE), 'the numbers, bit for bit, sums in a fixed order')
    del A, B
    Fq = Z.quick()
    ck(all(Fq[k][1][e][x] == Z.F[e].fit(*k)['free'][x] for k in Fq for e in range(6) for x in ('i', 'j', 'total', 'counts', 'medians')), 'quick() == dr4_wx_form.Forms.fit at every e1')
    form = {k: [(I0, fa[k, s]['free']['i'], fa[k, s]['free']['j']) for s in range(4)] for k in OBJ}
    ck(all(abs(Z.number(k, b, form[k]) - F.number(k, b, [x[1:] for x in form[k]])) < 1e-12 for k in OBJ for b in WIDE), 'as run: the numbers within 1e-12')
    t = time.time()
    Z.set_boot(bs, C)
    log(f'  (reference of {nb} resamples at six e1: {time.time() - t:.0f} s)')
    F.boot(C, nb)
    RF = Z.refit()
    keep, Z.F = Z.F, [Z.F0]*6
    R0 = Z.refit()
    Z.F = keep
    ck(all(np.array_equal(F.refit(k, s), R0[k, s][:, 1:]) for k in OBJ for s in range(4)), 'e1 held at 0.95: the refits of 200 resamples')
    R0 = {k: np.concatenate([np.full((nb, 1), I0), v[:, 1:]], 1) for k, v in R0.items()}
    dv = max(np.max(np.abs(Z.number_boot(k, b, R0)/F.number_boot(k, b, np.stack([R0[k, s][:, 1:] for s in range(4)], 1)) - 1)) for k in OBJ for b in WIDE)
    ck(dv < 1e-12, f'e1 held at 0.95: the resampled numbers (largest relative difference {dv:.1e})')
    ck(all(np.array_equal(Z.F[e].refit(k, s)[r], RF[k, s][r, 1:]) for k in OBJ for s in range(4) for e in range(6) for r in (np.nonzero(RF[k, s][:, 0] == e)[0],)),
       'e1 refitted: a and w are those of dr4_wx_form.Forms.refit at the chosen e1')
    del F, F1
    log('(iv) tables at another e1 against a direct count')
    for e in (0, 1, 5):
        S, s = q.S['wb5'], 1
        rr = S.rows[S.pos[s]]
        w, _ = S.ref.weights(('n', code3(1.0, 0.16, E1[e])), 0, rr)
        c = S.ref.c0[rr]//3
        p = np.bincount(c.ravel(), w.ravel(), 6)
        m = np.array([M.wmed(S.ref.l0[rr][c == k].astype(float), w[c == k]) for k in range(6)])
        x, y = np.max(np.abs(p/p.sum() - np.exp(Z.F[e].lp['wb5', s][10, 8]))), np.max(np.abs(m - Z.F[e].m6['wb5', s][10, 8]))
        ck(x < 1e-9 and y < 0.003, f'e1 {E1[e]:.2f}, a = 1.0, w = 0.16, wb5 at 2-6 kAU: shares {x:.1e}, medians {y:.4f} (within 0.003)')
    log('(v) S3, S4, S7')
    for nm in NAMES:
        for s in CLOSER:
            log(f'    {nm:>4s} {BINS[s]:>9s}, pairs in part 1 / part 2: ' + '; '.join(f'{t} {int(m.sum())}/{int((~m).sum())}' for t, m in zip(PROPS, Z.mask[nm, s])))
    V = {nm: View(q.S[nm], D[nm].pos) for nm in NAMES}
    for lab, u in (('a part that holds every pair', Parts(V)), ('weights of 1', Parts(V, {nm: [np.ones(len(p)) for p in D[nm].pos] for nm in NAMES}))):
        u.sky(C)
        d = max(abs(a - b) for nm in NAMES for s in CLOSER for a, b in zip(u.free(nm, s), [fa[nm, s]['free'][x] for x in ('a', 'w', 'counts', 'medians')]))
        ck(d < 1e-6, f'{lab}: the fit of the whole bin (largest difference {d:.1e})')
    g = np.random.default_rng(3)
    v, W = np.sort(np.random.default_rng(1).normal(size=300)), np.random.default_rng(2).integers(0, 4, (50, 300))*g.random(300)
    ck(np.array_equal(cp.asnumpy(wmed_gpu(v, cp.asarray(W))), M.wmed_rows(v, W)), 'weighted median: GPU == dr4_wx_match.wmed_rows')
    for nm in NAMES:
        a, b = ch.split(nm, D[nm].pos[1], ch.norm(nm))
        u = Parts({nm: View(q.S[nm], [a, b])})
        rows = np.stack([np.isin(D[nm].pos[1], x) for x in (a, b)])
        lp, m6 = batch_tables(q.S[nm], 1, rows, Z.F0.lp[nm, 1], Z.F0.m6[nm, 1])
        x = max(np.max(np.abs(np.exp(lp[:, :, r]) - np.exp(u.lp[nm, r][:NG]))) for r in (0, 1))
        y = max(np.max(np.abs(m6[:, :, r] - u.m6[nm, r][:NG])) for r in (0, 1))
        ck(x < 1e-5 and y < 0.004, f'{nm}, property (11) at 2-6 kAU ({len(a)}/{len(b)}): tables made for many skies at once == tables of the part, shares {x:.1e}, medians {y:.4f} (within 0.004)')
    W4, f4 = s4_parts(D, s4_view(D))
    for y in (0, 1):
        for s in CLOSER:
            f, n, ed = f4[2*y + s]
            w = np.bincount(M.cells_of(s4_cov(D['wb5'], D['wb5'].pos[s], y), ed), f, 9)
            ck(np.max(np.abs(w/w.sum() - n[1]/n[1].sum())) < 1e-12, f'S4 {SCHEMES[y]}, {BINS[s]}: weighted WB5 shares of the nine cells == the paper\'s; pairs per cell wb5 '
               f'{n[0].astype(int).tolist()}, p1 {n[1].astype(int).tolist()}; edges {np.round(ed[0], 3).tolist()}, {np.round(ed[1], 1).tolist()} pc; effective number {neff(f):.0f} of '
               f'{len(f)}, largest weight {f.max():.2f}')
    d = abs(Z.ref_median('wb5', 0, (10, 5)) - Z.F0.mt['wb5', 1, 1][10, 5]) + abs(Z.ref_median('p1', 2, (10, 5)) - Z.F0.mt['p1', 2, 0][10, 5])
    ck(d < 1e-9, 'S6: median of the reference of a whole bin == the table of the contrast')
    d = np.zeros((2, 2, NP))
    d[:, 0, 0], d[:, 0, 1], d[0, 1, 2], d[1, 1, 3] = 2.5, (2.5, -2.5), 3.5, 2.9
    L = leads(d, np.ones_like(d))
    ck(L[0].tolist() == [True] + [False]*10 and L[1].tolist() == [False, False, True] + [False]*8, 'the rule of a lead: 2.5 and 2.5 yes, 2.5 and -2.5 no, 3.5 alone yes, 2.9 alone no')
    De = e3_samples(log)
    ck(all(np.array_equal(De[nm].Pm['pair'], D[nm].Pm['pair']) and all(np.array_equal(x, y) for x, y in zip(De[nm].pos, D[nm].pos)) for nm in NAMES), 'S7: the same pairs in the same bins')
    ck(np.array_equal(De['wb5'].ref.p0, D['wb5'].ref.p0) and not np.array_equal(De['wb5'].ref.l0, D['wb5'].ref.l0), 'S7: same orbits and selection as the DR4 reference, other velocities (wb5)')
    P, _, vel = E3.load('wb5', keep_velocities=False)
    g, n = np.random.default_rng(8), len(P['pair'])
    P.update({f'{m}{c}_e': g.normal(0, 30, n) for m in ('pmra', 'pmdec') for c in '12'})
    u = e3_rows(De['wb5'], P, *E3.edr3_velocities(P, vel))
    ck(all(len(x) == De['wb5'].n and np.isfinite(x).all() for x in u), 'S7: the builder of the EDR3 velocities called on random proper motions; rows of the clean pairs')
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        o, m = os.path.join(td, 'sky.txt'), os.path.join(td, 'mark.txt')
        g = [guard(o, m, td, False)]
        open(m, 'w').close()
        g += [guard(o, m, td, False), guard(o, m, td, True)]
        open(o, 'w').close()
        g += [guard(o, m, td, True)]
    ck([x is None for x in g] == [True, False, True, False], 'guard: the marker blocks, --after-stop frees, a finished record blocks always')
    log(f'SELFTEST: {sum(res)} of {len(res)} PASS')


# ------------------------------------------------------------------ gates
def s4_skies(D, q, Z, sim, C, truths, ns, log):
    """S4 on skies with pairs, orbits and noise drawn anew: {tag: w of (paper's pairs, WB5 weighted) (sky, scheme, bin, 2)}"""
    t = time.time()
    occ, store, rows = [], {tag: [] for tag in truths}, {(nm, s): [] for nm in NAMES for s in CLOSER}
    for i in range(ns):
        src = {}
        for x, nm in enumerate(NAMES):
            src[nm] = np.arange(D[nm].n)
            for s in CLOSER:
                p = D[nm].pos[s]
                src[nm][p] = p[np.random.default_rng([9980, i, x, s]).integers(0, len(p), len(p))]
        for tag, tr in truths.items():
            sk = {nm: draw_sky(sim, D[nm], 9981, i, tr[nm], edge_spec(0.95), src=src[nm]) for nm in NAMES}
            W, f = s4_parts(D, s4_view(D, sk), src)
            W.sky(C)
            store[tag].append(W)
        occ.append([[neff(x[0]), x[0].max(), np.any((x[1][0] == 0) & (x[1][1] > 0))] for x in f])
        for nm in NAMES:
            for s in CLOSER:
                p = D[nm].pos[s]
                at = np.searchsorted(p, src[nm][p])               # place in the bin of the pair behind each copy
                for y in (0, 1) if nm == 'wb5' else (0,):
                    rows[nm, s].append(np.bincount(at, f[2*y + s][0] if nm == 'wb5' else None, len(p)))
    tab = {k: batch_tables(q.S[k[0]], k[1], np.array(v), Z.F0.lp[k], Z.F0.m6[k]) for k, v in rows.items()}
    out = {}
    for tag, L in store.items():
        v = np.empty((ns, 2, 2, 2))
        for i, W in enumerate(L):
            for s in CLOSER:
                W.lp['p1', s], W.m6['p1', s] = (T[:, :, i] for T in tab['p1', s])
                for y in (0, 1):
                    W.lp['wb5', 2*y + s], W.m6['wb5', 2*y + s] = (T[:, :, 2*i + y] for T in tab['wb5', s])
                    v[i, y, s] = W.free('p1', s)[1], W.free('wb5', 2*y + s)[1]
        out[tag] = v
    log(f'  (S4: {ns} skies with the pairs drawn anew, {len(truths)} truths, {time.time() - t:.0f} s)')
    o = np.array(occ, float)
    log('  S4 on these skies, median effective number of WB5 pairs, median largest weight, share of skies in which a cell holding pairs of the paper has no WB5 pair (its share is then lost): '
        + '; '.join(f'{SCHEMES[y]}, {BINS[s]} {np.median(o[:, 2*y + s, 0]):.0f}, {np.median(o[:, 2*y + s, 1]):.1f}, {o[:, 2*y + s, 2].mean():.3f}' for y in (0, 1) for s in CLOSER))
    return out


def gates(args, log):
    t0 = time.time()
    D, q = simulated_samples(log)
    sim = sampler(D)
    ch = Change(D, False)
    ch.attach(sim)
    Z = Step(D, q)
    bs = M.Counts(args.nboot)
    C = FM.gpu_counts(bs, q)
    ns = args.nsky
    log(f'setup {time.time() - t0:.0f} s; {ns} skies per truth; covariance of the cells from {args.nboot} resamples of every sky (the same multiplicities); the paper\'s '
        'pairs with DR4 radial velocities; bins ' + ' | '.join(BINS))
    R, idok, cover, stars = {}, [], [], []
    dyn = {}                                                             # property (11): per tag the sky's side and the parts

    def keep(tag, o):
        for k in o:
            for key, v in o[k].items():
                R.setdefault((tag, k, key), []).append(v)

    def run(tag, sky, full=True, parts=False, only6=False):
        t = time.time()
        for i in range(ns):
            for nm in NAMES:
                with (ch.record(nm) if parts else contextlib.nullcontext()):
                    sky(nm, i)
            q.set()
            Z.sky(C)
            if full:
                keep(tag, Z.read(only6))
            if parts:
                R.setdefault((tag, 's3'), []).append(Z.s3())
                V = {nm: View(q.S[nm], [x for s in CLOSER for x in ch.split(nm, D[nm].pos[s], ch.norm(nm))]) for nm in NAMES}
                H = Parts(V, tables=False)
                H.sky(C)
                dyn.setdefault(tag, []).append(H)
            if tag == 'b':
                if i < 20:                                               # gate (a)
                    for u in (F, F2) + tw:
                        u.sky(C)
                    Fq = Z.quick(True)
                    for k in OBJ:
                        fr = [[u.fit(k, s) for s in range(4)] for u in (F, F2) + tw]
                        fm = [[(x['free']['i'], x['free']['j']) for x in f] for f in fr]
                        nu = [[u.number(k, b, g) for b in WIDE] for u, g in zip((F, F2) + tw, fm)]
                        zz = [Fq[k, s][1][I0] for s in range(4)]
                        T = ('total', 'counts', 'medians')
                        idok.append([fr[2] == fr[3] and nu[2] == nu[3], fm[0] == [(x['i'], x['j']) for x in zz] and np.max(np.abs(np.array(nu[0]) - R['b', k, 'num2'][-1])) < 1e-9,
                                     nu[0] == R['b', k, 'num2'][-1] and all(f['free'][x] == z[x] for f, z in zip(fr[0], zz) for x in T), fr[0] == fr[1] and nu[0] == nu[1]])
                if i < args.ncover:
                    RF = Z.refit()
                    r = np.array([[np.percentile(Z.number_boot(k, b, RF), [5, 95]) for b in WIDE] for k in OBJ])
                    cover.append((r[..., 0] <= 1) & (r[..., 1] >= 1))
        log(f'  (skies "{tag}": {ns}, {time.time() - t:.0f} s)')

    def two(tr, kap=1.0, seed=9900):
        return lambda nm, i: FM.mock(sim, D[nm], seed, i, tr, kap)

    def other(tr, spec, seed):
        return lambda nm, i: D[nm].set_sky(*draw_sky(sim, D[nm], seed, i, tr, spec))

    def halves(nm, i):
        m = np.zeros(D[nm].n, bool)
        for s in CLOSER:
            m[D[nm].pos[s][Z.mask[nm, s][PSPLIT]]] = True
        a = draw_sky(sim, D[nm], 9972, i, HI, edge_spec(0.95))
        d = ch.v[nm].copy()
        b = draw_sky(sim, D[nm], 9973, i, NO, edge_spec(0.95))
        ch.v[nm] = np.where(m[:, None], d, ch.v[nm])
        D[nm].set_sky(*(np.where(m, x, y) for x, y in zip(a, b)))
    t = time.time()
    Z.set_boot(bs, C)
    log(f'  (reference of {args.nboot} resamples at six e1: {time.time() - t:.0f} s)')
    F, F2, tw = FM.Forms(q), FM.Forms(q), twins(q)
    tabs = gap(*tw), gap(Z.F0, F), gap(F2, F)
    run('b', two(TWO), parts=True)
    del F, F2, tw
    for f in Z.F:
        f.blp = f.bm6 = f.bmt = None
    Z.wb = None
    cp.get_default_memory_pool().free_all_blocks()
    run('b x1.05', two(TWO, X.KAPPA))
    run('c80', other(C80, edge_spec(0.80), 9970), parts=True)
    run('c60', other(C60, edge_spec(0.60), 9971))
    run('e', two(ONE))
    run('f', other(F12, steep_spec, 9974))
    run('p3', halves, full=False, parts=True)
    share = X.shares_from_records(log)
    for m in (0,) + TIMES:
        run(f'x{m}', lambda nm, i, m=m: J.mock(sim, D[nm], 9800, i, alpha=J.COMMON, share=[m*x for x in share[nm]]), only6=True)
    # ---- property (11): the reference of the parts of every sky
    t = time.time()
    tags = list(dyn)
    for x, nm in enumerate(NAMES):
        for s in CLOSER:
            p = D[nm].pos[s]
            rows = np.zeros((2*ns*len(tags), len(p)), np.float32)
            for a, tag in enumerate(tags):
                for i, H in enumerate(dyn[tag]):
                    for part in (0, 1):
                        rows[2*(a*ns + i) + part, np.searchsorted(p, H.q.S[nm].pos[2*s + part])] = 1
            lp, m6 = batch_tables(q.S[nm], s, rows, Z.F0.lp[nm, s], Z.F0.m6[nm, s])
            for a, tag in enumerate(tags):
                for i, H in enumerate(dyn[tag]):
                    for part in (0, 1):
                        r = 2*(a*ns + i) + part
                        H.lp[nm, 2*s + part], H.m6[nm, 2*s + part] = lp[:, :, r], m6[:, :, r]
                        R[tag, 's3'][i][x, s, ND, part] = H.free(nm, 2*s + part)
    dyn.clear()
    log(f'  (property (11), reference of the parts of {len(tags)*ns} skies: {time.time() - t:.0f} s)')
    s4 = s4_skies(D, q, Z, sim, C, {'b': {nm: TWO for nm in NAMES}, 'p4': PW4}, ns, log)
    R = {k: np.array(v) for k, v in R.items()}

    def ms(v, f='.4f'):
        return ' | '.join(f'{m:{f}} ({s:.4f})' for m, s in zip(np.nanmean(v, 0), np.nanstd(v, 0, ddof=1)))
    # ---- (a)
    log('')
    log('GATE (a), e1 = 0.95 against the program of step F')
    n = np.sum(idok, 0)
    ida = bool(tabs[0] == 0 and n[0] == len(idok) and n[1] == len(idok))
    log(f'  both programs with their sums in a fixed order: largest difference of the tables {tabs[0]:.1e}; fits and numbers of the first {len(idok)//3} skies of (b) equal bit for bit in '
        f'{n[0]} of {len(idok)} cases  {"PASS" if tabs[0] == 0 and n[0] == len(idok) else "FAILED"}')
    log(f'  as run, sums on the GPU: a and w equal and the numbers within 1e-9 in {n[1]} of {len(idok)} cases  {"PASS" if n[1] == len(idok) else "FAILED"}')
    log(f'  as run, compared bit for bit: {n[2]} of {len(idok)} (tables differ by {tabs[1]:.1e}); the program of step F against itself: {n[3]} of {len(idok)} ({tabs[2]:.1e}): the order of '
        'the sums on the GPU is not fixed, so this comparison cannot pass (information)')
    if ns == 200 and args.nboot == 2000:
        r = FM.Record().r
        for k in OBJ:
            v = R['b', k, 'num2']
            got = [np.round(v.mean(0), 6).tolist(), np.round(v.std(0, ddof=1), 6).tolist(), np.round(np.percentile(R['b', k, 't2'], 95, axis=0), 6).tolist()]
            ok = got == [r[k, 'num'][0].tolist(), r[k, 'num'][1].tolist(), r[k, 'p95'][0].tolist()]
            ida &= ok
            log(f'  {k:>4s}: mean and scatter of the number and the 95th percentiles of the chi-square over 200 skies == data/dr4_wx_form_gates.txt (6 decimals)  '
                f'{"PASS" if ok else "FAILED"}')
    # ---- which e1
    for tag, txt in (('b', 'GATE (b), truth e1 = 0.95; w = 0.10 | 0.10 | 0.04 | 0.00'), ('c80', 'GATE (c), truth e1 = 0.80; w = 0.16 | 0.16 | 0.06 | 0.00'),
                     ('c60', 'GATE (c), truth e1 = 0.60; w = 0.30 | 0.30 | 0.10 | 0.00'), ('e', 'GATE (e), truth one power law 1.6 | 1.6 | 1.3 | 0.8'),
                     ('f', 'GATE (f), second part a power law of index 12; w = 0.20 | 0.20 | 0.08 | 0.00')):
        log('')
        log(txt + ': share of skies in which each e1 is returned, ' + ', '.join(f'{x:.2f}' for x in E1) + ' (w = 0 counted at 0.95); mean a, w at the best e1 (scatter)'
            + ('; share of fits at an end of a grid: a 0.0 or 3.0, w 0.00, w 0.40, e1 0.60 or 0.98, any' if tag == 'b' else ''))
        for k in OBJ:
            for s in range(4):
                e, (a, w) = R[tag, k, 'e'][:, s], R[tag, k, 'aw'][:, s].T
                end = (a < 0.05) | (a > 2.95), w < 0.01, w > 0.39, (e == 0) | (e == 5)
                log(f'  {k:>4s} {BINS[s]:>9s}: ' + ', '.join(f'{np.mean(e == x):.3f}' for x in range(6)) + f'; a {a.mean():.3f} ({a.std(ddof=1):.3f}), w {w.mean():.4f} '
                    f'({w.std(ddof=1):.4f})' + ('; ' + ', '.join(f'{np.mean(x):.3f}' for x in end) + f', {np.mean(np.any(end, 0)):.3f}' if tag == 'b' else ''))
    # ---- the number
    log('')
    log(f'GATES ON THE NUMBER OF S5, {ns} skies each, mean (s.e.); within 0.01 of 1, of {X.KAPPA} for (b x1.05); columns ' + ' | '.join(BINS[1:]))
    okn, why = {b: True for b in WIDE}, {b: [] for b in WIDE}
    for tag in ('b', 'b x1.05', 'c80', 'c60', 'e', 'f'):
        aim = X.KAPPA if tag == 'b x1.05' else 1.0
        for k in OBJ:
            v = R[tag, k, 'num']
            g = np.abs(v.mean(0) - aim) <= 0.01
            for b in WIDE:
                okn[b] &= bool(g[b - 1])
                if not g[b - 1]:
                    why[b].append(f'{tag} {k}')
            log(f'  ({tag}) {k:>4s}: ' + ' | '.join(f'{m:.4f} ({e:.4f}) {"PASS" if x else "FAILED"}' for m, e, x in zip(v.mean(0), v.std(0, ddof=1)/np.sqrt(ns), g))
                + f'; scatter {", ".join(f"{x:.4f}" for x in v.std(0, ddof=1))}; with the two-part fit of step F (no mark) {ms(R[tag, k, "num2"])}')
    if cover:
        c = np.mean(cover, 0)
        log(f'  coverage: share of the first {len(cover)} skies of (b) whose 5th to 95th range ({args.nboot} resamples, a, w and e1 refitted) holds 1 (0.90 nominal, s.e. '
            f'{np.sqrt(0.09/len(cover)):.3f}): ' + '; '.join(f'{k} ' + ' | '.join(f'{x:.2f}' for x in c[y]) for y, k in enumerate(OBJ)))
    # ---- S2
    log('')
    log('S2, THE EDGE: fall of the least chi-square from e1 = 0.95 to the best e1 on the skies of (b), median, 95th percentile; POWER = share of the skies of (c) above it, truth 0.80, '
        f'truth 0.60; of the skies of (f). The reading is made where the power at 0.80 is at least {POWER_MIN:.2f}; ' + ' | '.join(BINS))
    fall = {(t, k): R[t, k, 'all'][:, :, I0] - R[t, k, 'all'].min(2) for t in ('b', 'c80', 'c60', 'f') for k in OBJ}
    p95, p3, power = {}, {}, {}
    for k in OBJ:
        p95[k] = np.percentile(fall['b', k], 95, axis=0)
        power[k] = np.mean(fall['c80', k] > p95[k], 0)
        log(f'  {k:>4s}: ' + ' | '.join(f'{np.median(fall["b", k][:, s]):.2f}, {p95[k][s]:.2f}; ' + ', '.join(f'{np.mean(fall[t, k][:, s] > p95[k][s]):.3f}' for t in ('c80', 'c60', 'f'))
            for s in range(4)))
    for k in OBJ:
        for s in CLOSER:
            log(f'  EDGE READING {k} {BINS[s]}: power {power[k][s]:.3f} => {"MADE" if power[k][s] >= POWER_MIN else "NOT MADE"}' + (' (no reading was fixed for the WB5 pairs alone)' if k == 'wb5' else ''))
    f = [fall['b', k][:, s] > p95[k][s] for k in ('both', 'p1') for s in CLOSER if power[k][s] >= POWER_MIN]
    log(f'  at least one of the {len(f)} edge readings that are made fires on the skies of (b) in {np.mean(np.any(f, 0)) if f else 0:.3f}')
    log('S2, THE FORM: total, counts\' term, medians\' term at the best three-parameter fit, 95th percentiles on the skies of (b); share of skies with all three below: of (b), (c) 0.80, '
        '(c) 0.60, (e), (f); of (c) 0.80, (c) 0.60, (f) with the two-part fit against its own percentiles')
    for k in OBJ:
        p3[k], p2 = (np.percentile(R['b', k, t], 95, axis=0) for t in ('t3', 't2'))
        log(f'  {k:>4s}: ' + ' | '.join(', '.join(f'{x:.2f}' for x in p3[k][s]) + '; ' + ', '.join(f'{np.mean((R[t, k, "t3"][:, s] < p3[k][s]).all(1)):.3f}' for t in ('b', 'c80', 'c60', 'e', 'f'))
            + '; ' + ', '.join(f'{np.mean((R[t, k, "t2"][:, s] < p2[s]).all(1)):.3f}' for t in ('c80', 'c60', 'f')) for s in range(4)))
    f = [~(R['b', k, 't3'][:, s] < p3[k][s]).all(1) for k in OBJ for s in range(3)]
    log(f'  at least one of the nine readings of the form (three objects, three closer bins) refuses the true form of (b) in {np.mean(np.any(f, 0)):.3f}')
    # ---- (d)
    log('')
    log(f'GATE (d), S3: difference of w, part 1 minus part 2, on {ns} skies of (b): mean, scatter (s.e. of the scatter), the smallest difference that makes a lead in one '
        'sample alone (3 scatters); (c) scatter on the skies of (c) 0.80; skies left out for an empty cell')
    d = {t: R[t, 's3'][..., 0, 1] - R[t, 's3'][..., 1, 1] for t in ('b', 'c80', 'p3')}
    sd, mean = np.nanstd(d['b'], 0, ddof=1), np.nanmean(d['b'], 0)
    sdc, bad = np.nanstd(d['c80'], 0, ddof=1), np.isnan(d['b']).sum(0)
    for s in CLOSER:
        for y, t in enumerate(PROPS):
            log(f'  {BINS[s]:>9s}, {t:>27s}: ' + ' | '.join(f'{nm} {mean[x, s, y]:+.4f}, {sd[x, s, y]:.4f} ({sd[x, s, y]/np.sqrt(2*(ns - 1)):.4f}), {3*sd[x, s, y]:.3f}; (c) '
                f'{sdc[x, s, y]:.4f}; {bad[x, s, y]}' for x, nm in enumerate(NAMES)))
    rate = {}
    for t, txt in (('b', 'no property carries information'), ('c80', 'the same, w = 0.16 and e1 = 0.80 in the truth, scatters of (b); information')):
        L = leads(d[t], sd)
        rate[t] = np.mean(L.any(2), 0).tolist() + [float(np.mean(L.any((1, 2))))]
        log(f'  LEADS on the skies of ({t}) ({txt}): one property, mean over the {NP}, {BINS[0]} {L[:, 0].mean():.4f}, {BINS[1]} {L[:, 1].mean():.4f}; at least one of {NP}, {BINS[0]} '
            f'{rate[t][0]:.3f}, {BINS[1]} {rate[t][1]:.3f}, either bin {rate[t][2]:.3f}; by property ' + ' | '.join(f'{BINS[s]} ' + ', '.join(f'{x:.3f}' for x in L[:, s].mean(0)) for s in CLOSER))
    L = leads(d['p3'], sd)
    log(f'  POWER of S3 (information): skies with w = 0.20 in the nearer and 0.00 in the farther half of each bin, both samples: "{PROPS[PSPLIT]}" is a lead in '
        + ', '.join(f'{BINS[s]} {np.mean(L[:, s, PSPLIT]):.3f}' for s in CLOSER) + '; mean difference ' + ', '.join(
            f'{nm} {BINS[s]} {np.nanmean(d["p3"][:, x, s, PSPLIT]):+.3f}' for x, nm in enumerate(NAMES) for s in CLOSER) + '; other properties that lead on the same skies: '
        + ' | '.join(f'{BINS[s]} ' + ', '.join(f'{t} {np.mean(L[:, s, y]):.2f}' for y, t in enumerate(PROPS) if y != PSPLIT) for s in CLOSER))
    d4 = {t: v[..., 0] - v[..., 1] for t, v in s4.items()}
    s4m, s4s = np.nanmean(d4['b'], 0), np.nanstd(d4['b'], 0, ddof=1)
    log(f'GATE (d), S4: w of the paper\'s pairs minus w of the weighted WB5 pairs, truth of (b), {ns} skies with the pairs drawn anew: mean, scatter (s.e.); |difference| > 2 scatters:')
    for y in (0, 1):
        for s in CLOSER:
            log(f'  {SCHEMES[y]:>21s}, {BINS[s]:>9s}: {s4m[y, s]:+.4f}, {s4s[y, s]:.4f} ({s4s[y, s]/np.sqrt(2*(ns - 1)):.4f}); mean w weighted {np.nanmean(s4["b"][:, y, s, 1]):.4f}; fires in '
                f'{np.mean(np.abs(d4["b"][:, y, s]) > 2*s4s[y, s]):.3f}; POWER (information), truth w = 0.16 (paper\'s) and 0.08 (WB5): fires in {np.mean(np.abs(d4["p4"][:, y, s]) > 2*s4s[y, s]):.3f}')
        log(f'  {SCHEMES[y]:>21s}, either bin: {np.mean((np.abs(d4["b"][:, y]) > 2*s4s[y]).any(1)):.3f}')
    log(f'  either weighting, either bin: {np.mean((np.abs(d4["b"]) > 2*s4s).any((1, 2))):.3f}')
    # ---- S1, S6
    log('')
    log('S1: scatter of the residual of each cell after the two-part fit, skies of (b), in the units of S1 (1 without a fit); 0-15 | ... | 75-90 degrees')
    for k in OBJ:
        log(f'  {k:>4s}: ' + '; '.join(f'{BINS[s]} ' + ', '.join(f'{x:.2f}' for x in R['b', k, 'res'][:, s].std(0, ddof=1)) for s in range(4)))
    log('')
    log(f'S6, simulated skies only: ln median v~ of a bin; companions at 1, 2, 4 times the matched share on the skies of step K (index {J.COMMON}, seeds of its record); shift = minus the '
        'same skies without companions, mean (s.e.); excess = minus the two-part reference fitted on each sky, mean (scatter); kicks only, no companion mass; ' + ' | '.join(BINS))
    for k in OBJ:
        log(f'  {k:>4s}: excess, skies of (b) {ms(R["b", k, "exc"], "+.4f")}; without companions {ms(R["x0", k, "exc"], "+.4f")}')
        for m in TIMES:
            v = R[f'x{m}', k, 'lev'] - R['x0', k, 'lev']
            log(f'        x{m}: shift ' + ' | '.join(f'{a:+.4f} ({b:.4f})' for a, b in zip(v.mean(0), v.std(0, ddof=1)/np.sqrt(ns))) + f'; excess {ms(R[f"x{m}", k, "exc"], "+.4f")}')
    log('')

    def rec(key, v):
        log('REC ' + json.dumps([key, np.round(np.asarray(v, float), 6).tolist()]))
    for k in OBJ:
        for key in ('num', 'exc'):
            rec(f'{k} {key}', [R['b', k, key].mean(0), R['b', k, key].std(0, ddof=1)])
        rec(f'{k} res', R['b', k, 'res'].std(0, ddof=1))
        rec(f'{k} fall95', p95[k])
        rec(f'{k} power', power[k])
        rec(f'{k} form95', p3[k])
        rec(f'{k} shift', [(R[f'x{m}', k, 'lev'] - R['x0', k, 'lev']).mean(0) for m in TIMES])
        rec(f'{k} compexc', [R[f'x{m}', k, 'exc'].mean(0) for m in (0,) + TIMES])
    rec('s3 mean', mean)
    rec('s3 sd', sd)
    rec('s3 rate', rate['b'])
    rec('s4', [s4m, s4s])
    log(f'S GATE identity: {"PASS" if ida else "FAILED"}')
    for b in WIDE:
        log(f'S GATE {BINS[b]}: {"PASS" if okn[b] else "FAILED"}')
    log(f'GATES SUMMARY: identity {"PASS" if ida else "FAILED"}; number ' + '; '.join(f'{BINS[b]} {"PASS" if okn[b] else "FAILED (" + ", ".join(why[b]) + ")"}' for b in WIDE)
        + f'; false leads of S3 {rate["b"][0]:.3f}, {rate["b"][1]:.3f}, either bin {rate["b"][2]:.3f}; gates {time.time() - t0:.0f} s')


class Record:
    """the gates record of this version of the program"""
    def __init__(self):
        if not os.path.exists(OUT['gates']):
            raise Stop('gates record data/dr4_wx_share_gates.txt absent; run mode gates first')
        L = open(OUT['gates'], encoding='ascii').read().splitlines()
        sha = [x.split()[-1] for x in L if x.startswith('program calcs/dr4_wx_share.py SHA-256')]
        self.summ = [x for x in L if x.startswith('GATES SUMMARY')]
        if sha[:1] != [WXR.sha256(os.path.abspath(__file__))] or not self.summ:
            raise Stop('the gates record is incomplete or was made by another version of the program; run mode gates again')
        g = {x[7:].split(': ')[0]: x.endswith('PASS') for x in L if x.startswith('S GATE ')}
        if not g['identity']:
            raise Stop('gate (a) FAILED in the gates record')
        self.ok = {b: g[BINS[b]] for b in WIDE}
        self.r = {a[0]: np.array(a[1]) for a in (json.loads(x[4:]) for x in L if x.startswith('REC '))}


# ------------------------------------------------------------------ sky
def block(path):
    """the lines of step F's record on all pairs: fits, medians by angle, numbers"""
    L = open(path, encoding='ascii').read().splitlines()
    a = next(i for i, x in enumerate(L) if x.startswith('F1 AND F2'))
    return L[a + 1:next(i for i in range(a, len(L)) if L[i].startswith('  (done at'))]


def sky(args, log, simulated):
    t0 = time.time()
    tag = 'SIMULATED SKY, NOT DATA' if simulated else 'REAL SKY'
    R, RF0 = Record(), FM.Record()
    log(f'gates record data/dr4_wx_share_gates.txt (this version of the program): {R.summ[-1]}')
    Dc = M.load_samples(not simulated, log)
    p1 = X.P1(not simulated, log, names=('main',), cat=False)
    S4 = p1.S['rv4']['main']
    if simulated:                                         # the sky of data/dr4_wx_form_skytest.txt
        sim = M.Simulator(Dc)
        coff = M.common_offset(Dc)
        sim.Q['p1']['has_rv4'] = Dc['p1'].Pm['has_rv4'].astype(bool)
        with X.rv4_mode():
            sim.sky('p1', [4242], alpha=M.ALPHA_P1, comp=0.10)
        s4 = (Dc['p1'].ln + coff['p1'], Dc['p1'].gam)
        sim.sky('wb5', [4242], alpha=M.ALPHA_TRUE, comp=0.10)
        w5 = (Dc['wb5'].ln + coff['wb5'], Dc['wb5'].gam)
        log('SIMULATED: the sky of data/dr4_wx_form_skytest.txt (seed 4242), power laws in the truth, companions 0.10; property (11) and S7 from further simulated draws')
    else:
        P = p1.P['rv4']
        s4 = (np.log(np.asarray(P['vt'], float)[S4.rows]), np.asarray(P['gam'], float)[S4.rows])
        w5 = Dc['wb5'].sky
    if not all(np.all(np.isfinite(x)) for x in s4 + tuple(w5)):
        raise Stop('non-finite velocities')
    Dc['wb5'].set_sky(*w5)
    S4.set_sky(*s4)
    D = {'wb5': Dc['wb5'], 'p1': S4}
    q = FM.make(D, 'all')
    q.set()
    # ---- identity
    src = 'dr4_wx_form_skytest.txt' if simulated else 'dr4_wx_form_sky.txt'
    log('')
    log(f'GATE (a) [{tag}]: the fits (with their resamples), medians by angle and numbers of step F made again with the tables of e1 = 0.95 of this program, line by line against '
        f'data/{src}; the run stops here if a line fails')
    Z = Step(D, q, [b for b in WIDE if RF0.ok[b]])
    log(f'  (tables {time.time() - t0:.0f} s)')
    bs = M.Counts(args.nboot)
    C = FM.gpu_counts(bs, q)
    Z.sky(C)
    got = []
    fitF, numF = FM.analyse(q, Z.F0, C, bs, RF0, got.append, 'all pairs')
    want = block(os.path.join(DATA, src))
    same = [a == b for a, b in zip(got, want)]
    good = len(got) == len(want) and all(same)
    for i, x in enumerate(want):
        if ': a ' in x or 'number, form' in x:
            log(f'  {"PASS" if i < len(same) and same[i] else "FAIL"} {x.strip().split(" | w = 0")[0]}')
    log(f'  lines equal character by character: {sum(same)} of {len(want)}  {"PASS" if good else "FAIL"}')
    if not good:
        raise Stop('the identity failed; no new number was computed')
    # ---- S1
    ang = '0-15 | 15-30 | 30-45 | 45-60 | 60-75 | 75-90 degrees'
    log('')
    log(f'S1 [{tag}]: COUNTS BY CELL OF THE FOLDED ANGLE, two-part fit of step F: count / expected (residual over its multinomial scatter) [scatter of that residual on the skies of '
        f'gate (b)]; {ang}')
    two = {(k, s): (fitF[k, s]['free']['i'], fitF[k, s]['free']['j']) for k in OBJ for s in range(4)}
    for k in OBJ:
        for s in range(4):
            n, e, r = Z.cells(k, s, two[k, s])
            log(f'  {k:>4s} {BINS[s]:>9s}: ' + ' | '.join(f'{a:.0f} / {b:.1f} ({c:+.2f}) [{d:.2f}]' for a, b, c, d in zip(n, e, r, R.r[f'{k} res'][s])))
    # ---- S2
    t = time.time()
    Z.set_boot(bs, C, skip=(I0,))
    RF = Z.refit()
    log('')
    log(f'S2 [{tag}]: THE LOWER EDGE OF THE SHARE\'S WINDOW; at each e1 the best a, w; total = counts\' term + medians\' term; * = the best e1; then the share of {args.nboot} resamples in '
        f'which each e1 is the best (w = 0 counted at 0.95) ({time.time() - t:.0f} s)')
    f3 = Z.quick()
    best = {k: (e, f[e]['i'], f[e]['j']) for k, (e, f) in f3.items()}
    for k in OBJ:
        log(f'  {LAB[k]}')
        for s in range(4):
            e, f = f3[k, s]
            g = Z.F[e].fit(k, s)['free']
            log(f'    {BINS[s]:>9s}: ' + ' | '.join(f'{"*" if x == e else ""}{E1[x]:.2f}: {y["a"]:.1f}, {y["w"]:.2f}; {y["total"]:.2f} = {y["counts"]:.2f} + {y["medians"]:.2f}'
                for x, y in enumerate(f)))
            log(f'               fall {f[I0]["total"] - f[e]["total"]:.2f} (95th {R.r[f"{k} fall95"][s]:.2f}); at the best e1 a {g["ra"][0]:.1f}-{g["ra"][1]:.1f}, w {g["rw"][0]:.2f}-{g["rw"][1]:.2f} '
                f'(half-unit ranges), Pearson {g["chi"]:.1f}; resamples ' + ', '.join(f'{E1[x]:.2f} {np.mean(RF[k, s][:, 0] == x):.3f}' for x in range(6)))
    # ---- S3
    ch = Change(D, not simulated)
    if simulated:
        sm = sampler(D)
        ch.attach(sm)
        for nm in NAMES:
            with ch.record(nm):
                draw_sky(sm, D[nm], 4244, 0, TWO, edge_spec(0.95))
    dn = {nm: ch.norm(nm) if simulated else ch.measured(nm) for nm in NAMES}
    H = Parts({nm: View(q.S[nm], [x for s in CLOSER for x in ch.split(nm, D[nm].pos[s], dn[nm])]) for nm in NAMES})
    H.sky(C)
    v = Z.s3()
    HH = Z.H + [H]
    log('')
    log(f'S3 [{tag}]: THE TWO-PART FIT IN THE PARTS OF EACH CLOSER BIN; a, w; counts\' term + medians\' term; counts (residuals as in S1), {ang}; difference of w over its scatter on the '
        'skies of gate (b) (mean there)')
    for x, nm in enumerate(NAMES):
        for s in CLOSER:
            for part in (0, 1):
                v[x, s, ND, part] = H.free(nm, 2*s + part)
    dw, m3, sd3 = v[..., 0, 1] - v[..., 1, 1], R.r['s3 mean'], R.r['s3 sd']
    for s in CLOSER:
        for y, t in enumerate(PROPS):
            for x, nm in enumerate(NAMES):
                log(f'  {BINS[s]:>9s}, {t}, {nm}: difference {dw[x, s, y]:+.2f}, scatter {sd3[x, s, y]:.4f} (mean {m3[x, s, y]:+.4f}): {dw[x, s, y]/sd3[x, s, y]:+.2f}')
                for part in (0, 1):
                    u = v[x, s, y, part]
                    head = f'      part {part + 1}, n {len(HH[y].q.S[nm].pos[2*s + part]):5d}: '
                    HH[y].free(nm, 2*s + part)
                    if HH[y].at is None:
                        log(head + 'not fitted: an empty cell of angle')
                        continue
                    n, r = HH[y].resid(nm, 2*s + part)
                    log(head + f'{u[0]:.1f}, {u[1]:.2f}; {u[2]:.1f} + {u[3]:.1f}; ' + ' | '.join(f'{a:.0f} ({b:+.2f})' for a, b in zip(n, r)))
    # ---- S4
    log('')
    log(f'S4 [{tag}]: THE TWO SAMPLES AT EQUAL COMPOSITION; a, w; counts\' term + medians\' term; cells: thirds of the first property by thirds of distance')
    W4, f4 = s4_parts(D, s4_view(D))
    W4.sky(C)
    d4, (m4, sd4) = np.empty((2, 2)), R.r['s4']
    for y in (0, 1):
        for s in CLOSER:
            f, n, ed = f4[2*y + s]
            a, b, c = W4.free('p1', s), W4.free('wb5', 2*y + s), [f3['wb5', s][1][I0][x] for x in ('a', 'w', 'counts', 'medians')]
            d4[y, s] = a[1] - b[1]
            log(f'  {SCHEMES[y]}, {BINS[s]}: ' + ' | '.join(f'{t} {x[0]:.1f}, {x[1]:.2f}; {x[2]:.1f} + {x[3]:.1f}' for t, x in (('the paper\'s pairs', a), ('WB5 weighted', b), ('WB5 unweighted', c)))
                + f'; difference {d4[y, s]:+.2f}, scatter {sd4[y, s]:.4f} (mean {m4[y, s]:+.4f}): {d4[y, s]/sd4[y, s]:+.2f}')
            log(f'      pairs per cell WB5 {n[0].astype(int).tolist()}, the paper\'s {n[1].astype(int).tolist()}; edges {np.round(ed[0], 3).tolist()}, {np.round(ed[1], 1).tolist()} pc; largest '
                f'weight {f.max():.2f}; effective number {neff(f):.0f} of {len(f)}')
    # ---- S5
    log('')
    log(f'S5 [{tag}]: THE NUMBER OF STEP R, reference of the best three-parameter form of the close and of the wide bin; [5th, 95th] of {args.nboot} resamples with a, w and e1 refitted; '
        'columns ' + ' | '.join(BINS[b] for b in READ5))
    num = {}
    for k in OBJ:
        bk, cells = [best[k, s] for s in range(4)], []
        for b in READ5:
            if not R.ok[b]:
                cells.append('not read: gate failed')
                continue
            num[k, b] = Z.number(k, b, bk), Z.number_boot(k, b, RF)
            cells.append(f'{num[k, b][0]:.4f} {J.pct(num[k, b][1])} (step F {numF[k, b][0]:.4f} {J.pct(numF[k, b][1])})')
        log(f'  {LAB[k] if k != "both" else "both as one, matched in mass and distance"}; a, w, e1 ' + ' | '.join(f'{AS[i]:.1f}, {WS[j]:.2f}, {E1[e]:.2f}' for e, i, j in bk[:3]))
        log('    ' + ' | '.join(cells))
    # ---- S6
    log('')
    log(f'S6 [{tag}]: THE LEVEL, A DESCRIPTION; ln median v~ of all pairs of a bin minus the reference of step F; [mean, scatter on the skies of gate (b)]; ' + ' | '.join(BINS))
    for k in OBJ:
        m, sc = R.r[f'{k} exc']
        log(f'  {k:>4s}: ' + ' | '.join(f'{Z.level(k, s) - Z.ref_median(k, s, two[k, s]):+.4f} [{m[s]:+.4f}, {sc[s]:.4f}]' for s in range(4)))
    log('  simulated skies (gates record): mean shift of ln median v~ by unseen companions at 1, 2, 4 times the matched share against the same skies without; the mean excess over the '
        'fitted reference at 0, 1, 2, 4 times')
    for k in OBJ:
        a, c = R.r[f'{k} shift'], R.r[f'{k} compexc']
        log(f'  {k:>4s}: ' + ' | '.join(', '.join(f'{x:+.4f}' for x in a[:, s]) + '; ' + ', '.join(f'{x:+.4f}' for x in c[:, s]) for s in range(4)))
    # ---- S7
    log('')
    log(f'S7 [{tag}]: THE SAME IN THE EDR3 MOTIONS, A DESCRIPTION WITHOUT GATES; reference of dr4_wx_e3 (the paper\'s pairs with the catalogue\'s radial velocities, as in step X); a, w; '
        f'total = counts\' term + medians\' term; count / expected (residual), DR4 residual of S1 behind the stroke; {ang}')
    De = e3_samples(lambda x: None)
    if simulated:
        sm = sampler(De)
        with E3.e3_mode():
            e7 = {nm: draw_sky(sm, De[nm], 4245, 0, TWO, edge_spec(0.95)) for nm in NAMES}
    else:
        e7 = e3_measured(De)
    if not all(np.isfinite(x).all() for v_ in e7.values() for x in v_):
        raise Stop('non-finite EDR3 velocities')
    H7 = e3_sky(De, e7, C)
    for nm in NAMES:
        for s in CLOSER:
            u = H7.free(nm, s)
            n, r = H7.resid(nm, s)
            p = np.exp(H7.lp[nm, s][H7.at])*n.sum()
            r4 = Z.cells(nm, s, two[nm, s])[2]
            log(f'  {nm:>4s} {BINS[s]:>9s}: {u[0]:.1f}, {u[1]:.2f}; {u[2] + u[3]:.1f} = {u[2]:.1f} + {u[3]:.1f}; ' + ' | '.join(f'{a:.0f} / {b:.1f} ({c:+.2f} / {d:+.2f})' for a, b, c, d in zip(n, p, r, r4)))
    # ---- readings
    log('')
    log(f'READINGS OF S [{tag}]')
    log(f'  S2, the edge (made where the power of gate (c) at 0.80 is at least {POWER_MIN:.2f})')
    for k in ('both', 'p1'):
        for s in CLOSER:
            e, f = f3[k, s]
            fl, lim, pw = f[I0]['total'] - f[e]['total'], R.r[f'{k} fall95'][s], R.r[f'{k} power'][s]
            log(f'    {k:>4s} {BINS[s]:>9s}: power {pw:.3f}; fall {fl:.2f}, 95th {lim:.2f} => ' + ('"the edge of the window cannot be determined at this number of pairs"' if pw < POWER_MIN else
                f'"a window that begins {"below" if e < I0 else "above"} 0.95 is preferred"' if fl > lim else '"no other edge is preferred to 0.95"'))
    log('  S2, the form with a free edge, against the 95th percentiles on the skies of gate (b)')
    valid = {}
    for k in OBJ:
        for s in range(3):
            e, f = f3[k, s]
            x, lim = [f[e][y] for y in TERMS], R.r[f'{k} form95'][s]
            bad = [y for y, a, b in zip(TERMS, x, lim) if not a < b]
            valid[k, s] = not bad
            log(f'    {k:>4s} {BINS[s]:>9s}: ' + ', '.join(f'{y} {a:.2f} (95th {b:.2f})' for y, a, b in zip(TERMS, x, lim)) + ' => ' + (
                '"no discrepancy is detected"' if not bad else f'"the form with a free edge does not describe this bin": {", ".join(bad)}'))
    log(f'  S3, leads (more than 3 scatters in one sample, or more than 2 with one sign in both); by chance at least one of {NP} in '
        + ', '.join(f'{BINS[s]} {R.r["s3 rate"][s]:.3f}' for s in CLOSER) + f', either bin {R.r["s3 rate"][2]:.3f}')
    L = leads(dw, sd3)
    for s in CLOSER:
        log(f'    {BINS[s]:>9s}: ' + ('; '.join(f'"{PROPS[y]}" (wb5 {dw[0, s, y]/sd3[0, s, y]:+.2f}, p1 {dw[1, s, y]/sd3[1, s, y]:+.2f})' for y in range(NP) if L[s, y]) or 'no lead'))
    log('  S4')
    for y in (0, 1):
        for s in CLOSER:
            log(f'    {SCHEMES[y]}, {BINS[s]}: difference {d4[y, s]:+.2f}, twice the scatter {2*sd4[y, s]:.3f} => ' + ('"the two samples differ in the share at equal composition"'
                if abs(d4[y, s]) > 2*sd4[y, s] else f'"no difference is seen at equal composition" (scatter {sd4[y, s]:.4f})'))
    log('  S5')
    for k in OBJ:
        m, sc = R.r[f'{k} num']
        for b in READ5:
            if (k, b) not in num:
                log(f'    {k:>4s} {BINS[b]:>9s}: not read: gate failed')
                continue
            x, r = num[k, b]
            z = (x - m[b - 1])/sc[b - 1]
            note = [BINS[s] for s in (0, b) if not valid[k, s]]
            log(f'    {k:>4s} {BINS[b]:>9s}: {x:.4f} {J.pct(r)}; skies of (b): mean {m[b - 1]:.4f}, scatter {sc[b - 1]:.4f}; distance {z:+.2f} scatters => '
                + ('it does not differ from 1' if abs(z) <= 2 else f'it differs from 1, {"above" if z > 0 else "below"}') + (f'; it rests on a form that does not describe: {", ".join(note)}' if note else ''))
    log('  No verdict on a law of gravity is drawn.')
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
    ap.add_argument('--ncover', type=int, default=100, help='skies of gate (b) on which the range of the number is formed')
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
            FM.Record()
            block(os.path.join(DATA, 'dr4_wx_form_sky.txt'))
        except Stop as e:
            raise SystemExit(f'STOP: {e}')
        cp.zeros(1).sum().item()                          # and a GPU that does not answer
        with open(MARK, 'a', encoding='ascii', newline='\n') as f:
            f.write(f'real run of calcs/dr4_wx_share.py started {WXR.utcnow()}\n')
    lines, t = [], time.time()

    def log(s):
        print(s, flush=True)
        lines.append(s)
    log(f'dr4_wx_share.py mode {args.mode}{" --synthetic" if args.synthetic else ""}{" --after-stop" if args.after_stop else ""}; started {WXR.utcnow()} '
        '(UTC, from the clock)')
    log(f'program calcs/dr4_wx_share.py SHA-256 {WXR.sha256(os.path.abspath(__file__))}')
    for f in ('form', 'uneq', 'rad', 'idx', 'read', 'common', 'e3', 'match', 'p1pairs', 'noise'):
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
