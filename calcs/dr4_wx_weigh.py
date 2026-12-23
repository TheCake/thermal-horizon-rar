"""WX looks, step W: can the photometric masses do it? The wide pairs against close pairs balanced to the
same kinds of stars (DR4-OPEN-READ.md, thirty-fourth and thirty-fifth dated additions). Descriptive; no test, no letter,
no archive query.

IMPORTS calcs/dr4_wx_height.py (step P) and through it dr4_wx_jeans.py (step Q), dr4_wx_form.py,
dr4_wx_match.py, dr4_wx_read.py and the earlier programs, unchanged. Needs the GPU (cupy).

Modes (repository root):
  py -X utf8 calcs/dr4_wx_weigh.py selftest    unit checks
  py -X utf8 calcs/dr4_wx_weigh.py gates       W0 and reading R0 (photometry), the simulated skies (a) to (e), (g), (h)
  py -X utf8 calcs/dr4_wx_weigh.py skytest     the code path of `sky` on simulated velocities (or: sky --synthetic)
  py -X utf8 calcs/dr4_wx_weigh.py sky         THE REAL READ (once, after publication; reads the gates record)
Every mode but `sky` without --synthetic removes the measured velocities at loading (relative
velocities, proper motions, radial velocities). Photometry, parallax, ruwe and positions are used in all.
A real run leaves data/dr4_wx_weigh_sky_started.txt while it runs and, if it does not complete,
data/dr4_wx_weigh_sky_stopped_<time>.txt; either blocks a further real run unless --after-stop.

Definitions beyond the plan.
 Level of a set of pairs with weights w: (sum of w q / sum of w), pairs with u <= 2, over (sum of w times
 the reference / sum of w times its weights), all pairs of the set. With w = 1 this is the level of step P
 exactly. c_i in a composition is the pair's reference sum over its draws with u <= 2; the draws have
 weights that add up to 1 in a pair and depend on the form of the eccentricities: the one fitted on the
 full samples on a sky, the two-part truth of step Q where no velocity exists (W0 in the gates).
 The trim u <= 2 stays in units of the photometric masses; only W5 uses corrected speeds.
 Fifths of M_G: 20th to 80th percentiles of all stars of the clean close pairs of both samples, held
 fixed in resamples and skies; a star exactly at an edge goes to the fainter fifth.
 delta: a star without a valid colour, or with a colour beyond the ridge (BP-RP 0.390 to 3.577), has no
 height and enters with 0; one more than 1.2 mag above or below the ridge ("outside" in step P for that
 reason) enters with -1.2 or +1.2.
 Fifteen kinds of W0: fifth of M_G times above / on / below the ridge (0.4 mag). Of the stars outside,
 those more than 1.2 mag above count as above, those more than 1.2 mag below as below, those without a
 height as on the ridge. The largest ratio over the box of values is at a corner where a kind has the
 high value if its share in the wide bin over its share in the close bin exceeds a threshold; the
 sixteen corners of that form are tried, which is exact. In class A only five kinds occur.
 Balance: the five shares add up to 1, so the first is left out; theta minimises the convex function
 ln sum c_i exp(theta . (X_i - target)) by Newton steps on standardised numbers, each step limited to a
 change of 3 in the exponent; solved when all compositions agree to 1e-9 of their spread. No solution
 in 60 steps counts as "no weights exist". Resamples without weights are left out of a range and counted.
 The effective number of a resample is not used; that of the point is printed.
 Both samples as one: Gamma is the number of step P (anchor matched in nine cells of mass and
 distance); Gamma_bal uses all wide pairs and the balanced close pairs, no cells.
 Resamples: the 2,000 of steps Q and P (per full sample).
 W3: c_i of the fit is the mean of the reference draws. Factors are required to be positive: a_k + b x +
 e x^2 >= 0.05 for x from -1.2 to 1.2 (steps of 0.05) in every fifth; where plain least squares
 breaks this, the least-squares problem with these inequalities is solved (Lawson and Hanson). A pair
 above the trim has no q and is not in the fit. For both as one the predicted level of the close bin is
 that of the matched anchor.
 W4: thirds have their edges from the three closer bins of both samples together (as in step P), so
 that a part holds the same stars in every sample; quarters of ruwe are each sample's own. A part under
 100 pairs in a bin: its count only.
 W6: a trim T replaces 2 in the sums of the sky, of the reference and in the c_i that weigh the composition.
 A trim is printed on the sky for a bin, sample and class if Gamma and Gamma_bal both keep the marks of (a).
 W7: counts of u as observed. The kicks of (g) and (h) are dealt to pairs at random, by bin, without regard
 to the kind of star; a share is that before the catalogue's cut, which removes some of the kicked pairs.
 (g): the skies of dr4_wx_jeans.py gates "companions x1" (seed 9800, one power law with its share, shares
 of step K), the reference fitted on every sky. (h): the orbits of (a), fewer skies.
 W5: every pair with u / sqrt(G_i) in the band, also one above 2 in photometric units.
 Skies of (c): the companions of step P's case b2, each star's true mass multiplied by the law of (b) at
 its simulated height; both signs. 20 to 50 kAU is not read (its gates of steps Q and P failed).
 Marks of (a): a bin and sample is read if all four hold (class A and all pairs, speeds x 1 and x 1.05).
 "It lies above
 what that share gives" (R1b) is wrong on (a) and (b) and is judged like the sentences of R1; "below" is right
 there and is not gated. A sentence is read if made in at most 0.05 of the skies of (a) and of each of the two cases of (b).
"""
import argparse
import itertools
import json
import os
import re
import sys
import tempfile
import textwrap
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import dr4_wx_height as P     # noqa: E402
import dr4_wx_jeans as JN     # noqa: E402
import dr4_wx_form as FM      # noqa: E402
import dr4_wx_rad as J        # noqa: E402
import dr4_wx_idx as X        # noqa: E402
import dr4_wx_match as M      # noqa: E402
import dr4_wx_read as WXR     # noqa: E402
import cupy as cp             # noqa: E402

NAMES, BINS, OBJ, SHORT, DATA = P.NAMES, P.BINS, P.OBJ, P.SHORT, P.DATA
WIDE, READ = (1, 2, 3), (1, 2)
OUT = {k: os.path.join(DATA, f'dr4_wx_weigh_{k}.txt') for k in ('selftest', 'gates', 'sky', 'skytest')}
MARK = os.path.join(DATA, 'dr4_wx_weigh_sky_started.txt')
STOPPED = 'dr4_wx_weigh_sky_stopped'
Stop, LAM, MU, TWO, NC, NMIN, FAST = P.Stop, P.LAM, P.MU, P.TWO, P.NC, P.NMIN, P.FAST
KX = 7                                                    # five shares of mass, delta, delta^2
NCOL = 5 + KX                                             # q, kept, reference, its weight, 1, reference x numbers
UNIT = np.array([1.0]*5 + [0.0]*2)
SETS = ('A', 'all')
STXT = {'A': 'class A', 'all': 'all pairs'}
FIFTH = ('1st', '2nd', '3rd', '4th', '5th')
KIND = ('above', 'on', 'below')
FLOOR = 0.05
GRID = np.linspace(-1.2, 1.2, 49)
CONS = np.array([[*(np.arange(5) == k)*1.0, x, x*x] for k in range(5) for x in GRID])
PAPER_X = 1.0622                                          # the paper's class A at 2 to 6 kAU, step P
# tag, factor on the speeds of the wide pairs, sign of the mass law or None, companions, factor on the paper's pairs at 2-6 kAU alone
CASES = (('a', 1.0, None, False, 1.0), ('a x1.05', 1.05, None, False, 1.0), ('b+', 1.0, 1, False, 1.0), ('b+ x1.05', 1.05, 1, False, 1.0), ('b-', 1.0, -1, False, 1.0),
         ('b- x1.05', 1.05, -1, False, 1.0), ('c+', 1.0, 1, True, 1.0), ('c-', 1.0, -1, True, 1.0), ('paper x1.05', 1.0, None, False, 1.05))
NEWTON = ('a', 'b+', 'b-')
TRIM = (1.0, 1.2, 1.414)                                  # beside 2.0, the trim of every other part
SHARES = (0.03, 0.05, 0.10)
LAWS = (('step K', WXR.KICK_MAIN), ('log-normal', WXR.KICK_LN))
SENT = ('R1 excess', 'R1 deficit', 'R1 lowers', 'R1 raises', 'R2 differ', 'R1b above') + tuple(f'R3 {w} {BINS[b]}' for b in READ for w in ('excess', 'deficit'))


# ------------------------------------------------------------------ kinds of stars
def held(d, why):
    """height held within -1.2 and 1.2; 0 for a star without colour or with a colour beyond the ridge"""
    return np.where((why == 1) | (why == 2), 0.0, np.clip(np.nan_to_num(d, nan=0.0), -P.FAR, P.FAR))


def law(mg, d, sign):
    """true over photometric mass of a star on the skies of (b)"""
    return np.exp(-0.3*d)*(1 + sign*0.08*(mg - 6.5))


def extreme(sw, sc, lo, hi):
    """largest sum(sw g)/sum(sc g) for g in [lo, hi] per kind; sw, sc shares"""
    with np.errstate(divide='ignore', invalid='ignore'):
        o = np.argsort(-np.where(sc > 0, sw/sc, np.where(sw > 0, np.inf, 1.0)), kind='stable')
    best = 0.0
    for n in range(len(o) + 1):
        g = np.full(len(o), lo)
        g[o[:n]] = hi
        best = max(best, (sw @ g)/(sc @ g))
    return best


# ------------------------------------------------------------------ the balance
def balance(Z, r, t, W=None, maxit=60, mem=None):
    """exponents e_i = theta . Z_i (up to a constant) of the weights that bring the r-weighted means of Z to t.
    Z (n, K), r (n,), t (K,) -> (e (n,) or None). With W (resamples, n) on the GPU and t (resamples, K) -> (weights W exp(e), solved).
    mem: a dictionary that keeps the numbers of an unchanged Z and the last solution as a starting point"""
    one = W is None
    xp = np if one else cp
    m, sd = Z.mean(0), Z.std(0)
    if np.any(sd == 0):                                   # a number that does not vary among the close pairs
        c = sd == 0
        if np.max(np.abs(np.atleast_2d(t)[:, c] - m[c])) > 1e-9:
            return None if one else (None, None)
        Z, t, m, sd = Z[:, ~c], np.atleast_2d(t)[:, ~c].reshape(np.shape(t)[:-1] + (-1,)), m[~c], sd[~c]
    Y = (Z - m)/sd
    n, K = Y.shape
    ia, ib = np.triu_indices(K)
    full = np.zeros((K, K), int)
    full[ia, ib] = full[ib, ia] = np.arange(len(ia))
    T = xp.asarray(np.atleast_2d((t - m)/sd))
    if mem is not None and 'F' in mem and one:
        F = mem['F']
    else:
        F = xp.asarray(np.concatenate([np.ones((n, 1)), Y, Y[:, ia]*Y[:, ib]], 1))
    Yx, R = F[:, 1:K + 1], xp.asarray(r)[None]*(1.0 if one else W)
    span = xp.asarray(np.ptp(Y, 0))
    th = xp.zeros((len(T), K)) if mem is None or 'th' not in mem else mem['th'].copy()
    eye = 1e-13*xp.eye(K)
    for _ in range(maxit):
        e = th @ Yx.T
        e -= e.max(1, keepdims=True)
        w = xp.exp(e)
        s = (R*w) @ F
        s = s/s[:, :1]
        c = s[:, 1:K + 1]
        g = c - T
        done = xp.abs(g).max(1) < 1e-9
        if bool(done.all()):
            break
        A = s[:, K + 1:][:, full] - c[:, :, None]*c[:, None, :] + eye
        try:
            d = -xp.linalg.solve(A, g[..., None])[..., 0]
        except np.linalg.LinAlgError:
            return None
        lim = (xp.abs(d)*span).sum(1, keepdims=True)
        d = d*xp.minimum(1.0, 3.0/xp.maximum(lim, 1e-300))
        th = th + xp.where(done[:, None] | ~xp.isfinite(d).all(1, keepdims=True), 0.0, d)
    if one:
        if mem is not None and bool(done[0]):
            mem.update(F=F, th=th)
        return w[0] if bool(done[0]) else None
    return W*w, cp.asnumpy(done)


def level_of(s):
    """level from sums (..., 4 or more): q, kept, reference, its weight"""
    with np.errstate(divide='ignore', invalid='ignore'):
        return s[..., 0]/s[..., 1]/(s[..., 2]/s[..., 3])


# ------------------------------------------------------------------ the effective correction
def positive(A, v):
    """least squares from its moments with every factor at least FLOOR; (coefficients (..., 7), number of solutions that needed the inequalities)"""
    b = np.linalg.solve(A, v[..., None])[..., 0]
    bad = (b @ CONS.T).min(-1) < FLOOR - 1e-12
    if b.ndim == 1:
        return (ldp(A, b), 1) if bad else (b, 0)
    for i in np.nonzero(bad)[0]:
        b[i] = ldp(A[i], b[i])
    return b, int(bad.sum())


def ldp(A, b):
    """minimise (x - b)' A (x - b) with CONS x >= FLOOR (least distance programming, Lawson and Hanson 1974, chapter 23)"""
    from scipy.optimize import nnls
    R = np.linalg.cholesky(A).T
    G = np.linalg.solve(R.T, CONS.T).T                    # CONS R^-1
    h = FLOOR - CONS @ b
    s = max(np.max(np.abs(h)), 1e-300)
    E = np.concatenate([G.T, h[None]/s])
    f = np.zeros(len(E))
    f[-1] = 1
    r = E @ nnls(E, f, maxiter=5000)[0] - f
    return b + np.linalg.solve(R, -r[:-1]/r[-1])*s


def ratio(t, th=None):
    """level from sums (..., NCOL); th: coefficients of the correction"""
    with np.errstate(divide='ignore', invalid='ignore'):
        r = t[..., 2] if th is None else (t[..., 5:]*th).sum(-1)
        return t[..., 0]/t[..., 1]/(r/t[..., 3])


def gammas(Tw, Tc, matched, ths, pc=None):
    """for every correction in ths (None: masses as they are): (root of the ratio, level wide, level of the anchor); tables (..., cells, NCOL)"""
    a, b = Tw, Tc
    if matched:
        u = ((Tc if pc is None else pc)[..., 4] >= M.MIN_CLOSE)[..., None]
        a, b = a*u, b*u
        na, nb = a[..., 4], b[..., 4]
        with np.errstate(divide='ignore', invalid='ignore'):
            f = np.where(nb > 0, (na/na.sum(-1, keepdims=True))/(nb/nb.sum(-1, keepdims=True)), 0.0)
        b = b*f[..., None]
    a, b = a.sum(-2), b.sum(-2)
    out = []
    for th in ths:
        x, y = ratio(a, th), ratio(b, th)
        out.append((np.sqrt(x/y), x, y))
    return out


class Weigh:
    """photometric numbers of the pairs, tables, balance, fits"""
    def __init__(self, H, L):
        self.H, self.L, self.Wc, self.tc = H, L, {}, {}
        z = np.concatenate([H.mg[nm][L.q.S[nm].pos[0]].ravel() for nm in NAMES])
        self.edge = np.percentile(z, [20, 40, 60, 80])
        self.ties = int(np.sum(np.isin(z, self.edge)))
        self.fifth = {nm: np.searchsorted(self.edge, H.mg[nm], side='right') for nm in NAMES}
        self.dl = {nm: held(H.d[nm], H.why[nm]) for nm in NAMES}
        self.X = {nm: self.design(nm, self.dl[nm]) for nm in NAMES}
        self.K15 = {}
        for nm in NAMES:
            k, y = H.k[nm], H.why[nm]
            h = np.where(k < 3, k, np.where(y == 4, 0, np.where(y == 3, 2, 1)))
            self.K15[nm] = self.pairmean(nm, np.eye(15)[self.fifth[nm]*3 + h])
        self.more = {}
        for nm in NAMES:
            Z, m = H.D[nm].Pm, H.mass[nm]
            self.more[nm] = np.stack([np.log(np.asarray(Z['dist_pc'], float)), np.log(m.sum(1)), np.minimum(np.asarray(Z['g1_e'], float), np.asarray(Z['g2_e'], float))], 1)
        self.paper = {nm: np.full(H.D[nm].n, float(nm == 'p1')) for nm in NAMES}

    def design(self, nm, d):
        """(pairs, 7): share of the pair's photometric mass in each fifth of M_G, mass-weighted delta and delta^2"""
        return self.pairmean(nm, np.concatenate([np.eye(5)[self.fifth[nm]], d[..., None], d[..., None]**2], 2))

    def pairmean(self, nm, x):
        m = self.H.mass[nm]
        m = m.reshape(m.shape + (1,)*(x.ndim - 2))
        return (m*x).sum(1)/m.sum(1)

    def Z(self, k, s, Xd=None, wider=False):
        """the numbers to balance: four shares, delta, delta^2; for both samples the share of the paper; wider: ln distance, ln mass, G of the brighter star"""
        x = [self.L.cat(k, s, self.X if Xd is None else Xd)[:, 1:]]
        if k == 'both':
            x.append(self.L.cat(k, s, self.paper)[:, None])
        if wider:
            x.append(self.L.cat(k, s, self.more))
        return np.concatenate(x, 1)

    def cols(self, k, s, V, Xd=None):
        """(pairs, NCOL) from the sums of step P (Look.vals)"""
        r = LAM*V[:, 3] + MU*V[:, 4]
        x = self.L.cat(k, s, self.X if Xd is None else Xd)
        return np.concatenate([np.stack([LAM*V[:, 0] + MU*V[:, 1], V[:, 2], r, V[:, 5], np.ones(len(r))], 1), r[:, None]*x], 1)

    def bal(self, Bw, Bc, Zw, Zc, mw, mc, mem=None):
        """(Gamma_bal, effective number, level of the balanced close pairs); nan without weights"""
        r = Bw[mw, 2]
        w = balance(Zc[mc], Bc[mc, 2], r @ Zw[mw]/r.sum(), mem=mem)
        if w is None:
            return np.nan, np.nan, np.nan
        c = level_of(w @ Bc[mc, :4])
        return np.sqrt(level_of(Bw[mw, :4].sum(0))/c), w.sum()**2/(w @ w), c

    def bal_boot(self, k, b, Bw, Bc, Zw, Zc, mw, mc, C):
        """Gamma_bal of the resamples, weights solved again in each; nan without weights"""
        Ww, Wc = (self.W(k, s, C)[:, cp.asarray(np.nonzero(m)[0])] for s, m in ((b, mw), (0, mc)))
        r = Bw[mw, 2]
        s = cp.asnumpy(Ww @ cp.asarray(np.concatenate([Bw[mw, :4], r[:, None]*Zw[mw]], 1)))
        w, ok = balance(Zc[mc], Bc[mc, 2], s[:, 4:]/s[:, 2:3], Wc)
        if w is None:
            return np.full(len(s), np.nan)
        return np.where(ok, np.sqrt(level_of(s[:, :4])/level_of(cp.asnumpy(w @ cp.asarray(Bc[mc, :4])))), np.nan)

    def tref(self, nm, s, f, T):
        """(pairs, 3): reference sums of dr4_wx_jeans.Jeans.ref with another trim"""
        key = nm, s, tuple(f), T
        if key not in self.tc:
            e, base, u, a, b = self.L.JQ.D[nm, s, 'main']
            x, w = float(FM.AS[f[0]]), float(FM.WS[f[1]])
            box = ((e >= 0.95) & (e <= WXR.E_MAX))*WXR.E_MAX/(WXR.E_MAX - 0.95)
            p = base*((1 - w)*(x + 1)*e**x/WXR.E_MAX**x + w*box)
            t = p.sum(1, keepdims=True)
            p = p*cp.where(t > 0, 1/cp.where(t > 0, t, 1.0), 0.0)*(u <= T)
            self.tc[key] = cp.asnumpy(cp.stack([(p*a).sum(1), (p*b).sum(1), p.sum(1)], 1))
        return self.tc[key]

    def tcols(self, k, s, form, T):
        """(pairs, 5): q, kept, reference, its weight, 1 with the trim T"""
        ns = self.L.ns(k)
        u = np.concatenate([np.exp(self.L.q.S[nm].ln[self.L.q.S[nm].pos[s]]) for nm in ns])
        o = np.concatenate([self.L.JQ.o[nm, s][0] for nm in ns])       # no trim
        r, m = np.concatenate([self.tref(nm, s, form[s], T) for nm in ns]), (u <= T)*1.0
        return np.stack([(LAM*o[:, 0] + MU*o[:, 1])*m, m, LAM*r[:, 0] + MU*r[:, 1], r[:, 2], np.ones(len(u))], 1)

    def table(self, k, s, B, m=None):
        ce, w = self.L.cat(k, s, self.L.cell), None if m is None else m*1.0
        return np.stack([np.bincount(ce, B[:, i] if m is None else B[:, i]*w, NC) for i in range(B.shape[1])], -1)

    def W(self, k, s, C):
        if (k, s) not in self.Wc:
            self.Wc[k, s] = self.L.W(k, s, C)
        return self.Wc[k, s]

    def table_boot(self, k, s, B, C, m=None):
        o = cp.asarray(np.eye(NC)[self.L.cat(k, s, self.L.cell)]*(1.0 if m is None else m[:, None]))
        A = (o[:, :, None]*cp.asarray(B)[:, None, :]).reshape(len(B), -1)
        return cp.asnumpy(self.W(k, s, C) @ A).reshape(-1, NC, B.shape[1])

    def sums_boot(self, k, s, B, C, m):
        return cp.asnumpy(self.W(k, s, C) @ (cp.asarray(B)*cp.asarray(m*1.0)[:, None]))

    def moments(self, k, B, C=None, keep=None):
        """the normal system of q_i - c_i G_i, kept close pairs, weight 1 each"""
        n = B[:, 1] if keep is None else B[:, 1]*keep
        cx = B[:, 5:]/B[:, 3:4]                           # c_i X_i
        R = np.concatenate([(n[:, None, None]*cx[:, :, None]*cx[:, None, :]).reshape(len(B), -1), (n*B[:, 0])[:, None]*cx], 1)
        y = R.sum(0) if C is None else cp.asnumpy(self.W(k, 0, C) @ cp.asarray(R))
        return y[..., :KX*KX].reshape(y.shape[:-1] + (KX, KX)), y[..., KX*KX:]


def refs(JQ, L, k, s, form):
    """reference sums of the pairs of a bin without a sky: c_i"""
    r = np.concatenate([JQ.ref(nm, s, form[s])[P.T0] for nm in L.ns(k)])
    return LAM*r[:, 0] + MU*r[:, 1]


# ------------------------------------------------------------------ readings
R0_NO = '"masses that err by the kind of star cannot give the paper\'s excess at 2 to 6 kAU, whatever their errors within that range"'
R0_YES, R0_PART = '"they could"', '"they could give part of it"'
R1_NO = '"with the kinds of stars balanced, the paper\'s value at 2 to 6 kAU does not differ from the Newtonian value"'
R1_UP, R1_DOWN = '"an excess remains with the kinds of stars balanced"', '"a deficit"'
R3_NO = '"with the kinds of stars balanced, the value does not differ from the Newtonian value"'
TOL, AGREE = 0.01, 0.02


def read_R0(f):
    return R0_NO if f < 1.02 else R0_YES if f >= PAPER_X else R0_PART + f' ({f:.4f})'


def read_gamma(v, m, sd, which, b=None):
    z = (v - m)/sd
    tail = '' if which == 'R1' else f' {BINS[b]}'
    return (z, R1_NO if which == 'R1' else R3_NO, None) if abs(z) <= 2 else (z, R1_UP, f'{which} excess{tail}') if z > 0 else (z, R1_DOWN, f'{which} deficit{tail}')


def read_change(lo, hi):
    if -TOL <= lo and hi <= TOL:
        return '"the balance does not move it"', None
    if hi < -TOL:
        return '"the balance lowers it"', 'R1 lowers'
    if lo > TOL:
        return '"the balance raises it"', 'R1 raises'
    return '"the change is not resolved"', None


def read_R2(lo, hi):
    if lo > 0 or hi < 0:
        return '"the two samples differ with the kinds of stars balanced"', 'R2 differ'
    if -AGREE <= lo and hi <= AGREE:
        return '"the two samples agree"', None
    return '"not resolved"', None


def read_R1b(v, m, sd):
    z = (v - m)/sd
    return (z, '"nor does it differ from what the motion of unseen companions at that sample\'s matched share gives"', None) if abs(z) <= 2 else (
        z, '"it lies above what that share gives"', 'R1b above') if z > 0 else (z, '"below"', None)


def rng4(x):
    return np.nanpercentile(x, [5, 95, 2.5, 97.5])


# ------------------------------------------------------------------ W0
def wzero(w, JQ, form, log, tag):
    """composition of the bins and what masses erring by kind of star could do; photometry and the reference only"""
    H, L = w.H, w.L
    log('')
    log(f'W0. THE KINDS OF STARS IN THE BINS, from photometry and the reference orbits alone (no velocity); {tag}')
    log(f'  fifths of M_G: edges {", ".join(f"{x:.3f}" for x in w.edge)} (all stars of the close pairs of both samples; {w.ties} stars exactly at an edge)')
    log('  composition (c-weighted): share of the photometric mass in the fifths of M_G, bright to faint, per cent; mean delta; mean delta^2')
    gf = {nm: np.maximum(np.asarray(H.D[nm].Pm['g1_e'], float), np.asarray(H.D[nm].Pm['g2_e'], float)) for nm in NAMES}
    sh = {}
    for k in OBJ:
        for z in SETS:
            for s in range(4):
                m = L.cat(k, s, H.cls) == 0 if z == 'A' else np.ones(len(L.cat(k, s, H.cls)), bool)
                c = refs(JQ, L, k, s, form[k])[m]
                x, y = c @ L.cat(k, s, w.X)[m]/c.sum(), c @ L.cat(k, s, w.K15)[m]/c.sum()
                sh[k, z, s] = y
                a = L.cat(k, s, H.cls)
                log(f'    {SHORT[k]}, {STXT[z]}, {BINS[s]} ({len(c)} pairs): {" ".join(f"{100*v:.1f}" for v in x[:5])}; {x[5]:+.4f}; {x[6]:.4f}; median G of the fainter star {np.median(L.cat(k, s, gf)[m]):.2f}'
                    + (f'; above / on / below the ridge {" ".join(f"{100*v:.1f}" for v in y.reshape(5, 3).sum(0))}; pairs of class A/B/L/rest {" ".join(f"{100*np.mean(a == i):.1f}" for i in range(4))}' if z == 'all' else ''))
    log('  what the mass laws of (b) would do to a level: root of the mean factor of a wide bin over that of the close bin (photometry only)')
    for t, sg in (('b+', 1), ('b-', -1)):
        g = {nm: w.pairmean(nm, law(H.mg[nm], w.dl[nm], sg)) for nm in NAMES}
        y = []
        for k in OBJ:
            for z in SETS:
                f = []
                for s in range(4):
                    m = L.cat(k, s, H.cls) == 0 if z == 'A' else np.ones(len(L.cat(k, s, H.cls)), bool)
                    c = refs(JQ, L, k, s, form[k])[m]
                    f.append(c @ L.cat(k, s, g)[m]/c.sum())
                y.append(f'{SHORT[k]}, {STXT[z]} ' + ' '.join(f'{np.sqrt(f[b]/f[0]):.4f}' for b in WIDE))
        log(f'    {t}, at {", ".join(BINS[b] for b in WIDE)}: ' + '; '.join(y))
    log('  the largest and the smallest factor on speeds, wide bin over close bin of the same sample, that any factor on the masses by kind of star (fifth of M_G x above, on, below the ridge) can give')
    best = {}
    for lo, hi in ((1.0, 1.3), (0.8, 1.6)):
        for k in OBJ:
            for z in SETS:
                y = []
                for b in WIDE:
                    a, c = sh[k, z, b], sh[k, z, 0]
                    best[lo, k, z, b] = np.sqrt(extreme(a, c, lo, hi))
                    y.append(f'{BINS[b]} {best[lo, k, z, b]:.4f}, {1/np.sqrt(extreme(c, a, lo, hi)):.4f}')
                log(f'    masses between {lo} and {hi}, {SHORT[k]}, {STXT[z]}: ' + ' | '.join(y))
    f = best[1.0, 'p1', 'A', 1]
    log(f'  READING R0, class A, masses between 1.0 and 1.3 by kind of star, the paper\'s pairs at 2-6 kAU over its close bin: largest factor on speeds {f:.4f} (thresholds 1.02 and {PAPER_X}) => {read_R0(f)}')
    f = best[1.0, 'p1', 'all', 1]
    log(f'      all pairs beside it: {f:.4f}; masses between 0.8 and 1.6: class A {best[0.8, "p1", "A", 1]:.4f}, all pairs {best[0.8, "p1", "all", 1]:.4f}')
    return best


# ------------------------------------------------------------------ set-up
def setup(log, variants=False):
    D, q, sim, JQ, F, H = P.setup(log, variants=variants)
    L = P.Look(q, JQ, F, H.cls, H.red)
    return D, q, sim, JQ, F, H, L, Weigh(H, L)


def hosts(hid, nm, f, twins, rng):
    """dr4_wx_height.Hidden.draw with the true over photometric mass of each star: (class per pair, factor on the mass per star, heights)"""
    H = hid.H
    n = H.D[nm].n
    d = hid.heights(nm, rng)
    host = rng.random((n, 2)) < np.asarray(f)[H.D[nm].sb][:, None]
    q = P.draw_q(2*n, twins, rng).reshape(n, 2)
    mt = H.mass[nm].copy()
    h = P.host_mass(H.mg[nm][host], q[host])
    mt[host] = h*(1 + q[host])
    d[host] += P.lift_of(h, q[host], H.ridge)
    k = [np.where(H.k[nm][:, i] == 3, 3, P.star_class(H.col[nm][:, i], d[:, i], H.ridge)[0]) for i in (0, 1)]
    return P.pair_class(*k), mt/H.mass[nm], d


def put(sim, q, seed, i, truth, kappa=None, share=None, kick=WXR.KICK_MAIN):
    """dr4_wx_height.put with the law of the kicks named"""
    for x, nm in enumerate(NAMES):
        S = q.S[nm]
        ln, gam = np.empty(S.n), np.empty(S.n)
        for s in range(4):
            sim.samp.cur = ('m', FM.code(*truth[s]))
            st = dict(WXR.STD_TRUTH, kappa=1.0 if kappa is None else kappa[nm][S.pos[s]], comp=share[nm][s] if share else 0.0, vr_sig=35.0, kick=kick)
            z = dict(WXR.qsub(sim.Q[nm], S.pos[s]), n=len(S.pos[s]))
            v, g, _ = WXR.sim_sky(z, sim.B, sim.samp, st, np.random.default_rng([seed, i, x, s]))
            ln[S.pos[s]], gam[S.pos[s]] = np.log(v), g
        sim.samp.cur = None
        S.ln, S.gam = ln, gam


def truths(w, sign, kap, kp=1.0, star=None, dl=None):
    """factor on the speed per pair and sample: mass law of (b) (sign or None) at the heights dl, further factor per star, speeds of the wide pairs x kap,
    of the paper's pairs at 2-6 kAU x kp"""
    out = {}
    for nm in NAMES:
        g = np.ones(w.H.mass[nm].shape) if star is None else star[nm]
        if sign is not None:
            g = g*law(w.H.mg[nm], (w.dl if dl is None else dl)[nm], sign)
        sb = w.L.q.S[nm].sb
        out[nm] = (np.ones(len(g)) if star is None and sign is None else np.sqrt(w.pairmean(nm, g)))*np.where(sb > 0, kap, 1.0)*np.where((sb == 1) & (nm == 'p1'), kp, 1.0)
    return out


# ------------------------------------------------------------------ selftest
def selftest(args, log):
    from scipy.optimize import minimize
    res = []

    def ck(ok, txt):
        res.append(bool(ok))
        log(f'  [{"PASS" if ok else "FAIL"}] {txt}')
    rng = np.random.default_rng(31)
    log('(i) the largest ratio of W0 against brute force')
    e = 0.0
    for _ in range(200):
        a, b = rng.dirichlet(np.ones(6)*0.7), rng.dirichlet(np.ones(6)*0.7)
        lo, hi = ((1.0, 1.3), (0.8, 1.6))[rng.integers(2)]
        e = max(e, abs(extreme(a, b, lo, hi) - max((a @ g)/(b @ g) for g in map(np.array, itertools.product((lo, hi), repeat=6)))))
    ck(e < 1e-12, f'six kinds, 200 random compositions: == the best of all 64 corners, largest difference {e:.0e}')
    a, b = rng.dirichlet(np.ones(6)), rng.dirichlet(np.ones(6))
    g = rng.uniform(1.0, 1.3, (200000, 6))
    v = np.max((g @ a)/(g @ b))
    ck(v <= extreme(a, b, 1.0, 1.3) + 1e-12, f'200,000 values inside the box do not exceed it ({v:.4f}, {extreme(a, b, 1.0, 1.3):.4f})')
    ck(abs(extreme(a, a, 1.0, 1.3) - 1) < 1e-12 and extreme(np.array([0.5, 0.5]), np.array([1.0, 0.0]), 1.0, 1.3) == 1.15, 'equal compositions give 1; a kind absent from the close bin is handled')
    log('(ii) the balance on made-up numbers')
    n = 3000
    Z, r = np.stack([rng.normal(size=n), rng.random(n), rng.exponential(size=n)], 1), rng.uniform(0.8, 1.2, n)
    t = np.array([0.3, 0.4, 1.2])
    e = balance(Z, r, t)
    c = (e*r) @ Z/(e*r).sum()
    f = minimize(lambda x: np.log(np.sum(r*np.exp((Z - t) @ x))), np.zeros(3), method='BFGS', options=dict(gtol=1e-10))
    y = np.exp(Z @ f.x)
    ck(np.max(np.abs(c - t)) < 1e-8 and np.max(np.abs(e/e.sum() - y/y.sum()))*n < 1e-4, 'the weights reach the target and are those of a general minimiser')
    G = Z @ [0.2, 0.5, 0.1] + 1
    ck(abs((e*r) @ G/(e*r).sum() - (t @ [0.2, 0.5, 0.1] + 1)) < 1e-9, 'the balanced mean of any linear factor is that of the target')
    ck(balance(Z, r, np.array([0.3, 1.02, 1.2])) is None and balance(Z, r, np.array([0.0, 0.5, -0.1])) is None, 'a target outside what the pairs span: no weights')
    W = cp.asarray(rng.multinomial(n, np.ones(n)/n, 50).astype(float))
    tb = t + rng.normal(0, 0.03, (50, 3))
    tb[7, 1] = 1.1
    w_, ok = balance(Z, r, tb, W)
    w_ = cp.asnumpy(w_)
    y = np.array([balance(Z[i], r[i], tb[j]) @ Z[i] / balance(Z[i], r[i], tb[j]).sum() for j in range(6) for i in [np.repeat(np.arange(n), cp.asnumpy(W[j]).astype(int))]])
    ck(ok.sum() == 49 and not ok[7] and np.max(np.abs(w_[:6] @ Z/w_[:6].sum(1, keepdims=True) - y)) < 1e-8, 'resamples: == the balance of the list of the drawn pairs; the one impossible target is found out')
    D, q, sim, JQ, F, H, L, w = setup(log)
    f2 = {k: JN.REFTWO for k in OBJ}
    P.put(sim, q, 9900, 3, TWO)
    JQ.sky()
    log('(iii) the photometric numbers')
    why = np.array([0, 1, 2, 3, 4, 0])
    ck(np.array_equal(held(np.array([0.3, np.nan, 5.0, 2.0, -3.0, -0.4]), why), [0.3, 0, 0, 1.2, -1.2, -0.4]), 'height held within 1.2; 0 without a colour or beyond the ridge')
    ck(all(np.max(np.abs(w.X[nm][:, :5].sum(1) - 1)) < 1e-12 and np.max(np.abs(w.K15[nm].reshape(-1, 5, 3).sum(2) - w.X[nm][:, :5])) < 1e-12 for nm in NAMES), 'the shares of the fifths add up to 1 in every pair; the fifteen kinds add up to the fifths')
    ck(all(np.all(w.K15[nm][H.cls[nm] == 0].reshape(-1, 5, 3)[:, :, (0, 2)] == 0) for nm in NAMES), 'class A holds stars on the ridge only')
    i = 1234
    m, mg, dl = H.mass['wb5'][i], H.mg['wb5'][i], w.dl['wb5'][i]
    th = np.array([0.9, 1.0, 1.1, 1.2, 1.3, -0.2, 0.05])
    g = [th[int(np.sum(a >= w.edge))] + th[5]*b + th[6]*b*b for a, b in zip(mg, dl)]
    ck(abs(w.X['wb5'][i] @ th - (m[0]*g[0] + m[1]*g[1])/(m[0] + m[1])) < 1e-12, 'G of one pair by hand == numbers times coefficients')
    B = {(k, s): w.cols(k, s, L.vals(k, s, f2[k])) for k in OBJ for s in range(4)}
    mn = min(B['both', s][:, 2].min() for s in (0, 1, 2))
    ck(B['both', 0][:, 2].min() > 0, f'c is positive for every close pair (least {B["both", 0][:, 2].min():.3f}), so the balance is a convex problem; least of the three closer bins {mn:.3f}')
    log('(iv) every mass error of the stated form cancels: q made up as c times G, no noise, on the real numbers of the pairs')
    e, y = 0.0, []
    for k in OBJ:
        for b in READ:
            for z in SETS:
                Bw, Bc = B[k, b].copy(), B[k, 0].copy()
                for x in (Bw, Bc):
                    x[:, 0], x[:, 1] = x[:, 5:] @ th, x[:, 3]
                ms_ = [L.cat(k, s, H.cls) == 0 if z == 'A' else np.ones(len(L.cat(k, s, H.cls)), bool) for s in (b, 0)]
                g, ne, _ = w.bal(Bw, Bc, w.Z(k, b), w.Z(k, 0), *ms_)
                gw, new, _ = w.bal(Bw, Bc, w.Z(k, b, wider=True), w.Z(k, 0, wider=True), *ms_)
                e = max(e, abs(g - 1), abs(gw - 1))
                y.append(f'{SHORT[k]} {BINS[b]} {STXT[z]} {np.sqrt(level_of(Bw[ms_[0], :4].sum(0))/level_of(Bc[ms_[1], :4].sum(0))):.4f} (effective number {ne:.0f}, wider {new:.0f}, of {ms_[1].sum()})')
    ck(e < 1e-7, f'Gamma_bal of the two balances is 1 within {e:.0e}; without weights: ' + '; '.join(y))
    log('(v) level, Gamma, resamples')
    C = FM.gpu_counts(M.Counts(200), q)
    form = P.fitted(F, C)
    V = {(k, s): L.vals(k, s, form[k]) for k in OBJ for s in range(4)}
    B = {(k, s): w.cols(k, s, V[k, s]) for k in OBJ for s in range(4)}
    e = np.zeros(5)
    for k in OBJ:
        mk = {(s, z): L.cat(k, s, H.cls) == 0 if z == 'A' else np.ones(len(B[k, s]), bool) for s in range(4) for z in SETS}
        T = {(s, z): w.table(k, s, B[k, s], mk[s, z]) for s in range(4) for z in SETS}
        TB = {(s, z): w.table_boot(k, s, B[k, s], C, mk[s, z]) for s in range(4) for z in SETS}
        TP, TPB = {s: L.table(k, s, form[k], V[k, s]) for s in range(4)}, {s: L.table_boot(k, s, form[k], C) for s in range(4)}
        for s in range(4):
            for z, c in (('all', None), ('A', 0)):
                a, b, _ = P.level(TP[s], 0, c)
                ab, bb, _ = P.level(TPB[s], 0, c)
                e[0] = max(e[0], abs(level_of(B[k, s][mk[s, z], :4].sum(0)) - a/b))
                for x in (None, UNIT):
                    e[0] = max(e[0], abs(ratio(T[s, z].sum(-2), x) - a/b), np.max(np.abs(ratio(TB[s, z].sum(-2), x) - ab/bb)))
                    if s:
                        e[1] = max(e[1], abs(gammas(T[s, z], T[0, z], k == 'both', [x])[0][0] - P.gamma(TP[s], TP[0], 0, c, k == 'both')),
                                   np.max(np.abs(gammas(TB[s, z], TB[0, z], k == 'both', [x], T[0, z])[0][0] - P.gamma(TPB[s], TPB[0], 0, c, k == 'both', TP[s], TP[0]))))
        x = w.bal_boot(k, 1, B[k, 1], B[k, 0], w.Z(k, 1), w.Z(k, 0), mk[1, 'A'], mk[0, 'A'], C)
        n_ = {s: cp.asnumpy(w.W(k, s, C)) for s in (0, 1)}
        for j in (0, 77, 199):
            i = {s: np.repeat(np.nonzero(mk[s, 'A'])[0], n_[s][j][mk[s, 'A']].astype(int)) for s in (0, 1)}
            on = [np.ones(len(i[s]), bool) for s in (1, 0)]
            e[2] = max(e[2], abs(x[j] - w.bal(B[k, 1][i[1]], B[k, 0][i[0]], w.Z(k, 1)[i[1]], w.Z(k, 0)[i[0]], *on)[0]))
        A, v = w.moments(k, B[k, 0], C)
        g = B[k, 0][:, 1] > 0
        for j in (0, 199):
            i = np.repeat(np.nonzero(g)[0], n_[0][j][g].astype(int))
            c = B[k, 0][i, 2]/B[k, 0][i, 3]
            y = np.linalg.lstsq(c[:, None]*L.cat(k, 0, w.X)[i], B[k, 0][i, 0], rcond=None)[0]
            e[3] = max(e[3], np.max(np.abs(y - np.linalg.solve(A[j], v[j]))))
        t0, t1 = T[0, 'all'], T[1, 'all']
        th = np.linalg.solve(*w.moments(k, B[k, 0]))
        g0, x0, y0 = gammas(t1, t0, k == 'both', [None])[0]
        g1, x1, y1 = gammas(t1, t0, k == 'both', [th])[0]
        e[4] = max(e[4], abs(g1 - g0*np.sqrt((y0/y1)/(x0/x1))))
    ck(e[0] < 1e-12, f'levels, all pairs and class A, point and resamples == step P, largest difference {e[0]:.0e}')
    ck(e[1] < 1e-12, f'Gamma, matched anchor included == step P, largest difference {e[1]:.0e}')
    ck(e[2] < 1e-7, f'Gamma_bal in a resample == the balance of the list of the drawn pairs, largest difference {e[2]:.0e}')
    ck(e[3] < 1e-8, f'the fit of W3 in a resample == least squares on the list of the drawn pairs, largest difference {e[3]:.0e}')
    ck(e[4] < 1e-12, 'Gamma_cal == Gamma x sqrt(predicted level of the close bin / of the wide bin)')
    log('(vi) the fit of W3')
    put_in = np.array([0.95, 1.02, 1.10, 1.17, 1.22, -0.20, 0.05])
    for k in OBJ:
        b = B[k, 0].copy()
        b[:, 1] = 1.0
        mean = (b[:, 5:] @ put_in)/b[:, 3]
        b[:, 0] = mean
        a = np.max(np.abs(positive(*w.moments(k, b))[0] - put_in))
        z = []
        for _ in range(400):
            b[:, 0] = mean*rng.gamma(1.0, 1.0, len(b))
            z.append(positive(*w.moments(k, b))[0])
        z = np.array(z)
        ck(a < 1e-9 and np.all(np.abs(z.mean(0) - put_in) < 4*z.std(0, ddof=1)/20), f'{SHORT[k]}: made-up q: without noise the coefficients come back within {a:.0e}; with a scatter as large as the mean, 400 draws: bias '
           + ' '.join(f'{v:+.4f}' for v in z.mean(0) - put_in) + '; spread of one ' + ' '.join(f'{v:.4f}' for v in z.std(0, ddof=1)))
        A, _ = w.moments(k, B[k, 0])
        s_ = 1/np.sqrt(np.diag(A))
        f = L.cat(k, 0, w.fifth)
        ck(np.linalg.cond(A*s_*s_[:, None]) < 1e3, f'{SHORT[k]}: condition number of the normal system {np.linalg.cond(A):.1f}, with unit diagonal {np.linalg.cond(A*s_*s_[:, None]):.1f}; stars per fifth of M_G '
           f'{" ".join(str(int(v)) for v in np.bincount(f.ravel(), minlength=5))}; stars held at 1.2 mag {int(np.sum(np.abs(L.cat(k, 0, w.dl)) == P.FAR))}, without a height {int(np.sum(np.isin(L.cat(k, 0, H.why), (1, 2))))}')
    A, _ = w.moments('p1', B['p1', 0])
    bad = np.array([0.5, 1.0, 1.0, 1.0, 1.0, -0.8, 0.0])
    x, n1 = positive(A, A @ bad)
    f = minimize(lambda y: (y - bad) @ A @ (y - bad)/1000, np.ones(7)*[1, 1, 1, 1, 1, 0, 0], jac=lambda y: 2*A @ (y - bad)/1000, constraints=[dict(type='ineq', fun=lambda y: CONS @ y - FLOOR, jac=lambda y: CONS)],
                 method='SLSQP', options=dict(ftol=1e-14, maxiter=500))
    ck(n1 == 1 and (CONS @ x).min() > FLOOR - 1e-9 and np.max(np.abs(x - f.x)) < 1e-4, f'factors required positive: a solution that breaks this is replaced by that of a general constrained minimiser (difference {np.max(np.abs(x - f.x)):.0e}, least factor {(CONS @ x).min():.3f})')
    log('(vii) factors on the speeds of the simulated skies')
    kp = truths(w, 1, 1.0)
    fac = {nm: w.pairmean(nm, law(H.mg[nm], w.dl[nm], 1)) for nm in NAMES}
    low = min(law(H.mg[nm], w.dl[nm], s).min() for nm in NAMES for s in (1, -1))
    ck(low > 0 and all(np.max(np.abs(kp[nm]**2 - fac[nm])) < 1e-12 for nm in NAMES), f'mass laws of (b): every star has a positive factor (least {low:.3f}); factor on the speed == root of the mass-weighted mean')
    sim.samp.cur = ('m', FM.code(1.0, 0.10))
    for nm in NAMES:
        Q = sim.Q[nm]
        i = sim.samp.sample(Q['sb'], None, 60, rng)
        Z = dict(Q, vtan=np.zeros_like(Q['vtan']), th=np.zeros_like(Q['th']), LD=np.zeros_like(Q['LD']))
        c = []
        for kk in (1.0, kp[nm]):
            u, _ = WXR.observe(Z, sim.B, i, np.random.default_rng(6), kk)
            c.append((LAM*u[..., 0]**2 + MU*u[..., 1]**2).mean(1))
        ck(np.max(np.abs(c[1] - fac[nm]*c[0])) < 1e-9, f'{nm}: without noise C of every pair is multiplied by its factor ({fac[nm].min():.3f} to {fac[nm].max():.3f})')
    sim.samp.cur = None
    keep = []
    for fn in (lambda: P.put(sim, q, 9900, 3, TWO, truths(w, None, 1.05)), lambda: JN.put_sky(sim, q, 9900, 3, TWO, kap=1.05), lambda: P.put(sim, q, 9900, 3, TWO, truths(w, None, 1.0)), lambda: P.put(sim, q, 9900, 3, TWO, truths(w, None, 1.0, 1.05))):
        fn()
        keep.append({nm: q.S[nm].ln.copy() for nm in NAMES})
    ck(all(np.array_equal(keep[0][nm], keep[1][nm]) for nm in NAMES), 'speeds of the wide pairs x 1.05: the sky == dr4_wx_jeans.put_sky bit for bit')
    ch = {nm: [not np.array_equal(keep[2][nm][q.S[nm].pos[s]], keep[3][nm][q.S[nm].pos[s]]) for s in range(4)] for nm in NAMES}
    ck(ch == {'wb5': [False]*4, 'p1': [False, True, False, False]}, 'the paper\'s pairs at 2-6 kAU alone x 1.05: no other pair changes')
    hid = P.Hidden(H)
    for nm in NAMES:
        a, b = hid.draw(nm, (0.159,)*4, 0.0, np.random.default_rng(9)), hosts(hid, nm, (0.159,)*4, 0.0, np.random.default_rng(9))
        ck(np.array_equal(a[0], b[0]) and np.max(np.abs(a[1] - np.sqrt(w.pairmean(nm, b[1])))) < 1e-12 and np.array_equal(a[4], b[2]), f'{nm}: hosts with their masses star by star == dr4_wx_height.Hidden.draw')
    sh = X.shares_from_records(log)
    keep = []
    for fn in (lambda: JN.put_sky(sim, q, 9800, 3, JN.ONE, share=sh), lambda: put(sim, q, 9800, 3, JN.ONE, share=sh), lambda: put(sim, q, 9800, 3, JN.ONE, share=sh, kick=WXR.KICK_LN), lambda: put(sim, q, 9900, 3, TWO, kp), lambda: P.put(sim, q, 9900, 3, TWO, kp)):
        fn()
        keep.append(np.concatenate([np.concatenate([q.S[nm].ln, q.S[nm].gam]) for nm in NAMES]))
    ck(np.array_equal(keep[0], keep[1]) and not np.array_equal(keep[1], keep[2]) and np.array_equal(keep[3], keep[4]), 'skies of (g) == dr4_wx_jeans.put_sky with the matched shares bit for bit; the log-normal law differs; without kicks == dr4_wx_height.put')
    log('(viii) trims')
    JQ.sky()
    e = 0.0
    for nm in NAMES:
        for s in range(3):
            for j, t in ((1, 1.5), (2, 2.0)):
                a = w.tcols(nm, s, form[nm], t)
                o, r_ = JQ.o[nm, s][j], JQ.ref(nm, s, form[nm][s])[j]
                e = max(e, np.max(np.abs(a - np.stack([LAM*o[:, 0] + MU*o[:, 1], o[:, 2], LAM*r_[:, 0] + MU*r_[:, 1], r_[:, 2], np.ones(len(o))], 1))))
    ck(e < 1e-9, f'sums of sky and reference at trims 1.5 and 2.0 == dr4_wx_jeans, largest difference {e:.0e}')
    mem = {}
    ms_ = [L.cat('p1', s, H.cls) == 0 for s in (1, 0)]
    a = w.tcols('p1', 1, form['p1'], 1.2), w.tcols('p1', 0, form['p1'], 1.2), w.Z('p1', 1), w.Z('p1', 0), *ms_
    y = [w.bal(*a)[0], w.bal(*a, mem)[0], w.bal(*a, mem)[0]]
    ck(np.ptp(y) < 1e-9, 'the balance does not depend on its starting point')
    log('(ix) readings, recorded numbers, guard')
    ck([read_R1b(v, 1.04, 0.01)[2] for v in (1.05, 1.0601, 1.0199)] == [None, 'R1b above', None] and read_R1b(1.0, 1.04, 0.01)[1] == '"below"', 'R1b: against the skies of (g)')
    ck([read_R0(v)[:7] for v in (1.0199, 1.02, 1.0621, 1.0622)] == [x[:7] for x in (R0_NO, R0_PART, R0_PART, R0_YES)] and R0_NO[:7] != R0_YES[:7], 'R0: the three sentences at their thresholds')
    ck([read_gamma(v, 1.0, 0.01, 'R1')[2] for v in (1.019, 1.021, 0.979)] == [None, 'R1 excess', 'R1 deficit'] and read_gamma(1.03, 1, 0.01, 'R3', 2)[2] == 'R3 excess 6-20 kAU', 'R1 and R3: Gamma_bal against mean and scatter')
    ck([read_change(*v)[1] for v in ((-0.01, 0.01), (-0.03, -0.011), (0.011, 0.03), (-0.03, -0.009))] == [None, 'R1 lowers', 'R1 raises', None] and read_change(-0.01, 0.01)[0] != read_change(-0.03, 0)[0], 'R1: the change by the balance')
    ck([read_R2(*v)[0][1:5] for v in ((0.001, 0.1), (-0.1, -0.001), (-0.02, 0.02), (-0.021, 0.01))] == ['the ', 'the ', 'the ', 'not '] and read_R2(-0.02, 0.02)[1] is None and read_R2(-0.1, -0.001)[1] == 'R2 differ', 'R2: differ, agree, not resolved')
    y = recorded(os.path.join(DATA, 'dr4_wx_height_skytest.txt'))
    ck(y['L', 'both', 0, 'A'] == '1.2566 [1.2293, 1.2828]' and y['G', 'both', 1, 'A'] == '0.9992 [0.9803, 1.0185]', 'the numbers of step P are found in a record of it (its simulated sky)')
    with tempfile.TemporaryDirectory() as td:
        o, mk = os.path.join(td, 'sky.txt'), os.path.join(td, 'mark.txt')
        g = [guard(o, mk, td, False)]
        open(mk, 'w').close()
        g += [guard(o, mk, td, False), guard(o, mk, td, True)]
        os.remove(mk)
        open(os.path.join(td, STOPPED + '_x.txt'), 'w').close()
        g += [guard(o, mk, td, False), guard(o, mk, td, True)]
        open(o, 'w').close()
        g += [guard(o, mk, td, True)]
    ck([x is None for x in g] == [True, False, True, False, True, False], 'marker and stopped record block, --after-stop frees, a finished record blocks always')
    log('')
    log(f'SELFTEST: {sum(res)} of {len(res)} PASS')


# ------------------------------------------------------------------ gates
def rec(log, *a):
    log('REC ' + json.dumps(a, separators=(',', ':')))


def gates(args, log):
    t0 = time.time()
    D, q, sim, JQ, F, H, L, w = setup(log)
    hid = P.Hidden(H)
    C = FM.gpu_counts(M.Counts(args.nboot), q)
    ns = args.nsky
    log(f'setup {time.time() - t0:.1f} s; {ns} skies per case, the same random numbers in every case; {args.nboot} resamples per sky (class A, 2-6 kAU, the two samples), weights solved again in each; '
        'form of the reference fitted on every sky')
    best = wzero(w, JQ, {k: JN.REFTWO for k in OBJ}, log, 'eccentricities of the reference: two-part form of step Q')
    share = X.shares_from_records(log)
    R, MEM = {}, {}

    def add(*key, v):
        R.setdefault(key, []).append(v)

    def run(tag, n, draw, wider=True, trims=False, boot=True):
        """draw(i): sets the sky; returns (regressors, classes) or None when they are those of the sky"""
        t = time.time()
        for i in range(n):
            Xd, cls = draw(i) or (None, H.cls)
            JQ.sky()
            form = P.fitted(F, C)
            U = {nm: np.exp(q.S[nm].ln) for nm in NAMES}
            bb = {}
            for k in OBJ:
                B = {s: w.cols(k, s, L.vals(k, s, form[k]), Xd) for s in range(4)}
                BT = {(x, s): w.tcols(k, s, form[k], x) for x in TRIM for s in (0, 1, 2)} if trims else {}
                Z, ZW = ({s: w.Z(k, s, Xd, wider=x) for s in range(4)} for x in (False, True))
                th, npos = positive(*w.moments(k, B[0]))
                add(tag, k, 'npos', v=npos)
                u = [L.cat(k, s, U) for s in range(4)]
                for z in SETS:
                    m = {s: L.cat(k, s, cls) == 0 if z == 'A' else np.ones(len(B[s]), bool) for s in range(4)}
                    T = {s: w.table(k, s, B[s], m[s]) for s in range(4)}

                    def mem(*a):
                        return None if Xd is not None else MEM.setdefault((k, z) + a, {})
                    y = []
                    for b in WIDE:
                        g = gammas(T[b], T[0], k == 'both', [None, th])
                        x = w.bal(B[b], B[0], Z[b], Z[0], m[b], m[0], mem(b))
                        xw = w.bal(B[b], B[0], ZW[b], ZW[0], m[b], m[0], mem(b, 'w')) if wider else (np.nan, np.nan)
                        y.append([g[0][0], x[0], x[1], xw[0], xw[1], g[1][0]])
                    add(tag, k, z, v=y)
                    if trims:
                        tt = {(x, s): w.table(k, s, BT[x, s], m[s]) for x, s in BT}
                        add(tag, k, z, 'trim', v=[[[gammas(tt[x, b], tt[x, 0], k == 'both', [None])[0][0], w.bal(BT[x, b], BT[x, 0], Z[b], Z[0], m[b], m[0], mem(b, x))[0]] for b in READ] for x in TRIM]
                            + [[y[b - 1][:2] for b in READ]])
                    add(tag, k, z, 'n', v=m[0].sum())
                    add(tag, k, z, 'lev', v=[level_of(B[s][m[s], :4].sum(0)) for s in range(4)])
                    add(tag, k, z, 'fast', v=[[np.sum(m[s] & (u[s] > FAST) & (u[s] <= 2)), np.sum(m[s] & (u[s] > 2)), m[s].sum()] for s in range(4)])
                    if z == 'A' and k != 'both' and boot:
                        x = w.bal_boot(k, 1, B[1], B[0], Z[1], Z[0], m[1], m[0], C)
                        s1, s0 = (w.sums_boot(k, s, B[s][:, :4], C, m[s]) for s in (1, 0))
                        bb[k] = x, np.sqrt(level_of(s1)/level_of(s0))
                        add(tag, k, 'nosol', v=np.mean(np.isnan(x)))
            if boot:
                add(tag, 'chg', v=rng4(bb['p1'][0] - bb['p1'][1]))
                add(tag, 'diff', v=rng4(bb['p1'][0] - bb['wb5'][0]))
                add(tag, 'cov', v=[*rng4(bb['p1'][0])[:2], *rng4(bb['wb5'][0])[:2]])
        log(f'  (skies "{tag}": {n}, {time.time() - t:.0f} s)')

    def orbits(sign, kap, kp):
        tr = truths(w, sign, kap, kp)
        return lambda i: put(sim, q, 9900, i, TWO, tr)

    def companions(sign, kap, kp):                        # step P's case b2 with the mass law at the simulated heights
        def draw(i):
            _, f, tw, _ = P.CASES[1]
            x = {nm: hosts(hid, nm, f, tw, np.random.default_rng([9950, i, j])) for j, nm in enumerate(NAMES)}
            dl = {nm: held(x[nm][2], H.why[nm]) for nm in NAMES}
            put(sim, q, 9900, i, TWO, truths(w, sign, kap, kp, {nm: x[nm][1] for nm in NAMES}, dl))
            return {nm: w.design(nm, dl[nm]) for nm in NAMES}, {nm: x[nm][0] for nm in NAMES}
        return draw
    log('')
    for tag, kap, sign, comp, kp in CASES:
        run(tag, ns, (companions if comp else orbits)(sign, kap, kp), wider='x1.05' not in tag, trims=tag in ('a', 'a x1.05'))
    run('g', ns, lambda i: put(sim, q, 9800, i, JN.ONE, share=share), wider=False, trims=True)
    HT = []
    for name, kick in LAWS:
        for f in SHARES:
            HT.append(f'h {name} {f:.2f}')
            run(HT[-1], args.nskyh, lambda i: put(sim, q, 9900, i, TWO, share={nm: [f]*4 for nm in NAMES}, kick=kick), wider=False, boot=False)
    R = {k: np.array(v, float) for k, v in R.items()}

    def ms(v, f='.4f'):
        g = np.isfinite(v)
        return f'{v[g].mean():{f}} ({v[g].std(ddof=1):.4f})' if g.sum() > 1 else 'none'

    def nos(v):
        n = int(np.sum(~np.isfinite(v)))
        return f', no weights in {n} skies' if n else ''
    ok = {}
    TXT = {'a': '(a) masses true', 'b+': '(b) masses err, second factor as given', 'b-': '(b) masses err, second factor reversed'}
    log('')
    log(f'(a), (b) NEWTONIAN SKIES: mean (scatter per sky) of Gamma_bal and Gamma; {ns} skies; marks: the mean of Gamma_bal within 0.01 of 1, and of 1.05 with the speeds of the wide pairs x 1.05')
    for t in NEWTON:
        for k in OBJ:
            for b in WIDE:
                for z in SETS:
                    y = []
                    for x, v0 in ((t, 1.0), (t + ' x1.05', 1.05)):
                        g = R[x, k, z][:, b - 1]
                        v = g[np.isfinite(g[:, 1]), 1]
                        ok[t, v0, k, b, z] = bool(len(v) > 1 and abs(v.mean() - v0) <= 0.01)
                        y.append(f'{"" if v0 == 1 else "speeds x 1.05: "}Gamma_bal {ms(g[:, 1])} {"PASS" if ok[t, v0, k, b, z] else "FAILED"}{nos(g[:, 1])}, Gamma {ms(g[:, 0])}')
                    g = R[t, k, z][:, b - 1]
                    log(f'  {TXT[t]}, {SHORT[k]}, {BINS[b]}, {STXT[z]}: ' + '; '.join(y) + f'; change {ms(g[:, 1] - g[:, 0], "+.4f")}; effective number {np.nanmean(g[:, 2]):.0f} of {R[t, k, z, "n"].mean():.0f} close pairs; '
                        f'wider balance {ms(g[:, 3])}, effective number {np.nanmean(g[:, 4]):.0f}{nos(g[:, 3])}; Gamma_cal (W3) {ms(g[:, 5])}')
    log('')
    log('(c) printed, no mark: companions with mass and light (step P, f 0.159, uniform mass ratio) and the mass laws of (b) at the simulated heights; and the skies with the paper\'s pairs at 2-6 kAU alone x 1.05')
    for t in ('c+', 'c-', 'paper x1.05'):
        for k in OBJ:
            for b in WIDE:
                for z in SETS:
                    g = R[t, k, z][:, b - 1]
                    log(f'  {t}, {SHORT[k]}, {BINS[b]}, {STXT[z]}: Gamma_bal {ms(g[:, 1])}{nos(g[:, 1])}, Gamma {ms(g[:, 0])}; effective number {np.nanmean(g[:, 2]):.0f}' + (f'; wider balance {ms(g[:, 3])}' if t[0] == 'c' else '') + f'; Gamma_cal {ms(g[:, 5])}')
    log('')
    log('LEVELS on every case, unweighted bins: mean (scatter)')
    for t, *_ in CASES:
        for k in OBJ:
            log(f'  {t}, {SHORT[k]}: ' + '; '.join(f'{STXT[z]} ' + ' | '.join(ms(R[t, k, z, 'lev'][:, s]) for s in range(4)) for z in SETS))
    log('  skies in which the fit of W3 needed the condition of positive factors: ' + '; '.join(f'{t} ' + ' '.join(str(int(R[t, k, 'npos'].sum())) for k in OBJ) for t, *_ in CASES))
    log('  resamples without weights (class A, 2-6 kAU), mean share: ' + '; '.join(f'{t} {R[t, "p1", "nosol"].mean():.5f} paper, {R[t, "wb5", "nosol"].mean():.5f} WB5' for t, *_ in CASES))
    log('')
    log('(d) EXCESSES BY CHANCE: skies of (a) in which the paper\'s Gamma of class A at 2-6 kAU lies more than twice its scatter above its mean')
    g = R['a', 'p1', 'A'][:, 0]
    s = (g[:, 0] - g[:, 0].mean())/g[:, 0].std(ddof=1) > 2
    log(f'  {int(s.sum())} skies of {ns}: mean Gamma {g[s, 0].mean():.4f}, mean Gamma_bal {np.nanmean(g[s, 1]):.4f} (scatter {np.nanstd(g[s, 1], ddof=1):.4f}); correlation of Gamma and Gamma_bal over all skies {np.corrcoef(g[:, 0], g[:, 1])[0, 1]:.4f}')
    # ---- W6 on the skies, (g), (h)
    log('')
    log('W6 ON THE SKIES, by trim (sky and reference alike): mean (scatter) of Gamma and Gamma_bal on (a), on (a) with the speeds of the wide pairs x 1.05, and on (g); a trim is read if both means keep within 0.01 of 1 and of 1.05')
    TT = TRIM + (2.0,)
    tok = {}
    for k in OBJ:
        for z in SETS:
            for b in READ:
                for j, x in enumerate(TT):
                    v = [R[t, k, z, 'trim'][:, j, b - 1] for t in ('a', 'a x1.05', 'g')]
                    tok[k, z, x, b] = bool(all(abs(np.nanmean(v[i][:, c]) - v0) <= 0.01 for i, v0 in ((0, 1.0), (1, 1.05)) for c in (0, 1)))
                    log(f'  {SHORT[k]}, {BINS[b]}, {STXT[z]}, u up to {x:g}: ' + '; '.join(f'{t} Gamma {ms(y[:, 0])}, Gamma_bal {ms(y[:, 1])}{nos(y[:, 1])}' for t, y in zip(('(a)', 'x 1.05', '(g)'), v))
                        + f' => {"PASS" if tok[k, z, x, b] else "FAILED, not read on the sky"}')
    log('')
    log(f'(g) THE MOTION OF UNSEEN COMPANIONS at the shares matched to each sample bin by bin (step K): WB5 {share["wb5"]}, paper {share["p1"]}; {ns} skies; no mark; (h) ONE SHARE AT EVERY SEPARATION, {args.nskyh} skies')
    log('  share of pairs above 1.414, per cent, and mean counts per sky in (1.414, 2] + above 2, by bin; Gamma and Gamma_bal at 2-6 | 6-20 kAU')
    for t in ['a', 'g'] + HT:
        for k in OBJ:
            for z in SETS:
                f, g = R[t, k, z, 'fast'], R[t, k, z]
                log(f'  {t}, {SHORT[k]}, {STXT[z]}: ' + ' | '.join(f'{BINS[s]} {100*np.mean(f[:, s, :2].sum(1)/f[:, s, 2]):.2f} ({f[:, s, 0].mean():.1f} + {f[:, s, 1].mean():.1f} of {f[:, s, 2].mean():.0f})' for s in range(4))
                    + '; Gamma ' + ' | '.join(ms(g[:, b - 1, 0]) for b in READ) + '; Gamma_bal ' + ' | '.join(ms(g[:, b - 1, 1]) for b in READ))
    log('  share of skies in which the paper\'s pairs, all, have at most 5 in (1.414, 2] at 0.2-2 kAU (the sky, step P: 5 of 3,550), at least 19 at 2-6 kAU (19 of 1,672), and both')
    for t in ['a', 'g'] + HT:
        f = R[t, 'p1', 'all', 'fast'][:, :, 0]
        log(f'    {t}: {np.mean(f[:, 0] <= 5):.3f}, {np.mean(f[:, 1] >= 19):.3f}, {np.mean((f[:, 0] <= 5) & (f[:, 1] >= 19)):.3f}')
    # ---- sentences
    ref = {(k, z, b): (np.nanmean(R['a', k, z][:, b - 1, 1]), np.nanstd(R['a', k, z][:, b - 1, 1], ddof=1)) for k in OBJ for z in SETS for b in WIDE}
    dm, ds = (f(R['a', 'p1', 'A'][:, 0, 1] - R['a', 'wb5', 'A'][:, 0, 1]) for f in (np.mean, lambda v: np.std(v, ddof=1)))
    calls, extra = {}, {}
    gmean = np.nanmean(R['g', 'p1', 'A'][:, 0, 1])
    COLS = [c[0] for c in CASES] + ['g']
    for t in COLS:
        c, d = R[t, 'chg'], R[t, 'diff']
        r = {n: np.mean([read_change(*x[:2])[1] == n for x in c]) for n in ('R1 lowers', 'R1 raises')}
        r['R2 differ'] = np.mean([read_R2(*x[:2])[1] == 'R2 differ' for x in d])
        for k, b, n, e in [('p1', 1, 'R1', '')] + [('both', b, 'R3', f' {BINS[b]}') for b in READ]:
            z = (R[t, k, 'A'][:, b - 1, 1] - ref[k, 'A', b][0])/ref[k, 'A', b][1]
            r[f'{n} excess{e}'], r[f'{n} deficit{e}'] = np.mean(z > 2), np.mean(z < -2)
        zb = (R[t, 'p1', 'A'][:, 0, 1] - gmean)/ref['p1', 'A', 1][1]
        r['R1b above'] = np.mean(zb > 2)
        calls[t] = r
        v = R[t, 'p1', 'A'][:, 0, 1] - R[t, 'wb5', 'A'][:, 0, 1]
        extra[t] = {'R1b below': np.mean(zb < -2), 'does not move it': np.mean([read_change(*x[:2])[0] == '"the balance does not move it"' for x in c]), 'the change is not resolved': np.mean(['not resolved' in read_change(*x[:2])[0] for x in c]),
                    'the two samples agree': np.mean(['agree' in read_R2(*x[:2])[0] for x in d]), 'R2 not resolved': np.mean(['not resolved' in read_R2(*x[:2])[0] for x in d]),
                    'R2, 2.5th to 97.5th range leaves out 0 (no reading)': np.mean((d[:, 2] > 0) | (d[:, 3] < 0)), 'R2, difference beyond twice its scatter on (a) (no reading)': np.mean(np.abs(v - dm) > 2*ds)}
    log('')
    log('(e) HOW OFTEN EACH SENTENCE IS MADE, class A; share of skies; columns: ' + ' | '.join(COLS))
    for n in SENT:
        log(f'  {n}: ' + ' | '.join(f'{calls[c][n]:.3f}' for c in COLS))
    log('  not gated, or printed for comparison:')
    for n in extra['a']:
        log(f'  {n}: ' + ' | '.join(f'{extra[c][n]:.3f}' for c in COLS))
    log(f'  difference of Gamma_bal, paper minus WB5, class A, 2-6 kAU, mean (scatter): ' + '; '.join(f'{t} {ms(R[t, "p1", "A"][:, 0, 1] - R[t, "wb5", "A"][:, 0, 1], "+.4f")}' for t in COLS)
        + f'; mean half width of its 5th to 95th range on (a) {np.mean(R["a", "diff"][:, 1] - R["a", "diff"][:, 0])/2:.4f}')
    x = R['a', 'cov']
    log(f'  the 5th to 95th range of Gamma_bal holds 1 on (a): paper {np.mean((x[:, 0] <= 1) & (x[:, 1] >= 1)):.3f}, WB5 {np.mean((x[:, 2] <= 1) & (x[:, 3] >= 1)):.3f}; mean half width of the range of the change on (a) '
        f'{np.mean(R["a", "chg"][:, 1] - R["a", "chg"][:, 0])/2:.4f}')
    log('')

    def rd(v):
        return [round(float(x), 5) for x in v]
    for k in OBJ:
        for z in SETS:
            v = R['a', k, z]
            for j, n in ((0, 'Gamma'), (1, 'bal'), (3, 'wider'), (5, 'cal')):
                rec(log, n, k, z, rd(np.nanmean(v[:, :, j], 0)), rd(np.nanstd(v[:, :, j], 0, ddof=1)))
    for n in SENT:
        rec(log, 'call', n, '', rd([max(calls[t][n] for t in NEWTON)]), rd([calls[c][n] for c in COLS]))
    for k in OBJ:
        for z in SETS:
            v = R['g', k, z][:, :, :2]
            rec(log, 'g', k, z, rd(np.nanmean(v[:, :, 1], 0)), rd(np.nanstd(v[:, :, 1], 0, ddof=1)))
            rec(log, 'g Gamma', k, z, rd(np.nanmean(v[:, :, 0], 0)), rd(np.nanstd(v[:, :, 0], 0, ddof=1)))
            for j, x in enumerate(TT):
                y = [[f(R[t, k, z, 'trim'][:, j, b - 1, 1]) for b in READ] for t, f in (('a', np.nanmean), ('a', lambda v: np.nanstd(v, ddof=1)), ('g', np.nanmean))]
                rec(log, f'trim {x:g}', k, z, [int(tok[k, z, x, b]) for b in READ], [rd(a) for a in y])
    rec(log, 'diff', '', '', rd([dm]), rd([ds]))
    rec(log, 'R0', '', '', rd([best[1.0, 'p1', 'A', 1]]), rd([best[1.0, 'p1', 'all', 1]]))
    log('')
    qg = okbins()
    for k in OBJ:
        for b in WIDE:
            f = {t: [ok[t, v, k, b, z] for z in SETS for v in (1.0, 1.05)] for t in NEWTON}
            fa, fb = all(f['a']), all(f['b+'] + f['b-'])
            fails = [f'({t[0]}){t[1:]} {v:g} {STXT[z]}' for t in NEWTON for z in SETS for v in (1.0, 1.05) if not ok[t, v, k, b, z]]
            log(f'W GATE {k} {b}: a {"PASS" if fa else "FAILED"}, b {"PASS" if fb else "FAILED"}')
            log(f'GATES SUMMARY {SHORT[k]} {BINS[b]}: {"PASS" if fa and fb else "FAILED"} (' + ', '.join(f'({t[0]}){t[1:]} {"PASS" if all(f[t]) else "FAILED"}' for t in NEWTON) + ')'
                + (f'; fails: {", ".join(fails)}' if fails else '') + ('' if qg[b] and fa else ', NOT READ' + ('' if fa else ' (mark (a))') + ('' if qg[b] else ' (the bin failed the gates of steps Q or P)')))
    for x in TT:
        log(f'GATES SUMMARY W6 trim {x:g}: ' + ', '.join(f'{SHORT[k]} {BINS[b]} {STXT[z]} {"PASS" if tok[k, z, x, b] else "FAILED"}' for k in OBJ for b in READ for z in SETS))
    for n in SENT:
        a = max(calls[t][n] for t in NEWTON)
        log(f'GATES SUMMARY sentence "{n}": made on ' + ', '.join(f'{calls[t][n]:.3f} of ({t[0]}){t[1:]}' for t in NEWTON) + f'; {calls["a x1.05"][n]:.3f} of (a) x 1.05, {calls["paper x1.05"][n]:.3f} with the paper\'s 2-6 kAU alone x 1.05'
            f' => {"READ ON THE SKY" if a <= 0.05 else "NOT READ ON THE SKY"}')
    log(f'GATES SUMMARY R0: largest factor on speeds {best[1.0, "p1", "A", 1]:.4f} => {read_R0(best[1.0, "p1", "A", 1])}')
    log(f'gates done in {time.time() - t0:.0f} s')


def okbins():
    """bins that passed the gates of steps Q and P"""
    j, p = JN.Record().ok, P.Record().ok
    return {b: bool(j['a', b] and j['b', b] and p[b]) for b in WIDE}


class Record:
    """the gates record of this version of the program"""
    def __init__(self):
        if not os.path.exists(OUT['gates']):
            raise Stop('gates record data/dr4_wx_weigh_gates.txt absent; run mode gates first')
        L = open(OUT['gates'], encoding='ascii').read().splitlines()
        sha = [x.split()[-1] for x in L if x.startswith('program calcs/dr4_wx_weigh.py SHA-256')]
        if sha[:1] != [WXR.sha256(os.path.abspath(__file__))] or not any(x.startswith('gates done') for x in L):
            raise Stop('the gates record is incomplete or was made by another version of the program; run mode gates again')
        self.a, self.b = {}, {}
        for x in L:
            if x.startswith('W GATE '):
                h, v = x[7:].split(': ')
                k, b = h.split()
                self.a[k, int(b)], self.b[k, int(b)] = 'a PASS' in v, 'b PASS' in v
        self.r = {tuple(a[:3]): (np.array(a[3]), np.array(a[4])) for a in (json.loads(x[4:]) for x in L if x.startswith('REC '))}
        self.call = {n: (float(self.r['call', n, ''][0][0]), bool(self.r['call', n, ''][0][0] <= 0.05)) for n in SENT}


def guard(out, mark, folder, after_stop):
    """reason why a real run is refused, or None"""
    if os.path.exists(out):
        return f'{os.path.basename(out)} exists; the read is made once'
    left = [f for f in sorted(os.listdir(folder)) if f.startswith(STOPPED)] + ([os.path.basename(mark)] if os.path.exists(mark) else [])
    if left and not after_stop:
        return f'an earlier real run did not complete ({", ".join(left)}); a further one needs --after-stop'
    return None


# ------------------------------------------------------------------ sky
def recorded(path):
    """levels and Gamma of step P, all pairs and class A, all colours, with their ranges, as printed by dr4_wx_height.py"""
    out, k, num = {}, {v: a for a, v in SHORT.items()}, r'(\d\.\d{4} \[\d\.\d{4}, \d\.\d{4}\])'
    for x in open(path, encoding='ascii').read().splitlines():
        m = re.match(r'  all colours, (WB5|paper|both), (\S+ kAU), (all|A): \d+ pairs, level ' + num, x)
        if m:
            out['L', k[m[1]], BINS.index(m[2]), m[3]] = m[4]
        m = re.match(r'  all colours, (WB5|paper|both), (\S+ kAU), (all|A): \d+ wide, \d+ close; Gamma ' + num, x)
        if m:
            out['G', k[m[1]], BINS.index(m[2]), m[3]] = m[4]
    if len(out) != 30:
        raise Stop(f'{os.path.basename(path)}: {len(out)} of 30 numbers found')
    return out


def sky(args, log, simulated):
    t0 = time.time()
    tag = 'SIMULATED SKY, NOT DATA' if simulated else 'REAL SKY'
    R = Record()
    okq = okbins()
    okg = {(k, b): okq[b] and R.a[k, b] for k in OBJ for b in WIDE}
    no = 'not read: gate failed'
    log('gates record data/dr4_wx_weigh_gates.txt, made by this version of the program: ' + '; '.join(
        f'{SHORT[k]} {BINS[b]} {"read" if okg[k, b] else "not read"} (a {"PASS" if R.a[k, b] else "FAILED"}, b {"PASS" if R.b[k, b] else "FAILED"})' for k in OBJ for b in READ)
        + '; sentences not read: ' + (', '.join(n for n in SENT if not R.call[n][1]) or 'none'))
    # ---- the sky, set as in dr4_wx_height.sky
    Dc = M.load_samples(not simulated, log)
    p1 = X.P1(not simulated, log, names=('main',), cat=False)
    S4 = p1.S['rv4']['main']
    if simulated:
        sim = M.Simulator(Dc)
        coff = M.common_offset(Dc)
        sim.Q['p1']['has_rv4'] = Dc['p1'].Pm['has_rv4'].astype(bool)
        with X.rv4_mode():
            sim.sky('p1', [4242], alpha=M.ALPHA_P1, comp=0.10)
        s4 = (Dc['p1'].ln + coff['p1'], Dc['p1'].gam)
        sim.sky('wb5', [4242], alpha=M.ALPHA_TRUE, comp=0.10)
        s5 = (Dc['wb5'].ln + coff['wb5'], Dc['wb5'].gam)
        log('SIMULATED: the sky of data/dr4_wx_height_skytest.txt (seed 4242); real photometry; differences of the releases are random numbers')
    else:
        Q = p1.P['rv4']
        s4 = (np.log(np.asarray(Q['vt'], float)[S4.rows]), np.asarray(Q['gam'], float)[S4.rows])
        s5 = Dc['wb5'].sky
    if not all(np.all(np.isfinite(x)) for x in s4 + tuple(s5)):
        raise Stop('non-finite velocities')
    Dc['wb5'].set_sky(*s5)
    S4.set_sky(*s4)
    D = {'wb5': Dc['wb5'], 'p1': S4}
    q = FM.make(D, 'all')
    q.set()
    F = FM.Forms(q)
    C = FM.gpu_counts(M.Counts(2000), q)
    form = P.fitted(F, C)
    JQ = JN.Jeans(q, WXR.bank(1_000_000, 101))
    JQ.sky()
    H = P.Height(D, log)
    L = P.Look(q, JQ, F, H.cls, H.red)
    # ---- identity
    src = 'dr4_wx_height_skytest.txt' if simulated else 'dr4_wx_height_sky.txt'
    log('')
    log(f'IDENTITY [{tag}], (f): levels and Gamma of step P through its own functions, 2,000 resamples, against data/{src}; the run stops here if a line fails')
    want, good = recorded(os.path.join(DATA, src)), True
    V = {(k, s): L.vals(k, s, form[k]) for k in OBJ for s in range(3)}
    TP = {(k, s): L.table(k, s, form[k], V[k, s]) for k in OBJ for s in range(3)}
    TPB = {(k, s): L.table_boot(k, s, form[k], C) for k in OBJ for s in range(3)}
    old = {}
    for k in OBJ:
        for z, c in (('all', None), ('A', 0)):
            for s in range(3):
                a, b, _ = P.level(TP[k, s], 0, c)
                x, y, _ = P.level(TPB[k, s], 0, c)
                old['L', k, s, z] = a/b, x/y
            for b in READ:
                old['G', k, b, z] = P.gamma(TP[k, b], TP[k, 0], 0, c, k == 'both'), P.gamma(TPB[k, b], TPB[k, 0], 0, c, k == 'both', TP[k, b], TP[k, 0])
    for key, (v, vb) in old.items():
        a, k, s, z = key
        t = f'{v:.4f} {J.pct(vb)}'
        good &= t == want[key]
        log(f'  {SHORT[k]:>5s}, {z:>3s}, {"level" if a == "L" else "Gamma"} {BINS[s]}: {t}; recorded {want[key]}  {"PASS" if t == want[key] else "FAIL"}')
    if not good:
        raise Stop('the identity failed; no new number was computed')
    # ---- set-up of step W
    w = Weigh(H, L)
    B = {(k, s): w.cols(k, s, V[k, s]) for k in OBJ for s in range(3)}
    MK = {(k, s, z): L.cat(k, s, H.cls) == 0 if z == 'A' else np.ones(len(B[k, s]), bool) for k in OBJ for s in range(3) for z in SETS}
    T = {(k, s, z): w.table(k, s, B[k, s], MK[k, s, z]) for k, s, z in MK}
    TB = {(k, s, z): w.table_boot(k, s, B[k, s], C, MK[k, s, z]) for k, s, z in MK}
    e = max([abs(ratio(T[k, s, z].sum(0)) - old['L', k, s, z][0]) for k, s, z in MK]
            + [np.max(np.abs(gammas(TB[k, b, z], TB[k, 0, z], k == 'both', [None], T[k, 0, z])[0][0] - old['G', k, b, z][1])) for k in OBJ for b in READ for z in SETS])
    log(f'the sums of this program against step P: largest difference {e:.0e}')
    if not e < 1e-9:
        raise Stop('the sums of this program are not those of step P')
    U = {nm: np.exp(q.S[nm].ln) for nm in NAMES}
    # ---- W0
    wzero(w, JQ, form, log, 'eccentricities of the reference: the form fitted on this sky (the reading is that of the gates record)')
    # ---- W1, W2
    log('')
    log(f'W1, W2 [{tag}]. WIDE OVER CLOSE WITH THE KINDS OF STARS BALANCED; [5th, 95th] of 2,000 resamples, weights solved again in each; Newtonian skies of (a): mean (scatter)')
    gm = {}
    for k in OBJ:
        for b in READ:
            if not okg[k, b]:
                log(f'  {SHORT[k]}, {BINS[b]}: {no}')
                continue
            for z in SETS:
                mw, mc = MK[k, b, z], MK[k, 0, z]
                g, gb = old['G', k, b, z]
                a = B[k, b], B[k, 0], w.Z(k, b), w.Z(k, 0), mw, mc
                v, ne, lc = w.bal(*a)
                h = f'{SHORT[k]}, {BINS[b]}, {STXT[z]}'
                if not np.isfinite(v):
                    log(f'  {h}: the composition of the wide bin lies outside what the close pairs span: no weights exist, the number is not formed; Gamma {g:.4f} {J.pct(gb)}')
                    continue
                vb = w.bal_boot(k, b, *a, C)
                gm[k, b, z] = v, vb, g, gb
                sk = {n: R.r[n, k, z] for n in ('bal', 'Gamma', 'wider')}
                st = {n: f'(skies {x[0][b - 1]:.4f} ({x[1][b - 1]:.4f}))' for n, x in sk.items()}
                log(f'  {h}: Gamma_bal {v:.4f} {J.pct(vb)} {st["bal"]}, Gamma {g:.4f} {J.pct(gb)} {st["Gamma"]}, change {v - g:+.4f} {J.pct(vb - gb, "+")}; effective number {ne:.0f} of {int(mc.sum())} close pairs; '
                    f'level of the wide bin {level_of(B[k, b][mw, :4].sum(0)):.4f}, of the balanced close pairs {lc:.4f}, unweighted {level_of(B[k, 0][mc, :4].sum(0)):.4f}; resamples without weights {int(np.sum(np.isnan(vb)))}'
                    + ('' if R.b[k, b] else '; mark (b) of this bin FAILED'))
                a = B[k, b], B[k, 0], w.Z(k, b, wider=True), w.Z(k, 0, wider=True), mw, mc
                x, nx, _ = w.bal(*a)
                if np.isfinite(x):
                    xb = w.bal_boot(k, b, *a, C)
                    log(f'      W2, balanced in distance, total mass and G of the brighter star too (no reading): {x:.4f} {J.pct(xb)} {st["wider"]}, effective number {nx:.0f}; resamples without weights {int(np.sum(np.isnan(xb)))}')
                else:
                    log('      W2, balanced in distance, total mass and G of the brighter star too: no weights exist')
    dif = {}
    log('  the paper\'s pairs minus the test\'s sample')
    for b in READ:
        for z in SETS:
            if ('p1', b, z) in gm and ('wb5', b, z) in gm:
                a, c = gm['p1', b, z], gm['wb5', b, z]
                dif[b, z] = a[0] - c[0], a[1] - c[1]
                log(f'  {BINS[b]}, {STXT[z]}: Gamma_bal {a[0] - c[0]:+.4f} {J.pct(a[1] - c[1], "+")}; Gamma {a[2] - c[2]:+.4f} {J.pct(a[3] - c[3], "+")}')
    # ---- W3
    log('')
    log(f'W3 [{tag}]. AN EFFECTIVE CORRECTION FITTED ON THE PAIRS AT 0.2 to 2 kAU, no reading: g = a (by fifth of M_G) + b delta + e delta^2; [5th, 95th]')
    th, tb = {}, {}
    NAMEF = {'full': 'all close pairs', 'slow': 'without the pairs above 1.414'}
    for k in OBJ:
        slow = L.cat(k, 0, U) <= FAST
        for fm, keep in (('full', None), ('slow', slow)):
            th[k, fm], n0 = positive(*w.moments(k, B[k, 0], keep=keep))
            tb[k, fm], n1 = positive(*w.moments(k, B[k, 0], C, keep))
            a, x = th[k, fm], tb[k, fm]
            log(f'  {SHORT[k]}, {NAMEF[fm]} ({int(np.sum(B[k, 0][:, 1]*(slow if fm == "slow" else 1)))} of {len(slow)}): ' + ', '.join([f'a {n} {a[j]:.4f} {J.pct(x[:, j])}' for j, n in enumerate(FIFTH)]
                + [f'{n} {a[j]:+.4f} {J.pct(x[:, j], "+")}' for j, n in ((5, 'b'), (6, 'e'))]) + f'; condition of positive factors needed: {"yes" if n0 else "no"}, in {n1} resamples')
    log('  the factor g by fifth of M_G, bright to faint, at three heights')
    for k in OBJ:
        for d in (0.0, -0.6, 0.6):
            a, x = (y[..., :5] + (y[..., 5]*d + y[..., 6]*d*d)[..., None] for y in (th[k, 'full'], tb[k, 'full']))
            log(f'    {SHORT[k]}, delta {d:+.1f}: ' + ' | '.join(f'{a[j]:.4f} {J.pct(x[:, j])}' for j in range(5)))
    for k in OBJ:
        for b in READ:
            if not okg[k, b]:
                log(f'  {SHORT[k]}, {BINS[b]}: {no}')
                continue
            for z in SETS:
                y = []
                for fm in ('full', 'slow'):
                    g0, g1 = gammas(T[k, b, z], T[k, 0, z], k == 'both', [None, th[k, fm]])
                    b0, b1 = gammas(TB[k, b, z], TB[k, 0, z], k == 'both', [None, tb[k, fm]], T[k, 0, z])
                    y.append(f'{NAMEF[fm]}: level predicted {g0[1]/g1[1]:.4f} {J.pct(b0[1]/b1[1])}, close bin {g0[2]/g1[2]:.4f} {J.pct(b0[2]/b1[2])}, Gamma_cal {g1[0]:.4f} {J.pct(b1[0])}'
                             + (f' (skies {R.r["cal", k, z][0][b - 1]:.4f} ({R.r["cal", k, z][1][b - 1]:.4f}))' if fm == 'full' else ''))
                log(f'  {SHORT[k]}, {BINS[b]}, {STXT[z]}: level observed {g0[1]:.4f} {J.pct(b0[1])}; ' + '; '.join(y))
    # ---- W4
    log('')
    log(f'W4 [{tag}]. DESCRIPTIONS, no sentence: level in the close bin | at 2-6 kAU, [5th, 95th] (pairs), by parts; edges of thirds from the three closer bins of both samples')

    def G(f):
        return {nm: np.asarray(f(D[nm].Pm), float) for nm in NAMES}

    def thirds(d, n=3, own=False):
        """(names of the parts, part of every pair or -1)"""
        sel = {nm: np.isfinite(d[nm]) for nm in NAMES}
        in3 = {nm: sel[nm] & (q.S[nm].sb < 3) for nm in NAMES}
        pq = 100*np.arange(1, n)/n
        ed = np.percentile(np.concatenate([d[nm][in3[nm]] for nm in NAMES]), pq)
        lab = {nm: np.where(sel[nm], np.searchsorted(np.percentile(d[nm][in3[nm]], pq) if own else ed, np.nan_to_num(d[nm])), -1) for nm in NAMES}
        return ([f'quarter {i + 1}' for i in range(n)] if own else [f'to {ed[0]:.3g}'] + [f'{x:.3g} to {y:.3g}' for x, y in zip(ed, ed[1:])] + [f'above {ed[-1]:.3g}']), lab
    chg, rvd = P.release_change(D, simulated), P.rv_change(D, simulated, log)
    small, big = (G(lambda Z, f=f: f(Z['m1'], Z['m2'])) for f in (np.minimum, np.maximum))
    gb_ = G(lambda Z: np.minimum(Z['g1_e'], Z['g2_e']))
    prop = (('G of the brighter star', (['to 13', 'above 13'], {nm: (gb_[nm] > 13).astype(int) for nm in NAMES})), ('G of the fainter star', thirds(G(lambda Z: np.maximum(Z['g1_e'], Z['g2_e'])))),
            ('M_G of the heavier star', thirds({nm: np.where(H.mass[nm][:, 0] >= H.mass[nm][:, 1], H.mg[nm][:, 0], H.mg[nm][:, 1]) for nm in NAMES})),
            ('mass ratio', thirds({nm: small[nm]/big[nm] for nm in NAMES})), ('total mass', thirds({nm: small[nm] + big[nm] for nm in NAMES})), ('distance, pc', thirds(G(lambda Z: Z['dist_pc']))),
            ('galactic latitude, |b|', thirds(G(lambda Z: P.gal_lat(Z['ra1'], Z['dec1'])))),
            ('mean BP-RP of the two stars', thirds({nm: np.where(P.valid(H.col[nm]).all(1), np.where(P.valid(H.col[nm]), H.col[nm], 0).mean(1), np.nan) for nm in NAMES})),
            ('class of height', (['A', 'B', 'L', 'rest'], H.cls)), ('larger ruwe', thirds(G(lambda Z: np.maximum(Z['ruwe1_d'], Z['ruwe2_d'])), 4, True)),
            ('difference between the releases, formal errors', thirds(chg)), ('radial velocity of both stars', (['no', 'yes'], {nm: np.isfinite(rvd[nm][0]).astype(int) for nm in NAMES})))
    for title, (names, lab) in prop:
        for k in OBJ:
            y = []
            for i, n in enumerate(names):
                x = []
                for s in (0, 1):
                    m = L.cat(k, s, lab) == i
                    x.append(f'({int(m.sum())})' if m.sum() < NMIN else f'{level_of(B[k, s][m, :4].sum(0)):.3f} {J.pct(level_of(w.sums_boot(k, s, B[k, s][:, :4], C, m)), d=3)} ({int(m.sum())})')
                y.append(f'{n}: ' + ' | '.join(x))
            log(f'  {title}, {SHORT[k]}: ' + '; '.join(y))
    # ---- W5
    log('')
    log(f'W5 [{tag}]. PAIRS ABOVE THE BOUND: counts with speeds in units of the photometric masses (step P) and with the effective correction, u / sqrt(G)')
    for k in OBJ:
        for s in range(3):
            u, g = L.cat(k, s, U), L.cat(k, s, w.X) @ th[k, 'full']
            f = L.bands(k, s, form[k])[:, :, 0].sum(0)
            y = [f'{t} 1.414-2: {int(np.sum((x > FAST) & (x <= 2)))}, above 2: {int(np.sum(x > 2))}' for t, x in (('photometric', u), ('corrected', u/np.sqrt(g)))]
            log(f'  {SHORT[k]}, {BINS[s]}, {len(u)} pairs: ' + '; '.join(y) + f'; reference {f[2] + f[3]:.2f}, {f[4]:.2f}; G of the pairs {g.min():.3f} to {g.max():.3f}')
    # ---- W6
    log('')
    log(f'W6 [{tag}]. BY TRIM, a description: Gamma and Gamma_bal with the pairs up to u, sky and reference trimmed alike; [5th, 95th]; skies: mean of Gamma_bal on (a) (scatter) and on (g)')
    for k in OBJ:
        for b in READ:
            if not okg[k, b]:
                log(f'  {SHORT[k]}, {BINS[b]}: {no}')
                continue
            for z in SETS:
                y = []
                for x in TRIM + (2.0,):
                    flag, sk = R.r[f'trim {x:g}', k, z]
                    if not flag[b - 1]:
                        y.append(f'u up to {x:g}: not read: gate')
                        continue
                    mw, mc = MK[k, b, z], MK[k, 0, z]
                    Bw, Bc = (w.tcols(k, s, form[k], x) for s in (b, 0))
                    g = gammas(w.table(k, b, Bw, mw), w.table(k, 0, Bc, mc), k == 'both', [None])[0][0]
                    gb = gammas(w.table_boot(k, b, Bw, C, mw), w.table_boot(k, 0, Bc, C, mc), k == 'both', [None], w.table(k, 0, Bc, mc))[0][0]
                    a = Bw, Bc, w.Z(k, b), w.Z(k, 0), mw, mc
                    v = w.bal(*a)[0]
                    y.append(f'u up to {x:g} ({int(Bw[mw, 1].sum())}, {int(Bc[mc, 1].sum())} pairs): Gamma {g:.4f} {J.pct(gb)}, Gamma_bal ' + (f'{v:.4f} {J.pct(w.bal_boot(k, b, *a, C))}' if np.isfinite(v) else 'no weights exist')
                             + f' (skies {sk[0][b - 1]:.4f} ({sk[1][b - 1]:.4f}), {sk[2][b - 1]:.4f})')
                log(f'  {SHORT[k]}, {BINS[b]}, {STXT[z]}: ' + '; '.join(y))
    # ---- W7
    log('')
    log(f'W7 [{tag}]. COUNTS of pairs by u: in (1.414, 2] and in (2, 4], all pairs (class A); in brackets the reference for all pairs')
    for k in OBJ:
        y = []
        for s in range(4):
            u, a = L.cat(k, s, U), L.cat(k, s, H.cls) == 0
            v = np.concatenate([cp.asnumpy(cp.stack([(L.prob(nm, s, form[k][s])*((JQ.D[nm, s, 'main'][2] > lo) & (JQ.D[nm, s, 'main'][2] <= hi))).sum(1) for lo, hi in ((FAST, 2), (2, 4))], 1)) for nm in L.ns(k)]).sum(0)
            n = [[int(np.sum(m & (u > lo) & (u <= hi))) for lo, hi in ((FAST, 2), (2, 4))] for m in (np.ones(len(u), bool), a)]
            y.append(f'{BINS[s]} {n[0][0]} and {n[0][1]} of {len(u)} ({n[1][0]} and {n[1][1]} of {int(a.sum())}) [{v[0]:.2f}, {v[1]:.2f}]')
        log(f'  {SHORT[k]}: ' + ' | '.join(y))
    # ---- readings
    log('')
    log(f'READINGS OF W [{tag}], class A; all pairs beside')
    log(f'  R0, from the gates record: largest factor on speeds {R.r["R0", "", ""][0][0]:.4f} (all pairs {R.r["R0", "", ""][1][0]:.4f}) => {read_R0(R.r["R0", "", ""][0][0])}')

    def beside(k, b):
        if (k, b, 'all') in gm:
            v, vb, g, gb = gm[k, b, 'all']
            m, s = (x[b - 1] for x in R.r['bal', k, 'all'])
            log(f'      all pairs: Gamma_bal {v:.4f} {J.pct(vb)}, distance {(v - m)/s:+.2f}; Gamma {g:.4f}; change {v - g:+.4f} {J.pct(vb - gb, "+")}')
    if ('p1', 1, 'A') in gm:
        v, vb, g, gb = gm['p1', 1, 'A']
        m, s = (x[0] for x in R.r['bal', 'p1', 'A'])
        z, t, n = read_gamma(v, m, s, 'R1')
        log(f'  R1, the paper\'s pairs, {BINS[1]}: Gamma_bal {v:.4f} {J.pct(vb)}; skies {m:.4f}, scatter {s:.4f}; distance {z:+.2f} => {P.say(R.call, n, t)}')
        mg = R.r['g', 'p1', 'A'][0][0]
        z, t, n = read_R1b(v, mg, s)
        log(f'      R1b, the skies of (g), companions\' motion at the matched share: mean {mg:.4f}, their scatter {R.r["g", "p1", "A"][1][0]:.4f}; distance in scatters of (a) {z:+.2f} => {P.say(R.call, n, t)}')
        p = rng4(vb - gb)
        t, n = read_change(*p[:2])
        log(f'      Gamma {g:.4f} {J.pct(gb)}; change {v - g:+.4f} [{p[0]:+.4f}, {p[1]:+.4f}], tolerance {TOL} => {P.say(R.call, n, t)}')
        beside('p1', 1)
    else:
        log(f'  R1: {no if not okg["p1", 1] else "no weights exist"}')
    if (1, 'A') in dif:
        d, db = dif[1, 'A']
        p = rng4(db)
        t, n = read_R2(*p[:2])
        m, s = (x[0] for x in R.r['diff', '', ''])
        log(f'  R2, paper minus the test\'s sample, {BINS[1]}: {d:+.4f} [{p[0]:+.4f}, {p[1]:+.4f}] => {P.say(R.call, n, t)}')
        log(f'      beside it, no reading: 2.5th to 97.5th [{p[2]:+.4f}, {p[3]:+.4f}]; skies of (a) {m:+.4f}, scatter {s:.4f}, distance {(d - m)/s:+.2f}' + ('; all pairs {:+.4f} {}'.format(dif[1, 'all'][0], J.pct(dif[1, 'all'][1], '+')) if (1, 'all') in dif else ''))
    else:
        log(f'  R2: {no if not (okg["p1", 1] and okg["wb5", 1]) else "no weights exist"}')
    for b in READ:
        if ('both', b, 'A') not in gm:
            log(f'  R3, {BINS[b]}: {no if not okg["both", b] else "no weights exist"}')
            continue
        v, vb, g, gb = gm['both', b, 'A']
        m, s = (x[b - 1] for x in R.r['bal', 'both', 'A'])
        z, t, n = read_gamma(v, m, s, 'R3', b)
        log(f'  R3, both samples as one, {BINS[b]}: Gamma_bal {v:.4f} {J.pct(vb)}; skies {m:.4f}, scatter {s:.4f}; distance {z:+.2f} => {P.say(R.call, n, t)}; Gamma {g:.4f} {J.pct(gb)}')
        beside('both', b)
    log('  an excess that remains is not read as stronger gravity; a value that does not differ does not show that the masses were the cause unless the balance lowered it; no verdict on a law of gravity is drawn')
    log(f'{tag}: done in {time.time() - t0:.0f} s')


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['selftest', 'gates', 'skytest', 'sky'])
    ap.add_argument('--synthetic', action='store_true', help='with sky: simulated velocities, no measured one (the same as mode skytest)')
    ap.add_argument('--after-stop', action='store_true', help='allow a real run after one that did not complete')
    ap.add_argument('--nsky', type=int, default=800)
    ap.add_argument('--nskyh', type=int, default=200, help='skies per case of (h)')
    ap.add_argument('--nboot', type=int, default=2000)
    ap.add_argument('--trial', help='write the record to this file instead (trial runs; not for the real sky)')
    args = ap.parse_args()
    name = 'skytest' if args.mode == 'sky' and args.synthetic else args.mode
    real = name == 'sky'
    if real:
        if args.trial or args.nboot != 2000:
            raise SystemExit('STOP: --trial and another number of resamples are not for the real sky')
        why = guard(OUT['sky'], MARK, DATA, args.after_stop)
        if why:
            raise SystemExit('STOP: ' + why)
        try:
            Record()                                      # before the marker: a missing gates record is not a started read
            okbins()
        except Stop as e:
            raise SystemExit(f'STOP: {e}')
        cp.zeros(1).sum().item()                          # and a GPU that does not answer
        with open(MARK, 'a', encoding='ascii', newline='\n') as f:
            f.write(f'real run of calcs/dr4_wx_weigh.py started {WXR.utcnow()}\n')
    lines, t = [], time.time()

    def log(s):
        ind = ' '*(len(s) - len(s.lstrip()))
        for x in textwrap.wrap(s, 198, subsequent_indent=ind + ' '*6, break_long_words=False, break_on_hyphens=False) or ['']:
            print(x, flush=True)
            lines.append(x)
    log(f'dr4_wx_weigh.py mode {name}{" --after-stop" if args.after_stop else ""}; started {WXR.utcnow()} (UTC, from the clock)')
    log(f'program calcs/dr4_wx_weigh.py SHA-256 {WXR.sha256(os.path.abspath(__file__))}')
    for f in ('height', 'jeans', 'form', 'uneq', 'rad', 'idx', 'read', 'common', 'e3', 'match', 'p1pairs', 'noise'):
        log(f'imported calcs/dr4_wx_{f}.py SHA-256 {WXR.sha256(os.path.join(HERE, f"dr4_wx_{f}.py"))}' + (' (asserted)' if f in ('read', 'common') else ''))
    out, done = args.trial or OUT[name], False
    try:
        {'selftest': lambda: selftest(args, log), 'gates': lambda: gates(args, log), 'skytest': lambda: sky(args, log, True), 'sky': lambda: sky(args, log, False)}[name]()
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
