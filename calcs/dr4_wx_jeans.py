"""WX looks, step Q: a statistic that needs no eccentricity law (DR4-OPEN-READ.md, twenty-sixth
dated addition). Descriptive; no test, no letter, no archive query.

IMPORTS calcs/dr4_wx_form.py (step F) and through it dr4_wx_uneq.py, dr4_wx_rad.py, dr4_wx_idx.py,
dr4_wx_match.py, dr4_wx_read.py and the earlier programs, unchanged. Needs the GPU (cupy).

Modes (repository root):
  py -X utf8 calcs/dr4_wx_jeans.py selftest        unit checks on simulated orbits and skies
  py -X utf8 calcs/dr4_wx_jeans.py gates           gates (a), (b), (e); (c), (d); counts of the readings
  py -X utf8 calcs/dr4_wx_jeans.py sky --synthetic the code path of `sky` on simulated velocities
  py -X utf8 calcs/dr4_wx_jeans.py sky             THE REAL READ (once, after the commit; reads the gates record)
Every mode but `sky` without --synthetic removes the measured velocities at loading.
A real run leaves data/dr4_wx_jeans_sky_started.txt while it runs and, if it does not complete,
data/dr4_wx_jeans_sky_stopped_<time>.txt; either blocks a further real run unless --after-stop.

Definitions.
 u = v~, the relative velocity in units of sqrt(G M / s); gam its folded angle to the line joining
 the stars. The larger of u_par^2, u_perp^2 is u^2 cos^2(gam) or u^2 sin^2(gam), the smaller is u^2
 minus it, so that the two add up to u^2 to the last bit.
 n_par, n_perp: diagonal of the pair's DR4 covariance of the relative proper motion, formal errors
 times the factor k of step N, rotated to (along, across) and in scaled units (the matrix that
 dr4_wx_read.prep draws the noise from).
 C = lambda mean(u_par^2 - n_par) + mu mean(u_perp^2 - n_perp) over pairs with u <= trim (2).
 lambda, mu from alpha = 1.6 by the Gamma functions of the plan.
 Reference: the draws of dr4_wx_read.Ref (same seed, 200 per pair) made again with their two
 components; weights of the eccentricity form, the separation law and the catalogue's cut, adding
 up to 1 over the draws of a pair; C_ref = the same means over the draws with u <= trim.
 Gamma = sqrt{[C_sky / C_ref]_wide / [C_sky / C_ref]_close}. Both as one: the pairs and weights of
 dr4_wx_match.Contrast (close pairs brought to the wide pairs' cells of mass and distance).
 Ranges: the resamples of dr4_wx_match.Counts; sky and reference resampled together, form held.
 Numbers of steps R and F: dr4_wx_form.Forms.number.
"""
import argparse
import json
import math
import os
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import dr4_wx_form as FM      # noqa: E402  (wraps dr4_wx_read.ecc_weight so that a form can be named)
import dr4_wx_rad as J        # noqa: E402
import dr4_wx_idx as X        # noqa: E402
import dr4_wx_match as M      # noqa: E402  (asserts the hashes of dr4_wx_read and dr4_wx_common)
import dr4_wx_read as WXR     # noqa: E402
import cupy as cp             # noqa: E402

NAMES, BINS, WIDE, OBJ = M.NAMES, M.BINS, (1, 2, 3), J.OBJ
DATA = os.path.join(ROOT, 'data')
OUT = {k: os.path.join(DATA, f'dr4_wx_jeans_{k}.txt') for k in ('selftest', 'gates', 'sky', 'skytest')}
MARK = os.path.join(DATA, 'dr4_wx_jeans_sky_started.txt')
STOPPED = 'dr4_wx_jeans_sky_stopped'
Stop = X.Stop
ALPHA = 1.6
ALPHAS = (1.0, 1.3, 1.6, 2.0)
TRIMS = (np.inf, 1.5, 2.0, 2.5)
T0 = 2                                     # position of the plan's trim in TRIMS
TTXT = ('no trim', 'trim 1.5', 'trim 2.0', 'trim 2.5')
TWO, OFF, ONE = FM.TWO, FM.OFF, FM.ONE
TRUTHS = (('index 0.5', ((0.5, 0.0),)*4), ('index 1.0', ((1.0, 0.0),)*4), ('index 1.6', ((1.6, 0.0),)*4), ('index 2.5', ((2.5, 0.0),)*4),
          ('two-part (a)', TWO), ('two-part (a2)', OFF))
KAP = (1.05, 0.95)
TIMES = (0, 1, 2, 4)                       # multiples of the matched share of companions
# step F: numbers at 2-6 and 6-20 kAU and the fitted forms (index of the power law, share) of the four bins
F_REAL = {'wb5': ((0.9677, 0.9994), (1.0, 0.10, 1.0, 0.08, 1.1, 0.02, 0.7, 0.00)),
          'p1': ((1.0355, 0.9869), (1.1, 0.06, 0.9, 0.16, 1.0, 0.06, 0.5, 0.00)),
          'both': ((0.9865, 0.9947), (1.1, 0.08, 1.0, 0.10, 1.1, 0.02, 0.6, 0.00))}
F_SYN = {'wb5': ((0.9688, 1.0017), (1.5, 0.02, 1.4, 0.00, 1.2, 0.00, 0.9, 0.06)),
         'p1': ((0.9919, 0.9564), (1.5, 0.00, 1.9, 0.02, 1.2, 0.02, 0.7, 0.00)),
         'both': ((1.0027, 1.0137), (1.4, 0.02, 1.6, 0.00, 1.2, 0.00, 0.8, 0.04))}
F_READ = (1, 2)                            # bins in which the number of step F passed its gates


def coef(alpha):
    """(lambda, mu) of the plan"""
    g = math.gamma
    mu = g((alpha + 1)/2)*g((alpha + 5)/2)/(g((alpha + 2)/2)*g((alpha + 4)/2))
    return (alpha + 1)*mu, mu


LAM, MU = coef(ALPHA)


def grid(form):
    """positions (i, j) on the grid of dr4_wx_form of a form per bin given by its values"""
    out = []
    for a, w in form:
        i, j = int(round(10*a)), int(round(50*w))
        assert abs(FM.AS[i] - a) < 1e-9 and abs(FM.WS[j] - w) < 1e-9
        out.append((i, j))
    return out


REF1, REF2, REFONE, REFTWO = grid(((1.0, 0.0),)*4), grid(((2.0, 0.0),)*4), grid(ONE), grid(TWO)


# ------------------------------------------------------------------ components
def split(ln, gam):
    """(u, u_par^2, u_perp^2) from ln v~ and the folded angle; the two squares add up to u^2 bit for bit"""
    u = np.exp(ln)
    u2 = u*u
    t = np.radians(gam)
    along = gam < 45
    big = u2*np.where(along, np.cos(t), np.sin(t))**2
    big = np.minimum(big, u2)
    small = u2 - big
    return u, np.where(along, big, small), np.where(along, small, big)


def noise_var(Q):
    """(n, 2) noise variances along and across in scaled units, from the matrix dr4_wx_read.prep draws from"""
    return np.stack([Q['LD'][:, 0, 0]**2 + Q['LD'][:, 0, 1]**2, Q['LD'][:, 1, 0]**2 + Q['LD'][:, 1, 1]**2], 1)


def redraw(ref, B, depth=True, persp=True, seed=303):
    """the draws of a dr4_wx_read.Ref again: bank positions, DR4 vector, passed the cut; optionally without the term of the depth of
    the pair or the term of the radial velocity"""
    rng = np.random.default_rng(seed)
    Q = dict(ref.Q)
    if not depth:
        Q['vtan'] = np.zeros_like(Q['vtan'])
    if not persp:
        Q['th'] = np.zeros_like(Q['th'])
    idx = rng.integers(0, len(B['e']), (ref.N, ref.K))
    uO, uE = WXR.observe(Q, B, idx, rng, 1.0, 35.0)
    return idx, uO, WXR.passes(Q, uE)


class Jeans:
    """per pair sums of sky and reference for a dr4_wx_uneq.Part, and what is made of them.
    A per-pair array holds, for every trim, the sums over the kept draws of w (u_par^2 - n_par), w (u_perp^2 - n_perp), w"""
    def __init__(self, q, B, variants=False):
        self.q, self.D, self.cache, self.n = q, {}, {}, {}
        self.W, self.WE = {}, {}
        for nm in NAMES:
            S = q.S[nm]
            nv = noise_var(S.ref.Q)
            for v, kw in (('main', {}),) + ((('nodepth', dict(depth=False)), ('norv', dict(persp=False)), ('bare', dict(depth=False, persp=False))) if variants else ()):
                idx, uO, ok = redraw(S.ref, B, **kw)
                if v == 'main':
                    self.same = getattr(self, 'same', True) and np.array_equal(ok, S.ref.p0) and np.array_equal(
                        np.log(np.hypot(uO[..., 0], uO[..., 1])).astype(np.float32), S.ref.l0)
                for s in range(4):
                    r = S.rows[S.pos[s]]
                    self.n[nm, s] = nv[r]
                    a, b = uO[r, :, 0]**2, uO[r, :, 1]**2
                    self.D[nm, s, v] = [cp.asarray(x) for x in (S.ref.e[r], S.ref.ws[r]*ok[r], np.sqrt(a + b), a - nv[r, None, 0], b - nv[r, None, 1])]
                del idx, uO, ok
        if not self.same:
            raise Stop('the draws of the reference could not be made again bit for bit')

    def ref(self, nm, s, f, v='main'):
        """per-pair array of the reference at the form f = (i, j) of the grid"""
        k = (nm, s, tuple(f), v)
        if k not in self.cache:
            e, base, u, a, b = self.D[nm, s, v]
            x, w = float(FM.AS[f[0]]), float(FM.WS[f[1]])
            box = ((e >= 0.95) & (e <= WXR.E_MAX))*WXR.E_MAX/(WXR.E_MAX - 0.95)
            p = base*((1 - w)*(x + 1)*e**x/WXR.E_MAX**x + w*box)
            t = p.sum(1, keepdims=True)
            p = p*cp.where(t > 0, 1/cp.where(t > 0, t, 1.0), 0.0)
            self.cache[k] = cp.asnumpy(cp.stack([cp.stack([(p*m*a).sum(1), (p*m*b).sum(1), (p*m).sum(1)], 1) for m in (u <= c for c in TRIMS)]))
        return self.cache[k]

    def sky(self):
        """per-pair arrays of the sky now set (ln, gam of the samples of the part)"""
        self.o = {}
        for nm in NAMES:
            S = self.q.S[nm]
            u, a, b = split(S.ln, S.gam)
            for s in range(4):
                p, nv = S.pos[s], self.n[nm, s]
                m = np.stack([u[p] <= c for c in TRIMS])*1.0
                self.o[nm, s] = np.stack([m*(a[p] - nv[:, 0]), m*(b[p] - nv[:, 1]), m], 2)

    # ---- means: (trims, resamples, 2) = mean(u_par^2 - n_par), mean(u_perp^2 - n_perp)
    @staticmethod
    def means(x, W):
        if isinstance(W, cp.ndarray):
            y = cp.asnumpy(cp.stack([W @ cp.asarray(t) for t in x]))
        else:
            y = np.stack([W @ t for t in x])
        return y[..., :2]/y[..., 2:]

    def parts(self, k, s, form, v='main'):
        ns = NAMES if k == 'both' else (k,)
        return (np.concatenate([self.o[nm, s] for nm in ns], 1) if v == 'main' and hasattr(self, 'o') else None,
                np.concatenate([self.ref(nm, s, form[s], v) for nm in ns], 1))

    def weights(self, k, b, g, boot):
        c = self.q.con[k][b]
        if not boot:
            return np.asarray(c.w1[g], float)
        if (k, b, g) not in self.W:
            self.W[k, b, g] = cp.asarray(c.wb[g], cp.float64)
        return self.W[k, b, g]

    def groups(self, k, b, form, boot=False):
        """[(sky means, reference means) of the wide group, of the close group], pair weights of the contrast"""
        out = []
        for g, s in ((0, b), (1, 0)):
            assert [(p[0].name, p[1]) for p in self.q.con[k][b].g[g].parts] == [(nm, s) for nm in (NAMES if k == 'both' else (k,))]
            W = self.weights(k, b, g, boot)
            out.append(tuple(self.means(x, W) for x in self.parts(k, s, form)))
        return out

    def equal(self, k, s, form, C=None, v='main'):
        """(sky means, reference means) of a bin, every pair counted once; C: resamples of the pairs"""
        o, r = self.parts(k, s, form, v)
        if C is None:
            W = np.ones((1, r.shape[1]))
        else:
            ns = NAMES if k == 'both' else (k,)
            W = cp.concatenate([C[nm][:, cp.asarray(self.q.S[nm].pos[s])] for nm in ns], 1).astype(cp.float64)
        return None if o is None else self.means(o, W), self.means(r, W)


def cval(m, alpha=ALPHA):
    l, u = coef(alpha)
    return l*m[..., 0] + u*m[..., 1]


def gamma(G):
    """(trims, resamples) from Jeans.groups"""
    (ow, rw), (oc, rc) = G
    return np.sqrt(cval(ow)/cval(rw)/(cval(oc)/cval(rc)))


def q2(G, alpha=ALPHA):
    """square root of the ratio of C of the sky alone, wide over close"""
    return np.sqrt(cval(G[0][0], alpha)/cval(G[1][0], alpha))


def put_sky(sim, q, seed, i, truth, kap=1.0, share=None, vr=35.0, Q=None, samp=None):
    """one simulated sky as in dr4_wx_form.mock and dr4_wx_rad.mock (own seed per sample and bin), left in the samples of the part"""
    samp = samp or sim.samp
    for x, nm in enumerate(NAMES):
        S = q.S[nm]
        P = (Q or sim.Q)[nm]
        ln, gam = np.empty(S.n), np.empty(S.n)
        for s in range(4):
            samp.cur = ('m', FM.code(*truth[s]))
            st = dict(WXR.STD_TRUTH, kappa=kap if s else 1.0, comp=share[nm][s] if share else 0.0, vr_sig=vr)
            z = dict(WXR.qsub(P, S.pos[s]), n=len(S.pos[s]))
            v, g, _ = WXR.sim_sky(z, sim.B, samp, st, np.random.default_rng([seed, i, x, s]))
            ln[S.pos[s]], gam[S.pos[s]] = np.log(v), g
        samp.cur = None
        S.ln, S.gam = ln, gam


# ------------------------------------------------------------------ readings
def read_gamma(v, m, s):
    z = (v - m)/s
    return z, '"it does not differ from 1"' if abs(z) <= 2 else '"an excess"' if z > 0 else '"a deficit"'


def read_diff(d, m, s):
    z = (d - m)/s
    return z, '"the two statistics are compatible"' if abs(z) <= 2 else '"they differ", and neither is preferred'


def multiple(x, shifts):
    """multiple of the matched share of companions that gives the shift x of Gamma, by interpolation at 0, 1, 2, 4"""
    for a, b, p, q in zip(TIMES, TIMES[1:], shifts, shifts[1:]):
        if min(p, q) <= x <= max(p, q) and p != q:
            return f'{a + (b - a)*(x - p)/(q - p):.1f}'
    return 'more than 4' if x > max(shifts) else 'not defined'


def guard(out, mark, folder, after_stop):
    """reason why a real run is refused, or None"""
    if os.path.exists(out):
        return f'{os.path.basename(out)} exists; the read is made once'
    left = [f for f in sorted(os.listdir(folder)) if f.startswith(STOPPED)] + ([os.path.basename(mark)] if os.path.exists(mark) else [])
    if left and not after_stop:
        return f'an earlier real run did not complete ({", ".join(left)}); a further one needs --after-stop'
    return None


def ms(m, e, f='.4f'):
    return ' | '.join(f'{x:{f}} ({y:.4f})' for x, y in zip(m, e))


# ------------------------------------------------------------------ selftest
def selftest(args, log):
    res = []

    def ck(ok, txt):
        res.append(bool(ok))
        log(f'  [{"PASS" if ok else "FAIL"}] {txt}')
    log(f'(o) coefficients: alpha {ALPHA}: lambda {LAM:.6f}, mu {MU:.6f}; alpha 1.0: {coef(1.0)[0]:.6f}, {coef(1.0)[1]:.6f}')
    ck(abs(LAM - 4.0101) < 5e-5 and abs(MU - 1.54235) < 5e-6, 'the values of data/dr4_wx_jeans_check.txt at alpha = 1.6 (4.0101, 1.54235)')
    ck(abs(coef(1.0)[0] - 32/(3*np.pi)) < 1e-12 and abs(coef(1.0)[1] - 16/(3*np.pi)) < 1e-12, 'alpha = 1: 32/(3 pi) and 16/(3 pi)')
    log('(i) the identity on the orbit banks, no noise, no geometric term, no cut')
    Bref = WXR.bank(1_000_000, 101)
    forms = ((0.0, 0.0), (0.5, 0.0), (1.0, 0.0), (1.6, 0.0), (2.5, 0.0), (1.0, 0.10), (0.9, 0.16))
    ck(np.max(np.hypot(Bref['ut_par'], Bref['ut_perp'])) <= np.sqrt(2) + 1e-9, f'largest speed in the bank {np.max(np.hypot(Bref["ut_par"], Bref["ut_perp"])):.4f}, not above 1.4142')
    c = LAM*Bref['ut_par']**2 + MU*Bref['ut_perp']**2
    for a, w in forms:
        p = FM.form_weight(Bref['e'], a, w)*Bref['x']**(ALPHA - 1)
        m = np.sum(p*c)/p.sum()
        se = np.sqrt(np.sum((p*(c - m))**2))/p.sum()
        o = [np.sum(q*c)/q.sum() for q in (FM.form_weight(Bref['e'], a, w)*Bref['x']**(b - 1) for b in (1.0, 2.0))]
        ck(abs(m - 1) < 3*se and se < 0.004, f'bank of the reference, a = {a}, w = {w:.2f}: C {m:.4f} (s.e. {se:.4f}), {(m - 1)/se:+.1f} s.e.; '
           f'the same weights on a^-1.0 and a^-2.0: {o[0]:.4f}, {o[1]:.4f}')
    D = M.load_samples(False, log)
    q = FM.make(D, 'all')
    sim = M.Simulator(D)
    sim.samp = FM.Sampler(sim.B, 1.6)
    rng = np.random.default_rng(5)
    log('    the same on pairs drawn as the simulated skies are, 60 draws per pair, no noise; then noise of the pair added and subtracted (iv)')
    for a, w in ((0.5, 0.0), (1.0, 0.0), (2.5, 0.0), (1.0, 0.10)):
        sim.samp.cur = ('m', FM.code(a, w))
        for nm in NAMES:
            Q = sim.Q[nm]
            i = sim.samp.sample(Q['sb'], None, 60, rng)
            Z = dict(Q, vtan=np.zeros_like(Q['vtan']), th=np.zeros_like(Q['th']))
            nv = noise_var(Q)
            u0, _ = WXR.observe(dict(Z, LD=np.zeros_like(Q['LD'])), sim.B, i, np.random.default_rng(6))
            u1, _ = WXR.observe(Z, sim.B, i, np.random.default_rng(6))
            c0 = LAM*u0[..., 0]**2 + MU*u0[..., 1]**2
            c1 = LAM*(u1[..., 0]**2 - nv[:, None, 0]) + MU*(u1[..., 1]**2 - nv[:, None, 1])
            s0, d = c0.std()/np.sqrt(c0.size), c1 - c0
            sd = d.std()/np.sqrt(d.size)
            ck(abs(c0.mean() - 1) < 3*np.hypot(s0, 0.0015) and abs(d.mean()) < 3*sd,
               f'{nm}, a = {a}, w = {w:.2f}: C {c0.mean():.4f} (s.e. {s0:.4f}, of the bank itself about 0.0015); change by noise {d.mean():+.5f} (s.e. {sd:.5f})')
    sim.samp.cur = None
    log('(ii) components')
    put_sky(sim, q, 9900, 3, TWO)
    keep = {nm: (q.S[nm].ln.copy(), q.S[nm].gam.copy()) for nm in NAMES}
    for nm in NAMES:
        u, a, b = split(*keep[nm])
        ck(np.array_equal(a + b, np.exp(keep[nm][0])**2) and a.min() >= 0 and b.min() >= 0, f'{nm}: u_par^2 + u_perp^2 == u^2 bit for bit, {len(u)} pairs')
        g = np.degrees(np.arctan2(np.sqrt(b), np.sqrt(a)))
        ck(np.max(np.abs(g - keep[nm][1])) < 1e-4, f'{nm}: the folded angle comes back within {np.max(np.abs(g - keep[nm][1])):.1e} degrees')
    JQ = Jeans(q, Bref, variants=True)
    ck(JQ.same, 'the draws of both references made again: ln v~ and the flag of the cut equal bit for bit')
    log('(iii) noise variances')
    for nm in NAMES:
        S = q.S[nm]
        P = D[nm].Pm
        t = np.trace(WXR.pm_cov(P, 'd'), axis1=1, axis2=2)*(D[nm].km*WXR.K474/np.asarray(P['plx'])/np.asarray(P['vc_kms']))**2
        n = np.empty((S.n, 2))
        for s in range(4):
            n[S.pos[s]] = JQ.n[nm, s]
        ck(np.max(np.abs(n.sum(1)/t - 1)) < 1e-10, f'{nm}: n_par + n_perp == trace of the pair\'s covariance in scaled units, largest relative difference {np.max(np.abs(n.sum(1)/t - 1)):.1e}')
        d = JQ.D[nm, 1, 'main']
        w, _ = S.ref.weights(('m', FM.code(1.0, 0.10)), 0, S.rows[S.pos[1]])
        u = cp.asnumpy(d[2])
        x = np.stack([(w*(u <= 2)*cp.asnumpy(y)).sum(1) for y in d[3:]] + [(w*(u <= 2)).sum(1)], 1)
        ck(np.max(np.abs(x - JQ.ref(nm, 1, (10, 5))[T0])) < 1e-12, f'{nm}: sums of the reference == weights of dr4_wx_read.Ref')
    log('(v) the numbers of steps R and F')
    F = FM.Forms(q)
    nb = 200
    bs = M.Counts(nb)
    C = FM.gpu_counts(bs, q)

    def numbers():
        F.sky(C)
        out = []
        for k in OBJ:
            f = [F.fit(k, s)['free'] for s in range(4)]
            f = [(x['i'], x['j']) for x in f]
            out += [F.number(k, b, f) for b in WIDE] + [F.number(k, b, REF1) for b in WIDE] + f
        return out
    a = numbers()
    for nm in NAMES:
        FM.mock(sim, D[nm], 9900, 3, TWO)
    q.set()
    ck(all(np.array_equal(keep[nm][0], q.S[nm].ln) and np.array_equal(keep[nm][1], q.S[nm].gam) for nm in NAMES), 'the simulated sky == dr4_wx_form.mock bit for bit')
    ck(a == numbers(), 'fits and numbers of the three objects on that sky == dr4_wx_form through its own path, bit for bit')
    sh = {'wb5': [0.04, 0.07, 0.08, 0.06], 'p1': [0.01, 0.10, 0.03, 0.0]}
    put_sky(sim, q, 9800, 1, ONE, share=sh, vr=70.0)
    x = {nm: (q.S[nm].ln.copy(), q.S[nm].gam.copy()) for nm in NAMES}
    for nm in NAMES:
        J.mock(sim, D[nm], 9800, 1, alpha=J.COMMON, share=sh[nm], vr=70.0)
    ck(all(np.array_equal(x[nm][0], D[nm].ln) and np.array_equal(x[nm][1], D[nm].gam) for nm in NAMES), 'a sky with companions and the wider radial velocities == dr4_wx_rad.mock bit for bit')
    log('(vi) Gamma')
    for nm in NAMES:
        q.S[nm].ln, q.S[nm].gam = keep[nm]
    JQ.sky()
    for k in OBJ:
        for b in WIDE:
            q.con[k][b].set_boot(bs)
    form = grid(((1.1, 0.08), (1.0, 0.10), (1.1, 0.02), (0.6, 0.0)))
    for k in OBJ:
        for b in (1, 3):
            r = []
            for g, s in ((0, b), (1, 0)):
                ns = NAMES if k == 'both' else (k,)
                W = q.con[k][b].w1[g][0]
                num, den, e = np.zeros(2), np.zeros(2), 0
                for nm in ns:
                    S = q.S[nm]
                    p = S.pos[s]
                    w0 = W[e:e + len(p)]
                    e += len(p)
                    v, g_ = np.exp(S.ln[p]), np.radians(S.gam[p])
                    n = noise_var(S.ref.Q)[S.rows[p]]
                    m = v <= 2
                    num += [np.sum((w0*(LAM*((v*np.cos(g_))**2 - n[:, 0]) + MU*((v*np.sin(g_))**2 - n[:, 1])))[m]), 0]
                    den += [np.sum(w0[m]), 0]
                    d = [cp.asnumpy(y) for y in JQ.D[nm, s, 'main']]
                    w, _ = S.ref.weights(('m', FM.code(FM.AS[form[s][0]], FM.WS[form[s][1]])), 0, S.rows[p])
                    w = w*w0[:, None]*(d[2] <= 2)
                    num += [0, np.sum(w*(LAM*d[3] + MU*d[4]))]
                    den += [0, w.sum()]
                r.append(num/den)
            y = np.sqrt(r[0][0]/r[0][1]/(r[1][0]/r[1][1]))
            z = gamma(JQ.groups(k, b, form))[T0, 0]
            ck(abs(y - z) < 1e-10, f'{k}, {BINS[b]}: {z:.6f} against a direct sum over pairs and draws, difference {y - z:+.1e}')

    class One:
        nb = 1

        def of(self, S):
            return np.ones((1, S.n), np.uint8)
    q2_ = FM.make(D, 'all')
    J2 = Jeans(q2_, Bref)
    for nm in NAMES:
        q2_.S[nm].ln, q2_.S[nm].gam = keep[nm]
    J2.sky()
    dv = []
    for k in OBJ:
        for b in WIDE:
            q2_.con[k][b].set_boot(One())
            dv.append(np.max(np.abs(gamma(J2.groups(k, b, form, True)) - gamma(J2.groups(k, b, form)))))
    ck(max(dv) < 1e-6, f'the resampling code at unit multiplicities returns the point values, largest difference {max(dv):.1e}')
    c = q.con['p1'][1]
    m = bs.of(q.S['p1'])[7]
    r = []
    for s in (1, 0):
        w = m[q.S['p1'].pos[s]].astype(float)
        for x in (JQ.o['p1', s], JQ.ref('p1', s, form[s])):
            t = (w[:, None]*x[T0]).sum(0)
            r.append((LAM*t[0] + MU*t[1])/t[2])
    z = gamma(JQ.groups('p1', 1, form, True))[T0, 7]
    ck(abs(np.sqrt(r[0]/r[1]/(r[2]/r[3])) - z) < 1e-10, f'p1, 2-6 kAU, resample 7: {z:.6f} against a direct sum')
    nn = {}
    for nm in NAMES:
        for s in range(4):
            nn[nm, s] = JQ.n[nm, s]
            JQ.n[nm, s] = np.zeros_like(nn[nm, s])
        q.S[nm].ln = keep[nm][0]
    JQ.sky()
    g0 = {(k, b): q2(JQ.groups(k, b, form))[0, 0] for k in OBJ for b in WIDE}
    for nm in NAMES:
        q.S[nm].ln = keep[nm][0] + np.where(q.S[nm].sb > 0, np.log(1.05), 0.0)
    JQ.sky()
    ck(max(abs(q2(JQ.groups(*k, form))[0, 0]/v - 1.05) for k, v in g0.items()) < 1e-10, 'speeds of the wide pairs times 1.05, no noise subtracted, no trim: the root of the ratio rises by 1.05')
    JQ.n = nn
    log('(vii) readings and guard')
    ck([read_gamma(v, 1.0, 0.01)[1] for v in (1.0, 1.019, 1.021, 0.979)] == ['"it does not differ from 1"']*2 + ['"an excess"', '"a deficit"'], 'reading of Gamma')
    ck([read_diff(v, 0.0, 0.01)[1][:5] for v in (0.0, -0.021)] == ['"the ', '"they'], 'reading of the difference')
    ck([multiple(v, (0.0, 0.01, 0.03, 0.05)) for v in (0.005, 0.02, 0.04, 0.06, -0.01)] == ['0.5', '1.5', '3.0', 'more than 4', 'not defined'], 'multiple of the matched share')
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
    log(f'SELFTEST: {sum(res)} of {len(res)} PASS')


# ------------------------------------------------------------------ gates
def facts(JQ, D, Bref, log):
    """what the reference and the pairs are, without any velocity of a sky"""
    log('')
    log('THE REFERENCE AND THE PAIRS; no velocity of any sky. Form of the reference: two-part (a)')
    x, e = Bref['x'], Bref['e']
    log(f'  separation law: the bank holds {len(x)} orbits of semi-major axis 1; an orbit seen at projected distance x stands for a = s / x at the pair\'s separation s and '
        f'is weighted by x^{ALPHA - 1:.1f}, which is dN/da ~ a^-{ALPHA} exactly, without an inner or outer end; x in the bank {x.min():.5f} to {x.max():.4f}, so a runs from '
        f'{1/x.max():.4f} s to {1/x.min():.0f} s')
    c = LAM*Bref['ut_par']**2 + MU*Bref['ut_perp']**2
    for s in range(4):
        p = FM.form_weight(e, *TWO[s])*x**(ALPHA - 1)
        o = np.argsort(1/x)
        t = [np.interp([0.01, 0.5, 0.9, 0.99], np.cumsum(w[o])/w.sum(), (1/x)[o]) for w in (p, p*c)]
        S = np.concatenate([D[nm].cov['s'][D[nm].pos[s]] for nm in NAMES])
        log(f'    {BINS[s]:>9s} (median s {np.median(S):.2f} kAU): a / s at 1, 50, 90, 99 per cent of the orbits: {", ".join(f"{v:.2f}" for v in t[0])}; of their contribution to C: '
            + ', '.join(f'{v:.2f}' for v in t[1]) + f'; a at the median orbit {np.median(S)*t[0][1]:.1f} kAU')
    mc = {}
    for nm in NAMES:
        for s in range(4):
            r = JQ.ref(nm, s, REFTWO[s])
            n = JQ.n[nm, s]
            up = 1 - r[:, :, 2].sum(1)/r[0, :, 2].sum()
            mt = D[nm].cov['mtot'][D[nm].pos[s]]
            rr = D[nm].rows[D[nm].pos[s]]
            cut = D[nm].ref.p0[rr].mean()
            v = {k: cval(JQ.equal(nm, s, REFTWO, v=k)[1])[T0, 0] for k in ('main', 'nodepth', 'norv', 'bare')}
            y = r[T0]                                     # spread between pairs of what their own draws give: error of C from the finite number of draws
            mc[nm, s] = np.sqrt(np.sum((LAM*y[:, 0] + MU*y[:, 1] - v['main']*y[:, 2])**2))/y[:, 2].sum()/v['main']
            v0 = {k: cval(JQ.equal(nm, s, REFTWO, v=k)[1])[0, 0] for k in ('main', 'bare')}
            log(f'  {nm:>4s} {BINS[s]:>9s}: {len(n)} pairs; noise per component, median of sqrt(n) {np.median(np.sqrt(n[:, 0])):.4f} along, {np.median(np.sqrt(n[:, 1])):.4f} across (95th '
                f'percentile {np.percentile(np.sqrt(n), 95):.4f}), lambda <n_par> + mu <n_perp> {LAM*n[:, 0].mean() + MU*n[:, 1].mean():.4f}; reference above u = 1.5, 2.0, 2.5: '
                + ', '.join(f'{100*up[k]:.3f}' for k in (1, 2, 3)) + f' per cent; draws stopped by the catalogue\'s cut {100*(1 - cut):.2f} per cent; pairs whose cut lies below u = 1.5 without its '
                f'error term {100*np.mean(WXR.CUT_COEF/np.sqrt(mt) < 1.5):.1f} per cent')
            log(f'                  C of the reference {v["main"]:.4f} (s.e. from the {D[nm].ref.K} draws per pair {mc[nm, s]*v["main"]:.4f}; no trim {v0["main"]:.4f}); part of the depth term {v["main"] - v["nodepth"]:+.4f}, of the radial-velocity term '
                f'{v["main"] - v["norv"]:+.4f}, of both {v["main"] - v["bare"]:+.4f}; without either, {v["bare"]:.4f} (no trim {v0["bare"]:.4f})')
    log('  error of Gamma from the finite number of draws of the reference, the same on every sky: ' + '; '.join(
        f'{nm} ' + ' | '.join(f'{0.5*np.hypot(mc[nm, b], mc[nm, 0]):.4f}' for b in WIDE) for nm in NAMES))
    log('  change of Gamma by the choice of the reference (it does not depend on the sky): Gamma against that reference over Gamma against the two-part one; columns ' + ' | '.join(BINS[1:]))
    for t, f in (('index 1.0', REF1), ('index 2.0', REF2), ('the four values ' + str(ONE)[1:-1].replace(', 0.0', ''), REFONE)):
        for k in OBJ:
            y = []
            for b in WIDE:
                r = []
                for g, s in ((0, b), (1, 0)):
                    W = JQ.weights(k, b, g, False)
                    a, z = (cval(JQ.means(np.concatenate([JQ.ref(nm, s, h[s]) for nm in (NAMES if k == 'both' else (k,))], 1), W))[T0, 0] for h in (REFTWO, f))
                    r.append(a/z)
                y.append(np.sqrt(r[0]/r[1]))
            log(f'    {t}, {k:>4s}: ' + ' | '.join(f'{v:.4f}' for v in y))


def gates(args, log):
    t0 = time.time()
    Dcat = M.load_samples(False, log)
    D = {'wb5': Dcat['wb5'], 'p1': X.P1(False, log, names=('main',), cat=False).S['rv4']['main']}
    q = FM.make(D, 'all')
    sim = M.Simulator(D)
    sim.samp = FM.Sampler(sim.B, 1.6)
    share = X.shares_from_records(log)
    Bref = WXR.bank(1_000_000, 101)
    JQ = Jeans(q, Bref, variants=True)
    F = FM.Forms(q)
    bs = M.Counts(args.nboot)
    C = FM.gpu_counts(bs, q)
    ns = args.nsky
    log(f'setup {time.time() - t0:.1f} s; {ns} skies per truth; alpha {ALPHA}: lambda {LAM:.6f}, mu {MU:.6f}; trim {TRIMS[T0]}; the paper\'s pairs with DR4 radial velocities; '
        f'bins {" | ".join(BINS)}; covariance of the cells for the fit of the form from {args.nboot} resamples')
    facts(JQ, D, Bref, log)
    for k in list(JQ.D):
        if k[2] != 'main':
            del JQ.D[k]
    for k in OBJ:
        for b in WIDE:
            q.con[k][b].set_boot(bs)
    R, Q3 = {}, {}
    cover = []

    def run(tag, seed, truth, refs, fit=False, **kw):
        """refs: {name: form}; fit: also the form fitted on each sky, as on the sky"""
        t = time.time()
        for i in range(ns):
            put_sky(sim, q, seed, i, truth, **kw)
            JQ.sky()
            if fit:
                F.sky(C)
            for k in OBJ:
                fr = dict(refs)
                if fit:
                    f = [F.fit(k, s)['free'] for s in range(4)]
                    fr['fit'] = [(x['i'], x['j']) for x in f]
                for r, form in fr.items():
                    G = [JQ.groups(k, b, form) for b in WIDE]
                    R.setdefault((tag, k, r, 'gam'), []).append([gamma(g)[:, 0] for g in G])
                    R.setdefault((tag, k, r, 'med'), []).append([F.number(k, b, form) for b in WIDE])
                R.setdefault((tag, k, 'sky', 'q2'), []).append([[q2(g, a)[T0, 0] for a in ALPHAS] for g in G])
                if fit and tag == 'two-part (a)':
                    e = [JQ.equal(k, s, fr['fit']) for s in range(4)]
                    Q3.setdefault(k, []).append([[*x[0][T0, 0], *x[1][T0, 0], cval(x[0])[T0, 0]] for x in e])
                    if i < args.ncover:
                        cover.append((k, [gamma(JQ.groups(k, b, fr['fit'], True))[T0] for b in WIDE]))
        log(f'  (skies "{tag}": {time.time() - t:.0f} s)')
    log('')
    for name, truth in TRUTHS:
        run(name, 9900, truth, {'one': REF1}, fit=name.startswith('two'))
    for kap in KAP:
        run(f'x{kap}', 9900, TWO, {'one': REF1}, fit=True, kap=kap)
    ref = {'one': REFONE}
    run('base', 9800, ONE, ref)
    for t in TIMES[1:]:
        run(f'companions x{t}', 9800, ONE, ref, share={nm: [t*v for v in share[nm]] for nm in NAMES})
    for fac in (1.25, 0.8):
        run(f'noise x{fac}', 9800, ONE, ref, Q={nm: WXR.prep(S.Pm, fac*S.km, S.kEm) for nm, S in D.items()})
    run('radial velocities 70 km/s', 9800, ONE, ref, vr=70.0)
    for b in (1.0, 2.0):
        run(f'separations a^-{b:.0f}', 9800, ONE, ref, samp=FM.Sampler(sim.B, b))
    R = {k: np.array(v) for k, v in R.items()}
    ok = {(g, b): True for g in 'abe' for b in WIDE}
    who = {(g, k, b): True for g in 'abe' for k in OBJ for b in WIDE}

    def se(v):
        return v.std(0, ddof=1)/np.sqrt(len(v))

    def mark(g, k, good):
        for b in WIDE:
            who[g, k, b] &= bool(good[b - 1])
            ok[g, b] &= bool(good[b - 1])
        return ['PASS' if x else 'FAILED' for x in good]
    log('')
    log(f'GATE (a): six truths against one reference of index 1.0 in every bin; mean Gamma of {ns} skies (s.e.); pass: each within 0.01 of 1 and largest minus smallest at most 0.01; '
        f'beside it the number of step R (medians) on the same skies against the same reference; columns {" | ".join(BINS[1:])}')
    for k in OBJ:
        A = {n: R[n, k, 'one', 'gam'][:, :, T0] for n, _ in TRUTHS}
        for n, _ in TRUTHS:
            v = A[n]
            p = mark('a', k, np.abs(v.mean(0) - 1) <= 0.01)
            z = R[n, k, 'one', 'med']
            log(f'  (a) {k:>4s}, {n:>13s}: ' + ' | '.join(f'{m:.4f} ({e:.4f}) {x}' for m, e, x in zip(v.mean(0), se(v), p)) + '; medians ' + ms(z.mean(0), se(z)))
        m = np.array([v.mean(0) for v in A.values()])
        z = np.array([R[n, k, 'one', 'med'].mean(0) for n, _ in TRUTHS])
        d = np.ptp(m, 0)
        hi, lo = m.argmax(0), m.argmin(0)
        L = list(A.values())
        e = [se(L[hi[c]][:, c] - L[lo[c]][:, c]) for c in range(3)]
        p = mark('a', k, d <= 0.01)
        log(f'  (a) {k:>4s}, largest minus smallest: ' + ' | '.join(f'{x:.4f} ({y:.4f}) {w}' for x, y, w in zip(d, e, p)) + '; medians ' + ' | '.join(f'{x:.4f}' for x in np.ptp(z, 0)))
    log('')
    log('GATE (b): two-part skies (a) with the orbital speeds of the wide pairs times the factor, before noise, geometric terms and cut; read as the sky is read, against the two-part form '
        'fitted on each sky; pass: mean Gamma within 0.01 of the factor')
    for kap in KAP:
        for k in OBJ:
            v = R[f'x{kap}', k, 'fit', 'gam'][:, :, T0]
            p = mark('b', k, np.abs(v.mean(0) - kap) <= 0.01)
            w = v/R['two-part (a)', k, 'fit', 'gam'][:, :, T0]
            u = R[f'x{kap}', k, 'one', 'gam'][:, :, T0]
            z = R[f'x{kap}', k, 'fit', 'med']
            log(f'  (b) x {kap}, {k:>4s}: ' + ' | '.join(f'{m:.4f} ({e:.4f}) {x}' for m, e, x in zip(v.mean(0), se(v), p)) + '; over the same skies without the factor ' + ms(w.mean(0), se(w))
                + '; against index 1.0 ' + ms(u.mean(0), se(u)) + '; number of step F ' + ms(z.mean(0), se(z)))
        for x, t in enumerate(TTXT):
            log(f'        x {kap}, both, {t}: over the same skies without the factor ' + ms(*(lambda w: (w.mean(0), se(w)))(R[f"x{kap}", "both", "fit", "gam"][:, :, x]/R["two-part (a)", "both", "fit", "gam"][:, :, x])))
    log('')
    log('(c) SHIFTS on Newtonian skies of index ' + str(tuple(a for a, _ in ONE)) + ' (step K) against a reference of that index without the effect, same seeds: mean Gamma minus that of the '
        'skies without it (s.e.); beside it the shift of the number from medians; no pass mark')
    for k in OBJ:
        v = R['base', k, 'one', 'gam'][:, :, T0]
        log(f'  (c) {k:>4s}, without any: Gamma ' + ms(v.mean(0), se(v)))
        for t in [f'companions x{t}' for t in TIMES[1:]] + ['noise x1.25', 'noise x0.8', 'radial velocities 70 km/s', 'separations a^-1', 'separations a^-2']:
            d, z = (R[t, k, 'one', y] - R['base', k, 'one', y] for y in ('gam', 'med'))
            log(f'  (c) {k:>4s}, {t:>25s}: ' + ms(d[:, :, T0].mean(0), se(d[:, :, T0]), '+.4f') + '; medians ' + ms(z.mean(0), se(z), '+.4f')
                + ('; no trim ' + ' | '.join(f'{x:+.4f}' for x in d[:, :, 0].mean(0)) if t.startswith('comp') else ''))
    log('')
    log('(d) Gamma AS THE SKY IS READ, against the form fitted on each sky, beside the number of step F; mean (scatter per sky)')
    for n in ('two-part (a)', 'two-part (a2)'):
        for k in OBJ:
            v, z = R[n, k, 'fit', 'gam'][:, :, T0], R[n, k, 'fit', 'med']
            log(f'  (d) {n}, {k:>4s}: Gamma ' + ms(v.mean(0), v.std(0, ddof=1)) + '; number of step F ' + ms(z.mean(0), z.std(0, ddof=1)) + '; difference '
                + ms((v - z).mean(0), (v - z).std(0, ddof=1), '+.4f') + '; correlation ' + ' | '.join(f'{np.corrcoef(v[:, c], z[:, c])[0, 1]:+.2f}' for c in range(3)))
    for x, t in enumerate(TTXT):
        v = R['two-part (a)', 'both', 'fit', 'gam'][:, :, x]
        log(f'  (d) two-part (a), both, {t}: Gamma ' + ms(v.mean(0), v.std(0, ddof=1)))
    for k in OBJ:
        L = [y for x, y in cover if x == k]
        m = R['two-part (a)', k, 'fit', 'gam'][:, :, T0].mean(0)
        P = np.array([[np.percentile(y, [5, 95]) for y in x] for x in L])
        log(f'  (d) {k:>4s}: share of {len(L)} skies whose 5th to 95th range ({args.nboot} resamples) holds 1: ' + ' | '.join(f'{np.mean((P[:, c, 0] <= 1) & (P[:, c, 1] >= 1)):.2f}' for c in range(3))
            + '; holds the mean of these skies: ' + ' | '.join(f'{np.mean((P[:, c, 0] <= m[c]) & (P[:, c, 1] >= m[c])):.2f}' for c in range(3))
            + '; half the mean width over 1.645: ' + ' | '.join(f'{w:.4f}' for w in np.ptp(P, axis=2).mean(0)/2/1.645))
    log('')
    log('GATE (e): Q2, the root of the ratio of C of the sky alone, on the six Newtonian truths of (a), alpha 1.6: mean (s.e.); pass: within 0.01 of 1, each truth')
    for k in OBJ:
        for n, _ in TRUTHS:
            v = R[n, k, 'sky', 'q2']
            p = mark('e', k, np.abs(v[:, :, 2].mean(0) - 1) <= 0.01)
            log(f'  (e) {k:>4s}, {n:>13s}: ' + ' | '.join(f'{m:.4f} ({e:.4f}) {x}' for m, e, x in zip(v[:, :, 2].mean(0), se(v[:, :, 2]), p)) + '; alpha 1.0, 1.3, 2.0: '
                + '; '.join(' | '.join(f'{x:.4f}' for x in v[:, :, c].mean(0)) for c in (0, 1, 3)))
        v = R['two-part (a)', k, 'sky', 'q2'][:, :, 2]
        log(f'  (e) {k:>4s}, scatter per sky on two-part (a): ' + ' | '.join(f'{x:.4f}' for x in v.std(0, ddof=1)))
    log('')
    log('Q3 on the two-part skies (a), form fitted: mean (scatter) of the means along and across, sky; then sky minus reference; C of the sky')
    for k in OBJ:
        v = np.array(Q3[k])
        for s in range(4):
            a = v[:, s]
            log(f'  {k:>4s} {BINS[s]:>9s}: along {a[:, 0].mean():.4f} ({a[:, 0].std(ddof=1):.4f}), across {a[:, 1].mean():.4f} ({a[:, 1].std(ddof=1):.4f}); minus reference '
                + ', '.join(f'{(a[:, c] - a[:, c + 2]).mean():+.4f} ({(a[:, c] - a[:, c + 2]).std(ddof=1):.4f})' for c in (0, 1)) + f'; C {a[:, 4].mean():.4f} ({a[:, 4].std(ddof=1):.4f})')
    log('')
    log(f'THE READINGS ON NEWTONIAN SKIES, both samples as one, {ns} skies each; mean and scatter of two-part (a) as on the sky: share read "an excess", "a deficit"; share read "they differ"')
    G0, N0 = R['two-part (a)', 'both', 'fit', 'gam'][:, :, T0], R['two-part (a)', 'both', 'fit', 'med']
    m, s = G0.mean(0), G0.std(0, ddof=1)
    md, sd = (G0 - N0).mean(0), (G0 - N0).std(0, ddof=1)
    for n in ('two-part (a)', 'two-part (a2)', 'x1.05', 'x0.95'):
        g, z = R[n, 'both', 'fit', 'gam'][:, :, T0], R[n, 'both', 'fit', 'med']
        w = [[read_gamma(v, m[c], s[c])[1] for v in g[:, c]] for c in range(3)]
        d = [[read_diff(v, md[c], sd[c])[1] for v in (g - z)[:, c]] for c in range(3)]
        log(f'  {n + (" (the speeds times the factor: power)" if n[0] == "x" else ""):>13s}: ' + ' | '.join(
            f'{BINS[c + 1]} {np.mean([x == chr(34) + "an excess" + chr(34) for x in w[c]]):.3f}, {np.mean([x == chr(34) + "a deficit" + chr(34) for x in w[c]]):.3f}; '
            f'{np.mean([x.startswith(chr(34) + "they") for x in d[c]]):.3f}' for c in range(3)))
    g, z = R['base', 'both', 'one', 'gam'][:, :, T0], R['base', 'both', 'one', 'med']
    m, s, md, sd = g.mean(0), g.std(0, ddof=1), (g - z).mean(0), (g - z).std(0, ddof=1)
    log('  the skies of (c), mean and scatter of the skies without the effect, reference of (c):')
    for n in [f'companions x{t}' for t in TIMES[1:]] + ['noise x1.25', 'noise x0.8', 'radial velocities 70 km/s', 'separations a^-1', 'separations a^-2']:
        g, z = R[n, 'both', 'one', 'gam'][:, :, T0], R[n, 'both', 'one', 'med']
        log(f'  {n:>25s}: ' + ' | '.join(f'{BINS[c + 1]} {np.mean(g[:, c] > m[c] + 2*s[c]):.3f}, {np.mean(g[:, c] < m[c] - 2*s[c]):.3f}; '
                                           f'{np.mean(np.abs((g - z)[:, c] - md[c]) > 2*sd[c]):.3f}' for c in range(3)))
    log('')
    for k in OBJ:
        g, z = R['two-part (a)', k, 'fit', 'gam'], R['two-part (a)', k, 'fit', 'med']
        for x in range(len(TRIMS)):
            log('REC ' + json.dumps([k, f'gam{x}', np.round(g[:, :, x].mean(0), 6).tolist(), np.round(g[:, :, x].std(0, ddof=1), 6).tolist()]))
        d = g[:, :, T0] - z
        log('REC ' + json.dumps([k, 'diff', np.round(d.mean(0), 6).tolist(), np.round(d.std(0, ddof=1), 6).tolist()]))
        v = R['two-part (a)', k, 'sky', 'q2'][:, :, 2]
        log('REC ' + json.dumps([k, 'q2', np.round(v.mean(0), 6).tolist(), np.round(v.std(0, ddof=1), 6).tolist()]))
        y = np.array(Q3[k])
        log('REC ' + json.dumps([k, 'c', np.round(y[:, :, 4].mean(0), 6).tolist(), np.round(y[:, :, 4].std(0, ddof=1), 6).tolist()]))
        for t in TIMES[1:]:
            d = (R[f'companions x{t}', k, 'one', 'gam'] - R['base', k, 'one', 'gam'])[:, :, T0]
            log('REC ' + json.dumps([k, f'x{t}', np.round(d.mean(0), 6).tolist(), np.round(se(d), 6).tolist()]))
    for b in WIDE:
        log(f'Q GATE {BINS[b]}: ' + ', '.join(f'{g} {"PASS" if ok[g, b] else "FAILED"}' for g in 'abe') + ' | ' + '; '.join(
            f'{g} fails for {", ".join(k for k in OBJ if not who[g, k, b])}' for g in 'abe' if not ok[g, b]))
    log('GATES SUMMARY: ' + '; '.join(f'{BINS[b]} {"PASS" if ok["a", b] and ok["b", b] else "FAILED"} (a {"PASS" if ok["a", b] else "FAILED"}, b {"PASS" if ok["b", b] else "FAILED"}; '
        f'Q2: e {"PASS" if ok["e", b] else "FAILED"})' for b in WIDE) + '; a gate of a bin asks for both samples and the two as one')
    log(f'gates done in {time.time() - t0:.0f} s')


class Record:
    """the gates record of this version of the program"""
    def __init__(self):
        if not os.path.exists(OUT['gates']):
            raise Stop('gates record data/dr4_wx_jeans_gates.txt absent; run mode gates first')
        L = open(OUT['gates'], encoding='ascii').read().splitlines()
        sha = [x.split()[-1] for x in L if x.startswith('program calcs/dr4_wx_jeans.py SHA-256')]
        self.summ = [x for x in L if x.startswith('GATES SUMMARY')]
        if sha[:1] != [WXR.sha256(os.path.abspath(__file__))] or not self.summ:
            raise Stop('the gates record is incomplete or was made by another version of the program; run mode gates again')
        self.ok = {}
        for x in L:
            if x.startswith('Q GATE '):
                h, v = x[7:].split(': ', 1)
                for y in v.split(' | ')[0].split(', '):
                    self.ok[y.split()[0], BINS.index(h)] = y.split()[1] == 'PASS'
        self.r = {tuple(a[:2]): (np.array(a[2]), np.array(a[3])) for a in (json.loads(x[4:]) for x in L if x.startswith('REC '))}


# ------------------------------------------------------------------ sky
def sky(args, log, simulated):
    t0 = time.time()
    tag = 'SIMULATED SKY, NOT DATA' if simulated else 'REAL SKY'
    R = Record()
    log(f'gates record data/dr4_wx_jeans_gates.txt (this version of the program): {R.summ[-1]}')
    Dc = M.load_samples(not simulated, log)
    p1 = X.P1(not simulated, log, names=('main',), cat=False)
    S4 = p1.S['rv4']['main']
    if simulated:                                         # the sky of data/dr4_wx_match_skytest.txt, as in dr4_wx_form
        sim = M.Simulator(Dc)
        coff = M.common_offset(Dc)
        sim.Q['p1']['has_rv4'] = Dc['p1'].Pm['has_rv4'].astype(bool)
        with X.rv4_mode():
            sim.sky('p1', [4242], alpha=M.ALPHA_P1, comp=0.10)
        s4 = (Dc['p1'].ln + coff['p1'], Dc['p1'].gam)
        sim.sky('wb5', [4242], alpha=M.ALPHA_TRUE, comp=0.10)
        s5 = (Dc['wb5'].ln + coff['wb5'], Dc['wb5'].gam)
        log('SIMULATED: the sky of data/dr4_wx_match_skytest.txt (seed 4242), power laws in the truth, a tenth of the pairs with companions, offsets of mass and distance')
    else:
        P = p1.P['rv4']
        s4 = (np.log(np.asarray(P['vt'], float)[S4.rows]), np.asarray(P['gam'], float)[S4.rows])
        s5 = Dc['wb5'].sky
    if not all(np.all(np.isfinite(x)) for x in s4 + tuple(s5)):
        raise Stop('non-finite velocities')
    Dc['wb5'].set_sky(*s5)
    S4.set_sky(*s4)
    D = {'wb5': Dc['wb5'], 'p1': S4}
    q = FM.make(D, 'all')
    q.set()
    # ---- identity
    log('')
    log(f'IDENTITY [{tag}], gate (f): step F through its own functions, 2,000 resamples for the covariance; the run stops here if a line fails')
    want, src = (F_SYN, 'data/dr4_wx_form_skytest.txt') if simulated else (F_REAL, 'data/dr4_wx_form_sky.txt')
    F = FM.Forms(q)
    bsF = M.Counts(2000)
    CF = FM.gpu_counts(bsF, q)
    F.sky(CF)
    form, num, good = {}, {}, True
    for k in OBJ:
        f = [F.fit(k, s)['free'] for s in range(4)]
        form[k] = [(x['i'], x['j']) for x in f]
        num[k] = [F.number(k, b, form[k]) for b in WIDE]
        for name, got, w, d in (('number at 2-6 and 6-20 kAU', [num[k][b - 1] for b in F_READ], want[k][0], (4, 4)),
                                ('fitted form, a and w of the four bins', [y for x in f for y in (x['a'], x['w'])], want[k][1], (1, 2)*4)):
            a, b = (', '.join(f'{v:.{n}f}' for v, n in zip(x, d)) for x in (got, w))
            good &= a == b
            log(f'  {k:>4s}, {name}: {a}; recorded {b} ({src})  {"PASS" if a == b else "FAIL"}')
    if not good:
        raise Stop('the identity failed; no new number was computed')
    # ---- the statistic
    bs = bsF if args.nboot == 2000 else M.Counts(args.nboot)
    C = CF if args.nboot == 2000 else FM.gpu_counts(bs, q)
    JQ = Jeans(q, WXR.bank(1_000_000, 101))
    JQ.sky()
    for k in OBJ:
        for b in WIDE:
            q.con[k][b].set_boot(bs)
    okb = {b: R.ok['a', b] and R.ok['b', b] for b in WIDE}
    no = 'not read: gate failed'
    E = {(k, s): (JQ.equal(k, s, form[k]), JQ.equal(k, s, form[k], C)) for k in OBJ for s in range(4)}
    G = {(k, b): (JQ.groups(k, b, form[k]), JQ.groups(k, b, form[k], True)) for k in OBJ for b in WIDE}
    log('')
    log(f'Q1 [{tag}]: C = lambda mean(u_par^2 - n_par) + mu mean(u_perp^2 - n_perp), pairs with u <= 2, lambda {LAM:.4f}, mu {MU:.4f}; reference of the form fitted in step F; {args.nboot} '
        'resamples, sky and reference together, form held, [5th, 95th]')
    for k in OBJ:
        log(f'  {FM.LAB[k]}; form {FM.ftxt(form[k])}')
        for s in range(4):
            if s and not okb[s]:
                log(f'    {BINS[s]:>9s}: {no}')
                continue
            (o, r), (ob, rb) = E[k, s]
            n = sum(len(q.S[nm].pos[s]) for nm in (NAMES if k == 'both' else (k,)))
            kept = sum(JQ.o[nm, s][T0, :, 2].sum() for nm in (NAMES if k == 'both' else (k,)))
            log(f'    {BINS[s]:>9s}: {n} pairs, {n - int(kept)} above the trim; C sky {cval(o)[T0, 0]:.4f} {J.pct(cval(ob)[T0])}, reference {cval(r)[T0, 0]:.4f}, ratio '
                f'{(cval(o)/cval(r))[T0, 0]:.4f} {J.pct((cval(ob)/cval(rb))[T0])}')
    val = {}
    log(f'  GAMMA, the scale of the speeds of a wide bin relative to the close bin; columns {" | ".join(BINS[1:])}')
    for k in OBJ:
        for x in (T0, 0, 1, 3):
            y = []
            for b in WIDE:
                if not okb[b]:
                    y.append(no)
                    continue
                v, w = gamma(G[k, b][0])[x, 0], gamma(G[k, b][1])[x]
                if x == T0:
                    val[k, b] = v, w
                y.append(f'{v:.4f} {J.pct(w)}')
            m, s = R.r[k, f'gam{x}']
            log(f'    {(FM.LAB[k] if k != "both" else "both as one, matched in mass and distance") if x == T0 else "":s}{"  " if x != T0 else ", "}{TTXT[x]}: ' + ' | '.join(y)
                + f'; Newtonian skies (scatter) {ms(m, s)}')
        log('      number of step F: ' + ' | '.join(f'{num[k][b - 1]:.4f}' if b in F_READ else 'not read there' for b in WIDE))
    log('')
    log(f'Q2 [{tag}]: C OF THE SKY ALONE (Newton: the mean ratio of dynamical to photometric mass, near 1) and the root of its ratio, wide over close; no simulated orbit')
    for a in ALPHAS:
        log(f'  alpha {a:.1f} in the weights (lambda {coef(a)[0]:.4f}, mu {coef(a)[1]:.4f})')
        for k in OBJ:
            c, y = [], []
            for s in range(4):
                (o, _), (ob, _) = E[k, s]
                c.append(f'{cval(o, a)[T0, 0]:.4f} {J.pct(cval(ob, a)[T0])}' if s == 0 or okb[s] else no)
            for b in WIDE:
                y.append(f'{q2(G[k, b][0], a)[T0, 0]:.4f} {J.pct(q2(G[k, b][1], a)[T0])}' + ('' if R.ok['e', b] else ' (gate (e) failed: no reading)') if okb[b] else no)
            log(f'    {k:>4s}: C {" | ".join(c)}; root of the ratio {" | ".join(y)}')
    for k in OBJ:
        (m, s), (mc, sc) = R.r[k, 'q2'], R.r[k, 'c']
        log(f'  Newtonian two-part skies, alpha 1.6, {k:>4s}: C {ms(mc, sc)}; root of the ratio {ms(m, s)}')
    log('  size of the two geometric terms in C: data/dr4_wx_jeans_gates.txt, "the reference and the pairs"')
    log('')
    log(f'Q3 [{tag}], A DESCRIPTION: the two terms apart, every pair once, trim 2: sky, reference, sky minus reference')
    for k in OBJ:
        for s in range(4):
            if s and not okb[s]:
                log(f'  {k:>4s} {BINS[s]:>9s}: {no}')
                continue
            (o, r), (ob, rb) = E[k, s]
            log(f'  {k:>4s} {BINS[s]:>9s}: ' + '; '.join(f'{t} {o[T0, 0, c]:.4f} {J.pct(ob[T0, :, c])}, {r[T0, 0, c]:.4f}, {o[T0, 0, c] - r[T0, 0, c]:+.4f} {J.pct(ob[T0, :, c] - rb[T0, :, c], "+")}'
                for c, t in enumerate(('along', 'across'))) + f'; in C {LAM*(o - r)[T0, 0, 0]:+.4f} and {MU*(o - r)[T0, 0, 1]:+.4f}')
    log('')
    log(f'READINGS OF Q [{tag}], both samples as one; mean and scatter of the Newtonian two-part skies of gate (a), read as the sky is read')
    m, s = R.r['both', f'gam{T0}']
    md, sd = R.r['both', 'diff']
    for b in WIDE:
        if ('both', b) not in val:
            log(f'  {BINS[b]:>9s}: {no}')
            continue
        v, w = val['both', b]
        z, t = read_gamma(v, m[b - 1], s[b - 1])
        log(f'  {BINS[b]:>9s}: Gamma {v:.4f} {J.pct(w)}; skies: mean {m[b - 1]:.4f}, scatter {s[b - 1]:.4f}; distance {z:+.2f} scatters => {t}')
        if 'excess' in t:
            sh = [0.0] + [float(R.r['both', f'x{x}'][0][b - 1]) for x in TIMES[1:]]
            log(f'             {multiple(v - m[b - 1], sh)} times the matched share of unseen companions would produce it (shifts at 1, 2, 4 times: {", ".join(f"{x:+.4f}" for x in sh[1:])}); it is not '
                'read as stronger gravity')
        if b in F_READ:
            d = v - num['both'][b - 1]
            z, t = read_diff(d, md[b - 1], sd[b - 1])
            log(f'             minus the number of step F ({num["both"][b - 1]:.4f}): {d:+.4f}; skies: mean {md[b - 1]:+.4f}, scatter {sd[b - 1]:.4f}; distance {z:+.2f} scatters => {t}')
        else:
            log('             the two statistics: not compared, the number of step F failed its gate in this bin')
    log('  no verdict on a law of gravity is drawn')
    log(f'{tag}: done in {time.time() - t0:.0f} s')


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['selftest', 'gates', 'sky'])
    ap.add_argument('--synthetic', action='store_true', help='with sky: simulated velocities, no measured one')
    ap.add_argument('--after-stop', action='store_true', help='allow a real run after one that did not complete')
    ap.add_argument('--nsky', type=int, default=800)
    ap.add_argument('--ncover', type=int, default=100)
    ap.add_argument('--nboot', type=int, default=2000)
    ap.add_argument('--trial', help='write the record to this file instead (trial runs; not for the real sky)')
    args = ap.parse_args()
    name = 'skytest' if args.mode == 'sky' and args.synthetic else args.mode
    real = name == 'sky'
    if real:
        if args.trial:
            raise SystemExit('STOP: --trial is not for the real sky')
        why = guard(OUT['sky'], MARK, DATA, args.after_stop)
        if why:
            raise SystemExit('STOP: ' + why)
        try:
            Record()                                      # before the marker: a missing gates record is not a started read
        except Stop as e:
            raise SystemExit(f'STOP: {e}')
        cp.zeros(1).sum().item()                          # and a GPU that does not answer
        with open(MARK, 'a', encoding='ascii', newline='\n') as f:
            f.write(f'real run of calcs/dr4_wx_jeans.py started {WXR.utcnow()}\n')
    lines, t = [], time.time()

    def log(s):
        print(s, flush=True)
        lines.append(s)
    log(f'dr4_wx_jeans.py mode {args.mode}{" --synthetic" if args.synthetic else ""}{" --after-stop" if args.after_stop else ""}; started {WXR.utcnow()} '
        '(UTC, from the clock)')
    log(f'program calcs/dr4_wx_jeans.py SHA-256 {WXR.sha256(os.path.abspath(__file__))}')
    for f in ('form', 'uneq', 'rad', 'idx', 'read', 'common', 'e3', 'match', 'p1pairs', 'noise'):
        log(f'imported calcs/dr4_wx_{f}.py SHA-256 {WXR.sha256(os.path.join(HERE, f"dr4_wx_{f}.py"))}' + (' (asserted)' if f in ('read', 'common') else ''))
    out, done = args.trial or OUT[name], False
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
