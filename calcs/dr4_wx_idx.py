"""WX looks, step I: the eccentricity index (DR4-OPEN-READ.md, dated additions of
2026-12-22, step I and its two added parts). Descriptive; no test, no letter, no
archive query.

IMPORTS calcs/dr4_wx_read.py, dr4_wx_common.py, dr4_wx_e3.py, dr4_wx_match.py,
dr4_wx_p1pairs.py and dr4_wx_noise.py unchanged; the reference, the fit of the index,
the bootstrap, the matched contrasts and the chi-square of step N-a are theirs.

Modes (repository root):
  py -X utf8 calcs/dr4_wx_idx.py selftest          unit checks on simulated skies
  py -X utf8 calcs/dr4_wx_idx.py gates [--nsky N] [--nsky2 N]   gates (b) to (g); mock skies of I2 and I4
  py -X utf8 calcs/dr4_wx_idx.py sky --synthetic   the code path of `sky` on simulated velocities
  py -X utf8 calcs/dr4_wx_idx.py sky               THE REAL READ (once, after the commit; reads the gates record)
Every mode but `sky` without --synthetic removes the measured velocities at loading.

Definitions.
 Number of a wide bin = exp(D_wide - D_close) of step R (dr4_wx_match.Contrast with one
 cell; equal to dr4_wx_read.estimate); "both as one" = its matched contrast PO.
 Index = exponent of f(e) ~ e^alpha, one per separation bin, on the grid 0.0 (0.1) 3.0.
 DR4 radial velocities (rv4): the paper's pairs with vt_rv4, gam_rv4, has_rv4, pmcor_rv4
 of the loader in place of vt, gam, has_rv, pmcor. The two references share every random
 draw (same bank, same seed), the two resamplings share their multiplicities.
 Two readings of one simulated sky (gate (c)): dr4_wx_read.sim_sky is run twice from one
 seed, the second time with observe() returning the DR4 vector of has_rv4 and the selection
 vector of the first call: orbits, noise, line-of-sight speeds, accepted draw are the same.
 Refit: for every resample of the pairs the index of each bin is fitted again on the
 resampled angles against the resampled pairs' reference (per-pair angle histograms).
 Admitted range of the pooled index (I3): union of the [5th, 95th] refit range, the point
 fit and the three variant fits; if companions lower the POOLED index on the mock skies, the
 mean pull is added to the upper end. Numbers between grid values: linear interpolation.
 I5: the reference of a group of pairs (one separation bin; for both as one the matched,
 pooled group) at a START index is split by the cell of the folded angle; each cell is
 multiplied by (weighted share of the sky's pairs in the cell) / (share of the reference in
 the cell); the median of the result replaces the reference median of step R, in the close
 bin too. Six cells of 15 degrees (primary; the cells of the chi-square of the fit) and the
 eighteen of 5 degrees that the reference carries and the index is fitted on (variant).
 I4 halves: (a) mass ratio min(m1, m2)/max(m1, m2) >= 0.9; (b) dist_pc <= median of sample
 and bin; (c) larger of the two EDR3 G magnitudes (g1_e, g2_e, apparent) <= median; (d)
 chi-square of D = DR4 minus EDR3 relative proper motion above 11.829. Step N-a formed it
 with FORMAL errors (covariance C_E - C_D); the enlarged version, primary here, uses
 kE^2 (C_E - C_D), kE the N-a width per angular slice (data/dr4_wx_factors_kke.txt, second
 line). Pairs without a positive definite C_E - C_D are in neither part.
 Mock scatter for (d): the simulated skies carry no changed pairs and the number of changed
 pairs comes from measured motions, which `gates` does not load; so `gates` records the
 scatter for RANDOM subsets at a ladder of sizes and `sky` interpolates (in ln share).
"""
import argparse
import contextlib
import json
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import dr4_wx_match as M      # noqa: E402  (asserts the hashes of dr4_wx_read and dr4_wx_common)
import dr4_wx_e3 as E3        # noqa: E402
import dr4_wx_noise as N      # noqa: E402
import dr4_wx_read as WXR     # noqa: E402

NAMES, BINS, SPECS, WIDE = M.NAMES, M.BINS, M.SPECS, (1, 2, 3)
DATA = os.path.join(ROOT, 'data')
OUT = {k: os.path.join(DATA, f'dr4_wx_idx_{k}.txt') for k in ('selftest', 'gates', 'sky', 'skytest')}
NG = len(WXR.ALPHAS)                       # spec j = 0..30 is the index j/10
NT = len(WXR.SHARES)                       # specs 31..51: the tables form, share of orbits at e 0.95-0.995
assert all(SPECS[j] == ('a', float(a)) for j, a in enumerate(WXR.ALPHAS))
assert all(SPECS[NG + j] == ('t', float(a)) for j, a in enumerate(WXR.SHARES))
FORMS = {'a': slice(0, NG), 't': slice(NG, NG + NT)}
COMMON = (1.6, 1.6, 1.3, 0.8)              # pooled fit of the tenth addition: truth of I2 and I4
TRUTH21 = (1.6, 2.1, 1.3, 0.8)             # truth of gates (b), (d), (e), (f), (g)
HELD = 1.6                                 # index imposed at 2-6 kAU in gate (d)
STARTS = (10, 16, 24)                      # I5: index 1.0, 1.6, 2.4 in every bin
KAPPA = 1.05                               # gate (f)
K0, K1 = 200, 550                          # coarse ln v~ bins kept per angle cell: -5.0 to +2.0, the rest clipped
CHI2_CUT = 11.829                          # dr4_wx_factors.CHI2_3SIG_2D
LADDER = (0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50)        # shares of the random subsets standing in for (d)
SPLITS = (('a', 'mass ratio >= 0.9 | the rest'), ('b', 'nearer half | farther half'),
          ('c', 'brighter half | fainter half (EDR3 G of the fainter star)'),
          ('d', 'motion changed between releases, enlarged errors | the rest'),
          ('d_formal', 'motion changed between releases, formal errors | the rest'))
RV_KEYS = (('vt', 'vt_rv4'), ('gam', 'gam_rv4'), ('has_rv', 'has_rv4'), ('pmcor', 'pmcor_rv4'))
STALE = ('u_par', 'u_perp')                # vector of the catalogue variant; no function used here reads it
# recorded values (4 decimals; index 1 decimal)
REAL_REC = {
    'wb5': ((0.9658, 0.9907, 0.9042), (1.6, 1.5, 1.3, 0.9), 'data/dr4_wx_match_sky.txt (i)'),
    'p1': ((1.0607, 0.9841, 1.0178), (1.5, 2.1, 1.3, 0.6), 'data/dr4_wx_match_sky.txt (i)'),
    'p1 q123': ((1.0620, 0.9847, 1.0283), (1.6, 2.0, 1.2, 0.7), 'data/dr4_wx_e3_sky_p1.txt L115, L130-132'),
    'p1 all': ((1.0690, 0.9842, 0.9954), (1.4, 1.8, 1.2, 0.7), 'data/dr4_wx_e3_sky_p1.txt L172, L187-189'),
    'both': ((0.9881, 0.9892, 0.9340), (1.6, 1.6, 1.3, 0.8), 'data/dr4_wx_match_sky.txt (vi), (ix)')}
SYN_REC = {                                # the same simulated sky (seed 4242) in data/dr4_wx_match_skytest.txt
    'wb5': ((0.9596, 0.9998, 0.9504), (1.6, 1.3, 1.2, 1.1), 'data/dr4_wx_match_skytest.txt (i)'),
    'p1': ((0.9971, 0.9478, 0.9352), (1.5, 2.1, 1.2, 0.5), 'data/dr4_wx_match_skytest.txt (i)'),
    'both': ((0.9861, 1.0037, 0.9700), (1.6, 1.5, 1.2, 1.0), 'data/dr4_wx_match_skytest.txt (vi), (ix)')}


class Stop(Exception):
    pass


# ------------------------------------------------------------------ DR4 radial velocities
def with_rv4(P):
    """a copy of the paper's pair dict read with DR4 radial velocities"""
    Q = {k: v for k, v in P.items() if k not in STALE}
    for a, b in RV_KEYS:
        if b in P:
            Q[a] = P[b]
        else:
            assert a in ('vt', 'gam') and a not in P, f'{b} absent'       # velocities removed at loading
    return Q


_OBS = WXR.observe


def observe_rv4(Q, B, idx, rng, kappa=1.0, vr_sig=35.0):
    """(uO of the rv4 reading, uE of the catalogue reading), same draws"""
    st = rng.bit_generator.state
    _, uE = _OBS(Q, B, idx, rng, kappa, vr_sig)
    end = rng.bit_generator.state
    rng.bit_generator.state = st
    uO, _ = _OBS(dict(Q, has_rv=Q['has_rv4']), B, idx, rng, kappa, vr_sig)
    assert rng.bit_generator.state == end
    return uO, uE


@contextlib.contextmanager
def rv4_mode():
    WXR.observe = observe_rv4
    try:
        yield
    finally:
        WXR.observe = _OBS


def sim_two(Q, sim, st, seed):
    """((ln v~, gam) catalogue, the same rv4) of one simulated sky"""
    out = []
    for ctx in (contextlib.nullcontext, rv4_mode):
        with ctx():
            vt, g, _ = WXR.sim_sky(Q, sim.B, sim.samp, st, np.random.default_rng(seed))
        out.append((np.log(vt), g))
    return out


class P1:
    """the paper's 14,070 pairs, both variants of the reference, samples of dr4_wx_e3.samples_for"""
    def __init__(self, keep, log, names=('main', 'q123', 'all'), cat=True):
        k5, kE5 = WXR.read_factors(M.KFILE)
        P, _, _ = E3.load('p1', keep_velocities=keep)
        if not keep:
            assert not any(k in P for k in WXR.VEL_KEYS + E3.P1_VEL_KEYS)
        self.P = {'cat': P, 'rv4': with_rv4(P)}
        self.k, self.kE = (WXR.k_from_theta(P['theta_arcsec'], x) for x in (k5, kE5))
        self.rows = {n: np.nonzero(m)[0] for n, m in E3.samples_for(P, 'p1').items() if n in names}
        B = WXR.bank(1_000_000, 101)
        self.S = {}
        for v in ('cat', 'rv4') if cat else ('rv4',):
            ref = WXR.Ref(self.P[v], B, K=200, seed=303, k=self.k, kE=self.kE)
            self.S[v] = {n: M.Samp('p1', self.P[v], ref, r, label='p1' if n == 'main' else f'p1 {n}') for n, r in self.rows.items()}
            for S in self.S[v].values():
                S.Pm = WXR.subset(self.P[v], S.rows)
                S.km, S.kEm = self.k[S.rows], self.kE[S.rows]
        h, h4 = (np.asarray(P[k]).astype(bool) for k in ('has_rv', 'has_rv4'))
        self.h4 = h4
        log(f'paper\'s pairs: {len(h)}; without a radial velocity: catalogue {int((~h).sum())}, DR4 rule {int((~h4).sum())}; with one in the '
            f'catalogue but not under the DR4 rule {int((h & ~h4).sum())}; samples ' + ', '.join(
                f'{n} {len(r)} (without: {int((~h[r]).sum())}, {int((~h4[r]).sum())})' for n, r in self.rows.items()))


# ------------------------------------------------------------------ index: pooled fit, refit, imposed values
def pooled_fit(Ss, Ts=None, f=None, form='a'):
    """one index (form 't': one share of the tables form) per bin for several samples: maximum of
    the summed log likelihood of the angles (dr4_wx_match.Design.ia_common), optionally with a
    companion share f[sample][bin] and other tables; returns positions on the form's grid,
    chi-square (6 cells per sample, summed), half-unit interval"""
    Ts = Ts or [S.T for S in Ss]
    ia, chi, iv = [], [], []
    for s in range(4):
        ps = []
        for k, T in enumerate(Ts):
            p = WXR.norm(T.ang[0, FORMS[form], s])
            ps.append(p if f is None else (1 - f[k][s])*p + f[k][s]*WXR.norm(T.ang[1, FORMS[form], s]))
        L = sum(WXR.lnl_cells(S.counts[s][None], p) for S, p in zip(Ss, ps))
        j = int(np.argmax(L))
        ok = np.nonzero(L >= L[j] - 0.5)[0]
        ia.append(j)
        iv.append((int(ok.min()), int(ok.max())))
        chi.append(sum(WXR.chi6(S.counts[s], p[j]) for S, p in zip(Ss, ps)))
    return ia, chi, iv


def pooled_fit_comp(Ss):
    """pooled index with each sample's companion share per bin matched to its tail, two rounds
    as in dr4_wx_read.estimate"""
    ia, g = pooled_fit(Ss)[0], [[0], [1], [2], [3]]
    for _ in range(2):
        f = []
        for S in Ss:
            tl = np.array([np.mean(S.ln[p] > WXR.LN_TAIL) for p in S.pos])
            f.append(WXR.match_f(tl, *(WXR.tail_share(WXR.view_hist(S.T, c, ia, 's', g)) for c in (0, 1))))
        out = pooled_fit(Ss, f=f)
        ia = out[0]
    return out + (f,)


def cells18(S):
    return np.minimum((S.gam/5).astype(int), 17)


def refit_lnl(S, C):
    """log likelihood (resamples, bins, 31) of the resampled angles, reference resampled too"""
    cell = cells18(S)
    out = np.empty((len(C), 4, NG))
    for s in range(4):
        c = C[:, S.pos[s]].astype(np.float32)
        A = S.ph.A(s, 0)
        n = np.asarray(c @ np.eye(18, dtype=np.float32)[cell[S.pos[s]]], np.float64)
        m = np.asarray(c @ A.reshape(len(A), -1), np.float64).reshape(len(C), NG, 18)
        out[:, s] = WXR.lnl_cells(n[:, None, :], m)
    return out


def imposed(ia, b, j):
    """the index dict ia with spec j in separation bin b of every sample"""
    return {nm: [j if s == b else x for s, x in enumerate(v)] for nm, v in ia.items()}


def numbers_at(con, ia):
    """the three numbers (dict of Contrast per wide bin) at the index dict ia"""
    return np.array([np.exp(con[b].ln(ia)) for b in WIDE])


def number_refit(c, b, J):
    """resamples of a number with the index of the wide and of the close bin refitted; J (nb, 4)"""
    D = []
    for g, s in ((0, b), (1, 0)):
        x = np.empty(len(J))
        for j in np.unique(J[:, s]):
            m = J[:, s] == j
            x[m] = c.Db(g, {nm: [int(j)]*4 for nm in NAMES})[m]
        D.append(x)
    return np.exp(D[0] - D[1])


def u_contrasts(S):
    one = np.zeros(S.n, int)
    return {b: M.contrast(S, b, one, 1) for b in WIDE}


# ------------------------------------------------------------------ I5: no fitted index
def fold(x, nc):
    """18 cells of 5 degrees on axis 1 -> nc cells"""
    return x if nc == 18 else x.reshape(x.shape[0], nc, 18//nc, *x.shape[2:]).sum(2)


def angle_matched_median(h, n, nc, lo, dl):
    """median ln v~ of the reference h (m, 18, bins) after its cells are given the sky's shares n (m, 18)"""
    h, n = fold(h, nc), fold(n, nc)
    r = h.sum(2)
    q = M.ratio(n/n.sum(1, keepdims=True), r/r.sum(1, keepdims=True))
    return WXR.hist_quantile(np.einsum('mc,mcv->mv', q, h), 0.5, lo, dl)


class I5:
    """the number of a dr4_wx_match.Contrast read with the angle-matched reference"""
    def __init__(self, con):
        self.c, self.pt = con, {}

    def joint(self, i, j):
        """reference of group i at start index j, by angle cell and fine ln v~ (no velocity of the sky)"""
        if (i, j) not in self.pt:
            G, w, h = self.c.g[i], self.c.w1[i][0], np.zeros(18*WXR.NB)
            for k, (S, s, loc) in enumerate(G.parts):
                rr = S.rows[S.pos[s][loc]]
                ww, _ = S.ref.weights(SPECS[j], 0, rr)
                key = S.ref.c0[rr].astype(np.int64)*WXR.NB + WXR.fine_bin(S.ref.l0[rr])
                h += np.bincount(key.ravel(), (ww*w[G.ends[k]:G.ends[k + 1], None]).ravel(), 18*WXR.NB)
            self.pt[i, j] = h.reshape(1, 18, WXR.NB)
        return self.pt[i, j]

    def onehot(self, i):
        c = np.concatenate([cells18(S)[S.pos[s][loc]] for S, s, loc in self.c.g[i].parts])
        return np.eye(18, dtype=np.float32)[c]

    def refs(self, i, j, nc):
        return float(angle_matched_median(self.joint(i, j), np.asarray(self.c.w1[i] @ self.onehot(i), float), nc, WXR.LO, WXR.DL)[0])

    def ln(self, j, nc=6):
        m = []
        for i in (0, 1):
            v, o = self.c._sorted(i)
            m.append(float(M.wmed_rows(v, self.c.w1[i][:, o])[0]) - self.refs(i, j, nc))
        return m[0] - m[1]

    def lnb(self, j, ncs, cache):
        """resamples (set_boot done on the contrast) for each number of cells in ncs"""
        out = {nc: 0.0 for nc in ncs}
        for i, sign in ((0, 1.0), (1, -1.0)):
            G, W, w1, E = self.c.g[i], self.c.wb[i], self.c.w1[i].astype(np.float32), self.onehot(i)
            hb, h1 = 0.0, 0.0
            for k, (S, s, loc) in enumerate(G.parts):
                H = pair_joint(S, s, j, cache)
                assert len(loc) == len(H)
                sl = slice(G.ends[k], G.ends[k + 1])
                hb, h1 = hb + W[:, sl] @ H, h1 + w1[:, sl] @ H
            v, o = self.c._sorted(i)
            med = M.wmed_rows(v, W[:, o])
            lo = WXR.LOC + K0*WXR.DLC
            hb, h1 = (np.asarray(x, np.float64).reshape(len(x), 18, K1 - K0) for x in (hb, h1))
            nb_, n1 = np.asarray(W @ E, float), np.asarray(w1 @ E, float)
            for nc in ncs:
                r = self.refs(i, j, nc) + angle_matched_median(hb, nb_, nc, lo, WXR.DLC) - angle_matched_median(h1, n1, nc, lo, WXR.DLC)[0]
                out[nc] = out[nc] + sign*(med - r)
        return out


def pair_joint(S, s, j, cache):
    """per-pair reference histogram by angle cell and coarse ln v~, start index j"""
    key = (S.label, s, j)
    if key not in cache:
        rr = S.rows[S.pos[s]]
        w, _ = S.ref.weights(SPECS[j], 0, rr)
        nv = K1 - K0
        cb = np.clip(((S.ref.l0[rr] - WXR.LOC)/WXR.DLC).astype(np.int64), K0, K1 - 1) - K0
        pid = np.repeat(np.arange(len(rr)), S.ref.K)
        k = (pid*18 + S.ref.c0[rr].astype(np.int64).ravel())*nv + cb.ravel()
        cache[key] = np.bincount(k, w.ravel(), len(rr)*18*nv).astype(np.float32).reshape(len(rr), 18*nv)
    return cache[key]


# ------------------------------------------------------------------ I4: the splits
def property_splits(S):
    """splits (a), (b), (c): {key: [(positions of part 1, of part 2) within the bin, per bin]}"""
    P = S.Pm
    m1, m2, d = (np.asarray(P[k], float) for k in ('m1', 'm2', 'dist_pc'))
    g = np.maximum(np.asarray(P['g1_e'], float), np.asarray(P['g2_e'], float))
    q = np.minimum(m1, m2)/np.maximum(m1, m2)
    out = {'a': [], 'b': [], 'c': []}
    for p in S.pos:
        for k, m in (('a', q[p] >= 0.9), ('b', d[p] <= np.median(d[p])), ('c', g[p] <= np.median(g[p]))):
            out[k].append((np.nonzero(m)[0], np.nonzero(~m)[0]))
    return out


def changed(P, kE):
    """chi-square of D as calcs/dr4_wx_factors.py forms it (dr4_wx_noise.na_components, covariance C_E - C_D),
    enlarged version = that over kE^2; returns enlarged flags, formal flags, evaluable"""
    v = {r: np.stack([np.asarray(P[f'pm{a}1_{r}'], float) - np.asarray(P[f'pm{a}2_{r}'], float) for a in ('ra', 'dec')], 1) for r in 'de'}
    Z, pd = N.na_components(v['d'] - v['e'], WXR.pm_cov(P, 'e') - WXR.pm_cov(P, 'd'), P['pa_deg'])
    chi = np.where(pd, Z[0]**2 + Z[1]**2, 0.0)
    return pd & (chi/kE**2 > CHI2_CUT), pd & (chi > CHI2_CUT), pd


def pair_angles(S, s, form):
    """(pairs, grid of the form, 18) angle histograms of the reference per pair"""
    if form == 'a':
        return S.ph.A(s, 0)
    c = S.__dict__.setdefault('At', {})
    if s not in c:
        rr = S.rows[S.pos[s]]
        k = (np.repeat(np.arange(len(rr)), S.ref.K)*18 + S.ref.c0[rr].astype(np.int64).ravel())
        c[s] = np.stack([np.bincount(k, S.ref.weights(sp, 0, rr)[0].ravel(), len(rr)*18).reshape(len(rr), 18)
                         for sp in SPECS[FORMS['t']]], 1).astype(np.float32)
    return c[s]


class PartRef:
    """angle reference of a fixed part of a bin (its own pairs only)"""
    def __init__(self, S, s, loc, form='a'):
        self.p = WXR.norm(pair_angles(S, s, form)[loc].sum(0, dtype=np.float64)) if len(loc) else None
        self.idx, self.n = S.pos[s][loc], len(loc)

    def fit(self, cell):
        """(position on the form's grid, chi-square) for the folded-angle cells of the sample"""
        if self.n == 0:
            return -1, np.nan
        c = np.bincount(cell[self.idx], minlength=18).astype(float)
        j = int(np.argmax(WXR.lnl_cells(c[None], self.p)))
        return j, WXR.chi6(c, self.p[j])


# ------------------------------------------------------------------ printing
def pct(x, q=(5, 95), d=4, sign=''):
    return '[' + ', '.join(f'{v:{sign}.{d}f}' for v in np.percentile(x, q)) + ']'


def ms(x, d=4):
    x = np.asarray(x, float)
    return f'{x.mean():+.{d}f} (scatter {x.std(ddof=1):.{d}f}, s.e. {x.std(ddof=1)/np.sqrt(len(x)):.{d}f})'


def jtxt(ia):
    return ', '.join(f'{j/10:.1f}' for j in ia)


def fours(x):
    return ', '.join(f'{v:.4f}' for v in x)


def etxt(E, form='alpha', d=1):
    return ' | '.join(f'{E[s][form][0]:.{d}f} ({E[s][form][1]:.{d}f}-{E[s][form][2]:.{d}f}) chi2 {E[s][form][3]:.1f}' for s in range(4))


# ------------------------------------------------------------------ selftest
def fake_motions(P, kE, share, seed=77):
    """simulated relative motions of the two releases (no measured one): D normal with covariance
    kE^2 (C_E - C_D); a share of the pairs gets a tenfold D"""
    rng = np.random.default_rng(seed)
    n = len(P['pair'])
    S, _ = WXR.sqrtm2((WXR.pm_cov(P, 'e') - WXR.pm_cov(P, 'd'))*(kE*kE)[:, None, None])
    d = np.einsum('nij,nj->ni', S, rng.normal(size=(n, 2)))*np.where(rng.random(n) < share, 10.0, 1.0)[:, None]
    Q = dict(P)
    for k, a in enumerate(('ra', 'dec')):
        Q[f'pm{a}2_d'] = Q[f'pm{a}2_e'] = Q[f'pm{a}1_e'] = np.zeros(n)
        Q[f'pm{a}1_d'] = d[:, k]
    return Q


def selftest(args, log):
    ok_all = []

    def ck(ok, txt):
        ok_all.append(bool(ok))
        log(f'  [{"PASS" if ok else "FAIL"}] {txt}')
    log('(i) with_rv4 on the paper\'s pair dict; its measured velocities were removed at loading and replaced by random numbers')
    P, _, _ = E3.load('p1', keep_velocities=False)
    n = len(P['pair'])
    rng = np.random.default_rng(5)
    for k in ('vt', 'gam', 'vt_rv4', 'gam_rv4', 'u_par', 'u_perp'):
        P[k] = rng.random(n)
    Q = with_rv4(P)
    same = [k for k in Q if Q[k] is P[k] or np.array_equal(Q[k], P[k])]
    ck(set(P) - set(same) == {a for a, _ in RV_KEYS} | set(STALE), 'keys that differ: exactly vt, gam, has_rv, pmcor; dropped: u_par, u_perp')
    ck(all(np.array_equal(Q[a], P[b]) for a, b in RV_KEYS), 'the four keys hold the rv4 values')
    P2 = dict(P, **{b: P[a] for a, b in RV_KEYS})
    Q2 = with_rv4(P2)
    ck(set(Q2) == set(P2) - set(STALE) and all(np.array_equal(Q2[k], P2[k]) for k in Q2), 'rv4 keys set equal to the catalogue keys: the switch is the identity')
    k5, kE5 = WXR.read_factors(M.KFILE)
    ka = [WXR.k_from_theta(P['theta_arcsec'], x) for x in (k5, kE5)]
    q, q4 = WXR.prep(P, *ka), WXR.prep(Q, *ka)
    diff = [k for k in q if not np.array_equal(q[k], q4[k])]
    ck(set(diff) == {'has_rv', 'pfix'}, f'prep(): arrays that differ between the two variants: {diff}')
    log('(ii) numbers at an imposed index; one simulated sky per sample on the real pairs\' properties')
    D = M.load_samples(False, log)
    sim = M.Simulator(D)
    for nm in NAMES:
        sim.sky(nm, [8000, 0], alpha=COMMON)
        S = D[nm]
        g = S.est['s']['gamma_c'][1:]
        ck(np.array_equal(numbers_at(u_contrasts(S), {nm: S.ia}), g), f'{nm}: imposed index = fitted index returns dr4_wx_read.estimate, bit for bit')
        j = [15, 9, 20, 4]
        e = WXR.estimate(S.T, S.ln, S.gam, S.sb, S.gb, S.groups, ia_c=j, ia_m=j)['s']['gamma_c'][1:]
        ck(np.array_equal(numbers_at(u_contrasts(S), {nm: j}), e), f'{nm}: imposed 1.5, 0.9, 2.0, 0.4 returns estimate(ia_c = the same), bit for bit')
    log('(iii) pooled fit, refit, fits of parts')
    Dn = M.Design(D, variants=False)
    Ss = [D[nm] for nm in NAMES]
    ck(pooled_fit(Ss)[0] == Dn.ia_common()['p1'], 'pooled_fit == dr4_wx_match.Design.ia_common')
    ck(all(pooled_fit([S], form='t')[0] == [S.est['E_c'][s]['share'][4] for s in range(4)] for S in Ss),
       'pooled_fit of one sample, tables form == the share fitted by dr4_wx_read.fit_alpha')

    def brute(S, loc, form='alpha'):
        T = WXR.Tables(S.ref, S.rows[loc], SPECS)
        cnt = np.bincount(S.sb[loc]*18 + cells18(S)[loc], minlength=72).reshape(4, 18).astype(float)
        return [E[form][4] if E else -1 for E in WXR.fit_alpha(cnt, T)]
    for S in Ss:
        L1 = refit_lnl(S, np.ones((1, S.n), np.uint8))
        ck([int(x) for x in np.argmax(L1[0], 1)] == S.ia, f'{S.name}: refit at unit multiplicities returns the fitted index')
        C = M.Counts(2).of(S)
        J = np.argmax(refit_lnl(S, C), 2)
        for i in range(2):
            ck(brute(S, np.repeat(np.arange(S.n), C[i])) == list(J[i]),
               f'{S.name}: resample {i}: refit == dr4_wx_read.Tables + fit_alpha on the resampled pairs')
        sp = property_splits(S)
        for k, form, key in (('a', 'a', 'alpha'), ('b', 'a', 'alpha'), ('c', 't', 'share')):
            a = [PartRef(S, s, sp[k][s][0], form).fit(cells18(S))[0] for s in range(4)]
            ck(a == brute(S, np.sort(np.concatenate([S.pos[s][sp[k][s][0]] for s in range(4)])), key),
               f'{S.name}: split ({k}) part 1, {key}: PartRef.fit == Tables + fit_alpha on that part')
    c = Dn.PO[1]
    c.set_boot(M.Counts(20))
    com = Dn.ia_common()
    ck(np.array_equal(number_refit(c, 1, np.tile(com['p1'], (20, 1))), np.exp(c.lnb(com))), 'number_refit with a constant index == Contrast.lnb')
    log('(iv) I5')
    r = I5(c)
    for i in (0, 1):
        h = r.joint(i, 16)
        x = angle_matched_median(h, h.sum(2), 6, WXR.LO, WXR.DL)[0]
        y = c.ref_pt(i, {nm: [16]*4 for nm in NAMES})
        ck(abs(x - y) < 1e-9, f'group {i}: sky shares set equal to the reference\'s: the reference median of step R at the start index (difference {abs(x - y):.1e})')
    v = r.lnb(16, (6, 18), {})

    class One:                                            # unit multiplicities
        nb = 1

        def of(self, S):
            return np.ones((1, S.n), np.uint8)
    ln6 = {nc: r.ln(16, nc) for nc in (6, 18)}
    ck(all(abs(np.median(v[nc]) - ln6[nc]) < 0.03 for nc in v), 'the resamples of I5 lie around the point value (within 0.03)')
    c.set_boot(One())
    v1 = r.lnb(16, (6, 18), {})
    ck(all(abs(v1[nc][0] - ln6[nc]) < 1e-6 for nc in v1), 'the resampling code at unit multiplicities returns the point value to 1e-6')
    log('(v) one sky read twice')
    S = D['p1']
    Q = dict(sim.Q['p1'], has_rv4=sim.Q['p1']['has_rv'])
    st = dict(WXR.STD_TRUTH, alpha=np.array(COMMON), comp=0.1)
    a, b = sim_two(Q, sim, st, [8001, 1])
    v, g, _ = WXR.sim_sky(sim.Q['p1'], sim.B, sim.samp, st, np.random.default_rng([8001, 1]))
    ck(np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1]), 'has_rv4 = has_rv: both readings identical')
    ck(np.array_equal(a[0], np.log(v)) and np.array_equal(a[1], g), 'the catalogue reading == dr4_wx_read.sim_sky')
    Q['has_rv4'] = S.Pm['has_rv4'].astype(bool)
    a, b = sim_two(Q, sim, st, [8001, 1])
    ch = Q['has_rv4'] != Q['has_rv']
    ck(np.array_equal(a[0] != b[0], ch), f'has_rv4 of the loader: v~ changes for exactly the {int(ch.sum())} pairs whose flag differs')
    log('(vi) flags of split (d) on simulated motions')
    e, f, pd = changed(fake_motions(S.Pm, S.kEm, 0.0), S.kEm)
    x, y = e.sum()/pd.sum(), f.sum()/pd.sum()
    ck(0.0010 <= x <= 0.0050 and y > 2*x, f'D drawn with covariance kE^2 (C_E - C_D): share above the cut {x:.4f} enlarged (0.0027 expected), {y:.4f} formal')
    log(f'SELFTEST: {sum(ok_all)} of {len(ok_all)} PASS')


# ------------------------------------------------------------------ gates
def shares_from_records(log):
    """companion share matched to the tail, per separation bin, from the public records"""
    out = {}
    for nm, fn, a, note in (('wb5', 'dr4_wx_sky.txt', 66, 'step R, separation bins'),
                            ('p1', 'dr4_wx_e3_sky_p1.txt', 55, 'EDR3 mode, kE measured; the DR4-mode share is not in that record')):
        L = open(os.path.join(DATA, fn), encoding='ascii').read().splitlines()[a - 1:a + 3]
        assert all(b.split()[0] in x for b, x in zip(BINS, L)), 'record lines moved'
        out[nm] = [float(re.search(r'\| f (\d\.\d+)', x).group(1)) for x in L]
        log(f'  companion share {nm}: {out[nm]} (data/{fn} L{a}-{a + 3}; {note})')
    return out


def sky_by_bin(sim, S, seed, i, alpha, share):
    """one Newtonian sky with a companion share per separation bin: sim_sky bin by bin (own seed
    each); the first round of draws is the same whatever the share"""
    ln, gam = np.empty(S.n), np.empty(S.n)
    for s in range(4):
        st = dict(WXR.STD_TRUTH, alpha=np.array(alpha), comp=share[s])
        rng = np.random.default_rng([seed, i, NAMES.index(S.name), s])
        q = dict(WXR.qsub(sim.Q[S.name], S.pos[s]), n=len(S.pos[s]))
        v, g, _ = WXR.sim_sky(q, sim.B, sim.samp, st, rng)
        ln[S.pos[s]], gam[S.pos[s]] = np.log(v), g
    return ln, gam


def gates(args, log):
    t0 = time.time()
    Dcat = M.load_samples(False, log)
    p1 = P1(False, log, names=('main',), cat=False)
    Sc, S4 = Dcat['p1'], p1.S['rv4']['main']
    D = {'wb5': Dcat['wb5'], 'p1': S4}
    assert np.array_equal(Sc.rows, S4.rows)
    Dn = M.Design(D, variants=False)
    sim = M.Simulator(D)
    Qc = dict(WXR.prep(Sc.Pm, Sc.km, Sc.kEm), has_rv4=Sc.Pm['has_rv4'].astype(bool))
    con = {'wb5': Dn.U['wb5'], 'p1': Dn.U['p1'], 'both': Dn.PO}
    five = {k: {b: I5(con[k][b]) for b in WIDE} for k in con}
    ns, n2 = args.nsky, args.nsky2
    res = {}

    def verdict(g, ok):
        res[g] = res.get(g, True) and bool(ok)
        return 'PASS' if ok else 'FAILED'
    log(f'setup {time.time() - t0:.1f} s; {ns} skies in gates (b) to (g), {n2} in I2 and I4; Newton, separation law 1.6, k and kE of the '
        'factor file, the catalogue\'s cut; the paper\'s pairs with DR4 radial velocities unless said; bins ' + ' | '.join(BINS))
    # ---- (b), (d), (e), (f), (g): the same skies, without and with the factor
    t = time.time()
    jt, jh = int(round(10*TRUTH21[1])), int(round(10*HELD))
    J = {nm: [] for nm in NAMES}
    X = {k: ([], []) for k in con}
    V = {}
    for kap in (1.0, KAPPA):
        for i in range(ns):
            for nm in NAMES:
                sim.sky(nm, [9100, i], np.where(D[nm].sb > 0, kap, 1.0), alpha=TRUTH21)
            ia = dict(both=Dn.ia_common(), **{nm: {nm: D[nm].ia} for nm in NAMES})
            for k in con:
                V.setdefault((k, 'fit', 0, kap), []).append(numbers_at(con[k], ia[k]))
                for nc in (6, 18):
                    for j in STARTS:
                        V.setdefault((k, nc, j, kap), []).append([np.exp(five[k][b].ln(j, nc)) for b in WIDE])
                if kap == 1.0:
                    for y, j in zip(X[k], (jh, jt)):
                        y.append(np.exp(con[k][1].ln(imposed(ia[k], 1, j))))
            if kap == 1.0:
                for nm in NAMES:
                    J[nm].append(D[nm].ia)
    log('')
    log(f'GATE (b): truth index {TRUTH21}, fitted index per bin; pass: mean at 2-6 kAU within 0.1 of 2.1')
    for nm in NAMES:
        a = np.array(J[nm])/10
        log(f'  {nm:>4s}: mean ' + ', '.join(f'{x:.3f}' for x in a.mean(0)) + '; scatter ' + ', '.join(f'{x:.3f}' for x in a.std(0, ddof=1))
            + f'  {verdict("b", abs(a[:, 1].mean() - 2.1) <= 0.1)}')
    log('')
    log(f'GATE (d): the same skies with the index held at {HELD} at 2-6 kAU (close bin at its fit); pass: the ratio to the number at 2.1 equals, '
        'on every sky, the ratio of the I3 table (made on another sky, truth of I2) to 1e-9')
    for nm in NAMES:
        sim.sky(nm, [9101, 0], alpha=COMMON)
    ia = dict(both=Dn.ia_common(), **{nm: {nm: D[nm].ia} for nm in NAMES})
    for k in con:
        tab = numbers_at(con[k], imposed(ia[k], 1, jh))[0]/numbers_at(con[k], imposed(ia[k], 1, jt))[0]
        h, tr = (np.array(x) for x in X[k])
        dev = np.max(np.abs(h/tr - tab))
        log(f'  {k:>4s}: held at {HELD}: mean number {h.mean():.4f} (scatter {h.std(ddof=1):.4f}, s.e. {h.std(ddof=1)/np.sqrt(ns):.4f}); held at 2.1: '
            f'{tr.mean():.4f}; ratio of the table {tab:.9f}, largest deviation {dev:.1e}  {verdict("d", dev < 1e-9)}')
    log('')
    log(f'GATES (e) and (f), I5 (six cells): the same skies; (e) mean number within 0.01 of 1; (f) the wide pairs\' speeds times {KAPPA}, mean number '
        f'within 0.01 of {KAPPA}; each start, each sample, each wide bin. A bin passes if every sample and start passes in it; "both" is information, the '
        'eighteen cells too')
    okb = {g: [True]*3 for g in 'ef'}
    for g, kap in (('e', 1.0), ('f', KAPPA)):
        for k in con:
            for nc in (6, 18):
                for j in STARTS:
                    a = np.array(V[k, nc, j, kap])
                    cells = []
                    for b in range(3):
                        ok = abs(a[:, b].mean() - kap) <= 0.01
                        txt = ''
                        if nc == 6 and k != 'both':
                            okb[g][b] &= bool(ok)
                            txt = ' ' + verdict(g, ok)
                        cells.append(f'{a[:, b].mean():.4f} (s.e. {a[:, b].std(ddof=1)/np.sqrt(ns):.4f}){txt}')
                    log(f'  ({g}) {k:>4s}, {nc:2d} cells, start {j/10:.1f}: ' + ' | '.join(cells))
            a = np.array(V[k, 'fit', 0, kap])
            log(f'  ({g}) {k:>4s}, with a fitted index    : ' + ' | '.join(f'{x:.4f}' for x in a.mean(0)) + ' (information)')
    for b in WIDE:
        log(f'I5 GATE {BINS[b]}: e {"PASS" if okb["e"][b - 1] else "FAILED"}, f {"PASS" if okb["f"][b - 1] else "FAILED"}')
    log('GATE (g), scatter per sky of I5 beside that of the number with a fitted index (Newtonian skies; no pass mark)')
    for k in con:
        log(f'  {k:>4s}: fitted index ' + ', '.join(f'{x:.4f}' for x in np.std(V[k, 'fit', 0, 1.0], 0, ddof=1)) + '; I5 ' + '; '.join(
            f'{nc} cells start {j/10:.1f} ' + ', '.join(f'{x:.4f}' for x in np.std(V[k, nc, j, 1.0], 0, ddof=1)) for nc in (6, 18) for j in STARTS))
        d = np.array(V[k, 6, 16, 1.0]) - np.array(V[k, 'fit', 0, 1.0])
        log(f'        I5 (six cells, start 1.6) minus fitted-index number: ' + ', '.join(ms(d[:, b]) for b in range(3)))
    log('  Control of the code (information): I5 on skies whose index is 1.6 in every bin, start 1.6, six cells; the form of f(e) is then the true one')
    for kap in (1.0, KAPPA):
        a = {k: [] for k in con}
        for i in range(ns):
            for nm in NAMES:
                sim.sky(nm, [9110, i], np.where(D[nm].sb > 0, kap, 1.0), alpha=(1.6,)*4)
            for k in con:
                a[k].append([np.exp(five[k][b].ln(16)) for b in WIDE])
        log(f'    speeds of the wide pairs x {kap}: ' + '; '.join(f'{k} ' + ', '.join(
            f'{x:.4f} (s.e. {y:.4f})' for x, y in zip(np.mean(a[k], 0), np.std(a[k], 0, ddof=1)/np.sqrt(ns))) for k in con))
    log('  Reference alone, WB5 pairs at 2-6 kAU: median v~ in the six cells of the folded angle (0-15, ..., 75-90 degrees), and the shares of the cells')
    for j in (10, 16, 21, 24):
        h = fold(five['wb5'][1].joint(0, j), 6)[0]
        log(f'    index {j/10:.1f}: ' + ', '.join(f'{np.exp(x):.3f}' for x in WXR.hist_quantile(h, 0.5)) + '; shares ' + ', '.join(
            f'{x:.3f}' for x in h.sum(1)/h.sum()))
    log(f'  ({time.time() - t:.0f} s)')
    # ---- (c)
    log('')
    log(f'GATE (c): the paper\'s clean pairs, one sky read twice (rv4 minus catalogue); truth index {COMMON}; pass: mean change of the number, own '
        'index, within 0.005 at 35 km/s at 2-6 and 6-20 kAU')
    Uc = u_contrasts(Sc)
    for vr in (35.0, 70.0):
        t = time.time()
        st = dict(WXR.STD_TRUTH, alpha=np.array(COMMON), vr_sig=vr)
        dj, dn, di, nc = [], [], [], []
        for i in range(ns):
            a, b = sim_two(Qc, sim, st, [9200, i])
            Sc.set_sky(*a)
            S4.set_sky(*b)
            x = numbers_at(Uc, {'p1': Sc.ia})
            nc.append(x)
            dn.append(numbers_at(con['p1'], {'p1': S4.ia}) - x)
            di.append(numbers_at(con['p1'], {'p1': Sc.ia}) - x)
            dj.append((np.array(S4.ia) - np.array(Sc.ia))/10)
        dj, dn, di = np.array(dj), np.array(dn), np.array(di)
        log(f'  true dispersion {vr:.0f} km/s ({time.time() - t:.0f} s); mean number, catalogue: {fours(np.mean(nc, 0))}')
        for s in range(4):
            log(f'    index  {BINS[s]:>9s}: {ms(dj[:, s])}; share of skies unchanged {np.mean(np.abs(dj[:, s]) < 0.05):.3f}, |change| >= 0.2 in '
                f'{np.mean(np.abs(dj[:, s]) > 0.15):.3f}')
        for b in WIDE:
            v = ('  ' + verdict('c', abs(dn[:, b - 1].mean()) <= 0.005)) if (vr == 35.0 and b < 3) else '  (information)'
            log(f'    number {BINS[b]:>9s}: own index {ms(dn[:, b - 1])}{v}; catalogue index imposed {ms(di[:, b - 1])}')
    # ---- I2 and the scatter for I4
    log('')
    log(f'I2: both samples drawn with ONE index per bin, {COMMON}, each read as the real one (index fitted per sample, no companions in the '
        'reference). No reading here: mode sky compares its differences with the lines MOCK DIFF')
    share = shares_from_records(log)
    parts = {}
    rs = np.random.default_rng(9400)
    for nm in NAMES:
        S = D[nm]
        parts[nm] = {(k, s): tuple(PartRef(S, s, loc) for loc in sp[s]) for k, sp in property_splits(S).items() for s in range(4)}
    F, H = {}, {}
    for tag, sh in (('none', {nm: [0.0]*4 for nm in NAMES}), ('companions', share)):
        t = time.time()
        f = {k: [] for k in NAMES + ('pooled',)}
        for i in range(n2):
            for nm in NAMES:
                S = D[nm]
                S.set_sky(*sky_by_bin(sim, S, 9300, i, COMMON, sh[nm]))
                f[nm].append(S.ia)
                if tag == 'none':
                    cell = cells18(S)
                    for (k, s), pr in parts[nm].items():
                        H.setdefault((nm, k, s), []).append([p.fit(cell)[0] for p in pr])
                    for s in range(4):
                        A, c = S.ph.A(s, 0), cell[S.pos[s]]
                        perm = rs.permutation(len(c))
                        tot, ctot = S.T.ang[0, :NG, s], S.counts[s]
                        for x in LADDER:
                            loc = perm[:max(1, int(round(x*len(c))))]
                            a1, c1 = A[loc].sum(0, dtype=np.float64), np.bincount(c[loc], minlength=18).astype(float)
                            H.setdefault((nm, f'rnd{x:.2f}', s), []).append(
                                [int(np.argmax(WXR.lnl_cells(cc[None], aa))) for aa, cc in ((a1, c1), (np.maximum(tot - a1, 0), ctot - c1))])
            f['pooled'].append(pooled_fit([D[nm] for nm in NAMES])[0])
        F[tag] = f = {k: np.array(v) for k, v in f.items()}
        d = f['p1'] - f['wb5']                            # grid steps of 0.1
        log(f'  truth with companions: {"none" if tag == "none" else "the shares above"} ({n2} skies, {time.time() - t:.0f} s)')
        for k in f:
            log(f'    {k:>6s} fitted index: mean ' + ', '.join(f'{x:.3f}' for x in f[k].mean(0)/10) + '; scatter '
                + ', '.join(f'{x:.3f}' for x in f[k].std(0, ddof=1)/10))
        log('    difference p1 minus wb5: mean ' + ', '.join(f'{x:+.3f}' for x in d.mean(0)/10) + '; scatter ' + ', '.join(f'{x:.3f}' for x in d.std(0, ddof=1)/10))
        for b in WIDE:
            log(f'MOCK DIFF {tag} {BINS[b]}: ' + ' '.join(f'{x/10:.1f}' for x in d[:, b]))
    log('  THE PULL: mean fitted index with companions in the truth minus without (same seeds), per bin; "difference" = pull of p1 minus pull of wb5')
    dp = {k: (F['companions'][k] - F['none'][k])/10 for k in F['none']}
    dp['difference'] = dp['p1'] - dp['wb5']
    for k, p in dp.items():
        log(f'  PULL {k}: ' + ', '.join(f'{x:+.4f}' for x in p.mean(0)) + '; s.e. ' + ', '.join(f'{x:.4f}' for x in p.std(0, ddof=1)/np.sqrt(n2)))
    log('')
    log(f'I4: scatter of the index of each part and of the difference part 1 minus part 2 on the {n2} skies without companions. Splits (a) to (c) are the '
        'real pairs\' own; for (d) RANDOM subsets of the given share, new for each sky, since the simulated releases carry no changed pairs')
    for (nm, k, s), v in H.items():
        v = np.array(v)/10
        nt = len(D[nm].pos[s])
        n1 = parts[nm][k, s][0].n if (k, s) in parts[nm] else max(1, int(round(float(k[3:])*nt)))
        o = dict(sample=nm, split=k, bin=s, n1=n1, n2=nt - n1)
        for a, x in (('1', v[:, 0]), ('2', v[:, 1]), ('_diff', v[:, 0] - v[:, 1])):
            o['mean' + a], o['sd' + a] = round(float(x.mean()), 4), round(float(x.std(ddof=1)), 4)
        log('I4 MOCK ' + json.dumps(o))
    log('')
    log('GATES SUMMARY: ' + '; '.join(f'{g} {"PASS" if res[g] else "FAILED"}' for g in 'bcdef')
        + ' (gate (a) is made in mode sky, before any new number; e and f count bin by bin, lines I5 GATE)')


class Record:
    """what mode sky takes from the gates record of this version of the program"""
    def __init__(self, log):
        self.st, self.mock, self.pull, self.i4, self.i5 = {}, {}, {}, {}, {}
        if not os.path.exists(OUT['gates']):
            raise Stop('gates record data/dr4_wx_idx_gates.txt absent; run mode gates first')
        L = open(OUT['gates'], encoding='ascii').read().splitlines()
        sha = [x.split()[-1] for x in L if x.startswith('program calcs/dr4_wx_idx.py SHA-256')]
        summ = [x for x in L if x.startswith('GATES SUMMARY')]
        if sha[:1] != [WXR.sha256(os.path.abspath(__file__))] or not summ:
            raise Stop('the gates record is incomplete or was made by another version of the program; run mode gates again')
        self.st = {g: v == 'PASS' for g, v in re.findall(r'\b([b-f]) (PASS|FAILED)', summ[-1])}
        for x in L:
            if x.startswith('MOCK DIFF '):
                head, v = x[10:].split(': ')
                tag, b = head.split(' ', 1)
                self.mock[tag, BINS.index(b)] = np.round(10*np.array(v.split(), float)).astype(int)
            elif x.startswith('  PULL '):
                k, v = x[7:].split(': ')
                self.pull[k] = [float(y) for y in v.split(';')[0].split(', ')]
            elif x.startswith('I4 MOCK '):
                o = json.loads(x[8:])
                self.i4[o['sample'], o['split'], o['bin']] = o
            elif x.startswith('I5 GATE '):
                b, v = x[8:].split(': ')
                self.i5[BINS.index(b)] = v == 'e PASS, f PASS'
        log(f'gates record data/dr4_wx_idx_gates.txt (this version of the program), {len(self.mock["none", 1])} mock skies: {summ[-1]}')

    def random_part(self, nm, s, share, key):
        """scatter for a random subset of the given share, interpolated in ln share (held at the ends)"""
        y = [self.i4[nm, f'rnd{x:.2f}', s][key] for x in LADDER]
        return float(np.interp(np.log(max(share, 1e-6)), np.log(LADDER), y))


# ------------------------------------------------------------------ sky
def sky(args, log, simulated):
    t0 = time.time()
    tag = 'SIMULATED SKY, NOT DATA' if simulated else 'REAL SKY'
    R = Record(log)
    D = M.load_samples(not simulated, log)
    p1 = P1(not simulated, log)
    main = p1.rows['main']
    if simulated:
        sim = M.Simulator(D)
        coff = M.common_offset(D)
        sim.Q['p1']['has_rv4'] = D['p1'].Pm['has_rv4'].astype(bool)
        with rv4_mode():
            sim.sky('p1', [4242], alpha=M.ALPHA_P1, comp=0.10)
        m4 = (D['p1'].ln + coff['p1'], D['p1'].gam)
        for nm in NAMES:
            sim.sky(nm, [4242], alpha=M.ALPHA_TRUE if nm == 'wb5' else M.ALPHA_P1, comp=0.10)
            D[nm].sky = (D[nm].ln + coff[nm], D[nm].gam)
        Q = dict(WXR.prep(p1.P['cat'], p1.k, p1.kE), has_rv4=p1.h4)
        full = dict(zip(('cat', 'rv4'), sim_two(Q, sim, dict(WXR.STD_TRUTH, alpha=np.array(M.ALPHA_P1), comp=0.10), [4243])))
        for v, x in (('cat', D['p1'].sky), ('rv4', m4)):
            for k in (0, 1):
                full[v][k][main] = x[k]
        log('SIMULATED: the sky of data/dr4_wx_match_skytest.txt (seed 4242) for the two clean samples, read twice for the paper\'s pairs; '
            'the paper\'s other pairs from seed 4243 without offset; motions of the two releases for split (d) simulated, 5 per cent changed')
    else:
        full = {v: (np.log(np.asarray(P['vt'], float)), np.asarray(P['gam'], float)) for v, P in p1.P.items()}
        for v in full:
            if not all(np.all(np.isfinite(x)) for x in full[v]):
                raise Stop(f'non-finite velocities in variant {v}')
    for nm in NAMES:
        D[nm].set_sky(*D[nm].sky)
    for n, S in p1.S['cat'].items():
        S.set_sky(*(x[p1.rows[n]] for x in full['cat']))
    Dc = M.Design(D, variants=False)
    com_c = Dc.ia_common()
    log(f'set up in {time.time() - t0:.0f} s')
    # ---- (a)
    log('')
    log(f'(a) IDENTITY [{tag}], catalogue\'s radial velocities; numbers to 4 decimals, index to 1; the run stops here if a line fails')
    rec = SYN_REC if simulated else REAL_REC
    got = {'wb5': (D['wb5'].est['s']['gamma_c'][1:], D['wb5'].ia), 'p1': (D['p1'].est['s']['gamma_c'][1:], D['p1'].ia),
           'p1 q123': (p1.S['cat']['q123'].est['s']['gamma_c'][1:], p1.S['cat']['q123'].ia),
           'p1 all': (p1.S['cat']['all'].est['s']['gamma_c'][1:], p1.S['cat']['all'].ia),
           'both': (numbers_at(Dc.PO, com_c), com_c['p1'])}
    good = True
    for k, (x, ia, src) in rec.items():
        ok = fours(got[k][0]) == fours(x) and jtxt(got[k][1]) == ', '.join(f'{a:.1f}' for a in ia)
        good &= ok
        log(f'  {k:>7s}: {fours(got[k][0])}; index {jtxt(got[k][1])}; recorded {fours(x)}; {", ".join(map(str, ia))} ({src})  {"PASS" if ok else "FAIL"}')
    S1, S2 = D['p1'], p1.S['cat']['main']
    ok = np.array_equal(S1.est['s']['gamma_c'], S2.est['s']['gamma_c']) and np.array_equal(S1.rows, S2.rows)
    good &= ok
    log(f'  the clean sample built twice (dr4_wx_match.load_samples and this program): {"equal, PASS" if ok else "FAIL"}')
    if not good:
        raise Stop('the identity failed; no new number was computed')
    nb = args.nboot
    # ---- I1
    log('')
    log(f'I1 [{tag}]: THE PAPER\'S PAIRS WITH DR4 RADIAL VELOCITIES; {nb} resamples, the same for both variants; [5th, 95th]; index held in the '
        'resamples unless "refit" is written; change = rv4 minus catalogue; bins ' + ' | '.join(BINS))
    for n, S in p1.S['rv4'].items():
        S.set_sky(*(x[p1.rows[n]] for x in full['rv4']))
    for n in ('main', 'q123', 'all'):
        c, r = p1.S['cat'][n], p1.S['rv4'][n]
        lab = {'main': 'clean sample', 'q123': 'quality quartiles 1 to 3', 'all': 'all pairs'}[n]
        log(f'  {lab}: {c.n} pairs, bins {"/".join(str(len(p)) for p in c.pos)}')
        for v, S in (('catalogue', c), ('DR4 RV', r)):
            for q, E in (('no companions', S.est['E_c']), ('matched share', S.est['E_m'])):
                log(f'    index, {v:>9s}, {q}: {etxt(E)}')
        rng = np.random.default_rng(909)
        C = np.stack([np.bincount(rng.integers(0, c.n, c.n), minlength=c.n) for _ in range(nb)]).astype(np.uint8)
        Jc, Jr = (np.argmax(refit_lnl(S, C), 2) for S in (c, r))
        log('    index, refit in every resample: catalogue ' + ', '.join(pct(Jc[:, s]/10, d=1) for s in range(4)) + '; DR4 RV '
            + ', '.join(pct(Jr[:, s]/10, d=1) for s in range(4)) + '; change ' + ', '.join(
                f'{(r.ia[s] - c.ia[s])/10:+.1f} {pct((Jr[:, s] - Jc[:, s])/10, d=1, sign="+")}' for s in range(4)))
        ei = WXR.estimate(r.T, r.ln, r.gam, r.sb, r.gb, r.groups, ia_c=c.ia, ia_m=c.ia_m)
        bt = {}
        for key, S, e in (('cat', c, c.est), ('own', r, r.est), ('imp', r, ei)):
            bt[key] = (e['s'], WXR.bootstrap(S.ref, S.rows, e, S.ln, S.sb, S.gb, nboot=nb, seed=909, ph=S.ph)['s'])
        for q, g, dr in (('no companions', 'gamma_c', 'draws_c'), ('matched share', 'gamma_m', 'draws_m')):
            for key, txt in (('cat', 'catalogue'), ('own', 'DR4 RV, own index'), ('imp', 'DR4 RV, catalogue\'s index')):
                e, B = bt[key]
                cells = [f'{e[g][b]:.4f} {pct(B[dr][:, b])}' + ('' if key == 'cat' else
                         f' change {e[g][b] - bt["cat"][0][g][b]:+.4f} {pct(B[dr][:, b] - bt["cat"][1][dr][:, b], sign="+")}') for b in WIDE]
                log(f'    number, {q}, {txt:>26s}: ' + ' | '.join(cells))
        log(f'    companion share matched per bin: catalogue {np.round(c.est["s"]["f"], 2).tolist()}; DR4 RV {np.round(r.est["s"]["f"], 2).tolist()}')
    if not R.st.get('c'):
        log('  GATE (c) FAILED: the paired change above is not read')
    S4 = p1.S['rv4']['main']
    Ss = [D['wb5'], S4]
    Dr = M.Design({'wb5': D['wb5'], 'p1': S4}, variants=False)
    com = Dr.ia_common()
    bs = M.Counts(nb)
    log(f'  both samples as one, matched in the common cells, index held in the resamples: common index {jtxt(com_c["p1"])} (catalogue), {jtxt(com["p1"])} (DR4 RV)')
    for b in WIDE:
        c, r = Dc.PO[b], Dr.PO[b]
        c.set_boot(bs)
        r.set_boot(bs)
        for txt, a0, a1 in (('one common index', com_c, com), ('own index per sample', Dc.ia(), Dr.ia()), ('catalogue\'s common index in both', com_c, com_c)):
            x, y, xb, yb = np.exp(c.ln(a0)), np.exp(r.ln(a1)), np.exp(c.lnb(a0)), np.exp(r.lnb(a1))
            log(f'    {BINS[b]:>9s}, {txt:>33s}: catalogue {x:.4f} {pct(xb)}; DR4 RV {y:.4f} {pct(yb)}; change {y - x:+.4f} {pct(yb - xb, sign="+")}')
        c.wb, c.bs, c.cache = None, None, {}              # memory
    log(f'  (I1 done at {time.time() - t0:.0f} s)')
    # ---- I2
    log('')
    log(f'I2 [{tag}]: THE DIFFERENCE OF THE FITTED INDICES against {len(R.mock["none", 1])} Newtonian skies with one common index {COMMON}')
    diff = np.array(S4.ia) - np.array(D['wb5'].ia)
    log(f'  index: p1 (DR4 RV) {jtxt(S4.ia)}; wb5 {jtxt(D["wb5"].ia)}; difference ' + ', '.join(f'{x/10:+.1f}' for x in diff))
    keep = None
    for tg, txt in (('none', 'no companions in the truth'), ('companions', 'companions at the matched share in the truth, read without')):
        mk = np.stack([R.mock[tg, b] for b in WIDE], 1)
        sd = mk.std(0, ddof=1)
        n = len(mk)
        T, Tm = np.max(np.abs(diff[1:])/sd), np.max(np.abs(mk)/sd, 1)
        i1, i2 = np.mean(np.abs(mk[:, 0]) >= abs(diff[1])), np.mean(Tm >= T - 1e-9)
        log(f'  {txt}: scatter of the difference in the wide bins {", ".join(f"{x/10:.3f}" for x in sd)}; difference over scatter '
            + ', '.join(f'{x:+.2f}' for x in diff[1:]/sd))
        log(f'    share (i), 2-6 kAU, |difference| >= the sky\'s, either direction: {i1:.4f} ({int(round(i1*n))} of {n}, s.e. {np.sqrt(i1*(1 - i1)/n):.4f}); '
            f'share (ii), largest of the three wide bins >= the sky\'s {T:.2f}: {i2:.4f} ({int(round(i2*n))} of {n}, s.e. {np.sqrt(i2*(1 - i2)/n):.4f})')
        keep = i2 if tg == 'none' else keep
    for k in ('wb5', 'p1', 'difference', 'pooled'):
        log(f'  pull of unseen companions on the index, {k}: ' + ', '.join(f'{x:+.4f}' for x in R.pull[k]))
    if not R.st.get('b'):
        log('  READING I2: NOT MADE (gate (b) failed)')
    elif keep >= 0.05:
        log(f'  READING I2 (share (ii) {keep:.4f}, 0.05 or more): "a difference of this size between two samples with the same orbits is not unusual; this record '
            'holds no evidence that the two samples\' orbits differ". That is not a statement that they are the same.')
    else:
        log(f'  READING I2 (share (ii) {keep:.4f}, below 0.05): "the two samples\' angles differ beyond chance at that level"')
    # ---- I3
    log('')
    log(f'I3 [{tag}]: HOW FAR THE READ LEANS ON THE INDEX; a description; the paper\'s pairs with DR4 radial velocities; no companions in the reference')
    objs = (('WB5 clean pairs', Dr.U['wb5'], {'wb5': D['wb5'].ia}), ('paper\'s clean pairs', Dr.U['p1'], {'p1': S4.ia}), ('both as one, matched', Dr.PO, com))
    for lab, _, ia in objs:
        log(f'  index at the fit, {lab}: {jtxt(next(iter(ia.values())))}')
    head = ' | '.join(f'{lab:>22s}' for lab, _, _ in objs)
    TB = {k: np.full((NG, 3, 3), np.nan) for k in 'wc'}
    for o, (_, con, ia) in enumerate(objs):
        for j in range(NG):
            TB['c'][j, o] = numbers_at(con, imposed(ia, 0, j))
            for b in WIDE:
                TB['w'][j, o, b - 1] = np.exp(con[b].ln(imposed(ia, b, j)))

    def row(x):
        return ' | '.join(' '.join(f'{v:6.4f}' if np.isfinite(v) else '   -  ' for v in y) + '  ' for y in x)
    log('  TABLE 1, each wide bin\'s index imposed, close bin at its fit; columns per object: ' + ', '.join(BINS[1:]))
    log(f'    index  {head}')
    for j in range(NG):
        log(f'     {j/10:.1f}   {row(TB["w"][j])}')
    log('  TABLE 2, the close bin\'s index imposed, the wide bins at their fits')
    log(f'    index  {head}')
    for j in range(NG):
        log(f'     {j/10:.1f}   {row(TB["c"][j])}')
    log('  TABLE 3, all four bins moved from their fits by one common shift (- : the shift leaves the grid)')
    log(f'    shift  {head}')
    for h in range(-15, 16):
        x = np.full((3, 3), np.nan)
        for o, (_, con, ia) in enumerate(objs):
            f = next(iter(ia.values()))
            for b in WIDE:
                if 0 <= f[0] + h < NG and 0 <= f[b] + h < NG:
                    x[o, b - 1] = np.exp(con[b].ln(imposed(imposed(ia, 0, f[0] + h), b, f[b] + h)))
        log(f'    {h/10:+.1f}   {row(x)}')
    log('  derivative with respect to the close bin\'s index at its fit (central difference over +-0.2, per unit of index):')
    for o, (lab, _, ia) in enumerate(objs):
        j0 = next(iter(ia.values()))[0]
        a, z = max(j0 - 2, 0), min(j0 + 2, NG - 1)
        log(f'    {lab:>22s}: ' + ', '.join(f'{x:+.4f}' for x in (TB['c'][z, o] - TB['c'][a, o])/((z - a)/10)))
    fit0, chi0, iv0 = pooled_fit(Ss)
    assert fit0 == com['p1']
    fitc, chic, ivc, fc = pooled_fit_comp(Ss)
    var = [('no companions, noise x1', fit0, chi0, iv0), ('matched companion share', fitc, chic, ivc)]
    single = [[S.est['E_c'] for S in Ss], [S.est['E_m'] for S in Ss]]
    Bref = WXR.bank(1_000_000, 101)
    for fac in (1.25, 0.8):
        Ts = [WXR.Tables(WXR.Ref(S.Pm, Bref, K=200, seed=303, k=fac*S.km, kE=S.kEm), np.arange(S.n), SPECS) for S in Ss]
        var.append((f'noise factor x{fac}', *pooled_fit(Ss, Ts)))
        single.append([WXR.fit_alpha(S.counts, T) for S, T in zip(Ss, Ts)])
    log(f'  the fitted index per bin ({" | ".join(BINS)}), half-unit likelihood interval, chi-square (6 cells per sample; pooled: the two summed)')
    for (lab, ia, chi, iv), Es in zip(var, single):
        log(f'    pooled, {lab:>24s}: ' + ' | '.join(f'{j/10:.1f} ({a/10:.1f}-{z/10:.1f}) chi2 {x:.1f}' for j, (a, z), x in zip(ia, iv, chi)))
        for nm, E in zip(NAMES, Es):
            log(f'    {nm:>6s}, {lab:>24s}: {etxt(E)}')
    log(f'    companion shares of the pooled fit: wb5 {np.round(fc[0], 2).tolist()}, p1 {np.round(fc[1], 2).tolist()}')
    L = [refit_lnl(S, bs.of(S)) for S in Ss]
    Jp = np.argmax(L[0] + L[1], 2)
    log(f'  index refitted in each of {nb} resamples, [5th, 95th]: ' + '; '.join(
        f'{lab} ' + ', '.join(pct(J[:, s]/10, d=1) for s in range(4)) for lab, J in (('wb5', np.argmax(L[0], 2)), ('p1', np.argmax(L[1], 2)), ('pooled', Jp))))
    log(f'  pull of unseen companions on the pooled index (gates record): {", ".join(f"{x:+.4f}" for x in R.pull["pooled"])}')
    adm = []
    for s in range(4):
        q5, q95 = np.percentile(Jp[:, s], [5, 95])/10
        f = [v[1][s]/10 for v in var]
        lo, hi = min(q5, *f), max(q95, *f)
        adm.append((lo, min(hi + max(-R.pull['pooled'][s], 0.0), 3.0), hi))
    log('  ADMITTED RANGE of the pooled index: ' + '; '.join(f'{BINS[s]} {a:.3f} to {z:.3f} (upper end before the pull {y:.1f})' for s, (a, z, y) in enumerate(adm)))
    if not (R.st.get('b') and R.st.get('d')):
        log('  GATE (b) OR (d) FAILED: the lines below are arithmetic, not read')
    grid = np.arange(NG)/10
    fitted = {b: (np.exp(Dr.PO[b].ln(com)), np.exp(Dr.PO[b].lnb(com))) for b in WIDE}
    log('  THE POOLED NUMBERS, to be quoted with these ranges beside them:')
    for b in WIDE:
        e = np.interp(adm[b][:2], grid, TB['w'][:, 2, b - 1])
        z = np.interp(adm[0][:2], grid, TB['c'][:, 2, b - 1])
        log(f'    {BINS[b]:>9s}: {fitted[b][0]:.4f} {pct(fitted[b][1])} (index held); at the two ends of its index {e[0]:.4f}, {e[1]:.4f}; with the '
            f'close bin\'s index at its two ends {z[0]:.4f}, {z[1]:.4f}; resamples with both indices refitted {pct(number_refit(Dr.PO[b], b, Jp))}')
    log(f'  (I3 done at {time.time() - t0:.0f} s)')
    # ---- I5
    log('')
    log(f'I5 [{tag}]: THE READ WITHOUT A FITTED INDEX; the reference takes the sky\'s shares of the folded angle, cell by cell, weights recomputed in each of '
        f'{nb} resamples; [5th, 95th]; bins ' + ' | '.join(BINS[1:]))
    res5 = {}
    for lab, con, ia in objs:
        for b in WIDE:
            con[b].set_boot(bs)
    for j in STARTS:
        cache = {}
        for lab, con, ia in objs:
            for b in WIDE:
                if R.i5.get(b):
                    f5 = I5(con[b])
                    bt5 = f5.lnb(j, (6, 18), cache)
                    for nc in (6, 18):
                        res5[lab, nc, j, b] = np.exp(f5.ln(j, nc)), np.exp(bt5[nc])
    for lab, con, ia in objs:
        log(f'  {lab}')
        log(f'    {"with the fitted index":>26s}: ' + ' | '.join(f'{np.exp(con[b].ln(ia)):.4f} {pct(np.exp(con[b].lnb(ia)))}' for b in WIDE))
        for nc in (6, 18):
            for j in STARTS:
                log(f'    {f"I5, {nc} cells, start {j/10:.1f}":>26s}: ' + ' | '.join(
                    f'{res5[lab, nc, j, b][0]:.4f} {pct(res5[lab, nc, j, b][1])}' if R.i5.get(b) else 'not read: gate failed' for b in WIDE))
    log('  both as one, I5 (six cells, start 1.6) minus the number with the fitted index:')
    for b in WIDE:
        if not R.i5.get(b):
            log(f'    {BINS[b]:>9s}: not read: gate failed')
            continue
        x, xb = res5[objs[2][0], 6, 16, b]
        d = x - fitted[b][0]
        log(f'    {BINS[b]:>9s}: {d:+.4f} {pct(xb - fitted[b][1], sign="+")}' + (
            '; more than 0.02: the bin depends on the form assumed for the eccentricities' if abs(d) > 0.02 else '; not more than 0.02'))
    log(f'  (I5 done at {time.time() - t0:.0f} s)')
    # ---- I4
    log('')
    log(f'I4 [{tag}]: WHAT GOES WITH THE INDEX; each part fitted against the reference of its own pairs; scatter = of the same part on the mock skies; '
        'the paper\'s pairs with DR4 radial velocities')
    res, tab = {}, {}
    for S in Ss:
        nm = S.name
        sp = property_splits(S)
        e, fo, pd = changed(fake_motions(S.Pm, S.kEm, 0.05) if simulated else S.Pm, S.kEm)
        log(f'  split (d), {nm}: changed {int(e.sum())} (enlarged errors), {int(fo.sum())} (formal) of {int(pd.sum())} pairs with a positive definite C_E - C_D; '
            f'{int((~pd).sum())} without are in neither part')
        if nm == 'wb5' and not simulated:
            ids = WXR.read_exclude(E3.EXCL)
            ok = np.array_equal(np.isin(S.Pm['pair'], np.asarray(ids)), fo)
            log(f'    formal flags == data/dr4_wx_dflag_pairs.txt on the main sample: {"PASS" if ok else "FAIL"}')
        for k, m in (('d', e), ('d_formal', fo)):
            sp[k] = [(np.nonzero(m[p])[0], np.nonzero((~m & pd)[p])[0]) for p in S.pos]
        cell = cells18(S)
        for k in sp:
            for s in range(4):
                a, b = (PartRef(S, s, loc) for loc in sp[k][s])
                (ja, ca), (jb, cb) = a.fit(cell), b.fit(cell)
                tab[nm, k, s] = [PartRef(S, s, loc, 't').fit(cell) for loc in sp[k][s]]
                if k in 'abc':
                    o = R.i4[nm, k, s]
                    if (o['n1'], o['n2']) != (a.n, b.n):
                        raise Stop('the parts of I4 differ from the gates record')
                    sc = o['sd1'], o['sd2'], o['sd_diff'], o['mean_diff']
                else:
                    sc = tuple(R.random_part(nm, s, a.n/max(a.n + b.n, 1), x) for x in ('sd1', 'sd2', 'sd_diff', 'mean_diff'))
                res[nm, k, s] = (a.n, ja, ca, b.n, jb, cb) + sc
    for k, txt in SPLITS:
        log(f'  ({k}) {txt}' + ('' if k in 'abc' else '; mock scatter: random subset of the same size, interpolated'))
        for nm in NAMES:
            for s in range(4):
                n1, ja, ca, m2, jb, cb, s1, s2, sdiff, md = res[nm, k, s]
                if min(n1, m2) == 0:
                    log(f'    {nm:>4s} {BINS[s]:>9s}: a part is empty')
                    continue
                small = '; FEWER THAN 20 PAIRS in a part' if min(n1, m2) < 20 else ''
                small += '; share below the ladder, scatter held at its end' if k[0] == 'd' and n1/(n1 + m2) < LADDER[0] else ''
                log(f'    {nm:>4s} {BINS[s]:>9s}: {ja/10:.1f} +- {s1:.2f} (n {n1}, chi2 {ca:.1f}) | {jb/10:.1f} +- {s2:.2f} (n {m2}, chi2 {cb:.1f}) | difference '
                    f'{(ja - jb)/10:+.1f}, scatter {sdiff:.3f} (mock mean {md:+.3f}), ratio {(ja - jb)/10/sdiff:+.2f}{small}')
    log('  READING I4 (2-6 kAU; a lead only if the parts differ by more than twice the scatter of their difference in BOTH samples with the same sign):')
    if not R.st.get('b'):
        log('    NOT MADE (gate (b) failed)')
    else:
        for k, txt in SPLITS[:4]:
            x = [((res[nm, k, 1][1] - res[nm, k, 1][4])/10, res[nm, k, 1][8]) if min(res[nm, k, 1][0], res[nm, k, 1][3]) else (0.0, 1.0) for nm in NAMES]
            ov = [abs(d) > 2*s for d, s in x]
            lead = all(ov) and x[0][0]*x[1][0] > 0
            log(f'    ({k}) {txt}: ' + ', '.join(f'{nm} {d:+.1f} over {s:.3f} ({"beyond" if o else "within"} twice)' for nm, (d, s), o in zip(NAMES, x, ov))
                + f' => {"A LEAD (a thing to check, not a result)" if lead else "not a lead"}')
        log('    (the version of (d) with formal errors is shown above and is not read)')
    log('  FIFTH LINE, the tables form (share of orbits at e 0.95 to 0.995) beside the power law; share or index (half-unit interval), chi-square (6 cells per '
        'sample); a description; bins ' + ' | '.join(BINS))
    for S in Ss:
        log(f'    {S.name:>6s}, tables form: {etxt(S.est["E_c"], "share", 2)}')
        log(f'    {S.name:>6s}, power law  : {etxt(S.est["E_c"])}')
    ja, ca, va = pooled_fit(Ss, form='t')
    log('    pooled, tables form: ' + ' | '.join(f'{WXR.SHARES[j]:.2f} ({WXR.SHARES[a]:.2f}-{WXR.SHARES[z]:.2f}) chi2 {x:.1f}' for j, (a, z), x in zip(ja, va, ca)))
    log('    pooled, power law  : ' + ' | '.join(f'{j/10:.1f} ({a/10:.1f}-{z/10:.1f}) chi2 {x:.1f}' for j, (a, z), x in zip(fit0, iv0, chi0)))
    log('    parts of I4: share, chi-square (index, chi-square) of part 1 / part 2')
    for k, _ in SPLITS:
        for nm in NAMES:
            cs = []
            for s in range(4):
                r, u = res[nm, k, s], tab[nm, k, s]
                cs.append(' / '.join('empty' if j < 0 else f'{WXR.SHARES[j]:.2f}, {x:.1f} ({i/10:.1f}, {y:.1f})' for (j, x), i, y in zip(u, (r[1], r[4]), (r[2], r[5]))))
            log(f'    ({k}) {nm:>4s}: ' + ' | '.join(cs))
    log(f'{tag}: done in {time.time() - t0:.0f} s')


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['selftest', 'gates', 'sky'])
    ap.add_argument('--synthetic', action='store_true', help='with sky: simulated velocities, no measured one')
    ap.add_argument('--nsky', type=int, default=200)
    ap.add_argument('--nsky2', type=int, default=400, help='mock skies of I2 and I4')
    ap.add_argument('--nboot', type=int, default=2000)
    ap.add_argument('--out', default=None, help='not accepted by the real sky')
    args = ap.parse_args()
    name = 'skytest' if args.mode == 'sky' and args.synthetic else args.mode
    if name == 'sky' and (args.out or os.path.exists(OUT['sky'])):
        raise SystemExit('STOP: data/dr4_wx_idx_sky.txt exists (the read is made once), or --out was given')
    out = args.out or OUT[name]
    lines, t = [], time.time()

    def log(s):
        print(s, flush=True)
        lines.append(s)
    log(f'dr4_wx_idx.py mode {args.mode}{" --synthetic" if args.synthetic else ""}; started {WXR.utcnow()} (UTC, from the clock)')
    log(f'program calcs/dr4_wx_idx.py SHA-256 {WXR.sha256(os.path.abspath(__file__))}')
    for f in ('dr4_wx_read.py', 'dr4_wx_common.py', 'dr4_wx_e3.py', 'dr4_wx_match.py', 'dr4_wx_p1pairs.py', 'dr4_wx_noise.py'):
        log(f'imported calcs/{f} SHA-256 {WXR.sha256(os.path.join(HERE, f))}'
            + (' (asserted)' if f in ('dr4_wx_read.py', 'dr4_wx_common.py') else ''))
    done = False
    try:
        if args.mode == 'selftest':
            selftest(args, log)
        elif args.mode == 'gates':
            gates(args, log)
        else:
            sky(args, log, args.synthetic)
        done = True
    except Stop as e:
        log(f'STOP: {e}')
        raise SystemExit(1)
    finally:
        log(f'finished {WXR.utcnow()}; total run time {time.time() - t:.1f} s' + ('' if done else '; THE RUN DID NOT COMPLETE'))
        if not done:
            out = out.replace('.txt', '_stopped.txt')
        with open(out, 'w', encoding='ascii', newline='\n') as f:
            f.write('\n'.join(lines) + '\n')
        print(f'written {os.path.basename(out)}')


if __name__ == '__main__':
    main()
