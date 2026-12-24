"""WX looks, step U: the clean cut of the paper's pairs weakened to the sensitivity that the test's sample has
(DR4-OPEN-READ.md, dated addition of 2026-12-24, 10:54 UTC). Descriptive; no test, no letter, no archive query.

IMPORTS calcs/dr4_wx_close.py (step C), calcs/dr4_wx_weigh.py (step W) and through them the earlier programs as libraries,
unchanged. Runs on the processor: those programs import cupy, and this one hands them numpy under that name (see `on_cpu`),
so no GPU is touched.

Modes (repository root):
  py -X utf8 calcs/dr4_wx_weak.py gates   the record's numbers on the clean pairs, the counts, the mock identity
  py -X utf8 calcs/dr4_wx_weak.py sky     THE LOOK (once, after publication; runs the gates again first)
In `gates` the velocities of every pair of the paper's sample outside the clean set are replaced by nan right after loading,
before any sum is formed. In `sky` the gates run on the same blanked arrays.
`sky` writes to data/dr4_wx_weak_sky.txt.part and renames at the end; either file blocks a further run.

Definitions beyond the plan.
 Pool: the paper's pairs above 4 arcsec. A set is a mask over the pool; per-pair sums exist once and every set reads them.
 Resamples: 2,000 draws of N pairs out of the N pairs of the weakened set (all bins and classes at once, as in step M), one
 seed; (i) is read from the same draws as the subset. Each set printed beside is resampled by itself, same seed, with (i)
 as its subset. The gates' identity uses the record's own resamples of the clean pairs.
 sigma_B(G): dr4_wx_close.Median, 40 parts in G, all stars of the 14,070 pairs and of the kept pairs of the test's sample
 (the pairs with DR4 columns on disk; its non-clean ones included).
 S_like: per bin of separation (0.2, 2, 6, 20, 50 kAU), bins of 0.5 mag of M_G from 2.5, at least 50 stars each; median
 M_G and median ln S of each; straight lines between, constant beyond the ends. Test's kept pairs above 4 arcsec.
 Refitted form of the eccentricities: the fit of steps F to C on the pairs of the set; held fixed in the resamples; (i) keeps
 its own.
 Reading words: "falls" = the range of dG wholly below 0; "rises" = the range of dL wholly above 0.
 Mock identity (e): each returned pair of class A gets the sums and the photometric numbers of a clean pair of class A of
 its bin, drawn with replacement, one draw with a fixed seed. Such a draw misses 0 now and then by chance alone (ranges are
 5th to 95th percentiles); how often is printed from 200 further draws.
"""
import argparse
import os
import sys
import textwrap
import time
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)


def on_cpu():
    """a module named cupy that is numpy; must be in place before the first import of a dr4_wx program"""
    if 'cupy' in sys.modules:
        raise SystemExit('STOP: cupy is already imported')
    m = types.ModuleType('cupy', 'numpy under the name of cupy')
    m.asnumpy = np.asarray
    m.__getattr__ = lambda name: getattr(np, name)
    sys.modules['cupy'] = m
    return m


CPU = on_cpu()

import dr4_wx_close as CL     # noqa: E402
import dr4_wx_e3 as E3        # noqa: E402
from dr4_wx_close import WG, P, JN, FM, X, M, WXR  # noqa: E402

DATA, BINS, FAST, Stop = CL.DATA, CL.BINS, CL.FAST, CL.Stop
OUT = {k: os.path.join(DATA, f'dr4_wx_weak_{k}.txt') for k in ('gates', 'sky')}
PART = OUT['sky'] + '.part'
COLS = os.path.join(DATA, 'dr4_wx_weak_cols.npz')
B3 = (0, 1, 2)
NB, SEED, SEED_MOCK = 2000, 20261224, 20261225
STXT = {'A': 'class A', 'all': 'all pairs'}
VELS = tuple(WXR.VEL_KEYS) + tuple(E3.P1_VEL_KEYS)
CUT_P1, CUT_WB5 = 1.053954, 1.071583
NAME = {'i': '(i) the clean cut', 'ii': '(ii) the weakened cut', 'iiia': '(iii-a) no RUWE cut, companion solutions left out',
        'iii': '(iii) no RUWE cut, companion solutions let in', 'ii-sep': '(ii) with S_like not by bin of separation',
        'ii-thr': '(ii) with the threshold of the test\'s sample, 1.071583', 'ii-flag': '(ii) with companion solutions let in if RUWE\' passes'}
# the plan's numbers and the record's
PLAN = {'clean': ((3550, 1672, 779), (2569, 1196, 583)), 'ii': ((2309, 541, 258), (1320, 328, 145)), 'iii': ((3752, 1012, 444), (2068, 581, 244))}
PLAN_RUWE = {('wb5', 0): '0.221', ('p1', 0): '0.113', ('wb5', 1): '0.161', ('p1', 1): '0.085'}
PLAN_VAR = ('0.00003', '0.00014', '0.00049')
REC_LEVEL, REC_FAST = ('1.0473', '1.1816', '1.0462'), ((1, 2569), (10, 1196), (5, 583))
REC_GAMMA, REC_BAL = '1.0622', '1.0628 [1.0300, 1.0960]'
S_SUP = '"the weakened cut returns faster close pairs and lowers the ratio; the reading by unseen companions is supported for this range"'
S_AG = '"the weakened cut does not lower the ratio by what the reading needs"'
S_AG2 = '"companions are returned, but they do not lower the ratio"'
S_UN1 = '"the ratio falls and the close level rises, by too little to explain the difference"'
S_UN2 = '"the ratio falls without a rise of the close level, which is what chance gives"'


# ------------------------------------------------------------------ colours, the cut
def two(Q, k):
    return np.stack([np.asarray(Q[k.format(i)], float) for i in '12'], 1)


def colours(Q, log):
    """BP-RP of both stars of the 14,070 pairs; the local EDR3 catalogue is read once and kept in COLS"""
    rows = np.asarray(Q['catalogue_row'], np.int64)
    want = ('source_id1', 'source_id2', 'bp_rp1', 'bp_rp2', 'phot_g_mean_mag1', 'phot_g_mean_mag2')
    if not os.path.exists(COLS):
        from astropy.io import fits
        with fits.open(os.path.join(DATA, 'edr3_binaries.fits.gz'), memmap=False) as h:
            d, z = h[1].data, {}
            for c in want:
                a = np.asarray(d[c][rows])
                z[c] = a.astype(a.dtype.newbyteorder('='))
        np.savez(COLS, rows=rows, **z)
    with np.load(COLS, allow_pickle=False) as f:
        z = {k: f[k] for k in f.files}
    if not np.array_equal(z['rows'], rows):
        raise Stop('data/dr4_wx_weak_cols.npz belongs to other rows; move it aside by hand')
    for i in '12':
        if not (np.array_equal(z['source_id' + i].astype(np.int64), np.asarray(Q[f'source_id{i}_e'], np.int64))
                and np.array_equal(z['phot_g_mean_mag' + i].astype(float), np.asarray(Q[f'g{i}_e'], float))):
            raise Stop('the rows of the catalogue are not those of the pairs')
    log(f'BP-RP: EDR3, data/edr3_binaries.fits.gz through data/dr4_wx_weak_cols.npz; source ids and G of {len(rows)} pairs equal those of the loader')
    return np.stack([z['bp_rp1'], z['bp_rp2']], 1).astype(float)


class Stars:
    """per star of the pairs of a list: G, parallax, M_G, DR4 RUWE, DR4 proper-motion error"""
    def __init__(self, Q):
        self.g, self.plx, self.ruwe = two(Q, 'g{}_e'), two(Q, 'plx{}_e'), two(Q, 'ruwe{}_d')
        self.mg = P.abs_mag(self.g, self.plx)
        self.err = np.sqrt((two(Q, 'epmra{}_d')**2 + two(Q, 'epmdec{}_d')**2)/2)


class Weak:
    """the weakened RUWE of the paper's pairs"""
    def __init__(self, own, oth, sb_own, sb_oth, far_oth):
        self.own, self.oth, self.sb, self.sbo, self.far = own, oth, sb_own, sb_oth, far_oth
        med = CL.Median(np.concatenate([own.g.ravel(), oth.g.ravel()]), np.concatenate([own.err.ravel(), oth.err.ravel()]))
        self.S, self.So = (x.plx/med(x.g.ravel()).reshape(-1, 2) for x in (own, oth))

    def like(self, bysep):
        """S_like of both stars of the paper's pairs"""
        out = np.empty_like(self.S)
        for b in range(4):
            m = self.far & ((self.sbo == b) if bysep else True)
            x, y = self.oth.mg[m].ravel(), np.log(self.So[m].ravel())
            c = []
            for a in np.arange(2.5, 14.51, 0.5):
                q = (x >= a) & (x < a + 0.5)
                if q.sum() >= 50:
                    c.append((np.median(x[q]), np.median(y[q])))
            c, j = np.array(c), self.sb == b
            out[j] = np.exp(np.interp(self.own.mg[j], c[:, 0], c[:, 1]))
        return out

    def f(self, bysep=True):
        return np.minimum(1.0, self.like(bysep)/self.S)

    def ruwe(self, f):
        """larger RUWE' of the pair"""
        r2 = self.own.ruwe**2
        return np.sqrt(np.where(self.own.ruwe > 1, 1 + (r2 - 1)*f**2, r2)).max(1)


# ------------------------------------------------------------------ the pool in the machinery of steps P and W
class PoolLook(P.Look):
    """ns, cat, vals, W of step P for the pool of the paper's pairs alone"""
    def __init__(self, q, JQ):                            # the parent's set-up needs a matched part of both samples
        self.q, self.JQ = q, JQ


class PoolWeigh(WG.Weigh):
    """design, Z, bal, bal_boot of step W for the pool, with the magnitude edges of the clean pairs"""
    def __init__(self, edge, H, L):
        self.H, self.L, self.Wc, self.edge = H, L, {}, edge
        self.fifth = {'p1': np.searchsorted(edge, H.mg['p1'], side='right')}
        self.dl = {'p1': WG.held(H.d['p1'], H.why['p1'])}
        self.X = {'p1': self.design('p1', self.dl['p1'])}


class Setup:
    """everything but the choice of a set; blank: the velocities of non-clean pairs are replaced by nan"""
    def __init__(self, blank, log):
        self.log = log
        # ---- samples as in dr4_wx_close.sky
        self.Dc = Dc = M.load_samples(True, log)
        p1 = X.P1(True, log, names=('main',), cat=False)
        S4, Q = p1.S['rv4']['main'], p1.P['rv4']
        self.S4, self.ref = S4, S4.ref
        self.main = np.zeros(len(Q['pair']), bool)
        self.main[S4.rows] = True
        if not np.array_equal(self.main, WXR.main_mask(Q)):
            raise Stop('the clean pairs are not those of dr4_wx_read.main_mask')
        self.ln, self.gam = self.velocities(Q)
        if not (np.all(np.isfinite(self.ln)) and np.all(np.isfinite(self.gam)) and all(np.all(np.isfinite(x)) for x in Dc['wb5'].sky)):
            raise Stop('non-finite velocities')
        self.lnc, self.gamc = (np.where(self.main, x, np.nan) for x in (self.ln, self.gam))
        if blank:
            self.ln, self.gam = self.lnc, self.gamc
        self.Q = {k: v for k, v in Q.items() if k not in VELS}
        for q in p1.P.values():
            for k in VELS:
                q.pop(k, None)
        Dc['wb5'].set_sky(*Dc['wb5'].sky)
        S4.set_sky(self.lnc[S4.rows], self.gamc[S4.rows])
        self.D = {'wb5': Dc['wb5'], 'p1': S4}
        self.k, self.kE = p1.k, p1.kE
        # ---- ridge, classes, edges of the clean pairs
        self.H = H = P.Height(self.D, log)
        edge = WG.Weigh(H, types.SimpleNamespace(q=types.SimpleNamespace(S=self.D))).edge
        # ---- the pool
        Q = self.Q
        self.sb_all = np.asarray(self.ref.sb).astype(int)
        far = np.asarray(Q['theta_arcsec'], float) > 4
        self.rows = r = np.nonzero(far)[0]
        self.clean = self.main[r]
        self.sb = self.sb_all[r]
        self.pos = [np.nonzero(self.sb == s)[0] for s in range(4)]
        col = colours(Q, log)[r]
        own = Stars(Q)
        h = types.SimpleNamespace(col={'p1': col}, mg={'p1': own.mg[r]})
        k, why, d, cls = P.Height.classify(h, 'p1', H.ridge)
        h.k, h.why, h.d = {'p1': k}, {'p1': why}, {'p1': d}
        h.mass = {'p1': np.stack([np.asarray(Q['m1'], float), np.asarray(Q['m2'], float)], 1)[r]}
        if np.max(np.abs(np.interp(h.mg['p1'], P.MG_T, P.MS_T) - h.mass['p1'])) > 1e-5:
            raise Stop('the magnitudes of the heights are not those of the photometric masses')
        self.cls, self.A = cls, cls == 0
        self.pool = types.SimpleNamespace(name='p1', label='p1', ref=self.ref, rows=r, pos=self.pos, sb=self.sb, n=len(r), ln=None, gam=None)
        q = types.SimpleNamespace(S={'wb5': Dc['wb5'], 'p1': self.pool})
        self.pool.ln, self.pool.gam = self.lnc[r], self.gamc[r]
        self.JQ = JN.Jeans(q, WXR.bank(1_000_000, 101))
        self.L = PoolLook(q, self.JQ)
        self.w = PoolWeigh(edge, h, self.L)
        self.Zs = [self.w.Z('p1', s) for s in B3]
        self.form = JN.grid(tuple(zip(JN.F_REAL['p1'][1][0::2], JN.F_REAL['p1'][1][1::2])))      # held: that of the clean pairs
        nv = JN.noise_var(self.ref.Q).sum(1)
        self.nv = nv[r]
        # ---- the cuts
        T, _, _ = E3.load('wb5', keep_velocities=False)
        oth, self.sbT = Stars(T), np.asarray(T['sbin']).astype(int)
        self.farT = np.asarray(T['theta_arcsec'], float) > 4
        mx = {'p1': own.ruwe.max(1), 'wb5': oth.ruwe.max(1)}
        self.cut, self.cutT = mx['p1'][self.main].max(), mx['wb5'][WXR.main_mask(T)].max()
        self.share = {('p1', s): np.mean(mx['p1'][far & (self.sb_all == s)] > 1.4) for s in B3}
        self.share.update({('wb5', s): np.mean(mx['wb5'][self.farT & (self.sbT == s)] > 1.4) for s in B3})
        W = Weak(own, oth, self.sb_all, self.sbT, self.farT)
        self.fall = W.f()                                 # all 14,070 pairs
        self.f = self.fall[r]
        rp, rn, fl = W.ruwe(W.f())[r], W.ruwe(W.f(False))[r], np.asarray(Q['flag_comp']).astype(bool)[r]
        self.sets = {'i': self.clean, 'ii': ~fl & (rp <= self.cut), 'iiia': ~fl, 'iii': np.ones(len(r), bool),
                     'ii-sep': ~fl & (rn <= self.cut), 'ii-thr': ~fl & (rp <= self.cutT), 'ii-flag': rp <= self.cut}
        self.nstar = own.g.size, oth.g.size
        # reference draws that survive the catalogue's cut
        self.nodraw = ~(np.asarray(self.ref.p0)[r].any(1))

    @staticmethod
    def velocities(Q):
        return np.log(np.asarray(Q['vt'], float)), np.asarray(Q['gam'], float)

    def sums(self, ln, gam, form=None):
        """per-pair sums (q, kept, reference, its weight, ...) of the pool by bin, and u"""
        self.pool.ln, self.pool.gam = ln[self.rows], gam[self.rows]
        with np.errstate(invalid='ignore'):
            self.JQ.sky()
        form = self.form if form is None else form
        return [self.w.cols('p1', s, self.L.vals('p1', s, form)) for s in B3], np.exp(self.pool.ln)

    def draws(self, m, nb=NB, seed=SEED):
        """resamples of the set m, as multiplicities over the pool"""
        i, C = np.nonzero(m)[0], np.zeros((nb, len(m)), np.uint8)
        rng = np.random.default_rng(seed)
        for x in range(nb):
            C[x, i] = np.bincount(rng.integers(0, len(i), len(i)), minlength=len(i))
        return {'p1': C}

    def refit(self, m, ln, gam):
        """form of the eccentricities fitted to the pairs of the set, with the functions of steps F to C"""
        r = self.rows[m]
        S = M.Samp('p1', self.Q, self.ref, r, label='p1')
        S.Pm, S.km, S.kEm = WXR.subset(self.Q, r), self.k[r], self.kE[r]
        S.set_sky(ln[r], gam[r])
        q = FM.make({'wb5': self.Dc['wb5'], 'p1': S}, 'all')
        q.set()
        form = P.fitted(FM.Forms(q), FM.gpu_counts(M.Counts(NB), q))['p1']
        del FM.ALL[-2:]
        return form


# ------------------------------------------------------------------ the numbers of a set
class Numbers:
    """levels (three bins), Gamma and Gamma_bal (2 to 6, 6 to 20 kAU) of the pairs m, points and resamples"""
    def __init__(self, U, B, m, C, Zs=None, bal=True):
        w, Zs = U.w, U.Zs if Zs is None else Zs
        w.Wc.clear()
        mm = [m[U.pos[s]] for s in B3]
        self.n = [int(x.sum()) for x in mm]
        self.lev, self.levb = [], []
        for s in B3:
            i = np.nonzero(mm[s])[0]
            self.lev.append(WG.level_of(B[s][i, :4].sum(0)))
            self.levb.append(WG.level_of(w.W('p1', s, C)[:, i] @ B[s][i, :4]))
        self.G = {b: np.sqrt(self.lev[b]/self.lev[0]) for b in (1, 2)}
        self.Gb = {b: np.sqrt(self.levb[b]/self.levb[0]) for b in (1, 2)}
        self.bal, self.balb = {}, {}
        for b in (1, 2) if bal else ():
            a = B[b], B[0], Zs[b], Zs[0], mm[b], mm[0]
            self.bal[b], self.balb[b] = w.bal(*a)[0], w.bal_boot('p1', b, *a, C)
        w.Wc.clear()


def rng2(x):
    """5th and 95th percentile"""
    return tuple(np.nanpercentile(x, [5, 95]))


def val(v, b, sg=''):
    lo, hi = rng2(b)
    n = int(np.sum(np.isnan(b)))
    return f'{v:{sg}.4f} [{lo:{sg}.4f}, {hi:{sg}.4f}]' + (f' ({n} resamples without weights left out)' if n else '')


def fast(u, m):
    """(pairs with u in (1.414, 2], pairs, pairs above 2)"""
    v = u[m]
    return int(np.sum((v > FAST) & (v <= 2))), len(v), int(np.sum(v > 2))


def reading(dG, dL):
    """(word, sentences) of the plan from the two ranges"""
    fall, rise = dG[1] < 0, dL[0] > 0
    if dG[1] < -0.01 and rise:
        return 'SUPPORTS', [S_SUP]
    if not fall and dG[0] > -0.025:
        return 'AGAINST', [S_AG] + ([S_AG2] if rise else [])
    return 'UNDECIDED', [S_UN1 if rise else S_UN2] if fall else []


def one(U, k, s, z):
    """mask of set k in bin s, class z"""
    return U.sets[k] & (U.sb == s) & (U.A if z == 'A' else True)


# ------------------------------------------------------------------ gates
def gates(U, log):
    res = []

    def ck(ok, t):
        res.append(bool(ok))
        log(f'  [{"PASS" if ok else "FAIL"}] {t}')
    log('')
    log('GATES. Velocities of clean pairs only: those of every other pair of the paper\'s sample are nan in the arrays used here')
    B, u = U.sums(U.lnc, U.gamc)
    ck(np.isnan(u[~U.clean]).all() and all(np.isnan(B[s][~U.clean[U.pos[s]], 0]).all() for s in B3), f'(0) the sky sums of all {int((~U.clean).sum())} non-clean pairs of the pool are nan')
    # (a)
    log('(a) the record on the clean pairs (data/dr4_wx_close_sky.txt)')
    C = np.zeros((NB, len(U.rows)), np.uint8)
    C[:, np.nonzero(U.clean)[0]] = M.Counts(NB).of(U.S4)
    C = {'p1': C}
    a = Numbers(U, B, U.clean & U.A, C)
    for s in B3:
        ck(f'{a.lev[s]:.4f}' == REC_LEVEL[s], f'level of class A, {BINS[s]}: {a.lev[s]:.4f} (record {REC_LEVEL[s]})')
    for s in B3:
        n = fast(u, one(U, 'i', s, 'A'))
        ck(n[:2] == REC_FAST[s], f'fast pairs of class A, {BINS[s]}: {n[0]} of {n[1]} (record {REC_FAST[s][0]} of {REC_FAST[s][1]})')
    ck(f'{a.G[1]:.4f}' == REC_GAMMA, f'plain Gamma, 2 to 6 kAU, class A: {a.G[1]:.4f} (record {REC_GAMMA})')
    t = val(a.bal[1], a.balb[1])
    ck(t == REC_BAL, f'Gamma_bal, 2 to 6 kAU, class A, the record\'s resamples: {t} (record {REC_BAL})')
    form = U.refit(U.clean, U.lnc, U.gamc)
    ck([tuple(x) for x in form] == [tuple(x) for x in U.form], f'the fit of the form of the eccentricities on the clean pairs returns the held form: {FM.ftxt(form)}')
    # (b)
    log('(b) classes from the colours of the local catalogue')
    n = int(np.sum(U.cls[U.clean] != U.H.cls['p1']))
    ck(n == 0 and np.array_equal(U.rows[U.clean], U.S4.rows), f'classes of the {int(U.clean.sum())} clean pairs against the stored ones (Height.cls): {n} differ')
    # (c)
    log(f'(c) counts, {" / ".join(BINS[s] for s in B3)}: total; returned = total without (i)')
    ck(f'{U.cut:.6f}' == f'{CUT_P1:.6f}' and f'{U.cutT:.6f}' == f'{CUT_WB5:.6f}', f'thresholds on the larger RUWE: paper {U.cut:.6f} (plan {CUT_P1:.6f}), test {U.cutT:.6f} (plan {CUT_WB5:.6f})')

    def cnt(k, z, back):
        return tuple(int((one(U, k, s, z) & (~U.clean if back else True)).sum()) for s in B3)

    def tx(x):
        return ' / '.join(f'{v:,}' for v in x)
    for k in NAME:
        log(f'  {NAME[k]}: all pairs {tx(cnt(k, "all", 0))}, class A {tx(cnt(k, "A", 0))}' + ('' if k == 'i' else f'; returned, all pairs {tx(cnt(k, "all", 1))}, class A {tx(cnt(k, "A", 1))}'))
    for k, key in (('i', 'clean'), ('ii', 'ii'), ('iii', 'iii')):
        g = tuple(cnt(k, z, k != 'i') for z in ('all', 'A'))
        ck(g == PLAN[key], f'{k}{"" if k == "i" else ", returned"}: all pairs {tx(g[0])}, class A {tx(g[1])}; plan {tx(PLAN[key][0])}, class A {tx(PLAN[key][1])}')
    y = [np.median(U.f[U.pos[s]]) for s in B3]
    ya = [np.median(U.fall[U.sb_all == s]) for s in B3]
    log(f'  median of f by bin: stars of the pairs above 4 arcsec, the ones that can be returned, {" / ".join(f"{v:.3f}" for v in y)} (three bins together {np.median(U.f[U.sb < 3]):.3f}); stars of all listed pairs, '
        f'those within 4 arcsec included, {" / ".join(f"{v:.3f}" for v in ya)} (together {np.median(U.fall[U.sb_all < 3]):.3f}); the plan gives 0.51 without naming the stars; not a gate')
    log(f'  sigma_B from {U.nstar[0]:,} + {U.nstar[1]:,} stars')
    for s in B3:
        t = f'share of pairs above 4 arcsec with larger RUWE above 1.4, {BINS[s]}: test {U.share["wb5", s]:.3f}, paper {U.share["p1", s]:.3f}'
        if s < 2:
            ck(all(f'{U.share[nm, s]:.3f}' == PLAN_RUWE[nm, s] for nm in ('wb5', 'p1')), t + f' (plan {PLAN_RUWE["wb5", s]}, {PLAN_RUWE["p1", s]})')
        else:
            log(f'  {t}')
    back = U.sets['ii'] & ~U.clean & U.A
    y = [f'{U.nv[back & (U.sb == s)].mean():.5f}' for s in B3]
    ck(tuple(y) == PLAN_VAR, f'mean formal variance in u^2 of the pairs of class A returned by (ii): {" / ".join(y)} (plan {" / ".join(PLAN_VAR)})')
    log(f'  returned pairs without a surviving draw of the reference: (ii) {int((U.nodraw & U.sets["ii"] & ~U.clean).sum())}, (iii) {int((U.nodraw & ~U.clean).sum())}')
    # (d)
    log('(d) nesting')
    S = U.sets
    ck(not np.any(S['i'] & ~S['ii']), 'every clean pair passes (ii)')
    ck(not np.any(S['ii'] & ~S['iiia']) and not np.any(S['iiia'] & ~S['iii']), '(ii) is inside (iii-a), (iii-a) inside (iii)')
    ck(all(not np.any(S['i'] & ~S[k]) for k in NAME), 'every clean pair passes the three variants of (ii)')
    # (e)
    log('(e) mock identity: the pairs of class A returned by (ii) replaced by clean pairs of class A of the same bin, drawn with replacement; class A, the resampling of the look')
    Cw = U.draws(S['ii'])

    def mock(rng, bal):
        Bm, Zm = [x.copy() for x in B], [x.copy() for x in U.Zs]
        for s in B3:
            p = U.pos[s]
            to, src = np.nonzero(back[p])[0], np.nonzero((U.clean & U.A)[p])[0]
            j = rng.choice(src, len(to))
            Bm[s][to], Zm[s][to] = B[s][j], U.Zs[s][j]
        new = Numbers(U, Bm, S['ii'] & U.A, Cw, Zm, bal)
        old = Numbers(U, Bm, S['i'] & U.A, Cw, Zm, bal)
        return old, new
    old, new = mock(np.random.default_rng(SEED_MOCK), True)
    dG, dL, dB = ((new.G[1] - old.G[1], new.Gb[1] - old.Gb[1]), (new.lev[0] - old.lev[0], new.levb[0] - old.levb[0]), (new.bal[1] - old.bal[1], new.balb[1] - old.balb[1]))
    ck(old.n == a.n and np.allclose(old.lev, a.lev, rtol=0, atol=0), '(i) read as the subset has the points of (a)')
    for nm, d in (('dG', dG), ('dL', dL)):
        lo, hi = rng2(d[1])
        ck(lo < 0 < hi, f'{nm} of the mock: {val(*d, "+")}; the range has 0 inside')
    log(f'  change of Gamma_bal of the mock: {val(*dB, "+")}')
    rng, hit, words = np.random.default_rng(SEED_MOCK + 1), np.zeros(2), {}
    for _ in range(200):
        o, n = mock(rng, False)
        g, l = rng2(n.Gb[1] - o.Gb[1]), rng2(n.levb[0] - o.levb[0])
        hit += [g[0] < 0 < g[1], l[0] < 0 < l[1]]
        x = reading(g, l)[0]
        words[x] = words.get(x, 0) + 1
    log(f'  for information, 200 further draws: 0 inside the range of dG in {hit[0]/200:.3f}, of dL in {hit[1]/200:.3f}; readings ' + ', '.join(f'{k} {v/200:.3f}' for k, v in sorted(words.items())))
    # the lines themselves
    t = (((-0.05, -0.02), (0.01, 0.05), 'SUPPORTS', [S_SUP]), ((-0.05, -0.02), (-0.01, 0.05), 'UNDECIDED', [S_UN2]), ((-0.02, 0.01), (-0.01, 0.01), 'AGAINST', [S_AG]),
         ((-0.02, 0.01), (0.01, 0.02), 'AGAINST', [S_AG, S_AG2]), ((-0.03, 0.01), (0.01, 0.02), 'UNDECIDED', []), ((-0.03, -0.005), (0.01, 0.02), 'UNDECIDED', [S_UN1]))
    ck(all(reading(g, l) == (w, x) for g, l, w, x in t), f'the lines of the plan on {len(t)} made-up pairs of ranges give the expected reading')
    return all(res)


# ------------------------------------------------------------------ the look
def look(U, log):
    log('')
    log(f'THE LOOK [REAL SKY]. [5th, 95th] percentile of {NB} resamples of the weakened set, seed {SEED}; (i) is read as its subset')
    B, u = U.sums(U.ln, U.gam)
    full = {}

    def block(k, B, Bi, tail=''):
        """prints and returns the numbers of set k against (i); Bi: the sums used for (i)"""
        C = U.draws(U.sets[k])
        for z in ('A', 'all'):
            c = U.A if z == 'A' else True
            new, old = Numbers(U, B, U.sets[k] & c, C), Numbers(U, Bi, U.clean & c, C)
            full[k, z, tail] = new, old
            log(f'  {STXT[z]}: pairs {" / ".join(str(x) for x in new.n)}, of them in (i) {" / ".join(str(x) for x in old.n)}')
            for s in B3:
                log(f'    level, {BINS[s]}: (i) {val(old.lev[s], old.levb[s])}; now {val(new.lev[s], new.levb[s])}; change {val(new.lev[s] - old.lev[s], new.levb[s] - old.levb[s], "+")}')
            for b in (1, 2):
                for t, p, q in (('Gamma', 'G', 'Gb'), ('Gamma_bal', 'bal', 'balb')):
                    o, ob, n, nb = (getattr(x, y)[b] for x in (old, new) for y in (p, q))
                    log(f'    {t}, {BINS[b]}: (i) {val(o, ob)}; now {val(n, nb)}; change {val(n - o, nb - ob, "+")}')
        return C

    def quick(k):
        for z in ('A', 'all'):
            y = []
            for s in B3:
                m = one(U, k, s, z)
                f, r = fast(u, m), fast(u, m & ~U.clean)
                y.append(f'{BINS[s]} {f[0]} of {f[1]}, above 2: {f[2]} (returned alone {r[0]} of {r[1]}, above 2: {r[2]})')
            log(f'  pairs with u in (1.414, 2], {STXT[z]}: ' + ' | '.join(y))

    def alone(k, C):
        for z in ('A', 'all'):
            n = Numbers(U, B, U.sets[k] & ~U.clean & (U.A if z == 'A' else True), C, bal=False)
            log(f'  the returned pairs alone, {STXT[z]}, level: ' + ' | '.join(f'{BINS[s]} {val(n.lev[s], n.levb[s])} ({n.n[s]} pairs)' for s in B3))
    log('')
    log(NAME['ii'] + ' (the set that is read), form of the eccentricities of the clean pairs')
    C = block('ii', B, B)
    quick('ii')
    alone('ii', C)
    # ---- the reading
    new, old = full['ii', 'A', '']
    dG, dL = (new.G[1] - old.G[1], new.Gb[1] - old.Gb[1]), (new.lev[0] - old.lev[0], new.levb[0] - old.levb[0])
    f0, f1 = (fast(u, one(U, 'ii', s, 'A')) for s in (0, 1))
    word, said = reading(rng2(dG[1]), rng2(dL[1]))
    log('')
    log('READING, class A under (ii)')
    log(f'  dG, change of the plain Gamma at 2 to 6 kAU: {val(*dG, "+")}')
    log(f'  dL, change of the close level: {val(*dL, "+")}')
    log(f'  fast pairs: close {f0[0]} of {f0[1]} ((i) {fast(u, one(U, "i", 0, "A"))[0]}); 2 to 6 kAU {f1[0]} of {f1[1]} ((i) {fast(u, one(U, "i", 1, "A"))[0]})')
    log(f'  => {word}' + (': ' + '; '.join(said) if said else ''))
    log(f'  marker: {"five or more" if f0[0] >= 5 else "fewer than five"} fast pairs among the close pairs')
    # ---- beside
    log('')
    log('PRINTED BESIDE AND NOT READ: the bracket and the variants, form of the eccentricities of the clean pairs')
    for k in ('iiia', 'iii', 'ii-sep', 'ii-thr', 'ii-flag'):
        log(NAME[k])
        C = block(k, B, B)
        quick(k)
        alone(k, C)
    log('')
    log('PRINTED BESIDE AND NOT READ: the form of the eccentricities of the reference refitted to each set; (i) keeps its own')
    log(f'  (i): {FM.ftxt(U.form)} (exponent, share of very eccentric orbits; four bins)')
    for k in NAME:
        if k != 'i':
            form = U.refit(U.sets[k], U.ln, U.gam)
            log(f'{NAME[k]}: {FM.ftxt(form)}')
            block(k, U.sums(U.ln, U.gam, form)[0], B, 'refit')
    log('')
    log('  a reading AGAINST does not clear unseen companions in general; a reading SUPPORTS is not an explanation; the ratio alone does not separate companions from chance; no verdict on a law of gravity is drawn')


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['gates', 'sky'])
    mode = ap.parse_args().mode
    real, lines, t0 = mode == 'sky', [], time.time()
    if real:
        for f in (OUT['sky'], PART):
            if os.path.exists(f):
                raise SystemExit(f'STOP: data/{os.path.basename(f)} exists; the look is made once')
        out = open(PART, 'x', encoding='ascii', newline='\n')

    def log(s):
        ind = ' '*(len(s) - len(s.lstrip()))
        for x in textwrap.wrap(s, 198, subsequent_indent=ind + ' '*6, break_long_words=False, break_on_hyphens=False) or ['']:
            print(x, flush=True)
            lines.append(x)
            if real:
                out.write(x + '\n')
                out.flush()
    ok, looked = False, False
    try:
        log(f'dr4_wx_weak.py mode {mode}; started {WXR.utcnow()} (UTC, from the clock)')
        log(f'program calcs/dr4_wx_weak.py SHA-256 {WXR.sha256(os.path.abspath(__file__))}')
        for f in ('close', 'weigh', 'height', 'jeans', 'form', 'uneq', 'rad', 'idx', 'read', 'common', 'e3', 'match', 'p1pairs', 'noise'):
            log(f'imported calcs/dr4_wx_{f}.py SHA-256 {WXR.sha256(os.path.join(HERE, f"dr4_wx_{f}.py"))}')
        if any(getattr(x, 'cp', CPU) is not CPU for x in (WG, P, JN, FM)):
            raise Stop('a program holds another cupy')
        U = Setup(not real, log)
        ok = gates(U, log)
        log(f'gates: {"all passed" if ok else "at least one FAILED"}')
        if real:
            if not ok:
                raise Stop('a gate failed; the look was not made')
            looked = True
            look(U, log)
    except Stop as e:
        ok = False
        log(f'STOP: {e}')
    except BaseException:
        ok = False
        log('STOP: the run did not complete')
        raise
    finally:
        log(f'finished {WXR.utcnow()}; elapsed {time.time() - t0:.0f} s')
        if real:
            out.close()
            if ok:
                os.rename(PART, OUT['sky'])
            elif not looked:
                os.remove(PART)                           # nothing of the look was computed
        else:
            log(f'RESULT: {"PASS" if ok else "FAIL"}')
            with open(OUT['gates'], 'w', encoding='ascii', newline='\n') as f:
                f.write('\n'.join(lines) + '\n')
    if not ok:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
