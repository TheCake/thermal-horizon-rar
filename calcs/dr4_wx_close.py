"""WX looks, step C: the close pairs of the two samples (DR4-OPEN-READ.md, thirty-eighth dated addition; the next one adds
the asymmetry a, the fortieth part C4 with reading R5 and the floor of rho). Descriptive; no test, no letter, no archive query.

IMPORTS calcs/dr4_wx_weigh.py (step W) and through it the earlier programs, unchanged. Needs the GPU (cupy).

Modes (repository root):
  py -X utf8 calcs/dr4_wx_close.py selftest    unit checks
  py -X utf8 calcs/dr4_wx_close.py gates       C0 (photometry, errors) and the simulated skies (a), (b), (c), (g), (p), (e)
  py -X utf8 calcs/dr4_wx_close.py skytest     the code path of `sky` on simulated velocities (or: sky --synthetic)
  py -X utf8 calcs/dr4_wx_close.py sky         THE REAL READ (once, after publication; reads the gates record)
Every mode but `sky` without --synthetic removes the measured velocities at loading. A real run leaves
data/dr4_wx_close_sky_started.txt while it runs and, if it does not complete, data/dr4_wx_close_sky_stopped_<time>.txt;
either blocks a further real run unless --after-stop.

Definitions beyond the plan.
 EDR3 quality columns: read once from data/edr3_binaries.fits.gz for all 38,772 + 14,071 listed pairs, kept in
 data/dr4_wx_close_cols.npz (not for the repository).
 sigma_E uses the mean of the two EDR3 parallaxes, as the programs that cut the lists. NOT the loaders' sigv_kms.
 Running median: all stars of both lists, clean or not (2 x 52,843), cut by G into 40 parts at the percentiles; a star
 exactly at an edge goes to the fainter part; the median of the error and the median G of every part; the baseline of a star
 is the interpolation of ln(median error) in G between the parts' median G; beyond the first and the last median G the
 straight line through the two end parts is continued. pmra and pmdec errors apart. By G and visibility periods: every part
 of G is cut in four at the quartiles of the number of periods inside the part, each quarter interpolated in G by itself.
 a: a star's excess is root(pmra error^2 + pmdec error^2) over the same of its two baselines; a = larger over smaller.
 Common clean cut: larger DR4 ruwe up to the largest value among the paper's clean pairs (its median, 1.0540).
 Composition: c-weighted as in step W (c = the pair's reference sum over its draws up to the trim), the bands too. So the
 weighted high side has the low side's c-weighted distribution over the bands exactly; plain counts agree only closely.
 The overlap interval and the bands are fixed from the close pairs of all classes with the common clean cut; class A uses
 the same edges. A pair at an edge goes to the upper band. Low side = the paper's pairs inside the interval.
 Levels: the reference has the form of the eccentricities fitted to each sample (test, paper) as in step W.
 Whether a number is formed is decided once, from photometry with the two-part form of the reference (C0): kappa needs an
 effective number of 300 on both sides (the low side carries no weights: its count); rho needs 150 and no pair above 0.05 of
 the weight; a third needs 200; else the count alone is printed. D needs both its kappas. A kappa under its floor is not printed on the sky; the gates give its
 scatter, false calls and power on simulated skies, for information, wherever weights exist. On a sky a number is withdrawn if over 0.05 of its resamples have no weights.
 Contrast of C3: ln(level of the upper third / level of the lower third). Edges of the thirds: the sample's close pairs with
 the common clean cut, all classes; a value equal to an edge goes to the lower third; used at 2 to 6 kAU too. The target of
 every third is the composition (seven numbers) of the sample's whole bin and class. Own clean cut beside, for e only.
 Trim 1.414 (sky, reference and c alike): kappa and D only.
 R4 is read on 1 / rho of seven numbers, all the test's pairs with the common clean cut.
 C4: P = the paper's clean pairs, P+N = with the test's pairs of the class "baseline below the cut" (common clean cut), P+S = with every
 test pair of the shared range. A pooled set is one set: sums over its pairs, each pair with the reference of its own sample's
 form; Gamma is the plain one (no cells); Gamma_bal balances the seven numbers only (no share of the sample). P alone is step W's number.
 Marks of C4: the change of Gamma and of Gamma_bal within 0.005 of 0 on (a). R5: "lowers", "raises", "excess" and "deficit" are wrong on (a) and
 (b) and are gated; "does not move it" is right there and is not. Its ranges in the gates: 400 resamples.
 (a), (b), (c): seed 9900 of step W, two-part form of step Q; the factor sqrt(1.10) of (c) is on the orbital speed. (g): seed 9800.
 (p): kicks have the law of step K (per axis a dispersion log-uniform in 0.05 to 2 km/s), dealt to a share f of the DRAWS
 before the catalogue's cut; angular size = size / (4.74047 x distance in kpc). Order: the catalogue's cut, then the purge.
 Low side (all clean pairs of the paper): a moved draw above x that passed the catalogue's cut is refused with probability P
 and the pair is drawn again. Its number per accepted draw times N_low / N_high of the bin (clean pairs) is the share of high-side
 pairs that carry a refused kick (in km/s, drawn from the refused ones); the other high-side and the far pairs carry the
 share f without a purge. Beside the plan, "(p) into the class": the same refused draws, dealt only to the high-side pairs with a
 baseline below the cut (N_low / N of that class, share at most 1), because dealt over the whole high side only a few per cent of the pairs that C4
 returns are refused ones; there the skies of C4 are those of a purge undone. Lost shares: of the moved draws of the first round. Own seed, 9700.
 Ranges in the gates: 400 resamples (the first of the 2,000); the fit of the form uses 2,000 as step W.
 Marks: (a) all numbers; (b) every kappa (trim 1.414, own cut and the two terms included) and every rho of seven numbers.
 The marks are on rho; 1 / rho, read by R4, takes over those of its rho (its own mean is up to its variance higher).
 A number that fails (a) is not printed on the sky; one that fails (b) is marked.
"""
import argparse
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

import dr4_wx_weigh as WG     # noqa: E402
from dr4_wx_weigh import P, JN, FM, J, X, M, WXR, cp  # noqa: E402

NAMES, BINS, OBJ, SHORT, DATA = WG.NAMES, WG.BINS, WG.OBJ, WG.SHORT, WG.DATA
Stop, LAM, MU, TWO, FAST, SETS, STXT = WG.Stop, WG.LAM, WG.MU, WG.TWO, WG.FAST, WG.SETS, WG.STXT
OUT = {k: os.path.join(DATA, f'dr4_wx_close_{k}.txt') for k in ('selftest', 'gates', 'sky', 'skytest')}
MARK = os.path.join(DATA, 'dr4_wx_close_sky_started.txt')
STOPPED = 'dr4_wx_close_sky_stopped'
CACHE = os.path.join(DATA, 'dr4_wx_close_cols.npz')
SRC = {'wb5': 'dr4_wx_edr3_cols.npz', 'p1': 'dr4_wx_p1_cols.npz'}
CATC = ('source_id', 'pmra_error', 'pmdec_error', 'phot_g_mean_mag', 'ruwe', 'astrometric_excess_noise_sig', 'ipd_frac_multi_peak', 'visibility_periods_used')
K474, CUTV, PLX = 4.74047, 0.03, 5.0
B3 = (0, 1, 2)
FAR, ABOVE, BELOW, LOW = 0, 1, 2, 3
CLS = {'all': (FAR, ABOVE, BELOW), 'far': (FAR,), 'above': (ABOVE,), 'below': (BELOW,)}
CTXT = {'all': 'test, all', 'far': 'test, far', 'above': 'test, baseline above the cut', 'below': 'test, baseline below the cut'}
PROPS = ('e', 'a', 'ruwe', 'xs')
PTXT = {'e': 'e', 'a': 'asymmetry a', 'ruwe': 'larger EDR3 ruwe', 'xs': 'larger EDR3 excess-noise significance', 'e own': 'e, own clean cut'}
VTXT = {'com': 'common clean cut', 'own': 'own clean cuts', 'slow': 'u up to 1.414'}
NKAP, NEFF, NRHO, BIG, TOL, TOLC = 300, 200, 150, 0.05, 0.01, 0.005
GB = 400                                                  # resamples per sky in the gates
SQ = np.sqrt(1.10)
CASES = ('a', 'b+', 'b-', 'c1', 'c2', 'c3', 'g')
CASE5 = ('a', 'b+', 'b-', 'c4', 'g')                      # of R5
CASET = {'c4': '(c) returned close pairs', 'a': '(a)', 'b+': '(b)+', 'b-': '(b)-', 'c1': '(c) high side close', 'c2': '(c) upper third of e', 'c3': '(c) paper 2-6 kAU', 'g': '(g)'}
SENT = {
    'R1 higher': '"at equal baseline error and kinds of stars, the close pairs with the larger EDR3 errors stand higher"',
    'R1 lower': '"at equal baseline error and kinds of stars, the close pairs with the larger EDR3 errors stand lower"',
    'R2 more': '"the cut separates the close pairs more than the pairs at 2 to 6 kAU"',
    'R2 less': '"the cut separates the close pairs less than the pairs at 2 to 6 kAU"',
    'R3 rises': '"between the lowest and the highest third of the excess of EDR3 error the level of the close pairs rises"',
    'R3 falls': '"between the lowest and the highest third of the excess of EDR3 error the level of the close pairs falls"',
    'R4 above': '"at equal kinds of stars the paper\'s pairs at 2 to 6 kAU stand above the test\'s"',
    'R4 below': '"at equal kinds of stars the paper\'s pairs at 2 to 6 kAU stand below the test\'s"',
    'R4 close above': '"at equal kinds of stars the paper\'s close pairs stand above the test\'s"',
    'R4 close below': '"at equal kinds of stars the paper\'s close pairs stand below the test\'s"',
    'R5 lowers': '"returning the pairs that the cut removed for an excess of error lowers the paper\'s value at 2 to 6 kAU"',
    'R5 raises': '"returning the pairs that the cut removed for an excess of error raises the paper\'s value at 2 to 6 kAU"',
    'R5 excess': '"an excess remains"', 'R5 deficit': '"a deficit"'}
NONE = {'R1': '"no difference of the close pairs across the cut is resolved"', 'R2': '"no difference between the two bins is resolved"',
        'R3': '"no difference between the thirds is resolved"', 'R4': '"no difference is resolved"', 'R4 close': '"no difference is resolved"'}
# reading -> (number for a set, sentence when above the mean, sentence when below)
READS = {'R1': (lambda z: ('kappa', z, 'com', 0), 'R1 higher', 'R1 lower'), 'R2': (lambda z: ('D', z, 'com'), 'R2 less', 'R2 more'),
         'R3': (lambda z: ('con', 'wb5', z, 'e', 0), 'R3 rises', 'R3 falls'), 'R4': (lambda z: ('inv', z, 1), 'R4 above', 'R4 below'),
         'R4 close': (lambda z: ('inv', z, 0), 'R4 close above', 'R4 close below')}


# ------------------------------------------------------------------ columns
def columns(log):
    """per sample the EDR3 columns of every listed pair; the catalogue is read once and kept in CACHE"""
    base = {nm: np.load(os.path.join(DATA, SRC[nm]), allow_pickle=False) for nm in NAMES}
    rows = np.concatenate([base[nm]['catalogue_row'] for nm in NAMES])
    if not os.path.exists(CACHE):
        from astropy.io import fits
        z = {}
        with fits.open(os.path.join(DATA, 'edr3_binaries.fits.gz'), memmap=False) as h:
            d = h[1].data
            for c in CATC:
                for i in '12':
                    a = np.asarray(d[c + i][rows])
                    z[c + i] = a.astype(a.dtype.newbyteorder('='))
        np.savez(CACHE, rows=rows, **z)
    c = np.load(CACHE, allow_pickle=False)
    if not np.array_equal(c['rows'], rows):
        raise Stop('data/dr4_wx_close_cols.npz belongs to other rows; move it aside by hand')
    want = ('catalogue_row', 'source_id', 'parallax', 'parallax_error', 'pmra_error', 'pmdec_error', 'phot_g_mean_mag', 'ruwe')
    out, a = {}, 0
    for nm in NAMES:
        b = {k: base[nm][k] for k in base[nm].files if k.rstrip('12') in want}
        n = len(b['catalogue_row'])
        for k in CATC:
            for i in '12':
                v = c[k + i][a:a + n]
                if k + i in b and not np.array_equal(v, b[k + i]):
                    raise Stop(f'{nm}: {k}{i} of the catalogue differs from data/{SRC[nm]}')
                b[k + i] = v
        a += n
        out[nm] = b
    log(f'EDR3 columns: data/edr3_binaries.fits.gz through data/dr4_wx_close_cols.npz; source ids, proper-motion errors, G and ruwe of {a} listed pairs equal those of data/{SRC["wb5"]} and data/{SRC["p1"]} exactly')
    return out


def two(b, k):
    return np.stack([np.asarray(b[k + i], float) for i in '12'], 1)


def sigma(b, ra=None, de=None):
    """4.74047 / mean parallax x root of the sum of the four squared errors (dr4_t3_loader.py L141-142)"""
    ra, de = two(b, 'pmra_error') if ra is None else ra, two(b, 'pmdec_error') if de is None else de
    return K474/two(b, 'parallax').mean(1)*np.sqrt((ra**2 + de**2).sum(1))


class Median:
    """running median of an error by G"""
    def __init__(self, g, err, parts=40, vis=None):
        self.edge = np.percentile(g, 100*np.arange(1, parts)/parts)
        ix = np.searchsorted(self.edge, g, side='right')
        self.v = None if vis is None else np.stack([np.percentile(vis[ix == i], (25, 50, 75)) for i in range(parts)])
        nq = 1 if vis is None else 4
        q = np.zeros(len(g), int) if vis is None else self.quarter(ix, vis)
        self.c, self.m, self.n = [], [], []
        for j in range(nq):
            s = [(ix == i) & (q == j) for i in range(parts)]
            s = [x for x in s if x.sum() >= 30]
            self.c.append(np.array([np.median(g[x]) for x in s]))
            self.m.append(np.log([np.median(err[x]) for x in s]))
            self.n.append(np.array([x.sum() for x in s]))

    def quarter(self, ix, vis):
        return (vis[:, None] > self.v[ix]).sum(1)

    def __call__(self, g, vis=None):
        q = np.zeros(len(g), int) if self.v is None else self.quarter(np.searchsorted(self.edge, g, side='right'), vis)
        out = np.empty(len(g))
        for j in range(len(self.c)):
            k, c, m = q == j, self.c[j], self.m[j]
            y = np.interp(g[k], c, m)
            for i0, i1, side in ((0, 1, g[k] < c[0]), (-1, -2, g[k] > c[-1])):
                y[side] = m[i0] + (m[i1] - m[i0])/(c[i1] - c[i0])*(g[k][side] - c[i0])
            out[k] = np.exp(y)
        return out


def baseline(B, parts=40, vis=False):
    """sigma_B of every listed pair, per sample; the two running medians; the asymmetry a of every listed pair"""
    g, v = (np.concatenate([two(B[nm], k).ravel() for nm in NAMES]) for k in ('phot_g_mean_mag', 'visibility_periods_used'))
    f = {k: Median(g, np.concatenate([two(B[nm], k).ravel() for nm in NAMES]), parts, v if vis else None) for k in ('pmra_error', 'pmdec_error')}
    out, asym = {}, {}
    for nm in NAMES:
        G, V = two(B[nm], 'phot_g_mean_mag').ravel(), two(B[nm], 'visibility_periods_used').ravel()
        b = [f[k](G, V if vis else None).reshape(-1, 2) for k in ('pmra_error', 'pmdec_error')]
        out[nm] = sigma(B[nm], *b)
        x = np.sqrt((two(B[nm], 'pmra_error')**2 + two(B[nm], 'pmdec_error')**2)/(b[0]**2 + b[1]**2))
        asym[nm] = x.max(1)/x.min(1)
    return out, f, asym


def classes(b, nm, sE, sB):
    """0 far, 1 baseline above the cut, 2 baseline below the cut; 3 the paper's pairs"""
    if nm == 'p1':
        return np.full(len(sE), LOW)
    return np.where((two(b, 'parallax') > PLX).all(1), np.where(sB >= CUTV, ABOVE, BELOW), FAR)


class Errs:
    """errors, classes, bands, parts of the clean pairs of both samples (row order of the samples)"""
    def __init__(self, w, log):
        self.w, L, D = w, w.L, w.H.D
        self.B = columns(log)
        self.sE = {nm: sigma(self.B[nm]) for nm in NAMES}
        self.sB, self.med, self.asym = baseline(self.B)
        self.cl = {nm: classes(self.B[nm], nm, self.sE[nm], self.sB[nm]) for nm in NAMES}
        self.row, self.v, self.c = {}, {}, {}
        for nm in NAMES:
            P_, b = D[nm].Pm, self.B[nm]
            o = np.argsort(b['catalogue_row'])
            r = o[np.searchsorted(b['catalogue_row'][o], np.asarray(P_['catalogue_row'], np.int64))]
            for k, kd in (('source_id', 'source_id{}_e'), ('pmra_error', 'epmra{}_e'), ('pmdec_error', 'epmdec{}_e'), ('parallax', 'plx{}_e'), ('phot_g_mean_mag', 'g{}_e')):
                for i in '12':
                    t = np.int64 if k == 'source_id' else float
                    if not np.array_equal(b[k + i][r].astype(t), np.asarray(P_[kd.format(i)], t)):
                        raise Stop(f'{nm}: {k}{i} of the cache differs from the loader')
            self.row[nm], self.c[nm] = r, self.cl[nm][r]
            f = {k: np.asarray(P_[k], float) for k in ('dist_pc', 'theta_arcsec', 's_kau', 'mtot')}
            G = np.stack([np.asarray(P_['g1_e'], float), np.asarray(P_['g2_e'], float)], 1)
            ru = np.maximum(np.asarray(P_['ruwe1_d'], float), np.asarray(P_['ruwe2_d'], float))
            self.v[nm] = dict(sE=self.sE[nm][r], sB=self.sB[nm][r], e=(self.sE[nm]/self.sB[nm])[r], a=self.asym[nm][r], ruwe=two(b, 'ruwe')[r].max(1), xs=two(b, 'astrometric_excess_noise_sig')[r].max(1),
                              ipd=two(b, 'ipd_frac_multi_peak')[r].max(1), vis=two(b, 'visibility_periods_used')[r].min(1), ruwe4=ru, gb=G.min(1), gf=G.max(1), dist=f['dist_pc'], theta=f['theta_arcsec'],
                              more=np.stack([np.log(f['dist_pc']), np.log(f['mtot']), G.max(1), np.log(f['s_kau']), ru], 1))
        log(f'the cache against the loaders: source ids, EDR3 proper-motion errors, parallaxes and G of {sum(len(self.row[nm]) for nm in NAMES)} clean pairs are equal exactly')
        self.cut = self.v['p1']['ruwe4'].max()
        self.com = {nm: self.v[nm]['ruwe4'] <= self.cut for nm in NAMES}
        self.sb = {nm: L.q.S[nm].sb for nm in NAMES}
        self.A = {nm: L.cls[nm] == 0 for nm in NAMES}
        self.pos = {nm: L.q.S[nm].pos for nm in NAMES}
        hi, lo = (self.v[nm]['sB'][self.com[nm] & (self.sb[nm] == 0) & (self.c[nm] != FAR)] for nm in NAMES)
        self.lim = np.percentile(hi, 5), np.percentile(lo, 95)
        x = np.concatenate([hi, lo])
        self.edge = np.percentile(x[(x >= self.lim[0]) & (x <= self.lim[1])], 12.5*np.arange(1, 8))
        self.band = {nm: np.where((self.v[nm]['sB'] >= self.lim[0]) & (self.v[nm]['sB'] <= self.lim[1]) & (self.c[nm] != FAR), np.searchsorted(self.edge, self.v[nm]['sB'], side='right'), -1) for nm in NAMES}
        self.ed3, self.third = {}, {}
        for nm in NAMES:
            for p in PROPS + ('e own',):
                k, own = p.split()[0], p == 'e own'
                m = (self.sb[nm] == 0) & (self.com[nm] | own)
                self.ed3[nm, p] = np.percentile(self.v[nm][k][m], (100/3, 200/3))
                self.third[nm, p] = np.where(self.com[nm] | own, np.searchsorted(self.ed3[nm, p], self.v[nm][k], side='left'), -1)

    def mask(self, nm, s, z, cut='com', cls=None):
        p = self.pos[nm][s]
        m = np.ones(len(p), bool) if z == 'all' else self.A[nm][p].copy()
        if cut == 'com':
            m &= self.com[nm][p]
        if cls is not None:
            m &= np.isin(self.c[nm][p], cls)
        return m


# ------------------------------------------------------------------ weighted numbers
def lev(s, a=0, r=2):
    """level from sums of the columns of `arrays`"""
    with np.errstate(divide='ignore', invalid='ignore'):
        return s[..., a]/s[..., 1]/(s[..., r]/s[..., 3])


def arrays(w, form, trims=(2.0, FAST)):
    """(sample, bin, trim) -> (pairs, 8): q, kept, reference c, its weight; along, across of the sky; along, across of the reference (trim 2)"""
    A = {}
    for nm in NAMES:
        for s in B3:
            V = w.L.vals(nm, s, form[nm])
            A[nm, s, 2.0] = np.stack([LAM*V[:, 0] + MU*V[:, 1], V[:, 2], LAM*V[:, 3] + MU*V[:, 4], V[:, 5], V[:, 0], V[:, 1], V[:, 3], V[:, 4]], 1)
            if FAST in trims:
                x = w.tcols(nm, s, form[nm], FAST)[:, :4]
                A[nm, s, FAST] = np.concatenate([x, np.zeros_like(x)], 1)
    return A


class Job:
    """pairs `ia` of (sample, bin) weighted to the composition of the pairs `ib` of another set"""
    def __init__(self, E, src, ma, tgt, mb, Za, Zb, trim=2.0):
        self.E, self.src, self.tgt, self.trim = E, src, tgt, trim
        self.ia, self.ib = np.nonzero(ma)[0], np.nonzero(mb)[0]
        self.Za, self.Zb, self.mem = Za[self.ia], Zb[self.ib], {}
        self.n, self.nt, self.on, self.why = len(self.ia), len(self.ib), True, ''

    def point(self, A):
        """(sums weighted, sums of the target, weights) or None"""
        a, b = A[self.src + (self.trim,)][self.ia], A[self.tgt + (self.trim,)][self.ib]
        if min(self.n, self.nt) < 30:
            return None
        r = b[:, 2]
        w = WG.balance(self.Za, a[:, 2], r @ self.Zb/r.sum(), mem=self.mem)
        return None if w is None else (w @ a, b.sum(0), w)

    def W(self, C, side, i):
        nm, s = side
        return C[nm][:, cp.asarray(self.E.pos[nm][s][i])].astype(cp.float64)

    def boot(self, A, C):
        """the two sums of the resamples, weights solved again; rows without weights are nan"""
        a, b = A[self.src + (self.trim,)][self.ia], A[self.tgt + (self.trim,)][self.ib]
        t = cp.asnumpy(self.W(C, self.tgt, self.ib) @ cp.asarray(np.concatenate([b, b[:, 2:3]*self.Zb], 1)))
        w, ok = WG.balance(self.Za, a[:, 2], t[:, 8:]/t[:, 2:3], self.W(C, self.src, self.ia))
        if w is None:
            return np.full((len(t), 8), np.nan), t[:, :8]
        s = cp.asnumpy(w @ cp.asarray(a))
        s[~ok] = np.nan
        return s, t[:, :8]


def props(nm):
    return PROPS + (('e own',) if nm == 'wb5' else ())


def build(E):
    """all weighted numbers of C1 to C3"""
    w, JB = E.w, {}
    Z7 = {(nm, s): w.X[nm][E.pos[nm][s]][:, 1:] for nm in NAMES for s in B3}
    ZB = {k: np.concatenate([z, np.eye(8)[np.maximum(E.band[k[0]][E.pos[k[0]][k[1]]], 0)][:, 1:]], 1) for k, z in Z7.items()}
    ZW = {k: np.concatenate([z, E.v[k[0]]['more'][E.pos[k[0]][k[1]]]], 1) for k, z in Z7.items()}
    for z in SETS:
        for s in B3:
            a, b = ('wb5', s), ('p1', s)
            inb = {nm: E.band[nm][E.pos[nm][s]] >= 0 for nm in NAMES}
            for v in VTXT:
                c = 'own' if v == 'own' else 'com'
                JB['kappa', z, v, s] = Job(E, a, E.mask('wb5', s, z, c, (ABOVE, BELOW)) & inb['wb5'], b, E.mask('p1', s, z, c) & inb['p1'], ZB[a], ZB[b], FAST if v == 'slow' else 2.0)
            for c in CLS:
                for v, Z in (('7', Z7), ('w', ZW)):
                    JB['rho', z, c, v, s] = Job(E, a, E.mask('wb5', s, z, 'com', CLS[c]), b, E.mask('p1', s, z), Z[a], Z[b])
        for nm in NAMES:
            for s in (0, 1):
                for p in props(nm):
                    m, h = E.mask(nm, s, z, 'own' if p == 'e own' else 'com'), E.third[nm, p][E.pos[nm][s]]
                    for i in range(3):
                        JB['third', nm, z, p, s, i] = Job(E, (nm, s), m & (h == i), (nm, s), m, Z7[nm, s], Z7[nm, s])
    return JB


def static(JB, A):
    """which numbers are formed: photometry and the two-part form alone. Returns the weights of the point"""
    out = {}
    for k, j in JB.items():
        p = j.point(A)
        need = {'kappa': NKAP, 'rho': NRHO, 'third': NEFF}[k[0]]
        if p is None:
            j.on, j.why, j.ne, j.big = False, 'no weights exist', np.nan, np.nan
            continue
        x = p[2]
        j.ne, j.big = x.sum()**2/(x @ x), x.max()/x.sum()
        out[k] = x
        lo = min(j.ne, j.nt) if k[0] == 'kappa' else j.ne
        if lo < need:
            j.on, j.why = False, f'effective number {lo:.0f} below {need}'
        elif k[0] == 'rho' and j.big > BIG:
            j.on, j.why = False, f'one pair holds {j.big:.3f} of the weight'
    return out


def numbers(JB, S):
    """numbers from the sums per job (point or resamples)"""
    out = {}
    for k, (a, b) in S.items():
        if k[0] == 'third':
            if k[5] == 0 and k[:5] + (2,) in S:
                out[('con',) + k[1:5]] = np.log(lev(S[k[:5] + (2,)][0])/lev(a))
            continue
        out[k] = lev(a)/lev(b)
        if k[0] == 'kappa' and k[2] == 'com':
            out['along', k[1], k[3]], out['across', k[1], k[3]] = lev(a, 4, 6)/lev(b, 4, 6), lev(a, 5, 7)/lev(b, 5, 7)
        if k[0] == 'kappa' and k[3] == 1 and k[:3] + (0,) in S:
            x = S[k[:3] + (0,)]
            out['D', k[1], k[2]] = np.log(lev(a)/lev(b)) - np.log(lev(x[0])/lev(x[1]))
        if k[0] == 'rho' and k[2] == 'all' and k[3] == '7' and k[4] < 2:
            out['inv', k[1], k[4]] = 1/out[k]
    return out


def parents(n):
    """jobs a number needs"""
    if n[0] == 'con':
        return [('third',) + n[1:] + (i,) for i in (0, 2)]
    if n[0] == 'D':
        return [('kappa',) + n[1:] + (s,) for s in (0, 1)]
    if n[0] == 'inv':
        return [('rho', n[1], 'all', '7', n[2])]
    if n[0] in ('along', 'across'):
        return [('kappa', n[1], 'com', n[2])]
    return [n]


def allnumbers():
    out = []
    for z in SETS:
        for v in VTXT:
            out += [('kappa', z, v, s) for s in B3] + [('D', z, v)]
        out += [(t, z, s) for t in ('along', 'across') for s in B3]
        out += [('rho', z, c, v, s) for c in CLS for v in '7w' for s in B3] + [('inv', z, s) for s in (0, 1)]
        out += [('con', nm, z, p, s) for nm in NAMES for p in props(nm) for s in (0, 1)]
    return out


def name(n):
    t, z = n[0], STXT[n[2] if n[0] in ('con', 'third') else n[1]]
    if t == 'kappa':
        return f'kappa {BINS[n[3]]}, {z}, {VTXT[n[2]]}'
    if t == 'D':
        return f'D, {z}, {VTXT[n[2]]}'
    if t in ('along', 'across'):
        return f'kappa {t} the line, {BINS[n[2]]}, {z}'
    if t == 'rho':
        return f'{"rho" if n[3] == "7" else "wider rho"} {BINS[n[4]]}, {z}, {CTXT[n[2]]}'
    if t == 'inv':
        return f'1/rho {BINS[n[2]]}, {z}'
    if t == 'third':
        return f'third {n[5] + 1} of {PTXT[n[3]]}, {SHORT[n[1]]}, {BINS[n[4]]}, {z}'
    return f'contrast in {PTXT[n[3]]}, {SHORT[n[1]]}, {BINS[n[4]]}, {z}'


def zero(n):
    """value of a number without any difference"""
    return 0.0 if n[0] in ('D', 'con') else 1.0


def marked_b(n):
    return n[0] in ('kappa', 'along', 'across', 'inv') or n[0] == 'rho' and n[3] == '7'


def judge(v, m, sd, lo, hi):
    """(distance in scatters, +1 above, -1 below, 0 not resolved)"""
    z = (v - m)/sd
    return z, 1 if z > 2 and lo > m else -1 if z < -2 and hi < m else 0


SIDES = {'low': ('p1', None), 'high': ('wb5', (ABOVE, BELOW)), 'far': ('wb5', (FAR,)), 'test': ('wb5', None)}      # plain levels and shares of fast pairs


# ------------------------------------------------------------------ C4
POOLS = {'P': (), 'N': (BELOW,), 'S': (ABOVE, BELOW)}
PNAME = {'P': 'the paper\'s pairs alone', 'N': 'with the pairs removed for an excess of error', 'S': 'with every pair of the shared range'}
C4COL = ('level 0.2-2 kAU', 'level 2-6 kAU', 'level 6-20 kAU', 'Gamma 2-6 kAU', 'Gamma 6-20 kAU', 'Gamma_bal 2-6 kAU', 'Gamma_bal 6-20 kAU')


class Undo:
    """the paper's clean pairs with pairs of the test's sample returned, as one set"""
    def __init__(self, E):
        self.E, self.i, self.Z, self.mem = E, {}, {}, {}
        for z in SETS:
            for st, c in POOLS.items():
                for s in B3:
                    y = [('p1', np.nonzero(E.mask('p1', s, z))[0])] + ([('wb5', np.nonzero(E.mask('wb5', s, z, 'com', c))[0])] if c else [])
                    self.i[z, st, s] = y
                    self.Z[z, st, s] = np.concatenate([E.w.X[nm][E.pos[nm][s][i]][:, 1:] for nm, i in y])

    def mat(self, A, z, st, s, T):
        return np.concatenate([A[nm, s, T][i] for nm, i in self.i[z, st, s]])

    def W(self, C, z, st, s):
        return cp.concatenate([C[nm][:, cp.asarray(self.E.pos[nm][s][i])] for nm, i in self.i[z, st, s]], 1).astype(cp.float64)

    def point(self, A, z, st, T=2.0):
        """levels of the three bins, Gamma, Gamma_bal at 2-6 and 6-20 kAU, effective numbers of the two balances"""
        Y = [self.mat(A, z, st, s, T) for s in B3]
        lv = [lev(y.sum(0)) for y in Y]
        out = lv + [np.sqrt(lv[b]/lv[0]) for b in (1, 2)]
        ne = []
        for b in (1, 2):
            x = Y[b][:, 2]
            w = WG.balance(self.Z[z, st, 0], Y[0][:, 2], x @ self.Z[z, st, b]/x.sum(), mem=self.mem.setdefault((z, st, T, b), {}))
            out.append(np.nan if w is None else np.sqrt(lv[b]/lev(w @ Y[0])))
            ne.append(np.nan if w is None else w.sum()**2/(w @ w))
        return np.array(out + ne)

    def boot(self, A, C, z, st, T=2.0, bins=(1, 2)):
        """(resamples, 7); a bin not asked for is nan"""
        S = []
        for s in B3:
            y = self.mat(A, z, st, s, T)
            S.append(cp.asnumpy(self.W(C, z, st, s) @ cp.asarray(np.concatenate([y, y[:, 2:3]*self.Z[z, st, s]], 1))))
        lv = [lev(x) for x in S]
        out = np.full((len(lv[0]), 7), np.nan)
        out[:, :3] = np.stack(lv, 1)
        Y = self.mat(A, z, st, 0, T)
        for b in bins:
            out[:, 2 + b] = np.sqrt(lv[b]/lv[0])
            w, ok = WG.balance(self.Z[z, st, 0], Y[:, 2], S[b][:, 8:]/S[b][:, 2:3], self.W(C, z, st, 0))
            if w is not None:
                out[:, 4 + b] = np.where(ok, np.sqrt(lv[b]/lev(cp.asnumpy(w @ cp.asarray(Y)))), np.nan)
        return out


def read_change(lo, hi):
    """R5, the change: (sentence, name of a gated sentence or None)"""
    if hi < -TOL:
        return SENT['R5 lowers'], 'R5 lowers'
    if lo > TOL:
        return SENT['R5 raises'], 'R5 raises'
    if lo >= -TOL and hi <= TOL:
        return '"returning the pairs that the cut removed for an excess of error does not move the paper\'s value at 2 to 6 kAU"', 'does not move'
    return '"the change is not resolved"', None


def read_value(v, m, sd):
    """R5, Gamma_bal of the set, rule of step W"""
    z = (v - m)/sd
    n = None if abs(z) <= 2 else 'R5 excess' if z > 0 else 'R5 deficit'
    return z, SENT[n] if n else '"it does not differ from the Newtonian value"', n


# ------------------------------------------------------------------ C0
def czero(E, JB, wt, A, log):
    v = E.v
    med = (('sE', 'sigma_E', '.4f'), ('sB', 'sigma_B', '.4f'), ('e', 'e', '.3f'), ('a', 'asymmetry a', '.3f'), ('ruwe', 'ruwe EDR3', '.3f'), ('xs', 'excess-noise sig.', '.2f'), ('ipd', 'multi-peak', '.0f'),
           ('vis', 'visibility periods', '.0f'), ('ruwe4', 'ruwe DR4', '.3f'), ('gf', 'G fainter', '.2f'), ('dist', 'distance pc', '.0f'))
    log('')
    log('C0. THE PAIRS AND THEIR EDR3 ERRORS, before any velocity')
    f = E.med['pmra_error']
    log(f'  running median: {sum(f.n[0])} stars of all listed pairs, 40 parts of {f.n[0].min()} to {f.n[0].max()}; median G of the first and last part {f.c[0][0]:.2f}, {f.c[0][-1]:.2f}; median pmra error {np.exp(f.m[0][0]):.4f}, {np.exp(f.m[0][-1]):.4f}, '
        f'least {np.exp(f.m[0].min()):.4f} mas/yr; slope of ln error per mag beyond the ends {np.diff(f.m[0])[0]/np.diff(f.c[0])[0]:+.3f}, {np.diff(f.m[0])[-1]/np.diff(f.c[0])[-1]:+.3f}')
    g = np.concatenate([two(E.B[nm], 'phot_g_mean_mag').ravel() for nm in NAMES])
    x = np.concatenate([two(E.B[nm], 'pmra_error').ravel() for nm in NAMES])/f(g)
    q = [g < f.c[0][0], (g >= f.c[0][0]) & (g < f.edge[0]), (g >= f.edge[-1]) & (g <= f.c[0][-1]), g > f.c[0][-1]]
    log('  star error over baseline, median: before the first median G, rest of the first part, last part up to its median G, beyond it: ' + ', '.join(f'{np.median(x[i]):.3f} ({i.sum()})' for i in q) + f'; G {g.min():.2f} to {g.max():.2f}')
    log(f'  common clean cut: larger DR4 ruwe up to {E.cut:.6f}; clean pairs of the test\'s sample inside it {int(E.com["wb5"].sum())} of {len(E.com["wb5"])}, of the paper\'s {int(E.com["p1"].sum())} of {len(E.com["p1"])}')
    log(f'  medians, common clean cut: count (count with own clean cut); {", ".join(t for _, t, _ in med)}')
    rows = [('paper (low side)', 'p1', None)] + [(CTXT[c], 'wb5', CLS[c]) for c in ('all', 'far', 'above', 'below')] + [('test, high side', 'wb5', (ABOVE, BELOW))]
    for z in SETS:
        for t, nm, c in rows:
            for s in range(4):
                i = E.pos[nm][s][E.mask(nm, s, z, 'com', c)]
                n = len(i)
                log(f'    {STXT[z]}, {t}, {BINS[s]}: {n} ({int(E.mask(nm, s, z, "own", c).sum())})' + ('' if n < 10 else '; ' + ', '.join(f'{np.median(v[nm][k][i]):{a}}' for k, _, a in med)))
    far = (E.cl['wb5'] == FAR) & (E.sE['wb5'] < CUTV)
    k = (E.c['wb5'] == FAR) & (v['wb5']['sE'] < CUTV)
    log(f'  far pairs with sigma_E below {CUTV} km/s: {int(far.sum())} of {int((E.cl["wb5"] == FAR).sum())} listed; clean by bin, own cut (common cut): ' + ' | '.join(f'{int(k[E.sb["wb5"] == s].sum())} ({int((k & E.com["wb5"])[E.sb["wb5"] == s].sum())})' for s in range(4)))
    log('  counts of the shared-range classes, baseline above | below the cut, by the way the running median is formed: all listed; clean, common cut, by bin; share of the clean pairs whose class is that of 40 parts')
    r = E.row['wb5']
    for t, kw in (('40 parts', {}), ('20 parts', dict(parts=20)), ('80 parts', dict(parts=80)), ('40 parts by quarters of visibility periods', dict(vis=True))):
        sb = baseline(E.B, **kw)[0]
        c = classes(E.B['wb5'], 'wb5', E.sE['wb5'], sb['wb5'])
        cc, m = c[r], E.com['wb5'] & (E.c['wb5'] != FAR)
        log(f'    {t}: {int(np.sum(c == ABOVE))} | {int(np.sum(c == BELOW))}; ' + ', '.join(f'{BINS[s]} {int(np.sum(m & (cc == ABOVE) & (E.sb["wb5"] == s)))} | {int(np.sum(m & (cc == BELOW) & (E.sb["wb5"] == s)))}' for s in range(4))
            + f'; {np.mean(cc[m] == E.c["wb5"][m]):.4f}; the paper\'s listed pairs with sigma_B of {CUTV} or more {int(np.sum(sb["p1"] >= CUTV))}')
    log(f'  bands of sigma_B: overlap interval {E.lim[0]:.5f} to {E.lim[1]:.5f} km/s; inner edges {", ".join(f"{x:.5f}" for x in E.edge)}')
    for z in SETS:
        for cut in ('com', 'own'):
            for s in B3:
                y = []
                for t, nm, c in (('high', 'wb5', (ABOVE, BELOW)), ('low', 'p1', None)):
                    b = E.band[nm][E.pos[nm][s]][E.mask(nm, s, z, cut, c)]
                    y.append(f'{t} {" ".join(str(int(np.sum(b == i))) for i in range(8))} ({int(np.sum(b >= 0))} of {len(b)}, {np.mean(b >= 0):.3f})')
                log(f'    {STXT[z]}, {VTXT[cut]}, {BINS[s]}: ' + '; '.join(y))
    for nm in NAMES:
        log(f'  edges of the thirds, {SHORT[nm]}: ' + '; '.join(f'{PTXT[p]} {E.ed3[nm, p][0]:.4f}, {E.ed3[nm, p][1]:.4f}, medians of the thirds ' + ', '.join(f'{np.median(v[nm][p.split()[0]][(E.third[nm, p] == i) & (E.sb[nm] == 0)]):.3f}' for i in range(3)) for p in props(nm)))
    log('  every weighted number (two-part form of the reference): pairs weighted -> target; effective number; largest share of one pair; weighted mean minus the target\'s in units of the target\'s spread: distance, G brighter, G fainter, angular separation, DR4 ruwe')
    for k, j in JB.items():
        y = f'    {name(k)}: {j.n} -> {j.nt}'
        if k in wt:
            a, b = A[j.src + (j.trim,)][j.ia, 2]*wt[k], A[j.tgt + (j.trim,)][j.ib, 2]
            d = []
            for p in ('dist', 'gb', 'gf', 'theta', 'ruwe4'):
                x, t = v[j.src[0]][p][E.pos[j.src[0]][j.src[1]][j.ia]], v[j.tgt[0]][p][E.pos[j.tgt[0]][j.tgt[1]][j.ib]]
                m = b @ t/b.sum()
                d.append((a @ x/a.sum() - m)/np.sqrt(b @ (t - m)**2/b.sum()))
            y += f'; {j.ne:.0f}; {j.big:.4f}; ' + ', '.join(f'{x:+.2f}' for x in d)
        log(y + ('' if j.on else f' => NOT FORMED ({j.why})'))


# ------------------------------------------------------------------ set-up
def setup(log):
    D, q, sim, JQ, F, H, L, w = WG.setup(log)
    return q, sim, JQ, F, w, Errs(w, log)


def photometric(w, trims=(2.0, FAST)):
    """arrays with the two-part form and the sky replaced by the reference (no velocity)"""
    A = {}
    for nm in NAMES:
        for s in B3:
            for t in trims:
                x = w.tref(nm, s, JN.REFTWO[s], t)
                c = LAM*x[:, 0] + MU*x[:, 1]
                A[nm, s, t] = np.stack([c, x[:, 2], c, x[:, 2], x[:, 0], x[:, 1], x[:, 0], x[:, 1]], 1)
    return A


# ------------------------------------------------------------------ skies of (p)
def one_round(Q, sim, rng, f, dist, pool=None, m=4):
    """m draws per pair: (v~, angle, passed the catalogue's cut, moved, kick in km/s (..., 2), its angular size)"""
    idx = sim.samp.sample(Q['sb'], None, m, rng)
    uO, uE = WXR.observe(Q, sim.B, idx, rng, 1.0, 35.0)
    n = len(idx)
    if pool is None:
        kv = WXR.kicks(WXR.KICK_MAIN, (n, m), np.ones(n), rng)
        on = rng.random((n, m)) < f
    else:
        kv = pool[rng.integers(0, len(pool), (n, m))]
        on = np.ones((n, m), bool)
    k = kv/Q['vc'][:, None, None]*on[..., None]
    uO, uE = uO + k, uE + k
    v, g = WXR.vt_gam(uO)
    return v, g, WXR.passes(Q, uE), on, kv, np.hypot(kv[..., 0], kv[..., 1])/(K474*dist[:, None]/1000)


def fill(Q, sim, rng, f, dist, x=None, prob=0.0, pool=None):
    """one accepted draw per pair; x, prob: the purge. (v~, angle, first round's counts, refused kicks, refused per accepted draw)"""
    n = len(dist)
    v, g, todo, first = np.empty(n), np.empty(n), np.arange(n), None
    for _ in range(60):
        a, b, ok, on, kv, mu = one_round(dict(WXR.qsub(Q, todo), n=len(todo)), sim, rng, f, dist[todo], pool)
        out = (on & (mu > x) & (rng.random(on.shape) < prob)) if x is not None else np.zeros(on.shape, bool)
        if first is None:
            first = np.array([on.sum(), (on & ~ok).sum(), (on & ok & (a > 2)).sum(), (on & ok & out).sum()], float), kv[ok & out], (ok & out).sum()/max((ok & ~out).sum(), 1)
        good = ok & ~out
        j, r = np.argmax(good, 1), np.arange(len(todo))
        v[todo], g[todo] = a[r, j], b[r, j]
        todo = todo[~good.any(1)]
        if len(todo) == 0:
            break
    return (v, g) + first


def purge(E, sim, q, i, f, x, prob, into=False):
    """sets a sky of (p); returns the counts of moved draws: {side: (4 bins, 4)}, share of high-side pairs with a refused kick"""
    lost = {k: np.zeros((4, 4)) for k in ('low', 'high', 'far')}
    share = np.zeros(4)
    for nm in NAMES:
        q.S[nm].ln, q.S[nm].gam = np.empty(q.S[nm].n), np.empty(q.S[nm].n)
    for s in range(4):
        rng = np.random.default_rng([9700, i, s])
        sim.samp.cur = ('m', FM.code(*TWO[s]))

        def go(nm, rows, **kw):
            y = fill(dict(WXR.qsub(sim.Q[nm], rows), n=len(rows)), sim, rng, f, E.v[nm]['dist'][rows], **kw)
            q.S[nm].ln[rows], q.S[nm].gam[rows] = np.log(y[0]), y[1]
            return y
        p, h = E.pos['p1'][s], E.pos['wb5'][s]
        y = go('p1', p, x=x, prob=prob)
        lost['low'][s] = y[2]
        far = E.c['wb5'][h] == FAR
        hi, fa = h[~far], h[far]
        may = E.c['wb5'][hi] == BELOW if into else np.ones(len(hi), bool)
        share[s] = min(1.0, y[4]*len(p)/may.sum()) if len(y[3]) else 0.0
        add = may & (rng.random(len(hi)) < share[s])
        lost['high'][s] = go('wb5', hi[~add])[2]
        if add.any():
            go('wb5', hi[add], pool=y[3])
        lost['far'][s] = go('wb5', fa)[2]
        sim.samp.cur = None
    return lost, share


# ------------------------------------------------------------------ selftest
def selftest(args, log):
    res = []

    def ck(ok, txt):
        res.append(bool(ok))
        log(f'  [{"PASS" if ok else "FAIL"}] {txt}')
    rng = np.random.default_rng(41)
    q, sim, JQ, F, w, E = setup(log)
    log('(i) the cut statistic and the lists')
    B = E.B
    px = {nm: two(B[nm], 'parallax') for nm in NAMES}
    a = (px['p1'] > PLX).all(1) & (E.sE['p1'] < CUTV)
    ck(a.all(), f'the paper\'s list: {int(a.sum())} of {len(a)} pairs have both parallaxes above 5 mas and sigma_E < 0.03 (largest {E.sE["p1"].max():.6f}); exceptions {int((~a).sum())}')
    sh = (px['wb5'] > PLX).all(1)
    ck(np.all(E.sE['wb5'][sh] >= CUTV) and sh.sum() == 27007 and (~sh).sum() == 11765, f'the test\'s list: {int(sh.sum())} pairs with both parallaxes above 5 mas, all with sigma_E >= 0.03 (least {E.sE["wb5"][sh].min():.6f}), '
       f'exceptions {int(np.sum(E.sE["wb5"][sh] < CUTV))}; {int((~sh).sum())} with a star at 4 to 5 mas')
    L_ = [x for x in open(os.path.join(DATA, 'dr4_t3b_sample_candidates_v4.csv'), encoding='utf8') if not x.startswith('#')]
    h = L_[0].strip().split(',')
    c = np.array([[y[h.index('catalogue_row')], y[h.index('sigv_edr3_kms')]] for y in (x.strip().split(',') for x in L_[1:])], float)
    d = np.max(np.abs(c[:, 1] - E.sE['wb5']))
    ck(np.array_equal(c[:, 0].astype(int), B['wb5']['catalogue_row']) and d < 1e-4, f'sigma_E == column sigv_edr3_kms of the list, largest difference {d:.1e} km/s')
    e = max(np.max(np.abs(np.interp(two(B[nm], 'phot_g_mean_mag')[E.row[nm]] + 5*np.log10(px[nm][E.row[nm]]) - 10, P.MG_T, P.MS_T) - w.H.mass[nm])) for nm in NAMES)
    ck(e < 1e-5, f'one function of G and parallax gives the photometric masses of both samples, largest difference {e:.0e}')
    ck(E.com['p1'].all() and abs(E.cut - 1.0540) < 5e-4, f'the common clean cut {E.cut:.6f} keeps every clean pair of the paper')
    log('(ii) the running median, the asymmetry')
    g = np.sort(rng.uniform(6, 19, 40000))
    y = np.exp(0.3*(g - 12))
    m = Median(g, y*np.exp(rng.normal(0, 0.1, len(g))))
    d = np.max(np.abs(np.log(m(g)/y)))
    ck(d < 0.05 and all(x == 1000 for x in m.n[0]), f'made-up errors that grow with G: found again within {d:.3f} in ln, ends included; 40 equal parts')
    vis = rng.integers(10, 30, len(g)).astype(float)
    m = Median(g, y*20/vis, vis=vis)
    d = np.std(np.log(m(g, vis)/(y*20/vis)))
    ck(d < 0.12, f'with a second dependence on the visibility periods: scatter left {d:.3f} against {np.std(np.log(vis)):.3f}')
    i = 4321
    b = [[float(E.med[k](np.array([float(B['wb5']['phot_g_mean_mag' + j][i])]))[0]) for k in ('pmra_error', 'pmdec_error')] for j in '12']
    x = [np.hypot(float(B['wb5']['pmra_error' + j][i]), float(B['wb5']['pmdec_error' + j][i]))/np.hypot(*b[int(j) - 1]) for j in '12']
    ck(abs(max(x)/min(x) - E.asym['wb5'][i]) < 1e-12 and min(E.asym[nm].min() for nm in NAMES) >= 1, f'a of one pair by hand == the program ({E.asym["wb5"][i]:.4f}); never below 1')
    log('(iii) weights')
    JB = build(E)
    A0 = photometric(w)
    static(JB, A0)
    on = [k for k in JB if JB[k].on]
    th = np.array([0.9, 1.0, 1.1, 1.2, 1.3, -0.2, 0.05])
    e, eb, e1, raw = 0.0, 0.0, 0.0, []
    for k in on:
        j = JB[k]
        A = {}
        for side in {j.src, j.tgt}:
            nm, s = side
            y = A0[side + (j.trim,)].copy()
            y[:, 0] = y[:, 2]*(w.X[nm][E.pos[nm][s]] @ th)
            A[side + (j.trim,)] = y
        s_, t_, x = j.point(A)
        e = max(e, abs(lev(s_)/lev(t_) - 1))
        if k[0] == 'kappa':
            a, b = A[j.src + (j.trim,)][j.ia, 2]*x, A[j.tgt + (j.trim,)][j.ib, 2]
            u, v = (np.bincount(E.band[z[0]][E.pos[z[0]][z[1]][i]], r, 8)/r.sum() for z, i, r in ((j.src, j.ia, a), (j.tgt, j.ib, b)))
            eb = max(eb, np.max(np.abs(u - v)))
        if k[0] != 'third':
            A[j.src + (j.trim,)][:, 0] *= 1.13
            s_, t_, _ = j.point(A)
            e1 = max(e1, abs(lev(s_)/lev(t_) - 1.13))
            if k[1] == 'A' and k[-1] == 0 and k[2] in ('com', 'all'):
                raw.append(f'{name(k)} {lev(A[j.src + (j.trim,)][j.ia].sum(0))/1.13/lev(t_):.4f}')
    ck(e < 1e-7, f'made-up pairs with a mass error by kind of star: all {len(on)} weighted sets have the level of their target within {e:.0e}; unweighted: ' + ', '.join(raw))
    ck(e1 < 1e-7, f'a factor 1.13 on one side comes back in every kappa and rho within {e1:.0e}')
    ck(eb < 1e-8, f'the weighted high side has the low side\'s distribution over the eight bands (c-weighted), largest difference {eb:.0e}')
    n_ = {k[0]: [sum(1 for x in JB if x[0] == k[0] and JB[x].on), sum(1 for x in JB if x[0] == k[0])] for k in JB}
    ck(all(JB[p].on for r in ('R3', 'R4', 'R4 close') for p in parents(READS[r][0]('A'))), 'the numbers of R3 and R4 can be formed on the real photometry; formed ' + ', '.join(f'{k} {a} of {b}' for k, (a, b) in n_.items()))
    for r in ('R1', 'R2'):
        bad = [f'{name(p)}: {JB[p].why}' for p in parents(READS[r][0]('A')) if not JB[p].on]
        log(f'      {r} by the rule of the plan: ' + ('NOT FORMED, no sentence on the sky (' + '; '.join(bad) + ')' if bad else 'formed'))
    for k, j in JB.items():
        log(f'      {name(k)}: effective number {j.ne:.0f} of {j.n}, largest share {j.big:.4f}, target {j.nt}' + ('' if j.on else f' => NOT FORMED ({j.why})'))
    log('(iv) resamples')
    P.put(sim, q, 9900, 3, TWO)
    JQ.sky()
    C2 = FM.gpu_counts(M.Counts(200), q)
    form = P.fitted(F, C2)
    A = arrays(w, form)
    e = 0.0
    for k in (('kappa', 'A', 'com', 0), ('kappa', 'all', 'slow', 0), ('rho', 'A', 'all', '7', 1), ('third', 'wb5', 'A', 'e', 0, 2)):
        j = JB[k]
        if not j.on:
            continue
        s_, t_ = j.boot(A, C2)
        for b in (0, 77, 199):
            ia, ib = (np.repeat(i, cp.asnumpy(C2[z[0]][b])[E.pos[z[0]][z[1]][i]].astype(int)) for z, i in ((j.src, j.ia), (j.tgt, j.ib)))
            Za, Zb = (np.zeros((len(E.pos[z[0]][z[1]]), Z.shape[1])) for z, Z in ((j.src, j.Za), (j.tgt, j.Zb)))
            Za[j.ia], Zb[j.ib] = j.Za, j.Zb
            d = Job.__new__(Job)
            d.__dict__.update(j.__dict__, ia=ia, ib=ib, Za=Za[ia], Zb=Zb[ib], n=len(ia), nt=len(ib), mem={})
            x = d.point(A)
            e = max(e, abs(lev(s_[b])/lev(t_[b]) - lev(x[0])/lev(x[1])))
    ck(e < 1e-7, f'a resample == the balance of the list of the drawn pairs, largest difference {e:.0e}')
    e = 0.0
    for nm in NAMES:
        for s in B3:
            V = w.cols(nm, s, w.L.vals(nm, s, form[nm]))
            e = max(e, np.max(np.abs(V[:, :4] - A[nm, s, 2.0][:, :4])))
            y = A[nm, s, 2.0].sum(0)
            e = max(e, abs((LAM*y[4] + MU*y[5])/y[1] - y[0]/y[1]))
    ck(e < 1e-9, f'sums of a pair == step W; the two terms add up to q, largest difference {e:.0e}')
    log('(iv b) C4')
    UD = Undo(E)
    e, k = np.zeros(3), 'p1'
    for z in SETS:
        Bk = {s: w.cols(k, s, w.L.vals(k, s, form[k])) for s in B3}
        mk = {s: w.L.cat(k, s, w.H.cls) == 0 if z == 'A' else np.ones(len(Bk[s]), bool) for s in B3}
        x, xb = UD.point(A, z, 'P'), UD.boot(A, C2, z, 'P')
        for b in (1, 2):
            a = Bk[b], Bk[0], w.Z(k, b), w.Z(k, 0), mk[b], mk[0]
            e[0] = max(e[0], abs(x[4 + b] - w.bal(*a)[0]), np.max(np.abs(xb[:, 4 + b] - w.bal_boot(k, b, *a, C2))))
        w.Wc.clear()
        yb = UD.boot(A, C2, z, 'N')
        for j in (0, 199):
            F1 = Undo.__new__(Undo)
            F1.E, F1.mem, F1.i, F1.Z = E, {}, {}, {}
            for s in B3:
                F1.i[z, 'N', s] = [(nm, np.repeat(i, cp.asnumpy(C2[nm][j])[E.pos[nm][s][i]].astype(int))) for nm, i in UD.i[z, 'N', s]]
                F1.Z[z, 'N', s] = np.concatenate([w.X[nm][E.pos[nm][s][i]][:, 1:] for nm, i in F1.i[z, 'N', s]])
            e[1] = max(e[1], np.max(np.abs(F1.point(A, z, 'N')[:7] - yb[j])))
        G_ = {(nm, s, 2.0): A0[nm, s, 2.0].copy() for nm in NAMES for s in B3}
        for (nm, s, _), y in G_.items():
            y[:, 0] = y[:, 2]*(w.X[nm][E.pos[nm][s]] @ th)
        e[2] = max(e[2], max(np.max(np.abs(UD.point(G_, z, st)[5:7] - 1)) for st in POOLS))
    ck(e[0] < 1e-9, f'the paper\'s pairs alone: Gamma_bal, point and resamples == step W, largest difference {e[0]:.0e}')
    ck(e[1] < 1e-7, f'with the pairs returned: a resample == the list of the drawn pairs of both samples, largest difference {e[1]:.0e}')
    ck(e[2] < 1e-7, f'a mass error by kind of star cancels in Gamma_bal of every set, largest difference {e[2]:.0e}')
    ck([len(UD.i['A', 'N', s][1][1]) for s in B3] == [211, 111, 62], 'pairs returned, class A: 211, 111, 62')
    ck([read_change(*x)[1] for x in ((-0.05, -0.011), (0.011, 0.02), (-0.01, 0.01), (-0.02, 0.0))] == ['R5 lowers', 'R5 raises', 'does not move', None]
       and [read_value(x, 1.0, 0.01)[2] for x in (1.03, 1.01, 0.97)] == ['R5 excess', None, 'R5 deficit'], 'R5: the sentences at their thresholds')
    log('(v) skies of (p)')
    lost, share = purge(E, sim, q, 0, 0.0, 0.3, 1.0)
    ck(all(np.all(v == 0) for v in lost.values()) and np.all(share == 0) and all(np.all(np.isfinite(q.S[nm].ln)) for nm in NAMES), 'no moved share: nothing lost, nothing added, a value for every pair')
    lost, share = purge(E, sim, q, 0, 0.10, 0.3, 1.0)
    l2, s2 = purge(E, sim, q, 0, 0.10, 0.3, 0.5)
    ck(np.all(lost['high'][:, 3] == 0) and np.all(share[:3] > s2[:3]) and np.all(s2[:3] > 0), 'share 0.10, above 0.3 mas/yr: share of high-side pairs with a refused kick by bin, probability 1: ' + ' '.join(f'{x:.4f}' for x in share) + '; 0.5: ' + ' '.join(f'{x:.4f}' for x in s2))
    log('(vi) readings, records, guard')
    ck([judge(*x)[1] for x in ((1.05, 1.0, 0.02, 1.01, 1.09), (1.05, 1.0, 0.02, 0.99, 1.1), (1.03, 1.0, 0.02, 1.01, 1.05), (0.95, 1.0, 0.02, 0.9, 0.99))] == [1, 0, 0, -1], 'a sentence needs both: beyond twice the scatter and a range that leaves the mean out')
    ck(READS['R2'][1:] == ('R2 less', 'R2 more') and {x for x in SENT if x[:2] != 'R5'} == {x for v in READS.values() for x in v[1:]}, 'D below zero is "more"; every sentence belongs to a reading')
    y = recorded(os.path.join(DATA, 'dr4_wx_weigh_skytest.txt'))
    ck(y['wb5', 1, 'A'] == ('0.9924 [0.9701, 1.0160]', '1.1919', '1.2101', '1.2417'), 'the twelve lines of step W are found in a record of it (its simulated sky)')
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


def ms(v, f='.4f'):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return f'{v.mean():{f}} ({v.std(ddof=1):.4f})' if len(v) > 1 else 'none'


def gates(args, log):
    t0 = time.time()
    q, sim, JQ, F, w, E = setup(log)
    C = FM.gpu_counts(M.Counts(2000), q)
    CG = {nm: C[nm][:GB] for nm in NAMES}
    log(f'setup {time.time() - t0:.1f} s; {args.nsky} skies per case, the same random numbers in (a) to (c); {args.nskyp} per setting of (p), without resamples; {GB} resamples per sky, weights solved again in each; the form of the reference fitted on every sky')
    A0 = photometric(w)
    JB = build(E)
    wt = static(JB, A0)
    czero(E, JB, wt, A0, log)
    on = [k for k in JB if JB[k].on]
    NUM = [n for n in allnumbers() if all(JB[p].on for p in parents(n))]
    info = [k for k in JB if k in wt and not JB[k].on and k[0] == 'kappa' and k[2] == 'com']      # simulated skies only
    onx = on + info
    NUMI = [n for n in allnumbers() if n[0] in ('kappa', 'D') and n not in NUM and all(p in onx for p in parents(n))]
    NX = NUM + NUMI
    RN = [READS[r][0](z) for z in SETS for r in READS]
    RN = [n for n in RN if n in NX]
    need = {p for n in RN for p in parents(n)}
    share = X.shares_from_records(log)
    dd = {(g, s, z): E.mask(nm, s, z, 'com', c) for g, (nm, c) in SIDES.items() for s in B3 for z in SETS}
    mk = {(k, s, z): w.L.cat(k, s, w.H.cls) == 0 if z == 'A' else np.ones(len(w.L.cat(k, s, w.H.cls)), bool) for k in OBJ for s in B3 for z in SETS}
    Zw = {(k, s): w.Z(k, s) for k in OBJ for s in B3}
    R, MEM = {}, {}
    UD = Undo(E)
    log('  C4: pairs of each set by bin, and the effective number of its balanced close pairs for 2-6 | 6-20 kAU: ' + '; '.join(f'{STXT[z]}, {PNAME[st]} ' + ' '.join(str(len(UD.Z[z, st, s])) for s in B3)
        + ', ' + ' | '.join(f'{x:.0f}' for x in UD.point(A0, z, st)[7:]) for z in SETS for st in POOLS))

    def add(*key, v):
        R.setdefault(key, []).append(v)

    def run(tag, n, draw, boots, only=None):
        t = time.time()
        for i in range(n):
            extra = draw(i)
            JQ.sky()
            form = P.fitted(F, C)
            A = arrays(w, form, (2.0, FAST) if only is None else (2.0,))
            S = {}
            for k in (onx if only is None else only):
                p = JB[k].point(A)
                if p is not None:
                    S[k] = p[:2]
            v = numbers(JB, S)
            for m in (NX if only is None else [m for m in NX if all(p in only for p in parents(m))]):
                add(tag, m, v=v.get(m, np.nan))
            todo = [k for k in onx if k in S and (k in need or boots == 'all' and i < args.ncov)] if boots else []
            if todo:
                for m, y in numbers(JB, {k: JB[k].boot(A, CG) for k in todo}).items():
                    if m in RN or m in NX and boots == 'all' and i < args.ncov:
                        add(tag, 'rng', m, v=[*np.nanpercentile(y, [5, 95]), np.mean(np.isnan(y))])
            if tag not in ('c1', 'c2', 'c3'):
                for z in SETS:
                    for s in B3:
                        nm, m = UD.i[z, 'N', s][1]
                        add(tag, 'Nlev', z, s, v=lev(A[nm, s, 2.0][m].sum(0)))
                    for st in POOLS:
                        for x in (2.0, FAST) if tag in ('a', 'b+', 'b-', 'g') else (2.0,):
                            add(tag, 'C4', z, st, x, v=UD.point(A, z, st, x))
                    if tag in CASE5:
                        y = UD.boot(A, CG, z, 'N', bins=(1,))[:, 5] - UD.boot(A, CG, z, 'P', bins=(1,))[:, 5]
                        add(tag, 'chg', z, v=np.nanpercentile(y, [5, 95]))
            for (g, s, z), m in dd.items():
                nm = SIDES[g][0]
                u = np.exp(q.S[nm].ln[E.pos[nm][s][m]])
                add(tag, 'lev', g, z, s, v=lev(A[nm, s, 2.0][m].sum(0)))
                add(tag, 'fast', g, z, s, v=np.mean((u > FAST) & (u <= 2)))
            if tag in ('a', 'g') or tag[0] == 'p':
                for k in OBJ:
                    Bk = {s: w.cols(k, s, w.L.vals(k, s, form[k])) for s in B3}
                    for z in SETS:
                        for b in (1, 2):
                            add(tag, 'bal', k, z, b, v=w.bal(Bk[b], Bk[0], Zw[k, b], Zw[k, 0], mk[k, b, z], mk[k, 0, z], MEM.setdefault((k, z, b), {}))[0])
            if extra is not None:
                add(tag, 'lost', v=np.stack([extra[0][g] for g in ('low', 'high', 'far')]))
                add(tag, 'share', v=extra[1])
        log(f'  (skies "{tag}": {n}, {time.time() - t:.0f} s)')

    def orbits(kap):
        return lambda i: WG.put(sim, q, 9900, i, TWO, kap)
    one = {nm: np.ones(len(E.sb[nm])) for nm in NAMES}
    fac = {'a': one, 'b+': WG.truths(w, 1, 1.0), 'b-': WG.truths(w, -1, 1.0),
           'c1': dict(one, wb5=np.where((E.sb['wb5'] == 0) & (E.c['wb5'] != FAR), SQ, 1.0)),
           'c2': dict(one, wb5=np.where((E.sb['wb5'] == 0) & (E.v['wb5']['e'] > E.ed3['wb5', 'e'][1]), SQ, 1.0)),
           'c3': dict(one, p1=np.where(E.sb['p1'] == 1, SQ, 1.0)),
           'c4': dict(one, wb5=np.where((E.sb['wb5'] == 0) & (E.c['wb5'] == BELOW) & E.com['wb5'], np.sqrt(1.5), 1.0))}
    log('')
    log(f'numbers formed: {len(NUM)} of {len(allnumbers())}; not formed: ' + ('; '.join(name(n) for n in allnumbers() if n not in NUM) or 'none'))
    for t in ('a', 'b+', 'b-', 'c1', 'c2', 'c3'):
        run(t, args.nsky, orbits(fac[t]), 'all' if t == 'a' else 'some', only=[k for k in onx if k in need] if t[0] == 'c' else None)
    run('c4', args.nsky, orbits(fac['c4']), None, only=())
    run('g', args.nsky, lambda i: WG.put(sim, q, 9800, i, JN.ONE, share=share), 'some')
    SETP = [(f, x, p) for f in (0.05, 0.10) for x in (0.3, 1.0) for p in (1.0, 0.5)]
    kj = [k for k in onx if k[0] == 'kappa' and k[2] == 'com']
    for f, x, p in SETP:
        run(f'p {f:g} {x:g} {p:g}', args.nskyp, lambda i: purge(E, sim, q, i, f, x, p), None, only=kj)
        run(f'pc {f:g} {x:g} {p:g}', args.nskyp//2, lambda i: purge(E, sim, q, i, f, x, p, True), None, only=kj)
    R = {k: np.array(v, float) for k, v in R.items()}
    # ---- numbers
    log('')
    log(f'NUMBERS ON THE SKIES: mean (scatter per sky), {args.nsky} skies; marks: (a) within 0.01 of 1 (of 0 for D and the contrasts), (b) the same for every kappa and every rho of seven numbers; '
        f'"holds": share of the first {args.ncov} skies of (a) (all {args.nsky} for the numbers of R1 to R4) whose 5th to 95th range holds the skies\' mean')
    ref, okA, okB = {}, {}, {}
    for n in NX:
        v = {t: R[t, n] for t in ('a', 'b+', 'b-', 'g')}
        ref[n] = np.nanmean(v['a']), np.nanstd(v['a'], ddof=1)
        okA[n] = bool(abs(ref[n][0] - zero(n)) <= TOL)
        bb = [bool(abs(np.nanmean(v[t]) - zero(n)) <= TOL) for t in ('b+', 'b-')]
        if n[0] == 'inv':                                 # the plan puts the marks on rho; 1/rho takes them over
            n0 = parents(n)[0]
            okA[n] = bool(abs(np.nanmean(R['a', n0]) - 1) <= TOL)
            bb = [bool(abs(np.nanmean(R[t, n0]) - 1) <= TOL) for t in ('b+', 'b-')]
        okB[n] = all(bb) if marked_b(n) else None
        x = R['a', 'rng', n]
        hold = np.mean((x[:, 0] <= ref[n][0]) & (x[:, 1] >= ref[n][0]))
        miss = sum(int(np.sum(~np.isfinite(v[t]))) for t in v)
        inv = ' [marks of rho]' if n[0] == 'inv' else ''
        log(f'  {"GATES SUMMARY" if n in NUM else "INFORMATION, NOT FORMED ON THE SKY,"} {name(n)}{inv}: (a) {ms(v["a"])} {"PASS" if okA[n] else "FAILED"}; ' + '; '.join(f'(b){t[1]} {ms(v[t])}' + ('' if okB[n] is None else ' PASS' if b else ' FAILED') for t, b in zip(('b+', 'b-'), bb))
            + f'; holds {hold:.3f} of {len(x)}; (g) {ms(v["g"])}' + (f'; resamples without weights {x[:, 2].mean():.4f}' if x[:, 2].any() else '') + (f'; skies without weights {miss}' if miss else ''))
        if n in NUM:
            rec(log, 'num', json.dumps(n), [round(float(y), 6) for y in (*ref[n], np.nanmean(v['g']))], int(okA[n]), -1 if okB[n] is None else int(okB[n]))
    log('')
    log('PLAIN LEVELS AND SHARES OF FAST PAIRS on (a) and (g), common clean cut, no weights: level mean (scatter); per cent of pairs with u in (1.414, 2]')
    for t in ('a', 'g'):
        for g in SIDES:
            for z in SETS:
                log(f'  {CASET[t]}, {g}, {STXT[z]}: ' + ' | '.join(f'{BINS[s]} {ms(R[t, "lev", g, z, s])}, {100*R[t, "fast", g, z, s].mean():.2f}' for s in B3))
        log(f'  {CASET[t]}, Gamma_bal of step W at 2-6 | 6-20 kAU, own clean cuts: ' + '; '.join(f'{SHORT[k]}, {STXT[z]} ' + ' | '.join(ms(R[t, 'bal', k, z, b]) for b in (1, 2)) for k in OBJ for z in SETS))
    # ---- C4
    log('')
    log(f'C4 ON THE SKIES, THE CUT UNDONE: mean (scatter); mark: on (a) the mean of the change from the paper\'s pairs alone within {TOLC} of 0')
    for z in SETS:
        log(f'  the returned pairs apart, {STXT[z]}, level by bin: ' + '; '.join(f'{CASET[t]} ' + ' | '.join(ms(R[t, 'Nlev', z, s]) for s in B3) for t in CASE5))
        for x in (2.0, FAST):
            for st in POOLS:
                h = f'{STXT[z]}, {PNAME[st]}' + ('' if x == 2.0 else ', u up to 1.414')
                ts = [t for t in CASE5 if (t, 'C4', z, st, x) in R]
                for c in range(3, 7):
                    d = {t: R[t, 'C4', z, st, x][:, c] - R[t, 'C4', z, 'P', x][:, c] for t in ts}
                    ok = bool(abs(np.nanmean(d['a'])) <= TOLC)
                    log(f'  {"GATES SUMMARY C4 " if st != "P" else ""}{h}, {C4COL[c]}: ' + '; '.join(f'{CASET[t]} {ms(R[t, "C4", z, st, x][:, c])}' + (f' change {ms(d[t], "+.4f")}' if st != 'P' else '') + ((' PASS' if ok else ' FAILED') if t == 'a' and st != 'P' else '') for t in ts))
                    y = R['a', 'C4', z, st, x][:, c]
                    rec(log, 'c4', z, st, x, c, [round(float(a), 6) for a in (np.nanmean(y), np.nanstd(y, ddof=1), np.nanmean(d['a']), np.nanstd(d['a'], ddof=1), np.nanmean(d['g']))], int(ok))
    r5 = {}
    for z in SETS:
        m = R['a', 'C4', z, 'N', 2.0][:, 5]
        m = np.nanmean(m), np.nanstd(m, ddof=1)
        for t in CASE5:
            a, b = [read_change(*y)[1] for y in R[t, 'chg', z]], [read_value(y, *m)[2] for y in R[t, 'C4', z, 'N', 2.0][:, 5]]
            r5[z, t] = {n: np.mean([y == n for y in a + b])*2 for n in ('R5 lowers', 'R5 raises', 'does not move', 'R5 excess', 'R5 deficit')}
            r5[z, t]['the change is not resolved'] = np.mean([y is None for y in a])
        log(f'  R5, {STXT[z]}{"" if z == "A" else " (no reading)"}, share of skies in which each sentence is made; columns: ' + ' | '.join(CASET[t] for t in CASE5))
        for n in r5[z, 'a']:
            log(f'    {n}: ' + ' | '.join(f'{r5[z, t][n]:.3f}' for t in CASE5))
        log('    mean half width of the 5th to 95th range of the change: ' + ' | '.join(f'{np.mean(R[t, "chg", z][:, 1] - R[t, "chg", z][:, 0])/2:.4f}' for t in CASE5))
    # ---- (p)
    log('')
    log(f'(p) A PURGE, no mark, {args.nskyp} skies per setting: share f of moved draws at every separation; those above x mas/yr leave the low side with probability P and join the high side')
    for f, x, p in SETP:
        t = f'p {f:g} {x:g} {p:g}'
        log(f'  f {f:g}, x {x:g} mas/yr, P {p:g}: share of high-side pairs with a refused kick by bin ' + ' '.join(f'{y:.4f}' for y in R[t, 'share'].mean(0)[:3]))
        for z in SETS:
            log(f'    {STXT[z]}: ' + ', '.join(f'{name(n).split(",")[0]} {ms(R[t, n])}' for n in NX if n[0] in ('kappa', 'D') and n[1] == z and n[2] == 'com')
                + '; Gamma_bal 2-6 | 6-20 kAU ' + ', '.join(f'{SHORT[k]} ' + ' | '.join(ms(R[t, 'bal', k, z, b]) for b in (1, 2)) for k in OBJ))
            for st in ('N', 'S'):
                a, b = R[t, 'C4', z, st, 2.0], R[t, 'C4', z, 'P', 2.0]
                log(f'      C4, {STXT[z]}, {PNAME[st]}: ' + ', '.join(f'{C4COL[c]} {ms(a[:, c])}' + ('' if c < 3 else f' change {ms(a[:, c] - b[:, c], "+.4f")}') for c in range(7)))
            log(f'      C4, {STXT[z]}, the returned pairs apart: level ' + ' | '.join(ms(R[t, 'Nlev', z, s]) for s in B3))
            for g in ('low', 'high', 'far'):
                log(f'      {g}, {STXT[z]}: level ' + ' | '.join(ms(R[t, 'lev', g, z, s]) for s in B3) + '; per cent with u in (1.414, 2] ' + ' | '.join(f'{100*R[t, "fast", g, z, s].mean():.2f}' for s in B3))
        y = R[t, 'lost'].sum(0)
        z = []
        for j, g in enumerate(('low', 'high', 'far')):
            z.append(f'{g} ' + ' | '.join(f'{y[j, s, 1]/y[j, s, 0]:.3f}, {y[j, s, 2]/y[j, s, 0]:.3f}' + (f' ({y[j, s, 3]/y[j, s, 0]:.3f})' if g == 'low' else '') for s in B3))
        log('    moved draws lost to the catalogue\'s cut, then to the trim at u = 2 (and refused by the purge), share by bin: ' + '; '.join(z))
    log('')
    log(f'(p) INTO THE CLASS, beside the plan, no mark, {args.nskyp//2} skies per setting: the same purge with every refused draw dealt to the pairs with a baseline below the cut, which C4 returns')
    for f, x, p in SETP:
        t = f'pc {f:g} {x:g} {p:g}'
        log(f'  f {f:g}, x {x:g} mas/yr, P {p:g}: share of the class with a refused kick by bin ' + ' '.join(f'{y:.4f}' for y in R[t, 'share'].mean(0)[:3]))
        for z in SETS:
            a, b = R[t, 'C4', z, 'N', 2.0], R[t, 'C4', z, 'P', 2.0]
            log(f'    {STXT[z]}: ' + ', '.join(f'{name(n).split(",")[0]} {ms(R[t, n])}' for n in NX if n[0] in ('kappa', 'D') and n[1] == z and n[2] == 'com') + '; returned pairs apart ' + ' | '.join(ms(R[t, 'Nlev', z, s]) for s in B3)
                + '; Gamma_bal 2-6 | 6-20 kAU, the paper\'s pairs ' + ' | '.join(ms(b[:, c]) for c in (5, 6)) + ', with the pairs returned ' + ' | '.join(ms(a[:, c]) for c in (5, 6)) + ', change ' + ' | '.join(ms(a[:, c] - b[:, c], '+.4f') for c in (5, 6)))
    # ---- sentences
    CL = {}
    for z in SETS:
        CL[z] = calls = {t: {} for t in CASES}
        for t in CASES:
            hit = np.zeros(args.nsky, bool)
            for r, (fn, up, down) in READS.items():
                n = fn(z)
                if n not in NX:
                    calls[t][up] = calls[t][down] = np.nan
                    continue
                d = np.array([judge(a, *ref[n], *b[:2])[1] for a, b in zip(R[t, n], R[t, 'rng', n])])
                calls[t][up], calls[t][down] = np.mean(d > 0), np.mean(d < 0)
                hit |= (d != 0) & (n in NUM)
            calls[t]['any formed'] = np.mean(hit)
    log('')
    log('(e), (c) HOW OFTEN EACH SENTENCE IS MADE, common clean cut; share of skies; columns: ' + ' | '.join(CASET[t] for t in CASES))
    for z in SETS:
        for r, (fn, up, down) in READS.items():
            for n in (up, down):
                log(f'  {STXT[z]}{"" if z == "A" else " (no reading)"}, {n}{"" if fn(z) in NUM else " (NUMBER NOT FORMED ON THE SKY)"}: ' + ' | '.join(f'{CL[z][t][n]:.3f}' for t in CASES))
        log(f'  {STXT[z]}, any of those formed: ' + ' | '.join(f'{CL[z][t]["any formed"]:.3f}' for t in CASES))
        log(f'  {STXT[z]}, mean of the number on the skies of (c): ' + '; '.join(f'{r} on {CASET[t]} {ms(R[t, READS[r][0](z)])}' for r, t in (('R1', 'c1'), ('R2', 'c1'), ('R3', 'c2'), ('R4', 'c3')) if READS[r][0](z) in NX))
    calls = CL['A']
    for t in CASE5:
        calls.setdefault(t, {}).update(r5['A', t])
    pw = {'R1 higher': 'c1', 'R2 more': 'c1', 'R3 rises': 'c2', 'R4 above': 'c3', 'R5 lowers': 'c4'}
    for n in SENT:
        a = max(calls[t][n] for t in ('a', 'b+', 'b-'))
        fm = n[:2] == 'R5' or any(n in v[1:] and v[0]('A') in NUM for v in READS.values())
        log(f'GATES SUMMARY sentence "{n}": made on ' + ', '.join(f'{calls[t][n]:.3f} of {CASET[t]}' for t in ('a', 'b+', 'b-')) + (f'; power {calls[pw[n]][n]:.3f} on {CASET[pw[n]]}' if n in pw else '') + f' => {"NOT READ ON THE SKY: number not formed" if not fm else "READ ON THE SKY" if a <= 0.05 else "NOT READ ON THE SKY"}')
        rec(log, 'call', n, round(float(a), 5))
    log(f'gates done in {time.time() - t0:.0f} s')


class Record:
    """the gates record of this version of the program"""
    def __init__(self):
        if not os.path.exists(OUT['gates']):
            raise Stop('gates record data/dr4_wx_close_gates.txt absent; run mode gates first')
        L = open(OUT['gates'], encoding='ascii').read().splitlines()
        sha = [x.split()[-1] for x in L if x.startswith('program calcs/dr4_wx_close.py SHA-256')]
        if sha[:1] != [WXR.sha256(os.path.abspath(__file__))] or not any(x.startswith('gates done') for x in L):
            raise Stop('the gates record is incomplete or was made by another version of the program; run mode gates again')
        self.num, self.call, self.c4 = {}, {}, {}
        for a in (json.loads(x[4:]) for x in L if x.startswith('REC ')):
            if a[0] == 'num':
                self.num[tuple(json.loads(a[1]))] = dict(m=a[2][0], s=a[2][1], g=a[2][2], a=bool(a[3]), b=a[4])
            elif a[0] == 'c4':
                self.c4[tuple(a[1:5])] = dict(zip(('m', 's', 'dm', 'ds', 'dg'), a[5]), ok=bool(a[6]))
            else:
                self.call[a[1]] = (a[2], a[2] <= 0.05)
        if set(self.call) != set(SENT):
            raise Stop('the gates record lacks sentences')


def guard(out, mark, folder, after_stop):
    """reason why a real run is refused, or None (dr4_wx_weigh.py L986-993)"""
    if os.path.exists(out):
        return f'{os.path.basename(out)} exists; the read is made once'
    left = [f for f in sorted(os.listdir(folder)) if f.startswith(STOPPED)] + ([os.path.basename(mark)] if os.path.exists(mark) else [])
    if left and not after_stop:
        return f'an earlier real run did not complete ({", ".join(left)}); a further one needs --after-stop'
    return None


# ------------------------------------------------------------------ sky
def recorded(path):
    """(sample, bin, set) -> Gamma_bal with its range, level of the wide bin, of the balanced close pairs, of the close pairs, as printed by dr4_wx_weigh.py"""
    L = []
    for x in open(path, encoding='ascii').read().splitlines():
        if x.startswith(' '*8) and L:
            L[-1] += ' ' + x.strip()
        else:
            L.append(x)
    k, n = {v: a for a, v in SHORT.items()}, r'(\d\.\d{4})'
    out = {}
    for x in L:
        m = re.match(r'  (WB5|paper|both), (\S+ kAU), (class A|all pairs): Gamma_bal (\d\.\d{4} \[\d\.\d{4}, \d\.\d{4}\]) .*level of the wide bin ' + n + ', of the balanced close pairs ' + n + ', unweighted ' + n, x)
        if m:
            out[k[m[1]], BINS.index(m[2]), 'A' if m[3] == 'class A' else 'all'] = m[4], m[5], m[6], m[7]
    if len(out) != 12:
        raise Stop(f'{os.path.basename(path)}: {len(out)} of 12 lines found')
    return out


def sky(args, log, simulated):
    t0 = time.time()
    tag = 'SIMULATED SKY, NOT DATA' if simulated else 'REAL SKY'
    R = Record()
    log('gates record data/dr4_wx_close_gates.txt, made by this version of the program; numbers that failed the mark of (a): ' + ('; '.join(name(n) for n, r in R.num.items() if not r['a']) or 'none')
        + '; sentences not read: ' + (', '.join(n for n in SENT if not R.call[n][1]) or 'none'))
    # ---- the sky, set as in dr4_wx_weigh.py L1023-1053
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
        log('SIMULATED: the sky of data/dr4_wx_weigh_skytest.txt (seed 4242); real photometry')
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
    w = WG.Weigh(H, P.Look(q, JQ, F, H.cls, H.red))
    L = w.L
    # ---- identity
    src = 'dr4_wx_weigh_skytest.txt' if simulated else 'dr4_wx_weigh_sky.txt'
    log('')
    log(f'IDENTITY [{tag}], (f): Gamma_bal with its range, level of the wide bin, of the balanced close pairs and of the close pairs of step W against data/{src}; the run stops here if a line fails')
    want, good = recorded(os.path.join(DATA, src)), True
    for k in OBJ:
        B = {s: w.cols(k, s, L.vals(k, s, form[k])) for s in B3}
        for b in (1, 2):
            for z in SETS:
                mw, mc = (L.cat(k, s, H.cls) == 0 if z == 'A' else np.ones(len(B[s]), bool) for s in (b, 0))
                a = B[b], B[0], w.Z(k, b), w.Z(k, 0), mw, mc
                v, _, lc = w.bal(*a)
                t = f'{v:.4f} {J.pct(w.bal_boot(k, b, *a, C))}', f'{WG.level_of(B[b][mw, :4].sum(0)):.4f}', f'{lc:.4f}', f'{WG.level_of(B[0][mc, :4].sum(0)):.4f}'
                good &= t == want[k, b, z]
                log(f'  {SHORT[k]}, {BINS[b]}, {STXT[z]}: {"; ".join(t)}; recorded {"; ".join(want[k, b, z])}  {"PASS" if t == want[k, b, z] else "FAIL"}')
        w.Wc.clear()
    if not good:
        raise Stop('the identity failed; no new number was computed')
    # ---- set-up of step C
    E = Errs(w, log)
    JB = build(E)
    static(JB, photometric(w))
    A = arrays(w, form)
    U = {nm: np.exp(q.S[nm].ln) for nm in NAMES}
    if {n for n in allnumbers() if all(JB[p].on for p in parents(n))} != set(R.num):
        raise Stop('the numbers that can be formed are not those of the gates')
    UD = Undo(E)
    PT, BT = {}, {}
    for k, j in JB.items():
        if j.on:
            p = j.point(A)
            if p is None:
                j.on, j.why = False, 'no weights exist'
                continue
            PT[k], BT[k] = p, j.boot(A, C)
    val, bt = numbers(JB, {k: p[:2] for k, p in PT.items()}), numbers(JB, BT)

    def fmt(n):
        """the number with its range, the skies and the distance; or why it is not read"""
        bad = [JB[p].why for p in parents(n) if not JB[p].on]
        if bad:
            return f'not formed ({bad[0]})'
        r, sg = R.num[n], '+' if zero(n) == 0 else ''
        if not r['a']:
            return 'not read: mark (a) failed'
        miss = np.mean(np.isnan(bt[n]))
        if miss > 0.05:
            return f'not formed: {miss:.3f} of the resamples without weights'
        return (f'{val[n]:{sg}.4f} {J.pct(bt[n], sg)} (skies {r["m"]:{sg}.4f} ({r["s"]:.4f}), distance {(val[n] - r["m"])/r["s"]:+.2f}; companions (g) {r["g"]:{sg}.4f})' + (f', resamples without weights {int(np.sum(np.isnan(bt[n])))}' if miss else '')
                + (', mark (b) FAILED' if r['b'] == 0 else ''))

    def isread(n):
        return not fmt(n).startswith('not ')

    def lv(s, b):
        return f'{lev(s):.4f} {J.pct(lev(b))}'

    def fast(side, i, wt=None):
        u = U[side[0]][E.pos[side[0]][side[1]][i]]
        f = (u > FAST) & (u <= 2)
        return f'{int(f.sum())} of {len(u)} ({100*f.mean():.2f}%' + ('' if wt is None else f', weighted {100*(wt @ f)/wt.sum():.2f}%') + f'), above 2: {int(np.sum(u > 2))}'

    def neff(n):
        x = PT[n][2]
        return f'{x.sum()**2/(x @ x):.0f} of {len(x)}'
    # ---- C1
    log('')
    log(f'C1 [{tag}]. ACROSS THE CUT AT EQUAL BASELINE ERROR AND KINDS OF STARS; high side: the test\'s pairs with both stars above 5 mas (sigma_E >= 0.03); low side: the paper\'s; [5th, 95th] of 2,000 resamples, weights solved again in each')
    for z in SETS:
        for v in VTXT:
            for s in B3:
                n = ('kappa', z, v, s)
                j = JB[n]
                log(f'  {name(n)}: {fmt(n)}' + ('' if j.on else f'; {j.n} and {j.nt} pairs'))
                if isread(n):
                    a = A[j.src + (j.trim,)][j.ia]
                    log(f'      level of the weighted high side {lv(PT[n][0], BT[n][0])} (unweighted {lev(a.sum(0)):.4f}), of the low side {lv(PT[n][1], BT[n][1])}; effective number {neff(n)} against {j.nt}'
                        + ('' if v != 'com' else f'; pairs with u in (1.414, 2]: high {fast(j.src, j.ia, PT[n][2])}; low {fast(j.tgt, j.ib)}'))
                if v == 'com':
                    log(f'      along the line {fmt(("along", z, s))}')
                    log(f'      across the line {fmt(("across", z, s))}')
            log(f'  {name(("D", z, v))}: {fmt(("D", z, v))}')
    log('  plain levels, common clean cut, every pair of the side, no weights, and pairs with u in (1.414, 2]')
    for z in SETS:
        for g, (nm, c) in SIDES.items():
            y = []
            for s in B3:
                i = np.nonzero(E.mask(nm, s, z, 'com', c))[0]
                x = A[nm, s, 2.0][i]
                if len(i) < NEFF:
                    y.append(f'{BINS[s]} ({len(i)} pairs)')
                    continue
                b = cp.asnumpy(C[nm][:, cp.asarray(E.pos[nm][s][i])].astype(cp.float64) @ cp.asarray(x))
                y.append(f'{BINS[s]} {lv(x.sum(0), b)}, {fast((nm, s), i)}')
            log(f'    {g}, {STXT[z]}: ' + ' | '.join(y))
    # ---- C2
    log('')
    log(f'C2 [{tag}]. BETWEEN THE SAMPLES AT EQUAL KINDS OF STARS, a description: level of the test\'s pairs weighted to the paper\'s of the same bin over the level of the paper\'s; common clean cut')
    for z in SETS:
        for c in CLS:
            for v in '7w':
                for s in B3:
                    n = ('rho', z, c, v, s)
                    log(f'  {name(n)}: {fmt(n)}' + (f'; level {lev(PT[n][0]):.4f} against {lev(PT[n][1]):.4f}; effective number {neff(n)}' if isread(n) else f'; {JB[n].n} pairs'))
    log('  the far class cannot be made alike in distance: its numbers are description only')
    # ---- C3
    log('')
    log(f'C3 [{tag}]. THE DOSE INSIDE EACH SAMPLE: level by thirds, each weighted to the composition of the whole bin; common clean cut; contrast = ln(upper / lower)')
    for z in SETS:
        for nm in NAMES:
            for p in props(nm):
                for s in (0, 1):
                    n = ('con', nm, z, p, s)
                    log(f'  {name(n)}: {fmt(n)}')
                    y, good = [], isread(n)
                    for i in range(3):
                        k = ('third', nm, z, p, s, i)
                        j = JB[k]
                        y.append(f'third {i + 1} ' + (f'{lv(PT[k][0], BT[k][0])}, ' if good and j.on else '') + f'fast {fast(j.src, j.ia)}')
                    log('      ' + '; '.join(y))
    # ---- C4
    log('')
    log(f'C4 [{tag}]. THE CUT UNDONE: the paper\'s clean pairs with pairs of the test\'s sample returned (common clean cut), as one set; change = minus the paper\'s pairs alone; [5th, 95th] of 2,000 joint resamples; skies of (a): mean (scatter)')
    C4 = {}
    for z in SETS:
        y = []
        for s in B3:
            nm, i = UD.i[z, 'N', s][1]
            a = A[nm, s, 2.0][i]
            b = cp.asnumpy(C[nm][:, cp.asarray(E.pos[nm][s][i])].astype(cp.float64) @ cp.asarray(a))
            y.append(f'{BINS[s]} {lv(a.sum(0), b)}, {fast((nm, s), i)}')
        log(f'  the returned pairs apart (removed for an excess of error), {STXT[z]}: level ' + ' | '.join(y))
        for x in (2.0, FAST):
            for st in POOLS:
                C4[z, st, x] = v, vb = UD.point(A, z, st, x), UD.boot(A, C, z, st, x)
                log(f'  {STXT[z]}, {PNAME[st]}{"" if x == 2.0 else ", u up to 1.414"}: pairs {" ".join(str(len(UD.Z[z, st, s])) for s in B3)}; level ' + ' | '.join(f'{v[c]:.4f} {J.pct(vb[:, c])}' for c in range(3)))
                for c in range(3, 7):
                    m, (p, pb) = R.c4[z, st, x, c], C4[z, 'P', x]
                    d = vb[:, c] - pb[:, c]
                    miss = int(np.sum(np.isnan(d)))
                    log(f'      {C4COL[c]}: ' + ('not formed: resamples without weights' if miss > 0.05*len(d) or np.isnan(v[c]) else f'{v[c]:.4f} {J.pct(vb[:, c])} (skies {m["m"]:.4f} ({m["s"]:.4f}))' + (f', effective number {v[c + 2]:.0f}' if c > 4 else '')
                        + ('' if st == 'P' else f'; change {v[c] - p[c]:+.4f} {J.pct(d, "+")} (skies {m["dm"]:+.4f} ({m["ds"]:.4f}); companions (g) {m["dg"]:+.4f})' if m['ok'] else '; change not read: mark (a) failed') + (f'; resamples without weights {miss}' if miss else '')))
    # ---- readings
    log('')
    log(f'READINGS OF C [{tag}], class A, common clean cut; all pairs beside')
    for r, (fn, up, down) in READS.items():
        n, na = fn('A'), fn('all')
        if not isread(n):
            log(f'  {r}: {name(n)}: {fmt(n)}')
        else:
            m = R.num[n]
            z, d = judge(val[n], m['m'], m['s'], *np.nanpercentile(bt[n], [5, 95]))
            s = up if d > 0 else down if d < 0 else None
            x = NONE[r] if s is None else SENT[s] if R.call[s][1] else f'not read: called in {R.call[s][0]:.3f} of skies'
            log(f'  {r}: {name(n)}: {fmt(n)} => {x}')
        log(f'      {name(na)}: {fmt(na)}')
    for z in SETS:
        (v, vb), (p, pb), m = C4[z, 'N', 2.0], C4[z, 'P', 2.0], R.c4[z, 'N', 2.0, 5]
        d = vb[:, 5] - pb[:, 5]
        q5 = np.nanpercentile(d, [5, 95])
        t, n = read_change(*q5)
        dz, t2, n2 = read_value(v[5], m['m'], m['s'])

        def say(n, t):
            return t if n not in R.call or R.call[n][1] else f'not read: called in {R.call[n][0]:.3f} of skies'
        bad = np.mean(np.isnan(d)) > 0.05 or np.isnan(v[5] - p[5])
        t, t2 = ('not formed: resamples without weights',)*2 if bad else (say(n, t) if m['ok'] else 'not read: mark (a) failed', say(n2, t2))
        log(('  R5: ' if z == 'A' else '      ') + f'Gamma_bal 2-6 kAU, {STXT[z]}, the paper\'s pairs {p[5]:.4f}, with the removed pairs returned {v[5]:.4f} {J.pct(vb[:, 5])}: change ' + (f'{v[5] - p[5]:+.4f} [{q5[0]:+.4f}, {q5[1]:+.4f}] (skies {m["dm"]:+.4f} ({m["ds"]:.4f}))' if m['ok'] else '')
            + (f' => {t}' if z == 'A' else '') + f'; the value against the skies {m["m"]:.4f} ({m["s"]:.4f}), distance {dz:+.2f}' + (f' => {t2}' if z == 'A' else ''))
    log('  R4 in the close bin repeats what step W showed; R3 is a contrast of two thirds, not a trend; no reading is fixed on the asymmetry a')
    log('  a difference across the cut does not show companions by itself: e also follows crowding and the scanning; no cause is concluded from one sentence; no verdict on a law of gravity is drawn')
    log(f'{tag}: done in {time.time() - t0:.0f} s')


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['selftest', 'gates', 'skytest', 'sky'])
    ap.add_argument('--synthetic', action='store_true', help='with sky: simulated velocities, no measured one (the same as mode skytest)')
    ap.add_argument('--after-stop', action='store_true', help='allow a real run after one that did not complete')
    ap.add_argument('--nsky', type=int, default=400)
    ap.add_argument('--nskyp', type=int, default=200, help='skies per setting of (p)')
    ap.add_argument('--ncov', type=int, default=100, help='skies of (a) with resamples of every number')
    ap.add_argument('--trial', help='write the record to this file instead (trial runs; not for the real sky)')
    args = ap.parse_args()
    mode = 'skytest' if args.mode == 'sky' and args.synthetic else args.mode
    real = mode == 'sky'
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
            f.write(f'real run of calcs/dr4_wx_close.py started {WXR.utcnow()}\n')
    lines, t = [], time.time()

    def log(s):
        ind = ' '*(len(s) - len(s.lstrip()))
        for x in [s] if s.startswith('REC ') else textwrap.wrap(s, 198, subsequent_indent=ind + ' '*6, break_long_words=False, break_on_hyphens=False) or ['']:
            print(x, flush=True)
            lines.append(x)
    log(f'dr4_wx_close.py mode {mode}{" --after-stop" if args.after_stop else ""}; started {WXR.utcnow()} (UTC, from the clock)')
    log(f'program calcs/dr4_wx_close.py SHA-256 {WXR.sha256(os.path.abspath(__file__))}')
    for f in ('weigh', 'height', 'jeans', 'form', 'uneq', 'rad', 'idx', 'read', 'common', 'e3', 'match', 'p1pairs', 'noise'):
        log(f'imported calcs/dr4_wx_{f}.py SHA-256 {WXR.sha256(os.path.join(HERE, f"dr4_wx_{f}.py"))}' + (' (asserted)' if f in ('read', 'common') else ''))
    out, done = args.trial or OUT[mode], False
    try:
        {'selftest': lambda: selftest(args, log), 'gates': lambda: gates(args, log), 'skytest': lambda: sky(args, log, True), 'sky': lambda: sky(args, log, False)}[mode]()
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
