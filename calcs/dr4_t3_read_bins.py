"""DR4 Test 3, descriptive read: which histogram cells pay for the large
noise factor f_pm (no new fit; the stored clean-strata tables and their
stored per-cell model log-probabilities only).

    py -X utf8 calcs/dr4_t3_read_bins.py <config json> <output path>

Per table set (option x law x seed of the config) and quality quartile q,
at companion index fi:
  H = grid point maximising ALL[:, q, fi] over (A, FF, FPM, KW, SQ, WS);
  L = the same with f_pm pinned at the node 3.0;
  G = ALL(H) - ALL(L);
  C = grid point maximising ALL[:, q, 3] (companion fraction 0.35) over
      the same axes; GC = ALL(H) - ALL(C); DC as D with C in place of L;
  D[b, v, g] = D2[q, b, v, g]*LPS(H)[b, v, g] - D2[q, b, v, g]*LPS(L)[b,
      v, g], a separation bin skipped at a point (NaN over the whole bin,
      the fitter's skip) contributing 0 at that point, so sum(D) = G;
  expected count of a group of cells in separation bin b at a point =
      D2[q, b].sum() * sum over the group of exp(LPS(point)[b, cells]).
Velocity bands by bin index: A 0-5, B 6-10, C 11-13, D 14, E 15-19.
Rule of the fitter (calcs/stage9i_finealpha.py L977-980): ALL[a, q, f, y,
p, k, s, w] = 0.0 + sum over separation bins (in order, skipping NaN bins)
of np.sum(D2[q, b]*LPS[a, q, f, y, p, k, s, w, b]) -> CHECK A.
Exit 1 if a check fails (after writing the output file).
"""
import io
import json
import os
import re
import sys
import time

import numpy as np

_CWD = os.getcwd()
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dr4_t3_read as R  # noqa: E402  (chdir to the repo root, rewraps stdout)
import dr4_t3_loader as LDR  # noqa: E402

DESC = ("DESCRIPTIVE READ (dated addition of 2026-12-08 to "
        "PREREG-DR4-T3T4.md): Test 3 has stopped under its lost-pair rule "
        "and contributes 0; no letter fires and no credence moves.")
TOL_A = 1e-6            # pass mark of CHECK A, fixed
FPM_PIN = 3.0
FI_MAIN = 1             # companion fraction 0.10
FI_C = 3                # companion fraction 0.35 (point C)
NRAND = 50
BANDS = (('A', range(0, 6)), ('B', range(6, 11)), ('C', range(11, 14)),
         ('D', range(14, 15)), ('E', range(15, 20)))
GRID_SRC = ('calcs/stage9i_finealpha.py', 'calcs/stage9j_stdext.py')
GRID_KEYS = ('FFLY_GRID', 'KW_GRID', 'SQ_GRID', 'WS2_GRID')

L = []


def P(s=''):
    print(s)
    L.append(s)


def fitter_grids():
    """FF, KW, SQ, WS grids as written in the two fitter scripts (they must
    agree)"""
    got = {}
    for path in GRID_SRC:
        src = io.open(path, encoding='utf-8').read()
        for k in GRID_KEYS:
            m = re.search(r'^' + k + r'\s*=\s*np\.array\(\[([^\]]*)\]\)', src,
                          re.M)
            assert m, (path, k)
            v = [float(x) for x in m.group(1).split(',') if x.strip()]
            assert k not in got or np.allclose(got[k], v), (path, k)
            got[k] = v
    return got


class LPSParts:
    """the option's stored log-probabilities, part by part (memory-mapped,
    not concatenated); same files and alpha order as R.load_strata_lpp"""

    def __init__(self, scfg, seed, law):
        assert scfg.get('lpp'), 'option without stored log-probabilities'
        self.parts, self.off = [], [0]
        for spec in scfg['lpp']:
            path, keys = R._npkey(spec, seed, law)
            a = (np.load(path, allow_pickle=True)[keys[0]] if keys
                 else np.load(path, mmap_mode='r'))
            self.parts.append(a)
            self.off.append(self.off[-1] + a.shape[0])
        self.shape = (self.off[-1],) + tuple(self.parts[0].shape[1:])
        for a in self.parts:
            assert tuple(a.shape[1:]) == self.shape[1:]

    def at(self, pt):
        """pt = (a, q, f, y, p, k, s, w) -> (NB, NV, NG) float64"""
        a = pt[0]
        j = int(np.searchsorted(self.off, a, side='right') - 1)
        return np.array(self.parts[j][(a - self.off[j],) + tuple(pt[1:])],
                        dtype=float)


def skipmask(lp):
    """per separation bin: True = skipped (NaN over the whole bin)"""
    bad = np.isnan(lp)
    full = bad.reshape(bad.shape[0], -1).all(axis=1)
    part = bad.reshape(bad.shape[0], -1).any(axis=1)
    assert np.array_equal(full, part), \
        'a NaN that does not fill a whole separation bin'
    return full


def contrib(d2q, lp):
    """per-cell contribution D2*LPS with skipped bins at 0, and the skip
    mask"""
    sk = skipmask(lp)
    c = d2q*lp
    c[sk] = 0.0
    return c, sk


def fitter_sum(d2q, lp):
    """the fitter's rule, in order: 0.0 + sum over non-skipped bins"""
    sk = skipmask(lp)
    t = 0.0
    for b in range(lp.shape[0]):
        if not sk[b]:
            t = t + np.sum(d2q[b]*lp[b])
    return t


def argmax_pt(ALL, q, fi, pin=None):
    """-> full index (a, q, fi, y, p, k, s, w) of the maximum of ALL[:, q, fi]
    over (A, FF, FPM, KW, SQ, WS); pin = f_pm index held fixed"""
    T = np.asarray(ALL[:, q, fi], float)
    if pin is None:
        a, y, p, k, s, w = np.unravel_index(int(np.nanargmax(T)), T.shape)
    else:
        a, y, k, s, w = np.unravel_index(int(np.nanargmax(T[:, :, pin])),
                                         T[:, :, pin].shape)
        p = pin
    return (int(a), q, fi, int(y), int(p), int(k), int(s), int(w))


def fnum(v):
    return f"{v:g}"


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    cpath = sys.argv[1] if os.path.isabs(sys.argv[1]) else \
        os.path.join(_CWD, sys.argv[1])
    opath = sys.argv[2] if os.path.isabs(sys.argv[2]) else \
        os.path.join(_CWD, sys.argv[2])
    cfg = json.load(io.open(cpath, encoding='utf-8'))
    fg = [float(v) for v in cfg['fcomp_grid']]
    assert abs(fg[FI_MAIN] - 0.10) < 1e-9 and abs(fg[FI_C] - 0.35) < 1e-9, fg
    gr = fitter_grids()
    rng = np.random.default_rng(20261209)
    VE, GE, SB = LDR.VE, LDR.GE, LDR.SBINS
    ok = True

    # ---------------------------------------------------- per table set
    sets, res, D2ref, d2_same, worstA, nA = [], {}, None, True, 0.0, 0
    grids = None
    for opt in cfg['options']:
        for law in cfg['laws']:
            for seed in cfg['seeds']:
                ALL, gS, _, _, _, _, fpm = R.load_option(cfg, opt, law, seed)
                scfg = cfg['options'][opt]['strata']
                LP = LPSParts(scfg, seed, law)
                assert LP.shape[:8] == ALL.shape, (LP.shape, ALL.shape)
                nq = ALL.shape[1]
                assert ALL.shape[2] == len(fg)
                assert ALL.shape[3] == len(gr['FFLY_GRID'])
                assert ALL.shape[5] == len(gr['KW_GRID'])
                assert ALL.shape[6] == len(gr['SQ_GRID'])
                assert ALL.shape[7] == len(gr['WS2_GRID'])
                pinl = [i for i, v in enumerate(fpm)
                        if abs(v - FPM_PIN) < 1e-9]
                assert len(pinl) == 1, ('node 3.0 absent', fpm)
                pin = pinl[0]
                # observed histograms: key D2 of every tables file
                D2 = None
                for spec in scfg['tables']:
                    path, _ = R._npkey(spec, seed, law)
                    z = np.load(path, allow_pickle=True)
                    d = np.asarray(z['D2'], float)
                    if D2 is None:
                        D2 = d
                    else:
                        d2_same &= np.array_equal(D2, d)
                if D2ref is None:
                    D2ref = D2
                else:
                    d2_same &= np.array_equal(D2ref, D2)
                assert D2.shape == (nq,) + LP.shape[8:], D2.shape
                key = (opt, law, seed)
                sets.append(key)
                if grids is None:
                    grids = dict(alpha=list(gS), fpm=list(fpm))
                else:
                    assert np.allclose(grids['alpha'], gS)
                    assert np.allclose(grids['fpm'], fpm)
                # CHECK A
                for q in range(nq):
                    pts = [argmax_pt(ALL, q, FI_MAIN),
                           argmax_pt(ALL, q, FI_MAIN, pin),
                           argmax_pt(ALL, q, FI_C)]
                    for _ in range(NRAND):
                        r = [int(rng.integers(n)) for n in ALL.shape]
                        r[1] = q
                        pts.append(tuple(r))
                    for pt in pts:
                        dlt = abs(fitter_sum(D2[q], LP.at(pt))
                                  - float(ALL[pt]))
                        worstA = max(worstA, dlt) if np.isfinite(dlt) \
                            else np.inf
                        nA += 1
                # the reads
                todo = [(q, FI_MAIN) for q in range(nq)] + [(0, 0)]
                for q, fi in todo:
                    H = argmax_pt(ALL, q, fi)
                    Lp = argmax_pt(ALL, q, fi, pin)
                    lH, lL = LP.at(H), LP.at(Lp)
                    cH, skH = contrib(D2[q], lH)
                    cL, skL = contrib(D2[q], lL)
                    Dm = cH - cL
                    nobs = D2[q].sum(axis=(1, 2))
                    pH, pL = np.exp(np.nan_to_num(lH, nan=-np.inf)), \
                        np.exp(np.nan_to_num(lL, nan=-np.inf))
                    res[key + (q, fi)] = dict(
                        H=H, L=Lp, G=float(ALL[H]) - float(ALL[Lp]),
                        D=Dm, skH=skH, skL=skL,
                        expH=nobs[:, None, None]*pH,
                        expL=nobs[:, None, None]*pL,
                        obs=D2[q])
                    if fi == FI_MAIN:
                        C = argmax_pt(ALL, q, FI_C)
                        lC = LP.at(C)
                        cC, skC = contrib(D2[q], lC)
                        pC = np.exp(np.nan_to_num(lC, nan=-np.inf))
                        res[key + (q, fi)].update(
                            C=C, GC=float(ALL[H]) - float(ALL[C]),
                            DC=cH - cC, skC=skC,
                            expC=nobs[:, None, None]*pC)
    ns = len(sets)
    passA = worstA <= TOL_A
    ok &= passA and d2_same

    def coord(pt):
        a, _, _, y, p, k, s, w = pt
        return (f"a{fnum(grids['alpha'][a])} ff{fnum(gr['FFLY_GRID'][y])} "
                f"p{fnum(grids['fpm'][p])} kw{fnum(gr['KW_GRID'][k])} "
                f"sq{fnum(gr['SQ_GRID'][s])} ws{fnum(gr['WS2_GRID'][w])}")

    def band_sum(M, b=None):
        """(NB, NV, NG) -> per band, summed over the bins (b None) or bin b"""
        X = M.sum(axis=2)
        X = X.sum(axis=0) if b is None else X[b]
        return np.array([X[list(ix)].sum() for _, ix in BANDS])

    # ------------------------------------------------------------ header
    P("DR4 Test 3, descriptive read: which histogram cells pay for the "
      "large noise factor, " + time.strftime('%Y-%m-%d %H:%M:%S UTC',
                                             time.gmtime()))
    P(DESC)
    P(f"config {os.path.relpath(cpath)}; tag {cfg.get('tag')}; source "
      f"{cfg.get('source', 'edr3')}; options {list(cfg['options'])}; laws "
      f"{cfg['laws']}; seeds {cfg['seeds']}; {ns} table sets")
    P(f"grids: alpha {' '.join(fnum(v) for v in grids['alpha'])}; "
      f"companion fractions {' '.join(fnum(v) for v in fg)}; f_pm "
      f"{' '.join(fnum(v) for v in grids['fpm'])}")
    P(f"       KW {gr['KW_GRID']}; SQ {gr['SQ_GRID']}; WS {gr['WS2_GRID']}; "
      f"FF {gr['FFLY_GRID']} (from {', '.join(GRID_SRC)})")
    P(f"H = best point at the companion fraction; L = best point with f_pm "
      f"pinned at {FPM_PIN}; G = lnL(H) - lnL(L); C = best point at "
      f"fraction {fg[FI_C]}; GC = lnL(H) - lnL(C)")
    P("velocity bands (bin index: edges in units of the velocity scale): "
      + '; '.join(f"{nm} {ix[0]}-{ix[-1]}: {VE[ix[0]]:.4f}-"
                  f"{VE[ix[-1] + 1]:.4f}" for nm, ix in BANDS))
    P(f"separation bins [kAU]: {SB}; angle edges [deg]: "
      f"{[fnum(v) for v in GE]}")

    # ------------------------------------------------------------ 1
    P()
    P(f"1. CHECK A (pass mark {TOL_A:g}): fitter rule reproduced from D2 "
      f"and the stored log-probabilities at H and L (fraction "
      f"{fg[FI_MAIN]}), C (fraction {fg[FI_C]}) and {NRAND} random grid "
      f"points,")
    P(f"   every table set and quartile: {nA} points, largest difference "
      f"{worstA:.3e} -> {'PASS' if passA else 'FAIL'}")
    P(f"   CHECK B (exact): D2 identical in all table sets (and in every "
      f"tables file of a set) -> {'PASS' if d2_same else 'FAIL'}")
    P("   D2 totals, quartile x separation bin: " + '; '.join(
        f"Q{q + 1} " + ' '.join(str(int(v)) for v in D2ref[q].sum(axis=(1, 2)))
        + f" (sum {int(D2ref[q].sum())})" for q in range(D2ref.shape[0])))

    # ------------------------------------------------------------ 2
    P()
    P("2. G AND WHERE IT SITS (per table set; G by separation bin | by "
      "velocity band A-E | by angle bin)")
    for key in sets:
        for q, fi in [(q, FI_MAIN) for q in range(D2ref.shape[0])] + [(0, 0)]:
            r = res[key + (q, fi)]
            D = r['D']
            P(f"  [{key[0]} {key[1]} {key[2]}] Q{q + 1} fc{fg[fi]:.2f} "
              f"G {r['G']:8.2f} | H {coord(r['H'])} | L {coord(r['L'])}")
            P("      sep " + ' '.join(f"{v:7.2f}" for v in
                                     D.sum(axis=(1, 2)))
              + " | band " + ' '.join(f"{v:7.2f}" for v in band_sum(D))
              + " | ang " + ' '.join(f"{v:6.2f}" for v in
                                     D.sum(axis=(0, 1)))
              + (f" | skipped bins H {np.nonzero(r['skH'])[0].tolist()} "
                 f"L {np.nonzero(r['skL'])[0].tolist()}"
                 if (r['skH'].any() or r['skL'].any()) else ""))
            if 'C' in r:
                DC = r['DC']
                P(f"      GC {r['GC']:8.2f} | C {coord(r['C'])} (fc"
                  f"{fg[FI_C]:.2f})"
                  + (f" | skipped bins C {np.nonzero(r['skC'])[0].tolist()}"
                     if r['skC'].any() else ""))
                P("      sep " + ' '.join(f"{v:7.2f}" for v in
                                         DC.sum(axis=(1, 2)))
                  + " | band " + ' '.join(f"{v:7.2f}" for v in band_sum(DC))
                  + " | ang " + ' '.join(f"{v:6.2f}" for v in
                                         DC.sum(axis=(0, 1))))

    # ------------------------------------------------------------ 3
    P()
    P(f"3. THIRD QUARTILE, fraction {fg[FI_MAIN]:.2f}: separation bin x "
      "velocity band; observed | expected at L | at H | at C | D | DC "
      "(a skipped bin shows 'skip')")
    for key in sets:
        r = res[key + (2, FI_MAIN)]
        P(f"  [{key[0]} {key[1]} {key[2]}] G {r['G']:.2f} GC {r['GC']:.2f}")
        for b in range(len(SB)):
            o = band_sum(r['obs'], b)
            eL, eH = band_sum(r['expL'], b), band_sum(r['expH'], b)
            eC = band_sum(r['expC'], b)
            dd, dc = band_sum(r['D'], b), band_sum(r['DC'], b)
            cells = []
            for j, (nm, _) in enumerate(BANDS):
                sl = 'skip' if r['skL'][b] else f"{eL[j]:.1f}"
                sh = 'skip' if r['skH'][b] else f"{eH[j]:.1f}"
                sc = 'skip' if r['skC'][b] else f"{eC[j]:.1f}"
                cells.append(f"{nm} {int(o[j])}|{sl}|{sh}|{sc}|{dd[j]:+.2f}"
                             f"|{dc[j]:+.2f}")
            P(f"    sep {b}: " + '  '.join(cells[:3]))
            P(f"           " + '  '.join(cells[3:]))

    # ------------------------------------------------------------ 4
    P()
    P(f"4. SUMMARY OVER THE {ns} TABLE SETS, fraction {fg[FI_MAIN]:.2f}")
    for q in (0, 1, 2):
        G = np.array([res[k + (q, FI_MAIN)]['G'] for k in sets])
        with np.errstate(invalid='ignore', divide='ignore'):
            shs = np.array([res[k + (q, FI_MAIN)]['D'].sum(axis=(1, 2))
                            / res[k + (q, FI_MAIN)]['G'] for k in sets])
            shb = np.array([band_sum(res[k + (q, FI_MAIN)]['D'])
                            / res[k + (q, FI_MAIN)]['G'] for k in sets])
        P(f"  Q{q + 1}: G median {np.median(G):.2f} [min {G.min():.2f}, max "
          f"{G.max():.2f}]; sets with G = 0 (H = L): "
          f"{int(np.sum(G == 0))} of {ns}")
        P("      median share by separation bin: " + ' '.join(
            f"{v:.2f}" for v in np.nanmedian(shs, axis=0))
          + " | by band A-E: " + ' '.join(
            f"{v:.2f}" for v in np.nanmedian(shb, axis=0)))
        GC = np.array([res[k + (q, FI_MAIN)]['GC'] for k in sets])
        with np.errstate(invalid='ignore', divide='ignore'):
            shc = np.array([band_sum(res[k + (q, FI_MAIN)]['DC'])
                            / res[k + (q, FI_MAIN)]['GC'] for k in sets])
        P(f"      GC median {np.median(GC):.2f} [min {GC.min():.2f}, max "
          f"{GC.max():.2f}]; median share of GC by band A-E: " + ' '.join(
              f"{v:.2f}" for v in np.nanmedian(shc, axis=0)))
    r3 = [res[k + (2, FI_MAIN)] for k in sets]
    nh = sum(1 for r in r3 if r['G'] > 0
             and r['D'][1:].sum() > 0.5*r['G'])
    ni1 = sum(1 for r in r3 if r['G'] > 0
              and band_sum(r['D'])[3:].sum() > 0.5*r['G'])
    ni2 = sum(1 for r in r3 if r['G'] > 0
              and band_sum(r['D'])[0] > 0.5*r['G'])
    nj = 0
    for r in r3:
        keep = ~r['skL']
        eE = band_sum(r['expL'][keep])[4]
        oE = band_sum(r['obs'][keep])[4]
        nj += eE < oE
    nk = sum(1 for r in r3 if r['G'] > 10)
    P(f"  (h) third quartile, separation bins beyond 2 kAU carry more than "
      f"half of G: {nh} of {ns} table sets")
    P(f"  (i1) third quartile, bands D and E together carry more than half "
      f"of G: {ni1} of {ns} table sets")
    P(f"  (i2) third quartile, band A carries more than half of G: {ni2} of "
      f"{ns} table sets")
    P(f"  (j) third quartile, expected count at L in band E (non-skipped "
      f"separation bins) below the observed count: {nj} of {ns} table sets")
    P(f"  (k) third quartile, G above 10: {nk} of {ns} table sets")
    nl = 0
    for r in r3:
        keep = ~r['skC']
        nl += band_sum(r['expC'][keep])[4] > band_sum(r['obs'][keep])[4]
    w045 = [i for i, v in enumerate(gr['WS2_GRID']) if abs(v - 0.045) < 1e-12]
    assert len(w045) == 1, gr['WS2_GRID']
    nm_ = sum(1 for r in r3 if r['H'][7] == w045[0])
    P(f"  (l) third quartile, expected count at C in band E (non-skipped "
      f"separation bins) above the observed count: {nl} of {ns} table sets")
    P(f"  (m) third quartile, H has the WS node 0.045: {nm_} of {ns} table "
      f"sets")

    # ----------------------------------------------------------- 4b
    # added after the first run (2026-12-09 13:52:47 UTC), not covered by
    # the statements: D of a cell also grows where H merely predicts more
    # pairs than L. The expected counts sum to the observed total in every
    # separation bin at both points, so Dv = D - (expected at H - expected
    # at L) has the same sum per separation bin as D, and per cell it is
    # half the drop of the Poisson deviance from L to H.
    P()
    P("4b. (added after the first run of 13:52:47 UTC; no statement covers "
      "it) THE SPLIT OF G IN DEVIANCE FORM, fraction "
      f"{fg[FI_MAIN]:.2f}: Dv = D - (expected at H - expected at L)")
    worstC, nskipC = 0.0, 0
    DV = {}
    for q in (0, 1, 2):
        for k in sets:
            r = res[k + (q, FI_MAIN)]
            both = ~(r['skH'] | r['skL'])
            nskipC += int(np.sum(r['skH'] != r['skL']))
            dv = r['D'] - (r['expH'] - r['expL'])
            dv[~both] = 0.0
            worstC = max(worstC, float(np.max(np.abs(
                dv[both].sum(axis=(1, 2)) - r['D'][both].sum(axis=(1, 2))),
                initial=0.0)))
            DV[k + (q,)] = dv
    passC = worstC <= TOL_A
    ok &= passC
    P(f"   CHECK C (pass mark {TOL_A:g}): Dv and D have the same sum in every "
      f"separation bin kept at both points: largest difference "
      f"{worstC:.3e} -> {'PASS' if passC else 'FAIL'}; separation bins "
      f"skipped at exactly one of the two points: {nskipC}")
    for q in (0, 1, 2):
        tot = np.array([band_sum(DV[k + (q,)]) for k in sets])
        wide = np.array([band_sum(DV[k + (q,)][2:]) for k in sets])
        near = np.array([band_sum(DV[k + (q,)][:2]) for k in sets])
        P(f"  Q{q + 1} median over the table sets, bands A-E, all separation "
          f"bins: " + ' '.join(f"{v:+.2f}" for v in np.median(tot, axis=0))
          + " | below 6 kAU: " + ' '.join(
              f"{v:+.2f}" for v in np.median(near, axis=0))
          + " | beyond 6 kAU: " + ' '.join(
              f"{v:+.2f}" for v in np.median(wide, axis=0)))
    P("  third quartile, per table set, Dv by band A-E in the 6-20 kAU bin "
      "| in the 20-50 kAU bin:")
    for k in sets:
        dv = DV[k + (2,)]
        P(f"    [{k[0]} {k[1]} {k[2]}] " + ' '.join(
            f"{v:+.2f}" for v in band_sum(dv, 2)) + " | " + ' '.join(
            f"{v:+.2f}" for v in band_sum(dv, 3)))

    # ------------------------------------------------------------ 5
    P()
    P("5a. NO MODEL: observed share of pairs per velocity band A-E, by "
      "quartile and separation bin (D2)")
    for q in range(D2ref.shape[0]):
        for b in range(len(SB)):
            o = band_sum(D2ref[q], b)
            n = o.sum()
            P(f"  Q{q + 1} sep {b} ({int(n)} pairs): " + ' '.join(
                f"{nm} {v / n:.3f}" if n else f"{nm} -"
                for (nm, _), v in zip(BANDS, o)))
    P()
    P("5b. NO MODEL: sigma_O / velocity scale (16% / 50% / 84%, pairs) by "
      "quartile and separation bin, from the pair-level load R.pairs(cfg)")
    try:
        pp = R.pairs(cfg)
        Ld = pp['L']
        Q = LDR.t3_strata(Ld)
        vs = 0.9417*np.sqrt(Ld['Mtot_d']/Ld['s_d'])
        x = Ld['sig_O']/vs
        s_d = Ld['s_d']
        same = Q['D2'] is not None and all(
            np.array_equal(np.asarray(Q['D2'][q][b], float), D2ref[q, b])
            for q in range(4) for b in range(len(SB)))
        P(f"  pairs loaded: {pp['n']}; quartile histograms of this load equal "
          f"the tables' D2: {'yes' if same else 'NO'} (information, not a "
          f"check)")
        for q in range(4):
            meds = []
            for b, (lo, hi) in enumerate(SB):
                m = Q['qmasks'][q] & (s_d >= lo) & (s_d < hi)
                if m.sum():
                    p16, p50, p84 = np.percentile(x[m], [16, 50, 84])
                    meds.append(p50)
                    P(f"  Q{q + 1} sep {b}: {p16:.4f} / {p50:.4f} / "
                      f"{p84:.4f} ({int(m.sum())} pairs)")
                else:
                    meds.append(np.nan)
                    P(f"  Q{q + 1} sep {b}: no pairs")
            mq = float(np.median(x[Q['qmasks'][q]]))
            P(f"  Q{q + 1} medians x 3.0: " + ' '.join(
                f"{3.0 * v:.4f}" for v in meds)
              + f" (all bins {3.0 * mq:.4f}); x 16.5: " + ' '.join(
                f"{16.5 * v:.4f}" for v in meds)
              + f" (all bins {16.5 * mq:.4f})")
    except Exception as e:  # noqa: BLE001
        P(f"  SECTION 5b SKIPPED: the pair-level load failed "
          f"({type(e).__name__}: {e}); for source dr4 it needs the "
          f"environment of the pull (T3_PULLDIR and the build's variables)")

    P()
    P(f"checks of this script: {'PASS' if ok else 'FAIL'}")
    os.makedirs(os.path.dirname(opath) or '.', exist_ok=True)
    io.open(opath, 'w', encoding='utf-8', newline='\n').write(
        '\n'.join(L) + '\n')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
