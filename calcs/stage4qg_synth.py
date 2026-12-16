# -*- coding: utf-8 -*-
"""
Stage 4QG, part T: can the difference between realizations make the floor?
(plan calcs/stage4qg_spec.md, the dated addition "2026-12-16 07:22 UTC",
section "### Part T"; stored tables, no GPU, EDR3 only, no DR4 table, moves
no credence; its lines are applied here mechanically).

The test of the plan, per family (simple, occupation = BE):
  draw 200 skies from the tables of realization 31 (R0 = tag c20j0s cell 31
  simple, R2 = tag c20j0b cell 31 BE) at amplitude 0 and at the best node of
  the real sky in the joint fit for every other axis (FC, FF, KW shared at
  their joint best values; FPM and SQ of each clean stratum at that
  stratum's best values), with the second width WS set to 0.045 km/s; read
  each sky with the tables of the same realization (own read) and with those
  of realization 101 (R4 = tag c20j0s101, R5 = tag c20j0b101; cross read).
  Quantity: per sky, the share of the posterior of WS on 0.10 km/s or more;
  its median over the 200 skies (16th and 84th percentiles beside it).
Lines: own-read median above 0.20 in a family = VOID (the control); else by
  the cross-read median in both families: MADE BY THE TEMPLATES if at least
  0.50 in both; NOT MADE BY THE TEMPLATES if at most 0.20 in both; UNDECIDED
  otherwise.
Printed without a line: the same with WS truth 0; the median amplitude A,
  the share on amplitude 0 and E of the own and cross reads; the reverse
  direction (drawn from 101 at its own best node, read with 31 and 101).

The best node: that of the real sky on corrected velocities (pairs of
calcs/dr4_t3_read.py with T3_ROT=1, set here before the import, as
calcs/stage4qf_synth.py does), found by the rule of calcs/stage4qg_split.py
item (iii): the maximum over (amplitude, FC, FF, KW, WS) of LNPI + sum over
Q1-Q3 of the maximum over (FPM_q, SQ_q), then each stratum's (FPM, SQ) at
that node. Only the amplitude (set to 0) and WS (set to the truth) are then
replaced; the other axes stay at the node.

A synthetic sky is a set of counts per histogram cell (stratum, separation
bin, velocity bin, angle bin), drawn multinomially per clean stratum and
separation bin with the real numbers of pairs (draw_mocks of
calcs/dr4_t3_read.py). Its table is counts x stored log-probabilities
(strata_mats / strata_from_hist of calcs/dr4_t3_read.py; no rebuild on
corrected velocities is involved). Only Q1-Q3 are drawn: the reader reads
nothing else. Skipped separation bins (NaN in the stored log-probabilities,
the fitter's skip): strata_mats sets them to 0, so a skipped bin adds
nothing at that node of a read (as in the stored tables); a bin that the
DRAWN cell skips gets no pairs and is counted as lost (as in
calcs/stage4qf_synth.py); the number lost is printed (check iv fails if it
is not zero).

The combiner is that of the reader of the stage (calcs/stage4qg_read.py ->
joint() of calcs/stage4qf_edges_read.py, the summand of marg_shared of
calcs/stage11b_r1read.py: Q1-Q3 jointly, FPM and SQ per stratum, FC FF KW WS
shared, the measured companion prior LNPI of the table read, flat over the
13 amplitude nodes and over the nodes of every nuisance axis), with a batch
axis over skies.

Checks:
  (i)    the best node drawn at (realization 31) equals the one printed in
         data/stage4qg_split.txt item (iii), as a string;
  (ii)   for every table loaded: the real sky's stored uncorrected counts
         (D2 of the .npz) through this path (counts x log-probabilities ->
         combiner) return the E and A that the stored table (STD, STDX)
         gives through the same combiner, to 1e-9;
  (ii-b) the batched combiner equals joint()/amp_of()/post_shared() of
         calcs/stage4qf_edges_read.py on the stored table, to 1e-9;
  (ii-c) realization 31: the real sky on corrected velocities through this
         path returns E, A and the WS posterior of data/stage4qg_read_all.txt
         (R0, R2) to every printed digit;
  (iii)  the probabilities of every drawn cell sum to 1 per stratum and
         separation bin, to 1e-9;
  (iv)   the number of pairs per stratum and separation bin of every sky
         equals the real one.

Modes:
  full     (default): needs R4 and R5 with check H1 on record as PASS in
           data/stage4qg.log (as calcs/stage4qg_read.py tests it); writes
           data/stage4qg_synth.txt (env S4QG_SYNTH_OUT for another name;
           an existing output is never overwritten).
  reduced  env S4QG_SYNTH_OWN=1: realization 31 only, own reads only, both
           truths of WS (a test of the path; not a result). Its output must
           be named with S4QG_SYNTH_OUT and lie outside the repository.

run from the repository root:  py -X utf8 calcs/stage4qg_synth.py
"""
import datetime
import io
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

for _k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_ROT',
           'S4QE_STRATA', 'S4QE_STRATA_DIR', 'S4QE_OUT', 'S4QF_OUT',
           'S4QF_EDGES_STANDIN', 'S4QG_STANDIN'):
    if _k in os.environ:
        sys.exit(f"stage 4QG part T: unset {_k} and run again")
os.environ['T3_ROT'] = '1'           # corrected velocities (loader switch)
sys.path.insert(0, HERE)
os.chdir(ROOT)

import numpy as np                    # noqa: E402
from scipy.special import logsumexp   # noqa: E402
import dr4_t3_read as R               # noqa: E402
import stage4qf_edges_read as ER      # noqa: E402  joint, amp_of, post_shared
import stage4qg_read as GR            # noqa: E402  h1_on_record, files_s
import stage4qg_split as SP           # noqa: E402  parse_committed

T0 = time.time()
OWN_ONLY = os.environ.get('S4QG_SYNTH_OWN', '') == '1'
NSKY = 200
SEED0 = 20261216
CHUNK = 100
TOL = 1e-9
CLEAN = (0, 1, 2)
FPM_J = [1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0]
WS_J = [0.0, 0.045, 0.10, 0.20]
FCN = (0.0, 0.10, 0.20, 0.35, 0.50, 0.70)
HI = 2                                # WS nodes 0.10 and 0.20 = "0.10 or more"
TRUTH_WS = (0.045, 0.0)               # the line's truth first
FAMS = ('simple', 'BE')
TAB = {('simple', 31): ('R0', 'c20j0s'), ('BE', 31): ('R2', 'c20j0b'),
       ('simple', 101): ('R4', 'c20j0s101'), ('BE', 101): ('R5', 'c20j0b101')}
SPLIT = 'data/stage4qg_split.txt'
MARK_VOID, MARK_MADE, MARK_NOT = 0.20, 0.50, 0.20

lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(str(s))


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


def fmt(w, grid, nd=4):
    return ', '.join(f"{float(g):g}: {float(x):.{nd}f}" for g, x in zip(grid, w))


# ------------------------------------------------------------ tables
def load_table(law, seed):
    name, tag = TAB[(law, seed)]
    f = GR.files_s(tag, law, seed)
    sc = ER.scfg(f)
    ALL, gS, LNPI = R.load_strata(sc, seed, law)
    LPS = R.load_strata_lpp(sc, seed, law)
    mats, shp, skip = R.strata_mats(LPS)
    del LPS
    assert shp == ALL.shape, (shp, ALL.shape)
    with np.load(f['t9i'], allow_pickle=True) as z:
        D2, FPM, SQ = z['D2'], z['FPM'], z['SQ']
    with np.load(f['t9j'], allow_pickle=True) as z:
        assert np.array_equal(z['D2'], D2), 'D2 of 9i and 9j differ'
    assert [float(x) for x in FPM] == FPM_J, FPM
    assert shp[7] == len(WS_J), shp
    return dict(name=name, tag=tag, law=law, seed=seed, ALL=ALL,
                gS=np.asarray(gS, float), LNPI=LNPI, mats=mats, shp=shp,
                skip=skip, D2=D2, SQ=SQ)


def table_of(Hq, T):
    """Hq {q: (B, nb)} counts -> lnL tables (B, A, NQ, FC, FF, FPM, KW, SQ,
    WS): counts x log-probabilities (strata_from_hist)"""
    return R.strata_from_hist(Hq, T['mats'], T['shp'])


# ------------------------------------------------------------ combiner
def combine(Tb, LNPI):
    """Tb (B, A, NQ, FC, FF, FPM, KW, SQ, WS) -> J (B, A, FC, FF, KW, WS):
    joint() of calcs/stage4qf_edges_read.py with a batch axis (LNPI, then
    Q1, Q2, Q3 added in that order; the cell counts of lse_cells left at 1,
    as there)"""
    S = LNPI[None, None, :, None, None, None]
    for q in CLEAN:
        S = S + logsumexp(Tb[:, :, q], axis=(4, 6))
    return S


def summ(J, agrid):
    """-> dict of (B,) arrays: E, A, p0 (share on amplitude 0), hi (share
    of the WS posterior on 0.10 km/s or more), and pws (B, 4), pa (B, 13)"""
    i0 = int(np.argmin(np.abs(agrid - 0.0)))
    i5 = int(np.argmin(np.abs(agrid - 0.5)))
    assert agrid[i0] == 0.0 and abs(agrid[i5] - 0.5) < 1e-12
    lzA = logsumexp(J, axis=(2, 3, 4, 5))
    pa = np.exp(lzA - logsumexp(lzA, axis=1, keepdims=True))
    lzW = logsumexp(J, axis=(1, 2, 3, 4))
    pws = np.exp(lzW - logsumexp(lzW, axis=1, keepdims=True))
    return dict(E=-(lzA[:, i5] - lzA[:, i0]), A=pa @ agrid, p0=pa[:, i0],
                hi=pws[:, HI:].sum(axis=1), pws=pws, pa=pa)


def read_counts(Hq, T):
    """skies (counts) read by the reader with the tables T, in chunks"""
    B = next(iter(Hq.values())).shape[0]
    parts = []
    for s in range(0, B, CHUNK):
        sub = {q: Hq[q][s:s + CHUNK] for q in CLEAN}
        Tb = table_of(sub, T)
        parts.append(summ(combine(Tb, T['LNPI']), T['gS']))
        del Tb
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


# ------------------------------------------------------------ best node
def best_node(ALL, LNPI):
    """the rule of calcs/stage4qg_split.py item (iii)"""
    best = None
    for ai in range(ALL.shape[0]):
        M = LNPI[:, None, None, None].copy()
        for q in CLEAN:
            M = M + ALL[ai, q].max(axis=(2, 4))
        k = np.unravel_index(int(np.argmax(M)), M.shape)
        if best is None or M[k] > best[0]:
            best = (float(M[k]), ai, k)
    _, ab, (fc, ff, kw, ws) = best
    node = {}
    for q in CLEAN:
        T = ALL[ab, q, fc, ff, :, kw, :, ws]
        pi, si = np.unravel_index(int(np.argmax(T)), T.shape)
        node[q] = (int(pi), int(si))
    return dict(ab=int(ab), fc=int(fc), ff=int(ff), kw=int(kw), ws=int(ws),
                node=node)


def node_str(name, bn, agrid):
    """the line of data/stage4qg_split.txt item (iii), same format"""
    return (f"  {name}: best node amplitude {agrid[bn['ab']]:g}, FC "
            f"{FCN[bn['fc']]:g}, FF index {bn['ff']}, KW index {bn['kw']}, "
            f"WS {WS_J[bn['ws']]:g}; " + ', '.join(
                f"Q{q + 1} FPM {FPM_J[bn['node'][q][0]]:g} SQ index "
                f"{bn['node'][q][1]}" for q in CLEAN))


def split_node_line(name):
    txt = io.open(SPLIT, encoding='utf-8').read().split('\n')
    i = next(j for j, l in enumerate(txt) if l.startswith(
        'PRINTED WITHOUT A LINE (iii)'))
    for l in txt[i:]:
        if l.startswith(f"  {name}: best node "):
            return l
    return None


# ------------------------------------------------------------ draws
def draw(T, bn, wsi, cq, seed, nsb, shape):
    """NSKY skies from the cell (amplitude 0, the node's FC FF KW, each
    stratum's FPM SQ, WS index wsi) of the tables T; cq {q: real pairs per
    separation bin} -> (Hq, lost, largest |sum p - 1|, counts ok)"""
    rng = np.random.default_rng(seed)
    ai0 = int(np.argmin(np.abs(T['gS'])))
    assert T['gS'][ai0] == 0.0
    Hq, lost, dmax, ok = {}, 0, 0.0, True
    for q in CLEAN:
        pi, si = bn['node'][q]
        cell = (ai0, bn['fc'], bn['ff'], pi, bn['kw'], si, wsi)
        row = R.cell_row(T['shp'], cell)
        sk = T['skip'][q][row]
        lp_raw = T['mats'][q][row]
        nv = T['mats'][q].shape[1] // nsb
        ps = np.exp(lp_raw).reshape(nsb, -1).sum(axis=1)
        if (~sk).any():
            dmax = max(dmax, float(np.max(np.abs(ps[~sk] - 1.0))))
        c = np.where(sk, 0, cq[q])
        lost += int(cq[q].sum() - c.sum())
        lp = np.where(np.repeat(sk, nv), -np.inf, lp_raw)
        H = R.draw_mocks(rng, lp, c, NSKY, shape)
        got = H.reshape(NSKY, nsb, -1).sum(axis=2)
        ok = ok and bool(np.all(got == cq[q][None, :]))
        Hq[q] = H
    return Hq, lost, dmax, ok


def stats(x):
    p = np.percentile(x, [16, 50, 84])
    return float(p[1]), float(p[0]), float(p[2])


# ------------------------------------------------------------ main
def main():
    outp = os.environ.get('S4QG_SYNTH_OUT', '')
    if OWN_ONLY and not outp:
        sys.exit("stage 4QG part T: the reduced mode needs S4QG_SYNTH_OUT "
                 "(a file outside the repository)")
    outp = (outp or 'data/stage4qg_synth.txt').replace('\\', '/')
    outabs = outp if os.path.isabs(outp) else os.path.join(ROOT, outp)
    inrepo = os.path.abspath(outabs).lower().startswith(ROOT.lower())
    if OWN_ONLY and inrepo:
        sys.exit("stage 4QG part T: the reduced mode writes outside the "
                 "repository only")
    if os.path.exists(outabs):
        sys.exit(f"stage 4QG part T: {outp if inrepo else 'the output'} "
                 "exists and is not overwritten; name a new output with env "
                 "S4QG_SYNTH_OUT")
    seeds = (31,) if OWN_ONLY else (31, 101)
    if not OWN_ONLY:
        for law in FAMS:
            name, tag = TAB[(law, 101)]
            f = GR.files_s(tag, law, 101)
            if not all(os.path.exists(p) for p in f.values()):
                sys.exit(f"stage 4QG part T: {name} (tag {tag}) is not "
                         "complete; nothing written")
            h1 = GR.h1_on_record(tag)
            if h1 != 'PASS':
                sys.exit(f"stage 4QG part T: check H1 of {name} (tag {tag}) "
                         f"is {'FAIL' if h1 == 'FAIL' else 'not on record'} "
                         f"in {GR.QLOG}; the cross reads are not made; "
                         "nothing written")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')

    out("STAGE 4QG, PART T: can the difference between realizations make the "
        "floor? (plan calcs/stage4qg_spec.md, addition 2026-12-16 07:22 UTC, "
        f"Part T; lines applied mechanically). Run {stamp}. Script "
        "calcs/stage4qg_synth.py. Stored tables only; EDR3 only; no DR4 "
        "table; no GPU; moves no credence.")
    if OWN_ONLY:
        out("REDUCED MODE (S4QG_SYNTH_OWN=1): realization 31 only, own reads "
            "only; a TEST OF THE PATH, not a result; no line is decided.")
    out("Tables: realization 31 = R0 (tag c20j0s, simple), R2 (tag c20j0b, "
        "BE); realization 101 = R4 (tag c20j0s101, simple), R5 (tag "
        "c20j0b101, BE); joint noise grid FPM " + ', '.join(
            f'{x:g}' for x in FPM_J) + "; WS " + ', '.join(
            f'{x:g}' for x in WS_J) + " km/s.")
    out("Read: the combiner of calcs/stage4qg_read.py (Q1-Q3 jointly, FPM and "
        "SQ per stratum, FC FF KW WS shared, the measured companion prior of "
        "the table read, flat over the 13 amplitude nodes and every nuisance "
        "axis); a sky's table = its counts x the stored log-probabilities. "
        "Per sky: hi = share of the WS posterior on 0.10 km/s or more (nodes "
        "0.10 and 0.20); A = marginal amplitude; p0 = share of the amplitude "
        "posterior on 0; E = -(lnZ(0.5) - lnZ(0)).")
    out(f"Skies: {NSKY} per family, direction and truth; multinomial per "
        "clean stratum (Q1-Q3) and separation bin at the real numbers of "
        "pairs (draw_mocks of calcs/dr4_t3_read.py; Q4 is not drawn, the "
        "reader does not read it). Seed (numpy default_rng) = "
        f"{SEED0} + 1000*d + 100*f + t, d = 0 drawn from 31 / 1 drawn from "
        "101, f = 0 simple / 1 BE, t = 0 WS truth 0.045 / 1 WS truth 0. The "
        "same skies are read with both realizations' tables.")
    out("Skipped separation bins (NaN in the stored log-probabilities): set "
        "to 0 in the read (they add nothing at that node, as in the stored "
        "tables); a bin skipped by the drawn cell gets no pairs and is "
        "counted as lost (calcs/stage4qf_synth.py).")
    out('')

    # ------------------------------------------------ real corrected sky
    pp = R.pairs({'source': 'edr3'})
    assert R.rot_on() and bool(pp['L']['rot']), 'T3_ROT not in effect'
    assert pp['same'], 'per-pair cells do not rebuild the loader histogram'
    _, H0q = R.boot_hists(pp, 1, list(CLEAN), identity=True)
    nsb = pp['shape'][0]
    cq = {q: pp['dq'][q].reshape(nsb, -1).sum(axis=1).astype(np.int64)
          for q in CLEAN}
    out(f"pairs {pp['n']} (corrected velocities, T3_ROT=1); real pairs per "
        "clean stratum and separation bin (0.2-2, 2-6, 6-20, 20-50 kAU): "
        + '; '.join(f"Q{q + 1} {cq[q].tolist()}" for q in CLEAN))
    out('')
    com = SP.parse_committed()

    RES = {}
    for ifam, law in enumerate(FAMS):
        TT = {}
        for seed in seeds:
            T = load_table(law, seed)
            TT[seed] = T
            nm = T['name']
            out(f"[{law}] tables {nm} (tag {T['tag']}, realization {seed}) "
                f"loaded, shape {T['shp']} ({time.time() - T0:.0f} s)")
            # (ii) stored uncorrected counts through this path
            HD = {q: T['D2'][q].reshape(1, -1).astype(float) for q in CLEAN}
            TbD = table_of(HD, T)
            sD = summ(combine(TbD, T['LNPI']), T['gS'])
            sS = summ(combine(T['ALL'][None], T['LNPI']), T['gS'])
            dE = abs(float(sD['E'][0] - sS['E'][0]))
            dA = abs(float(sD['A'][0] - sS['A'][0]))
            dT = float(np.max(np.abs(TbD[0][:, list(CLEAN)]
                                     - T['ALL'][:, list(CLEAN)])))
            check(f"ii-{nm}", dE <= TOL and dA <= TOL,
                  f"{nm}: stored uncorrected counts D2 x log-probabilities "
                  f"-> E {sD['E'][0]:.9f}, A {sD['A'][0]:.9f}; stored table "
                  f"-> E {sS['E'][0]:.9f}, A {sS['A'][0]:.9f}; |dE| "
                  f"{dE:.2e}, |dA| {dA:.2e} (bar {TOL:g}); largest |table "
                  f"difference| Q1-Q3 {dT:.2e}")
            # (ii-b) batched combiner against the reader's functions
            J = ER.joint(T['ALL'], T['LNPI'], R.C11B['lse_cells'])
            aJ, _ = ER.amp_of(J, T['gS'])
            pws = ER.post_shared(J, 'ws')
            lz = logsumexp(J, axis=(1, 2, 3, 4))
            i0 = int(np.argmin(np.abs(T['gS'])))
            i5 = int(np.argmin(np.abs(T['gS'] - 0.5)))
            Eref = -(float(lz[i5] - lz[i0]))
            d = max(abs(aJ - sS['A'][0]), abs(Eref - sS['E'][0]),
                    float(np.max(np.abs(pws - sS['pws'][0]))))
            check(f"ii-b-{nm}", d <= TOL,
                  f"{nm}: the batched combiner against joint(), amp_of(), "
                  f"post_shared() of calcs/stage4qf_edges_read.py on the "
                  f"stored table: largest |difference| in E, A, WS posterior "
                  f"{d:.2e} (bar {TOL:g})")
            # the real sky on corrected velocities
            TbR = table_of({q: H0q[q] for q in CLEAN}, T)
            T['real'] = TbR[0]
            sR = summ(combine(TbR, T['LNPI']), T['gS'])
            if seed == 31:
                c = com[nm]
                mine = dict(E=f"{sR['E'][0]:.5f}", A=f"{sR['A'][0]:.6f}",
                            pws=fmt(sR['pws'][0], WS_J))
                bad = [k for k in mine if mine[k] != c[k]]
                check(f"ii-c-{nm}", not bad,
                      f"{nm}, real sky on corrected velocities through this "
                      f"path: E {mine['E']} (committed {c['E']}), A "
                      f"{mine['A']} (committed {c['A']}), WS {mine['pws']} "
                      f"(committed {c['pws']}; data/stage4qg_read_all.txt)")
            else:
                out(f"  {nm}, real sky on corrected velocities through this "
                    f"path (description; no committed read of {nm} to compare "
                    f"with here): E {sR['E'][0]:.5f}, A {sR['A'][0]:.6f}, "
                    f"share on amplitude 0 {sR['p0'][0]:.4f}, WS "
                    f"{fmt(sR['pws'][0], WS_J)}")
            bn = best_node(T['real'], T['LNPI'])
            T['bn'] = bn
            s = node_str(nm, bn, T['gS'])
            if seed == 31:
                ref = split_node_line(nm)
                check(f"i-{nm}", s == ref,
                      f"best node of the real sky (rule of "
                      f"calcs/stage4qg_split.py item iii) equals the line of "
                      f"{SPLIT}: this script '{s.strip()}'; {SPLIT} "
                      f"'{(ref or 'not found').strip()}'")
            else:
                out(f"  {nm} best node (description; drawn at in the reverse "
                    f"direction): {s.strip()}")
            fixed = []
            if T['gS'][bn['ab']] != 0.0:
                fixed.append(f"amplitude {T['gS'][bn['ab']]:g} -> 0")
            if WS_J[bn['ws']] != 0.045:
                fixed.append(f"WS {WS_J[bn['ws']]:g} -> 0.045 (and 0)")
            out(f"  {nm}: the draw replaces at the best node only "
                + ('; '.join(fixed) if fixed else
                   "nothing for the truth WS 0.045 (the best node already has"
                   " amplitude 0 and WS 0.045); WS -> 0 for the second truth"))
            del TbD, TbR
        out('')

        # ------------------------------------------------ skies
        for idir, sd in enumerate(seeds):
            Tg = TT[sd]
            reads = [('own', TT[sd])] + ([] if OWN_ONLY else
                                         [('cross', TT[101 if sd == 31 else 31])])
            for it, tws in enumerate(TRUTH_WS):
                wsi = WS_J.index(tws)
                seed = SEED0 + 1000*idir + 100*ifam + it
                t1 = time.time()
                Hq, lost, dp, okc = draw(Tg, Tg['bn'], wsi, cq, seed, nsb,
                                         pp['shape'])
                key = (law, sd, tws)
                check(f"iii-{Tg['name']}-ws{tws:g}", dp <= TOL,
                      f"drawn cells of {Tg['name']} (WS {tws:g}): largest "
                      f"|sum of probabilities per stratum and separation bin "
                      f"- 1| {dp:.2e} (bar {TOL:g})")
                check(f"iv-{Tg['name']}-ws{tws:g}", okc and lost == 0,
                      f"{NSKY} skies of {Tg['name']} (WS {tws:g}, seed "
                      f"{seed}): pairs per stratum and separation bin equal "
                      f"the real ones in every sky: {'yes' if okc else 'NO'};"
                      f" pairs lost to skipped bins per sky {lost}")
                for rd, Tr in reads:
                    RES[key + (rd,)] = dict(r=read_counts(Hq, Tr),
                                            tab=Tr['name'], seed=seed)
                out(f"  [{law}] drawn from {Tg['name']} (WS truth {tws:g}, "
                    f"seed {seed}), read "
                    + ', '.join(f"{rd} ({Tr['name']})" for rd, Tr in reads)
                    + f" ({time.time() - t1:.0f} s)")
                del Hq
        del TT
        out('')

    # ------------------------------------------------ table
    out("TABLE per family, direction, truth of WS and read: median [16th, "
        "84th percentile] over the skies of hi (share of the WS posterior on "
        "0.10 km/s or more); medians of A, p0 (share on amplitude 0), E")
    for law in FAMS:
        for sd in seeds:
            for tws in TRUTH_WS:
                for rd in ('own', 'cross'):
                    k = (law, sd, tws, rd)
                    if k not in RES:
                        continue
                    r, tab = RES[k]['r'], RES[k]['tab']
                    m, lo, hi = stats(r['hi'])
                    out(f"  {law:<6} drawn from {TAB[(law, sd)][0]} WS "
                        f"{tws:<5g} {rd:<5} read ({tab}): hi {m:.4f} "
                        f"[{lo:.4f}, {hi:.4f}]; A {np.median(r['A']):.4f}; "
                        f"p0 {np.median(r['p0']):.4f}; E "
                        f"{np.median(r['E']):+.3f} [{np.percentile(r['E'], 16):+.3f}"
                        f", {np.percentile(r['E'], 84):+.3f}]")
                    mw = np.mean(r['pws'], axis=0)
                    out(f"           mean WS posterior over the skies: "
                        f"{fmt(mw, WS_J)}")
    out('')

    # ------------------------------------------------ lines
    out("LINES OF PART T (drawn from realization 31, WS truth 0.045; "
        "applied mechanically)")
    own = {law: stats(RES[(law, 31, 0.045, 'own')]['r']['hi'])[0]
           for law in FAMS}
    void = [law for law in FAMS if own[law] > MARK_VOID]
    out("  control, own-read median of hi (VOID if above 0.20): " + ', '.join(
        f"{law} {own[law]:.4f}" for law in FAMS)
        + (f" -> VOID ({', '.join(void)})" if void else " -> not VOID"))
    if OWN_ONLY:
        out("  the line on the cross read is NOT DECIDED in the reduced mode "
            "(realization 101 not read)")
    else:
        cr = {law: stats(RES[(law, 31, 0.045, 'cross')]['r']['hi'])[0]
              for law in FAMS}
        if void:
            word = 'VOID'
        elif all(cr[law] >= MARK_MADE for law in FAMS):
            word = 'MADE BY THE TEMPLATES'
        elif all(cr[law] <= MARK_NOT for law in FAMS):
            word = 'NOT MADE BY THE TEMPLATES'
        else:
            word = 'UNDECIDED'
        out("  cross-read median of hi (MADE if at least 0.50 in both "
            "families; NOT MADE if at most 0.20 in both; UNDECIDED otherwise):"
            " " + ', '.join(f"{law} {cr[law]:.4f}" for law in FAMS))
        out(f"  OUTCOME: {word}")
        out(f"  My statements (plan): NOT MADE BY THE TEMPLATES 0.50; "
            f"UNDECIDED 0.25; MADE 0.25 -> {word}")
    out("  printed without a line: every other row of the table above (WS "
        "truth 0, the medians of A, p0 and E"
        + ("" if OWN_ONLY else ", the reverse direction drawn from 101")
        + ")")
    out('')
    nbad = [n for n, ok in CHECKS if not ok]
    out(f"run time {(time.time() - T0) / 60:.1f} min (CPU)")
    out("Moves no credence; changes no wording by itself.")
    out(f"checks: {len(CHECKS) - len(nbad)} of {len(CHECKS)} PASS"
        + (f"; FAILED: {', '.join(nbad)}" if nbad else ''))
    with io.open(outabs, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')
    print(f"saved: {outp if inrepo else 'the output named by S4QG_SYNTH_OUT'}")
    sys.exit(1 if nbad else 0)


if __name__ == '__main__':
    main()
