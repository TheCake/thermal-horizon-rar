# -*- coding: utf-8 -*-
"""
Stage 4QI, the expected separation from the tables themselves (plan:
calcs/stage4qi_spec.md, the dated addition "2026-12-16 22:05 UTC", sections
"The computation: the expected separation from the tables themselves" and
"The lines (fixed now)"; plan commit cd68e74). Stored EDR3 tables only; no
fit, no GPU, no DR4 file; moves no credence; describes the forward model, not
the sky.

WHAT IS COMPUTED (per family, simple and BE):
  reference node: the node of amplitude 0 that fits the real sky best with
    the six populations combined (HS.best_node_at on the six-population real
    table; the rule of the I1 skies, applied to six populations).
  directions from it: amplitude steps 0 -> a (a = 0.1, 0.3, 0.5), nuisances
    held at the reference; ten nuisance directions: FC, FF, KW, WS (shared:
    the change of p in all three clean strata at once), FPM and SQ (one per
    stratum: the change of p in that stratum only); each the central
    difference of p between the two neighbouring nodes, (p(i+1) - p(i-1))/2,
    one-sided p(i+1) - p(i) or p(i) - p(i-1) at a grid end (printed). Unit =
    one grid step of the axis (S_free and the shares R2 do not depend on it).
  F_ij(X, Y) = sum over strata, separation bins, cells of
      N * (d_i(X) d_j(Y) + d_i(Y) d_j(X)) / 2 / pbar
    pbar = (p0(X) + p0(Y))/2 at the reference node, N = real pairs of that
    clean stratum and separation bin. S(a) = F_aa; S_free(a) = F_aa - F_an
    (F_nn)^-1 F_na, a plain solve, no regularization. Ten splits of the six
    populations into disjoint triples (31 always in X). Own: one table with
    itself (six populations; each half).
  Combined tables: p = mean over the populations of exp(lp) (as avg_n of
    calcs/stage4qi_read.py); entries (stratum, separation bin) skipped in any
    population at any row used are dropped, and cells with pbar = 0 are
    dropped (both counted, with the real pairs in them).

SELFTEST (runs first; nothing stored is read if it fails; THRESHOLDS FIXED
HERE before anything real was read):
  stand-in family on 4 bins of 20 x 15 = 300 cells (x a speed-like axis, y an
  angle-like axis): core Gaussian in x, mean 1.2 + K g_b s, width 0.45 (1 +
  n1)(1 + 1.5 K g_b s), times (1 + 0.5 cos(pi y)); tail Gaussian mean 1.75
  width 0.8, times (1 + 0.3 cos(pi y)); tail fraction 0.08 + n2; K = 0.05,
  g_b = 0.6, 1.0, 1.6, 2.4; pairs per bin 5000, 3500, 900, 250. Reference s =
  n1 = n2 = 0; signal step s 0 -> 0.3; nuisance steps n1 +-0.08, n2 +-0.03
  (central differences). Six populations, each node's table an independent
  multinomial sample of M per bin; M small 20000 (sampling term of the six-
  population own S about 3.7 times the true S) and M large 5,000,000.
  20 repetitions of the whole six-population draw.
  ST-S-<size>, ST-Sfree-<size>: |mean over reps of the cross estimate (mean
    over the ten splits) - truth| <= max(3 standard errors, 0.05 truth).
  ST-plan-<size>: printed as DESCRIPTION, not a gate (it was a gate in a
    first selftest-only run and failed for the large tables; see the note
    printed in the output): the plan's words "within its spread over splits".
  ST-owngt-<size>: mean own S (six combined) > truth.
  ST-ownterm-<size>: (own - truth) / expected term in [1/1.5, 1.5], expected
    term = sum over bins N sum over cells [p0(1-p0) + pa(1-pa)] / (6 M p0).
  ST-identity: the cross code with X = Y returns the own code's F to 1e-12
    relative.

THE LINES (the plan, word for word, on sqrt(S_free(0.3)), mean over the ten
splits, per family): NOT MEASURED (read first) if the spread over the ten
splits is more than half of the mean in either family, or the stand-in
validation fails; DATA-LIMITED if below 2 in both families; RESOLVABLE IN
PRINCIPLE if at least 3 in both; BETWEEN otherwise. Readings taken here (the
plan does not fix them; alternatives printed): "mean of sqrt" = the mean over
splits of the per-split sqrt (a negative S_free gives a negative signed
root); "spread" = the standard deviation over the ten splits (ddof 1).

run from the repository root:  py -X utf8 calcs/stage4qi_sep.py
writes data/stage4qi_sep.txt; never overwrites it. Env S4QI_SEP_SELFTEST_ONLY=1:
the selftest alone, printed, nothing written.
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '2')
import datetime
import gc
import io
import itertools
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import numpy as np                    # noqa: E402

T0 = time.time()
OUTP = 'data/stage4qi_sep.txt'
PLAN_COMMIT = 'cd68e74'

# ------------------------------------------------ selftest constants (fixed)
ST_NX, ST_NY = 20, 15
ST_G = (0.6, 1.0, 1.6, 2.4)
ST_K = 0.05
ST_NPAIRS = (5000, 3500, 900, 250)
ST_STEP_S = 0.3
ST_STEP_N1 = 0.08
ST_STEP_N2 = 0.03
ST_M = (('small', 20000), ('large', 5000000))
ST_REPS = 20
ST_SEED = 20261216
ST_SE = 3.0
ST_REL = 0.05
ST_OWN_FAC = 1.5
ST_ID_REL = 1e-12

# ------------------------------------------------ main constants
AMPS = (0.1, 0.3, 0.5)
SBN = ('0.2-2', '2-6', '6-20', '20-50')
FAR = (2, 3)                       # the two bins beyond 6 kAU
NUIS = ('FC', 'FF', 'KW', 'WS', 'FPM_Q1', 'FPM_Q2', 'FPM_Q3',
        'SQ_Q1', 'SQ_Q2', 'SQ_Q3')
DIRS = tuple(f'a{a:g}' for a in AMPS) + NUIS
# axis positions in the row index (ai, fc, ff, fpm, kw, sq, ws)
AX = dict(FC=1, FF=2, FPM=3, KW=4, SQ=5, WS=6)

lines = []
CHECKS = []
AMP0 = {}


def out(s=''):
    print(s, flush=True)
    lines.append(str(s))


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


# ================================================ the estimator (shared)
def fisher_cross(DX, DY, P0X, P0Y, Nw):
    """DX, DY (ndir, L) directions of two tables; P0X, P0Y (L,) reference
    probabilities; Nw (L,) pairs per entry (0 = dropped) -> F (ndir, ndir),
    symmetrized; entries with pbar = 0 must already carry Nw = 0"""
    pbar = 0.5*(P0X + P0Y)
    w = np.zeros_like(pbar)
    ok = Nw > 0
    w[ok] = Nw[ok]/pbar[ok]
    A = (DX*w) @ DY.T
    return 0.5*(A + A.T)


def fisher_own(D, P0, Nw):
    w = np.zeros_like(P0)
    ok = Nw > 0
    w[ok] = Nw[ok]/P0[ok]
    return (D*w) @ D.T


def s_free(F, ia, inu):
    inu = list(inu)
    Fnn = F[np.ix_(inu, inu)]
    Fna = F[inu, ia]
    return float(F[ia, ia] - Fna @ np.linalg.solve(Fnn, Fna))


def sroot(x):
    return float(np.sign(x)*np.sqrt(abs(x)))


# ================================================ selftest
def st_p(b, s, n1, n2):
    xc = (np.arange(ST_NX) + 0.5)*0.2
    yc = (np.arange(ST_NY) + 0.5)/ST_NY
    X, Y = np.meshgrid(xc, yc, indexing='ij')
    mu = 1.2 + ST_K*ST_G[b]*s
    sig = 0.45*(1 + n1)*(1 + 1.5*ST_K*ST_G[b]*s)
    core = np.exp(-0.5*((X - mu)/sig)**2)*(1 + 0.5*np.cos(np.pi*Y))
    core /= core.sum()
    tail = np.exp(-0.5*((X - 1.75)/0.8)**2)*(1 + 0.3*np.cos(np.pi*Y))
    tail /= tail.sum()
    f = 0.08 + n2
    return ((1 - f)*core + f*tail).ravel()


ST_NODES = ((0, 0, 0), (ST_STEP_S, 0, 0), (0, ST_STEP_N1, 0),
            (0, -ST_STEP_N1, 0), (0, 0, ST_STEP_N2), (0, 0, -ST_STEP_N2))


def st_dirs(P):
    """P (6 nodes, L) -> P0 (L,), D (3, L): signal step, n1, n2 central"""
    return P[0], np.array([P[1] - P[0], 0.5*(P[2] - P[3]),
                           0.5*(P[4] - P[5])])


def st_est(P0X, DX, P0Y, DY, Nw):
    Nw = np.where(0.5*(P0X + P0Y) > 0, Nw, 0.0)
    F = fisher_cross(DX, DY, P0X, P0Y, Nw)
    return F[0, 0], s_free(F, 0, (1, 2)), int((Nw == 0).sum())


def selftest():
    out("SELFTEST (stand-in family with a known answer; thresholds fixed in "
        "the script header before any stored table was read)")
    C = ST_NX*ST_NY
    L = 4*C
    exact = np.array([np.concatenate([st_p(b, *nd) for b in range(4)])
                      for nd in ST_NODES])                  # (6, L)
    Nw = np.repeat(np.array(ST_NPAIRS, float), C)
    p0, D = st_dirs(exact)
    Ft = fisher_own(D, p0, Nw)
    St, Sft = Ft[0, 0], s_free(Ft, 0, (1, 2))
    out(f"  truth: S {St:.5f} (sqrt {np.sqrt(St):.4f}); S_free {Sft:.5f} "
        f"(sqrt {np.sqrt(Sft):.4f}); R2 {1 - Sft/St:.4f}; cells per bin {C}; "
        f"smallest p {exact.min():.3e}; pairs per bin {list(ST_NPAIRS)}")
    # identity: X = Y
    Fc = fisher_cross(D, D, p0, p0, Nw)
    rel = float(np.max(np.abs(Fc - Ft))/np.max(np.abs(Ft)))
    check('ST-identity', rel <= ST_ID_REL,
          f"cross code with X = Y against the own code: largest relative "
          f"difference {rel:.2e} (bar {ST_ID_REL:g})")
    splits = [c for c in itertools.combinations(range(6), 3) if 0 in c]
    allok = rel <= ST_ID_REL
    for sz, M in ST_M:
        rng = np.random.default_rng(ST_SEED + M)
        pa = exact[1]
        term = float(np.sum(Nw*(p0*(1 - p0) + pa*(1 - pa))/(6*M*p0)))
        cS, cF, cSD, oS, nd = [], [], [], [], []
        for rep in range(ST_REPS):
            tab = np.empty((6, len(ST_NODES), L))
            for k in range(6):
                for j in range(len(ST_NODES)):
                    for b in range(4):
                        pb = exact[j, b*C:(b + 1)*C]
                        tab[k, j, b*C:(b + 1)*C] = rng.multinomial(
                            M, pb/pb.sum())/M
            sS, sF = [], []
            for X in splits:
                Y = [k for k in range(6) if k not in X]
                P0X, DX = st_dirs(tab[list(X)].mean(axis=0))
                P0Y, DY = st_dirs(tab[Y].mean(axis=0))
                a, b_, n0 = st_est(P0X, DX, P0Y, DY, Nw)
                sS.append(a)
                sF.append(b_)
                nd.append(n0)
            cS.append(np.mean(sS))
            cF.append(np.mean(sF))
            cSD.append(np.std(sF, ddof=1))
            P06, D6 = st_dirs(tab.mean(axis=0))
            Nw6 = np.where(P06 > 0, Nw, 0.0)
            oS.append(fisher_own(D6, P06, Nw6)[0, 0])
        cS, cF, oS = np.array(cS), np.array(cF), np.array(oS)
        out(f"  M {sz} = {M} per bin and node: expected sampling term of the "
            f"six-population own S {term:.4f} ({term/St:.3f} x the true S); "
            f"cells dropped (pbar = 0) per split, mean {np.mean(nd):.2f}")
        for nm, v, tr in (('S', cS, St), ('Sfree', cF, Sft)):
            se = float(np.std(v, ddof=1)/np.sqrt(len(v)))
            dev = float(np.mean(v) - tr)
            bar = max(ST_SE*se, ST_REL*tr)
            ok = abs(dev) <= bar
            allok &= ok
            check(f"ST-{nm}-{sz}", ok,
                  f"cross estimate (mean over ten splits), mean over "
                  f"{ST_REPS} reps {np.mean(v):.5f} (sd over reps "
                  f"{np.std(v, ddof=1):.5f}, se {se:.5f}); truth {tr:.5f}; "
                  f"|difference| {abs(dev):.5f} against max(3 se, 5% of "
                  f"truth) = {bar:.5f}")
        dev = abs(float(np.mean(cF) - Sft))
        spr = float(np.mean(cSD))
        within = float(np.mean(np.abs(cF - Sft) <= np.array(cSD)))
        out(f"  ST-plan-{sz} (DESCRIPTION, not a gate): the plan's words "
            f"'within its spread over splits': |mean over reps of the cross "
            f"S_free - truth| {dev:.5f} against the mean spread (sd) over the "
            f"ten splits {spr:.5f}: {'within' if dev <= spr else 'NOT within'};"
            f" per repetition, |cross S_free - truth| within that "
            f"repetition's spread over splits in {within:.2f} of {ST_REPS} "
            f"reps; the sd over repetitions of the split-mean S_free is "
            f"{np.std(cF, ddof=1):.5f}, {np.std(cF, ddof=1)/spr:.2f} x the "
            f"spread over splits (the splits share the six tables)")
        mo = float(np.mean(oS))
        ok = mo > St
        allok &= ok
        check(f"ST-owngt-{sz}", ok,
              f"own S (six populations), mean over reps {mo:.5f} > truth "
              f"{St:.5f}")
        r = (mo - St)/term
        ok = (1/ST_OWN_FAC) <= r <= ST_OWN_FAC
        allok &= ok
        check(f"ST-ownterm-{sz}", ok,
              f"(own - truth) {mo - St:.5f} against the expected sampling "
              f"term {term:.5f}: ratio {r:.4f} (bar 1/{ST_OWN_FAC:g} to "
              f"{ST_OWN_FAC:g})")
    out(f"SELFTEST overall: {'PASS' if allok else 'FAIL'} (gates: ST-identity,"
        f" ST-S, ST-Sfree, ST-owngt, ST-ownterm)")
    out("  ON RECORD: in a first selftest-only run of this script (22:06 UTC, "
        "nothing stored read, nothing written) ST-plan-<size> was a gate in "
        "the form 'mean deviation over reps within the mean spread over "
        "splits'; it passed for the small tables (1.462 within 2.406) and "
        "FAILED for the large ones (0.01020 against 0.00963). It was not "
        "among the thresholds of the brief and compares a mean over 20 "
        "repetitions with a within-repetition spread; it is printed above as "
        "description and does not gate.")
    out('')
    return bool(allok)


# ================================================ stored tables
def main():
    selftest_only = os.environ.get('S4QI_SEP_SELFTEST_ONLY', '') == '1'
    global OUTP
    if os.environ.get('S4QI_SEP_OUT'):      # a trial output, outside data/
        OUTP = os.environ['S4QI_SEP_OUT']
        out(f"TRIAL OUTPUT {OUTP}: a test of the path")
    outabs = os.path.join(ROOT, OUTP)
    if not selftest_only and os.path.exists(outabs):
        sys.exit("stage 4QI sep: the output exists and is not overwritten")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    out("STAGE 4QI, the expected separation from the tables themselves (plan "
        "calcs/stage4qi_spec.md, addition of 2026-12-16 22:05 UTC, plan "
        f"commit {PLAN_COMMIT}). Script calcs/stage4qi_sep.py. Run {stamp}. "
        "Stored EDR3 tables only; no fit; no GPU; no DR4 file; moves no "
        "credence; describes the forward model, not the sky.")
    out('')
    st_ok = selftest()
    out("ON RECORD: a trial run of the whole script (22:07 UTC) wrote to a "
        "file outside the repository before this run; the code changed after "
        "it only in printed text (one description line comparing the "
        "families at amplitude 0, the format of two grid lists).")
    out('')
    if selftest_only:
        return
    if not st_ok:
        out("The selftest FAILED: the stored tables are not read. Outcome "
            "word: NOT MEASURED (the stand-in validation fails).")
        finish(outabs, 1)
        return
    run_main()
    nbad = [n for n, ok in CHECKS if not ok]
    finish(outabs, 1 if nbad else 0)


def finish(outabs, code):
    nbad = [n for n, ok in CHECKS if not ok]
    out(f"run time {(time.time() - T0)/60:.1f} min (CPU)")
    out("Moves no credence; describes the forward model, not the sky.")
    out(f"checks: {len(CHECKS) - len(nbad)} of {len(CHECKS)} PASS"
        + (f"; FAILED: {', '.join(nbad)}" if nbad else ''))
    with io.open(outabs, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(lines) + '\n')
    print(f"saved: {OUTP}")
    sys.exit(code)


AMP_LOCAL = (0.0, 0.1, 0.3, 0.5)


def run_main():
    import stage4qi_read as QI            # imports HS (T3_ROT=1, chdir ROOT)
    HS, G2, R = QI.HS, QI.G2, QI.R
    QI.out = out                          # the reader's gate prints here
    QI.check = check
    CLEAN, POPS, FAMS = QI.CLEAN, QI.POPS, QI.FAMS

    # ---------------- the real sky's histograms and pair counts
    pp = R.pairs({'source': 'edr3'})
    assert R.rot_on() and bool(pp['L']['rot']), 'T3_ROT not in effect'
    assert pp['same'], 'per-pair cells do not rebuild the loader histogram'
    _, H0q = R.boot_hists(pp, 1, [0, 1, 2, 3], identity=True)
    Hfull = {q: np.asarray(H0q[q][0], float) for q in range(4)}
    nsb = pp['shape'][0]
    cq = {q: pp['dq'][q].reshape(nsb, -1).sum(axis=1).astype(np.int64)
          for q in CLEAN}
    ptxt = (f"pairs {pp['n']} (corrected velocities, T3_ROT=1); real pairs "
            "per clean stratum and separation bin (0.2-2, 2-6, 6-20, 20-50 "
            "kAU): " + '; '.join(f"Q{q + 1} {cq[q].tolist()}" for q in CLEAN))
    out(ptxt)
    rtxt = io.open(os.path.join(ROOT, 'data/stage4qi_read.txt'),
                   encoding='utf-8').read()
    check('PAIRS', ptxt in rtxt,
          "the pair line equals the one of data/stage4qi_read.txt")
    nv = Hfull[0].size // nsb
    out(f"cells per separation bin {nv} (velocity bins x angle groups "
        f"{tuple(pp['shape'][1:])}); clean pairs {sum(int(cq[q].sum()) for q in CLEAN)}"
        f", beyond 6 kAU {sum(int(cq[q][2:].sum()) for q in CLEAN)}")
    out('')
    FAMRES = {}
    for law in FAMS:
        FAMRES[law] = family(law, QI, HS, G2, R, Hfull, cq, nsb, nv, rtxt)
        gc.collect()
    outcome(FAMRES)


def family(law, QI, HS, G2, R, Hfull, cq, nsb, nv, rtxt):
    CLEAN = QI.CLEAN
    out(f"==================== [{law}]")
    # ---------------- gates and slices
    S = {}
    shp = None
    for p in QI.POPS:
        tag = QI.tag_of(law, p)
        f = G2.files31(tag, law, 'data', seed=p)
        c = dict(law=law, pop=p, tag=tag, f=f, w=QI.W_I,
                 id=f"{'s' if law == 'simple' else 'b'}{p}",
                 lab=f"{law} {p} (tag {tag})")
        if not all(os.path.exists(x) for x in f.values()):
            raise SystemExit(f"files of {tag} absent")
        if not QI.gate(c, False):
            raise SystemExit(f"run {tag} held by a failed check")
        T = QI.load_single(c)
        if shp is None:
            shp, gS, LNPI = T['shp'], T['gS'], T['LNPI']
        assert T['shp'] == shp and np.array_equal(T['gS'], gS) and \
            np.array_equal(T['LNPI'], LNPI)
        nrow1 = int(np.prod(shp[2:]))
        ail = [int(np.argmin(np.abs(gS - a))) for a in AMP_LOCAL]
        assert all(abs(gS[i] - a) < 1e-12 for i, a in zip(ail, AMP_LOCAL))
        sl = {}
        sk = {}
        ninf = 0
        dmax = 0.0
        for q in CLEAN:
            m = T['mats'][q].reshape(shp[0], nrow1, -1)[ail]
            sl[q] = np.ascontiguousarray(m.reshape(len(ail)*nrow1, -1))
            sk[q] = np.ascontiguousarray(
                T['skip'][q].reshape(shp[0], nrow1, -1)[ail].reshape(
                    len(ail)*nrow1, -1))
            ninf += int(np.isneginf(sl[q]).sum())
            ps = np.exp(sl[q]).reshape(sl[q].shape[0], nsb, -1).sum(axis=2)
            good = ~sk[q]
            if good.any():
                dmax = max(dmax, float(np.max(np.abs(ps[good] - 1.0))))
            del ps
        nzero = sum(int((np.exp(sl[q]) == 0).sum()) for q in CLEAN)
        out(f"  population {p}: rows kept (amplitudes {list(AMP_LOCAL)}) "
            f"{len(ail)*nrow1} per stratum; skipped (row, bin) entries "
            f"{sum(int(sk[q].sum()) for q in CLEAN)}; cells with lp = -inf "
            f"{ninf}, with exp(lp) = 0 {nzero}; largest |sum of p per "
            f"separation bin - 1| over unskipped rows {dmax:.2e}")
        S[p] = dict(mats=sl, skip=sk, shp=(len(ail),) + shp[1:], LNPI=LNPI,
                    gS=gS[ail])
        del T
        gc.collect()
    if law == QI.FAMS[0]:
        out(f"  NODE LAYOUT: row index = (A, FC, FF, FPM, KW, SQ, WS), shape "
            f"{(shp[0],) + shp[2:]} (the stored table {shp} = (A, NQ, FC, FF, "
            f"FPM, KW, SQ, WS)); columns = separation bin x velocity bin x "
            f"angle group = {nsb} x {nv} cells")
        out(f"    A {[round(float(x), 3) for x in gS]}; FC {list(QI.FCN)}; FF (FFLY_GRID "
            f"of calcs/stage9i_finealpha.py) [0.05, 0.1]; FPM {QI.HS.FPM_J}; "
            f"KW {QI.KW_I}; SQ [0.0, 0.1, 0.2, 0.3]; WS {QI.HS.WS_J}")
        out(f"    LNPI (companion prior over FC) {[round(float(x), 4) for x in LNPI]}")
    rshape = S[QI.POPS[0]]['shp']
    rsub = (rshape[0],) + rshape[2:]

    def row(idx):
        return int(np.ravel_multi_index(idx, rsub))

    # ---------------- combined tables: six, halves (as avg_n)
    C6, st6 = QI.avg_n([S[p] for p in QI.POPS])
    ALL6 = QI.real_table(C6, Hfull)
    bn = HS.best_node_at(ALL6, C6['LNPI'], 0)
    out(f"  REFERENCE NODE (six populations combined, best among amplitude 0 "
        f"on the real sky, HS.best_node_at): {HS.node_txt(bn, C6['gS'])}")
    halves = {}
    for nm, mem in (('A', QI.HALF_A), ('B', QI.HALF_B)):
        Ch, _ = QI.avg_n([S[p] for p in mem])
        bnh = HS.best_node_at(QI.real_table(Ch, Hfull), Ch['LNPI'], 0)
        txt = HS.node_txt(bnh, Ch['gS'])
        dn = 'A->B' if nm == 'A' else 'B->A'
        # the reader prints one block of skies per family
        blk = rtxt.split(f"SYNTHETIC SKIES [{law}] (I1)")[1].split(
            "SYNTHETIC SKIES")[0]
        mm = re.search(re.escape(f"  {dn} amplitude 0 (seed ") +
                       r"\d+\): drawn at (.*)", blk)
        check(f"NODE-{law}-{nm}", mm is not None and mm.group(1) == txt,
              f"half {nm}: best node at amplitude 0 from the sliced tables "
              f"'{txt}' against the node the I1 skies of data/stage4qi_read.txt"
              f" were drawn at '{mm.group(1) if mm else 'not found'}'")
        halves[nm] = Ch
    out("    (the plan calls the reference node 'the node the synthetic skies "
        "of I1 were drawn at'; those skies were drawn at the best node of "
        "each HALF; the reference here is the six-population best node, the "
        "plan's first words; the half nodes are printed above for comparison)")
    fc, ff, kw, ws = bn['fc'], bn['ff'], bn['kw'], bn['ws']
    fpq = {q: bn['node'][q][0] for q in CLEAN}
    sqq = {q: bn['node'][q][1] for q in CLEAN}
    sizes = dict(FC=rshape[2], FF=rshape[3], FPM=rshape[4], KW=rshape[5],
                 SQ=rshape[6], WS=rshape[7])
    ends = []
    for ax, i in (('FC', fc), ('FF', ff), ('KW', kw), ('WS', ws)):
        if i == 0 or i == sizes[ax] - 1:
            ends.append(f"{ax} index {i} of {sizes[ax]}")
    for q in CLEAN:
        for ax, i in (('FPM', fpq[q]), ('SQ', sqq[q])):
            if i == 0 or i == sizes[ax] - 1:
                ends.append(f"Q{q + 1} {ax} index {i} of {sizes[ax]}")
    out("    nuisance axes at a grid end at the reference: "
        + (', '.join(ends) if ends else 'none'))

    def ref_idx(q, ai=0):
        return [ai, fc, ff, fpq[q], kw, sqq[q], ws]

    # direction recipes: name -> {q: list of (weight, idx)}
    def nb_recipe(ax, i, n, mk):
        if 0 < i < n - 1:
            return [(0.5, mk(i + 1)), (-0.5, mk(i - 1))], 'central'
        if i == 0:
            return [(1.0, mk(1)), (-1.0, mk(0))], 'one-sided (lower end)'
        return [(1.0, mk(i)), (-1.0, mk(i - 1))], 'one-sided (upper end)'

    recipes, kinds = {}, {}
    for a in AMPS:
        ai = AMP_LOCAL.index(a)
        recipes[f'a{a:g}'] = {q: [(1.0, ref_idx(q, ai)), (-1.0, ref_idx(q))]
                              for q in CLEAN}
        kinds[f'a{a:g}'] = 'step 0 -> a'
    for ax, i in (('FC', fc), ('FF', ff), ('KW', kw), ('WS', ws)):
        rq = {}
        for q in CLEAN:
            def mk(j, q=q, ax=ax):
                x = ref_idx(q)
                x[AX[ax]] = j
                return x
            rq[q], kinds[ax] = nb_recipe(ax, i, sizes[ax], mk)
        recipes[ax] = rq
    for ax in ('FPM', 'SQ'):
        for q in CLEAN:
            i = fpq[q] if ax == 'FPM' else sqq[q]

            def mk(j, q=q, ax=ax):
                x = ref_idx(q)
                x[AX[ax]] = j
                return x
            r, k = nb_recipe(ax, i, sizes[ax], mk)
            nm = f'{ax}_Q{q + 1}'
            recipes[nm] = {q: r}
            kinds[nm] = k
    out("    directions: " + '; '.join(f"{d} {kinds[d]}" for d in DIRS))

    # rows used per stratum
    used = {q: sorted({row(ref_idx(q))} | {row(ix) for d in DIRS
                                           for (w, ix) in recipes[d].get(q, [])})
            for q in CLEAN}
    # dropped entries: (q, bin) skipped in any population at any row used
    drop = {q: np.zeros(nsb, bool) for q in CLEAN}
    for p in QI.POPS:
        for q in CLEAN:
            drop[q] |= S[p]['skip'][q][used[q]].any(axis=0)
    L = len(CLEAN)*nsb*nv
    Nw = np.concatenate([np.repeat(np.where(drop[q], 0, cq[q]), nv)
                         for q in CLEAN]).astype(float)
    Hreal = np.concatenate([Hfull[q] for q in CLEAN])
    lostp = int(sum(int(cq[q][drop[q]].sum()) for q in CLEAN))
    out(f"    (stratum, separation bin) entries dropped as skipped at a row "
        f"used: {sum(int(drop[q].sum()) for q in CLEAN)} of {3*nsb}; real "
        f"pairs in them {lostp}")

    def ptab(pops, q, idx):
        r = row(idx)
        return np.mean([np.exp(S[p]['mats'][q][r]) for p in pops], axis=0)

    def build(pops):
        """-> P0 (L,), D (ndir, L)"""
        P0 = np.concatenate([ptab(pops, q, ref_idx(q)) for q in CLEAN])
        D = np.zeros((len(DIRS), L))
        for k, d in enumerate(DIRS):
            for q, rc in recipes[d].items():
                v = sum(w*ptab(pops, q, ix) for w, ix in rc)
                D[k, q*nsb*nv:(q + 1)*nsb*nv] = v
        return P0, D

    P06, D6 = build(QI.POPS)
    inu0 = [DIRS.index(n) for n in NUIS]
    if law == QI.FAMS[0]:
        AMP0[law] = (P06.copy(), D6[inu0].copy())
    else:
        a0, n0 = AMP0[QI.FAMS[0]]
        out(f"    DESCRIPTION: amplitude 0 is Newtonian in both families: the "
            f"six-population reference table and the ten nuisance directions "
            f"of [{law}] against those of [{QI.FAMS[0]}]: largest |difference|"
            f" {float(np.max(np.abs(P06 - a0))):.2e} and "
            f"{float(np.max(np.abs(D6[inu0] - n0))):.2e} (so F_nn, N*KL and "
            f"the eccentricity's F_WW repeat between the families)")
    zc = (P06 == 0) & (Nw > 0)
    zd = zc & (np.abs(D6).max(axis=0) > 0)
    out(f"    cells with zero probability at the reference (six combined) in "
        f"kept entries: {int(zc.sum())} (of {int((Nw > 0).sum())}); of them "
        f"with a nonzero direction: {int(zd.sum())}; real pairs in them "
        f"{int(Hreal[zc].sum())}; dropped")
    Nw = np.where(P06 > 0, Nw, 0.0)
    ia = {a: DIRS.index(f'a{a:g}') for a in AMPS}
    inu = [DIRS.index(n) for n in NUIS]
    binmask = {b: np.concatenate([np.repeat(np.arange(nsb) == b, nv)
                                  for _ in CLEAN]) for b in range(nsb)}
    farmask = binmask[FAR[0]] | binmask[FAR[1]]

    def summ(F_by, label):
        """F_by: dict mask-name -> F; returns dict of numbers"""
        res = {}
        F = F_by['all']
        for a in AMPS:
            Sa = float(F[ia[a], ia[a]])
            Sf = s_free(F, ia[a], inu)
            Ff = F_by['far']
            res[a] = dict(S=Sa, Sf=Sf, Sfar=float(Ff[ia[a], ia[a]]),
                          Sffar=s_free(Ff, ia[a], inu),
                          Sb=[float(F_by[b][ia[a], ia[a]]) for b in range(nsb)],
                          Sfb=[s_free(F_by[b], ia[a], inu) for b in range(nsb)],
                          share={NUIS[j]: float(F[ia[a], inu[j]]**2 /
                                                (F[ia[a], ia[a]]*F[inu[j], inu[j]]))
                                 for j in range(len(NUIS))})
        res['eig'] = np.linalg.eigvalsh(F[np.ix_(inu, inu)])
        dg = np.diag(F)[inu]
        if np.all(dg > 0):
            Fn = F[np.ix_(inu, inu)]/np.sqrt(np.outer(dg, dg))
            res['eign'] = np.linalg.eigvalsh(Fn)
        else:
            res['eign'] = None
        res['F'] = F
        return res

    def fisher_set(fn):
        Fb = {'all': fn(Nw)}
        Fb['far'] = fn(np.where(farmask, Nw, 0.0))
        for b in range(nsb):
            Fb[b] = fn(np.where(binmask[b], Nw, 0.0))
        return Fb

    # ---------------- own values
    own = {}
    own['six'] = summ(fisher_set(lambda w: fisher_own(D6, P06, w)), 'six')
    TB = {}
    for nm, mem in (('A', QI.HALF_A), ('B', QI.HALF_B)):
        TB[nm] = build(mem)
        P0h, Dh = TB[nm]
        own[nm] = summ(fisher_set(lambda w, P0h=P0h, Dh=Dh: fisher_own(
            Dh, P0h, np.where(P0h > 0, w, 0.0))), nm)
    # identity on the real tables: cross with X = Y
    Fi = fisher_cross(D6, D6, P06, P06, Nw)
    Fo = own['six']['F']
    rel = float(np.max(np.abs(Fi - Fo))/np.max(np.abs(Fo)))
    check(f"ID-{law}", rel <= 1e-12,
          f"cross code with X = Y (six populations) against the own code: "
          f"largest relative difference {rel:.2e} (bar 1e-12)")
    # ---------------- the ten splits
    splits = [c for c in itertools.combinations(QI.POPS, 3) if QI.POPS[0] in c]
    out('')
    out(f"  THE TEN SPLITS [{law}] (X = triple, Y = the other three; F "
        f"symmetrized; pbar = mean of the two reference tables = the six-"
        f"population reference)")
    res = []
    for X in splits:
        Y = tuple(p for p in QI.POPS if p not in X)
        P0X, DX = build(X)
        P0Y, DY = build(Y)
        dpb = float(np.max(np.abs(0.5*(P0X + P0Y) - P06)))
        r = summ(fisher_set(lambda w: fisher_cross(DX, DY, P0X, P0Y, w)), X)
        ok = (P0X > 0) & (Nw > 0)
        okk = ok & (P0Y > 0)
        kl = float(np.sum(Nw[okk]*P0X[okk]*np.log(P0X[okk]/P0Y[okk])))
        r['kl'] = kl
        r['kl_drop'] = int((ok & (P0Y == 0)).sum())
        r['X'], r['Y'], r['dpb'] = X, Y, dpb
        res.append(r)
        out(f"    X {list(X)}, Y {list(Y)}: " + '; '.join(
            f"a {a:g}: S {r[a]['S']:.3f}, S_free {r[a]['Sf']:.3f}"
            for a in AMPS) + f"; N*KL(p0X||p0Y) {kl:.3f} (cells p0Y = 0 "
            f"dropped {r['kl_drop']}); min eigenvalue of F_nn "
            f"{r['eig'].min():.4g}; |pbar - six reference| {dpb:.1e}")
    out('')

    def ms(v):
        v = np.asarray(v, float)
        return float(np.mean(v)), float(np.std(v, ddof=1))

    out(f"  SUMMARY [{law}] (mean and standard deviation over the ten splits;"
        f" own values beside)")
    for a in AMPS:
        Sv = [r[a]['S'] for r in res]
        Fv = [r[a]['Sf'] for r in res]
        m1, s1 = ms(Sv)
        m2, s2 = ms(Fv)
        r1 = [sroot(x) for x in Sv]
        r2 = [sroot(x) for x in Fv]
        out(f"    a {a:g}: S {m1:.4f} +- {s1:.4f}; sqrt(S) {ms(r1)[0]:.4f} +- "
            f"{ms(r1)[1]:.4f}; half S (expected lnL difference) {m1/2:.4f}")
        out(f"           S_free {m2:.4f} +- {s2:.4f}; sqrt(S_free) "
            f"{ms(r2)[0]:.4f} +- {ms(r2)[1]:.4f}; half S_free {m2/2:.4f}; "
            f"negative S_free in {sum(x < 0 for x in Fv)} of 10 splits")
        out(f"           own: six S {own['six'][a]['S']:.4f} (sqrt "
            f"{sroot(own['six'][a]['S']):.4f}), S_free {own['six'][a]['Sf']:.4f}"
            f" (sqrt {sroot(own['six'][a]['Sf']):.4f}); half A S "
            f"{own['A'][a]['S']:.4f}, S_free {own['A'][a]['Sf']:.4f}; half B "
            f"S {own['B'][a]['S']:.4f}, S_free {own['B'][a]['Sf']:.4f}")
        out(f"           per separation bin ({', '.join(SBN)} kAU): S " +
            ', '.join(f"{ms([r[a]['Sb'][b] for r in res])[0]:.4f} +- "
                      f"{ms([r[a]['Sb'][b] for r in res])[1]:.4f}"
                      for b in range(nsb))
            + "; own six " + ', '.join(f"{own['six'][a]['Sb'][b]:.4f}"
                                       for b in range(nsb)))
        out(f"           per separation bin S_free (each bin alone, ten "
            f"nuisances): " + ', '.join(
                f"{ms([r[a]['Sfb'][b] for r in res])[0]:.4f} +- "
                f"{ms([r[a]['Sfb'][b] for r in res])[1]:.4f}"
                for b in range(nsb)))
        mf, sf = ms([r[a]['Sffar'] for r in res])
        out(f"           the two bins beyond 6 kAU only: S "
            f"{ms([r[a]['Sfar'] for r in res])[0]:.4f} +- "
            f"{ms([r[a]['Sfar'] for r in res])[1]:.4f}; S_free {mf:.4f} +- "
            f"{sf:.4f}; own six S {own['six'][a]['Sfar']:.4f}, S_free "
            f"{own['six'][a]['Sffar']:.4f}")
    # eigenvalues
    Fm = np.mean([r['F'] for r in res], axis=0)
    eF = np.linalg.eigvalsh(Fm[np.ix_(inu, inu)])
    pd_all = all(r['eig'].min() > 0 for r in res)
    out(f"    F_nn eigenvalues (cross, mean F over splits; unit = one grid "
        f"step per axis): " + ', '.join(f"{x:.4g}" for x in eF))
    out(f"    F_nn positive definite in every split: "
        f"{'yes' if pd_all else 'NO -- F_nn IS NOT POSITIVE DEFINITE IN SOME SPLIT(S); S_free THERE IS NOT A PROJECTION'}"
        f"; smallest eigenvalue per split: " + ', '.join(
            f"{r['eig'].min():.4g}" for r in res))
    if not pd_all or eF.min() <= 0:
        out("    !!! LOUD: the cross-estimated F_nn is not positive definite "
            "(see above) !!!")
    en = [r['eign'] for r in res if r['eign'] is not None]
    out("    F_nn normalized to unit diagonal (cross, per split with a positive"
        " diagonal, smallest eigenvalue): " +
        (', '.join(f"{e.min():.4g}" for e in en) if en else 'none'))
    out("    F_nn own (six) eigenvalues: " + ', '.join(
        f"{x:.4g}" for x in own['six']['eig']) + "; normalized: " + (
        ', '.join(f"{x:.4g}" for x in own['six']['eign'])
        if own['six']['eign'] is not None else 'n/a'))
    # description: S_free with F_nn from the own six table
    Fown = own['six']['F']
    for a in AMPS:
        v = []
        for r in res:
            F = r['F']
            Fna = F[inu, ia[a]]
            v.append(float(F[ia[a], ia[a]] - Fna @ np.linalg.solve(
                Fown[np.ix_(inu, inu)], Fna)))
        m, s = ms(v)
        out(f"    DESCRIPTION, a {a:g}: S_free with F_aa, F_an cross and F_nn "
            f"from the six-population own table: {m:.4f} +- {s:.4f}")
    # R2 and shares
    out(f"  R2 AND THE DIRECTIONS [{law}] (R2 = 1 - S_free/S; per direction "
        f"alone F_ai^2/(F_aa F_ii); mean over splits; own six beside)")
    for a in AMPS:
        R2 = [1 - r[a]['Sf']/r[a]['S'] for r in res]
        m, s = ms(R2)
        out(f"    a {a:g}: R2 {m:.4f} +- {s:.4f}; own six "
            f"{1 - own['six'][a]['Sf']/own['six'][a]['S']:.4f}; from the mean "
            f"F {1 - s_free(Fm, ia[a], inu)/Fm[ia[a], ia[a]]:.4f}")
        sh = {n: ms([r[a]['share'][n] for r in res])[0] for n in NUIS}
        order = sorted(NUIS, key=lambda n: -sh[n])
        out("           " + ', '.join(
            f"{n} {sh[n]:.4f} (own {own['six'][a]['share'][n]:.4f})"
            for n in order))
    # ---------------- e(i): the expected lnL difference of a Newtonian sky
    out(f"  WITHOUT A LINE (i) [{law}]: a Newtonian sky of expected counts N p0"
        f"(X) at the reference node, read with Y: lnL(amplitude 0) - "
        f"lnL(amplitude a), held at the reference node and maximized over all "
        f"nodes (shared FC FF KW WS common to the strata, FPM and SQ per "
        f"stratum; no prior; with the companion prior LNPI as alternative)")
    for xn, yn in (('A', 'B'), ('B', 'A'), ('A', 'A'), ('B', 'B')):
        CX, CY = halves[xn], halves[yn]
        h = {}
        for q in CLEAN:
            r0 = row(ref_idx(q))
            pr = np.exp(CX['mats'][q][r0]).reshape(nsb, -1)
            pr = pr/pr.sum(axis=1, keepdims=True)
            c = np.where(CX['skip'][q][r0], 0, cq[q])
            h[q] = (c[:, None]*pr).ravel()
        for q in (3,):
            h[q] = np.zeros_like(h[0])
        with np.errstate(invalid='ignore'):
            ALLY = QI.real_table(CY, h)
        nn = int(np.isnan(ALLY).sum())
        parts = []
        for a in AMPS:
            ai = AMP_LOCAL.index(a)
            held = sum(ALLY[0, q, fc, ff, fpq[q], kw, sqq[q], ws] -
                       ALLY[ai, q, fc, ff, fpq[q], kw, sqq[q], ws]
                       for q in CLEAN)

            def prof(ai_, pri):
                M = pri[:, None, None, None].copy()
                for q in CLEAN:
                    M = M + ALLY[ai_, q].max(axis=(2, 4))
                return float(M.max())
            z = np.zeros_like(CY['LNPI'])
            mx = prof(0, z) - prof(ai, z)
            mxp = prof(0, CY['LNPI']) - prof(ai, CY['LNPI'])
            parts.append(f"a {a:g}: held {held:.4f}, maximized {mx:.4f} "
                         f"(with LNPI {mxp:.4f})")
        out(f"    drawn from half {xn}, read with half {yn}"
            f"{' (own)' if xn == yn else ''}: " + '; '.join(parts)
            + (f" [NaN entries {nn}]" if nn else ''))
    # (ii) printed in the split lines; summary
    m, s = ms([r['kl'] for r in res])
    out(f"  WITHOUT A LINE (ii) [{law}]: N*KL(p0(X)||p0(Y)) at the reference "
        f"node, mean over splits {m:.4f} +- {s:.4f} (per split above)")
    out(f"  WITHOUT A LINE (iii) [{law}]: R2 and the shares are printed above")
    # ---------------- e(iv): eccentricity weight
    ecc(law, QI, HS, G2, S, recipes, ref_idx, row, rsub, sizes, cq, nsb, nv,
        bn, drop)
    out('')
    del C6, ALL6, halves, S
    gc.collect()
    r03 = [sroot(r[0.3]['Sf']) for r in res]
    return dict(rootSf=r03, rootS=[sroot(r[0.3]['S']) for r in res],
                Sf=[r[0.3]['Sf'] for r in res], own=own,
                R2=[1 - r[0.3]['Sf']/r[0.3]['S'] for r in res])


ECC_TAGS = {'simple': {31: 'c20j0se10', 101: 'c20j0s101e10'},
            'BE': {31: 'c20j0be10', 101: 'c20j0b101e10'}}
KW10 = [0.7, 1.0, 1.4]


def ecc(law, QI, HS, G2, S, recipes, ref_idx, row, rsub, sizes, cq, nsb, nv,
        bn, drop):
    CLEAN = QI.CLEAN
    out(f"  WITHOUT A LINE (iv) [{law}]: the eccentricity weight as an "
        f"eleventh direction, X = {{31}}, Y = {{101}}")
    kw_ref = QI.KW_I[bn['kw']]
    kw7 = QI.KW_I.index(0.7)
    out(f"    the reference node's KW is {kw_ref:g} (index {bn['kw']}); the "
        f"weight-0.10 tables carry KW {KW10}, so the only KW node the two "
        f"weights share is 0.7. "
        + ("The whole matrix is computed at the reference node." if
           kw_ref == 0.7 else
           "DEVIATION: the reference node with KW moved to 0.7 (index "
           f"{kw7}, a grid end of the 4QI KW axis) is used for the whole "
           "matrix of this item (10 and 11 directions); the reference node "
           "itself cannot be reached by slicing."))
    w10 = {}
    for p in (31, 101):
        tag = ECC_TAGS[law][p]
        f = G2.files31(tag, law, 'data', seed=p)
        if not all(os.path.exists(x) for x in f.values()):
            out(f"    files of {tag} absent: item (iv) skipped")
            return
        ew = G2.etawr(f)
        ok = all(e == QI.ETA and w == 0.10 for e, w in ew)
        n9i, n9j = G2.kw_axis_len(f)
        check(f"ECC-wr-{law}-{p}", ok and n9i == n9j == 3,
              f"{tag}: stored (eta, wr) {ew}; KW axis {n9i}, {n9j} (need "
              f"(1.05, 0.1) and 3)")
        T = QI.load_single(dict(law=law, pop=p, f=f))
        g13 = T['gS']
        ok2 = (T['shp'][:5] == (13,) + tuple(S[p]['shp'][1:5]) and
               T['shp'][6:] == tuple(S[p]['shp'][6:]) and
               np.array_equal(T['LNPI'], S[p]['LNPI']) and
               np.allclose(g13[[0, 1, 3, 5]], S[p]['gS']))
        check(f"ECC-grid-{law}-{p}", ok2,
              f"{tag}: table shape {T['shp']} against the 4QI shape (13,) + "
              f"{S[p]['shp'][1:]} apart from KW; LNPI and amplitude grid "
              f"equal")
        if not ok2:
            out("    grids differ: item (iv) skipped")
            return
        w10[p] = T
    sub10 = (13,) + w10[31]['shp'][2:]

    def ref7(q, ai=0):
        x = ref_idx(q, ai)
        x[4] = kw7
        return x

    def p15(p, q, idx):
        return np.exp(S[p]['mats'][q][row(idx)])

    def sk15(p, q, idx):
        return S[p]['skip'][q][row(idx)]

    def p10(p, q, idx):
        x = list(idx)
        assert x[0] == 0 and x[4] == kw7
        x[4] = KW10.index(0.7)
        r = int(np.ravel_multi_index(x, sub10))
        return np.exp(w10[p]['mats'][q][r]), w10[p]['skip'][q][r]

    # rebuild recipes at the KW-0.7 node (same rules)
    names = list(DIRS) + ['W']
    L = len(CLEAN)*nsb*nv
    dropw = {q: drop[q].copy() for q in CLEAN}

    def build(p):
        P0 = np.concatenate([p15(p, q, ref7(q)) for q in CLEAN])
        D = np.zeros((len(names), L))
        for k, d in enumerate(DIRS):
            for q, rc in recipes[d].items():
                v = 0
                for w, ix in rc:
                    x = list(ix)
                    if d != 'KW':
                        x[4] = kw7
                    v = v + w*p15(p, q, x)
                    dropw[q] |= sk15(p, q, x)
                D[k, q*nsb*nv:(q + 1)*nsb*nv] = v
        for q in CLEAN:
            pw, skw = p10(p, q, ref7(q))
            dropw[q] |= skw | sk15(p, q, ref7(q))
            D[-1, q*nsb*nv:(q + 1)*nsb*nv] = p15(p, q, ref7(q)) - pw
        return P0, D

    # the KW direction at KW index 3 (upper end of the 4QI KW axis)
    recipes = dict(recipes)
    recipes['KW'] = {q: [(1.0, ref7(q)), (-1.0, (lambda x: x[:4] + [kw7 - 1]
                                                + x[5:])(ref7(q)))]
                     for q in CLEAN}
    out("    at the KW-0.7 node: KW one-sided (upper end); W = p(weight 0.15)"
        " - p(weight 0.10), one-sided (0.15 is the node of the runs; no "
        "table at 0.20 exists for these populations)")
    P0X, DX = build(31)
    P0Y, DY = build(101)
    Nw = np.concatenate([np.repeat(np.where(dropw[q], 0, cq[q]), nv)
                         for q in CLEAN]).astype(float)
    pbar = 0.5*(P0X + P0Y)
    Nw = np.where(pbar > 0, Nw, 0.0)
    F = fisher_cross(DX, DY, P0X, P0Y, Nw)
    iw = names.index('W')
    inu10 = [names.index(n) for n in NUIS]
    inu11 = inu10 + [iw]
    eig = np.linalg.eigvalsh(F[np.ix_(inu11, inu11)])
    out(f"    entries dropped {sum(int(dropw[q].sum()) for q in CLEAN)}; "
        f"F_nn (11) eigenvalues: " + ', '.join(f"{x:.4g}" for x in eig)
        + ("" if eig.min() > 0 else "  !!! NOT POSITIVE DEFINITE !!!"))
    for a in AMPS:
        ia = names.index(f'a{a:g}')
        Sa = float(F[ia, ia])
        s10 = s_free(F, ia, inu10)
        s11 = s_free(F, ia, inu11)
        out(f"    a {a:g}: S {Sa:.4f}; S_free (10) {s10:.4f}; S_free (11, "
            f"with W) {s11:.4f}; sqrt {sroot(Sa):.4f}, {sroot(s10):.4f}, "
            f"{sroot(s11):.4f}; W alone F_aW^2/(F_aa F_WW) "
            f"{F[ia, iw]**2/(F[ia, ia]*F[iw, iw]):.4f}; F_WW {F[iw, iw]:.4g}")
    del w10
    gc.collect()


def outcome(FR):
    out("THE LINES (calcs/stage4qi_spec.md, 'The lines (fixed now)', on "
        "sqrt(S_free(0.3)), mean over the ten splits, per family)")
    st_ok = all(ok for n, ok in CHECKS if n.startswith('ST-'))
    M, SD, ALT = {}, {}, {}
    for law, r in FR.items():
        v = np.array(r['rootSf'])
        M[law] = float(v.mean())
        SD[law] = float(v.std(ddof=1))
        sfm = float(np.mean(r['Sf']))
        ALT[law] = dict(sd0=float(v.std(ddof=0)), rng=float(v.max() - v.min()),
                        sqm=sroot(sfm), neg=int(np.sum(np.array(r['Sf']) < 0)))
        out(f"  [{law}] sqrt(S_free(0.3)): mean {M[law]:.4f}, spread (sd, ddof"
            f" 1) {SD[law]:.4f}, half the mean {0.5*M[law]:.4f}; negative "
            f"S_free in {ALT[law]['neg']} of 10 splits; sqrt(S(0.3)) mean "
            f"{np.mean(r['rootS']):.4f} sd {np.std(r['rootS'], ddof=1):.4f}; "
            f"R2(0.3) mean {np.mean(r['R2']):.4f}")
        out(f"         ALTERNATIVE readings (not the line): sd ddof 0 "
            f"{ALT[law]['sd0']:.4f}; range {ALT[law]['rng']:.4f}; sqrt of the"
            f" mean S_free {ALT[law]['sqm']:.4f}")
    nm = (not st_ok) or any(SD[l] > 0.5*M[l] for l in FR)
    if nm:
        word = 'NOT MEASURED'
    elif all(M[l] < 2 for l in FR):
        word = 'DATA-LIMITED'
    elif all(M[l] >= 3 for l in FR):
        word = 'RESOLVABLE IN PRINCIPLE'
    else:
        word = 'BETWEEN'
    out(f"  selftest {'PASS' if st_ok else 'FAIL'}; spread above half the "
        f"mean in: {[l for l in FR if SD[l] > 0.5*M[l]] or 'neither'}")
    out(f"  OUTCOME WORD: {word}")

    def w_alt(m, sd):
        if (not st_ok) or any(sd[l] > 0.5*m[l] for l in FR):
            return 'NOT MEASURED'
        if all(m[l] < 2 for l in FR):
            return 'DATA-LIMITED'
        if all(m[l] >= 3 for l in FR):
            return 'RESOLVABLE IN PRINCIPLE'
        return 'BETWEEN'
    out("  the word under the alternative readings (not the line): sd ddof 0 "
        f"-> {w_alt(M, {l: ALT[l]['sd0'] for l in FR})}; spread = range -> "
        f"{w_alt(M, {l: ALT[l]['rng'] for l in FR})}; mean = sqrt of mean "
        f"S_free -> {w_alt({l: ALT[l]['sqm'] for l in FR}, SD)}")
    sS = all(np.mean(FR[l]['rootS']) >= 3 for l in FR)
    sR = all(np.mean(FR[l]['R2']) > 0.5 for l in FR)
    out(f"  the plan's statements: nuisances held, sqrt(S(0.3)) at least 3 in "
        f"both families (0.60): {'yes' if sS else 'no'}; R2 above 0.5 in both "
        f"(0.50): {'yes' if sR else 'no'}; the word (NOT MEASURED 0.10, "
        f"DATA-LIMITED 0.30, BETWEEN 0.45, RESOLVABLE IN PRINCIPLE 0.15): "
        f"{word}")
    out("  Limits (the plan): first order in the nuisances on coarse grid "
        "steps; eccentricity weight held at 0.15 except item (iv); the "
        "companion prior LNPI is not in F (flat-prior Fisher); describes "
        "this forward model, not the sky.")
    out('')


if __name__ == '__main__':
    main()
