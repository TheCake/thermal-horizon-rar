# -*- coding: utf-8 -*-
"""
Stage 4QG, part S: where the floor comes from (calcs/stage4qg_spec.md, the
dated addition "2026-12-16 07:22 UTC", section "### Part S"; stored tables,
no GPU, EDR3 only, no DR4 table, moves no credence).

The stored log-probabilities (data/stage9i_lpp_t3<tag>_<seed>_<law>.npy and
data/stage9j_lpp_...) keep every separation bin apart (axes ..., NB=4, NV,
NG); the stored tables are their sum over the four bins (fit script
calcs/stage9i_finealpha.py, the D2*LPP sum per separation bin, NaN bins
skipped). The reader of the stage (calcs/stage4qg_read.py) rebuilds the
tables on pair velocities with the turn of the axes removed through the leg
of calcs/stage4qf_edges_read.py: R.pairs(), R.boot_hists(identity=True),
R.strata_mats(R.load_strata_lpp()), R.strata_from_hist() (functions of
calcs/dr4_t3_read.py). This script runs the SAME functions in a child process
with T3_ROT=1 and, instead of one product of the per-quartile histogram with
the log-probability matrix, takes one product per separation bin (the
histogram with the columns of the other three bins set to zero). So
ALLb[A, NQ, FC, FF, FPM, KW, SQ, WS, bin] with sum over bin == the reader's
table.

Checks before any split result is printed:
  S0b  for every run read: the sum over the four bins equals the table
       that the reader uses (ER.run_leg('on'), the leg of
       calcs/stage4qf_edges_read.py that calcs/stage4qg_read.py calls), to
       1e-9 in lnL;
  S0   (the plan's check) with the second width forced to the same value in
       the four bins, the combiner of this script returns E, A, the
       amplitude posterior and the posterior of the second width of
       data/stage4qg_read_all.txt for R0, R1, R2, R3 to every printed digit
       (the committed file is parsed). Extra (not the plan's): E10 and the
       companion-fraction posterior, same comparison.
If S0b or S0 fails, the split results are not printed.

The combiner is that of the reader (marg_shared of calcs/stage11b_r1read.py,
as calcs/stage4qf_edges_read.py joint(): Q1-Q3 jointly, FPM and SQ per
stratum, FC FF KW WS shared, the measured companion prior LNPI, flat over
the thirteen amplitude nodes, flat over the nodes of every nuisance axis),
generalized:
  split WS   the second width takes its own value in each separation bin
             (shared over Q1-Q3), flat prior over its four nodes in each bin;
             all 4^4 tuples are enumerated;
  split FPM  the noise factor takes its own value in each separation bin and
             each stratum, flat prior in each; with SQ shared across the bins
             of a stratum the sum over FPM tuples factorizes exactly into a
             product over bins of per-bin sums.
The forced-equal read is the same code path restricted to the four diagonal
tuples (S0).

Lines S1, S2, S3 of the plan on R0 and R2; R1, R3 (and R4, R5 = tags
c20j0s101, c20j0b101 of realization 101 when their files exist) printed
without lines.

Printed without a line (the plan's list, and the helper brief): the split of
the noise factor with WS shared; both split together; at the best node of
the shared fit the per-bin parts of lnL(amplitude 0) - lnL(amplitude 0.5)
(per clean stratum and summed), and beside it per bin with the nuisances
marginalized on that bin alone; per clean stratum and bin the number of
pairs and the median formal pair-velocity error (km/s) of the noise pool.

run from the repository root:  py -X utf8 calcs/stage4qg_split.py
writes data/stage4qg_split.txt; an existing output is never overwritten
(a later read, e.g. with R4 and R5 present: env S4QG_SPLIT_OUT=data/<new>.txt)
"""
import datetime
import io
import itertools
import json
import os
import re
import subprocess
import sys
import tempfile
import time

import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
COMMITTED = 'data/stage4qg_read_all.txt'
TOL = 1e-9
# (name, family, depth term, tag, realization, lines apply)
RUNS = [('R0', 'simple', False, 'c20j0s', 31, True),
        ('R1', 'simple', True, 'c20j1s', 31, False),
        ('R2', 'BE', False, 'c20j0b', 31, True),
        ('R3', 'BE', True, 'c20j1b', 31, False),
        ('R4', 'simple', False, 'c20j0s101', 101, False),
        ('R5', 'BE', False, 'c20j0b101', 101, False)]
FPM_J = [1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0]
WS_J = [0.0, 0.045, 0.10, 0.20]
FCN = (0.0, 0.10, 0.20, 0.35, 0.50, 0.70)
SBN = ('0.2-2', '2-6', '6-20', '20-50')        # kAU, SBINS of the loader
CLEAN = (0, 1, 2)
NB = 4
lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(s)


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


def files(tag, law, seed, d='data'):
    return dict(
        t9i=f'{d}/stage9i_tables_t3{tag}_{seed}_{law}.npz',
        t9j=f'{d}/stage9j_tables_t3{tag}_{seed}_{law}.npz',
        l9i=f'{d}/stage9i_lpp_t3{tag}_{seed}_{law}.npy',
        l9j=f'{d}/stage9j_lpp_t3{tag}_{seed}_{law}.npy')


# ------------------------------------------------------------ child: a leg
def leg(store, cell_json):
    """T3_ROT=1; the per-bin tables of one run, by the functions the leg of
    calcs/stage4qf_edges_read.py composes"""
    os.environ['T3_ROT'] = '1'
    sys.path.insert(0, HERE)
    os.chdir(ROOT)
    import dr4_t3_read as R
    import stage4qf_edges_read as ER
    from dr4_t3_loader import t3_strata, SBINS, NV, NG
    assert R.rot_on()
    c = json.loads(cell_json)
    pp = R.pairs({'source': 'edr3'})
    assert pp['same'] and bool(pp['L']['rot'])
    sc = ER.scfg(c['f'])
    ALL, gS, LNPI = R.load_strata(sc, c['seed'], c['law'])
    mats, shp, _ = R.strata_mats(R.load_strata_lpp(sc, c['seed'], c['law']))
    assert shp == ALL.shape, (shp, ALL.shape)
    nq = shp[1]
    _, H0q = R.boot_hists(pp, 1, list(range(nq)), identity=True)
    full = R.strata_from_hist(H0q, mats, shp)[0]
    w = NV*NG
    assert pp['nb'] == len(SBINS)*w and len(SBINS) == NB
    ALLb = np.zeros(shp + (NB,))
    for bi in range(NB):
        Hb = {}
        for q, H in H0q.items():
            h = np.zeros_like(H)
            h[:, bi*w:(bi + 1)*w] = H[:, bi*w:(bi + 1)*w]
            Hb[q] = h
        ALLb[..., bi] = R.strata_from_hist(Hb, mats, shp)[0]
    del mats
    # D(iv): the noise pool of the fit (loader t3_load('edr3', 'scale:1'),
    # t3_strata: PLs = sigma_S, PLOs = sigma_O per stratum and bin, km/s)
    Q = t3_strata(pp['L'])
    npair = np.array([[len(Q['PLOs'][q][b]) for b in range(NB)]
                      for q in range(4)])
    medO = np.array([[float(np.median(Q['PLOs'][q][b])) for b in range(NB)]
                     for q in range(4)])
    medS = np.array([[float(np.median(Q['PLs'][q][b])) for b in range(NB)]
                     for q in range(4)])
    nhist = np.array([[float(pp['dq'][q][b].sum()) for b in range(NB)]
                      for q in range(4)])
    sameO = all(np.array_equal(Q['PLOs'][q][b], Q['PLs'][q][b])
                for q in range(4) for b in range(NB))
    with np.load(c['f']['t9i']) as z:
        D2 = z['D2']
        FPMs = z['FPM']
    np.savez(store, ALLb=ALLb, full=full, gS=gS, LNPI=LNPI, npair=npair,
             medO=medO, medS=medS, nhist=nhist, sameO=sameO,
             nD2=D2.sum(axis=(2, 3)), FPM=FPMs, n=pp['n'])


def run_leg(tmp, cell):
    store = os.path.join(tmp, f"split_{cell['key']}.npz")
    env = dict(os.environ)
    env.pop('T3_ROT', None)
    r = subprocess.run([sys.executable, '-X', 'utf8', os.path.abspath(__file__),
                        '--leg', store, json.dumps(cell)], env=env, cwd=ROOT)
    if r.returncode != 0:
        sys.exit("stage 4QG split: the leg did not finish")
    with np.load(store) as z:
        return {k: z[k] for k in z.files}


# ------------------------------------------------------------ combiner
TUP_ALL = np.array(list(itertools.product(range(4), repeat=NB)))
TUP_EQ = np.array([[w]*NB for w in range(4)])


def combine(ALLb, LNPI, tuples, fpm_split, bins=range(NB)):
    """J[a, FC, FF, KW, t]: ln of (likelihood x priors) of Q1-Q3 jointly,
    marginalized over each stratum's FPM and SQ, at the WS tuple t (one WS
    node per separation bin); fpm_split: FPM own value per bin (and per
    stratum). bins: the separation bins taken (default all four; tuples
    then index those bins in order). Constants of the flat priors left out
    except where they differ between rows (they do not)."""
    na = ALLb.shape[0]
    bins = list(bins)
    J = []
    for ai in range(na):
        S = LNPI[:, None, None, None].copy()
        for q in CLEAN:
            T = ALLb[ai, q]                 # (FC, FF, FPM, KW, SQ, WS, B)
            if fpm_split:
                F = logsumexp(T, axis=2)    # (FC, FF, KW, SQ, WS, B)
                X = 0.0
                for j, b in enumerate(bins):
                    X = X + F[:, :, :, :, tuples[:, j], b]
                S = S + logsumexp(X, axis=3)            # over SQ
            else:
                X = 0.0
                for j, b in enumerate(bins):
                    X = X + T[:, :, :, :, :, tuples[:, j], b]
                S = S + logsumexp(X, axis=(2, 4))       # over FPM, SQ
        J.append(S)
    return np.array(J)                       # (A, FC, FF, KW, NT)


def fpm_post(ALLb, LNPI, tuples, q, b):
    """posterior of the FPM node of stratum q in bin b, FPM split per bin"""
    na = ALLb.shape[0]
    acc = []
    for ai in range(na):
        S = LNPI[:, None, None, None, None].copy()      # (FC,FF,KW,NT,FPM)
        for qq in CLEAN:
            T = ALLb[ai, qq]
            F = logsumexp(T, axis=2)
            X = 0.0
            for j in range(NB):
                if qq == q and j == b:
                    X = X + np.moveaxis(T[:, :, :, :, :, tuples[:, j], j],
                                        2, -1)       # (FC,FF,KW,SQ,NT,FPM)
                else:
                    X = X + F[:, :, :, :, tuples[:, j], j][..., None]
            S = S + logsumexp(X, axis=3)
        acc.append(logsumexp(S, axis=(0, 1, 2, 3)))
    lz = logsumexp(np.array(acc), axis=0)
    return np.exp(lz - logsumexp(lz))


def summarize(J, agrid, tuples):
    i0 = int(np.argmin(np.abs(agrid - 0.0)))
    i5 = int(np.argmin(np.abs(agrid - 0.5)))
    lzA = logsumexp(J, axis=(1, 2, 3, 4))
    pa = np.exp(lzA - logsumexp(lzA))
    jv = float(lzA[i5] - lzA[i0])
    J10 = J[:, 1]
    l10 = logsumexp(J10, axis=(1, 2, 3))
    j10 = float(l10[i5] - l10[i0])
    lzc = logsumexp(J, axis=(0, 2, 3, 4))
    pfc = np.exp(lzc - logsumexp(lzc))
    lzt = logsumexp(J, axis=(0, 1, 2, 3))
    pt = np.exp(lzt - logsumexp(lzt))
    pws = np.zeros((tuples.shape[1], 4))
    for j in range(tuples.shape[1]):
        for w in range(4):
            pws[j, w] = pt[tuples[:, j] == w].sum()
    return dict(E=-jv, E10=-j10, A=float(np.sum(pa*agrid)), pa=pa, pfc=pfc,
                pt=pt, pws=pws, p0=float(pa[i0]))


def fmt(w, grid, nd=4):
    return ', '.join(f"{float(g):g}: {float(x):.{nd}f}" for g, x in zip(grid, w))


# ------------------------------------------------------------ committed
def parse_committed():
    txt = io.open(os.path.join(ROOT, COMMITTED), encoding='utf-8').read()
    got = {}
    cur = None
    for l in txt.split('\n'):
        m = re.match(r'^  (R\d) \(.*?\): E (\S+) \(c20 .*?\); E10 (\S+) '
                     r'\(c20 .*?\); A (\S+) \(c20', l)
        if m:
            cur = m.group(1)
            got[cur] = dict(E=m.group(2), E10=m.group(3), A=m.group(4))
            continue
        if cur is None:
            continue
        m = re.match(r'^    amplitude posterior: (.*)$', l)
        if m and 'pa' not in got[cur]:
            got[cur]['pa'] = m.group(1)
        m = re.match(r'^    companion-fraction posterior: (.*)$', l)
        if m and 'pfc' not in got[cur]:
            got[cur]['pfc'] = m.group(1)
        m = re.match(r'^    WS: (.*?); added nodes', l)
        if m and 'pws' not in got[cur]:
            got[cur]['pws'] = m.group(1)
    return got


# ------------------------------------------------------------ main
def main():
    for k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_ROT',
              'S4QE_STRATA', 'S4QE_STRATA_DIR', 'S4QE_OUT', 'S4QF_OUT',
              'S4QF_EDGES_STANDIN', 'S4QG_STANDIN'):
        if k in os.environ:
            sys.exit(f"stage 4QG split: unset {k} and run again")
    outp = (os.environ.get('S4QG_SPLIT_OUT', '') or 'data/stage4qg_split.txt'
            ).replace('\\', '/')
    outabs = outp if os.path.isabs(outp) else os.path.join(ROOT, outp)
    if os.path.exists(outabs):
        sys.exit(f"stage 4QG split: {outp} exists and is not overwritten; "
                 f"name a new output with env S4QG_SPLIT_OUT")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    t0 = time.time()
    sys.path.insert(0, HERE)
    os.chdir(ROOT)
    import stage4qf_edges_read as ER  # the reader's leg

    present = []
    for name, law, depth, tag, seed, ln in RUNS:
        f = files(tag, law, seed)
        if all(os.path.exists(p) for p in f.values()):
            present.append(dict(key=name, name=name, law=law, depth=depth,
                                tag=tag, seed=seed, lines=ln, f=f))
    names = [c['name'] for c in present]
    assert all(n in names for n in ('R0', 'R2')), names

    out(f"STAGE 4QG, PART S: where the floor comes from (plan "
        f"calcs/stage4qg_spec.md, addition 2026-12-16 07:22 UTC, Part S). "
        f"Run {stamp}. Stored tables only; EDR3 only; no DR4 table; no GPU; "
        f"moves no credence.")
    out("Script calcs/stage4qg_split.py. The reader's per-quartile tables "
        "rebuilt on pair velocities with the axis turn removed (T3_ROT=1), "
        "one histogram-matrix product per separation bin (0.2-2, 2-6, 6-20, "
        "20-50 kAU); the combiner of calcs/stage4qg_read.py (Q1-Q3 jointly, "
        "FPM and SQ per stratum, FC FF KW WS shared, measured companion "
        "prior, flat over the 13 amplitude nodes and over every nuisance "
        "axis), with the second width WS and/or the noise factor FPM given "
        "an own value per separation bin (flat prior over the nodes in each "
        "bin).")
    out("E = -(lnZ(0.5) - lnZ(0)); E10 = the same at companion node 0.10; "
        "A = marginal amplitude; WS nodes " + ', '.join(f'{w:g}' for w in WS_J)
        + " km/s; FPM nodes " + ', '.join(f'{x:g}' for x in FPM_J) + ".")
    out("runs present: " + ', '.join(
        f"{c['name']} ({c['law']} {c['seed']}, depth term "
        f"{'on' if c['depth'] else 'off'}, tag {c['tag']})" for c in present)
        + "; not present: " + (', '.join(
            r[0] for r in RUNS if r[0] not in names) or 'none'))
    out("Lines S1, S2, S3 apply to R0 and R2 only; every other run is "
        "printed without a line.")
    out('')

    # ------------------------------------------------ legs
    res = {}
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        assert not os.path.abspath(tmp).lower().startswith(ROOT.lower()), tmp
        legc = [dict(key=c['key'], law=c['law'], f=c['f']) for c in present
                if c['seed'] == ER.SEED]
        Ron = ER.run_leg('on', tmp, legc) if legc else {}
        for c in present:
            d = run_leg(tmp, dict(key=c['key'], law=c['law'], seed=c['seed'],
                                  f=c['f']))
            ALLb = d['ALLb']
            sb = ALLb.sum(axis=-1)
            dself = float(np.max(np.abs(sb - d['full'])))
            if c['seed'] == ER.SEED:
                ref = Ron['ALL_' + c['key']]
                dref = float(np.max(np.abs(sb - ref)))
                assert np.array_equal(Ron['LNPI_' + c['key']], d['LNPI'])
                assert np.array_equal(np.asarray(Ron['gS_' + c['key']], float),
                                      np.asarray(d['gS'], float))
                what = ("the table of the reader's leg (calcs/stage4qf_edges_"
                        "read.py run_leg('on'), as calcs/stage4qg_read.py "
                        "calls it)")
            else:
                dref = dself
                what = ("R.strata_from_hist on the full histogram in the same "
                        "process (the reader's leg reads realization 31 only)")
            check(f"S0b-{c['name']}", max(dref, dself) <= TOL,
                  f"{c['name']}: sum over the four separation bins against "
                  f"{what}: largest |difference| {dref:.2e}; against the "
                  f"full product in the same leg {dself:.2e} (bar {TOL:g})")
            assert [float(x) for x in d['FPM']] == FPM_J, d['FPM']
            assert ALLb.shape[7] == len(WS_J)
            res[c['name']] = dict(c=c, ALLb=ALLb, LNPI=d['LNPI'],
                                  agrid=np.asarray(d['gS'], float), d=d)
        del Ron
    out('')

    # ------------------------------------------------ S0
    com = parse_committed()
    s0_ok = True
    for nm in ('R0', 'R1', 'R2', 'R3'):
        if nm not in res:
            check(f"S0-{nm}", False, f"{nm} not present")
            s0_ok = False
            continue
        r = res[nm]
        J = combine(r['ALLb'], r['LNPI'], TUP_EQ, False)
        s = summarize(J, r['agrid'], TUP_EQ)
        r['eq'] = s
        mine = dict(E=f"{s['E']:.5f}", A=f"{s['A']:.6f}",
                    pa=fmt(s['pa'], r['agrid']), pws=fmt(s['pws'][0], WS_J))
        bad = [k for k in ('E', 'A', 'pa', 'pws') if mine[k] != com[nm][k]]
        # the forced-equal tuples: the WS marginal of every bin is the same
        same_bins = all(np.array_equal(s['pws'][0], s['pws'][j])
                        for j in range(NB))
        ok = not bad and same_bins
        s0_ok = s0_ok and ok
        check(f"S0-{nm}", ok,
              f"{nm}, WS forced equal in the four bins: E {mine['E']} "
              f"(committed {com[nm]['E']}), A {mine['A']} (committed "
              f"{com[nm]['A']}), amplitude posterior "
              f"{'same' if mine['pa'] == com[nm]['pa'] else 'DIFFERS'} in "
              f"every printed digit, WS posterior {mine['pws']} (committed "
              f"{com[nm]['pws']})" + (f"; differing: {bad}" if bad else ''))
        e10 = f"{s['E10']:.5f}"
        pfc = fmt(s['pfc'], FCN)
        check(f"S0x-{nm}", e10 == com[nm]['E10'] and pfc == com[nm]['pfc'],
              f"(extra, not the plan's check) {nm}: E10 {e10} (committed "
              f"{com[nm]['E10']}), companion-fraction posterior "
              f"{'same' if pfc == com[nm]['pfc'] else 'DIFFERS: ' + pfc}")
    s0b_ok = all(ok for n, ok in CHECKS if n.startswith('S0b'))
    out('')
    if not (s0_ok and s0b_ok):
        out("S0 or S0b FAILED: the split is not read (the plan: a reader that "
            "fails S0 is not used).")
        finish(outabs, outp, t0)
        return

    # ------------------------------------------------ the split read
    out("THE SPLIT READ: WS own value per separation bin (shared over Q1-Q3), "
        "FPM per stratum shared over the bins, all else as in the reader")
    for nm, r in res.items():
        c = r['c']
        J = combine(r['ALLb'], r['LNPI'], TUP_ALL, False)
        s = summarize(J, r['agrid'], TUP_ALL)
        r['ws'] = s
        r['J_ws'] = J
        out(f"  {nm} ({c['law']} {c['seed']}, depth term "
            f"{'ON' if c['depth'] else 'off'}, tag {c['tag']})"
            + ("" if c['lines'] else " [no line]")
            + f": E {s['E']:.5f}; E10 {s['E10']:.5f}; A {s['A']:.6f}; "
            f"share on amplitude 0 {s['p0']:.4f}")
        out(f"    amplitude posterior: {fmt(s['pa'], r['agrid'])}")
        out(f"    companion-fraction posterior: {fmt(s['pfc'], FCN)}")
        for j in range(NB):
            hi = float(s['pws'][j, 2:].sum())
            out(f"    WS in bin {SBN[j]} kAU: {fmt(s['pws'][j], WS_J)}; on "
                f"0.10 or more {hi:.4f}"
                + (f" -> {'asks' if hi >= 0.50 else 'does not ask'}"
                   if c['lines'] else ''))
        top = np.argsort(s['pt'])[::-1][:5]
        out("    largest WS tuples (bins 0.2-2/2-6/6-20/20-50): " + '; '.join(
            '/'.join(f"{WS_J[w]:g}" for w in TUP_ALL[t]) + f" {s['pt'][t]:.4f}"
            for t in top))
        if 'eq' in r:
            out(f"    (forced equal, = the reader: E {r['eq']['E']:.5f}, A "
                f"{r['eq']['A']:.6f}, share on 0 {r['eq']['p0']:.4f})")
    out('')

    # ------------------------------------------------ lines
    out("LINES S1, S2, S3 (R0 and R2; applied mechanically, as written in "
        "the plan)")
    ask = {n: [float(res[n]['ws']['pws'][j, 2:].sum()) >= 0.50
               for j in range(NB)] for n in ('R0', 'R2')}
    for n in ('R0', 'R2'):
        out(f"  {n}: bins asking for the floor (share on 0.10 km/s or more "
            f">= 0.50): " + ', '.join(
                f"{SBN[j]} {'yes' if ask[n][j] else 'no'} "
                f"({res[n]['ws']['pws'][j, 2:].sum():.4f})" for j in range(NB)))
    if all(all(ask[n]) for n in ask):
        s1 = 'ALL SEPARATIONS'
    elif all(ask[n][0] and ask[n][1] and not ask[n][2] and not ask[n][3]
             for n in ask):
        s1 = 'CLOSE ONLY'
    elif all(ask[n][2] and ask[n][3] and not ask[n][0] and not ask[n][1]
             for n in ask):
        s1 = 'WIDE ONLY'
    else:
        s1 = 'MIXED'
    out(f"  S1 (where): {s1}")
    p0 = {n: res[n]['ws']['p0'] for n in ('R0', 'R2')}
    if all(p0[n] >= 0.90 for n in p0):
        s2 = 'HOLDS'
    elif all(p0[n] >= 0.50 for n in p0):
        s2 = 'PARTLY'
    else:
        s2 = 'MOVES'
    out(f"  S2 (zero preferred, floor free per bin): share on amplitude 0 "
        f"R0 {p0['R0']:.4f}, R2 {p0['R2']:.4f} -> {s2}")
    Es = {n: res[n]['ws']['E'] for n in ('R0', 'R2')}
    if all(Es[n] >= 5 for n in Es):
        s3 = 'HOLDS'
    elif all(Es[n] >= 0 for n in Es):
        s3 = 'WEAKENED'
    else:
        s3 = 'FAILS'
    out(f"  S3 (exclusion, floor free per bin): E R0 {Es['R0']:.5f}, R2 "
        f"{Es['R2']:.5f} (shared fit: {res['R0']['eq']['E']:.5f}, "
        f"{res['R2']['eq']['E']:.5f}) -> {s3}")
    out(f"  My statements (plan): S1 ALL SEPARATIONS 0.35, MIXED 0.30, CLOSE "
        f"ONLY 0.25, WIDE ONLY 0.10 -> {s1}; S2 HOLDS 0.55 -> {s2}; S3 HOLDS "
        f"0.90 -> {s3}")
    out('')

    # ------------------------------------------------ D (i), (ii)
    for label, fsplit, tuples in (
            ("(i) FPM own value per separation bin (per stratum), WS shared",
             True, TUP_EQ),
            ("(ii) FPM and WS both split per separation bin", True, TUP_ALL)):
        out(f"PRINTED WITHOUT A LINE {label}")
        for nm, r in res.items():
            J = combine(r['ALLb'], r['LNPI'], tuples, fsplit)
            s = summarize(J, r['agrid'], tuples)
            out(f"  {nm}: E {s['E']:.5f}; E10 {s['E10']:.5f}; A {s['A']:.6f};"
                f" share on amplitude 0 {s['p0']:.4f}")
            out(f"    amplitude posterior: {fmt(s['pa'], r['agrid'])}")
            out(f"    companion-fraction posterior: {fmt(s['pfc'], FCN)}")
            if tuples is TUP_EQ:
                out(f"    WS (shared): {fmt(s['pws'][0], WS_J)}")
            else:
                for j in range(NB):
                    out(f"    WS in bin {SBN[j]} kAU: {fmt(s['pws'][j], WS_J)};"
                        f" on 0.10 or more {s['pws'][j, 2:].sum():.4f}")
            for q in CLEAN:
                parts = []
                for b in range(NB):
                    w = fpm_post(r['ALLb'], r['LNPI'], tuples, q, b)
                    parts.append(f"{SBN[b]}: mean {np.sum(w*np.asarray(FPM_J)):.3f}"
                                 f", on 4.2+6.0 {w[6:].sum():.3f}, largest on "
                                 f"{FPM_J[int(np.argmax(w))]:g}")
                out(f"    FPM of Q{q + 1} per bin: " + '; '.join(parts))
        out('')

    # ------------------------------------------------ D (iii)
    out("PRINTED WITHOUT A LINE (iii) where the difference lnL(amplitude 0) - "
        "lnL(amplitude 0.5) comes from, per separation bin (positive = "
        "amplitude 0 favoured)")
    for nm, r in res.items():
        ALLb, LNPI, ag = r['ALLb'], r['LNPI'], r['agrid']
        i0 = int(np.argmin(np.abs(ag))); i5 = int(np.argmin(np.abs(ag - 0.5)))
        ALL = ALLb.sum(axis=-1)
        # the best node of the shared fit: max over (a, FC, FF, KW, WS) of
        # LNPI + sum_q max over (FPM_q, SQ_q) of lnL_q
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
            node[q] = (pi, si)
        out(f"  {nm}: best node amplitude {ag[ab]:g}, FC {FCN[fc]:g}, FF "
            f"index {ff}, KW index {kw}, WS {WS_J[ws]:g}; " + ', '.join(
                f"Q{q + 1} FPM {FPM_J[node[q][0]]:g} SQ index {node[q][1]}"
                for q in CLEAN))
        tot = np.zeros(NB)
        for q in CLEAN:
            pi, si = node[q]
            dq = ALLb[i0, q, fc, ff, pi, kw, si, ws] - \
                ALLb[i5, q, fc, ff, pi, kw, si, ws]
            tot = tot + dq
            out(f"    Q{q + 1}: " + ', '.join(
                f"{SBN[b]} {dq[b]:+.3f}" for b in range(NB))
                + f"; sum {dq.sum():+.3f}")
        out(f"    Q1-Q3: " + ', '.join(f"{SBN[b]} {tot[b]:+.3f}"
                                       for b in range(NB))
            + f"; sum {tot.sum():+.3f}")
        mb = []
        for b in range(NB):
            Jb = combine(ALLb, LNPI, np.array([[w] for w in range(4)]), False,
                         bins=[b])
            lz = logsumexp(Jb, axis=(1, 2, 3, 4))
            mb.append(float(lz[i0] - lz[i5]))
        out(f"    marginalized on each bin alone (Q1-Q3 jointly, all "
            f"nuisances of that bin's likelihood marginalized; these do not "
            f"add up to E): " + ', '.join(f"{SBN[b]} {mb[b]:+.3f}"
                                          for b in range(NB)))
    out('')

    # ------------------------------------------------ D (iv)
    d = next(iter(res.values()))['d']
    out("PRINTED WITHOUT A LINE (iv) per clean stratum and separation bin: "
        "pairs, and the median formal pair-velocity error of the noise pool "
        "(km/s; calcs/dr4_t3_loader.py t3_load('edr3', 'scale:1') and "
        "t3_strata(): PLOs = sigma_O, the pool the fit draws the observed "
        "noise from (calcs/stage9i_finealpha.py lines 545-560, used at "
        "lines 630-631); PLs = sigma_S, identical here (scale:1): "
        f"{'yes' if bool(d['sameO']) else 'NO'})")
    for q in CLEAN:
        out(f"  Q{q + 1}: " + '; '.join(
            f"{SBN[b]}: {int(d['npair'][q][b])} pairs (reader histogram "
            f"{int(d['nhist'][q][b])}, the fit's stored D2 "
            f"{int(d['nD2'][q][b])}), median {d['medO'][q][b]:.4f} km/s"
            for b in range(NB)))
    out("  The second width enters calcs/stage9i_finealpha.py lines 663-670 "
        "as sqrt((sg*fpm)^2 + (ws/4.74047)^2) with sg = pool value/4.74047: "
        "WS is in km/s, the same unit as the pool values above, added in "
        "quadrature to the scaled formal error of each pair.")
    out('')
    finish(outabs, outp, t0)


def finish(outabs, outp, t0):
    nbad = [n for n, ok in CHECKS if not ok]
    out(f"done ({(time.time() - t0) / 60:.1f} min)")
    out(f"checks: {len(CHECKS) - len(nbad)} of {len(CHECKS)} PASS"
        + (f"; FAILED: {', '.join(nbad)}" if nbad else ''))
    with io.open(outabs, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')
    print(f"saved: {outp}")
    sys.exit(1 if nbad else 0)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--leg':
        leg(sys.argv[2], sys.argv[3])
    else:
        main()
