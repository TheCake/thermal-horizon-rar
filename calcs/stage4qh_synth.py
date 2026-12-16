# -*- coding: utf-8 -*-
"""
Stage 4QH, line W4: what a Newtonian sky gives at the weight 0.10 (plan
calcs/stage4qh_spec.md, "What is read, and the lines", W4; stored tables,
no GPU, EDR3 only, no DR4 table, moves no credence; the line is applied here
mechanically).

Tables at the weight w = 0.10 of the near-parabolic eccentricity component:
  model population 31:  R6 tag c20j0se10 (simple), R7 tag c20j0be10 (BE)
  model population 101: p101s tag c20j0s101e10 (simple),
                        p101b tag c20j0b101e10 (BE)

W4, per family: 200 skies drawn from the tables of population 31 at
amplitude 0 and, for every other axis, at the node that fits the real sky
best AMONG THE NODES OF AMPLITUDE 0 (the rule of calcs/stage4qg_split.py item
(iii), the maximum over (FC, FF, KW, WS) of LNPI + sum over Q1-Q3 of the
maximum over (FPM_q, SQ_q), restricted to the amplitude node 0; then each
stratum's (FPM, SQ) at that node); each sky read with the tables of
population 31 (own read, the control) and of population 101 (cross read).
  p0 = the share of the cross-read skies whose posterior share on zero is at
       or below that of the REAL sky read the same way (population 101's
       tables at w = 0.10, through this script's combiner; compared with the
       value printed by calcs/stage4qh_read.py for p101s / p101b when its
       output exists).
  Control: own read median share on zero at least 0.50 in each family, else
       the test is VOID (read here as: VOID if the control fails in either
       family, as part T of stage 4QG did).
  W4: NULL-COMPATIBLE if p0 is at least 0.05 in at least one family; NOT
       NULL-COMPATIBLE if below 0.01 in both; BETWEEN otherwise.
Printed without a line: the same for skies drawn at amplitude 0.3 (at the
node that fits the real sky best among the nodes of amplitude 0.3; median A,
share of skies with the largest posterior on 0.3 or 0.4, median share on
zero, median E), the median A and E of every set, the 5th, 16th, 50th, 84th,
95th percentiles of the share on zero of the null cross reads, and the
reverse direction (drawn from 101 at its own best amplitude-0 node, read with
101 and 31; the real value then is the real sky read with 31's tables =
R6 / R7, whose printed values in data/stage4qg_read2.txt are compared).

Machinery: that of calcs/stage4qg_synth.py, imported (table_of, combine, summ,
read_counts, stats, fmt; it sets T3_ROT=1 for the loader on import). Its
draw() is fixed at amplitude 0, so draw_at() here is its copy with the
amplitude index as an argument (check D: with amplitude 0 it returns the
same counts as draw() for the same seed).

Checks: (ii) per table, the stored uncorrected counts D2 through the count
path return the E and A of the stored table through the same combiner, 1e-9;
(ii-b) the batched combiner equals joint()/amp_of()/post_shared() of
calcs/stage4qf_edges_read.py on the stored table, 1e-9; (ii-c) the real sky
on corrected velocities through this path returns E, A, the WS posterior and
the share on zero printed for R6 / R7 in data/stage4qg_read2.txt (and for
p101s / p101b in data/stage4qh_read.txt, when it exists), every printed
digit; (bn) the best node is printed, and where the unrestricted best node
of calcs/stage4qg_synth.py has amplitude 0 the restricted one equals it;
(iii) the probabilities of every drawn cell sum to 1 per stratum and
separation bin, 1e-9; (iv) the pairs per stratum and separation bin of every
sky equal the real ones; (D) draw_at against draw().

Seeds (numpy default_rng): SEED0 + 1000*d + 100*f + t, SEED0 = 20264116,
d = 0 drawn from 31 / 1 drawn from 101, f = 0 simple / 1 BE, t = 0 amplitude
0 / 1 amplitude 0.3.

Modes:
  full     (default): needs p101s and p101b with their W0 PASS line and a P0
           line without FAIL in data/stage4qh.log; writes
           data/stage4qh_synth.txt (env S4QH_SYNTH_OUT for another name; an
           existing output is never overwritten).
  reduced  env S4QH_SYNTH_OWN=1: population 31 only, own reads, both truths
           (a test of the path; not a result; no line decided). Its output
           must be named with S4QH_SYNTH_OUT and lie outside the repository.

run from the repository root (after calcs/stage4qh_read.py):
  py -X utf8 calcs/stage4qh_synth.py
"""
import datetime
import io
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import stage4qg_synth as SY           # noqa: E402  sets T3_ROT=1, chdir ROOT
import numpy as np                    # noqa: E402
from scipy.special import logsumexp   # noqa: E402
import dr4_t3_read as R               # noqa: E402
import stage4qf_edges_read as ER      # noqa: E402
import stage4qg_read2 as G2           # noqa: E402
import stage4qh_read as HR            # noqa: E402  (definitions only)

T0 = time.time()
OWN_ONLY = os.environ.get('S4QH_SYNTH_OWN', '') == '1'
NSKY = SY.NSKY
assert NSKY == 200
SEED0 = 20264116
TOL = 1e-9
CLEAN = SY.CLEAN
FPM_J, WS_J, FCN = SY.FPM_J, SY.WS_J, SY.FCN
FAMS = ('simple', 'BE')
TAB = {('simple', 31): ('R6', 'c20j0se10'), ('BE', 31): ('R7', 'c20j0be10'),
       ('simple', 101): ('p101s', 'c20j0s101e10'),
       ('BE', 101): ('p101b', 'c20j0b101e10')}
TRUTHS = (0.0, 0.3)
READ2 = 'data/stage4qg_read2.txt'
HREAD = 'data/stage4qh_read.txt'
QLOG_H = 'data/stage4qh.log'
MARK_VOID, MARK_NULL, MARK_NOT = 0.50, 0.05, 0.01
PCT = (5, 16, 50, 84, 95)

lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(str(s))


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


fmt = SY.fmt


def load_table(law, seed):
    """SY.load_table with this stage's tags (its body, TAB replaced)"""
    name, tag = TAB[(law, seed)]
    f = G2.files31(tag, law, 'data', seed=seed)
    sc = ER.scfg(f)
    ALL, gS, LNPI = R.load_strata(sc, seed, law)
    LPS = R.load_strata_lpp(sc, seed, law)
    mats, shp, skip = R.strata_mats(LPS)
    del LPS
    assert shp == ALL.shape, (shp, ALL.shape)
    with np.load(f['t9i'], allow_pickle=True) as z:
        D2, FPM, SQ = z['D2'], z['FPM'], z['SQ']
        wr = float(z['wr'])
    with np.load(f['t9j'], allow_pickle=True) as z:
        assert np.array_equal(z['D2'], D2), 'D2 of 9i and 9j differ'
        assert float(z['wr']) == wr
    assert wr == 0.10, (name, wr)
    assert [float(x) for x in FPM] == FPM_J, FPM
    assert shp[7] == len(WS_J), shp
    assert shp[5] == 3, shp
    return dict(name=name, tag=tag, law=law, seed=seed, ALL=ALL,
                gS=np.asarray(gS, float), LNPI=LNPI, mats=mats, shp=shp,
                skip=skip, D2=D2, SQ=SQ)


def best_node_at(ALL, LNPI, ai):
    """the rule of calcs/stage4qg_split.py item (iii) restricted to the
    amplitude node ai (SY.best_node with its loop over ai fixed)"""
    M = LNPI[:, None, None, None].copy()
    for q in CLEAN:
        M = M + ALL[ai, q].max(axis=(2, 4))
    k = np.unravel_index(int(np.argmax(M)), M.shape)
    fc, ff, kw, ws = k
    node = {}
    for q in CLEAN:
        T = ALL[ai, q, fc, ff, :, kw, :, ws]
        pi, si = np.unravel_index(int(np.argmax(T)), T.shape)
        node[q] = (int(pi), int(si))
    return dict(ab=int(ai), fc=int(fc), ff=int(ff), kw=int(kw), ws=int(ws),
                node=node)


def draw_at(T, bn, cq, seed, nsb, shape):
    """SY.draw with the amplitude node bn['ab'] and WS node bn['ws'] of the
    best node (its body otherwise unchanged)"""
    rng = np.random.default_rng(seed)
    Hq, lost, dmax, ok = {}, 0, 0.0, True
    for q in CLEAN:
        pi, si = bn['node'][q]
        cell = (bn['ab'], bn['fc'], bn['ff'], pi, bn['kw'], si, bn['ws'])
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


def node_txt(bn, agrid):
    return (f"amplitude {agrid[bn['ab']]:g}, FC {FCN[bn['fc']]:g}, FF index "
            f"{bn['ff']}, KW index {bn['kw']}, WS {WS_J[bn['ws']]:g}; "
            + ', '.join(f"Q{q + 1} FPM {FPM_J[bn['node'][q][0]]:g} SQ index "
                        f"{bn['node'][q][1]}" for q in CLEAN))


def parse_hread(path):
    """{id: dict(E, A, p0)} of the RUN lines of calcs/stage4qh_read.py"""
    p = os.path.join(ROOT, path)
    if not os.path.exists(p):
        return None
    got = {}
    for l in io.open(p, encoding='utf-8').read().split('\n'):
        m = re.match(r'^  RUN (\S+) \(.*?\): E (\S+); E10 (\S+); A (\S+); '
                     r'share on 0 (\S+); lnZ', l)
        if m:
            got[m.group(1)] = dict(E=m.group(2), A=m.group(4), p0=m.group(5))
    return got


def pcts(x):
    return ', '.join(f"{p}th {float(np.percentile(x, p)):.4f}" for p in PCT)


def main():
    outp = os.environ.get('S4QH_SYNTH_OUT', '')
    if OWN_ONLY and not outp:
        sys.exit("stage 4QH synth: the reduced mode needs S4QH_SYNTH_OUT "
                 "(a file outside the repository)")
    outp = (outp or 'data/stage4qh_synth.txt').replace('\\', '/')
    outabs = outp if os.path.isabs(outp) else os.path.join(ROOT, outp)
    inrepo = os.path.abspath(outabs).lower().startswith(ROOT.lower())
    if OWN_ONLY and inrepo:
        sys.exit("stage 4QH synth: the reduced mode writes outside the "
                 "repository only")
    if os.path.exists(outabs):
        sys.exit("stage 4QH synth: the output exists and is not overwritten; "
                 "name a new output with env S4QH_SYNTH_OUT")
    seeds = (31,) if OWN_ONLY else (31, 101)
    if not OWN_ONLY:
        for law in FAMS:
            name, tag = TAB[(law, 101)]
            f = G2.files31(tag, law, 'data', seed=101)
            if not all(os.path.exists(p) for p in f.values()):
                sys.exit(f"stage 4QH synth: {name} (tag {tag}) is not "
                         "complete; nothing written")
            for ck in ('W0', 'P0'):
                l = HR.last_line(QLOG_H, ck, tag)
                good = l is not None and not re.search(r'\bFAIL\b', l) and (
                    ck == 'P0' or bool(re.search(r'\bPASS\b', l)))
                if not good:
                    sys.exit(f"stage 4QH synth: check {ck} of {name} (tag "
                             f"{tag}) is not on record as passed in {QLOG_H}; "
                             "nothing written")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')

    out("STAGE 4QH, LINE W4: what a Newtonian sky gives at the weight 0.10 "
        "(plan calcs/stage4qh_spec.md; line applied mechanically). Run "
        f"{stamp}. Script calcs/stage4qh_synth.py. Stored tables only; EDR3 "
        "only; no DR4 table; no GPU; moves no credence.")
    if OWN_ONLY:
        out("REDUCED MODE (S4QH_SYNTH_OWN=1): model population 31 only, own "
            "reads only; a TEST OF THE PATH, not a result; no line is "
            "decided.")
    out("Tables at w = 0.10: population 31 = R6 (tag c20j0se10, simple), R7 "
        "(tag c20j0be10, BE); population 101 = p101s (tag c20j0s101e10, "
        "simple), p101b (tag c20j0b101e10, BE); joint noise grid FPM "
        + ', '.join(f'{x:g}' for x in FPM_J) + "; WS "
        + ', '.join(f'{x:g}' for x in WS_J) + " km/s; KW 0.7, 1.0, 1.4.")
    out("Read: the combiner of calcs/stage4qg_synth.py (= joint() of "
        "calcs/stage4qf_edges_read.py with a batch axis: Q1-Q3 jointly, FPM "
        "and SQ per stratum, FC FF KW WS shared, the measured companion prior "
        "of the table read, flat over the 13 amplitude nodes and every "
        "nuisance node); a sky's table = its counts x the stored "
        "log-probabilities. Per sky: p0 = share of the amplitude posterior on "
        "0; A = marginal amplitude; E = -(lnZ(0.5) - lnZ(0)).")
    out(f"Skies: {NSKY} per family, direction and truth; multinomial per "
        "clean stratum and separation bin at the real numbers of pairs; seed "
        f"{SEED0} + 1000*d + 100*f + t (d 0 drawn from 31 / 1 from 101; f 0 "
        "simple / 1 BE; t 0 amplitude 0 / 1 amplitude 0.3). Each truth is "
        "drawn at the node that fits the real sky best among the nodes of "
        "its amplitude (rule of calcs/stage4qg_split.py item iii restricted "
        "to that amplitude node). The same skies are read with both "
        "populations' tables.")
    out('')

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
    com2, _ = G2.parse_read(READ2)
    hread = parse_hread(HREAD)

    RES, REAL = {}, {}
    for ifam, law in enumerate(FAMS):
        TT = {}
        for seed in seeds:
            T = load_table(law, seed)
            TT[seed] = T
            nm = T['name']
            out(f"[{law}] tables {nm} (tag {T['tag']}, population {seed}) "
                f"loaded, shape {T['shp']} ({time.time() - T0:.0f} s)")
            HD = {q: T['D2'][q].reshape(1, -1).astype(float) for q in CLEAN}
            TbD = SY.table_of(HD, T)
            sD = SY.summ(SY.combine(TbD, T['LNPI']), T['gS'])
            sS = SY.summ(SY.combine(T['ALL'][None], T['LNPI']), T['gS'])
            dE = abs(float(sD['E'][0] - sS['E'][0]))
            dA = abs(float(sD['A'][0] - sS['A'][0]))
            check(f"ii-{nm}", dE <= TOL and dA <= TOL,
                  f"{nm}: stored uncorrected counts D2 x log-probabilities -> "
                  f"E {sD['E'][0]:.9f}, A {sD['A'][0]:.9f}; stored table -> E "
                  f"{sS['E'][0]:.9f}, A {sS['A'][0]:.9f}; |dE| {dE:.2e}, |dA| "
                  f"{dA:.2e} (bar {TOL:g})")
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
                  f"post_shared() on the stored table: largest |difference| "
                  f"{d:.2e} (bar {TOL:g})")
            del J, TbD
            TbR = SY.table_of({q: H0q[q] for q in CLEAN}, T)
            T['real'] = TbR[0]
            sR = SY.summ(SY.combine(TbR, T['LNPI']), T['gS'])
            del TbR
            REAL[(law, seed)] = dict(p0=float(sR['p0'][0]),
                                     E=float(sR['E'][0]), A=float(sR['A'][0]))
            mine = dict(E=f"{sR['E'][0]:.5f}", A=f"{sR['A'][0]:.6f}",
                        p0=f"{sR['p0'][0]:.4f}")
            if seed == 31:
                c = com2[nm]
                mine['pws'] = fmt(sR['pws'][0], WS_J)
                th = dict(E=c['E'], A=c['A'], p0=HR.p0_of(c.get('pa')),
                          pws=c.get('pws'))
                src = READ2
            elif hread is not None and nm in hread:
                th = hread[nm]
                src = HREAD
            else:
                th, src = None, None
            if th is None:
                out(f"  {nm}, real sky on corrected velocities through this "
                    f"path (no output of calcs/stage4qh_read.py to compare "
                    f"with): E {mine['E']}, A {mine['A']}, share on 0 "
                    f"{mine['p0']}")
            else:
                bad = [k for k in mine if mine[k] != th.get(k)]
                check(f"ii-c-{nm}", not bad,
                      f"{nm}, real sky on corrected velocities through this "
                      f"path: " + ', '.join(f"{k} {mine[k]} ({th.get(k)})"
                                            for k in mine)
                      + f" (in brackets: {src})")
            # best nodes
            bn_all = SY.best_node(T['real'], T['LNPI'])
            T['bn'] = {}
            for ta in TRUTHS:
                ai = int(np.argmin(np.abs(T['gS'] - ta)))
                assert abs(T['gS'][ai] - ta) < 1e-12, (ta, T['gS'])
                T['bn'][ta] = best_node_at(T['real'], T['LNPI'], ai)
                out(f"  {nm} best node among the nodes of amplitude {ta:g}: "
                    f"{node_txt(T['bn'][ta], T['gS'])}")
            out(f"  {nm} best node over every amplitude (calcs/"
                f"stage4qg_synth.py best_node, description): "
                f"{node_txt(bn_all, T['gS'])}")
            ab0 = int(np.argmin(np.abs(T['gS'])))
            if bn_all['ab'] == ab0:
                same = bn_all == T['bn'][0.0]
                check(f"bn-{nm}", same,
                      f"{nm}: the unrestricted best node has amplitude 0 and "
                      f"the restricted one equals it")
            else:
                out(f"  {nm}: the unrestricted best node has amplitude "
                    f"{T['gS'][bn_all['ab']]:g}; no comparison (description)")
        out('')

        for idir, sd in enumerate(seeds):
            Tg = TT[sd]
            reads = [('own', TT[sd])] + ([] if OWN_ONLY else
                                         [('cross', TT[101 if sd == 31 else 31])])
            for it, ta in enumerate(TRUTHS):
                seed = SEED0 + 1000*idir + 100*ifam + it
                t1 = time.time()
                bn = Tg['bn'][ta]
                Hq, lost, dp, okc = draw_at(Tg, bn, cq, seed, nsb, pp['shape'])
                if ta == 0.0 and idir == 0 and ifam == 0:
                    Hq2, _, _, _ = SY.draw(Tg, bn, bn['ws'], cq, seed, nsb,
                                           pp['shape'])
                    same = all(np.array_equal(Hq[q], Hq2[q]) for q in CLEAN)
                    check('D', same,
                          f"draw_at at amplitude 0 returns the same counts as "
                          f"draw() of calcs/stage4qg_synth.py (seed {seed}, "
                          f"{Tg['name']})")
                    del Hq2
                check(f"iii-{Tg['name']}-a{ta:g}", dp <= TOL,
                      f"drawn cells of {Tg['name']} (amplitude {ta:g}): "
                      f"largest |sum of probabilities per stratum and "
                      f"separation bin - 1| {dp:.2e} (bar {TOL:g})")
                check(f"iv-{Tg['name']}-a{ta:g}", okc and lost == 0,
                      f"{NSKY} skies of {Tg['name']} (amplitude {ta:g}, seed "
                      f"{seed}): pairs per stratum and separation bin equal "
                      f"the real ones in every sky: {'yes' if okc else 'NO'}; "
                      f"pairs lost to skipped bins per sky {lost}")
                for rd, Tr in reads:
                    RES[(law, sd, ta, rd)] = dict(r=SY.read_counts(Hq, Tr),
                                                  tab=Tr['name'],
                                                  ag=np.array(Tr['gS']),
                                                  seed=seed)
                out(f"  [{law}] drawn from {Tg['name']} (amplitude {ta:g}, "
                    f"seed {seed}), read " + ', '.join(
                        f"{rd} ({Tr['name']})" for rd, Tr in reads)
                    + f" ({time.time() - t1:.0f} s)")
                del Hq
        del TT
        out('')

    # ------------------------------------------------ table
    out("TABLE per family, direction, truth and read: medians over the skies "
        "of p0 (share on amplitude 0), A, E; for amplitude 0.3 also the "
        "share of skies whose largest posterior is on 0.3 or 0.4")
    for law in FAMS:
        for sd in seeds:
            for ta in TRUTHS:
                for rd in ('own', 'cross'):
                    k = (law, sd, ta, rd)
                    if k not in RES:
                        continue
                    r, tab = RES[k]['r'], RES[k]['tab']
                    line = (f"  {law:<6} drawn from {TAB[(law, sd)][0]} at "
                            f"amplitude {ta:g}, {rd:<5} read ({tab}): p0 "
                            f"{np.median(r['p0']):.4f}; A "
                            f"{np.median(r['A']):.4f}; E "
                            f"{np.median(r['E']):+.3f}")
                    if ta == 0.3:
                        agr = RES[k]['ag']
                        top = agr[np.argmax(r['pa'], axis=1)]
                        sh = float(np.mean(np.isclose(top, 0.3) |
                                           np.isclose(top, 0.4)))
                        line += f"; largest on 0.3 or 0.4 in {sh:.4f} of skies"
                    out(line)
                    out(f"           p0 percentiles: {pcts(r['p0'])}")
    out('')

    # ------------------------------------------------ W4
    out("LINE W4 (drawn from population 31 at amplitude 0; applied "
        "mechanically)")
    own = {law: float(np.median(RES[(law, 31, 0.0, 'own')]['r']['p0']))
           for law in FAMS}
    void = [law for law in FAMS if own[law] < MARK_VOID]
    out("  control, own-read median share on zero (VOID if below 0.50): "
        + ', '.join(f"{law} {own[law]:.4f}" for law in FAMS)
        + (f" -> VOID ({', '.join(void)})" if void else " -> not VOID"))
    if OWN_ONLY:
        out("  the line on the cross read is NOT DECIDED in the reduced mode "
            "(population 101 not read)")
    else:
        p0s = {}
        for law in FAMS:
            r = RES[(law, 31, 0.0, 'cross')]['r']
            real = REAL[(law, 101)]['p0']
            p0s[law] = float(np.mean(r['p0'] <= real))
            out(f"  [{law}] real sky read with {TAB[(law, 101)][0]}'s tables:"
                f" share on zero {real:.4f}; cross-read skies at or below it: "
                f"{int(np.sum(r['p0'] <= real))} of {len(r['p0'])} -> p0 "
                f"{p0s[law]:.4f}")
        if void:
            word = 'VOID'
        elif any(p0s[law] >= MARK_NULL for law in FAMS):
            word = 'NULL-COMPATIBLE'
        elif all(p0s[law] < MARK_NOT for law in FAMS):
            word = 'NOT NULL-COMPATIBLE'
        else:
            word = 'BETWEEN'
        out("  W4 (NULL-COMPATIBLE if p0 at least 0.05 in at least one "
            "family; NOT NULL-COMPATIBLE if below 0.01 in both; BETWEEN "
            f"otherwise): {word}")
        out("  printed without a line, the reverse direction (drawn from 101 "
            "at amplitude 0, read with 31; real value = the real sky read "
            "with 31's tables, R6 / R7):")
        for law in FAMS:
            r = RES[(law, 101, 0.0, 'cross')]['r']
            real = REAL[(law, 31)]['p0']
            out(f"    [{law}] real share on zero {real:.4f}; cross-read skies "
                f"at or below it {int(np.sum(r['p0'] <= real))} of "
                f"{len(r['p0'])} ({float(np.mean(r['p0'] <= real)):.4f})")
    out('')
    nbad = [n for n, ok in CHECKS if not ok]
    out(f"run time {(time.time() - T0) / 60:.1f} min (CPU)")
    out("Moves no credence; changes no wording by itself.")
    out(f"checks: {len(CHECKS) - len(nbad)} of {len(CHECKS)} PASS"
        + (f"; FAILED: {', '.join(nbad)}" if nbad else ''))
    with io.open(outabs, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')
    print(f"saved: {outp if inrepo else 'the output named by S4QH_SYNTH_OUT'}")
    sys.exit(1 if nbad else 0)


if __name__ == '__main__':
    main()
