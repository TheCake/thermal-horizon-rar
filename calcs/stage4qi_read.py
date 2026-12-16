# -*- coding: utf-8 -*-
"""
Stage 4QI, the read (plan calcs/stage4qi_spec.md, "What is read, and the
lines": I1, I2, I3 and what is printed without a line). Stored tables only;
no GPU; EDR3 only; no DR4 table; moves no credence; the lines are applied
here mechanically.

THE RUNS (calcs/stage4qi.sh): weight 0.15, wobble factor KW 0.25, 0.35, 0.5,
0.7, model populations 31, 101, 202, 303, 404, 505, families simple and BE:
  simple  c20j0ske15 (31), c20j0sk<pop>e15 (others)
  BE      c20j0bke15 (31), c20j0bk<pop>e15 (others)
files data/stage9{i,j}_tables_t3<tag>_<pop>_<law>.npz and
data/stage9{i,j}_lpp_t3<tag>_<pop>_<law>.npy. A run is read only if its four
files exist, its stored (eta, wr) are (1.05, 0.15) in 9I and 9J, its KW axis
has 4 nodes, and in data/stage4qi.log its W0 line is PASS and its K0 line
(population 31) or P0 line (the others) is PASS (rule ck_result of
calcs/stage4qi.sh: the last line containing " <check> check <tag> "; PASS if
it contains ": PASS", ABSENT if ": REFERENCE ABSENT", FAIL otherwise). S0 is
printed; PASS, REFERENCE ABSENT or no line do not hold a run, FAIL does.

TABLES. The corrected data histograms (pairs of calcs/dr4_t3_read.py with
T3_ROT=1, set by the import of calcs/stage4qg_synth.py; R.boot_hists
identity) times the stored log-probabilities (9I then 9J along the amplitude,
EX.lp_getter of calcs/stage4qh_extra.py; NaN = a separation bin the fitter
skipped, set to 0 as R.strata_mats does). Per stratum q (Q1-Q3 only; the
combiner reads nothing else) the matrix mats[q] (rows = A x FC x FF x FPM x
KW x SQ x WS, columns = separation bin x velocity bin x angle group) and the
skip mask skip[q] (rows x separation bins).

COMBINATION OF n POPULATIONS (the plan; stage 4QH W6 b generalized): per
stratum, row and cell, p = mean over the n populations of exp(lp_k), taken as
  m + ln( (1/n) e^(lp_1 - m) + ... + (1/n) e^(lp_n - m) ),  m = the largest,
summed in the order of the populations; for n = 2 these are the operations of
EX.avg_getter (0.5 e^(lp1-m) + 0.5 e^(lp2-m)), so the two codes agree bit for
bit; a population combined with itself returns its own values bit for bit.
A separation bin skipped in ANY population at a row is skipped in the
combination at that row (as EX.avg_getter); the numbers of (row, stratum,
bin) entries skipped in some but not all populations and in all are printed.
The real sky's table: per stratum mats[q] @ h_q (the product of EX.build).

THE READ of a table (the shared fit, as calcs/stage4qh_read.py and
calcs/stage4qh_extra.py): ER.joint (Q1-Q3 jointly, FPM and SQ per stratum, FC
FF KW WS shared, the measured companion prior LNPI, flat over every node);
EX.readout: E = -(c(0.5)), A, the amplitude posterior, the share on zero, the
curve c(a) = lzA(a) - lzA(0) over the 13 amplitude nodes, its roughness (rms
of the five second differences over 0-0.6); D0 = largest ln p(a) - ln p(0)
over a > 0 (HR.msumm); the posteriors of the companion fraction FC and the
wobble factor KW (logsumexp of the joint over every other axis).

SYNTHETIC SKIES (I1): HS.best_node_at (the node that fits the real sky best
among the nodes of one amplitude, the real sky read with the tables the skies
are drawn from), HS.draw_at (200 skies per family, direction and truth;
multinomial per clean stratum and separation bin at the real numbers of
pairs), SY.read_counts (the batched combiner). Seeds (numpy default_rng):
SEED0 + 1000*d + 100*f + t, SEED0 = 20264161; d = 0 drawn from half A read
with half B (and with A: the control), d = 1 drawn from half B read with A
(and B), d = 2 drawn from population 31 read with 101 (and 31); f = 0 simple
/ 1 BE; t = 0 amplitude 0 / 1 amplitude 0.3.
  z0 = median share on zero of the Newtonian skies; r3 = share of the skies
  carrying 0.3 whose largest posterior is on 0.3 or 0.4.

LINES (calcs/stage4qi_spec.md, word for word):
  I1 halves A = {31, 202, 404}, B = {101, 303, 505}; RESOLVING if z0 >= 0.50
     and r3 >= 0.75 in both families; NOT RESOLVING if z0 < 0.25 or r3 < 0.50
     in at least one family; BETWEEN otherwise. Control: the Newtonian skies
     drawn from A read with A give z0 >= 0.90 (in both families), else VOID.
  I2 six populations combined, per family, and each half: the read; the
     words of stage 4QH line W2 (HR.zword, HR.xword, HR.dword) on the six-
     population read of both families, printed as "statement" if I1 is
     RESOLVING and as "description" otherwise.
  I3 AGREE if the two halves put their largest posterior share on the same
     or on neighbouring amplitude nodes and their shares on zero differ by
     less than 0.30, in both families; DISAGREE otherwise.
Lines only when all twelve runs are read; otherwise "pending".

CHECKS: per run read (gates) wr, kw, W0, K0/P0, S0; per table set ST (the
stored uncorrected counts D2 through this path return the E and A of the
stored tables through the same combiner, 1e-9; single runs), BC (the real
sky through the batched combiner of the skies equals the read by ER.joint:
E, A, share on zero, 1e-9), DE (D0's E equals the read's E, 1e-9); ID-self
(population 31 combined with itself: the combined log-probabilities equal its
own bit for bit and its read is returned, bar 1e-12, exactness printed);
ID-4QH (R6 with p101s, R7 with p101b at w 0.10, the tables of today: this
n-population code against EX.avg_getter + EX.build of calcs/stage4qh_extra.py
on the same tables: the clean-strata tables bit for bit, the reads to 1e-12,
and the E, A, share on zero, roughness printed in data/stage4qh_extra.txt to
every printed digit); per sky set iii / iv of calcs/stage4qh_synth.py.

TEST MODE (a test of the path; no line counts): env S4QI_STANDIN =
"simple:31=<tag>,101=<tag>;BE:31=<tag>,..." (any tags, 3 or 4 wobble nodes),
S4QI_STANDIN_W = their weight, S4QI_HALVES = "31,..|101,.." (the halves), the
queue-log gate replaced by the gates wr and kw; optional S4QI_SEED0 (with
20264116 the directions A->B and B->A of halves {31} | {101} at w 0.10 are
the skies of calcs/stage4qh_synth.py, and its printed medians are compared,
check SYN). Stand-in tags that have a read in data/stage4qh_read.txt or
data/stage4qg_read2.txt are compared with it (check REF). The output must lie
outside the repository.

run from the repository root (after the twelve runs):
  py -X utf8 calcs/stage4qi_read.py
writes data/stage4qi_read.txt; an existing output is never overwritten (env
S4QI_READ_OUT=<path> for another name).
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '2')          # modest CPU use
import datetime
import gc
import io
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import stage4qh_synth as HS           # noqa: E402  imports SY: T3_ROT=1, chdir
import stage4qg_synth as SY           # noqa: E402
import stage4qh_extra as EX           # noqa: E402
import stage4qh_read as HR            # noqa: E402
import stage4qg_read2 as G2           # noqa: E402
import numpy as np                    # noqa: E402
from scipy.special import logsumexp   # noqa: E402
import dr4_t3_read as R               # noqa: E402
import stage4qf_edges_read as ER      # noqa: E402

T0 = time.time()
TOL = 1e-9
CLEAN = (0, 1, 2)
FAMS = ('simple', 'BE')
FCN = G2.FCN
POPS = (31, 101, 202, 303, 404, 505)
HALF_A = (31, 202, 404)
HALF_B = (101, 303, 505)
W_I = 0.15
ETA = 1.05
KW_I = [0.25, 0.35, 0.5, 0.7]
QLOG = 'data/stage4qi.log'
HREAD = 'data/stage4qh_read.txt'
READ2 = 'data/stage4qg_read2.txt'
EXTRA = 'data/stage4qh_extra.txt'
SYNTH = 'data/stage4qh_synth.txt'
NSKY = HS.NSKY
SEED_DEF = 20264161
TRUTHS = (0.0, 0.3)
PCT = (5, 16, 50, 84, 95)
# ID-4QH: (family, tag 31, tag 101, the label of data/stage4qh_extra.txt)
ID4QH = [('simple', 'c20j0se10', 'c20j0s101e10', 'w 0.10 simple'),
         ('BE', 'c20j0be10', 'c20j0b101e10', 'w 0.10 BE')]
# REF: tag -> (file, key) of an earlier read of the same tables
REFS = {'c20j0se10': (HREAD, 'w10s'), 'c20j0be10': (HREAD, 'w10b'),
        'c20j0s101e10': (HREAD, 'p101s'), 'c20j0b101e10': (HREAD, 'p101b'),
        'c20j0ske10': (HREAD, 'k10s'), 'c20j0bke10': (HREAD, 'k10b'),
        'c20j0sk': (READ2, 'R8')}

lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(str(s))


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


fmt = G2.fmt
show = HR.show


# ------------------------------------------------------------ runs
def tag_of(law, pop):
    s = 's' if law == 'simple' else 'b'
    return f'c20j0{s}ke15' if pop == 31 else f'c20j0{s}k{pop}e15'


def ck_result(name, tag):
    """the rule ck_result of calcs/stage4qi.sh -> (PASS|FAIL|ABSENT|none,
    line)"""
    p = os.path.join(ROOT, QLOG)
    if not os.path.exists(p):
        return 'none', ''
    key = f" {name} check {tag} "
    hit = [l for l in io.open(p, encoding='utf-8', errors='replace').read()
           .split('\n') if key in l]
    if not hit:
        return 'none', ''
    l = hit[-1]
    if ': PASS' in l:
        return 'PASS', l
    if ': REFERENCE ABSENT' in l:
        return 'ABSENT', l
    return 'FAIL', l


def parse_standin(spec):
    """'simple:31=t,101=t;BE:31=t' -> {(law, pop): tag}"""
    got = {}
    for part in spec.split(';'):
        part = part.strip()
        if not part:
            continue
        law, rest = part.split(':', 1)
        assert law in FAMS, law
        for it in rest.split(','):
            p, t = it.split('=')
            got[(law, int(p))] = t.strip()
    return got


def gate(c, test):
    """-> True if the run may be read"""
    f, tag, lab = c['f'], c['tag'], c['lab']
    ew = G2.etawr(f)
    ok1 = all(e == ETA and w == c['w'] for e, w in ew)
    check(f"wr-{c['id']}", ok1,
          f"{lab}: stored (eta, wr) of the 9I and 9J tables {ew[0]}"
          f" and {ew[1]}; needed ({ETA:g}, {c['w']:g})")
    n9i, n9j = G2.kw_axis_len(f)
    ok2 = n9i == n9j and (n9i in (3, 4) if test else n9i == 4)
    c['kw'] = (list(G2.KW_DEFAULT) if n9i == 3 else list(KW_I))
    check(f"kw-{c['id']}", ok2,
          f"{lab}: stored KW axis length 9I {n9i}, 9J {n9j}; nodes used "
          f"{c['kw']} (constants; the tables store no KW grid)")
    if test:
        out(f"  {lab}: TEST, the queue-log gate (W0, K0/P0, S0 of {QLOG}) is "
            f"not applied to a stand-in")
        return bool(ok1 and ok2)
    ok3 = True
    for ck in (('W0', 'K0') if c['pop'] == 31 else ('W0', 'P0', 'S0')):
        st, l = ck_result(ck, tag)
        if ck == 'S0':
            good = st != 'FAIL'
            check(f"{ck}-{c['id']}", good,
                  f"{lab}: check S0 of tag {tag} in {QLOG}: {st} (PASS, "
                  f"REFERENCE ABSENT or no line do not hold the run)")
        else:
            good = st == 'PASS'
            check(f"{ck}-{c['id']}", good,
                  f"{lab}: check {ck} of tag {tag} in {QLOG}: {st}")
        ok3 &= good
    return bool(ok1 and ok2 and ok3)


# ------------------------------------------------------------ tables
def load_single(c):
    """-> dict(mats, skip, shp, LNPI, gS, ALLs) of one run (clean strata)"""
    sc = ER.scfg(c['f'])
    ALLs, gS, LNPI = R.load_strata(sc, c['pop'], c['law'])
    get = EX.lp_getter(c['f'])
    mats, skip = {}, {}
    for q in CLEAN:
        m = get(q)
        nsb = m.shape[-3]
        nb = int(np.prod(m.shape[-3:]))
        m = np.ascontiguousarray(m.reshape(-1, nb))
        bad = np.isnan(m).reshape(m.shape[0], nsb, -1)
        assert np.all(bad.all(axis=2) | (~bad).all(axis=2)), \
            'a NaN that does not fill a whole separation bin'
        skip[q] = bad.all(axis=2)
        del bad
        m[np.isnan(m)] = 0.0
        mats[q] = m
    with np.load(c['f']['t9i'], allow_pickle=True) as z:
        D2 = z['D2']
    return dict(mats=mats, skip=skip, shp=tuple(ALLs.shape), LNPI=LNPI,
                gS=np.asarray(gS, float), ALLs=ALLs, D2=D2)


def avg_n(sets):
    """n tables (dicts of load_single) -> the combined dict (mats, skip,
    shp, LNPI, gS) and the skip counts"""
    s0 = sets[0]
    for s in sets[1:]:
        assert np.array_equal(s['LNPI'], s0['LNPI'])
        assert np.array_equal(s['gS'], s0['gS'])
        assert s['shp'] == s0['shp']
    n = len(sets)
    w = 1.0/n
    mats, skip = {}, {}
    st = dict(some=0, all=0, entries=0)
    for q in CLEAN:
        ms = [s['mats'][q] for s in sets]
        sks = [s['skip'][q] for s in sets]
        anysk = np.zeros_like(sks[0])
        allsk = np.ones_like(sks[0])
        for k in sks:
            anysk |= k
            allsk &= k
        st['some'] += int((anysk & ~allsk).sum())
        st['all'] += int(allsk.sum())
        st['entries'] += int(anysk.size)
        mx = ms[0].copy()
        for m in ms[1:]:
            np.fmax(mx, m, out=mx)
        with np.errstate(invalid='ignore', over='ignore'):
            sm = w*np.exp(ms[0] - mx)
            for m in ms[1:]:
                sm = sm + w*np.exp(m - mx)
            v = mx + np.log(sm)
        del sm
        v[np.isneginf(mx)] = -np.inf
        del mx
        nv = v.shape[1] // anysk.shape[1]
        v[np.repeat(anysk, nv, axis=1)] = 0.0
        mats[q] = v
        skip[q] = anysk
    return dict(mats=mats, skip=skip, shp=s0['shp'], LNPI=s0['LNPI'],
                gS=s0['gS']), st


def real_table(T, Hfull):
    """the real sky's lnL table (A, NQ, FC, FF, FPM, KW, SQ, WS), clean
    strata (the product of EX.build: mats[q] @ h)"""
    shp = T['shp']
    ALL = np.zeros(shp)
    sub = (shp[0],) + shp[2:]
    for q in CLEAN:
        ALL[:, q] = (T['mats'][q] @ Hfull[q]).reshape(sub)
    return ALL


def read_table(ALL, T, nkw):
    """the shared-fit read of a real-sky table"""
    lse = R.C11B['lse_cells']
    rd = EX.readout(ALL, T['LNPI'], T['gS'], nkw, lse)
    J = rd.pop('J')
    lza = logsumexp(J, axis=(1, 2, 3, 4)) - float(np.log(nkw))
    ms = HR.msumm(lza, T['gS'])
    rd['D0'], rd['D0at'], rd['E_ms'] = ms['D0'], ms['D0at'], ms['E']
    lzc = logsumexp(J, axis=(0, 2, 3, 4))
    rd['pfc'] = np.exp(lzc - logsumexp(lzc))
    rd['pkw'] = ER.post_shared(J, 'kw')
    rd['pws'] = ER.post_shared(J, 'ws')
    rd['top'] = int(np.argmax(rd['pa']))
    del J
    return rd


def print_read(name, rd, kw, indent='    '):
    ag = rd['agrid']
    out(f"{indent}{name}: E {rd['E']:.5f}; E10 {rd['E10']:.5f}; A "
        f"{rd['A']:.6f}; share on 0 {rd['p0']:.4f}; D0 {rd['D0']:.5f} (on "
        f"{rd['D0at']:g}); largest posterior on {float(ag[rd['top']]):g}; "
        f"roughness {rd['rough']:.5f}")
    out(f"{indent}  amplitude posterior: {fmt(rd['pa'], ag)}")
    out(f"{indent}  curve c(a) relative to 0: " + ', '.join(
        f"{float(a):g}: {c:+.5f}" for a, c in zip(ag, rd['curve'])))
    out(f"{indent}  second differences over 0.1-0.5: "
        + ', '.join(f"{x:+.5f}" for x in rd['d2']))
    out(f"{indent}  companion fraction: {fmt(rd['pfc'], FCN)}")
    out(f"{indent}  wobble factor: {fmt(rd['pkw'], kw)}; largest on "
        f"{kw[int(np.argmax(rd['pkw']))]:g}")
    out(f"{indent}  WS: {fmt(rd['pws'], G2.WS_J)}")


def bc_check(name, T, ALL, rd, H0q):
    """BC and DE: the batched combiner on the real sky against the read"""
    Tb = SY.table_of({q: H0q[q] for q in CLEAN}, T)
    s = SY.summ(SY.combine(Tb, T['LNPI']), T['gS'])
    del Tb
    d = max(abs(float(s['E'][0]) - rd['E']), abs(float(s['A'][0]) - rd['A']),
            abs(float(s['p0'][0]) - rd['p0']))
    check(f"BC-{name}", d <= TOL,
          f"{name}: the real sky through the batched combiner of the skies "
          f"against the read by ER.joint (E, A, share on 0): largest "
          f"|difference| {d:.2e} (bar {TOL:g})")
    de = abs(rd['E_ms'] - rd['E'])
    check(f"DE-{name}", de <= TOL,
          f"{name}: E of the D0 path (HR.msumm) against the read's E: "
          f"|difference| {de:.2e} (bar {TOL:g})")


def st_check(name, T):
    """ST: stored uncorrected counts through this path = the stored table"""
    HD = {q: T['D2'][q].reshape(1, -1).astype(float) for q in CLEAN}
    sD = SY.summ(SY.combine(SY.table_of(HD, T), T['LNPI']), T['gS'])
    sS = SY.summ(SY.combine(T['ALLs'][None], T['LNPI']), T['gS'])
    dE = abs(float(sD['E'][0] - sS['E'][0]))
    dA = abs(float(sD['A'][0] - sS['A'][0]))
    check(f"ST-{name}", dE <= TOL and dA <= TOL,
          f"{name}: stored uncorrected counts D2 x the log-probabilities of "
          f"this path -> E {sD['E'][0]:.9f}, A {sD['A'][0]:.9f}; stored table"
          f" -> E {sS['E'][0]:.9f}, A {sS['A'][0]:.9f}; |dE| {dE:.2e}, |dA| "
          f"{dA:.2e} (bar {TOL:g})")


def parse_extra_comb(label):
    """the COMBINED line of data/stage4qh_extra.txt after '  <label>:'"""
    p = os.path.join(ROOT, EXTRA)
    if not os.path.exists(p):
        return None
    txt = io.open(p, encoding='utf-8').read().split('\n')
    for i, l in enumerate(txt):
        if l.startswith(f"  {label}:") and i + 1 < len(txt):
            m = re.match(r'^    COMBINED: E (\S+); E10 (\S+); A (\S+); share '
                         r'on 0 (\S+); roughness (\S+)$', txt[i + 1])
            if m:
                return dict(E=m.group(1), E10=m.group(2), A=m.group(3),
                            p0=m.group(4), rough=m.group(5))
    return None


def parse_synth():
    """{(law, drawn, truth, own|cross): dict(p0, A, E[, r3])} of
    data/stage4qh_synth.txt"""
    p = os.path.join(ROOT, SYNTH)
    if not os.path.exists(p):
        return {}
    got = {}
    for l in io.open(p, encoding='utf-8').read().split('\n'):
        m = re.match(r'^  (simple|BE)\s+drawn from (\S+) at amplitude (\S+), '
                     r'(own|cross)\s+read \(\S+\): p0 (\S+); A (\S+); E (\S+?)'
                     r'(?:; largest on 0.3 or 0.4 in (\S+) of skies)?$', l)
        if m:
            got[(m.group(1), m.group(2), float(m.group(3)), m.group(4))] = dict(
                p0=m.group(5), A=m.group(6), E=m.group(7), r3=m.group(8))
    return got


def sky_stats(r, ag, truth):
    top = ag[np.argmax(r['pa'], axis=1)]
    r3 = float(np.mean(np.isclose(top, 0.3) | np.isclose(top, 0.4)))
    return dict(z0=float(np.median(r['p0'])), A=float(np.median(r['A'])),
                E=float(np.median(r['E'])), r3=r3,
                pct=', '.join(f"{p}th {float(np.percentile(r['p0'], p)):.4f}"
                              for p in PCT))


# ------------------------------------------------------------ main
def main():
    standin = os.environ.get('S4QI_STANDIN', '')
    test = bool(standin)
    outp = (os.environ.get('S4QI_READ_OUT', '') or
            ('' if test else 'data/stage4qi_read.txt')).replace('\\', '/')
    if not outp:
        sys.exit("stage 4QI read: the test mode needs S4QI_READ_OUT (a file "
                 "outside the repository)")
    outabs = outp if os.path.isabs(outp) else os.path.join(ROOT, outp)
    inrepo = os.path.abspath(outabs).lower().startswith(ROOT.lower())
    if test and inrepo:
        sys.exit("stage 4QI read: the test mode writes outside the repository "
                 "only")
    if os.path.exists(outabs):
        sys.exit("stage 4QI read: the output exists and is not overwritten; "
                 "name a new output with env S4QI_READ_OUT")
    seed0 = SEED_DEF
    if os.environ.get('S4QI_SEED0'):
        if not test:
            sys.exit("stage 4QI read: S4QI_SEED0 is for the test mode only")
        seed0 = int(os.environ['S4QI_SEED0'])
    if test:
        tags = parse_standin(standin)
        wt = float(os.environ.get('S4QI_STANDIN_W', 'nan'))
        hv = os.environ.get('S4QI_HALVES', '')
        if hv:
            ha, hb = hv.split('|')
            halfA = tuple(int(x) for x in ha.split(',') if x)
            halfB = tuple(int(x) for x in hb.split(',') if x)
        else:
            halfA, halfB = HALF_A, HALF_B
        pops = tuple(sorted(set(p for _, p in tags) | set(halfA) | set(halfB)))
    else:
        tags = {(law, p): tag_of(law, p) for law in FAMS for p in POPS}
        wt = W_I
        halfA, halfB, pops = HALF_A, HALF_B, POPS
    allp = tuple(sorted(set(halfA) | set(halfB)))
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')

    out("STAGE 4QI, the read (plan calcs/stage4qi_spec.md: lines I1, I2, I3 "
        "and what is printed without a line; applied mechanically). Script "
        f"calcs/stage4qi_read.py. Run {stamp}. Stored tables only; EDR3 only; "
        "no DR4 table; no GPU; moves no credence.")
    if test:
        out("TEST MODE (S4QI_STANDIN): stand-in tables, a TEST OF THE PATH, "
            "not a result; the lines below are computed on the stand-ins and "
            "count for nothing. Stand-ins: " + '; '.join(
                f"{law} {p} = {t}" for (law, p), t in sorted(tags.items()))
            + f"; weight {wt:g}; halves A {list(halfA)}, B {list(halfB)}; "
            f"SEED0 {seed0}.")
    out(f"Runs: weight {wt:g}; model populations {list(pops)}; families "
        f"simple and BE; halves A = {list(halfA)}, B = {list(halfB)}.")
    out("Tables: corrected data histograms (T3_ROT=1; R.pairs, R.boot_hists "
        "identity) x stored log-probabilities (9I then 9J; NaN bins set to "
        "0); Q1-Q3. Read: ER.joint (Q1-Q3 jointly, FPM and SQ per stratum, FC "
        "FF KW WS shared, measured companion prior LNPI, flat over every "
        "node). E = -(lzA(0.5) - lzA(0)); A = marginal amplitude; share on 0 "
        "= posterior on amplitude 0; D0 = largest ln p(a) - ln p(0) over a > "
        "0; curve c(a) = lzA(a) - lzA(0); roughness = rms of the five second "
        "differences of c over 0-0.6.")
    out("Combination of n populations: per stratum, row and cell, m + ln(sum "
        "over k of (1/n) e^(lp_k - m)), m the largest (the probabilities "
        "averaged before the logarithm); a bin skipped in any population is "
        "skipped in the combination.")
    out(f"Skies: {NSKY} per family, direction and truth; seed {seed0} + "
        "1000*d + 100*f + t (d 0 drawn from half A, read with B and A; d 1 "
        "drawn from half B, read with A and B; d 2 drawn from population 31, "
        "read with 101 and 31; f 0 simple / 1 BE; t 0 amplitude 0 / 1 "
        "amplitude 0.3); each truth at the node that fits the real sky best "
        "among the nodes of its amplitude, the real sky read with the tables "
        "drawn from. z0 = median share on zero of the Newtonian skies; r3 = "
        "share of the skies carrying 0.3 whose largest posterior is on 0.3 "
        "or 0.4.")
    out('')

    # ------------------------------------------------ gates
    runs, absent, held = {}, [], []
    for law in FAMS:
        for p in pops:
            if (law, p) not in tags:
                absent.append(f"{law} {p} (no stand-in)")
                continue
            tag = tags[(law, p)]
            f = G2.files31(tag, law, 'data', seed=p)
            c = dict(law=law, pop=p, tag=tag, f=f, w=wt,
                     id=f"{'s' if law == 'simple' else 'b'}{p}",
                     lab=f"{law} {p} (tag {tag})")
            if not all(os.path.exists(x) for x in f.values()):
                absent.append(c['lab'])
                continue
            if gate(c, test):
                runs[(law, p)] = c
            else:
                held.append(c['lab'])
    out("runs read: " + (', '.join(runs[k]['lab'] for k in runs) or 'none')
        + "; pending (files absent): " + (', '.join(absent) or 'none')
        + "; held by a failed check: " + (', '.join(held) or 'none'))
    complete = (not test) and len(runs) == 12
    out(f"all twelve runs read: {'yes' if complete else 'no'}"
        + (" (TEST MODE: lines on the stand-ins, a test of the path)"
           if test else ("" if complete else
                         " -> the lines I1, I2, I3 are pending")))
    out('')

    # ------------------------------------------------ the data
    pp = R.pairs({'source': 'edr3'})
    assert R.rot_on() and bool(pp['L']['rot']), 'T3_ROT not in effect'
    assert pp['same'], 'per-pair cells do not rebuild the loader histogram'
    _, H0q = R.boot_hists(pp, 1, [0, 1, 2, 3], identity=True)
    Hfull = {q: np.asarray(H0q[q][0], float) for q in range(4)}
    nsb = pp['shape'][0]
    cq = {q: pp['dq'][q].reshape(nsb, -1).sum(axis=1).astype(np.int64)
          for q in CLEAN}
    out(f"pairs {pp['n']} (corrected velocities, T3_ROT=1); real pairs per "
        "clean stratum and separation bin (0.2-2, 2-6, 6-20, 20-50 kAU): "
        + '; '.join(f"Q{q + 1} {cq[q].tolist()}" for q in CLEAN))
    out('')

    # ------------------------------------------------ ID-4QH (item 2)
    out("ITEM 2, IDENTITY: this n-population code against the two-population "
        "code of calcs/stage4qh_extra.py (EX.avg_getter + EX.build) on the "
        "tables of today at w 0.10 (population 31 with 101)")
    for law, t31, t101, lab in ID4QH:
        f1 = G2.files31(t31, law, 'data', seed=31)
        f2 = G2.files31(t101, law, 'data', seed=101)
        if not all(os.path.exists(x) for x in list(f1.values())
                   + list(f2.values())):
            out(f"  ID-4QH-{law}: pending (files of {t31} or {t101} absent)")
            continue
        c1 = dict(law=law, pop=31, f=f1)
        c2 = dict(law=law, pop=101, f=f2)
        S1, S2 = load_single(c1), load_single(c2)
        C, st = avg_n([S1, S2])
        nkw = S1['shp'][5]
        mine = real_table(C, Hfull)
        stat = dict(one=0, both=0, entries=0)
        res, _ = EX.build(EX.avg_getter(EX.lp_getter(f1), EX.lp_getter(f2),
                                        stat), S1['shp'], {'on': Hfull}, {})
        theirs = res['on']['ALL']
        del res
        same = np.array_equal(mine[:, list(CLEAN)], theirs[:, list(CLEAN)])
        dt = float(np.max(np.abs(mine[:, list(CLEAN)] - theirs[:, list(CLEAN)])))
        kw = list(G2.KW_DEFAULT) if nkw == 3 else list(KW_I)
        r1 = read_table(mine, C, nkw)
        r2 = EX.readout(theirs, S1['LNPI'], S1['gS'], nkw,
                        R.C11B['lse_cells'])
        d = max(abs(r1['E'] - r2['E']), abs(r1['A'] - r2['A']),
                float(np.max(np.abs(r1['pa'] - r2['pa']))),
                float(np.max(np.abs(r1['curve'] - r2['curve']))),
                abs(r1['rough'] - r2['rough']))
        check(f"ID-4QH-{law}", same and d <= 1e-12,
              f"{t31} with {t101}: clean-strata tables of this code and of "
              f"EX.avg_getter + EX.build {'equal bit for bit' if same else 'DIFFER'}"
              f" (largest |difference| {dt:.2e}); reads (E, A, amplitude "
              f"posterior, curve, roughness) largest |difference| {d:.2e} (bar "
              f"1e-12; {'exact' if d == 0 else 'not bit-exact'}); skipped "
              f"(row, stratum, bin) entries in some but not all {st['some']}, "
              f"in all {st['all']} (of {st['entries']}); EX counts one "
              f"{stat['one']}, both {stat['both']}")
        pe = parse_extra_comb(lab)
        mn = dict(E=f"{r1['E']:.5f}", E10=f"{r1['E10']:.5f}",
                  A=f"{r1['A']:.6f}", p0=f"{r1['p0']:.4f}",
                  rough=f"{r1['rough']:.5f}")
        if pe is None:
            out(f"  ID-4QH-print-{law}: pending ({EXTRA} has no line '{lab}')")
        else:
            bad = [k for k in mn if mn[k] != pe[k]]
            check(f"ID-4QH-print-{law}", not bad,
                  f"{t31} with {t101} here: " + ', '.join(
                      f"{k} {mn[k]} ({pe[k]})" for k in mn)
                  + f" (in brackets: {EXTRA}, '{lab}')")
        del S1, S2, C, mine, theirs, r1, r2
        gc.collect()
    out('')

    # ------------------------------------------------ per family
    SKY, REAL, ROUGH = {}, {}, {}
    synth_ref = parse_synth() if test else {}
    hread = HS.parse_hread(HREAD) or {}
    com2, _ = G2.parse_read(READ2)
    for ifam, law in enumerate(FAMS):
        out(f"==================== [{law}]")
        have = [p for p in pops if (law, p) in runs]
        S = {}
        # item 1: every single run
        out(f"ITEM 1 [{law}]: every single population read on the shared fit")
        for p in pops:
            if p not in have:
                out(f"  population {p}: pending")
                continue
            c = runs[(law, p)]
            t1 = time.time()
            T = load_single(c)
            st_check(c['id'], T)
            ALL = real_table(T, Hfull)
            T['real'] = ALL
            rd = read_table(ALL, T, len(c['kw']))
            bc_check(c['id'], T, ALL, rd, H0q)
            if c['tag'] in REFS:
                src, key = REFS[c['tag']]
                mine = dict(E=f"{rd['E']:.5f}", A=f"{rd['A']:.6f}",
                            p0=f"{rd['p0']:.4f}")
                if src == HREAD:
                    th = hread.get(key)
                else:
                    cc = com2.get(key) or {}
                    th = dict(E=cc.get('E'), A=cc.get('A'),
                              p0=HR.p0_of(cc.get('pa')))
                if th:
                    bad = [k for k in mine if mine[k] != th.get(k)]
                    check(f"REF-{c['id']}", not bad,
                          f"{c['lab']} read here: " + ', '.join(
                              f"{k} {mine[k]} ({th.get(k)})" for k in mine)
                          + f" (in brackets: {src}, {key})")
            T.pop('ALLs')
            T.pop('D2')
            T['rd'], T['kw'] = rd, c['kw']
            S[p] = T
            print_read(f"population {p} ({c['tag']}, {time.time() - t1:.0f} s)",
                       rd, c['kw'])
            REAL[(law, (p,))] = rd
            gc.collect()
        kw = S[have[0]]['kw'] if have else KW_I
        # identity: population 31 with itself
        if 31 in S:
            C, _ = avg_n([S[31], S[31]])
            same = all(np.array_equal(C['mats'][q], S[31]['mats'][q]) and
                       np.array_equal(C['skip'][q], S[31]['skip'][q])
                       for q in CLEAN)
            rs = read_table(real_table(C, Hfull), C, len(kw))
            v = S[31]['rd']
            d = max(abs(rs['E'] - v['E']), abs(rs['E10'] - v['E10']),
                    abs(rs['A'] - v['A']), abs(rs['D0'] - v['D0']),
                    float(np.max(np.abs(rs['pa'] - v['pa']))),
                    float(np.max(np.abs(rs['curve'] - v['curve']))),
                    float(np.max(np.abs(rs['prof'] - v['prof']))))
            check(f"ID-self-{law}", same and d <= 1e-12,
                  f"population 31 combined with itself: log-probabilities "
                  f"{'equal its own bit for bit' if same else 'DIFFER'}; read "
                  f"(E, E10, A, D0, amplitude posterior, curve, profile) "
                  f"largest |difference| {d:.2e} (bar 1e-12; "
                  f"{'exact' if d == 0 else 'not bit-exact'})")
            del C, rs
        out('')

        # combinations
        combos = [('pair {31, 101}', (31, 101)), ('half A', tuple(halfA)),
                  ('half B', tuple(halfB)), ('all', allp)]
        out(f"COMBINATIONS [{law}] (probabilities averaged before the "
            f"logarithm)")
        CT = {}
        done = set()
        for nm, mem in combos:
            mem = tuple(sorted(mem))
            if len(mem) < 2 or mem in done:
                if len(mem) < 2 and all(p in S for p in mem):
                    CT[nm] = S[mem[0]]
                    out(f"  {nm} {list(mem)}: a single population (read in "
                        f"item 1)")
                elif mem in done:
                    out(f"  {nm} {list(mem)}: the same set as above")
                    CT[nm] = next(CT[k] for k, m in combos
                                  if tuple(sorted(m)) == mem and k in CT)
                else:
                    out(f"  {nm} {list(mem)}: pending")
                continue
            miss = [p for p in mem if p not in S]
            if miss:
                out(f"  {nm} {list(mem)}: pending ({miss} not read)")
                continue
            t1 = time.time()
            C, st = avg_n([S[p] for p in mem])
            ALL = real_table(C, Hfull)
            C['real'] = ALL
            rd = read_table(ALL, C, len(kw))
            bc_check(f"{law}-{'+'.join(str(p) for p in mem)}", C, ALL, rd, H0q)
            C['rd'] = rd
            CT[nm] = C
            done.add(mem)
            REAL[(law, mem)] = rd
            out(f"  {nm} {list(mem)}: (row, stratum, bin) entries "
                f"{st['entries']}: skipped in some but not all populations "
                f"{st['some']}, in all {st['all']} (all skipped in the "
                f"combination) ({time.time() - t1:.0f} s)")
            print_read(f"{nm} combined", rd, kw)
            gc.collect()
        # free the singles that no sky needs
        keepT = {id(CT.get('half A')), id(CT.get('half B'))}
        for p in list(S):
            if p not in (31, 101) and id(S[p]) not in keepT:
                del S[p]
        for k in ('pair {31, 101}', 'all'):
            if k in CT and id(CT[k]) not in keepT and \
                    not any(CT[k] is S.get(p) for p in S):
                CT[k]['mats'] = None
        gc.collect()
        out('')

        # ------------------------------------------------ I1 skies
        out(f"SYNTHETIC SKIES [{law}] (I1)")
        dirs = [(0, 'A->B', CT.get('half A'), CT.get('half B')),
                (1, 'B->A', CT.get('half B'), CT.get('half A')),
                (2, '31->101', S.get(31), S.get(101))]
        for d, dn, Tg, Tr in dirs:
            if Tg is None or Tr is None or Tg.get('mats') is None or \
                    Tr.get('mats') is None:
                out(f"  {dn}: pending")
                continue
            for it, ta in enumerate(TRUTHS):
                seed = seed0 + 1000*d + 100*ifam + it
                ai = int(np.argmin(np.abs(Tg['gS'] - ta)))
                assert abs(Tg['gS'][ai] - ta) < 1e-12
                bn = HS.best_node_at(Tg['real'], Tg['LNPI'], ai)
                t1 = time.time()
                Hq, lost, dp, okc = HS.draw_at(Tg, bn, cq, seed, nsb,
                                               pp['shape'])
                check(f"iii-{law}-{dn}-a{ta:g}", dp <= TOL,
                      f"drawn cells ({law}, {dn}, amplitude {ta:g}): largest "
                      f"|sum of probabilities per stratum and separation bin "
                      f"- 1| {dp:.2e} (bar {TOL:g})")
                check(f"iv-{law}-{dn}-a{ta:g}", okc and lost == 0,
                      f"{NSKY} skies ({law}, {dn}, amplitude {ta:g}, seed "
                      f"{seed}): pairs per stratum and separation bin equal "
                      f"the real ones in every sky: {'yes' if okc else 'NO'}; "
                      f"pairs lost to skipped bins per sky {lost}")
                out(f"  {dn} amplitude {ta:g} (seed {seed}): drawn at "
                    f"{HS.node_txt(bn, Tg['gS'])}")
                for rdn, Tx in (('cross', Tr), ('own', Tg)):
                    r = SY.read_counts(Hq, Tx)
                    s = sky_stats(r, Tx['gS'], ta)
                    SKY[(law, dn, ta, rdn)] = s
                    line = (f"    {rdn:<5} read: z0 {s['z0']:.4f}; median A "
                            f"{s['A']:.4f}; median E {s['E']:+.3f}")
                    if ta == 0.3:
                        line += f"; r3 {s['r3']:.4f}"
                    out(line)
                    out(f"          share on zero, percentiles: {s['pct']}")
                del Hq
                out(f"    ({time.time() - t1:.0f} s)")
        # SYN: the stage 4QH skies (test with SEED0 20264116, halves 31 | 101)
        if test and synth_ref and seed0 == 20264116 and \
                tuple(halfA) == (31,) and tuple(halfB) == (101,):
            nm31 = {'simple': 'R6', 'BE': 'R7'}[law]
            nm101 = {'simple': 'p101s', 'BE': 'p101b'}[law]
            bad, n = [], 0
            for dn, src in (('A->B', nm31), ('B->A', nm101)):
                for ta in TRUTHS:
                    for rdn in ('own', 'cross'):
                        th = synth_ref.get((law, src, ta, rdn))
                        s = SKY.get((law, dn, ta, rdn))
                        if th is None or s is None:
                            bad.append(f"{dn} {ta:g} {rdn} missing")
                            continue
                        n += 1
                        mine = dict(p0=f"{s['z0']:.4f}", A=f"{s['A']:.4f}",
                                    E=f"{s['E']:+.3f}")
                        if ta == 0.3:
                            mine['r3'] = f"{s['r3']:.4f}"
                        for k in mine:
                            if mine[k] != th[k]:
                                bad.append(f"{dn} {ta:g} {rdn} {k} {mine[k]} "
                                           f"({th[k]})")
            check(f"SYN-{law}", not bad,
                  f"the skies of halves {{31}} | {{101}} with SEED0 20264116 "
                  f"against the medians printed in {SYNTH} (median share on "
                  f"zero, A, E, share on 0.3/0.4; {n} reads): "
                  + ('every printed digit the same' if not bad else
                     '; '.join(bad)))
        for k in ('half A', 'half B'):
            if k in CT and CT[k] is not None:
                ROUGH[(law, k)] = CT[k]['rd']['rough']
        del S, CT
        gc.collect()
        out('')

    # ------------------------------------------------ lines
    out("LINES (calcs/stage4qi_spec.md, applied word for word)"
        + (" -- TEST MODE: on stand-ins, a test of the path; they count for "
           "nothing" if test else ""))
    lines_on = complete or test
    i1 = 'pending'
    if not lines_on:
        out("  I1, I2, I3: pending (not all twelve runs read)")
    else:
        need = [(law, 'A->B', ta, rd) for law in FAMS for ta in TRUTHS
                for rd in ('own', 'cross')]
        if any(k not in SKY for k in need):
            out("  I1: pending (skies of a family missing)")
        else:
            z0 = {law: SKY[(law, 'A->B', 0.0, 'cross')]['z0'] for law in FAMS}
            r3 = {law: SKY[(law, 'A->B', 0.3, 'cross')]['r3'] for law in FAMS}
            ctl = {law: SKY[(law, 'A->B', 0.0, 'own')]['z0'] for law in FAMS}
            void = [law for law in FAMS if ctl[law] < 0.90]
            if void:
                i1 = 'VOID'
            elif all(z0[l] >= 0.50 and r3[l] >= 0.75 for l in FAMS):
                i1 = 'RESOLVING'
            elif any(z0[l] < 0.25 or r3[l] < 0.50 for l in FAMS):
                i1 = 'NOT RESOLVING'
            else:
                i1 = 'BETWEEN'
            out(f"  I1 control (skies drawn from A read with A, z0 at least "
                f"0.90, else VOID): " + ', '.join(
                    f"{l} {ctl[l]:.4f}" for l in FAMS)
                + (f" -> VOID ({', '.join(void)})" if void else " -> not VOID"))
            out(f"  I1 drawn from A, read with B: " + '; '.join(
                f"{l} z0 {z0[l]:.4f}, r3 {r3[l]:.4f}" for l in FAMS))
            out(f"  I1 (RESOLVING if z0 >= 0.50 and r3 >= 0.75 in both "
                f"families; NOT RESOLVING if z0 < 0.25 or r3 < 0.50 in at "
                f"least one; BETWEEN otherwise): {i1}")
            rv = [(l, SKY.get((l, 'B->A', 0.0, 'cross')),
                   SKY.get((l, 'B->A', 0.3, 'cross')),
                   SKY.get((l, 'B->A', 0.0, 'own'))) for l in FAMS]
            out("  printed without a line, the reverse direction (drawn from "
                "B, read with A; control read with B): " + '; '.join(
                    f"{l} z0 {a['z0']:.4f}, r3 {b['r3']:.4f}, control z0 "
                    f"{c['z0']:.4f}" if a and b and c else f"{l} pending"
                    for l, a, b, c in rv))
            sg = [(l, SKY.get((l, '31->101', 0.0, 'cross')),
                   SKY.get((l, '31->101', 0.3, 'cross')),
                   SKY.get((l, '31->101', 0.0, 'own'))) for l in FAMS]
            out("  for comparison, single populations (drawn from 31, read "
                "with 101; control read with 31): " + '; '.join(
                    f"{l} z0 {a['z0']:.4f}, r3 {b['r3']:.4f}, control z0 "
                    f"{c['z0']:.4f}" if a and b and c else f"{l} pending"
                    for l, a, b, c in sg))
            out("  plan statement 'z0 above its single-population value in "
                "both families', the numbers: " + '; '.join(
                    f"{l} halves {z0[l]:.4f} vs single {a['z0']:.4f}"
                    if a else f"{l} pending" for l, a, _, _ in sg))
        out('')

        # I2
        mode = 'statement' if i1 == 'RESOLVING' else 'description'
        six = {law: REAL.get((law, allp)) for law in FAMS}
        if any(v is None for v in six.values()):
            out("  I2: pending (the combination of all populations missing)")
        else:
            out(f"  I2, the real sky with all populations combined "
                f"({list(allp)}), per family, and each half (read as "
                f"{mode}: I1 is {i1}):")
            for law in FAMS:
                for nm, mem in (('all', allp), ('half A', tuple(sorted(halfA))),
                                ('half B', tuple(sorted(halfB)))):
                    v = REAL.get((law, mem))
                    if v is None:
                        out(f"    [{law}] {nm}: pending")
                        continue
                    out(f"    [{law}] {nm} {list(mem)}: share on 0 "
                        f"{v['p0']:.4f}; E {v['E']:.5f}; D0 {v['D0']:.5f} (on "
                        f"{v['D0at']:g}); A {v['A']:.6f}; largest posterior on "
                        f"{float(v['agrid'][v['top']]):g}; roughness "
                        f"{v['rough']:.5f}")
                    out(f"      amplitude posterior: {fmt(v['pa'], v['agrid'])}")
                    out(f"      curve: " + ', '.join(
                        f"{float(a):g}: {c:+.5f}"
                        for a, c in zip(v['agrid'], v['curve'])))
            p0s = [six[l]['p0'] for l in FAMS]
            es = [six[l]['E'] for l in FAMS]
            d0s = [six[l]['D0'] for l in FAMS]
            out(f"  I2 words of stage 4QH line W2 on the read of all "
                f"populations ({mode}):")
            out(f"    share on zero (0.90 / 0.50 in both families): "
                f"{HR.zword(p0s)} (simple {p0s[0]:.4f}, BE {p0s[1]:.4f}) "
                f"[{mode}]")
            out(f"    exclusion of 0.5 (E at least 5 / at least 0 in both): "
                f"{HR.xword(es)} (simple {es[0]:.5f}, BE {es[1]:.5f}) [{mode}]")
            out(f"    the other side (D0 at least 10 in both / below 3 in at "
                f"least one): {HR.dword(d0s)} (simple {d0s[0]:.5f}, BE "
                f"{d0s[1]:.5f}) [{mode}]")
        out('')

        # I3
        ha, hb = tuple(sorted(halfA)), tuple(sorted(halfB))
        hh = {law: (REAL.get((law, ha)), REAL.get((law, hb))) for law in FAMS}
        if any(a is None or b is None for a, b in hh.values()):
            out("  I3: pending (a half missing)")
        else:
            agree = True
            for law in FAMS:
                a, b = hh[law]
                dt = abs(a['top'] - b['top'])
                dp = abs(a['p0'] - b['p0'])
                ok = dt <= 1 and dp < 0.30
                agree &= ok
                out(f"    [{law}] largest posterior: half A on "
                    f"{float(a['agrid'][a['top']]):g}, half B on "
                    f"{float(b['agrid'][b['top']]):g} ({dt} node(s) apart); "
                    f"share on zero {a['p0']:.4f} and {b['p0']:.4f} "
                    f"(difference {dp:.4f}) -> {'agree' if ok else 'differ'}")
            out(f"  I3 (AGREE if the same or neighbouring nodes and shares on "
                f"zero differing by less than 0.30, in both families): "
                f"{'AGREE' if agree else 'DISAGREE'}")
        out('')
        out("  The plan's statements before the runs: I1 RESOLVING 0.25, "
            "BETWEEN 0.40, NOT RESOLVING 0.35; z0 above its single-population "
            "value in both families 0.85; I2 share on zero with six "
            "populations at least 0.50 in both 0.50, E at least 5 in both "
            "0.60, D0 at least 10 in both 0.03; I3 AGREE 0.50.")
    out('')

    # ------------------------------------------------ roughness vs n
    out("PRINTED WITHOUT A LINE: the roughness against the number of "
        "populations combined (1: each single; 2: {31, 101}; 3: the halves; "
        "6: all)")
    for law in FAMS:
        parts = []
        for p in pops:
            v = REAL.get((law, (p,)))
            parts.append(f"{p}: {v['rough']:.5f}" if v else f"{p}: pending")
        out(f"  [{law}] n 1: " + ', '.join(parts))
        for nm, mem in (('n 2 {31, 101}', (31, 101)),
                        (f'n {len(halfA)} half A', tuple(sorted(halfA))),
                        (f'n {len(halfB)} half B', tuple(sorted(halfB))),
                        (f'n {len(allp)} all', allp)):
            v = REAL.get((law, tuple(sorted(mem))))
            out(f"  [{law}] {nm} {list(mem)}: "
                + (f"{v['rough']:.5f}" if v else 'pending'))
    out('')

    nbad = [n for n, ok in CHECKS if not ok]
    out(f"run time {(time.time() - T0) / 60:.1f} min (CPU)")
    out("Moves no credence; changes no wording by itself.")
    out(f"checks: {len(CHECKS) - len(nbad)} of {len(CHECKS)} PASS"
        + (f"; FAILED: {', '.join(nbad)}" if nbad else ''))
    with io.open(outabs, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(lines) + '\n')
    print(f"saved: {show(outp) if inrepo else 'the output named by S4QI_READ_OUT'}")
    sys.exit(1 if nbad else 0)


if __name__ == '__main__':
    main()
