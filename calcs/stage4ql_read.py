# -*- coding: utf-8 -*-
"""
Stage 4QL, the read (plan calcs/stage4ql_spec.md; DRAFT DESIGN: the lines
below are the draft of the main session, to be fixed word for word in a dated
addition to that plan BEFORE the default mode is run). Stored EDR3 tables
only; no fit; no GPU; no DR4 file; moves no credence.

THE RUNS (corrected read time, calcs/stage4qk_run.py), weight 0.15, wobble
nodes 0.25, 0.35, 0.5, 0.7:
  populations 31, 101 (stage 4QK; checks in data/stage4qk.log):
    simple c20j0skp15, c20j0sk101p15; BE c20j0bkp15, c20j0bk101p15
  populations 202, 303, 404, 505 (stage 4QL; checks in data/stage4ql.log):
    simple c20j0sk<pop>p15; BE c20j0bk<pop>p15
A run is read only if its checks W0, I0 and D0 each have a PASS line in its
queue log (rule ck_result of calcs/stage4qk.sh: the last line containing
" <check> check <tag> "; PASS if it contains ": PASS"); otherwise the reader
stops, naming the run, and writes nothing. Stored (eta, wr) must be
(1.05, 0.15) and the wobble axis must have 4 nodes (checks wr, kw).

HALVES A = {31, 202, 404}, B = {101, 303, 505}; populations combined by
averaging the model probability per cell (calcs/stage4qi_read.py avg_n,
imported, not copied). The curve c(a) = lzA(a) - lzA(0): the marginal
log-evidence of amplitude node a against node 0, nuisances marginalized as in
the shared fit (SY.combine; the same as EX.readout's curve, check BC-sky).

STATISTIC T = c(0.9) (primary), c(0.8) (second), c(0.5) (description), per
sky and per law.

SYNTHETIC SKIES per law and direction (d 0: drawn from A, read with B; d 1:
drawn from B, read with A): truths at amplitude 0, 0.3, 0.5, 0.8, 0.9; each
drawn at the node that fits the real sky best among the nodes of that
amplitude in the DRAWING half's tables (HS.best_node_at; printed); NSKY skies
per case; seed SEED0 + 1000*d + 100*f + t (f 0 simple / 1 BE; t the index of
the truth in TRUTHS). The same skies read with the tables drawn from (own),
printed beside as description.

LINE L1 (per law and direction, cross reads, truths 0 and 0.9, T = c(0.9)):
  t* = midpoint of the two medians; o = share of truth-0 skies with T >= t*
  + share of truth-0.9 skies with T < t*. WRONG WAY if the median under 0.9
  is not above the median under 0 in any law or direction; else RESOLVING if
  o <= O_RESOLVE in both laws and both directions; NOT RESOLVING if
  o >= O_NOT in any; BETWEEN otherwise. (Printed also for c(0.8) with truth
  0.8 and c(0.5) with truth 0.5, as description.)
LINE L2 (per law; the real sky; a statement only if L1 is RESOLVING, else
  description): the real sky read with B against the skies drawn from A read
  with B, and read with A against the skies drawn from B read with A.
  p_N = share of truth-0 skies with T >= T_real; p_L = share of truth-0.9
  skies with T <= T_real. LIKE NEWTON if p_N >= P_HI and p_L <= P_LO in both
  directions; LIKE THE LAW if p_L >= P_HI and p_N <= P_LO in both; LIKE
  NEITHER if both <= P_LO in both directions; UNDECIDED otherwise. The same
  with c(0.8) / truth 0.8 (second reading) and c(0.5) / truth 0.5
  (description).
Printed as description: per truth, the share of skies whose largest posterior
sits on each node and the median share on zero (the real sky's beside); the
real sky read with all six populations combined.

MODES
  py -X utf8 calcs/stage4ql_read.py
      the six corrected populations; writes data/stage4ql_read.txt (never
      overwritten). NOT TO BE RUN before the dated addition fixes the lines.
  py -X utf8 calcs/stage4ql_read.py standin <output path>
      TEST: the OLD six populations of stage 4QI (read-time defect) in the
      place of the corrected ones; the queue-log checks are not applied; the
      output must lie outside the repository. Identities: the six-population
      and half reads against data/stage4qi_read.txt (printed lines), and the
      4QI skies (200 per case, SEED0 20264161, truths 0 and 0.3) against the
      medians printed there (check SYN-4QI).
  py -X utf8 calcs/stage4ql_read.py synthonly <output path>
      the corrected tables of populations 31 and 101 ONLY (31 as half A, 101
      as half B): synthetic skies, L1 and the sizes; NO read of the real sky
      is computed or printed (the real sky's table is used only to choose the
      drawing node, and only the node is printed).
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
T0 = time.time()

# ------------------------------------------------------------ constants
PLAN = 'calcs/stage4ql_spec.md (draft design; the dated addition fixes it)'
NSKY = 500                       # skies per law, direction and truth
SEED0 = 20261217                 # numpy default_rng
TRUTHS = (0.0, 0.3, 0.5, 0.8, 0.9)
STATS = ((0.9, 'primary'), (0.8, 'second'), (0.5, 'description'))
O_RESOLVE = 0.10                 # L1: RESOLVING if o <= this everywhere
O_NOT = 0.50                     # L1: NOT RESOLVING if o >= this anywhere
P_HI = 0.05                      # L2: the side that is like the sky
P_LO = 0.01                      # L2: the side that is not
PCTS = (5, 50, 95)
TOL = 1e-9
POPS6 = (31, 101, 202, 303, 404, 505)
HALF_A6 = (31, 202, 404)
HALF_B6 = (101, 303, 505)
QLOG_K = os.path.join(ROOT, 'data', 'stage4qk.log')
QLOG_L = os.path.join(ROOT, 'data', 'stage4ql.log')
QIREAD = os.path.join(ROOT, 'data', 'stage4qi_read.txt')
OUT_REAL = os.path.join(ROOT, 'data', 'stage4ql_read.txt')
SEED_4QI = 20264161              # the seeds of the 4QI skies (SYN-4QI)
NSKY_4QI = 200

LINES = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    LINES.append(str(s))


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


# ------------------------------------------------------------ arguments
args = sys.argv[1:]
if not args:
    MODE = 'real'
    OUTP = OUT_REAL
elif len(args) == 2 and args[0] in ('standin', 'synthonly'):
    MODE = args[0]
    OUTP = os.path.abspath(args[1])
    if OUTP.lower() == os.path.abspath(OUT_REAL).lower():
        sys.exit('stage 4QL read: a trial mode never writes data/stage4ql_read.txt')
    if MODE == 'standin' and OUTP.lower().startswith(ROOT.lower() + os.sep):
        sys.exit('stage 4QL read: the stand-in mode writes outside the '
                 'repository only')
else:
    sys.exit('usage: py -X utf8 calcs/stage4ql_read.py  |  ... standin <output '
             'path>  |  ... synthonly <output path>')
if os.path.exists(OUTP):
    sys.exit('stage 4QL read: the output exists and is not overwritten: ' + OUTP)

import numpy as np                       # noqa: E402
import stage4qi_read as QI               # noqa: E402  (T3_ROT=1, chdir to the root)
import dr4_t3_read as R                  # noqa: E402

HS, SY, G2 = QI.HS, QI.SY, QI.G2
FAMS = QI.FAMS
CLEAN = QI.CLEAN

if MODE == 'synthonly':
    POPS, HALF_A, HALF_B = (31, 101), (31,), (101,)
else:
    POPS, HALF_A, HALF_B = POPS6, HALF_A6, HALF_B6


def new_tag(law, p):
    s = 's' if law == 'simple' else 'b'
    return f'c20j0{s}kp15' if p == 31 else f'c20j0{s}k{p}p15'


def tag_of(law, p):
    return QI.tag_of(law, p) if MODE == 'standin' else new_tag(law, p)


def qlog_of(p):
    return QLOG_K if p in (31, 101) else QLOG_L


def ck_result(name, tag, log):
    """the rule ck_result of calcs/stage4qk.sh -> (PASS|FAIL|none, line)"""
    if not os.path.exists(log):
        return 'none', ''
    key = f" {name} check {tag} "
    hit = [l for l in io.open(log, encoding='utf-8', errors='replace')
           .read().split('\n') if key in l]
    if not hit:
        return 'none', ''
    return ('PASS' if ': PASS' in hit[-1] else 'FAIL'), hit[-1]


# ------------------------------------------------------------ tables
def load(law, p):
    tag = tag_of(law, p)
    f = G2.files31(tag, law, 'data', seed=p)
    miss = [x for x in f.values() if not os.path.exists(os.path.join(ROOT, x))]
    if miss:
        sys.exit(f'stage 4QL read: files of {law} {p} (tag {tag}) absent: {miss};'
                 ' nothing written')
    ew = G2.etawr(f)
    ok1 = all(e == QI.ETA and w == QI.W_I for e, w in ew)
    check(f'wr-{law}-{p}', ok1, f'{law} {p} ({tag}): stored (eta, wr) of 9I and '
          f'9J {ew[0]} and {ew[1]}; needed ({QI.ETA:g}, {QI.W_I:g})')
    n9i, n9j = G2.kw_axis_len(f)
    ok2 = n9i == n9j == 4
    check(f'kw-{law}-{p}', ok2, f'{law} {p} ({tag}): KW axis length 9I {n9i}, '
          f'9J {n9j} (needed 4)')
    if not (ok1 and ok2):
        sys.exit(f'stage 4QL read: run {tag} fails wr or kw; nothing written')
    T = QI.load_single(dict(law=law, pop=p, tag=tag, f=f, w=QI.W_I, id='x',
                            lab=tag))
    T.pop('ALLs')
    T.pop('D2')
    assert len(T['gS']) == 13 and np.allclose(T['gS'], np.arange(13)*0.1,
                                              atol=1e-12), T['gS']
    return T


def node_index(gS, a):
    i = int(np.argmin(np.abs(gS - a)))
    assert abs(gS[i] - a) < 1e-12, (a, gS)
    return i


def read_skies(Hq, T):
    """SY.read_counts with the curve kept: dict of arrays (B,) E, A, p0 and
    (B, 13) pa, curve (= lzA - lzA(0) of SY.summ)"""
    B = next(iter(Hq.values())).shape[0]
    i0 = node_index(T['gS'], 0.0)
    parts = []
    for s in range(0, B, SY.CHUNK):
        sub = {q: Hq[q][s:s + SY.CHUNK] for q in CLEAN}
        J = SY.combine(SY.table_of(sub, T), T['LNPI'])
        d = SY.summ(J, T['gS'])
        lzA = QI.logsumexp(J, axis=(2, 3, 4, 5))
        d['curve'] = lzA - lzA[:, i0:i0 + 1]
        d.pop('pws')
        d.pop('hi')
        parts.append(d)
        del J
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def draw_n(T, bn, cq, seed, nsb, shape, nsky):
    """HS.draw_at with the number of skies as an argument (body otherwise
    unchanged; identity check DR against HS.draw_at at its own NSKY)"""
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
        H = R.draw_mocks(rng, lp, c, nsky, shape)
        got = H.reshape(nsky, nsb, -1).sum(axis=2)
        ok = ok and bool(np.all(got == cq[q][None, :]))
        Hq[q] = H
    return Hq, lost, dmax, ok


def print_capture(name, rd, kw):
    got = []
    keep = QI.out

    def cap(s=''):
        got.append(str(s))
        out(s)
    QI.out = cap
    try:
        QI.print_read(name, rd, kw)
    finally:
        QI.out = keep
    return got


def qi_block(law, head, n=7):
    txt = io.open(QIREAD, encoding='utf-8').read().split('\n')
    i0 = next(i for i, l in enumerate(txt) if l == f'==================== [{law}]')
    i = next(i for i in range(i0, len(txt)) if txt[i].startswith(head))
    return txt[i:i + n]


def qi_sky(law, dn, ta):
    """the node text and the cross / own medians printed by stage 4QI"""
    txt = io.open(QIREAD, encoding='utf-8').read().split('\n')
    i0 = next(i for i, l in enumerate(txt) if l == f'SYNTHETIC SKIES [{law}] (I1)')
    i = next(i for i in range(i0, len(txt))
             if txt[i].startswith(f'  {dn} amplitude {ta:g} (seed '))
    node = txt[i].split('drawn at ', 1)[1]
    got = {}
    for l in txt[i + 1:i + 6]:
        m = re.match(r'^    (cross|own)\s+read: z0 (\S+); median A (\S+); median '
                     r'E (\S+?)(?:;|$)', l)
        if m:
            got[m.group(1)] = (m.group(2), m.group(3), m.group(4))
    return node, got


def pc(x):
    x = np.asarray(x, float)
    return ', '.join(f'{p}th {np.percentile(x, p):+.3f}' for p in PCTS)


def nonfinite(x):
    return int(np.sum(~np.isfinite(np.asarray(x, float))))


def l1_of(T0s, T1s):
    m0, m1 = float(np.median(T0s)), float(np.median(T1s))
    ts = 0.5*(m0 + m1)
    o = float(np.mean(T0s >= ts)) + float(np.mean(T1s < ts))
    return dict(m0=m0, m1=m1, ts=ts, o=o, wrong=not (m1 > m0))


def l1_word(res):
    """res: list of l1_of dicts over laws and directions"""
    if any(r['wrong'] for r in res):
        return 'WRONG WAY'
    if all(r['o'] <= O_RESOLVE for r in res):
        return 'RESOLVING'
    if any(r['o'] >= O_NOT for r in res):
        return 'NOT RESOLVING'
    return 'BETWEEN'


def l2_word(pp):
    """pp: list over directions of (p_N, p_L)"""
    if all(pn >= P_HI and pl <= P_LO for pn, pl in pp):
        return 'LIKE NEWTON'
    if all(pl >= P_HI and pn <= P_LO for pn, pl in pp):
        return 'LIKE THE LAW'
    if all(pn <= P_LO and pl <= P_LO for pn, pl in pp):
        return 'LIKE NEITHER'
    return 'UNDECIDED'


# ------------------------------------------------------------ main
def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    out(f'STAGE 4QL, the read (plan {PLAN}). Script calcs/stage4ql_read.py, mode '
        f'{MODE}. Run {stamp}. Stored EDR3 tables only; no fit; no GPU; no DR4 '
        'file; moves no credence.')
    if MODE == 'standin':
        out('STAND-IN: TEST OF THE MACHINERY ONLY. The OLD six populations of '
            'stage 4QI (tables with the read-time defect) are read in the place '
            'of the corrected ones; the queue-log checks are not applied; every '
            'word below is computed on the old model and counts for nothing.')
    if MODE == 'synthonly':
        out('SYNTHETIC ONLY: the corrected tables of populations 31 and 101 '
            '(stage 4QK); 31 as half A, 101 as half B. No read of the real sky '
            'is computed or printed; the real sky\'s table is used only to '
            'choose the drawing nodes.')
    out(f'Populations {list(POPS)}; half A {list(HALF_A)}, half B {list(HALF_B)}; '
        'tags: ' + '; '.join(f'{law} {p} = {tag_of(law, p)}' for law in FAMS
                             for p in POPS) + '.')
    out(f'NSKY {NSKY} per law, direction and truth; SEED0 {SEED0} (seed = SEED0 + '
        '1000*d + 100*f + t; d 0 A->B, 1 B->A; f 0 simple, 1 BE; t the index in '
        f'the truths {list(TRUTHS)}). Constants: O_RESOLVE {O_RESOLVE}, O_NOT '
        f'{O_NOT}, P_HI {P_HI}, P_LO {P_LO}.')
    out('')

    # ---------------------------------------- queue-log checks
    if MODE == 'standin':
        out('QUEUE-LOG CHECKS: not applied (STAND-IN)')
    else:
        out('QUEUE-LOG CHECKS (W0, I0, D0; the rule ck_result of calcs/stage4qk.sh)')
        for law in FAMS:
            for p in POPS:
                tag, log = tag_of(law, p), qlog_of(p)
                for ck in ('W0', 'I0', 'D0'):
                    st, _ = ck_result(ck, tag, log)
                    check(f'{ck}-{tag}', st == 'PASS',
                          f'{law} {p}: check {ck} of tag {tag} in '
                          f'{os.path.relpath(log, ROOT)}: {st}')
                    if st != 'PASS':
                        print(f'stage 4QL read: run {tag} has no PASS line for '
                              f'{ck}; it is not read; stopped, nothing written',
                              flush=True)
                        sys.exit(1)
    out('')

    # ---------------------------------------- the data
    pp = R.pairs({'source': 'edr3'})
    assert R.rot_on() and bool(pp['L']['rot']), 'T3_ROT not in effect'
    assert pp['same'], 'per-pair cells do not rebuild the loader histogram'
    _, H0q = R.boot_hists(pp, 1, [0, 1, 2, 3], identity=True)
    Hfull = {q: np.asarray(H0q[q][0], float) for q in range(4)}
    nsb = pp['shape'][0]
    cq = {q: pp['dq'][q].reshape(nsb, -1).sum(axis=1).astype(np.int64)
          for q in CLEAN}
    out(f"pairs {pp['n']} (corrected velocities, T3_ROT=1); real pairs per clean "
        "stratum and separation bin: " + '; '.join(f"Q{q + 1} {cq[q].tolist()}"
                                                   for q in CLEAN))
    out('')

    SK = {}         # (law, d, ta, 'cross'|'own') -> read dict
    REALC = {}      # (law, 'A'|'B'|'all') -> read of the real sky
    tsky, nsk = 0.0, 0
    dr_done = False
    for ifam, law in enumerate(FAMS):
        out(f'==================== [{law}]')
        t1 = time.time()
        S = {p: load(law, p) for p in POPS}
        kw = list(QI.KW_I)
        CT = {}
        sets = (('A', HALF_A), ('B', HALF_B)) + (
            (('all', POPS),) if MODE != 'synthonly' else ())
        for nm, mem in sets:
            if len(mem) == 1:
                CT[nm] = S[mem[0]]
            else:
                CT[nm], st = QI.avg_n([S[p] for p in mem])
                out(f'  {nm} {list(mem)} combined: skipped entries in some but '
                    f'not all {st["some"]}, in all {st["all"]} (of {st["entries"]})')
        del S
        gc.collect()
        for nm in CT:
            CT[nm]['real'] = QI.real_table(CT[nm], Hfull)
        out(f'  tables loaded and combined ({time.time() - t1:.0f} s)')
        gS = CT['A']['gS']

        # ------------------------------ the real sky (not in synthonly)
        if MODE != 'synthonly':
            out(f'THE REAL SKY [{law}] (description)')
            for nm, head in (('A', '    half A combined:'),
                             ('B', '    half B combined:'),
                             ('all', '    all combined:')):
                rd = QI.read_table(CT[nm]['real'], CT[nm], len(kw))
                REALC[(law, nm)] = rd
                lab = {'A': 'half A', 'B': 'half B', 'all': 'all'}[nm]
                got = print_capture(f'{lab} combined', rd, kw)
                if MODE == 'standin':
                    ref = qi_block(law, head)
                    bad = [k for k, (a, b) in enumerate(zip(got, ref)) if a != b]
                    check(f'ID-4QI-{law}-{nm}', len(got) == len(ref) == 7 and not bad,
                          f'{lab}: the seven printed lines against '
                          f'data/stage4qi_read.txt: ' + ('identical' if not bad
                                                         else f'lines differing {bad}'))
                if nm == 'all':
                    out(f"    (all six: E {rd['E']:.5f}, share on zero {rd['p0']:.4f})")
            if CT['all'] is not CT['A'] and CT['all'] is not CT['B']:
                CT['all'] = None
            gc.collect()
        out('')

        # ------------------------------ SYN-4QI (stand-in): the old skies
        if MODE == 'standin':
            out(f'SYN-4QI [{law}]: the 4QI skies ({NSKY_4QI} per case, its seeds) '
                'through this path')
            bad, n = [], 0
            for d, dn, g, r in ((0, 'A->B', 'A', 'B'), (1, 'B->A', 'B', 'A')):
                for it, ta in enumerate((0.0, 0.3)):
                    seed = SEED_4QI + 1000*d + 100*ifam + it
                    bn = HS.best_node_at(CT[g]['real'], CT[g]['LNPI'],
                                         node_index(gS, ta))
                    node, ref = qi_sky(law, dn, ta)
                    if HS.node_txt(bn, gS) != node:
                        bad.append(f'{dn} {ta:g} node')
                    Hq, _, _, _ = draw_n(CT[g], bn, cq, seed, nsb, pp['shape'],
                                         NSKY_4QI)
                    for rdn, Tx in (('cross', CT[r]), ('own', CT[g])):
                        s = read_skies(Hq, Tx)
                        mine = (f"{np.median(s['p0']):.4f}", f"{np.median(s['A']):.4f}",
                                f"{np.median(s['E']):+.3f}")
                        n += 1
                        if mine != ref.get(rdn):
                            bad.append(f'{dn} {ta:g} {rdn} {mine} ({ref.get(rdn)})')
                    del Hq
            check(f'SYN-4QI-{law}', not bad and n == 8,
                  f'nodes and medians (share on zero, A, E) of {n} reads against '
                  'data/stage4qi_read.txt: ' + ('every printed digit the same'
                                                if not bad else '; '.join(bad)))
            out('')

        # ------------------------------ skies
        out(f'SYNTHETIC SKIES [{law}]')
        for d, dn, g, r in ((0, 'A->B', 'A', 'B'), (1, 'B->A', 'B', 'A')):
            for it, ta in enumerate(TRUTHS):
                seed = SEED0 + 1000*d + 100*ifam + it
                bn = HS.best_node_at(CT[g]['real'], CT[g]['LNPI'],
                                     node_index(gS, ta))
                if not dr_done:
                    Ha, la, da, oka = draw_n(CT[g], bn, cq, seed, nsb,
                                             pp['shape'], HS.NSKY)
                    Hb, lb, db, okb = HS.draw_at(CT[g], bn, cq, seed, nsb,
                                                 pp['shape'])
                    same = all(np.array_equal(Ha[q], Hb[q]) for q in CLEAN) and \
                        (la, da, oka) == (lb, db, okb)
                    check('DR', same, f'draw_n at {HS.NSKY} skies against '
                          f'HS.draw_at (seed {seed}): '
                          + ('bit for bit' if same else 'DIFFER'))
                    del Ha, Hb
                    dr_done = True
                t2 = time.time()
                Hq, lost, dp, okc = draw_n(CT[g], bn, cq, seed, nsb, pp['shape'],
                                           NSKY)
                check(f'iii-{law}-{dn}-a{ta:g}', dp <= TOL,
                      f'largest |sum of probabilities per stratum and separation '
                      f'bin - 1| {dp:.2e}')
                check(f'iv-{law}-{dn}-a{ta:g}', okc and lost == 0,
                      f'{NSKY} skies (seed {seed}): pairs per stratum and bin as '
                      f'the real ones: {"yes" if okc else "NO"}; lost {lost}')
                out(f'  {dn} truth {ta:g} (seed {seed}): drawn at '
                    f'{HS.node_txt(bn, gS)}')
                for rdn, Tx in (('cross', CT[r]), ('own', CT[g])):
                    SK[(law, d, ta, rdn)] = read_skies(Hq, Tx)
                if ifam == 0 and d == 0 and it == 0:
                    # BC-sky: one sky through ER.joint against the batched read
                    H1 = {q: Hq[q][0].astype(float) for q in CLEAN}
                    rd1 = QI.read_table(QI.real_table(CT[r], H1), CT[r], len(kw))
                    s1 = SK[(law, d, ta, 'cross')]
                    dd = max(float(np.max(np.abs(rd1['curve'] - s1['curve'][0]))),
                             abs(rd1['p0'] - float(s1['p0'][0])),
                             abs(rd1['E'] - float(s1['E'][0])))
                    check('BC-sky', dd <= TOL,
                          'the first sky read by ER.joint (QI.read_table) '
                          'against the batched read (curve, share on 0, E): '
                          f'largest |difference| {dd:.2e} (bar {TOL:g})')
                dt = time.time() - t2
                tsky += dt
                nsk += NSKY
                del Hq
                out(f'    ({dt:.1f} s, draw and two reads)')
        # the real sky's curves per half (not in synthonly)
        del CT
        gc.collect()
        out('')

    per = tsky/max(nsk, 1)
    out(f'TIME: {nsk} skies drawn and read twice in {tsky:.0f} s; {1000*per:.1f} ms '
        f'per sky; NSKY {NSKY}.')
    out('')

    # ---------------------------------------- tables of T
    out('THE STATISTIC T = c(a) per sky (median, percentiles), cross and own reads')
    for law in FAMS:
        for d, dn in ((0, 'A->B'), (1, 'B->A')):
            for a, kind in STATS:
                i = node_index(np.round(np.arange(13)*0.1, 10), a)
                for ta in TRUTHS:
                    cr = SK[(law, d, ta, 'cross')]['curve'][:, i]
                    ow = SK[(law, d, ta, 'own')]['curve'][:, i]
                    nf = nonfinite(cr) + nonfinite(ow)
                    out(f'  [{law}] {dn} c({a:g}) ({kind}) truth {ta:g}: cross median '
                        f'{np.median(cr):+.3f} ({pc(cr)}); own median '
                        f'{np.median(ow):+.3f} ({pc(ow)})'
                        + (f'; NON-FINITE {nf}' if nf else ''))
    out('')

    # ---------------------------------------- L1
    L1 = {}
    for a, kind in STATS:
        i = int(round(a*10))
        res = []
        out(f'LINE L1 with T = c({a:g}), truths 0 and {a:g} (cross reads)'
            + (' [THE LINE]' if kind == 'primary' else f' [{kind}]'))
        for law in FAMS:
            for d, dn in ((0, 'A->B'), (1, 'B->A')):
                t0 = SK[(law, d, 0.0, 'cross')]['curve'][:, i]
                t1 = SK[(law, d, a, 'cross')]['curve'][:, i]
                r = l1_of(t0, t1)
                res.append(r)
                o0 = SK[(law, d, 0.0, 'own')]['curve'][:, i]
                o1 = SK[(law, d, a, 'own')]['curve'][:, i]
                ro = l1_of(o0, o1)
                out(f'  [{law}] {dn}: median T truth 0 {r["m0"]:+.3f}, truth '
                    f'{a:g} {r["m1"]:+.3f}; t* {r["ts"]:+.3f}; o {r["o"]:.4f}'
                    + (' (median not above: wrong way)' if r['wrong'] else '')
                    + f'  | own reads: {ro["m0"]:+.3f}, {ro["m1"]:+.3f}, o '
                    f'{ro["o"]:.4f} (description)')
        w = l1_word(res)
        L1[a] = w
        out(f'  L1 c({a:g}): {w} (WRONG WAY if a median under the truth is not '
            f'above the median under 0 in any law or direction; RESOLVING if o <= '
            f'{O_RESOLVE} everywhere; NOT RESOLVING if o >= {O_NOT} anywhere; '
            'BETWEEN otherwise)'
            + (' [STAND-IN: old model; counts for nothing]' if MODE == 'standin' else ''))
        out('')

    # ---------------------------------------- top-node shares
    out('DESCRIPTION: per truth, share of skies whose largest posterior sits on '
        'each node (cross reads), and the median share on zero')
    ag = np.round(np.arange(13)*0.1, 10)
    for law in FAMS:
        for d, dn in ((0, 'A->B'), (1, 'B->A')):
            for ta in TRUTHS:
                s = SK[(law, d, ta, 'cross')]
                top = np.argmax(s['pa'], axis=1)
                sh = np.bincount(top, minlength=13)/len(top)
                out(f'  [{law}] {dn} truth {ta:g}: median share on 0 '
                    f'{np.median(s["p0"]):.4f}; top node: ' + ', '.join(
                        f'{ag[k]:g}: {sh[k]:.3f}' for k in range(13) if sh[k] > 0))
            if MODE != 'synthonly':
                rr = REALC[(law, 'B' if d == 0 else 'A')]
                out(f'  [{law}] real sky read with {"B" if d == 0 else "A"}: share on '
                    f'0 {rr["p0"]:.4f}; top node {ag[rr["top"]]:g}')
    out('')

    # ---------------------------------------- L2
    if MODE == 'synthonly':
        out('LINE L2: not computed (SYNTHETIC ONLY: no read of the real sky)')
    else:
        for a, kind in STATS:
            i = int(round(a*10))
            mode = 'statement' if L1[a] == 'RESOLVING' else 'description'
            out(f'LINE L2 with T = c({a:g}), truth {a:g} ({kind}; read as {mode}: '
                f'L1 c({a:g}) is {L1[a]})')
            for law in FAMS:
                ps = []
                for d, dn, h in ((0, 'A->B', 'B'), (1, 'B->A', 'A')):
                    tr = float(REALC[(law, h)]['curve'][i])
                    t0 = SK[(law, d, 0.0, 'cross')]['curve'][:, i]
                    t1 = SK[(law, d, a, 'cross')]['curve'][:, i]
                    pn = float(np.mean(t0 >= tr))
                    pl = float(np.mean(t1 <= tr))
                    ps.append((pn, pl))
                    out(f'  [{law}] real sky read with {h} T {tr:+.3f} against {dn} '
                        f'skies: p_N {pn:.4f}, p_L {pl:.4f}')
                out(f'  [{law}] L2 c({a:g}): {l2_word(ps)} [{mode}]'
                    + (' [STAND-IN: old model; counts for nothing]'
                       if MODE == 'standin' else ''))
            out('')

    npass = sum(ok for _, ok in CHECKS)
    out(f'checks: {npass} of {len(CHECKS)} PASS'
        + ('' if npass == len(CHECKS) else ' (failed: ' + ', '.join(
            n for n, ok in CHECKS if not ok) + ')'))
    out(f'run time {time.time() - T0:.0f} s')
    out('Moves no credence.')
    with io.open(OUTP, 'x', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(LINES) + '\n')


if __name__ == '__main__':
    main()
