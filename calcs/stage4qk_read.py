# -*- coding: utf-8 -*-
"""
Stage 4QK, the read (plan calcs/stage4qk_spec.md, commit 605f8e7, section
"What is read, and the line (fixed now)", items 1 to 3). Stored EDR3 tables
only; no fit; no GPU; no DR4 file; describes the forward model; the real
sky's read is description without calibration; moves no credence.

THE RUNS (calcs/stage4qk.sh): new tags (read time uniform over the radial
period) and the 4QI runs of the same populations (old):
  simple 31  c20j0skp15     old c20j0ske15
  simple 101 c20j0sk101p15  old c20j0sk101e15
  BE     31  c20j0bkp15     old c20j0bke15
  BE     101 c20j0bk101p15  old c20j0bk101e15
A new run is read only if its checks W0, I0 and D0 each have a PASS line in
data/stage4qk.log (the rule ck_result of calcs/stage4qk.sh: the last line
containing " <check> check <tag> "; PASS if it contains ": PASS"); otherwise
the reader stops, naming the run, and writes nothing.

ITEM 1, the line, per law, on the new pair (31, 101), at the reference node
of data/stage4qi_sep.txt (nuisances held as in calcs/stage4qk_control.py,
whose constants and function line_of are imported, not copied):
  S(0, a) = sum over cells of N d31 d101 / pbar, d = p(a) - p(0), pbar the
  mean of the two tables at amplitude 0; q(a) = sqrt(S(0, a))/a for
  a = 0.3 ... 1.0. SMOOTH if S rises from each of these nodes to the next and
  max q / min q < 1.5, in both laws; NOT SMOOTH otherwise; a non-positive S
  at a node of the line gives NOT SMOOTH with that reason. Printed beside it:
  the power fitted to S over 0.3-1.0 (least squares of ln S on ln a), and the
  same for the old pair, which must reproduce data/stage4qk_control.txt
  (identity, 5e-4 on the printed numbers).
ITEM 2, description: S(0, a) for every node 0.1-1.2, S between neighbouring
  nodes, and C2(a) = sum N d2_31 d2_101 / pbar, d2 = p(a) - (p(a-0.1) +
  p(a+0.1))/2, a = 0.1-1.1 (the form of calcs/stage4qi_nodes.py with the pair
  reference of item 1), new beside old, both laws.
ITEM 3, description, numbers only: the real sky read (calcs/stage4qi_read.py:
  load_single, avg_n, real_table, read_table, print_read) with the two new
  populations combined and each alone, and the same from the old tables; the
  old single reads (and, beyond the brief, marked, the old pair combined)
  must reproduce data/stage4qi_read.txt line for line (identity).

Usage, from the repository root:
  py -X utf8 calcs/stage4qk_read.py
      the four new runs; writes data/stage4qk_read.txt (never overwritten)
  py -X utf8 calcs/stage4qk_read.py standin <output path>
      TEST: the four OLD runs in the place of the new ones; header STAND-IN;
      the output must be a new file outside the repository.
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
PLAN = 'calcs/stage4qk_spec.md (commit 605f8e7)'
QLOG = os.path.join(ROOT, 'data', 'stage4qk.log')
CONTROL = os.path.join(ROOT, 'data', 'stage4qk_control.txt')
QIREAD = os.path.join(ROOT, 'data', 'stage4qi_read.txt')
OUT_REAL = os.path.join(ROOT, 'data', 'stage4qk_read.txt')
NEW = {('simple', 31): 'c20j0skp15', ('simple', 101): 'c20j0sk101p15',
       ('BE', 31): 'c20j0bkp15', ('BE', 101): 'c20j0bk101p15'}
PAIR = (31, 101)
TOL_LINE = 5e-4

LINES = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    LINES.append(str(s))


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


def ck_result(name, tag):
    """the rule ck_result of calcs/stage4qk.sh -> (PASS|FAIL|none, line)"""
    if not os.path.exists(QLOG):
        return 'none', ''
    key = f" {name} check {tag} "
    hit = [l for l in io.open(QLOG, encoding='utf-8', errors='replace')
           .read().split('\n') if key in l]
    if not hit:
        return 'none', ''
    return ('PASS' if ': PASS' in hit[-1] else 'FAIL'), hit[-1]


# ------------------------------------------------------------ arguments
args = sys.argv[1:]
if not args:
    STANDIN = False
    OUTP = OUT_REAL
elif len(args) == 2 and args[0] == 'standin':
    STANDIN = True
    OUTP = os.path.abspath(args[1])
    if os.path.abspath(OUTP).lower() == os.path.abspath(OUT_REAL).lower() or \
            os.path.abspath(OUTP).lower().startswith(ROOT.lower() + os.sep):
        sys.exit('stage 4QK read: the stand-in mode never writes '
                 'data/stage4qk_read.txt and writes outside the repository only')
else:
    sys.exit('usage: py -X utf8 calcs/stage4qk_read.py  |  '
             'py -X utf8 calcs/stage4qk_read.py standin <output path>')
if os.path.exists(OUTP):
    sys.exit('stage 4QK read: the output exists and is not overwritten: ' + OUTP)

import numpy as np                       # noqa: E402
import stage4qi_read as QI               # noqa: E402  (T3_ROT=1, chdir to the root)
import stage4qk_control as KC            # noqa: E402  (constants and line_of only)
import dr4_t3_read as R                  # noqa: E402

AG = KC.AGRID
LN = KC.LINE_NODES


def old_tag(law, p):
    return QI.tag_of(law, p)


def new_tag(law, p):
    return old_tag(law, p) if STANDIN else NEW[(law, p)]


def load(law, p, tag):
    f = QI.G2.files31(tag, law, 'data', seed=p)
    miss = [x for x in f.values() if not os.path.exists(os.path.join(ROOT, x))]
    if miss:
        sys.exit(f'stage 4QK read: files of {law} {p} (tag {tag}) absent: {miss}')
    T = QI.load_single(dict(law=law, pop=p, tag=tag, f=f, w=QI.W_I, id='x',
                            lab=tag))
    T.pop('ALLs')
    T.pop('D2')
    assert tuple(T['shp']) == (13, 4) + KC.SHAPE[1:], T['shp']
    return T


def line_mat(T):
    """the probabilities at the reference node (rows = amplitude nodes), as
    calcs/stage4qk_control.py"""
    M = np.zeros((13, 3*KC.NC))
    for k, q in enumerate(QI.CLEAN):
        m = T['mats'][q]
        assert m.shape == (int(np.prod(KC.SHAPE)), KC.NC), m.shape
        for a in range(13):
            r = KC.row(a, KC.FC, KC.FF, KC.FPM[q], KC.KW, KC.SQ[q], KC.WS)
            assert not T['skip'][q][r].any()
            M[a, k*KC.NC:(k + 1)*KC.NC] = np.exp(m[r])
    return M


NW = np.concatenate([np.repeat(np.asarray(KC.NQB[q], float), KC.NV*KC.NG)
                     for q in QI.CLEAN])


def pair_stats(M31, M101):
    pbar = 0.5*(M31[0] + M101[0])
    assert np.all(pbar > 0)
    w = NW/pbar

    def S(i, j):
        return float(np.sum(w*(M31[j] - M31[i])*(M101[j] - M101[i])))

    def d2(M, a):
        return M[a] - 0.5*(M[a - 1] + M[a + 1])
    return dict(S0={i: S(0, i) for i in range(13)},
                Sn={i: S(i - 1, i) for i in range(1, 13)},
                C2={a: float(np.sum(w*d2(M31, a)*d2(M101, a))) for a in range(1, 12)})


def power_of(S):
    v = [S[i] for i in LN]
    if min(v) <= 0:
        return float('nan')
    return float(np.polyfit(np.log([AG[i] for i in LN]), np.log(v), 1)[0])


def show_line(lab, S):
    q, ratio, rises, smooth, neg = KC.line_of(S)
    out(f'  {lab}')
    out('    S(0,a): ' + '  '.join(f'{AG[i]:.1f} {S[i]:8.3f}' for i in LN))
    out('    q(a):   ' + '  '.join(f'{AG[i]:.1f} {q[i]:8.3f}' for i in LN))
    out('    steps:  ' + '  '.join(
        f'{AG[LN[k]]:.1f}->{AG[LN[k + 1]]:.1f} '
        + ('rises' if S[LN[k + 1]] > S[LN[k]] else 'DOES NOT RISE')
        for k in range(len(LN) - 1)))
    p = power_of(S)
    out(f'    rises at every step: {"yes" if rises else "no"}; max q / min q = '
        f'{ratio:.3f} (bar {KC.RATIO_BAR}); power of S over 0.3-1.0 (least '
        f'squares in logs) {p:.3f}'
        + (('; NEGATIVE OR ZERO S at ' + ', '.join(f'{x:.1f}' for x in neg)
            + ' -> NOT SMOOTH for that reason') if neg else '')
        + f'; {"SMOOTH" if smooth else "NOT SMOOTH"} (this law)')
    out('    all nodes 0.1-1.2, S(0,a): ' + '  '.join(
        f'{AG[i]:.1f} {S[i]:.3f}' for i in range(1, 13)))
    return dict(q=q, ratio=ratio, rises=rises, smooth=smooth, neg=neg, power=p)


def parse_control(law):
    """the pair-reference block of data/stage4qk_control.txt for one law"""
    txt = io.open(CONTROL, encoding='utf-8').read().split('\n')
    i0 = next(i for i, l in enumerate(txt) if l.startswith(f'==== [{law}]'))
    i = next(i for i in range(i0, len(txt))
             if 'reference pbar = mean of 31 and 101' in txt[i])

    def pairs(l):
        return {round(float(a), 1): float(b)
                for a, b in re.findall(r'(\d\.\d)\s+(-?[\d.]+|nan)', l.split(':', 1)[1])}
    S = pairs(txt[i + 1])
    q = pairs(txt[i + 2])
    ratio = float(re.search(r'max q / min q = ([\d.]+)', txt[i + 3]).group(1))
    allS = pairs(txt[i + 4])
    return S, q, ratio, allS


def ident_line(law, S, res):
    cS, cq, cr, call = parse_control(law)

    def pr(x):                       # the number as printed here (3 decimals)
        return float(f'{x:.3f}')
    d = []
    for i in LN:
        d.append(abs(pr(S[i]) - cS[AG[i]]))
        d.append(abs(pr(res['q'][i]) - cq[AG[i]]))
    for i in range(1, 13):
        d.append(abs(pr(S[i]) - call[AG[i]]))
    d.append(abs(pr(res['ratio']) - cr))
    dm = max(d)
    check(f'ID-line-{law}', dm <= TOL_LINE,
          f'old pair (31, 101), {law}: S(0,a) and q(a) over 0.3-1.0, S(0,a) '
          f'over 0.1-1.2 and max q / min q, as printed here, against the '
          f'numbers printed in data/stage4qk_control.txt: largest |difference| '
          f'{dm:.2e} over {len(d)} numbers (bar {TOL_LINE:g})')


def qi_block(law, head):
    """the line starting with head in the law section of
    data/stage4qi_read.txt (text after the first '): ') and the six lines
    after it"""
    txt = io.open(QIREAD, encoding='utf-8').read().split('\n')
    i0 = next(i for i, l in enumerate(txt) if l == f'==================== [{law}]')
    i = next(i for i in range(i0, len(txt)) if txt[i].startswith(head))
    return [txt[i].split('): ', 1)[1] if '): ' in txt[i] else txt[i].split(': ', 1)[1]] \
        + txt[i + 1:i + 7]


def print_capture(name, rd, kw):
    """QI.print_read, its lines collected here"""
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


def ident_read(lab, law, head, got):
    ref = qi_block(law, head)
    mine = [got[0].split('): ', 1)[1] if '): ' in got[0] else got[0].split(': ', 1)[1]] \
        + got[1:7]
    bad = [k for k, (a, b) in enumerate(zip(mine, ref)) if a != b]
    check(f'ID-read-{lab}', len(mine) == len(ref) == 7 and not bad,
          f'{lab}: the seven printed lines (E, E10, A, share on 0, D0, largest, '
          f'roughness; amplitude posterior; curve; second differences; companion '
          f'fraction; wobble factor; WS) against data/stage4qi_read.txt ("{head.strip()}"): '
          + ('identical' if not bad else f'lines differing {bad}'))


# ------------------------------------------------------------ main
def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    out(f'STAGE 4QK, the read (plan {PLAN}, "What is read, and the line (fixed '
        f'now)", items 1 to 3). Script calcs/stage4qk_read.py. Run {stamp}.')
    out('Stored EDR3 tables only; no fit; no GPU; no DR4 file. Describes the '
        'forward model; the real sky\'s read is description without '
        'calibration; moves no credence.')
    if STANDIN:
        out('STAND-IN: TEST OF THE PATH ONLY. The OLD 4QI runs are read in the '
            'place of the new ones (new = old); nothing here is a result of '
            'stage 4QK; the queue-log checks are not applied.')
    out('New runs: ' + '; '.join(f'{law} {p} = {new_tag(law, p)}' for law in
                                 QI.FAMS for p in PAIR)
        + '. Old runs: ' + '; '.join(f'{law} {p} = {old_tag(law, p)}' for law
                                      in QI.FAMS for p in PAIR) + '.')
    out('')

    # ---------------------------------------- the checks of the new runs
    i0_all = None
    if STANDIN:
        out('CHECKS OF THE NEW RUNS (data/stage4qk.log): not applied (STAND-IN)')
    else:
        out('CHECKS OF THE NEW RUNS (data/stage4qk.log; the rule ck_result of '
            'calcs/stage4qk.sh)')
        i0_all = True
        for law in QI.FAMS:
            for p in PAIR:
                tag = NEW[(law, p)]
                for ck in ('W0', 'I0', 'D0'):
                    st, _ = ck_result(ck, tag)
                    check(f'{ck}-{tag}', st == 'PASS',
                          f'{law} {p}: check {ck} of tag {tag} in data/stage4qk.log: {st}')
                    if ck == 'I0':
                        i0_all &= st == 'PASS'
                    if st != 'PASS':
                        print(f'stage 4QK read: run {tag} ({law} {p}) has no PASS '
                              f'line for {ck} in data/stage4qk.log; it is not read; '
                              'stopped, nothing written', flush=True)
                        sys.exit(1)
    out('')

    # ---------------------------------------- the data
    pp = R.pairs({'source': 'edr3'})
    assert R.rot_on() and bool(pp['L']['rot']), 'T3_ROT not in effect'
    assert pp['same'], 'per-pair cells do not rebuild the loader histogram'
    _, H0q = R.boot_hists(pp, 1, [0, 1, 2, 3], identity=True)
    Hfull = {q: np.asarray(H0q[q][0], float) for q in range(4)}
    out(f"pairs {pp['n']} (corrected velocities, T3_ROT=1)")
    out('')

    LINE, ST, READS = {}, {}, {}
    for law in QI.FAMS:
        out(f'==================== [{law}]')
        for which, tg in (('old', old_tag), ('new', new_tag)):
            t1 = time.time()
            T = {p: load(law, p, tg(law, p)) for p in PAIR}
            M = {p: line_mat(T[p]) for p in PAIR}
            ST[(law, which)] = pair_stats(M[31], M[101])
            del M
            rd = {}
            for p in PAIR:
                rd[p] = QI.read_table(QI.real_table(T[p], Hfull), T[p], len(QI.KW_I))
            C, sk = QI.avg_n([T[31], T[101]])
            del T
            gc.collect()
            rd['pair'] = QI.read_table(QI.real_table(C, Hfull), C, len(QI.KW_I))
            rd['skip'] = sk
            del C
            gc.collect()
            READS[(law, which)] = rd
            out(f'  {which} tables of {law} read ({time.time() - t1:.0f} s)')
        out('')

        # item 1
        out(f'ITEM 1 [{law}], THE LINE on the pair (31, 101), pair reference '
            '(pbar = mean of 31 and 101 at amplitude 0), reference node of '
            'data/stage4qi_sep.txt')
        LINE[(law, 'new')] = show_line('NEW pair' + (' (STAND-IN: the old tables)'
                                                     if STANDIN else ''),
                                       ST[(law, 'new')]['S0'])
        LINE[(law, 'old')] = show_line('OLD pair (4QI tables; must equal '
                                       'data/stage4qk_control.txt)',
                                       ST[(law, 'old')]['S0'])
        ident_line(law, ST[(law, 'old')]['S0'], LINE[(law, 'old')])
        out('')

        # item 2
        out(f'ITEM 2 [{law}], description: S(0, a), S(a-0.1, a), C2(a) = sum N '
            'd2_31 d2_101 / pbar (d2 = p(a) - (p(a-0.1)+p(a+0.1))/2), pair '
            'reference; new | old')
        sn, so = ST[(law, 'new')], ST[(law, 'old')]
        for a in range(1, 13):
            c2 = (f'C2 {sn["C2"][a]:9.3f} | {so["C2"][a]:9.3f}' if a <= 11 else
                  'C2        -- |        --')
            out(f'    a {AG[a]:.1f}   S(0,a) {sn["S0"][a]:9.3f} | {so["S0"][a]:9.3f}'
                f'   S({AG[a - 1]:.1f},{AG[a]:.1f}) {sn["Sn"][a]:9.3f} | '
                f'{so["Sn"][a]:9.3f}   {c2}')
        out('')

        # item 3
        out(f'ITEM 3 [{law}], description (numbers only): the real sky read on '
            'the shared fit')
        for which in ('new', 'old'):
            rd = READS[(law, which)]
            sk = rd['skip']
            out(f'  {which.upper()} tables' + (' (STAND-IN: the old tables)' if
                                               STANDIN and which == 'new' else ''))
            tg = new_tag if which == 'new' else old_tag
            got31 = print_capture(f'population 31 ({tg(law, 31)})', rd[31], QI.KW_I)
            got101 = print_capture(f'population 101 ({tg(law, 101)})', rd[101], QI.KW_I)
            out(f"    pair {{31, 101}}: (row, stratum, bin) entries {sk['entries']}: "
                f"skipped in some but not all {sk['some']}, in all {sk['all']}")
            gotp = print_capture('pair {31, 101} combined', rd['pair'], QI.KW_I)
            if STANDIN:
                rd['_lines'] = got31 + got101 + gotp
            if which == 'old':
                if STANDIN:
                    sn_, so_ = ST[(law, 'new')], ST[(law, 'old')]
                    eq = (all(sn_[k] == so_[k] for k in ('S0', 'Sn', 'C2')) and
                          READS[(law, 'new')]['_lines'] == rd['_lines'])
                    check(f'SI-equal-{law}', eq,
                          'STAND-IN: the new and old columns (items 1-2 '
                          'values, item 3 printed lines) are identical')
                ident_read(f'{law}-31', law, f'    population 31 ({old_tag(law, 31)},', got31)
                ident_read(f'{law}-101', law, f'    population 101 ({old_tag(law, 101)},',
                           got101)
                out('  (beyond the brief, marked: the old pair combined against '
                    'data/stage4qi_read.txt)')
                ident_read(f'{law}-pair', law, '    pair {31, 101} combined:', gotp)
        out('')

    # ---------------------------------------- the line and the statements
    sm = {law: LINE[(law, 'new')]['smooth'] for law in QI.FAMS}
    word = 'SMOOTH' if all(sm.values()) else 'NOT SMOOTH'
    reasons = '; '.join(
        f"{law}: rises {'yes' if LINE[(law, 'new')]['rises'] else 'no'}, ratio "
        f"{LINE[(law, 'new')]['ratio']:.3f}"
        + (', non-positive S at ' + ', '.join(f'{x:.1f}' for x in LINE[(law, 'new')]['neg'])
           if LINE[(law, 'new')]['neg'] else '')
        for law in QI.FAMS)
    out('THE LINE (item 1, new pair): simple '
        f"{'SMOOTH' if sm['simple'] else 'NOT SMOOTH'}, BE "
        f"{'SMOOTH' if sm['BE'] else 'NOT SMOOTH'} -> {word} ({reasons})"
        + (' [STAND-IN: computed on the old tables; counts for nothing]' if STANDIN else ''))
    out('')
    out('THE PLAN\'S STATEMENTS (calcs/stage4qk_spec.md, "My statements, before the runs"):')
    out(f'  "SMOOTH 0.70, NOT SMOOTH 0.30": came out {word}')
    out('  "I0 passes in all four runs: 0.90": '
        + ('not taken (STAND-IN)' if STANDIN else
           ('yes (data/stage4qk.log)' if i0_all else 'no (data/stage4qk.log)')))
    parts, above = [], True
    for law in QI.FAMS:
        a, b = ST[(law, 'new')]['S0'][3], ST[(law, 'old')]['S0'][3]
        ra = np.sqrt(a) if a > 0 else float('nan')
        rb = np.sqrt(b) if b > 0 else float('nan')
        ab = bool(ra > rb)
        above &= ab
        parts.append(f'{law} new {ra:.4f}, old {rb:.4f} ({"above" if ab else "not above"})')
    out('  "sqrt(S(0, 0.3)) of the new pair above that of the old pair in both '
        f'laws: 0.75": {"yes" if above else "no"} (' + '; '.join(parts) + ')')
    out('')
    npass = sum(ok for _, ok in CHECKS)
    out(f'checks: {npass} of {len(CHECKS)} PASS'
        + ('' if npass == len(CHECKS) else ' (failed: ' + ', '.join(
            n for n, ok in CHECKS if not ok) + ')'))
    out(f'run time {time.time() - T0:.0f} s')
    with io.open(OUTP, 'x', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(LINES) + '\n')


if __name__ == '__main__':
    main()
