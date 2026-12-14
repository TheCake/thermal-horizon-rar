# -*- coding: utf-8 -*-
"""
STAGE 4QE, the reads: the numbers of Paper 1 that can be read, without a new
fit, from stored cell log-probabilities, on pair velocities with the axis
turn removed. (EDR3 catalogue only; no DR4 table is read; no GPU.)

Stage 4QB found that the pair velocities behind Paper 1 kept the turn of the
east/north axes between the two stars (loader env T3_ROT=1 removes it).
Stage 4QD rebuilt the two tables Paper 1's adopted fits were printed from
(strata tables b2id; full-sample cube a2c, leakage rule) as
histogram of the pairs x stored cell log-probabilities, and read them with
two of the four full-sample readers and the strata combiner. This script
runs the readers stage 4QD did not run, on the same rebuilt tables.

How the tables are made. The two legs of calcs/stage4qd_edr3_refit.py are
reused as they are (its run_leg: one child process per state of the switch,
rebuild_tables of calcs/dr4_t3_read.py, pairs from calcs/dr4_t3_loader.py
and from nowhere else): T3_ROT unset ("switch off") and T3_ROT=1
("corrected"), for the cube a2c and, for one check, for the cube a2id.

Readers. No reader is retyped. Each is the source text of its script,
executed with exact-count substitutions of the table loads and of the
output file only (the method of calcs/stage12a_kernel_read.py), or the
named functions of a script taken from its source:
  full sample  calcs/stage12a_kernel_read.py: its readers A (five-node
               read, calcs/stage7jz_read.py), B (extended noise grid,
               calcs/stage7jz5_eread.py), C (pinned companion fraction,
               calcs/paper1_figures.py), D (physical envelope, block E1 of
               calcs/stage11e_paperreads.py), its metrics() (pin costs,
               scan of the prior's anchor, posterior of the wobble scale
               factor, envelope cells) and its measurement() (the whole
               registered comparison of 2026-12-02), with the cube load
               returning the cube handed in.
  strata       calcs/stage11b_r1read.py (per-quartile and all-strata
               reads; its archive loads through git are not run, the
               "arch" columns are dropped), calcs/stage11e_paperreads.py
               (per-stratum widths, noise posteriors, the envelope read of
               the clean strata), calcs/stage11f_stratacomp.py (per-stratum
               companion fractions), calcs/stage11h_fcompladder.py (the
               ladder over companion nodes).
  model side   the cell-choosing lines of calcs/stage7ka_median.py (the
               cell at which the model-side expectations of the median
               ratio and of the census are evaluated; calcs/
               stage11g_censusmatched.py chooses its cell by the same
               expression) and of calcs/stage9i_finealpha.py (the
               eccentricity cell the strata tables were built at). The
               evaluations themselves need the GPU and are not run here.

Order (the switch-off point comes first):
  1 identity checks, one line each, PASS or FAIL with the numbers: the
    stored tables are the tables behind the printed files; the rebuild
    with the switch unset equals the stored tables within 1e-9 in lnL;
    every reader on the files, on the stored tables and on the tables
    rebuilt with the switch unset gives the committed output (byte for
    byte for the whole text of a reader; for calcs/stage11b_r1read.py the
    lines that do not depend on the archive);
  2 per row of the paper: the number as printed, the number reproduced
    with the switch unset in the paper's own rounding (the stored output's
    digits rounded half up), and only if these agree the corrected number;
  3 beside every fit number the difference between the two population
    realizations (31 and 101) of each family, before and after, and the
    cells whose shift is larger than that difference (section DETAIL, one
    line per quantity; each row cites its quantities by key);
  4 the two model-side rows: whether the cell they are evaluated at moves
    (read on the leakage-rule cube; the paper's cell is defined on the
    older-rule cube, which cannot be rebuilt without a fit);
  5 what could not be done and why; the readers' own text on the corrected
    tables.
The script exits non-zero if an identity check fails; a row whose printed
number is not reproduced gets no corrected value.

Switch S4QE_STRATA (environment; unset or b2id = everything above, and the
output is data/stage4qe_reads.txt as before). The committed strata tables,
and the tables b2id that equal them in every bit, were made on 2026-10-10
with the noise term of the model's selection ceiling at 1.4142 sigma; the
term has been 2.0 sigma since 2026-10-11 and the full-sample fits use 2.0.
calcs/stage4qe_strata_c20.sh runs the same strata configuration with the
term at 2.0 (tag c20). With S4QE_STRATA=c20:
  - everything above still runs on the tables b2id (checks I01 to I26: the
    numbers of the paper are reproduced at 1.4142 with the correction off);
  - two more legs rebuild the strata tables from the cell log-probabilities
    of tag c20 (the legs of calcs/stage4qd_edr3_refit.py with the strata
    entry of its config pointing at the files of the tag; nothing else in
    the config changes), and checks C01 to C06 are added: the tables of the
    tag carry the same grids, the rebuild with the switch unset equals the
    tables of the GPU run within 1e-9 in lnL, the readers give one text on
    the stored and on the rebuilt tables, the text of the GPU run itself
    is reproduced, the legs hold the same pairs and the same cube;
  - no read of tag c20 is compared with a text of October (those hold at
    1.4142 only): the difference is measured and printed, per reader text,
    per row and per cell (section CEILING);
  - every row that rests on the strata tables gets five columns: as
    printed | 1.4142, correction off | 2.0, correction off | 1.4142,
    corrected | 2.0, corrected. The first three and the fourth follow the
    paper's route (the reader's printed digits rounded half up); the last
    is rounded once from the unrounded value, which is printed beside it.
    Unrounded values come from a second pass of the same reader sources in
    which only the number formats are widened to twelve decimals (checked
    against the readers' own digits, C06);
  - rows that were on record from stage 4QD and rest on the same tables
    (P02, P03, P45, P60) are added; the sections ROWS and DETAIL give the
    stratified numbers of tag c20; the section STATEMENTS lists what could
    touch the wording (labels, leading nodes, thresholds of the paper);
  - the output is data/stage4qe_reads_c20.txt (data/stage4qe_reads.txt is
    not touched).
For tests only: S4QE_STRATA_DIR (the directory that holds the files of the
tag, default data) and S4QE_OUT (the output file).

run from the repo root:  py -X utf8 calcs/stage4qe_reads.py
                         S4QE_STRATA=c20 py -X utf8 calcs/stage4qe_reads.py
reads  what calcs/stage4qd_edr3_refit.py reads for --cube a2c and for
       --cube a2id; the committed outputs data/stage12a_kernel_read.txt,
       data/stage11b_r1read.txt, data/stage11e_paperreads.txt,
       data/stage11f_stratacomp.txt, data/stage11h_fcompladder.txt,
       data/stage9j_stdext.txt, data/stage7ka_median.txt,
       data/stage11g_censusmatched.txt, data/stage4qd_edr3_refit_a2c.txt;
       the older-rule cubes data/stage7j_cube_full_photow3_* and
       data/stage7j_cube_full_photow_* (uncorrected, for the identity
       passes and as the older side of the registered comparison)
writes data/stage4qe_reads.txt (nothing else; no stored output is touched);
       with S4QE_STRATA=c20 data/stage4qe_reads_c20.txt instead, and it
       reads in addition data/stage9i_tables_t3c20_*, data/stage9i_lpp_t3c20_*,
       data/stage9j_tables_t3c20_*, data/stage9j_lpp_t3c20_* and the texts
       data/stage9i_finealpha_t3c20.txt, data/stage9j_stdext_t3c20.txt
"""
import contextlib
import datetime
import decimal
import hashlib
import io
import os
import re
import subprocess
import sys
import tempfile
import textwrap
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUTP = 'data/stage4qe_reads.txt'
# ---- switch S4QE_STRATA: a second set of strata tables (see the docstring)
STRATA = os.environ.get('S4QE_STRATA', '') or 'b2id'
assert re.fullmatch(r'[a-z0-9]+', STRATA), STRATA
ALT = STRATA != 'b2id'
SDIR = (os.environ.get('S4QE_STRATA_DIR', '') or 'data').replace(
    '\\', '/').rstrip('/')
if ALT:
    OUTP = f'data/stage4qe_reads_{STRATA}.txt'
elif SDIR != 'data':
    sys.exit("S4QE_STRATA_DIR is read only together with S4QE_STRATA")
if os.environ.get('S4QE_OUT'):
    OUTP = os.environ['S4QE_OUT'].replace('\\', '/')
OLDL = '1.4142'                  # the ceiling term of the tables b2id
NEWL = '2.0' if STRATA == 'c20' else f'tag {STRATA}'
MODE = ['paper']                 # how hup() rounds; see there
TOL = 1e-9                       # identity of a rebuilt table, in lnL
RUNS = [('simple', 31), ('simple', 101), ('BE', 31), ('BE', 101)]
FAMS = ('simple', 'BE')
QN = ('Q1', 'Q2', 'Q3', 'Q4')
NODES = ('0.00', '0.10', '0.20', '0.35', '0.50', '0.70')
F12 = 'data/stage12a_kernel_read.txt'
F11B = 'data/stage11b_r1read.txt'
F11E = 'data/stage11e_paperreads.txt'
F11F = 'data/stage11f_stratacomp.txt'
F11H = 'data/stage11h_fcompladder.txt'
F9J = 'data/stage9j_stdext.txt'
F7KA = 'data/stage7ka_median.txt'
F11G = 'data/stage11g_censusmatched.txt'
F4QD = 'data/stage4qd_edr3_refit_a2c.txt'
T9I = "np.load(f'data/stage9i_tables_{seed}_{law}.npz')"
T9J = "np.load(f'data/stage9j_tables_{seed}_{law}.npz')"
T9I_P = "np.load(f'data/stage9i_tables_{seed}_{law}.npz', allow_pickle=True)"
T9J_P = "np.load(f'data/stage9j_tables_{seed}_{law}.npz', allow_pickle=True)"
C_OLD = "np.load(f'data/stage7j_cube_full_photow3_{seed}_{law}.npy')"
C_LKER = "np.load(f'data/stage7j_cube_full_lker_{seed}_{law}.npy')"

lines = []
T0 = time.time()
CHECKS = []                      # (name, ok)
DET = {}                         # detail blocks, by key
DKEYS = []


HOLD = []                        # a block held back, to be printed later


def out(s=''):
    if HOLD:
        HOLD[-1].append(s)
        return
    print(s, flush=True)
    lines.append(s)


def save():
    with open(OUTP, 'w', encoding='ascii', errors='backslashreplace',
              newline='\n') as f:
        f.write('\n'.join(lines) + '\n')


def check(name, ok, numbers):
    CHECKS.append((name, bool(ok)))
    out(f"{name}: {numbers} -> {'PASS' if ok else 'FAIL'}")
    return bool(ok)


def cn(c):
    return f"{c[0]} {c[1]}"


class Tape:
    """stands in for the print-and-keep function P of
    calcs/stage12a_kernel_read.py: keeps the lines, prints nothing"""

    def __init__(self):
        self.buf = []

    def __call__(self, s=''):
        self.buf.append(str(s))


def rtext(path):
    return io.open(path, encoding='utf-8', newline='').read().replace(
        '\r\n', '\n')


def first_diff(got, want):
    for i, (x, y) in enumerate(zip(got, want)):
        if x != y:
            return f"first difference at line {i + 1}: got {x[:90]!r}, " \
                   f"want {y[:90]!r}"
    return f"{len(got)} lines against {len(want)}"


# ---------------------------------------------------------------- rounding
def hup(x, nd_src, nd, sign=False):
    """x as the stored output prints it (nd_src digits), then rounded half
    up to nd digits: the rounding by which the paper's numbers follow from
    the stored outputs.
    MODE (set only with S4QE_STRATA, for the last column of a stratified
    row): 'once' = the unrounded x rounded half up once; 'raw' = x with
    three digits more than the stored output prints"""
    if MODE[0] == 'raw':
        return f"{x:+.{nd_src + 3}f}" if sign else f"{x:.{nd_src + 3}f}"
    d = decimal.Decimal(repr(float(x)) if MODE[0] == 'once'
                        else f"{x:.{nd_src}f}")
    q = d.quantize(decimal.Decimal(1).scaleb(-nd),
                   rounding=decimal.ROUND_HALF_UP)
    if q == 0:
        q = abs(q)
    return f"{q:+.{nd}f}" if sign else f"{q:.{nd}f}"


def prange(v, nd_src, nlo, nhi=None, sep='-', sign=False):
    """the range of v as the paper prints one (one value if both ends
    print alike)"""
    nhi = nlo if nhi is None else nhi
    a = hup(min(v), nd_src, nlo, sign)
    b = hup(max(v), nd_src, nhi, sign)
    return a if a == b else f"{a}{sep}{b}"


def absr(v, nd_src, nlo, nhi=None, want=-1, sep='-'):
    """the range of |v| if every value has the sign the paper's sentence
    gives it (want); else the signed range, said in words"""
    good = [(x < 0) if want < 0 else (x > 0) for x in v]
    if all(good):
        return prange([abs(x) for x in v], nd_src, nlo, nhi, sep=sep)
    return (f"SIGN NOT UNIFORM ({sum(good)} of {len(v)} with the printed "
            f"sign), signed {min(v):+.{nd_src}f} to {max(v):+.{nd_src}f}")


# ------------------------------------------------------------ detail blocks
def detail(key, title, off, on, nd, sign=False, store=None):
    """one quantity over the four cells: before -> after (shift), the
    difference between the two realizations of each family before ->
    after, and the cells whose shift is larger than that difference of
    their family before. store = (dict, list of keys) to keep the block
    apart from the section DETAIL (used with S4QE_STRATA)"""
    DET, DKEYS = store or (globals()['DET'], globals()['DKEYS'])
    f = (lambda v: f"{v:+.{nd}f}") if sign else (lambda v: f"{v:.{nd}f}")
    sp0 = {l: abs(off[(l, 31)] - off[(l, 101)]) for l in FAMS}
    sp1 = {l: abs(on[(l, 31)] - on[(l, 101)]) for l in FAMS}
    sh = {c: on[c] - off[c] for c in RUNS}
    ex = [c for c in RUNS if abs(sh[c]) > sp0[c[0]] + 1e-12]
    worst = max(RUNS, key=lambda c: abs(sh[c]))
    DET[key] = dict(
        title=title, ex=ex, sh=sh, sp0=sp0, nd=nd, worst=worst, sign=sign,
        line=(f"{key} {title}: " + "; ".join(
            f"{cn(c)} {f(off[c])} -> {f(on[c])} ({sh[c]:+.{nd}f})"
            for c in RUNS)
            + " | realizations 31 against 101: " + ", ".join(
                f"{l} {sp0[l]:.{nd}f} -> {sp1[l]:.{nd}f}" for l in FAMS)
            + " | shift larger than that difference: "
            + (", ".join(cn(c) for c in ex) if ex else "none")))
    DKEYS.append(key)


def spread_of(keys):
    """the summary a row prints beside its numbers"""
    keys = [k for k in keys if k in DET]
    if not keys:
        return "no per-cell fit number"
    n = 4 * len(keys)
    nex = sum(len(DET[k]['ex']) for k in keys)

    def ratio(kc):
        # the difference is not taken smaller than one unit of the last
        # printed digit (two rounded values cannot be told apart below it)
        d = DET[kc[0]]
        sh, sp = abs(d['sh'][kc[1]]), d['sp0'][kc[1][0]]
        return sh / max(sp, 10.0 ** -d['nd'])

    kw, c = max(((k_, c_) for k_ in keys for c_ in RUNS), key=ratio)
    d = DET[kw]
    return (f"largest shift relative to the difference between the two "
            f"realizations of its family: {d['sh'][c]:+.{d['nd']}f} "
            f"against {d['sp0'][c[0]]:.{d['nd']}f} ({kw}, {cn(c)}); {nex} "
            f"of {n} cell values move by more than that difference "
            f"[{', '.join(keys)}]")


# ------------------------------------------------- full sample (stage 12A)
def take12(R, tape):
    """the readers, metrics and the registered comparison of
    calcs/stage12a_kernel_read.py, from its source (its body is not run)"""
    S12, H12, _ = R.ast_take(
        'calcs/stage12a_kernel_read.py',
        funcs=('src_of', 'sub', 'cut', 'line_of', 'loaders', 'run',
               'reader_A', 'reader_B', 'reader_C', 'reader_D', 'committed',
               'metrics', 'node', 'percell', 'statements', 'do_pass', 'rng',
               'show', 'show_statements', 'measurement'),
        consts=('CELLS', 'FAMS', 'BAND', 'DN_HALF', 'MIN_BUILD_MIN',
                'G8LB2_AUG', 'NAMES', 'L6', 'REF', 'READ'),
        inject=dict(os=os, io=io, contextlib=contextlib, re=re, sys=sys,
                    time=time, HERE=R.HERE, ROOT=R.ROOT, P=tape,
                    **pair_consts('calcs/stage12a_kernel_read.py',
                                  ('THR_A', 'THR_DN', 'PIN_LO', 'PIN_HI'))))
    assert S12['CELLS'] == RUNS and S12['L6'] == C_OLD
    return S12, H12


def pair_consts(path, names):
    """constants a script assigns in pairs at its top level (a, b = x, y),
    which ast_take of calcs/dr4_t3_read.py does not take: the assignments
    whose targets are all among `names` are executed, unchanged"""
    import ast
    tree = ast.parse(io.open(path, encoding='utf-8').read())
    keep = [n for n in tree.body if isinstance(n, ast.Assign)
            and len(n.targets) == 1 and isinstance(n.targets[0], ast.Tuple)
            and all(isinstance(e, ast.Name) and e.id in names
                    for e in n.targets[0].elts)]
    ns = {}
    exec(compile(ast.Module(body=keep, type_ignores=[]), path, 'exec'), ns)
    got = {k: ns[k] for k in names}
    return got


def measure(S12, tape, ld):
    """measurement() of stage 12A with the cubes behind the loaders ld in
    the place of the lker90 cubes -> (its text, the metrics it computed,
    the readers' own text)"""
    rec = []
    real = S12['metrics']

    def metrics_rec(ns, tx):
        m = real(ns, tx)
        rec.append((m, tx))
        return m

    def loaders_fixed(tag):
        assert tag == 'lker90', tag
        return ld

    keep = S12['loaders']
    S12['metrics'], S12['loaders'] = metrics_rec, loaders_fixed
    tape.buf = []
    try:
        S12['measurement']()
    finally:
        S12['metrics'], S12['loaders'] = real, keep
        os.chdir(ROOT)
    assert len(rec) == 1
    return list(tape.buf), rec[0][0], rec[0][1]


# ------------------------------------------------------- strata readers
class Tables:
    """the stratified tables of one state, handed to a reader in the place
    of its np.load of data/stage9i_tables_* and data/stage9j_tables_*:
    every entry of the stored file, with the lnL table replaced"""
    RX = re.compile(r'data/stage9([ij])_tables_(\d+)_(simple|BE)\.npz')

    def __init__(self, ALL):
        self.ALL = ALL              # {(law, seed): (13, 4, 6, 2, 6, 3, 4, 2)}

    def _file(self, kind, seed, law):
        z = np.load(f'data/stage9{kind}_tables_{seed}_{law}.npz',
                    allow_pickle=True)
        d = {k: z[k] for k in z.files}
        a = self.ALL[(law, int(seed))]
        if kind == 'i':
            assert d['STD'].shape == a[:7].shape
            d['STD'] = a[:7]
        else:
            assert d['STDX'].shape == a[7:].shape
            d['STDX'] = a[7:]
        return d

    def i(self, seed, law):
        return self._file('i', seed, law)

    def j(self, seed, law):
        return self._file('j', seed, law)

    def path(self, p):
        m = self.RX.fullmatch(p)
        assert m, p
        return self._file(m.group(1), m.group(2), m.group(3))


# the number formats of a reader source ({v:.3f}, {v:+7.2f}, ...), but not
# those of the companion nodes it uses as labels ({fv:.2f}, {FCV[j]:.2f},
# {best:.2f})
WIDE_RX = re.compile(r"(?<!\{fv)(?<!FCV\[j\])(?<!\{best):(\+?)\d*\.\d+f\}")


def widen(s):
    """a reader source with its number formats widened to twelve decimals
    and nothing else changed: the pass from which the unrounded values are
    parsed (S4QE_STRATA only; its text is never printed, and every value
    parsed from it is set against the reader's own digits, check C06)"""
    s, n = WIDE_RX.subn(lambda m: f":{m.group(1)}.12f}}", s)
    assert n > 0
    return s


def run11e(S12, tabs=None, wide=False):
    s = S12['src_of']('stage11e_paperreads.py')
    s = S12['sub'](s, "io.open('data/stage11e_paperreads.txt', 'w', "
                   "encoding='utf-8')", 'io.StringIO()')
    s = S12['sub'](s, 'OUT.close()', 'OUT_TEXT = OUT.getvalue()')
    if wide:
        s = widen(s)
    ns = {}
    if tabs is not None:
        s = S12['sub'](s, T9I, 'TAB9I(seed, law)', 3)
        s = S12['sub'](s, T9J, 'TAB9J(seed, law)', 3)
        ns = dict(TAB9I=tabs.i, TAB9J=tabs.j)
    else:
        assert s.count(T9I) == 3 and s.count(T9J) == 3
    ns = S12['run'](s, ns, 'stage11e_paperreads.py')
    os.chdir(ROOT)
    return ns['OUT_TEXT'].split('\n')


def run11f(S12, tabs=None, wide=False):
    s = S12['src_of']('stage11f_stratacomp.py')
    s = S12['sub'](s, "OUT = io.open('data/stage11f_stratacomp.txt', 'w', "
                   "encoding='utf-8')", 'OUT = io.StringIO()')
    s = S12['sub'](s, 'OUT.close()', 'OUT_TEXT = OUT.getvalue()')
    if wide:
        s = widen(s)
    ns = {}
    if tabs is not None:
        s = S12['sub'](s, T9I, 'TAB9I(seed, law)')
        s = S12['sub'](s, T9J, 'TAB9J(seed, law)')
        ns = dict(TAB9I=tabs.i, TAB9J=tabs.j)
    else:
        assert s.count(T9I) == 1 and s.count(T9J) == 1
    ns = S12['run'](s, ns, 'stage11f_stratacomp.py')
    os.chdir(ROOT)
    return ns['OUT_TEXT'].split('\n')


def run11h(S12, tabs=None, wide=False):
    s = S12['src_of']('stage11h_fcompladder.py')
    s = S12['sub'](s, "sys.stdout = io.TextIOWrapper(sys.stdout.buffer, "
                   "encoding='utf-8', errors='replace')", 'pass')
    s = S12['sub'](s, "OUT = io.open('data/stage11h_fcompladder.txt', 'w', "
                   "encoding='utf-8')", 'OUT = io.StringIO()')
    s = S12['sub'](s, 'OUT.close()', 'OUT_TEXT = OUT.getvalue()')
    if wide:
        s = widen(s)
    ns = {}
    if tabs is not None:
        s = S12['sub'](s, T9I_P, 'TAB9I(seed, law)')
        s = S12['sub'](s, T9J_P, 'TAB9J(seed, law)')
        ns = dict(TAB9I=tabs.i, TAB9J=tabs.j)
    else:
        assert s.count(T9I_P) == 1 and s.count(T9J_P) == 1
    ns = S12['run'](s, ns, 'stage11h_fcompladder.py')
    os.chdir(ROOT)
    return ns['OUT_TEXT'].split('\n')


def run11b(S12, tabs=None, wide=False):
    """the reads of calcs/stage11b_r1read.py (its combiners, its tables()
    and its block of reads, cut from the source in this order) without its
    guard and its archive loads, which call git: the archive pack is set
    to the new one, so the "arch" columns repeat the new values and are
    dropped by norm11b()"""
    s = S12['src_of']('stage11b_r1read.py')
    head = "\n".join([
        'import io, math, os, re, sys, time',
        'import numpy as np',
        'from scipy.special import logsumexp',
        S12['line_of'](s, 'LAWS = '), S12['line_of'](s, 'SEEDS = '),
        S12['line_of'](s, 'NC_STD = '), S12['line_of'](s, 'NC_SHR = '),
        'OUT = io.StringIO()',
        "def P(s=''):",
        "    OUT.write(str(s) + '\\n')",
    ])
    comb = S12['cut'](s, '# ---- combiners, bit-verbatim from '
                      'reviewgrok_battery2.py ----',
                      '# ---- archive loads via git')
    tabf = S12['cut'](s, 'def tables(loader):', '_arch_cache = {}')
    new = S12['line_of'](s, 'NEW = tables(')
    ns = {}
    if tabs is not None:
        new = S12['sub'](new, 'lambda p: np.load(p, allow_pickle=True)',
                         'TABLOAD')
        ns = dict(TABLOAD=tabs.path)
    reads = S12['cut'](s, '# ---- the reads ----',
                       "P(''); P('done. Credences untouched")
    if wide:
        reads = widen(reads)
    code = "\n".join([head, comb, tabf, new, 'ARC = NEW', reads,
                      'OUT_TEXT = OUT.getvalue()'])
    ns = S12['run'](code, ns, 'stage11b_r1read.py')
    os.chdir(ROOT)
    return norm11b(ns['OUT_TEXT'])


def norm11b(text):
    """the lines of a stage11b text from R1-A to the end of the reads,
    without what depends on the archive (the "arch" rows and columns)"""
    L = text.split('\n')
    i = next(k for k, l in enumerate(L) if l.startswith('R1-A'))
    keep = []
    for l in L[i:]:
        if l.startswith('done.'):
            break
        if re.match(r"^  \[(simple|BE) \d+\] arch ", l):
            continue
        keep.append(re.sub(r"\s+arch\b.*$", "", l))
    while keep and keep[-1] == '':
        keep.pop()
    return keep


# ------------------------------------------------------- parsing the texts
RXC = r"\[(simple|BE)\s+(\d+)\]"


def parse11h(L):
    H, cur = {}, None
    for l in L:
        m = re.match(r"^  " + RXC + r" marg: d05\s+([+-][\d.]+)\s+"
                     r"alpha_marg ([\d.]+)", l)
        if m:
            cur = (m.group(1), int(m.group(2)))
            H[cur] = {'marg': (float(m.group(3)), float(m.group(4)))}
            continue
        if l.startswith('      per node: '):
            for nd_, d, a in re.findall(
                    r"([\d.]+): d05\s+([+-][\d.]+) a ([\d.]+)", l):
                H[cur][nd_] = (float(d), float(a))
    assert list(H) == RUNS and all(len(H[c]) == 7 for c in RUNS), H.keys()
    return H


def parse11b(L):
    X, sec = {k: {} for k in 'ABCDE'}, None
    for l in L:
        if l.startswith('R1-'):
            sec = l[3]
            continue
        m = re.match(r"^  " + RXC + r" (.*)$", l)
        if not m or sec not in X:
            continue
        c, rest = (m.group(1), int(m.group(2))), m.group(3)
        if sec == 'A':
            v = re.findall(r"Q[1-4]:\s*([+-][\d.]+)", rest)
            j = re.search(r"M-DROP joint\s+([+-][\d.]+)", rest)
            X['A'][c] = [float(x) for x in v] + [float(j.group(1))]
        elif sec == 'B':
            a = re.search(r"new shared\s+([+-][\d.]+)\s+new indep\s+"
                          r"([+-][\d.]+)", rest)
            X['B'][c] = (float(a.group(1)), float(a.group(2)))
        elif sec == 'C':
            a = re.match(r"M-(DROP|STD): new ([\d.]+)", rest)
            X['C'].setdefault(c, {})[a.group(1)] = float(a.group(2))
        elif sec == 'D':
            X['D'][c] = [float(x) for x in
                         re.findall(r"Q[1-4]:([\d.]+)", rest)]
        elif sec == 'E':
            X['E'][c] = float(re.search(r"= ([\d.]+)", rest).group(1))
    for k in 'ABCDE':
        assert list(X[k]) == RUNS, (k, list(X[k]))
    return X


def parse11e(L):
    E2, E3, E4, E1 = {}, {}, {}, {}
    for l in L:
        m = re.match(r"^  " + RXC + r" (.*)$", l)
        if not m:
            continue
        c, rest = (m.group(1), int(m.group(2))), m.group(3)
        if rest.startswith('PHYS: '):
            a = re.match(r"PHYS: a_marg=([\d.]+) dN=([+-][\d.]+)", rest)
            E1[c] = (float(a.group(1)), float(a.group(2)))
        elif rest.startswith('Q1: '):
            E2[c] = [([float(x) for x in sh.split('/')], float(mo))
                     for sh, mo in re.findall(
                         r"Q[1-4]: ([\d./]+) \(mode ([\d.]+)\)", rest)]
        elif rest.startswith('E[f_pm] by quartile: '):
            E3[c] = [float(x) for x in re.findall(r"Q[1-4]:([\d.]+)", rest)]
        else:
            a = re.match(r"(envelope fpm<=1.8|full axis \(check\)): "
                         r"a_marg=([\d.]+) dN=([+-][\d.]+) "
                         r"lnZ\(0.5\)-lnZ\(0\)=([+-][\d.]+)", rest)
            if a:
                E4.setdefault(c, {})['env' if a.group(1).startswith('env')
                                     else 'full'] = tuple(
                    float(a.group(k)) for k in (2, 3, 4))
    for d in (E2, E3, E4):
        assert sorted(d) == sorted(RUNS), list(d)
    return dict(E1=E1, E2=E2, E3=E3, E4=E4)


def parse11f(L):
    F1, F2, F3, cur = {}, {}, {}, None
    for l in L:
        m = re.match(r"^== " + RXC + r" ==$", l)
        if m:
            cur = (m.group(1), int(m.group(2)))
            F1[cur], F2[cur] = [], {}
            continue
        m = re.match(r"^  Q[1-4]: best fcomp = ([\d.]+); (.*)$", l)
        if m:
            rel = [float(x) for x in re.findall(r"[\d.]+:([+-][\d.]+)",
                                                m.group(2))]
            assert len(rel) == 6
            F1[cur].append((float(m.group(1)), rel))
            continue
        m = re.match(r"^F3 .*gain = ([+-][\d.]+)$", l)
        if m:
            F3[cur] = float(m.group(1))
            continue
        m = re.match(r"^F2 M-(DROP|STD): alpha shared ([\d.]+) -> "
                     r"indep-LNPI ([\d.]+) -> indep-UNIFORM ([\d.]+)$", l)
        if m:
            F2[cur][m.group(1)] = tuple(float(m.group(k)) for k in (2, 3, 4))
    assert list(F1) == RUNS and all(len(F1[c]) == 4 for c in RUNS)
    return dict(F1=F1, F2=F2, F3=F3)


def strata_state(S12, tabs, wide=False):
    """the four strata readers on one state of the tables -> their texts
    and the numbers parsed from them (wide: from the pass with widened
    number formats, see widen())"""
    t = dict(b=run11b(S12, tabs, wide), e=run11e(S12, tabs, wide),
             f=run11f(S12, tabs, wide), h=run11h(S12, tabs, wide))
    X = dict(text=t, H=parse11h(t['h']), B=parse11b(t['b']))
    X.update(parse11e(t['e']))
    X.update(parse11f(t['f']))
    return X


# ------------------------------------- a second strata tag (S4QE_STRATA)
def strata_cfg(cfg):
    """the config of calcs/stage4qd_edr3_refit.py with its strata entry
    pointing at the tables and cell log-probabilities of tag STRATA (in
    SDIR) in place of b2id; nothing else changes. With the switch unset
    the config is returned as it is"""
    if ALT:
        sc = cfg['options']['base']['strata']
        for key in ('tables', 'lpp'):
            assert all(p.startswith('data/stage9') and p.count('_t3b2id_')
                       == 1 for p in sc[key]), sc[key]
            sc[key] = [SDIR + p[len('data'):].replace('_t3b2id_',
                                                      f'_t3{STRATA}_')
                       for p in sc[key]]
    return cfg


def leg_child(state, store, cube):
    """child process (this file with --leg): one leg of
    calcs/stage4qd_edr3_refit.py, unchanged, on the config of
    strata_cfg()"""
    assert ALT
    sys.path.insert(0, HERE)
    import stage4qd_edr3_refit as Q
    real = Q.config
    Q.config = lambda R, cube_: strata_cfg(real(R, cube_))
    Q.leg(state, store, cube)


def run_leg(Q, state, tmp, cube):
    """run_leg of calcs/stage4qd_edr3_refit.py; with S4QE_STRATA the same
    leg through leg_child() -> dict of its arrays"""
    if not ALT:
        return Q.run_leg(state, tmp, cube)
    store = os.path.join(tmp, f'leg_{STRATA}_{state}.npz')
    env = dict(os.environ)
    env.pop('T3_ROT', None)
    r = subprocess.run([sys.executable, '-X', 'utf8',
                        os.path.abspath(__file__), '--leg', state,
                        store, cube], env=env, cwd=ROOT)
    if r.returncode != 0:
        sys.exit(f"stage 4QE reads: the leg '{state}' of tag {STRATA} did "
                 f"not finish")
    with np.load(store) as z:
        return {k: z[k] for k in z.files}


def own_lines(path, prefixes):
    """the lines of a fit's own text that carry its gates and labels"""
    if not os.path.exists(path):
        return None
    return [l.strip() for l in rtext(path).split('\n')
            if l.strip().startswith(prefixes)]


def post9j(R, ALL, gS, LNPI):
    """the clean-strata posterior over the amplitude (Figure 3a) by the
    combiner functions of calcs/stage11b_r1read.py, and the line of
    data/stage9j_stdext.txt that prints it"""
    marg_shared, a_of = R.C11B['marg_shared'], R.C11B['a_of']
    am, w = a_of(marg_shared(ALL, LNPI, (0, 1, 2), 13), gS)
    ipk = int(np.argmax(w))
    return dict(am=am, w=w, line=(
        f"M-DROP full: a_marg = {am:.3f}, P(a=0) = {w[0]:.3f}, "
        f"P(a<=0.1) = {float(w[0] + w[1]):.3f}, peak a = {gS[ipk]:.1f}"))


# ------------------------------------------------------------ model side
def cells7ka(S12, kc6=None):
    """the cells at which calcs/stage7ka_median.py evaluates the model
    (its own lines: the grids, the companion prior and the argmax block),
    on the cubes it reads (kc6 None) or on the cubes handed in"""
    s = S12['src_of']('stage7ka_median.py')
    grid = S12['cut'](s, '# --- grids + landed anchor (photow3 convention)',
                      'def build_pop(seed):')
    blk = textwrap.dedent(S12['cut'](
        s, '    # cells from the photow3 cubes + LANDED-CONV',
        '    for tag, cell in cells.items():'))
    if kc6 is not None:
        blk = S12['sub'](blk, C_OLD, 'KC6(seed, law)')
    else:
        assert blk.count(C_OLD) == 1
    res = {}
    for seed in (31, 101):
        ns = dict(np=np, seed=seed, TAB_S='table simple', TAB_B='table BE')
        if kc6 is not None:
            ns['KC6'] = kc6
        exec(compile(grid + "\n" + blk, 'stage7ka_median.py', 'exec'), ns)
        for tag, cell in ns['cells'].items():
            al, _, ei, wi, fi, ci, yi, pi, ki, si = cell
            res[(seed, tag)] = dict(
                idx=(ei, wi, fi, ci, yi, pi, ki, si), al=al,
                eta=ns['E_GRID'][ei], wr=ns['WR_GRID'][wi],
                fcm=ns['FCOMP_GRID'][fi], fpm=ns['FPM_GRID'][pi],
                kw=ns['KW_GRID'][ki], sq=ns['SQ_GRID'][si])
    os.chdir(ROOT)
    return res


def cell7ka_line(tag, d):
    """the cell as calcs/stage7ka_median.py prints it (up to its value)"""
    return (f"{tag:<12} alpha={d['al']} eta={d['eta']} wr={d['wr']} "
            f"fcomp={d['fcm']} fpm={d['fpm']} kw={d['kw']} sq={d['sq']}")


def cell11g_line(d):
    """the cell as calcs/stage11g_censusmatched.py prints it"""
    return (f"landed Newton-best cell: eta {d['eta']} wr {d['wr']} fcomp "
            f"{d['fcm']} fpm {d['fpm']} kw {d['kw']} sq {d['sq']}")


def etawr9i(S12, R, lnpi, kcube=None):
    """the eccentricity cell the stratified tables are built at: the lines
    of calcs/stage9i_finealpha.py that take it from the full-sample cube
    tagged lker, on that cube (kcube None) or on the cube handed in"""
    s = S12['src_of']('stage9i_finealpha.py')
    C9, _, _ = R.ast_take('calcs/stage9i_finealpha.py',
                          consts=('A_GRID5', 'E_GRID', 'WR_GRID',
                                  'prior_eta'))
    blk = textwrap.dedent(S12['cut'](
        s, "            c9 = " + C_LKER, "            sh = ship[(law, seed)]"))
    if kcube is not None:
        blk = S12['sub'](blk, C_LKER, 'KCUBE(seed, law)')
    res = {}
    for law, seed in RUNS:
        ns = dict(C9)
        ns.update(seed=seed, law=law, LNPI=lnpi[(law, seed)])
        if kcube is not None:
            ns['KCUBE'] = kcube
        exec(compile(blk, 'stage9i_finealpha.py', 'exec'), ns)
        res[(law, seed)] = (float(ns['al_map']), float(ns['eta']),
                            float(ns['wr']))
    os.chdir(ROOT)
    return res


# ------------------------------------------------------------------ main
def main():
    for k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_ROT'):
        if k in os.environ:
            sys.exit(f"stage 4QE reads: unset {k} and run again (the legs "
                     f"set the switch themselves)")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    sys.path.insert(0, HERE)
    import dr4_t3_read as R           # no pairs are loaded in this process
    import stage4qd_edr3_refit as Q   # the legs, the shelf, the config
    os.chdir(ROOT)
    assert Q.RUNS == RUNS
    tape = Tape()
    S12, H12 = take12(R, tape)
    real_loaders = S12['loaders']
    sha = lambda n: hashlib.sha256(                         # noqa: E731
        S12['src_of'](n).encode('utf-8')).hexdigest()[:16]
    ref12 = rtext(F12).split('\n')
    if ref12[-1] == '':
        ref12.pop()
    i0 = ref12.index('the build log (data/stage7j_full_lker90.txt):') - 1
    want12 = ref12[i0:]

    out(f"STAGE 4QE, the reads: the numbers of Paper 1 read from stored cell "
        f"log-probabilities, on velocities with the axis")
    out(f"turn removed. Run {stamp}. EDR3 catalogue only, no DR4 table, no "
        f"new fit.")
    out("Tables = histogram of the pairs x stored cell log-probabilities, "
        "rebuilt by the legs of")
    out("calcs/stage4qd_edr3_refit.py (rebuild_tables of "
        "calcs/dr4_t3_read.py, pairs from calcs/dr4_t3_loader.py), with")
    out('the switch T3_ROT unset ("switch off") and set to 1 ("corrected"):'
        ' strata tables b2id, full-sample cube a2c')
    out("(leakage rule; the cube behind Paper 1), and for one check the "
        "cube a2id (the cube the strata tables took their")
    out("eccentricity cell from).")
    out("Readers, executed from their source (sha256 of the file): "
        + ", ".join(f"{n} {sha(n)}" for n in (
            'stage12a_kernel_read.py', 'stage7jz_read.py',
            'stage7jz5_eread.py', 'paper1_figures.py',
            'stage11e_paperreads.py', 'stage11b_r1read.py',
            'stage11f_stratacomp.py', 'stage11h_fcompladder.py',
            'stage7ka_median.py', 'stage9i_finealpha.py')))
    out("Tables and pairs through: " + ", ".join(
        f"{n} {sha(n)}" for n in ('stage4qd_edr3_refit.py', 'dr4_t3_read.py',
                                  'dr4_t3_loader.py')))
    out("Cells: simple 31, simple 101, BE 31, BE 101 (the paper's simple "
        "and occupation families; two population")
    out("realizations each).")
    if ALT:
        out(f"SWITCH S4QE_STRATA={STRATA}. The committed strata tables, and "
            f"the tables b2id that equal them in every bit, were made")
        out(f"with the noise term of the model's selection ceiling at "
            f"{OLDL} sigma; the term has been 2.0 sigma since 2026-10-11")
        out(f"and the full-sample fits use 2.0. The tables of tag {STRATA} "
            f"({SDIR}/stage9i_tables_t3{STRATA}_*, "
            f"{SDIR}/stage9j_tables_t3{STRATA}_*,")
        out("with their cell log-probabilities) are the same strata "
            "configuration"
            + (" with the term at 2.0 (calcs/stage4qe_strata_c20.sh)."
               if STRATA == 'c20' else " under another tag."))
        out(f"Stratified rows are given at both: {OLDL} from the tables "
            f"b2id (checks I01 to I26, the numbers of the paper), {NEWL} "
            f"from the")
        out(f"tables of tag {STRATA} (checks C01 to C06). The sections ROWS "
            f"and DETAIL give the stratified numbers of tag {STRATA}; "
            f"full-sample")
        out("rows do not depend on the strata tables and are as in "
            "data/stage4qe_reads.txt.")

    # --------------------------------------- the stored tables
    cfg = Q.config(R, 'a2c')
    cfg_i = Q.config(R, 'a2id')
    sc = cfg['options']['base']['strata']
    fc = cfg['options']['base']['full']['leak']
    fci = cfg_i['options']['base']['full']['leak']
    stored_s, stored_c, stored_i, lnpi = {}, {}, {}, {}
    ds, dc, di, same_grid = [], [], [], True
    for law, seed in RUNS:
        Ai, gi, Li = R.load_strata(sc, seed, law)
        Ap, gp, Lp = R.load_strata(R.STRATA_EDR3, seed, law)
        zi = np.load(f'data/stage9i_tables_{seed}_{law}.npz',
                     allow_pickle=True)
        same_grid &= (Ai.shape == Ap.shape and np.array_equal(gi, gp)
                      and np.array_equal(Li, Lp)
                      and np.array_equal(Li, zi['LNPI']))
        ds.append(float(np.max(np.abs(Ai - Ap))))
        stored_s[(law, seed)] = (Ai, gi, Li)
        lnpi[(law, seed)] = Li
        stored_c[(law, seed)] = np.load(fc['cube'].format(seed=seed, law=law))
        dc.append(float(np.max(np.abs(
            stored_c[(law, seed)] - real_loaders('lker90')['KC6'](seed, law)))))
        stored_i[(law, seed)] = np.load(
            fci['cube'].format(seed=seed, law=law))
        di.append(float(np.max(np.abs(stored_i[(law, seed)] - np.load(
            f'data/stage7j_cube_full_lker_{seed}_{law}.npy')))))

    out("\nIDENTITY CHECKS (the switch-off point; one line each)")
    check("I01 the stored strata tables b2id are the tables behind "
          f"{F11B}, {F11E}, {F11F}, {F11H}",
          same_grid and max(ds) == 0.0,
          "max |difference| per run " + ", ".join(f"{v:.2e}" for v in ds)
          + f"; same amplitude nodes and companion prior: {same_grid}")
    check(f"I02 the stored cube a2c is the cube behind {F12} (tag lker90)",
          max(dc) == 0.0, "max |difference| per run "
          + ", ".join(f"{v:.2e}" for v in dc))
    check("I03 the stored cube a2id is the cube the strata tables took "
          "their eccentricity cell from (tag lker)", max(di) == 0.0,
          "max |difference| per run " + ", ".join(f"{v:.2e}" for v in di))

    with tempfile.TemporaryDirectory(prefix='stage4qe_') as tmp:
        dirs = {}
        for cube in ('a2c', 'a2id'):
            dirs[cube] = os.path.join(tmp, cube)
            os.mkdir(dirs[cube])
        out('legs with the switch unset (run_leg of '
            'calcs/stage4qd_edr3_refit.py)')
        B = Q.run_leg('off', dirs['a2c'], 'a2c')
        Bi = Q.run_leg('off', dirs['a2id'], 'a2id')
        check(
            "I04 rebuild with the switch unset against the stored tables, "
            "largest |difference| in lnL",
            max(float(B['dmax']), float(B['dfull']), float(Bi['dmax']),
                float(Bi['dfull'])) <= TOL,
            f"strata tables {float(B['dmax']):.3e}, cube a2c "
            f"{float(B['dfull']):.3e}, cube a2id {float(Bi['dfull']):.3e} "
            f"(mark {TOL:g})")

        if ALT:
            # ---------------- the tables of the second tag, switch off
            sc_x = strata_cfg(Q.config(R, 'a2c'))['options']['base']['strata']
            stored_x, dceil, side, missing = {}, [], True, []
            for law, seed in RUNS:
                for spec in sc_x['tables'] + sc_x['lpp']:
                    p = R._npkey(spec, seed, law)[0]
                    if not os.path.exists(p):
                        missing.append(p)
            if missing:
                out(f"stopped: {len(missing)} file(s) of tag {STRATA} do "
                    f"not exist, the first: {missing[0]}")
                save()
                sys.exit(1)
            for law, seed in RUNS:
                Ax, gx, Lx = R.load_strata(sc_x, seed, law)
                Ap, gp, Lp = stored_s[(law, seed)]
                side &= (Ax.shape == Ap.shape and np.array_equal(gx, gp)
                         and np.array_equal(Lx, Lp))
                for sx, sp in zip(sc_x['tables'], sc['tables']):
                    zx = np.load(R._npkey(sx, seed, law)[0],
                                 allow_pickle=True)
                    zp = np.load(R._npkey(sp, seed, law)[0],
                                 allow_pickle=True)
                    side &= all(
                        k in zx.files and np.array_equal(zx[k], zp[k])
                        for k in zp.files if k not in ('STD', 'STDX', 'SYN',
                                                       'synD2'))
                stored_x[(law, seed)] = Ax
                dceil.append(float(np.max(np.abs(Ax - Ap))))
            check(f"C01 the strata tables of tag {STRATA} carry what the "
                  f"tables b2id carry beside the lnL tables (amplitude "
                  f"nodes, companion prior, noise and width nodes, "
                  f"eccentricity cell, pair histograms per quartile)", side,
                  f"equal in every value: {side}; lnL tables of tag "
                  f"{STRATA} against the tables b2id, largest |difference| "
                  f"per run " + ", ".join(f"{v:.2f}" for v in dceil)
                  + f" (measured: the size of the change of the ceiling "
                  f"term from {OLDL} to {NEWL}; not a mark)")
            dirs['alt'] = os.path.join(tmp, 'alt')
            os.mkdir(dirs['alt'])
            out(f'leg with the switch unset, strata tables of tag {STRATA}')
            Bx = run_leg(Q, 'off', dirs['alt'], 'a2c')
            check(f"C02 the strata tables rebuilt from the cell "
                  f"log-probabilities of tag {STRATA} with the switch unset "
                  f"against the tables of that run, largest |difference| "
                  f"in lnL", float(Bx['dmax']) <= TOL,
                  f"{float(Bx['dmax']):.3e} (mark {TOL:g})")

        # ------------------------------ full sample, switch off
        tape.buf = []
        ns1, ok1, tx1 = S12['do_pass']('R1', real_loaders('photow3'))
        os.chdir(ROOT)
        m0 = S12['metrics'](ns1, tx1)
        S12['m0'] = m0
        check("I05 the four full-sample readers on the older-rule cubes "
              "(photow3), text against their committed outputs", ok1,
              "; ".join(l.strip() for l in tape.buf))
        off_c = {c: B[f'CUBE_{c[0]}_{c[1]}'] for c in RUNS}
        tx_f, m_f, _ = measure(S12, tape, real_loaders('lker90'))
        tx_s, m_s, _ = measure(S12, tape, Q.shelf_loaders(R, stored_c))
        tx_b, m_b, rd_b = measure(S12, tape, Q.shelf_loaders(R, off_c))
        f12 = []
        for lab, tx in (("on the cubes it reads from disk (lker90)", tx_f),
                        ("on the stored cube a2c handed in", tx_s),
                        ("on the cube a2c rebuilt with the switch unset",
                         tx_b)):
            ok = tx == want12
            f12.append(check(
                f"I0{6 + len(f12)} the registered comparison of stage 12A "
                f"(its measurement(), readers A to D, costs, shifts, bars)"
                f" {lab}, against {F12}", ok,
                f"{len(tx)} lines identical to lines {i0 + 1} to "
                f"{len(ref12)} of the file" if ok else first_diff(tx, want12)))

        # ---------------------------------- strata, switch off
        want = dict(
            b=norm11b(rtext(F11B)),
            e=rtext(F11E).split('\n')[1:],
            f=rtext(F11F).split('\n')[1:],
            h=rtext(F11H).split('\n'))
        names = dict(b='calcs/stage11b_r1read.py (reads R1-A to R1-F, '
                       'without the archive columns)',
                     e='calcs/stage11e_paperreads.py (whole text but the '
                       'date line)',
                     f='calcs/stage11f_stratacomp.py (whole text but the '
                       'date line)',
                     h='calcs/stage11h_fcompladder.py (whole text)')
        ref_of = dict(b=F11B, e=F11E, f=F11F, h=F11H)
        states = (
            ("on the files it reads from disk", None),
            ("on the stored tables b2id handed in",
             Tables({c: stored_s[c][0] for c in RUNS})),
            ("on the tables rebuilt with the switch unset",
             Tables({c: B[f'ALL_{c[0]}_{c[1]}'] for c in RUNS})))
        XB, ok_s, k = None, True, 9
        for lab, tabs in states:
            X = strata_state(S12, tabs)
            for r in 'befh':
                got = X['text'][r] if r in 'bh' else X['text'][r][1:]
                ok = got == want[r]
                ok_s &= check(
                    f"I{k:02d} {names[r]} {lab}, against {ref_of[r]}", ok,
                    f"{len(got)} lines identical" if ok
                    else first_diff(got, want[r]))
                k += 1
            XB = X
        # the clean-strata posterior of Figure 3a and the per-quartile
        # amplitudes of Figure 2a, as data/stage9j_stdext.txt prints them
        t9j = rtext(F9J)
        pb, n9 = {}, 0
        for c in RUNS:
            kk = f'{c[0]}_{c[1]}'
            pb[c] = post9j(R, B['ALL_' + kk], B['gS_' + kk], B['LNPI_' + kk])
            n9 += (f"[{cn(c)}] " + pb[c]['line']) in t9j
            n9 += sum(f"Q{q + 1}-alone full: a_marg = {XB['B']['D'][c][q]:.3f}"
                      in t9j for q in range(4))
        check(f"I{k:02d} the lines of {F9J} that Figures 2a and 3a are "
              "drawn from (clean-strata posterior; per-quartile amplitude), "
              "from the tables rebuilt with the switch unset", n9 == 20,
              f"{n9} of 20 printed strings reproduced")
        k += 1

        CEIL = []                # measured lines, printed after the checks
        if ALT:
            # ------------- strata of the second tag, switch off
            tabs_b = Tables({c: B[f'ALL_{c[0]}_{c[1]}'] for c in RUNS})
            tabs_xb = Tables({c: Bx[f'ALL_{c[0]}_{c[1]}'] for c in RUNS})
            XSx = strata_state(S12, Tables(stored_x))
            XBx = strata_state(S12, tabs_xb)
            body = lambda X, r: (X['text'][r] if r in 'bh'    # noqa: E731
                                 else X['text'][r][1:])   # not the date line
            nt = {r: (sum(a == b for a, b in zip(body(XSx, r),
                                                 body(XBx, r))),
                      len(body(XSx, r)), len(body(XBx, r)))
                  for r in 'befh'}
            check(f"C03 the four strata readers on the stored tables of tag "
                  f"{STRATA} handed in and on the tables of the tag rebuilt "
                  f"with the switch unset: one text",
                  all(a == b == c for a, b, c in nt.values()),
                  "; ".join(f"{names[r].split(' (')[0]} {nt[r][0]} of "
                            f"{nt[r][1]} lines identical" for r in 'befh'))
            f9jx = f'{SDIR}/stage9j_stdext_t3{STRATA}.txt'
            t9jx = rtext(f9jx) if os.path.exists(f9jx) else ''
            pbx, n9x = {}, 0
            for c in RUNS:
                kk = f'{c[0]}_{c[1]}'
                pbx[c] = post9j(R, Bx['ALL_' + kk], Bx['gS_' + kk],
                                Bx['LNPI_' + kk])
                n9x += (f"[{cn(c)}] " + pbx[c]['line']) in t9jx
                n9x += sum(
                    f"Q{q + 1}-alone full: a_marg = {XBx['B']['D'][c][q]:.3f}"
                    in t9jx for q in range(4))
            check(f"C04 the lines of {f9jx} (the text the run of tag "
                  f"{STRATA} wrote itself) that Figures 2a and 3a are drawn "
                  f"from, from the tables of the tag rebuilt with the "
                  f"switch unset", n9x == 20,
                  f"{n9x} of 20 printed strings reproduced"
                  + ('' if t9jx else '; the file does not exist'))
            # the unrounded values of the two switch-off states
            XBu = strata_state(S12, tabs_b, wide=True)
            XBxu = strata_state(S12, tabs_xb, wide=True)
            # measured, in the place of a comparison with the texts of
            # October: those hold at the earlier ceiling term only
            for r in 'befh':
                got = body(XBx, r)
                CEIL.append(
                    f"  {names[r]} on the tables of tag {STRATA} rebuilt "
                    f"with the switch unset, against {ref_of[r]}: "
                    f"{sum(a == b for a, b in zip(got, want[r]))} of "
                    f"{len(want[r])} lines identical")
            n9o = sum((f"[{cn(c)}] " + pbx[c]['line']) in t9j for c in RUNS) \
                + sum(f"Q{q + 1}-alone full: a_marg = "
                      f"{XBx['B']['D'][c][q]:.3f}" in t9j
                      for c in RUNS for q in range(4))
            CEIL.append(f"  the 20 strings of {F9J} behind Figures 2a and "
                        f"3a, from the tables of tag {STRATA} rebuilt with "
                        f"the switch unset: {n9o} of 20 found")
            own9 = (('data/stage9i_finealpha.txt',
                     f'{SDIR}/stage9i_finealpha_t3{STRATA}.txt',
                     ('GATES', 'I-bars:', '==> 9I VERDICT')),
                    (F9J, f9jx, ('GATES', 'J-bars:', '==> 9J VERDICT')))
            OWN9 = [(a, b, own_lines(a, pre), own_lines(b, pre))
                    for a, b, pre in own9]

        # ------------------------------- model-side cells, switch off
        t7 = rtext(F7KA).split('\n')
        sec7 = {s_: t7[t7.index(f'== seed {s_} =='):] for s_ in (31, 101)}
        sec7[31] = sec7[31][:sec7[31].index('== seed 101 ==')]
        t11g = rtext(F11G)
        sec11g = {31: t11g.split('================= seed 101')[0],
                  101: t11g.split('================= seed 101')[1]}
        cells_old = cells7ka(S12)
        n7 = sum(any(l.startswith(cell7ka_line(tag, d) + ': R = ')
                     for l in sec7[seed])
                 for (seed, tag), d in cells_old.items())
        n11 = sum(cell11g_line(cells_old[(s_, 'newton')]) in sec11g[s_]
                  for s_ in (31, 101))
        check(f"I{k:02d} the cells at which the model side is evaluated "
              f"({F7KA}: Newton-best and best cell per family; {F11G}: "
              f"Newton-best), by the scripts' own lines on the older-rule "
              f"cubes", n7 == 6 and n11 == 2,
              f"{n7} of 6 cell lines and {n11} of 2 reproduced")
        k += 1
        ew_file = etawr9i(S12, R, lnpi)
        ew_off = etawr9i(S12, R, lnpi, kcube=lambda seed, law: Bi[
            f'CUBE_{law}_{seed}'])
        zz = {c: np.load(f'data/stage9i_tables_{c[1]}_{c[0]}.npz',
                         allow_pickle=True) for c in RUNS}
        ok_ew = all(ew_file[c][1:] == (float(zz[c]['eta']), float(zz[c]['wr']))
                    and ew_off[c] == ew_file[c] for c in RUNS)
        check(f"I{k:02d} the eccentricity cell of the strata tables (eta, "
              "near-parabolic weight), by the lines of "
              "calcs/stage9i_finealpha.py on the cube tagged lker and on "
              "the cube a2id rebuilt with the switch unset, against the "
              "values stored with the tables", ok_ew,
              "; ".join(f"{cn(c)} ({ew_off[c][1]:.2f}, {ew_off[c][2]:.2f})"
                        for c in RUNS))
        k += 1

        if not all(v for _, v in CHECKS):
            out("\nstopped: an identity check failed; the corrected tables "
                "are not read")
            save()
            sys.exit(1)

        out('legs with the switch set (T3_ROT=1)')
        A = Q.run_leg('on', dirs['a2c'], 'a2c')
        Ai_ = Q.run_leg('on', dirs['a2id'], 'a2id')
        if ALT:
            out(f'leg with the switch set, strata tables of tag {STRATA}')
            Ax = run_leg(Q, 'on', dirs['alt'], 'a2c')
    g3 = all(int(x['n']) == Q.NPAIRS and np.array_equal(B['rows'], x['rows'])
             and np.array_equal(B['strat'], x['strat'])
             and np.array_equal(B['sepbin'], x['sepbin'])
             for x in (A, Ai_, Bi))
    moved = B['cell'] != A['cell']
    check(f"I{k:02d} the legs hold the same {Q.NPAIRS} pairs (catalogue "
          "rows), each in the same quality quartile and separation bin",
          g3, f"pairs in another (velocity, angle) cell after the "
          f"correction: {int(moved.sum())}; by separation bin "
          + ", ".join(str(int(moved[B['sepbin'] == b].sum()))
                      for b in range(int(B['sepbin'].max()) + 1))
          + f"; rebuilt corrected against stored, largest |difference| in "
          f"lnL: strata {float(A['dmax']):.2f}, cube a2c "
          f"{float(A['dfull']):.2f}, cube a2id {float(Ai_['dfull']):.2f}")
    k += 1
    if not g3:
        out("\nstopped: the legs do not hold the same pairs")
        save()
        sys.exit(1)
    if ALT:
        gx = all(int(x['n']) == Q.NPAIRS and np.array_equal(y['rows'],
                                                            x['rows'])
                 and np.array_equal(y['strat'], x['strat'])
                 and np.array_equal(y['cell'], x['cell'])
                 and all(np.array_equal(y[f'CUBE_{l}_{s}'], x[f'CUBE_{l}_{s}'])
                         and np.array_equal(y[f'gS_{l}_{s}'], x[f'gS_{l}_{s}'])
                         and np.array_equal(y[f'LNPI_{l}_{s}'],
                                            x[f'LNPI_{l}_{s}'])
                         for l, s in RUNS)
                 for x, y in ((Bx, B), (Ax, A)))
        ok_x = check(
            f"C05 the legs of tag {STRATA} against the legs b2id, switch "
            f"unset and set: the same pairs in the same quartile and "
            f"(separation, velocity, angle) cell, the same cube a2c in "
            f"every bit, the same amplitude nodes and companion prior", gx,
            f"equal: {gx}; strata tables of tag {STRATA} rebuilt corrected "
            f"against stored, largest |difference| in lnL "
            f"{float(Ax['dmax']):.2f} (b2id: {float(A['dmax']):.2f})")
        if not ok_x:
            out(f"\nstopped: the legs of tag {STRATA} are not the legs b2id")
            save()
            sys.exit(1)

    # ------------------------------------------------ corrected reads
    on_c = {c: A[f'CUBE_{c[0]}_{c[1]}'] for c in RUNS}
    tx_a, m_a, rd_a = measure(S12, tape, Q.shelf_loaders(R, on_c))
    XA = strata_state(S12, Tables({c: A[f'ALL_{c[0]}_{c[1]}'] for c in RUNS}))
    pa = {c: post9j(R, A[f'ALL_{c[0]}_{c[1]}'], A[f'gS_{c[0]}_{c[1]}'],
                    A[f'LNPI_{c[0]}_{c[1]}']) for c in RUNS}
    if ALT:
        tabs_xa = Tables({c: Ax[f'ALL_{c[0]}_{c[1]}'] for c in RUNS})
        XAx = strata_state(S12, tabs_xa)
        XAxu = strata_state(S12, tabs_xa, wide=True)
        XAu = strata_state(S12, Tables(
            {c: A[f'ALL_{c[0]}_{c[1]}'] for c in RUNS}), wide=True)
        pax = {c: post9j(R, Ax[f'ALL_{c[0]}_{c[1]}'], Ax[f'gS_{c[0]}_{c[1]}'],
                         Ax[f'LNPI_{c[0]}_{c[1]}']) for c in RUNS}
    cells_b = cells7ka(S12, Q.shelf_loaders(R, off_c)['KC6'])
    cells_a = cells7ka(S12, Q.shelf_loaders(R, on_c)['KC6'])
    ew_on = etawr9i(S12, R, lnpi, kcube=lambda seed, law: Ai_[
        f'CUBE_{law}_{seed}'])

    # consistency with stage 4QD (same rebuild, readers A and C and the
    # strata combiner): its printed before -> after lines
    t4 = rtext(F4QD).split('\n')
    n4, w4 = 0, 0
    for c in RUNS:
        (ab, nb), (aa, na) = m_b['A_cell'][c], m_a['A_cell'][c]
        s1 = (f"  [{cn(c)}] a_marg {ab:.3f} -> {aa:.3f} | dN {nb:+.2f} "
              f"-> {na:+.2f}")
        s2 = f"  [{cn(c)}] " + ' | '.join(
            f"{fv:.2f}: {m_b[f'C{fv:.2f}'][c][0]:.2f}/"
            f"{m_b[f'C{fv:.2f}'][c][1]:+.1f} -> "
            f"{m_a[f'C{fv:.2f}'][c][0]:.2f}/{m_a[f'C{fv:.2f}'][c][1]:+.1f}"
            for fv in (0.10, 0.20, 0.35))
        s3 = f"  [{cn(c)}] " + ' | '.join(
            f"{q} {vb:+.2f} -> {va:+.2f}" for q, vb, va in zip(
                QN, XB['B']['A'][c][:4], XA['B']['A'][c][:4])) + \
            f" | joint {XB['B']['A'][c][4]:+.2f} -> {XA['B']['A'][c][4]:+.2f}"
        s4 = (f"  [{cn(c)}] M-DROP {XB['B']['C'][c]['DROP']:.3f} -> "
              f"{XA['B']['C'][c]['DROP']:.3f} | M-STD "
              f"{XB['B']['C'][c]['STD']:.3f} -> {XA['B']['C'][c]['STD']:.3f}")
        for s_ in (s1, s2, s3, s4):
            w4 += 1
            n4 += s_ in t4
    for l in FAMS:
        (ab, nb), (aa, na) = m_b['A_mean'][l], m_a['A_mean'][l]
        w4 += 1
        n4 += (f"  {l} seed mean: a_marg {ab:.3f} -> {aa:.3f} | dN "
               f"{nb:+.2f} -> {na:+.2f}") in t4
    check(f"I{k:02d} the numbers stage 4QD printed before -> after "
          f"({F4QD}: five-node read per cell and seed mean, pinned "
          f"fractions, per-quartile and joint drops, marginal amplitudes) "
          f"come out of this run's tables and readers", n4 == w4,
          f"{n4} of {w4} lines reproduced")
    k += 1

    # ------------------------------------------------------- the details
    mb, ma = m_b, m_a

    def mcell(key, j):
        return ({c: float(mb[key][c][j]) for c in RUNS},
                {c: float(ma[key][c][j]) for c in RUNS})

    def amb(m, j):
        """read A minus read B, per cell"""
        return {c: float(m['A_cell'][c][j]) - float(m['B_cell'][c][j])
                for c in RUNS}

    # the strata state of the sections ROWS and DETAIL: the tables b2id,
    # or with S4QE_STRATA the tables of the tag
    XBs, XAs, pbs, pas = (XBx, XAx, pbx, pax) if ALT else (XB, XA, pb, pa)
    # with S4QE_STRATA, the four states of a strata quantity: (as the
    # readers print it, unrounded) for 1.4142 off, tag off, 1.4142
    # corrected, tag corrected; evaluated when the quantity is read
    FOUR = ((XB, XBu), (XBx, XBxu), (XA, XAu), (XAx, XAxu)) if ALT else ()
    SVAL = []

    def xs(fn):
        if ALT:
            SVAL.append(([{c: fn(Xt, c) for c in RUNS} for Xt, _ in FOUR],
                         [{c: fn(Xw, c) for c in RUNS} for _, Xw in FOUR]))
        return ({c: fn(XBs, c) for c in RUNS}, {c: fn(XAs, c) for c in RUNS})

    detail('F01', 'extended noise grid (reader B), amplitude',
           *mcell('B_cell', 0), 3)
    detail('F02', 'extended noise grid, lnL over Newton',
           *mcell('B_cell', 1), 2, True)
    detail('F03', 'extended noise grid, posterior share of the top noise '
           'node 3.0', {c: float(mb['B_p30'][c]) for c in RUNS},
           {c: float(ma['B_p30'][c]) for c in RUNS}, 4)
    detail('F04', 'what the extension gives up, amplitude (five-node read '
           'minus extended read)', amb(mb, 0), amb(ma, 0), 3, True)
    detail('F05', 'what the extension gives up, lnL', amb(mb, 1),
           amb(ma, 1), 2, True)
    detail('F06', 'physical envelope (reader D, noise factor at most 1.8), '
           'amplitude', *mcell('D_cell', 0), 3)
    detail('F07', 'physical envelope, lnL over Newton', *mcell('D_cell', 1),
           2, True)
    for key, lab in (('PROF6', 'six-node noise grid'),
                     ('PROF5', 'five-node noise grid')):
        for j, fv in ((1, '0.10'), (3, '0.35')):
            detail(f"F{8 + len([x for x in DKEYS if x >= 'F08']):02d}",
                   f"kinematics cost of pinning the companion fraction at "
                   f"{fv}, {lab}", *mcell(key, j), 2)
    kwi = [float(v) for v in mb['A_grid']['kw']]
    assert kwi[0] == 0.7
    detail('F12', 'five-node read (reader A), posterior of the wobble '
           'scale factor on its lowest node 0.7',
           {c: float(mb['A_post'][c]['kw'][0]) for c in RUNS},
           {c: float(ma['A_post'][c]['kw'][0]) for c in RUNS}, 3)
    detail('F13', 'five-node read, amplitude (on record in stage 4QD)',
           *mcell('A_cell', 0), 3)
    detail('F14', 'five-node read, lnL over Newton (on record in stage '
           '4QD)', *mcell('A_cell', 1), 2, True)
    for nd_ in NODES:
        detail(f"S{1 + NODES.index(nd_):02d}",
               f"clean strata Q1-Q3 at the companion node {nd_}, "
               f"lnZ(0.5) - lnZ(0)", *xs(lambda X, c: X['H'][c][nd_][0]),
               2, True)
    for nd_ in NODES:
        detail(f"S{7 + NODES.index(nd_):02d}",
               f"clean strata Q1-Q3 at the companion node {nd_}, "
               f"marginal amplitude", *xs(lambda X, c: X['H'][c][nd_][1]),
               2)
    detail('S13', 'all strata, lnZ(0.5) - lnZ(0), shared companion rate',
           *xs(lambda X, c: X['B']['B'][c][0]), 2, True)
    detail('S14', 'all strata, lnZ(0.5) - lnZ(0), independent rates',
           *xs(lambda X, c: X['B']['B'][c][1]), 2, True)
    for q in range(4):
        detail(f"S{15 + q}", f"{QN[q]} alone, marginal amplitude (Table 3, "
               f"Figure 2a)", *xs(lambda X, c: X['B']['D'][c][q]), 3)
    for q in range(4):
        detail(f"S{19 + q}", f"{QN[q]}, posterior share of zero per-system "
               f"width", *xs(lambda X, c: X['E2'][c][q][0][0]), 2)
    for q in range(4):
        detail(f"S{23 + q}", f"{QN[q]}, width node with the largest "
               f"posterior", *xs(lambda X, c: X['E2'][c][q][1]), 1)
    for q in range(4):
        detail(f"S{27 + q}", f"{QN[q]}, mean of the noise posterior "
               f"E[f_pm]", *xs(lambda X, c: X['E3'][c][q]), 2)
    detail('S31', 'clean strata under the envelope, marginal amplitude',
           *xs(lambda X, c: X['E4'][c]['env'][0]), 3)
    detail('S32', 'clean strata under the envelope, lnZ(0.5) - lnZ(0)',
           *xs(lambda X, c: X['E4'][c]['env'][2]), 1, True)
    detail('S33', 'clean strata, envelope minus full noise axis, marginal '
           'amplitude', *xs(lambda X, c: X['E4'][c]['env'][0]
                            - X['E4'][c]['full'][0]), 3, True)
    for q in range(4):
        detail(f"S{34 + q}", f"{QN[q]}, companion node with the largest "
               f"profile likelihood", *xs(lambda X, c: X['F1'][c][q][0]), 2)
    for q in range(3):
        detail(f"S{38 + q}", f"{QN[q]}, cost of a model without companions "
               f"(lnL below the stratum's best)",
               *xs(lambda X, c: -X['F1'][c][q][1][0]), 1)
    detail('S41', 'Q4, lnL of the node 0.50 below the node 0.70',
           *xs(lambda X, c: X['F1'][c][3][1][5] - X['F1'][c][3][1][4]), 1)
    detail('S42', 'gain of one companion rate per stratum over a shared '
           'rate (profiled)', *xs(lambda X, c: X['F3'][c]), 1, True)
    for j, lab in enumerate(('shared rate', 'independent rates, measured '
                             'prior', 'independent rates, flat prior')):
        detail(f"S{43 + j}", f"all strata, marginal amplitude, {lab}",
               *xs(lambda X, c: X['F2'][c]['STD'][j]), 3)
    for j, lab in enumerate(('shared rate', 'independent rates, measured '
                             'prior', 'independent rates, flat prior')):
        detail(f"S{46 + j}", f"clean strata, marginal amplitude, {lab}",
               *xs(lambda X, c: X['F2'][c]['DROP'][j]), 3)
    detail('S49', 'clean strata, posterior share of zero amplitude '
           '(Figure 3a)', {c: float(pbs[c]['w'][0]) for c in RUNS},
           {c: float(pas[c]['w'][0]) for c in RUNS}, 3)
    KDET, KKEYS, UNR = {}, [], {}
    if ALT:
        # quantities behind the rows that were on record from stage 4QD
        detail('S50', 'clean strata Q1-Q3 jointly, lnZ(0.5) - lnZ(0), '
               'shared companion rate',
               *xs(lambda X, c: X['B']['A'][c][4]), 2, True)
        detail('S51', 'clean strata, marginal amplitude (the read of '
               'calcs/stage11b_r1read.py)',
               *xs(lambda X, c: X['B']['C'][c]['DROP']), 3)
        for q in range(4):
            detail(f"S{52 + q}", f"{QN[q]} alone, lnZ(0.5) - lnZ(0)",
                   *xs(lambda X, c: X['B']['A'][c][q]), 2, True)
        # per quantity: the ceiling term with the correction off, and the
        # unrounded values of the four states
        skeys = [k_ for k_ in DKEYS if k_[0] == 'S' and k_ != 'S49']
        assert len(skeys) == len(SVAL), (len(skeys), len(SVAL))
        dev, ndev = 0.0, 0
        for key, (vt, vw) in zip(skeys, SVAL):
            d = DET[key]
            detail('K' + key[1:], d['title'], vt[0], vt[1], d['nd'],
                   d['sign'], store=(KDET, KKEYS))
            UNR[key] = {c: [vw[j][c] for j in range(4)] for c in RUNS}
            for c in RUNS:
                for j in range(4):
                    ndev += 1
                    dev = max(dev, abs(vw[j][c] - vt[j][c])
                              * 10.0 ** d['nd'])
        detail('K49', DET['S49']['title'],
               {c: float(pb[c]['w'][0]) for c in RUNS},
               {c: float(pbx[c]['w'][0]) for c in RUNS}, 3,
               store=(KDET, KKEYS))
        UNR['S49'] = {c: [float(p_[c]['w'][0]) for p_ in (pb, pbx, pa, pax)]
                      for c in RUNS}
        check("C06 the unrounded values (the readers run a second time "
              "with their number formats widened to twelve decimals) "
              "against the digits the readers print, four states, in units "
              "of the last printed digit (a single value can differ by 0.5, "
              "a difference of two printed values by 1)",
              dev <= 1.0 + 1e-6, f"{ndev} values, largest deviation "
              f"{dev:.3f}")

    # --------------------------------------------------------- the rows
    def lst(X, fn):
        return [fn(X, c) for c in RUNS]

    def f_lad(X, node, nlo, nhi, want=-1):
        return absr(lst(X, lambda X, c: X['H'][c][node][0]), 2, nlo, nhi,
                    want)

    def f_lada(X, node):
        return prange(lst(X, lambda X, c: X['H'][c][node][1]), 2, 2)

    def f_p44(X):
        return (f"{f_lad(X, '0.10', 1, 0)} at 0.10; "
                f"{f_lad(X, '0.20', 0, 0)} at 0.20; "
                f"{f_lad(X, '0.35', 0, 0)} at 0.35; no companions: "
                f"amplitude {f_lada(X, '0.00')}")

    def f_p42(X):
        v = [x for c in RUNS for x in X['B']['B'][c]]
        return (f"{absr(v, 2, 0, 0, -1, ' to ')}; negative in "
                f"{sum(x < 0 for x in v)} of 8")

    def f_tab3a(X):
        r = [prange([X['B']['D'][c][q] for c in RUNS], 3, 2)
             for q in range(4)]
        return "; ".join(f"{QN[q]} {r[q]}" for q in range(4))

    def f_width(X):
        return "; ".join(
            f"{QN[q]} " + prange(lst(X, lambda X, c: X['E2'][c][q][1]), 1, 2)
            for q in range(4))

    def f_width17(X):
        v = [X['E2'][c][q][1] for c in RUNS for q in range(3)]
        return (f"Q1 to Q3 {prange(v, 1, 2)}; Q4 "
                + prange(lst(X, lambda X, c: X['E2'][c][3][1]), 1, 2))

    def f_fpm(X):
        v = [x for c in RUNS for x in X['E3'][c]]
        return (f"{prange(v, 2, 2)}; cleanest quartile "
                + prange(lst(X, lambda X, c: X['E3'][c][0]), 2, 2))

    def f_fpm23(X):
        v = [x for c in RUNS for x in X['E3'][c]]
        n = sum(2.0 <= x <= 3.0 for x in v)
        return f"{n} of 16 per-quartile means between 2 and 3 " \
               f"({prange(v, 2, 2)})"

    def f_env(X):
        d = lst(X, lambda X, c: X['E4'][c]['env'][0] - X['E4'][c]['full'][0])
        return (f"amplitudes move by at most "
                f"{hup(max(abs(x) for x in d), 3, 2)}; exclusion "
                + absr(lst(X, lambda X, c: X['E4'][c]['env'][2]), 1, 0))

    def f_env61(X):
        return (prange(lst(X, lambda X, c: X['E4'][c]['env'][0]), 3, 2)
                + "; " + absr(lst(X, lambda X, c: X['E4'][c]['env'][2]),
                              1, 0))

    def f_best(X, nd):
        return prange([X['F1'][c][q][0] for c in RUNS for q in range(3)],
                      2, nd)

    def f_p52(X):
        c0 = [-X['F1'][c][q][1][0] for c in RUNS for q in range(3)]
        b4 = lst(X, lambda X, c: X['F1'][c][3][0])
        r5 = lst(X, lambda X, c: X['F1'][c][3][1][5] - X['F1'][c][3][1][4])
        return (f"Q1 to Q3 best rate {f_best(X, 2)}; no companions costs "
                f"them {prange(c0, 1, 0, sep=' to ')}; Q4 best rate "
                f"{prange(b4, 2, 2)}, 0.50 within "
                f"{prange(r5, 1, 1)}; gain "
                + prange(lst(X, lambda X, c: X['F3'][c]), 1, 0))

    def f_p53(X):
        r = [prange(lst(X, lambda X, c: X['F2'][c]['STD'][j]), 3, 2)
             for j in range(3)]
        mx = max(x for c in RUNS for x in X['F2'][c]['STD'])
        return (f"shared {r[0]}; independent {r[1]}; flat {r[2]}; below "
                f"0.16: {'yes' if mx < 0.16 else 'NO'} (largest {mx:.3f})")

    # full sample
    def f_ext(m):
        a = [float(m['B_cell'][c][0]) for c in RUNS]
        d = [float(m['B_cell'][c][1]) for c in RUNS]
        z = [cn(c) for c in RUNS if m['B_cell'][c][0] == 0.0]
        return (f"{prange(a, 3, 2)} at {prange(d, 2, 1, sep=' to ', sign=True)}; "
                f"exactly zero: {', '.join(z) if z else 'no cell'}")

    def f_ext57(m):
        return (prange([float(m['B_cell'][c][0]) for c in RUNS], 3, 2) + "; "
                + prange([float(m['B_cell'][c][1]) for c in RUNS], 2, 1,
                         sep=' to ', sign=True))

    def f_ext90(m):
        return prange([float(m['B_cell'][c][0]) for c in RUNS], 3, 1)

    def f_top(m):
        return f"{sum(float(m['B_p30'][c]) > 0.5 for c in RUNS)} of 4"

    def f_share(m):
        p = [100*float(m['B_p30'][c]) for c in RUNS]
        hi = [x for x in p if x > 50]
        lo = [x for x in p if x <= 50]
        s = (f"{prange(hi, 2, 1)}% in {len(hi)} of 4" if hi
             else "no cell above 50%")
        if lo:
            s += "; " + ", ".join(f"{hup(x, 2, 0)}%" for x in lo) + \
                 (" in the fourth" if len(lo) == 1 else " in the others")
        return s

    def f_cede(m):
        da, dd = amb(m, 0), amb(m, 1)
        fa = [np.mean([da[c] for c in RUNS if c[0] == l]) for l in FAMS]
        fd = [np.mean([dd[c] for c in RUNS if c[0] == l]) for l in FAMS]
        return (f"{prange(fd, 2, 0)} units and {prange(fa, 3, 1)} of the "
                f"amplitude (two-realization means)")

    def f_kw(m):
        nodes = [S12['node'](m, c, 'kw') for c in RUNS]
        p = [float(m['A_post'][c]['kw'][0]) for c in RUNS if c[1] == 31]
        return (f"{hup(p[0], 3, 2)} and {hup(p[1], 3, 2)} on 0.7 (simple "
                f"31, BE 31); node with the largest posterior per cell: "
                + ", ".join(f"{v:g}" for v, _ in nodes))

    def f_span(m):
        return hup(max(m['A_span'].values()), 3, 3)

    def f_cost(m):
        return (prange([m['PROF6'][c][1] for c in RUNS], 2, 0)
                + " at 0.10; "
                + prange([m['PROF6'][c][3] for c in RUNS], 2, 0)
                + " at 0.35")

    def f_class(m):
        cls = ('ambiguous' if m['A_class'].startswith('AMBIGUOUS-CARRIED')
               else m['A_class'])
        amp = all(m['A_mean'][l][0] >= S12['THR_A'] for l in FAMS)
        lik = all(m['A_mean'][l][1] < S12['THR_DN'] for l in FAMS)
        return (f"{cls} (amplitude condition "
                f"{'met' if amp else 'NOT met'}, likelihood condition "
                f"{'not met' if lik else 'MET'})")

    def crossing(m):
        return [c for c in RUNS if m['D_cell'][c][0] >= S12['THR_A']
                and m['D_cell'][c][1] >= S12['THR_DN']]

    def f_envf(m):
        a = [float(m['D_cell'][c][0]) for c in RUNS]
        d = [float(m['D_cell'][c][1]) for c in RUNS]
        x = m['D_cell'][('simple', 101)]
        fm = [float(np.mean([m['D_cell'][c][1] for c in RUNS if c[0] == l]))
              for l in FAMS]
        cr = crossing(m)
        return (f"{prange(a, 3, 2)} at {prange(d, 2, 0, sep=' to ', sign=True)}; "
                f"simple 101: {hup(x[0], 3, 2)} at {hup(x[1], 2, 1, True)}; "
                f"cells meeting both conditions (amplitude at least 0.5, "
                f"lnL at least +25): "
                f"{', '.join(cn(c) for c in cr) if cr else 'none'}; "
                f"two-realization means {hup(fm[0], 6, 1, True)} and "
                f"{hup(fm[1], 6, 1, True)}")

    def f_env55(m):
        return (prange([float(m['D_cell'][c][0]) for c in RUNS], 3, 2)
                + "; " + prange([float(m['D_cell'][c][1]) for c in RUNS],
                                2, 0, sep=' to ', sign=True))

    def f_ratio(m):
        v = [m[key][c][j] / m0[key][c][j] for key in ('PROF6', 'PROF5')
             for j in (1, 3) for c in RUNS]
        return prange(v, 2, 2, sep=' to ')

    def f_p95(m, mixed=False):
        return "; ".join([
            f_env55(m).split(';')[0],
            f_envf(m).split('simple 101: ')[1].split(';')[0],
            f_envf(m).split('two-realization means ')[1],
            f_cost(m).replace(' at 0.10; ', ' and ').replace(' at 0.35', ''),
            f_span(m), f_share(m).split(' in ')[0],
            f_ext57(m).split(';')[0],
            'pin costs over their older-rule values ' + (
                f"NOT AVAILABLE (the older side is uncorrected; the "
                f"mixture reads {f_ratio(m)})" if mixed else f_ratio(m))])

    ROWS = []

    def row(pid, line, printed, fn, pair, keys, note='', fn_cor=None):
        rep, cor = fn(pair[0]), (fn_cor or fn)(pair[1])
        r = dict(id=pid, line=line, printed=printed, rep=rep,
                 cor=cor, keys=keys, note=note, ok=(rep == printed))
        if ALT and pair is not MX:
            # a row that rests on the strata tables: the columns of the
            # tag. Correction off and the route of the paper as above;
            # the corrected value rounded once from the unrounded one,
            # and the unrounded one beside it
            off, on, onu = ((XBx, XAx, XAxu) if pair is SX else
                            ((mb, XBx), (ma, XAx), (ma, XAxu)))
            r['off_x'], r['two_x'] = fn(off), fn(on)
            try:
                MODE[0] = 'once'
                r['cor_x'] = fn(onu)
                MODE[0] = 'raw'
                r['raw_x'] = fn(onu)
            finally:
                MODE[0] = 'paper'
        ROWS.append(r)

    def f_p02(X):
        return prange(lst(X, lambda X, c: X['B']['C'][c]['DROP']), 3, 2)

    def f_p03(X):
        return absr(lst(X, lambda X, c: X['B']['A'][c][4]), 2, 0)

    def weakest(X):
        return max((X['B']['A'][c][q], c, q) for c in RUNS for q in range(3))

    def f_p45(X):
        v, c, q = weakest(X)
        return (f"{hup(-v, 2, 1)} ({cn(c)}, {QN[q]})" if v < 0 else
                f"NOT NEGATIVE: {v:+.2f} ({cn(c)}, {QN[q]})")

    SX, MX = (XB, XA), (mb, ma)
    lad10 = ['S02', 'S08']
    if ALT:
        row('P02', 'L11', '0.00-0.04', f_p02, SX, ['S51'],
            'abstract: the marginal amplitude of the clean strata; on '
            'record from stage 4QD at 1.4142; inherited by P41 (L147), P54 '
            '(L164), P60 (L175), P66 (L188), P90 (L284)')
        row('P03', 'L11', '13-34', f_p03, SX, ['S50'],
            'abstract: the exclusion of amplitude 0.5 on the clean strata; '
            'on record from stage 4QD at 1.4142; inherited by P10 (L21), '
            'P43 (L147), P54 (L164), P60 (L175), P66 (L188), P85 (L264), '
            'P90 (L284)')
    row('P04', 'L11', '2.6-20', lambda X: f_lad(X, '0.10', 1, 0), SX, ['S02'],
        'abstract; as P44')
    row('P09', 'L11', '3 of 4; 16 of 16 per-quartile means between 2 and 3 '
        '(2.45-2.98)', lambda p: f"{f_top(p[0])}; {f_fpm23(p[1])}",
        ((mb, XB), (ma, XA)), ['F03', 'S27', 'S28', 'S29', 'S30'],
        'abstract: the edge demand and "two to three times formal"; as '
        'P16 and P22')
    row('P16', 'L65', '3 of 4', f_top, MX, ['F03'],
        'Table 2: cells with more than half of the posterior on the top '
        'noise node')
    row('P17', 'L66', 'Q1 to Q3 0.00-0.10; Q4 0.10', f_width17, SX,
        ['S23', 'S24', 'S25', 'S26'],
        'Table 2: the width node with the largest posterior per quartile; '
        'the pooled part is on record in stage 4QD')
    row('P22', 'L93', '2.45-2.98; cleanest quartile 2.96-2.98', f_fpm, SX,
        ['S27', 'S28', 'S29', 'S30'])
    row('P23', 'L93', '98.6-99.7% in 3 of 4; 3% in the fourth', f_share, MX,
        ['F03'], 'the leakage-rule sentence; the older-rule sentence '
        '(98.6-99.8%, 5%) needs the GPU')
    row('P24', 'L99', '4-7 units and 0.2-0.3 of the amplitude '
        '(two-realization means); 98.6-99.7% in 3 of 4',
        lambda m: f"{f_cede(m)}; {f_share(m).split(';')[0]}", MX,
        ['F04', 'F05', 'F03'], 'the leakage-rule values; the older-rule '
        'values (5-7 units, 98.6-99.8%) need the GPU')
    row('P26', 'L101-105', 'Q1 0.05-0.21; Q2 0.02-0.12; Q3 0.11-0.21; Q4 '
        '0.68-0.89', f_tab3a, SX, ['S15', 'S16', 'S17', 'S18'],
        'Figure 2a (the figure is not redrawn here); panel b needs the GPU')
    row('P31', 'L137', '0.55 and 0.57 on 0.7 (simple 31, BE 31); node with '
        'the largest posterior per cell: 0.7, 1, 0.7, 1', f_kw, MX, ['F12'],
        'the wobble scale factor; grid 0.7, 1, 1.4')
    row('P32', 'L139', '0.003', f_span, MX, [],
        'largest change of the two-realization mean amplitude over the '
        'scan of the prior anchor; the older-rule 0.013 needs the GPU')
    row('P34', 'L139', '17-24 at 0.10; 28-35 at 0.35', f_cost, MX,
        ['F08', 'F09'], 'six-node noise grid; the older-rule 16-24 and '
        '31-37 need the GPU')
    row('P36', 'L139', 'ambiguous (amplitude condition met, likelihood '
        'condition not met)', f_class, MX, ['F13', 'F14'],
        "reader A's own classification, on the two-realization means")
    row('P37', 'L139', '0.00-0.64 at +0.0 to +6.7; exactly zero: simple 31',
        f_ext, MX, ['F01', 'F02'], 'reader B itself; the older-rule '
        '0.00-0.51 at +0.0 to +7.7 needs the GPU')
    row('P38', 'L139', '0.65-0.78 at +17 to +26; simple 101: 0.66 at +25.7; '
        'cells meeting both conditions (amplitude at least 0.5, lnL at '
        'least +25): simple 101; two-realization means +21.3 and +20.7',
        f_envf, MX, ['F06', 'F07'],
        'the older-rule 0.54-0.80 at +12 to +21 needs the GPU')
    row('P40', 'L147', 'Q1 0.05-0.21; Q2 0.02-0.12; Q3 0.11-0.21; Q4 '
        '0.68-0.89', f_tab3a, SX, ['S15', 'S16', 'S17', 'S18'])
    row('P42', 'L147', '4 to 27; negative in 8 of 8', f_p42, SX,
        ['S13', 'S14'])
    row('P44', 'L147', '2.6-20 at 0.10; 21-44 at 0.20; 35-67 at 0.35; no '
        'companions: amplitude 0.84-1.10', f_p44, SX,
        ['S02', 'S03', 'S04', 'S07'])
    if ALT:
        row('P45', 'L147', '1.1 (BE 31, Q1)', f_p45, SX,
            ['S52', 'S53', 'S54'],
            'the weakest clean stratum: the smallest exclusion of '
            'amplitude 0.5 among Q1 to Q3 over the four cells, with its '
            'cell and quartile; on record from stage 4QD at 1.4142')
    row('P46', 'L147', '16 of 16 per-quartile means between 2 and 3 '
        '(2.45-2.98)', f_fpm23, SX, ['S27', 'S28', 'S29', 'S30'], 'as P22')
    row('P47', 'L153-156', 'Q1 0.05-0.21; Q2 0.02-0.12; Q3 0.11-0.21; Q4 '
        '0.68-0.89', f_tab3a, SX, ['S15', 'S16', 'S17', 'S18'],
        'Table 3, column 2; as P40')
    row('P48', 'L153-156', 'Q1 0.00; Q2 0.00-0.10; Q3 0.00; Q4 0.10',
        f_width, SX, ['S23', 'S24', 'S25', 'S26', 'S19', 'S20', 'S21',
                      'S22'], 'Table 3, column 3')
    row('P51', 'L160', 'amplitudes move by at most 0.04; exclusion 16-34',
        f_env, SX, ['S31', 'S32', 'S33'])
    row('P52', 'L162', 'Q1 to Q3 best rate 0.10-0.20; no companions costs '
        'them 24 to 36; Q4 best rate 0.70, 0.50 within 5.5-9.4; gain '
        '93-109', f_p52, SX, ['S34', 'S35', 'S36', 'S37', 'S38', 'S39',
                              'S40', 'S41', 'S42'])
    row('P53', 'L162', 'shared 0.07-0.12; independent 0.09-0.15; flat '
        '0.00-0.12; below 0.16: yes (largest 0.154)', f_p53, SX,
        ['S43', 'S44', 'S45'], 'the shared-rate value is on record in '
        'stage 4QD')
    row('P54', 'L164', '0.10-0.20', lambda X: f_best(X, 2), SX,
        ['S34', 'S35', 'S36'], 'the third number of the row; as P52')
    row('P55', 'L170', '0.65-0.78; +17 to +26', f_env55, MX, ['F06', 'F07'],
        'Table 4, row 1; as P38')
    row('P57', 'L172', '0.00-0.64; +0.0 to +6.7', f_ext57, MX,
        ['F01', 'F02'], 'Table 4, row 3; as P37')
    if ALT:
        row('P60', 'L175', '0.00-0.04; 13-34',
            lambda X: f"{f_p02(X)}; {f_p03(X)}", SX, ['S51', 'S50'],
            'Table 4, row 6; as P02 and P03')
    row('P61', 'L176', '0.00-0.04; 16-34', f_env61, SX, ['S31', 'S32'],
        'Table 4, row 7; as P51')
    row('P62', 'L177', '0.03-0.17; 2.6-20',
        lambda X: f"{f_lada(X, '0.10')}; {f_lad(X, '0.10', 1, 0)}", SX,
        lad10, 'Table 4, row 8; as P44')
    row('P63', 'L178', '0.00; 35-67',
        lambda X: f"{f_lada(X, '0.35')}; {f_lad(X, '0.35', 0, 0)}", SX,
        ['S04', 'S10'], 'Table 4, row 9; as P44')
    row('P64', 'L179', '0.84-1.10; 4.6-12.9',
        lambda X: f"{f_lada(X, '0.00')}; {f_lad(X, '0.00', 1, 1, +1)}", SX,
        ['S01', 'S07'], 'Table 4, row 10; as P44')
    row('P65', 'L182-186', '0.00-0.64',
        lambda m: prange([float(m['B_cell'][c][0]) for c in RUNS], 3, 2),
        MX, ['F01', 'S49'], 'Figure 3: the caption number of the extended '
        'grid (as P37); panel a is the clean-strata posterior, given in '
        'the detail S49 and below; the figure is not redrawn here; panel '
        'b is drawn under the older rule and needs the GPU')
    row('P83', 'L248, 250', '16 of 16 per-quartile means between 2 and 3 '
        '(2.45-2.98); 98.6-99.7% in 3 of 4',
        lambda p: f"{f_fpm23(p[1])}; {f_share(p[0]).split(';')[0]}",
        ((mb, XB), (ma, XA)), ['S27', 'S28', 'S29', 'S30', 'F03'],
        'as P22 and P23; the older-rule 98.6-99.8% needs the GPU')
    row('P85', 'L264', '16 of 16 per-quartile means between 2 and 3 '
        '(2.45-2.98)', f_fpm23, SX, ['S27', 'S28', 'S29', 'S30'],
        '"two to three times formal"; as P22; the other numbers of the '
        'sentence are on record or not of this stage')
    row('P87', 'L280', '16 of 16 per-quartile means between 2 and 3 '
        '(2.45-2.98); 3 of 4',
        lambda p: f"{f_fpm23(p[1])}; {f_top(p[0])}",
        ((mb, XB), (ma, XA)), ['S27', 'S28', 'S29', 'S30', 'F03'],
        'conclusion 1; as P16 and P22')
    row('P88', 'L281', '0.1-0.2', lambda X: f_best(X, 1), SX,
        ['S34', 'S35', 'S36'], 'conclusion 2; as P52')
    row('P90', 'L284', '0.0-0.6', f_ext90, MX, ['F01'],
        'conclusion 5: the extended-grid range; as P37; its other '
        'leakage-rule numbers are on record in stage 4QD')
    row('P95', 'L310', '0.65-0.78; 0.66 at +25.7; +21.3 and +20.7; 17-24 '
        'and 28-35; 0.003; 98.6-99.7%; 0.00-0.64; pin costs over their '
        'older-rule values 0.77 to 1.07',
        f_p95, MX, ['F06', 'F07', 'F08', 'F09', 'F03', 'F01'],
        'Appendix A, correction 25, the leakage side; the last item '
        'divides by older-rule costs, which exist on uncorrected '
        'velocities only; every older-rule number of the entry needs the '
        'GPU', fn_cor=lambda m: f_p95(m, mixed=True))

    nrep = sum(r['ok'] for r in ROWS)
    check(f"I{k:02d} rows whose printed number is reproduced with the "
          f"switch off, in the paper's rounding (the stored output's digits "
          f"rounded half up)", nrep == len(ROWS), f"{nrep} of {len(ROWS)}"
          + ('' if nrep == len(ROWS) else '; not reproduced: ' + ', '.join(
              r['id'] for r in ROWS if not r['ok'])))
    k += 1
    if ALT:
        out(f"\nTHE CEILING TERM WITH THE CORRECTION OFF: {OLDL} (tables "
            f"b2id) AGAINST {NEWL} (tables of tag {STRATA}). Measured, not "
            f"checked: the")
        out("texts of October hold at the earlier term only, so no read of "
            "the tag is compared with them as an identity. Row by")
        out("row: the third and fourth columns of the stratified rows "
            "below; cell by cell: the section CEILING.")
        for s_ in CEIL:
            out(s_)
        for a_, b_, la, lb in OWN9:
            out(f"  the fit's own lines of gates and labels, {a_} -> {b_}: "
                + (" / ".join(la) if la else "none found") + " -> "
                + ("the file does not exist" if lb is None
                   else " / ".join(lb) if lb else "none found"))
        out(f"\nROWS (ID | line in the paper | as printed, in plain "
            f"characters | then, for a row that rests on the strata tables,")
        out(f"five columns: {OLDL} with the correction off [reproduced or "
            f"not] | {NEWL} with the correction off | {OLDL} corrected |")
        out(f"{NEWL} corrected, THE VALUE FOR THE PAPER | the same with "
            f"unrounded values; for a full-sample row: switch off |")
        out("corrected, as in data/stage4qe_reads.txt | the shift of the "
            "correction set against the difference between the two")
        out(f"realizations, for a stratified row on the tables of tag "
            f"{STRATA}; the keys in brackets point to the per-cell lines of "
            f"the")
        out(f"sections DETAIL, CEILING and UNROUNDED. Rounding: every "
            f"column but '{NEWL} corrected' follows the route of the paper")
        out("(the reader's printed digits rounded half up), so that it can "
            f"be set against the print; '{NEWL} corrected' is the")
        out("unrounded value rounded half up once; the section ROUNDING "
            "lists where the two routes differ.)")
    else:
        out("\nROWS (ID | line in the paper | as printed, in plain "
            "characters | reproduced with the switch off | corrected | the")
        out("shift set against the difference between the two realizations; "
            "the keys in brackets point to the per-cell lines")
        out("of the section DETAIL)")
    for r in ROWS:
        if 'off_x' in r:
            wh = 'WITHHELD (the printed number is not reproduced)'
            out(f"{r['id']} | {r['line']} | printed: {r['printed']} | "
                f"{OLDL}, correction off: {r['rep']} "
                f"[{'reproduced' if r['ok'] else 'NOT REPRODUCED'}] | "
                f"{NEWL}, correction off: {r['off_x']} | {OLDL}, corrected: "
                f"{r['cor'] if r['ok'] else wh} | {NEWL}, corrected: "
                f"{r['cor_x'] if r['ok'] else wh} | unrounded ({NEWL}, "
                f"corrected): {r['raw_x'] if r['ok'] else wh} | "
                f"{spread_of(r['keys'])}"
                + (f" | {r['note']}" if r['note'] else ''))
            continue
        out(f"{r['id']} | {r['line']} | printed: {r['printed']} | switch "
            f"off: {r['rep']} "
            f"[{'reproduced' if r['ok'] else 'NOT REPRODUCED'}] | corrected:"
            f" {r['cor'] if r['ok'] else 'WITHHELD (the printed number is not reproduced)'}"
            f" | {spread_of(r['keys'])}"
            + (f" | {r['note']}" if r['note'] else ''))

    if ALT:
        out(f"\nROUNDING. Stratified rows whose value for the paper "
            f"({NEWL}, corrected; the unrounded value rounded once) differs "
            f"from")
        out("what the route of the paper would give (the reader's printed "
            "digits rounded half up):")
        fl = [r for r in ROWS if 'off_x' in r and r['ok']
              and r['cor_x'] != r['two_x']]
        for r in fl:
            out(f"  {r['id']}: rounded once: {r['cor_x']} | by the route of "
                f"the paper: {r['two_x']}")
        if not fl:
            out("  none")

        # ---- statements whose wording could be touched
        def per_cell(fn):
            return ", ".join(fn(c) for c in RUNS)

        def lab11b(X):
            hit = [l for l in X['text']['b'] if l.startswith('  B1 MAP CELL:')]
            return hit[0].strip().split(' -- ')[0] if len(hit) == 1 \
                else 'LINE NOT FOUND'

        def by_q(X, key, nd):
            return "; ".join(
                f"{QN[q]} " + "/".join(f"{X[key][c][q][1 if key == 'E2' else 0]:.{nd}f}"
                                       for c in RUNS) for q in range(4))

        STM = [
            ("clean strata, amplitude node with the largest posterior, per "
             "cell (Figure 3a, P65)",
             lambda X, p: per_cell(lambda c: re.search(
                 r"peak a = ([\d.]+)", p[c]['line']).group(1))),
            ("clean strata, cells in which amplitude 0.5 is disfavoured "
             "(lnZ(0.5) - lnZ(0) negative; P03)",
             lambda X, p: f"{sum(X['B']['A'][c][4] < 0 for c in RUNS)} of 4"),
            ("clean strata one by one, the reader's own label "
             "(calcs/stage11b_r1read.py, block R1-A; its bar is -5 in every "
             "stratum and cell)", lambda X, p: lab11b(X)),
            ("the weakest clean stratum, its cell and quartile (P45)",
             lambda X, p: f"{cn(weakest(X)[1])}, {QN[weakest(X)[2]]}"),
            ("all strata, shared and independent rates, 'negative in every "
             "family, realization and convention' (P42)",
             lambda X, p: f_p42(X).split('; ')[-1]),
            ("ladder over the companion nodes, cells with a negative "
             "lnZ(0.5) - lnZ(0) at 0.10 / 0.20 / 0.35 and with a positive "
             "one without companions (P44, P62 to P64)",
             lambda X, p: " / ".join(
                 str(sum(X['H'][c][nd_][0] < 0 for c in RUNS))
                 for nd_ in ('0.10', '0.20', '0.35')) + " of 4, and "
             + f"{sum(X['H'][c]['0.00'][0] > 0 for c in RUNS)} of 4"),
            ("per-quartile means of the noise factor between 2 and 3, 'two "
             "to three times formal' (P09, P46, P83, P85, P87)",
             lambda X, p: f_fpm23(X).split(' per-quartile')[0]),
            ("width node with the largest posterior, per quartile over the "
             "four cells (P17, P48)", lambda X, p: by_q(X, 'E2', 1)),
            ("companion node with the largest profile likelihood, per "
             "quartile over the four cells (P52, P54, P88)",
             lambda X, p: by_q(X, 'F1', 2)),
            ("all-strata amplitude 'stays below 0.16' under the three "
             "conventions (P53)",
             lambda X, p: f_p53(X).split('below 0.16: ')[1]),
            ("clean strata under the envelope, cells in which amplitude 0.5 "
             "is disfavoured (P51, P61)",
             lambda X, p: f"{sum(X['E4'][c]['env'][2] < 0 for c in RUNS)} "
                          f"of 4"),
        ]
        out(f"\nSTATEMENTS whose wording could be touched (labels, leading "
            f"nodes, the thresholds the paper states), in the four states.")
        out(f"'The print' is the state of draft 0.21 ({OLDL}, correction "
            f"off); 'the value for the paper' is {NEWL}, corrected.")
        st4 = ((XB, pb), (XBx, pbx), (XA, pa), (XAx, pax))
        nst = 0
        for lab, fn in STM:
            v = [fn(X, p) for X, p in st4]
            if len(set(v)) == 1:
                flag = "the same in all four"
            else:
                nst += v[3] != v[0]
                flag = (f"{NEWL} against {OLDL}: "
                        f"{'DIFFERS' if v[1] != v[0] else 'same'} with the "
                        f"correction off, "
                        f"{'DIFFERS' if v[3] != v[2] else 'same'} corrected; "
                        f"the print against the value for the paper: "
                        f"{'DIFFERS' if v[3] != v[0] else 'same'}")
            out(f"  {lab}: {OLDL} off: {v[0]} | {NEWL} off: {v[1]} | {OLDL} "
                f"corrected: {v[2]} | {NEWL} corrected: {v[3]} | {flag}")
        out(f"  {nst} of {len(STM)} statements differ between the print and "
            f"the value for the paper. The labels of the fits' own texts "
            f"(calcs/stage9i_finealpha.py, calcs/stage9j_stdext.py) exist "
            f"with the correction off only and are given above, under THE "
            f"CEILING TERM.")

    HOLD.append([])
    out("\nDETAIL (per cell: switch off -> corrected (shift); the "
        "difference between the realizations 31 and 101 of each")
    out("family, switch off -> corrected; the cells whose shift is larger "
        "than that difference with the switch off)")
    if ALT:
        out(f"(keys S: on the strata tables of tag {STRATA}, ceiling term "
            f"{NEWL}; keys F: full sample, as in data/stage4qe_reads.txt)")
    for key in DKEYS:
        out(DET[key]['line'])
    out("anchor scan (reader A), largest change of the two-realization "
        "mean amplitude: " + ", ".join(
            f"{l} {mb['A_span'][l]:.3f} -> {ma['A_span'][l]:.3f}"
            for l in FAMS)
        + f"; the script's own label {mb['A_curve']} -> {ma['A_curve']} "
        f"(its label FLAT-PRESERVED asks, beside a small change, for a mean "
        f"lnL over Newton of at most +10 at every anchor; the largest means "
        f"are " + ", ".join(
            f"{l} {mb['A_dmax'][l]:+.2f} -> {ma['A_dmax'][l]:+.2f}"
            for l in FAMS) + ")")
    out("five-node read (reader A), width channel: " + ", ".join(
        f"{l} mean P(width > 0) {mb['A_psq'][l]:.3f} -> {ma['A_psq'][l]:.3f}"
        for l in FAMS) + f"; label {mb['A_d1']} -> {ma['A_d1']}; class "
        f"{mb['A_class']} -> {ma['A_class']}")
    out("wobble scale factor (reader A), posterior over 0.7 / 1 / 1.4: "
        + "; ".join(
            f"{cn(c)} " + "/".join(f"{v:.3f}" for v in mb['A_post'][c]['kw'])
            + " -> " + "/".join(f"{v:.3f}" for v in ma['A_post'][c]['kw'])
            for c in RUNS))
    out("envelope, cells with amplitude at least 0.5 and lnL at least +25: "
        f"switch off {', '.join(cn(c) for c in crossing(mb)) or 'none'}; "
        f"corrected {', '.join(cn(c) for c in crossing(ma)) or 'none'}")
    out("clean-strata posterior over the amplitude nodes 0 to 1.2 (Figure "
        "3a), corrected:")
    for c in RUNS:
        out(f"  [{cn(c)}] " + "/".join(f"{x:.3f}" for x in pas[c]['w'])
            + f" | {pbs[c]['line']} -> {pas[c]['line']}")
    if ALT:
        out(f"the same at {OLDL} (tables b2id), corrected:")
        for c in RUNS:
            out(f"  [{cn(c)}] " + "/".join(f"{x:.3f}" for x in pa[c]['w'])
                + f" | {pb[c]['line']} -> {pa[c]['line']}")

    out("\nCELL VALUES THAT MOVE BY MORE THAN THE DIFFERENCE BETWEEN THE "
        "TWO REALIZATIONS OF THEIR FAMILY")
    nfl = 0
    for key in DKEYS:
        d = DET[key]
        for c in d['ex']:
            nfl += 1
            out(f"  {key} {d['title']}: {cn(c)} shift "
                f"{d['sh'][c]:+.{d['nd']}f} against "
                f"{d['sp0'][c[0]]:.{d['nd']}f}")
    out(f"  {nfl} of {4*len(DKEYS)} cell values in {len(DKEYS)} quantities")
    if ALT:
        out(f"\nCEILING (strata quantities per cell with the correction "
            f"off: {OLDL} -> {NEWL} (shift); the difference between the")
        out(f"realizations 31 and 101 of each family, {OLDL} -> {NEWL}; the "
            f"cells whose shift is larger than that difference at {OLDL}.")
        out("Key Knn is the quantity of key Snn of the section DETAIL.)")
        for key in KKEYS:
            out(KDET[key]['line'])
        nk = sum(len(KDET[k_]['ex']) for k_ in KKEYS)
        out(f"  {nk} of {4*len(KKEYS)} cell values in {len(KKEYS)} "
            f"quantities move by more than the difference between the two "
            f"realizations of their family")
        out(f"\nUNROUNDED (strata quantities per cell: {OLDL} with the "
            f"correction off | {NEWL} with the correction off | {OLDL} "
            f"corrected |")
        out(f"{NEWL} corrected; three digits more than the reader prints. "
            f"Key Unn is the quantity of key Snn.)")
        for key in [k_ for k_ in DKEYS if k_[0] == 'S']:
            d = DET[key]
            n3 = d['nd'] + 3
            out(f"U{key[1:]} {d['title']}: " + "; ".join(
                f"{cn(c)} " + " | ".join(
                    (f"{v:+.{n3}f}" if d['sign'] else f"{v:.{n3}f}")
                    for v in UNR[key][c]) for c in RUNS))
    held = HOLD.pop()

    # ------------------------------------------------- model-side rows
    out("\nMODEL-SIDE ROWS (expectations evaluated at a fitted cell; the "
        "evaluation needs the GPU and is not run here)")
    out("the cell is the best cell of the older-rule full-sample cube "
        "(photow3), which has no stored cell log-probabilities:")
    out("whether it moves under the correction cannot be read without a "
        "new fit. The same lines on the leakage-rule cube a2c:")
    mv = 0
    for seed in (31, 101):
        for tag in ('newton', 'prof-simple', 'prof-BE'):
            o, b, a = (cells_old[(seed, tag)], cells_b[(seed, tag)],
                       cells_a[(seed, tag)])
            same = cell7ka_line(tag, b) == cell7ka_line(tag, a) \
                and b['idx'] == a['idx']
            mv += not same
            out(f"  seed {seed} | older rule, as printed: "
                f"{cell7ka_line(tag, o)} | leakage rule, switch off: "
                f"{cell7ka_line(tag, b).split(None, 1)[1]} | corrected: "
                f"{cell7ka_line(tag, a).split(None, 1)[1]} | "
                f"{'same cell' if same else 'THE CELL MOVES'}")
    newton_same = all(cells_b[(s_, 'newton')]['idx']
                      == cells_a[(s_, 'newton')]['idx'] for s_ in (31, 101))
    out(f"P70 | L192 | printed: model ratio 1.006/1.009 and 1.015/1.019 at "
        f"the Newton-best cell, 1.077-1.084 at the best boosted cells; "
        f"excess +0.042-0.046 (+0.059-0.069) | cell on the leakage-rule "
        f"cube: Newton-best "
        f"{'does not move' if newton_same else 'MOVES'} under the "
        f"correction, {mv} of 6 cells move in all | not re-evaluated: the "
        f"evaluation is a model run on the GPU (calcs/stage7ka_median.py, "
        f"5.5 min on record), and the data ratio it is compared with "
        f"changed (stage 4QB) -> left to the GPU part of this stage")
    out(f"P75 | L218 | printed: 4.2-4.3 band and 3.4-3.5 overshoot pairs "
        f"expected, about 0.7 at 20-50 kAU | cell (Newton-best of the "
        f"simple family, the same expression): "
        f"{'does not move' if newton_same else 'MOVES'} on the "
        f"leakage-rule cube | not re-evaluated: a model run on the GPU "
        f"(calcs/stage11g_censusmatched.py, 27.8 min on record); the "
        f"observed counts and the probabilities belong to the model-free "
        f"recount -> left to the GPU part of this stage (the cell is read "
        f"again once the older-rule "
        f"cube exists on corrected velocities; if it has not moved the "
        f"expectations stand as printed)")
    out("inheriting sites: P07, P12 (as P70); P08, P13, P78, P94 (the "
        "expectation of P75); P91 (as P70 and P75)")
    out("the eccentricity cell of the strata tables (eta, near-parabolic "
        "weight; best cell of the cube a2id with the prior), switch off -> "
        "corrected: " + "; ".join(
            f"{cn(c)} ({ew_off[c][1]:.2f}, {ew_off[c][2]:.2f}) at "
            f"amplitude {ew_off[c][0]:.1f} -> ({ew_on[c][1]:.2f}, "
            f"{ew_on[c][2]:.2f}) at amplitude {ew_on[c][0]:.1f}"
            for c in RUNS)
        + (" -> the cell the strata tables are built at does not move"
           if all(ew_on[c][1:] == ew_off[c][1:] for c in RUNS) else
           " -> THE CELL MOVES: the strata tables would be built at "
           "another cell in a full rerun (GPU)"))

    # ---------------------------------------------------- not done
    out("\nNOT DONE HERE, AND WHY")
    out("  1 every older-rule value (photow3 and photow cubes; in "
        "parentheses in the paper): no stored cell log-probabilities, a "
        "new fit on the GPU. Sites: P23, P24, P32, P34, P37, P38, P55, "
        "P57, P83, P95, and with them every difference between the two "
        "rules (P30).")
    out("  2 the last item of P95 (pin costs over their older-rule values) "
        "and the lines 'shifts, newer minus older', the bars B1 to B4 and "
        "statement T7 in the appended text of stage 12A: on corrected "
        "velocities they set a corrected leakage side against an "
        "uncorrected older side. They are printed for the record and are "
        "not results.")
    out("  3 P70 and P75 (model side): the evaluation needs the GPU; the "
        "cell is defined on the older-rule cube (see above).")
    out("  4 Figures 2a and 3a (P26, P65): the numbers are in the rows and "
        "in the detail lines S15 to S18 and S49; the figures are not "
        "redrawn (calcs/paper1_figures.py parses "
        f"{F9J} for panel 2a and reads the stored tables for panel 3a).")
    out("  5 the line 'G11H-1 regression' in the appended text of "
        "calcs/stage11h_fcompladder.py reads FAIL on corrected tables by "
        "construction: it looks for the uncorrected strings of "
        f"{F11B}. Part (a) of that text reads the stored older-rule cubes "
        "and is unchanged.")
    out("  6 the model's selection step is unchanged (the stored cell "
        "log-probabilities are those of the fits on record); the strata "
        "tables keep the eccentricity cell they were built at.")
    if ALT:
        out(f"  7 no read of tag {STRATA} is compared with a text of "
            f"October as an identity: those texts hold at the ceiling term "
            f"{OLDL} only. The line 'G11H-1 regression' of "
            f"calcs/stage11h_fcompladder.py therefore reads FAIL on the "
            f"tables of the tag with the correction off as well, and the "
            f"lines of the readers that quote a stored string do not "
            f"apply.")
        out(f"  8 the cell log-probabilities of tag {STRATA} are those of a "
            f"fit run with the switch T3_ROT unset; the corrected strata "
            f"tables are those cell log-probabilities times the corrected "
            f"pairs, as for the tables b2id (item 6).")
    for s_ in held:
        out(s_)

    # -------------------------------------------------- the texts
    if ALT:
        XA = XAx                 # the strata texts printed below
        out(f"\nTHE STRATA READERS' OWN TEXT ON THE TABLES OF TAG {STRATA} "
            f"WITH THE CORRECTION OFF (ceiling term {NEWL}; exists in no "
            f"stored file)")
        out("--- calcs/stage11b_r1read.py (new values only)")
        for l in XBx['text']['b']:
            out("  " + l)
        out("--- calcs/stage11e_paperreads.py, blocks E2, E4, E3")
        i2 = next(i for i, l in enumerate(XBx['text']['e'])
                  if l.startswith('E2'))
        for l in XBx['text']['e'][i2:]:
            out("  " + l)
        out("--- calcs/stage11f_stratacomp.py")
        for l in XBx['text']['f'][1:]:
            out("  " + l)
        out("--- calcs/stage11h_fcompladder.py, part (b)")
        ib = next(i for i, l in enumerate(XBx['text']['h'])
                  if l.startswith('(b) STRATIFIED TABLES'))
        ie = next(i for i, l in enumerate(XBx['text']['h'])
                  if l.startswith('READING:'))
        for l in XBx['text']['h'][ib:ie]:
            out("  " + l)
    out("\nTHE READERS' OWN TEXT ON THE CORRECTED TABLES"
        + (f" (strata readers: tables of tag {STRATA}, ceiling term {NEWL})"
           if ALT else ''))
    out("--- calcs/stage11b_r1read.py (new values only)")
    for l in XA['text']['b']:
        out("  " + l)
    out("--- calcs/stage11e_paperreads.py, blocks E2, E4, E3 (block E1 of "
        "this text reads the stored older-rule cubes and is left out; the "
        "leakage-rule block E1 is reader D below)")
    i2 = next(i for i, l in enumerate(XA['text']['e']) if l.startswith('E2'))
    for l in XA['text']['e'][i2:]:
        out("  " + l)
    out("--- calcs/stage11f_stratacomp.py")
    for l in XA['text']['f'][1:]:
        out("  " + l)
    out("--- calcs/stage11h_fcompladder.py, part (b)")
    ib = next(i for i, l in enumerate(XA['text']['h'])
              if l.startswith('(b) STRATIFIED TABLES'))
    ie = next(i for i, l in enumerate(XA['text']['h'])
              if l.startswith('READING:'))
    for l in XA['text']['h'][ib:ie]:
        out("  " + l)
    out("--- calcs/stage12a_kernel_read.py, measurement(): leakage side "
        "CORRECTED, older side UNCORRECTED (the [newer] lines and the "
        "readers' text are results; the shifts, the bars and T7 are not)")
    for l in tx_a:
        out("  " + l)

    bad = [n for n, v in CHECKS if not v]
    out(f"\nruntime {time.time() - T0:.0f} s")
    out(f"identity checks: {sum(v for _, v in CHECKS)} of {len(CHECKS)} "
        f"PASS" + ('' if not bad else '; FAIL: '
                   + '; '.join(n.split(' ')[0] for n in bad)))
    save()
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    if len(sys.argv) == 5 and sys.argv[1] == '--leg':
        leg_child(*sys.argv[2:])
    else:
        main()
