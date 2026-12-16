# -*- coding: utf-8 -*-
"""
Stage 4QG, parts V and K: the shared-fit read of runs R6, R7, R8
(calcs/stage4qg_spec.md, the dated addition "2026-12-16 07:46 UTC", sections
"### Part V" and "### Part K"; thresholds of lines Z and X of "### Part H";
no GPU, EDR3 only, no DR4 table, moves no credence).

Runs (realization 31, the joint noise grid of R0 and R2, depth term off):
  R6  simple family, near-parabolic weight 0.10 (tag c20j0se10)
  R7  occupation family (BE), weight 0.10        (tag c20j0be10)
  R8  simple family, weight 0.30, wobble factor KW on the nodes 0.25, 0.35,
      0.5, 0.7 in place of 0.7, 1.0, 1.4          (tag c20j0sk)
read beside R0 (tag c20j0s, simple) and R2 (tag c20j0b, BE): R6 and R8
against R0, R7 against R2.

The path is that of calcs/stage4qg_read.py (its per-run loop is copied here
unchanged in what it computes): the tables are rebuilt on pair velocities
with the turn of the axes removed by the leg of calcs/stage4qf_edges_read.py
(ER.run_leg 'off' and 'on'), read by run11b and run11h of
calcs/stage4qe_reads.py with the class that serves each run's own stored
file, and the posteriors are those of ER.joint / ER.post_shared /
ER.post_fpm_joint (the combiner of calcs/stage11b_r1read.py: Q1-Q3 jointly,
FPM and SQ per stratum, FC FF KW WS shared, the measured companion prior,
flat over the thirteen amplitude nodes and over the nodes of every nuisance
axis).

THE WOBBLE FACTOR. The stored tables carry no KW grid (the .npz holds FPM and
SQ only; KW is axis 5 of STD, SYN, STDX and of the log-probability arrays).
Its node values are therefore one constant per tag: KW_DEFAULT (the line
"KW_GRID = np.array([0.7, 1.0, 1.4])" of calcs/stage9i_finealpha.py, checked
against that source when this script runs) for every tag except c20j0sk,
whose nodes are KW_NODES['c20j0sk'] = 0.25, 0.35, 0.5, 0.7 (the grid that
calcs/stage4qg_runk.py writes in place of the old one; compared with its
KW_NEW when that module imports). The node COUNT is always taken from the
stored table (axis 5) and must equal the length of the constant. The
combiner gives KW a flat prior over the run's own nodes (the readers sum
over the axis; constants left out), so E, E10, A and every posterior are
unchanged in form; only a log-evidence compared between runs with different
node counts needs the prior's normalization (below).

Per run: E, E10, A; the amplitude posterior; the companion-fraction
posterior; the noise-factor posterior of each clean stratum in the joint fit
with its mean; the second-width (WS) posterior; the KW posterior.

LINES (applied word for word):
  V1 (R6 and R7 together): zero preferred by the thresholds of line Z:
     REPRODUCED if the share of the amplitude posterior on the node 0 is at
     least 0.90 in both runs; PARTLY if at least 0.50 in both and below 0.90
     in at least one; NOT REPRODUCED if below 0.50 in at least one; and the
     exclusion by the thresholds of line X: HOLDS if E is at least 5 in both;
     WEAKENED if at least 0 in both and below 5 in at least one; FAILS if
     below 0 in at least one.
  K2 (R8), the wobble factor, the words of stage 4QF part D taken against the
     new lowest node: CARRIED if 0.25 holds 0.50 or more or the largest
     share; BRACKETED if the largest share is on 0.35 or 0.5; otherwise the
     posterior is printed (written here as "NEITHER (posterior printed)").
  K3 (R8), zero preferred and the exclusion, by the thresholds of lines Z and
     X, for this one family ("both runs" read as "this run").
Printed without a line: the companion fraction, the noise factor, and the
difference of the log-evidence of the clean strata, R6 minus R0, R7 minus
R2, R8 minus R0, in total and per separation bin.

THE LOG-EVIDENCE. The variable of calcs/stage4qg_read.py is v['totJ'] =
logsumexp(J) with J = ER.joint(ALL, LNPI, lse): the logarithm of the total of
the joint posterior of the clean strata before normalization (flat priors
written as sums, cell counts left at 1). Between two runs on the same grids
(R6 - R0, R7 - R2) its difference is the difference of the log-evidence
exactly. R8 has four KW nodes against three: with the flat prior over each
run's own nodes the log-evidence is totJ - ln(number of KW nodes) (the other
node counts are the same in both runs and cancel). Both the raw difference
of totJ and the normalized one are printed; the normalized one is the
log-evidence difference. Per separation bin: lnZ_b = logsumexp over every
axis of the combiner of calcs/stage4qg_split.py restricted to that bin (each
bin's likelihood marginalized over all nuisances of that bin, item (iii) of
calcs/stage4qg_split.py; here also over the amplitude, flat), on the per-bin
tables of that script's leg, KW-normalized in the same way. The per-bin
values do not add up to the total.

CHECKS before any line:
  (i)   this path, run on R0 and R2, returns the E, E10, A printed in
        data/stage4qg_read_all.txt to every printed digit (and, extra, the
        printed posteriors of amplitude, companion fraction, WS and FPM);
  (ii)  R6 and R7: the stored wr is 0.10 and eta 1.05 (both tables);
  (iii) R8: the node list is 0.25, 0.35, 0.5, 0.7 (constant, length of the
        stored axis, KW_NEW of calcs/stage4qg_runk.py);
  (iv)  the queue log data/stage4qg.log holds, as its LAST line naming the
        check and the tag, a PASS line of check V0 (R6, R7) or K0 (R8). The
        text matched: a line that contains the check name as a word (V0 or
        K0, not preceded or followed by a letter, digit or underscore) and the
        tag as a token (same rule); PASS if that line contains the word PASS
        and not the word FAIL. A run without its PASS line is not read.
  and the machinery checks of calcs/stage4qg_read.py (Q01, P01, P02), plus
  SB (the per-bin tables sum to the reader's table, 1e-9) and EQ (the per-bin
  combiner with WS forced equal returns the reader's totJ, 1e-8).
A run that fails (ii), (iii) or (iv) is not read; if (i) fails no line is
applied.

TEST SWITCHES (only with S4QG_STANDIN = a directory OUTSIDE the repository
holding stand-in files of R6, R7, R8 under their tags, and the output outside
data/): S4QG_TEST_WR=<wr> replaces 0.10 in check (ii); S4QG_TEST_KW=<n1,n2,..>
replaces the node list of c20j0sk in check (iii) and in the read;
S4QG_QLOG=<path> replaces the queue log. R0 and R2 are always data/.

run from the repository root (after the runs and their V0 / K0 lines):
  py -X utf8 calcs/stage4qg_read2.py
writes data/stage4qg_read2.txt; an existing output is never overwritten
(env S4QG_READ2_OUT=<path> for another name)
"""
import datetime
import io
import os
import re
import sys
import tempfile
import time

import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SEED = 31
COMMITTED = 'data/stage4qg_read_all.txt'
QLOG = 'data/stage4qg.log'
TOL = 1e-9
FPM_J = [1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0]
WS_J = [0.0, 0.045, 0.10, 0.20]
FCN = (0.0, 0.10, 0.20, 0.35, 0.50, 0.70)     # as in calcs/stage9i_finealpha.py
SBN = ('0.2-2', '2-6', '6-20', '20-50')        # kAU
CLEAN = (0, 1, 2)
NB = 4
ETA = 1.05
WR_V = 0.10                                    # part V
WR_STD = 0.30                                  # R0, R2, R8
KW_DEFAULT = [0.7, 1.0, 1.4]                   # calcs/stage9i_finealpha.py KW_GRID
KW_NODES = {'c20j0sk': [0.25, 0.35, 0.5, 0.7]}   # part K; NOT stored in the tables
KW_PLAN_K = [0.25, 0.35, 0.5, 0.7]             # the plan's list (check iii)
# (name, family, tag, reference run, check of the queue log, part)
RUNS2 = [('R6', 'simple', 'c20j0se10', 'R0', 'V0', 'V'),
         ('R7', 'BE', 'c20j0be10', 'R2', 'V0', 'V'),
         ('R8', 'simple', 'c20j0sk', 'R0', 'K0', 'K')]
REFS = [('R0', 'simple', 'c20j0s'), ('R2', 'BE', 'c20j0b')]
lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(s)


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


def fmt(w, grid, nd=4):
    return ', '.join(f"{float(g):g}: {float(x):.{nd}f}" for g, x in zip(grid, w))


def files31(tag, law, d='data', seed=SEED):
    return dict(
        t9i=f'{d}/stage9i_tables_t3{tag}_{seed}_{law}.npz',
        t9j=f'{d}/stage9j_tables_t3{tag}_{seed}_{law}.npz',
        l9i=f'{d}/stage9i_lpp_t3{tag}_{seed}_{law}.npy',
        l9j=f'{d}/stage9j_lpp_t3{tag}_{seed}_{law}.npy')


# ------------------------------------------------------------ shared helpers
def _tok(s):
    return rf'(?<![A-Za-z0-9_]){re.escape(s)}(?![A-Za-z0-9_])'


def log_status(qlog, name, tag):
    """('PASS' | 'FAIL' | 'none', the line): the LAST line of the queue log
    that contains the check name as a word and the tag as a token; PASS if
    that line contains the word PASS and not the word FAIL"""
    p = qlog if os.path.isabs(qlog) else os.path.join(ROOT, qlog)
    if not os.path.exists(p):
        return 'none', ''
    hit = [l for l in io.open(p, encoding='utf-8', errors='replace').read()
           .split('\n') if re.search(_tok(name), l) and re.search(_tok(tag), l)]
    if not hit:
        return 'none', ''
    l = hit[-1]
    ok = re.search(r'\bPASS\b', l) and not re.search(r'\bFAIL\b', l)
    return ('PASS' if ok else 'FAIL'), l


def etawr(f):
    """[(eta, wr) of the 9I table, (eta, wr) of the 9J table]"""
    res = []
    for k in ('t9i', 't9j'):
        with np.load(f[k], allow_pickle=True) as z:
            res.append((float(z['eta']), float(z['wr'])))
    return res


def kw_axis_len(f):
    with np.load(f['t9i'], allow_pickle=True) as z:
        n9i = int(z['STD'].shape[5])
    with np.load(f['t9j'], allow_pickle=True) as z:
        n9j = int(z['STDX'].shape[5])
    return n9i, n9j


def kw_default_from_source():
    """the KW grid as defined in calcs/stage9i_finealpha.py"""
    s = io.open(os.path.join(HERE, 'stage9i_finealpha.py'),
                encoding='utf-8').read()
    m = re.findall(r'^KW_GRID = np\.array\(\[([^\]]*)\]\)$', s, re.M)
    assert len(m) == 1, m
    return [float(x) for x in m[0].split(',')]


def test_switches():
    """the test switches; they need S4QG_STANDIN"""
    t = {}
    if os.environ.get('S4QG_TEST_WR', ''):
        t['wr'] = float(os.environ['S4QG_TEST_WR'])
    if os.environ.get('S4QG_TEST_KW', ''):
        t['kw'] = [float(x) for x in os.environ['S4QG_TEST_KW'].split(',')]
    if os.environ.get('S4QG_QLOG', ''):
        t['qlog'] = os.environ['S4QG_QLOG']
    return t


def kw_nodes(tag, tests):
    if tag in KW_NODES:
        return list(tests.get('kw', KW_NODES[tag]))
    return list(KW_DEFAULT)


def gate_run(name, law, tag, f, chkname, tests, record):
    """checks (ii) / (iii) / (iv) of one run; record(name, ok, txt) records
    each; -> True if the run may be read"""
    ok_all = True
    ew = etawr(f)
    if tag in ('c20j0se10', 'c20j0be10'):
        wr_need = tests.get('wr', WR_V)
        ok = all(e == ETA and w == wr_need for e, w in ew)
        record(f"ii-{name}", ok,
               f"{name} (tag {tag}): stored (eta, wr) of the 9I and 9J tables "
               f"{ew[0]} and {ew[1]}; needed eta {ETA:g} and wr {wr_need:g}"
               + (" (TEST SWITCH S4QG_TEST_WR; the plan's value is 0.1)"
                  if 'wr' in tests else ''))
        ok_all &= ok
    else:
        ok = all(e == ETA and w == WR_STD for e, w in ew)
        record(f"ii-{name}-extra", ok,
               f"(extra, not the brief's check) {name} (tag {tag}): stored "
               f"(eta, wr) {ew[0]} and {ew[1]}; needed eta {ETA:g} and wr "
               f"{WR_STD:g}")
        ok_all &= ok
    nodes = kw_nodes(tag, tests)
    n9i, n9j = kw_axis_len(f)
    if tag in KW_NODES:
        plan = tests.get('kw', KW_PLAN_K)
        try:
            sys.path.insert(0, HERE)
            import stage4qg_runk as RK
            rk = [float(x) for x in RK.KW_NEW]
            rk_txt = f"KW_NEW of calcs/stage4qg_runk.py {rk}"
            rk_ok = (rk == KW_PLAN_K)
        except Exception as e:           # the module is another helper's
            rk, rk_txt, rk_ok = None, ("calcs/stage4qg_runk.py does not "
                                       f"import ({type(e).__name__}); not "
                                       "compared"), True
        ok = (nodes == plan and n9i == n9j == len(nodes) and rk_ok)
        record(f"iii-{name}", ok,
               f"{name} (tag {tag}): KW nodes used {nodes} (constant of this "
               f"script; the tables store no KW grid); needed {plan}"
               + (" (TEST SWITCH S4QG_TEST_KW; the plan's list is "
                  f"{KW_PLAN_K})" if 'kw' in tests else '')
               + f"; stored axis 5 length 9I {n9i}, 9J {n9j}; {rk_txt}")
        ok_all &= ok
    else:
        ok = n9i == n9j == len(nodes)
        record(f"kw-{name}", ok,
               f"{name} (tag {tag}): stored KW axis length 9I {n9i}, 9J {n9j} "
               f"against the {len(nodes)} nodes {nodes}")
        ok_all &= ok
    st, l = log_status(tests.get('qlog', QLOG), chkname, tag)
    record(f"iv-{name}", st == 'PASS',
           f"{name}: check {chkname} of tag {tag} in the queue log"
           + (" (TEST SWITCH S4QG_QLOG)" if 'qlog' in tests else f" {QLOG}")
           + f": {st}" + (f" (last matching line: {l.strip()[:160]})" if l
                          else " (no line names both)"))
    ok_all &= (st == 'PASS')
    return bool(ok_all)


def parse_read(path):
    """per-run printed values of a read of the layout of calcs/stage4qg_read.py
    (also this script's): {name: {E, E10, A, pa, pfc, pws, fpm0..2}} as
    strings; and whether the file is a stand-in read"""
    p = path if os.path.isabs(path) else os.path.join(ROOT, path)
    txt = io.open(p, encoding='utf-8').read()
    got, cur = {}, None
    for l in txt.split('\n'):
        m = re.match(r'^  (R\d) \(.*?\): E (\S+) \(.*?\); E10 (\S+) \(.*?\); '
                     r'A (\S+) \(', l)
        if m:
            cur = m.group(1)
            got[cur] = dict(E=m.group(2), E10=m.group(3), A=m.group(4))
            continue
        if cur is None:
            continue
        for key, rx in (('pa', r'^    amplitude posterior: (.*)$'),
                        ('pfc', r'^    companion-fraction posterior: (.*)$'),
                        ('pws', r'^    WS: (.*?); (?:added nodes|largest)')):
            m = re.match(rx, l)
            if m and key not in got[cur]:
                got[cur][key] = m.group(1)
        m = re.match(r'^    FPM of Q(\d) in the joint fit: (.*?); mean', l)
        if m:
            got[cur].setdefault(f'fpm{int(m.group(1)) - 1}', m.group(2))
    first = txt.split('\n', 1)[0]
    return got, ('STAND-IN' in first)


def lnz_bins(SP, ALLb, LNPI):
    """lnZ of each separation bin alone (item (iii) of calcs/stage4qg_split.py,
    here marginalized over the amplitude too)"""
    res = []
    for b in range(NB):
        Jb = SP.combine(ALLb, LNPI, np.array([[w] for w in range(4)]), False,
                        bins=[b])
        res.append(float(logsumexp(Jb)))
    return np.array(res)


def zline(p0):
    if all(p >= 0.90 for p in p0):
        return 'REPRODUCED'
    if all(p >= 0.50 for p in p0):
        return 'PARTLY'
    return 'NOT REPRODUCED'


def xline(es):
    if all(e >= 5 for e in es):
        return 'HOLDS'
    if all(e >= 0 for e in es):
        return 'WEAKENED'
    return 'FAILS'


# ------------------------------------------------------------ main
def main():
    for k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_ROT',
              'S4QE_STRATA', 'S4QE_STRATA_DIR', 'S4QE_OUT', 'S4QF_OUT',
              'S4QF_EDGES_STANDIN'):
        if k in os.environ:
            sys.exit(f"stage 4QG read2: unset {k} and run again")
    outp = (os.environ.get('S4QG_READ2_OUT', '') or 'data/stage4qg_read2.txt'
            ).replace('\\', '/')
    outabs = outp if os.path.isabs(outp) else os.path.join(ROOT, outp)
    if os.path.exists(outabs):
        sys.exit(f"stage 4QG read2: {outp} exists and is not overwritten; "
                 f"name a new output with env S4QG_READ2_OUT")
    sdir = os.environ.get('S4QG_STANDIN', '')
    tests = test_switches()
    if tests and not sdir:
        sys.exit("stage 4QG read2: a test switch is set without S4QG_STANDIN")
    if sdir:
        assert not os.path.abspath(outabs).lower().startswith(
            os.path.join(ROOT, 'data').lower()), outp
        sdir = os.path.abspath(sdir).replace('\\', '/')
        assert not sdir.lower().startswith(ROOT.replace('\\', '/').lower())
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    t0 = time.time()
    sys.path.insert(0, HERE)
    os.chdir(ROOT)
    import dr4_t3_read as R           # no pairs are loaded in this process
    import stage4qe_reads as M        # its readers, parsers and Tables
    import stage4qf_edges_read as ER  # the legs and the posteriors
    import stage4qg_split as SP       # the per-bin leg and combiner
    assert not M.ALT and ER.SEED == SEED
    lse = R.C11B['lse_cells']

    out(f"STAGE 4QG, parts V and K: the shared-fit read of R6, R7, R8 (plan "
        f"calcs/stage4qg_spec.md, addition 2026-12-16 07:46 UTC). Script "
        f"calcs/stage4qg_read2.py. Run {stamp}. EDR3 only; no DR4 table; no "
        f"GPU; moves no credence."
        + (" STAND-IN READ (a test of the reader; not a result; test "
           f"switches: {', '.join(sorted(tests)) or 'none'})." if sdir else ""))
    out("The path of calcs/stage4qg_read.py: tables rebuilt on pair velocities "
        "with the axis turn removed (T3_ROT=1), read by the sources of "
        "calcs/stage11b_r1read.py and calcs/stage11h_fcompladder.py as "
        "calcs/stage4qe_reads.py runs them; posteriors by the combiner of "
        "calcs/stage4qf_edges_read.py (Q1-Q3 jointly, FPM and SQ per stratum, "
        "FC FF KW WS shared, measured companion prior, flat over the 13 "
        "amplitude nodes and over the nodes of every nuisance axis).")
    out("E = -(lnZ(0.5) - lnZ(0)), clean strata Q1-Q3 jointly, measured "
        "companion prior; E10 = the same at companion node 0.10; A = marginal "
        "amplitude of the clean strata. Realization 31; joint noise grid (FPM "
        + ', '.join(f'{x:g}' for x in FPM_J) + "; WS "
        + ', '.join(f'{x:g}' for x in WS_J) + " km/s).")
    kws = kw_default_from_source()
    out(f"KW nodes: not stored in the tables; taken as constants: "
        f"{KW_DEFAULT} for R0, R2, R6, R7 (calcs/stage9i_finealpha.py defines "
        f"{kws}), {kw_nodes('c20j0sk', tests)} for R8 (tag c20j0sk); the node "
        f"count is that of axis 5 of the stored tables.")
    check('kw-source', kws == KW_DEFAULT,
          f"the KW grid of calcs/stage9i_finealpha.py {kws} equals the "
          f"constant KW_DEFAULT {KW_DEFAULT}")

    # ------------------------------------------------ runs and their gates
    cells = []
    for name, law, tag in REFS:
        f = files31(tag, law)
        assert all(os.path.exists(p) for p in f.values()), (name, f)
        cells.append(dict(key=name, name=name, law=law, tag=tag, f=f,
                          ref=None, part=None))
    present, held, absent = [], [], []
    for name, law, tag, refn, ck, part in RUNS2:
        f = files31(tag, law, sdir or 'data')
        if not all(os.path.exists(p) for p in f.values()):
            absent.append(name)
            continue
        if gate_run(name, law, tag, f, ck, tests, check):
            c = dict(key=name, name=name, law=law, tag=tag, f=f, ref=refn,
                     part=part)
            cells.append(c)
            present.append(c)
        else:
            held.append(name)
    out("runs read: " + (', '.join(f"{c['name']} ({c['law']}, tag {c['tag']}"
                                   f", against {c['ref']})" for c in present)
                         or 'none')
        + "; files absent: " + (', '.join(absent) or 'none')
        + "; held by a failed check (ii), (iii) or (iv): "
        + (', '.join(held) or 'none'))
    out('')

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        assert not os.path.abspath(tmp).lower().startswith(ROOT.lower())
        legc = [dict(key=c['key'], law=c['law'], f=c['f']) for c in cells]
        B = ER.run_leg('off', tmp, legc)
        A = ER.run_leg('on', tmp, legc)
        assert int(B['n']) == int(A['n']) == 14071, (B['n'], A['n'])
        dmax = max(float(B['d_' + c['key']]) for c in cells)
        check('Q01', dmax <= TOL,
              f"switch off, the rebuilt strata tables equal the stored tables "
              f"of every run read: largest |difference| {dmax:.2e} (bar "
              f"{TOL:g} in lnL; {len(cells)} runs)")

        tape = M.Tape()
        S12, _ = M.take12(R, tape)
        zref = {(kind, c['law']): np.load(
            f"data/stage9{kind}_tables_{SEED}_{c['law']}.npz",
            allow_pickle=True) for kind in 'ij' for c in cells}

        class OwnTables(M.Tables):
            """the class of stage4qe_reads, serving the run's own stored file
            (as in calcs/stage4qg_read.py)"""

            def __init__(self, ALL, f):
                super().__init__(ALL)
                self.f = f

            def _file(self, kind, seed, law):
                with np.load(self.f['t9' + kind], allow_pickle=True) as z:
                    d = {k: z[k] for k in z.files}
                a = self.ALL[(law, int(seed))]
                key, part = ('STD', a[:7]) if kind == 'i' else ('STDX', a[7:])
                assert d[key].shape == part.shape, (d[key].shape, part.shape)
                d[key] = part
                return d

        vals = {}
        for c in cells:
            k = c['key']
            with np.load(c['f']['t9i']) as z_, np.load(c['f']['t9j']) as y_:
                zi = {k_: z_[k_] for k_ in ('A_FINE', 'LNPI', 'FPM')}
                zj = {k_: y_[k_] for k_ in ('A_EXT', 'LNPI')}
            for kind, z, keys in (('i', zi, ('A_FINE', 'LNPI')),
                                  ('j', zj, ('A_EXT', 'LNPI'))):
                for key in keys:
                    assert np.array_equal(z[key], zref[(kind, c['law'])][key]), \
                        (k, kind, key)
            ALL = A['ALL_' + k]
            LNPI = A['LNPI_' + k]
            assert np.array_equal(LNPI, zi['LNPI'])
            tabs = OwnTables({r: ALL for r in M.RUNS}, c['f'])
            Xb = M.parse11b(M.run11b(S12, tabs, wide=True))
            H = M.parse11h(M.run11h(S12, tabs, wide=True))
            Xn = M.parse11b(M.run11b(S12, tabs, wide=False))
            slot = ('simple', 31)
            for r in M.RUNS:
                assert Xb['A'][r] == Xb['A'][slot] and \
                    Xb['C'][r] == Xb['C'][slot] and \
                    H[r]['0.10'] == H[slot]['0.10'], (k, r)
            jv = Xb['A'][slot][4]
            assert f"{jv:+.2f}" == f"{Xn['A'][slot][4]:+.2f}" and \
                f"{Xb['C'][slot]['DROP']:.3f}" == \
                f"{Xn['C'][slot]['DROP']:.3f}", k
            agrid = np.asarray(A['gS_' + k], float)
            J = ER.joint(ALL, LNPI, lse)
            aJ, _ = ER.amp_of(J, agrid)
            v = dict(E=-jv, E10=-H[slot]['0.10'][0], A=Xb['C'][slot]['DROP'],
                     j=jv, j10=H[slot]['0.10'][0], aJ=aJ, agrid=agrid)
            v['fpm'] = [float(x) for x in zi['FPM']]
            v['nws'] = ALL.shape[7]
            v['kw'] = kw_nodes(c['tag'], tests)
            assert ALL.shape[5] == len(v['kw']), (k, ALL.shape, v['kw'])
            v['pf'], totf = ER.post_fpm_joint(ALL, LNPI, lse)
            v['totJ'] = float(logsumexp(J))
            v['totf'] = totf
            v['pws'] = ER.post_shared(J, 'ws')
            v['pkw'] = ER.post_shared(J, 'kw')
            lza = logsumexp(J, axis=(1, 2, 3, 4))
            v['pa'] = np.exp(lza - logsumexp(lza))
            lzc = logsumexp(J, axis=(0, 2, 3, 4))
            v['pfc'] = np.exp(lzc - logsumexp(lzc))
            # the per-bin tables (the leg of calcs/stage4qg_split.py)
            d = SP.run_leg(tmp, dict(key=k, law=c['law'], seed=SEED, f=c['f']))
            ALLb = d['ALLb']
            assert np.array_equal(d['LNPI'], LNPI)
            v['dsb'] = float(np.max(np.abs(ALLb.sum(axis=-1) - ALL)))
            Jeq = SP.combine(ALLb, LNPI, SP.TUP_EQ, False)
            v['deq'] = abs(float(logsumexp(Jeq)) - v['totJ'])
            v['lzb'] = lnz_bins(SP, ALLb, LNPI)
            del ALLb, d
            vals[k] = v

    da = max(abs(vals[c['key']]['aJ'] - vals[c['key']]['A']) for c in cells)
    check('P01', da <= 1e-6,
          f"the amplitude of the kept-axis sum equals the reader's A in every "
          f"run: largest |difference| {da:.2e} (bar 1e-6)")
    dt = max(abs(vals[c['key']]['totf'][q] - vals[c['key']]['totJ'])
             for c in cells for q in CLEAN)
    check('P02', dt <= 1e-8,
          f"the per-stratum noise posterior sums to the same total as the "
          f"shared one: largest |difference| in lnZ {dt:.2e} (bar 1e-8)")
    ds = max(vals[c['key']]['dsb'] for c in cells)
    check('SB', ds <= TOL,
          f"the per-bin tables of the leg of calcs/stage4qg_split.py sum over "
          f"the four separation bins to the reader's table, every run: "
          f"largest |difference| {ds:.2e} (bar {TOL:g})")
    de = max(vals[c['key']]['deq'] for c in cells)
    check('EQ', de <= 1e-8,
          f"the per-bin combiner with WS forced equal in the four bins returns "
          f"the reader's totJ, every run: largest |difference| {de:.2e} (bar "
          f"1e-8)")

    # ------------------------------------------------ check (i)
    com, _ = parse_read(COMMITTED)
    ok_i = True
    for name, law, tag in REFS:
        v = vals[name]
        mine = dict(E=f"{v['E']:.5f}", E10=f"{v['E10']:.5f}", A=f"{v['A']:.6f}")
        bad = [x for x in ('E', 'E10', 'A') if mine[x] != com[name][x]]
        ok_i &= not bad
        check(f"i-{name}", not bad,
              f"{name} read here: E {mine['E']}, E10 {mine['E10']}, A "
              f"{mine['A']}; printed in {COMMITTED}: E {com[name]['E']}, E10 "
              f"{com[name]['E10']}, A {com[name]['A']}"
              + (f"; differing: {bad}" if bad else ''))
        post = dict(pa=fmt(v['pa'], v['agrid']), pfc=fmt(v['pfc'], FCN),
                    pws=fmt(v['pws'], WS_J))
        for q in CLEAN:
            post[f'fpm{q}'] = fmt(v['pf'][q], FPM_J)
        badp = [x for x in post if post[x] != com[name].get(x)]
        check(f"i-{name}-post", not badp,
              f"(extra) {name}: the printed posteriors of amplitude, companion "
              f"fraction, WS and the FPM of Q1-Q3 equal those of {COMMITTED} "
              f"in every printed digit"
              + (f"; differing: {badp}" if badp else ''))
        ok_i &= not badp
    out('')

    # ------------------------------------------------ per run
    out("PER RUN (corrected velocities), each beside its reference run at the "
        "near-parabolic weight 0.30 and KW 0.7, 1.0, 1.4 (R6 and R8 beside R0, "
        "R7 beside R2; R0 and R2 printed first)")
    for c in cells:
        v = vals[c['key']]
        assert v['fpm'] == FPM_J and v['nws'] == len(WS_J), (v['fpm'], v['nws'])
        r = vals[c['ref']] if c['ref'] else None
        rn = c['ref']
        what = {None: 'weight 0.30, KW 0.7/1.0/1.4', 'V': 'weight 0.10',
                'K': 'KW ' + '/'.join(f'{x:g}' for x in v['kw'])}[c['part']]
        if r is None:
            out(f"  {c['name']} ({c['law']} 31, {what}, tag {c['tag']}): E "
                f"{v['E']:.5f} (reference); E10 {v['E10']:.5f} (reference); A "
                f"{v['A']:.6f} (reference)")
        else:
            out(f"  {c['name']} ({c['law']} 31, {what}, tag {c['tag']}): E "
                f"{v['E']:.5f} ({rn} {r['E']:.5f}, change {v['E'] - r['E']:+.5f})"
                f"; E10 {v['E10']:.5f} ({rn} {r['E10']:.5f}); A {v['A']:.6f} "
                f"({rn} {r['A']:.6f}, change {v['A'] - r['A']:+.6f})")
        out(f"    amplitude posterior: {fmt(v['pa'], v['agrid'])}")
        if r is not None:
            out(f"      ({rn}: {fmt(r['pa'], r['agrid'])})")
        out(f"    share of the amplitude posterior on 0: {float(v['pa'][0]):.4f}"
            f" (node {float(v['agrid'][0]):g})")
        out(f"    companion-fraction posterior: {fmt(v['pfc'], FCN)}")
        if r is not None:
            out(f"      ({rn}: {fmt(r['pfc'], FCN)})")
        for q in CLEAN:
            w = v['pf'][q]
            mean = float(np.sum(w*np.asarray(FPM_J)))
            tail = ''
            if r is not None:
                tail = f" ({rn} {float(np.sum(r['pf'][q]*np.asarray(FPM_J))):.4f})"
            out(f"    FPM of Q{q + 1} in the joint fit: {fmt(w, FPM_J)}; mean "
                f"{mean:.4f}{tail}; largest on {FPM_J[int(np.argmax(w))]:g}")
        out(f"    WS: {fmt(v['pws'], WS_J)}; largest on "
            f"{WS_J[int(np.argmax(v['pws']))]:g}")
        if r is not None:
            out(f"      ({rn}: {fmt(r['pws'], WS_J)})")
        out(f"    KW: {fmt(v['pkw'], v['kw'])}; largest on "
            f"{v['kw'][int(np.argmax(v['pkw']))]:g}")
        if r is not None:
            out(f"      ({rn}: {fmt(r['pkw'], r['kw'])})")
        out(f"    totJ (lnZ before normalization) {v['totJ']:.5f}; KW nodes "
            f"{len(v['kw'])}; per separation bin lnZ_b " + ', '.join(
                f"{SBN[b]} {v['lzb'][b]:.5f}" for b in range(NB)))
    out('')

    # ------------------------------------------------ lines
    rd = {c['name'] for c in present}
    out("LINES (applied mechanically, word for word as in the plan)")
    lv = None
    if not ok_i:
        out("  check (i) FAILED: no line is applied (the reader does not "
            "return the committed values).")
    else:
        if {'R6', 'R7'} <= rd:
            p0 = [float(vals[n]['pa'][0]) for n in ('R6', 'R7')]
            es = [vals[n]['E'] for n in ('R6', 'R7')]
            for n in ('R6', 'R7'):
                assert float(vals[n]['agrid'][0]) == 0.0
            lz, lx = zline(p0), xline(es)
            lv = (lz, lx)
            out(f"  V1, zero preferred (line Z, share on 0 at least 0.90 / 0.50 "
                f"in both runs): {lz} (R6 {p0[0]:.4f}, R7 {p0[1]:.4f})")
            out(f"  V1, the exclusion of 0.5 (line X, E at least 5 / at least 0 "
                f"in both runs): {lx} (R6 {es[0]:.5f}, R7 {es[1]:.5f})")
        else:
            out(f"  V1 not decided: it needs R6 and R7; read: "
                f"{', '.join(sorted(rd & {'R6', 'R7'})) or 'neither'}")
        if 'R8' in rd:
            v = vals['R8']
            w, g = v['pkw'], v['kw']
            assert float(v['agrid'][0]) == 0.0
            im = int(np.argmax(w))
            lowest = min(g)
            il = g.index(lowest)
            if float(w[il]) >= 0.50 or im == il:
                k2 = 'CARRIED'
            elif g[im] in (0.35, 0.5):
                k2 = 'BRACKETED'
            else:
                k2 = 'NEITHER (posterior printed)'
            out(f"  K2, the wobble factor (CARRIED if {lowest:g} holds 0.50 or "
                f"more or the largest share; BRACKETED if the largest share is "
                f"on 0.35 or 0.5): {k2}; posterior {fmt(w, g)}; on {lowest:g} "
                f"{float(w[il]):.4f}; largest on {g[im]:g}")
            p0 = float(v['pa'][0])
            out(f"  K3, zero preferred (line Z for this family): {zline([p0])} "
                f"(share on 0 {p0:.4f})")
            out(f"  K3, the exclusion of 0.5 (line X for this family): "
                f"{xline([v['E']])} (E {v['E']:.5f})")
        else:
            out("  K2, K3 not decided: R8 not read")
    out('')

    # ------------------------------------------------ log-evidence
    out("PRINTED WITHOUT A LINE: the difference of the log-evidence of the "
        "clean strata (variable totJ of calcs/stage4qg_read.py = logsumexp of "
        "ER.joint, the joint posterior before normalization; normalized here "
        "by the flat prior over each run's own KW nodes: lnZ = totJ - ln(n_KW)"
        "; the other node counts are the same in both runs). Positive = the "
        "run fits the clean strata better than its reference.")
    dlz = {}
    for c in present:
        v, r = vals[c['name']], vals[c['ref']]
        raw = v['totJ'] - r['totJ']
        nk, nr = len(v['kw']), len(r['kw'])
        corr = -np.log(nk) + np.log(nr)
        dlz[c['name']] = raw + corr
        rb = v['lzb'] - r['lzb']
        out(f"  {c['name']} minus {c['ref']}: {raw + corr:+.5f} (raw totJ "
            f"difference {raw:+.5f}; KW normalization {corr:+.5f}, nodes {nk} "
            f"against {nr})")
        out(f"    per separation bin (each bin alone, all its nuisances and the "
            f"amplitude marginalized; same normalization; these do not add up "
            f"to the total): " + ', '.join(
                f"{SBN[b]} {rb[b] + corr:+.5f}" for b in range(NB)))
    if not present:
        out("  no run read")
    out('')

    # ------------------------------------------------ statements
    out("THE STATEMENTS OF THE PLAN, as far as the runs read decide them (each "
        "with its probability as written)")
    if lv is not None:
        out(f"  V1 zero REPRODUCED (0.70): "
            f"{'YES' if lv[0] == 'REPRODUCED' else 'NO'}")
        out(f"  V1 the exclusion HOLDS (0.90): "
            f"{'YES' if lv[1] == 'HOLDS' else 'NO'}")
        both = dlz['R6'] > 0 and dlz['R7'] > 0
        out(f"  the clean strata fit the weight 0.10 better than 0.30 "
            f"(difference of log-evidence above zero in both families) (0.55): "
            f"{'YES' if both else 'NO'} (R6 - R0 {dlz['R6']:+.5f}, R7 - R2 "
            f"{dlz['R7']:+.5f})")
    if 'R8' in rd and ok_i:
        v = vals['R8']
        hi = float(np.sum(v['pfc'][2:]))
        out(f"  companion fraction back on 0.20 or above (0.50; read as: the "
            f"share of its posterior on the nodes 0.20 and above is at least "
            f"0.50): {'YES' if hi >= 0.50 else 'NO'} (share {hi:.4f})")
        out(f"  zero preferred at 0.90 or more (0.80): "
            f"{'YES' if float(v['pa'][0]) >= 0.90 else 'NO'}")
        out(f"  E at least 5 (0.95): {'YES' if v['E'] >= 5 else 'NO'}")
    out("  (V2 and K1 are decided by calcs/stage4qg_split3.py)")
    out('')

    nbad = [n for n, ok in CHECKS if not ok]
    out(f"done ({(time.time() - t0) / 60:.1f} min)")
    out(f"checks: {len(CHECKS) - len(nbad)} of {len(CHECKS)} PASS"
        + (f"; FAILED: {', '.join(nbad)}" if nbad else ''))
    with io.open(outabs, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(lines) + '\n')
    print(f"saved: {outp}")
    sys.exit(1 if nbad else 0)


if __name__ == '__main__':
    main()
