# -*- coding: utf-8 -*-
"""
Stage 4QH, the read (plan calcs/stage4qh_spec.md, "What is read, and the
lines": W1, W2, W3, W5; W4 is calcs/stage4qh_synth.py). Stored tables only,
no GPU, EDR3 only, no DR4 table, moves no credence.

Runs (ids of calcs/stage4qh.sh; every run whose four files exist and whose
check lines are on record is read):
  scan of the weight w of the near-parabolic eccentricity component, model
  population (cell) 31:
    simple  w00s c20j0se00, w05s c20j0se05, w15s c20j0se15, w20s c20j0se20
    BE      w00b c20j0be00, w05b c20j0be05, w15b c20j0be15, w20b c20j0be20
  existing nodes (stage 4QG): w = 0.10 R6 c20j0se10 (simple), R7 c20j0be10
    (BE); w = 0.30 R0 c20j0s (simple), R2 c20j0b (BE)
  second model population at w = 0.10: p101s c20j0s101e10, p101b c20j0b101e10
  wobble factor free at w = 0.10 (KW 0.25, 0.35, 0.5, 0.7): k10s c20j0ske10,
    k10b c20j0bke10

THE SHARED-FIT READ is the path of calcs/stage4qg_read2.py, copied in what it
computes: tables rebuilt on pair velocities with the axis turn removed
(ER.run_leg 'off' and 'on' of calcs/stage4qf_edges_read.py), E, E10, A from
run11b / run11h of calcs/stage4qe_reads.py with a class serving each run's
own stored file, posteriors from ER.joint / ER.post_shared /
ER.post_fpm_joint. Realization 101 runs go through the same leg (the leg
reads the files named, as calcs/stage4qg_read.py does for R4 and R5); the
fixed arrays are compared with data/stage9{i,j}_tables_<cell>_<law>.npz of
their own cell.
THE SPLIT READ (second width WS own value per separation bin) is the path of
calcs/stage4qg_split3.py: the leg of calcs/stage4qg_split.py (SP.run_leg),
SP.combine with all 256 WS tuples, SP.summarize.

THE LOG-EVIDENCE lnZ of the clean strata of a run = totJ - ln(n_KW), totJ =
logsumexp of ER.joint (calcs/stage4qg_read2.py); constants common to all runs
of the same grids left out, so only differences between runs of one family
and one model population mean anything.

THE WEIGHT MARGINALIZED (W2). For a run w, lzA_w(a) = logsumexp of ER.joint
over every axis but the amplitude, minus ln(n_KW) (so that logsumexp over a
of lzA_w is lnZ_w). With the flat prior over the six weight nodes (its
constant ln 6 cancels):
    lzM(a) = logsumexp over w of lzA_w(a)
    marginal posterior pM(a) = exp(lzM(a) - logsumexp_a lzM)
                            = sum_w exp(lnZ_w) pa_w(a) / sum_w exp(lnZ_w)
                              (the mixture of the six posteriors weighted by
                              exp(lnZ); both forms are computed and compared)
    E of the marginal = -(lzM(0.5) - lzM(0)), the form in which the existing
    readers take E from lnZ(0.5) and lnZ(0); with a single weight it is
    -(lzA_w(0.5) - lzA_w(0)) = that run's E (checked for every run).
    D0 = max over the amplitude nodes above zero of ln pM(a) - ln pM(0).

LINES (calcs/stage4qh_spec.md, applied word for word):
  W1 per family, model population 31: the node of the largest lnZ among 0.00,
     0.05, 0.10, 0.15, 0.20, 0.30. BRACKETED if that node is not 0.00 or 0.30
     and both neighbours are lower by at least 3; AT ZERO if it is 0.00;
     NOT BRACKETED in every other case.
  W2 share on zero of pM: ZERO PREFERRED at 0.90 or more in both families;
     PARTLY at 0.50 or more in both; NOT PREFERRED otherwise. Exclusion of
     0.5: HOLDS if E at least 5 in both, WEAKENED at 0 or more in both, FAILS
     below 0. D0: ZERO DISFAVOURED if at least 10 in both; NOT DISFAVOURED if
     below 3 in at least one; BETWEEN otherwise.
  W3 p101s, p101b: REPRODUCED if in both families the share on zero is below
     0.50 and the largest share is on 0.3 or 0.4; NOT REPRODUCED if the share
     on zero is 0.90 or more in at least one family; MIXED otherwise.
  W5 k10s, k10b: the share on zero and E by the thresholds of W2, per family
     (the "both families" of W2 read as "this family"); the wobble-factor and
     companion-fraction posteriors printed.
A line whose runs are not all read prints "pending" (W1 and W2 print the
table of what exists).

CHECKS:
  (i)   this path returns for R6, R7 the E, E10, A and share on zero printed
        in data/stage4qg_read2.txt, and for R0, R2 those printed in
        data/stage4qg_read_all.txt, to every printed digit;
  (ii)  the split values of R6, R7 (E, E10, A, share on zero, the amplitude
        posterior and the WS posterior of each separation bin) equal
        data/stage4qg_split3.txt to every printed digit;
  (iii) per run: stored (eta, wr) of both tables = (1.05, w as set); the KW
        axis length of both tables = the node list used (0.7, 1.0, 1.4; for
        k10s / k10b 0.25, 0.35, 0.5, 0.7, compared with KW_NEW of
        calcs/stage4qg_runk.py); the queue log line(s): R6, R7 check V0 in
        data/stage4qg.log (rule of calcs/stage4qg_read2.py); new runs check
        W0 (PASS), p101. also P0 (a line without the word FAIL; printed),
        k10. also K0 (PASS), in data/stage4qh.log. A run failing (iii) is not
        read.
  machinery: Q01, P01, P02 of calcs/stage4qg_read2.py; EJ (E from the joint
  equals the reader's E, 1e-6); S0b (per-bin tables sum to the reader's
  table, 1e-9); S0 (split combiner with WS forced equal returns the shared
  E and share on zero, 1e-8); W2-mix (the two forms of pM agree, 1e-12);
  W2-one (with a single weight the marginal returns that run's E and
  amplitude posterior, every run, 1e-9).

run from the repository root:
  py -X utf8 calcs/stage4qh_read.py
writes data/stage4qh_read.txt; an existing output is never overwritten (env
S4QH_READ_OUT=<path> for another name; S4QH_QLOG=<path> replaces
data/stage4qh.log for a test, only with the output outside data/)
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
sys.path.insert(0, HERE)
import stage4qg_read2 as G2           # noqa: E402  (definitions only)

TOL = 1e-9
ETA = 1.05
FPM_J, WS_J, FCN, SBN, CLEAN, NB = (G2.FPM_J, G2.WS_J, G2.FCN, G2.SBN,
                                    G2.CLEAN, G2.NB)
KW_STD = list(G2.KW_DEFAULT)
KW_K = [0.25, 0.35, 0.5, 0.7]
QLOG_H = 'data/stage4qh.log'
QLOG_G = 'data/stage4qg.log'
READ2 = 'data/stage4qg_read2.txt'
READ_ALL = 'data/stage4qg_read_all.txt'
SPLIT3 = 'data/stage4qg_split3.txt'
WGRID = (0.00, 0.05, 0.10, 0.15, 0.20, 0.30)
FAMS = ('simple', 'BE')
# (id, alias, family, tag, cell, weight, kind, checks of the queue log)
RUNS = [('w30s', 'R0', 'simple', 'c20j0s', 31, 0.30, 'ref', ()),
        ('w30b', 'R2', 'BE', 'c20j0b', 31, 0.30, 'ref', ()),
        ('w10s', 'R6', 'simple', 'c20j0se10', 31, 0.10, 'v', ('V0',)),
        ('w10b', 'R7', 'BE', 'c20j0be10', 31, 0.10, 'v', ('V0',)),
        ('w00s', '', 'simple', 'c20j0se00', 31, 0.00, 'new', ('W0',)),
        ('w05s', '', 'simple', 'c20j0se05', 31, 0.05, 'new', ('W0',)),
        ('w15s', '', 'simple', 'c20j0se15', 31, 0.15, 'new', ('W0',)),
        ('w20s', '', 'simple', 'c20j0se20', 31, 0.20, 'new', ('W0',)),
        ('w00b', '', 'BE', 'c20j0be00', 31, 0.00, 'new', ('W0',)),
        ('w05b', '', 'BE', 'c20j0be05', 31, 0.05, 'new', ('W0',)),
        ('w15b', '', 'BE', 'c20j0be15', 31, 0.15, 'new', ('W0',)),
        ('w20b', '', 'BE', 'c20j0be20', 31, 0.20, 'new', ('W0',)),
        ('p101s', '', 'simple', 'c20j0s101e10', 101, 0.10, 'new', ('W0', 'P0')),
        ('p101b', '', 'BE', 'c20j0b101e10', 101, 0.10, 'new', ('W0', 'P0')),
        ('k10s', '', 'simple', 'c20j0ske10', 31, 0.10, 'new', ('W0', 'K0')),
        ('k10b', '', 'BE', 'c20j0bke10', 31, 0.10, 'new', ('W0', 'K0'))]
lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(s)


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


def show(p):
    """a path as printed: relative to the repository, or its name only"""
    a = os.path.abspath(p if os.path.isabs(p) else os.path.join(ROOT, p))
    if a.lower().startswith(ROOT.lower() + os.sep):
        return os.path.relpath(a, ROOT).replace(os.sep, '/')
    return os.path.basename(a) + ' (outside the repository)'


def label(c):
    return c['id'] + (f" = {c['alias']}" if c['alias'] else '')


def kw_of(rid):
    return list(KW_K) if rid.startswith('k10') else list(KW_STD)


def last_line(qlog, name, tag):
    """the LAST line of the queue log naming the check (word) and the tag
    (token), the matching rule of calcs/stage4qg_read2.py"""
    p = qlog if os.path.isabs(qlog) else os.path.join(ROOT, qlog)
    if not os.path.exists(p):
        return None
    hit = [l for l in io.open(p, encoding='utf-8', errors='replace').read()
           .split('\n') if re.search(G2._tok(name), l)
           and re.search(G2._tok(tag), l)]
    return hit[-1] if hit else None


def gate(c, qlog_h):
    """check (iii) of one run -> True if it may be read"""
    f, rid, tag = c['f'], c['id'], c['tag']
    ok_all = True
    ew = G2.etawr(f)
    ok = all(e == ETA and w == c['w'] for e, w in ew)
    check(f"iii-wr-{rid}", ok,
          f"{label(c)} (tag {tag}): stored (eta, wr) of the 9I and 9J tables "
          f"{ew[0]} and {ew[1]}; needed ({ETA:g}, {c['w']:g})")
    ok_all &= ok
    n9i, n9j = G2.kw_axis_len(f)
    extra = ''
    okk = True
    if rid.startswith('k10'):
        try:
            import stage4qg_runk as RK
            rk = [float(x) for x in RK.KW_NEW]
            okk = rk == KW_K
            extra = f"; KW_NEW of calcs/stage4qg_runk.py {rk}"
        except Exception as e:
            okk = False
            extra = f"; calcs/stage4qg_runk.py does not import ({type(e).__name__})"
    ok = n9i == n9j == len(c['kw']) and okk
    check(f"iii-kw-{rid}", ok,
          f"{label(c)}: stored KW axis length 9I {n9i}, 9J {n9j}; nodes used "
          f"{c['kw']} (constants; the tables store no KW grid){extra}")
    ok_all &= ok
    for ck in c['checks']:
        if ck == 'V0':
            st, l = G2.log_status(QLOG_G, 'V0', tag)
            good = st == 'PASS'
            src = QLOG_G
        else:
            l = last_line(qlog_h, ck, tag)
            src = show(qlog_h)
            if l is None:
                good, st = False, 'none'
            elif ck == 'P0':
                good = not re.search(r'\bFAIL\b', l)
                st = 'no FAIL' if good else 'FAIL'
            else:
                good = bool(re.search(r'\bPASS\b', l)) and not \
                    re.search(r'\bFAIL\b', l)
                st = 'PASS' if good else 'FAIL'
        check(f"iii-{ck}-{rid}", good,
              f"{label(c)}: check {ck} of tag {tag} in {src}: {st}"
              + (f" (last matching line: {l.strip()[:300]})" if l else
                 " (no line names both)"))
        ok_all &= good
    return bool(ok_all)


# ------------------------------------------------------------ parsers
def parse_split3(path):
    """{name: dict(E, E10, A, p0, pa, ws[0..3])} of calcs/stage4qg_split3.py"""
    txt = io.open(os.path.join(ROOT, path), encoding='utf-8').read()
    got, cur = {}, None
    sect = False
    for l in txt.split('\n'):
        if l.startswith('THE SPLIT READ'):
            sect = True
            continue
        if sect and l.startswith('LINES'):
            break
        if not sect:
            continue
        m = re.match(r'^  (R\d) \(.*?\)(?: \[.*?\])?: E (\S+); E10 (\S+); '
                     r'A (\S+); share on amplitude 0 (\S+)$', l)
        if m:
            cur = m.group(1)
            got[cur] = dict(E=m.group(2), E10=m.group(3), A=m.group(4),
                            p0=m.group(5), ws={})
            continue
        if cur is None:
            continue
        m = re.match(r'^    amplitude posterior: (.*)$', l)
        if m and 'pa' not in got[cur]:
            got[cur]['pa'] = m.group(1)
        m = re.match(r'^    WS in bin (\S+) kAU: (.*?); on 0.10', l)
        if m:
            got[cur]['ws'][m.group(1)] = m.group(2)
    return got


def p0_of(pa_txt):
    m = re.match(r'^0: (\S+?),', pa_txt or '')
    return m.group(1) if m else None


# ------------------------------------------------------------ line words
def zword(p0s):
    if all(p >= 0.90 for p in p0s):
        return 'ZERO PREFERRED'
    if all(p >= 0.50 for p in p0s):
        return 'PARTLY'
    return 'NOT PREFERRED'


def xword(es):
    if all(e >= 5 for e in es):
        return 'HOLDS'
    if all(e >= 0 for e in es):
        return 'WEAKENED'
    return 'FAILS'


def dword(ds):
    if all(d >= 10 for d in ds):
        return 'ZERO DISFAVOURED'
    if any(d < 3 for d in ds):
        return 'NOT DISFAVOURED'
    return 'BETWEEN'


def marginal(lzAs):
    """lzAs: list of lzA_w (amplitude vectors, KW-normalized) -> lzM"""
    return logsumexp(np.array(lzAs), axis=0)


def msumm(lzM, agrid):
    i0 = int(np.argmin(np.abs(agrid - 0.0)))
    i5 = int(np.argmin(np.abs(agrid - 0.5)))
    assert agrid[i0] == 0.0 and abs(agrid[i5] - 0.5) < 1e-12
    pm = np.exp(lzM - logsumexp(lzM))
    lp = np.log(pm)
    above = [i for i in range(len(agrid)) if agrid[i] > 0]
    ia = above[int(np.argmax([lp[i] for i in above]))]
    d0 = float(lp[ia] - lp[i0])
    return dict(pm=pm, p0=float(pm[i0]), E=-float(lzM[i5] - lzM[i0]), D0=d0,
                D0at=float(agrid[ia]), A=float(np.sum(pm*agrid)))


# ------------------------------------------------------------ main
def main():
    for k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_ROT',
              'S4QE_STRATA', 'S4QE_STRATA_DIR', 'S4QE_OUT', 'S4QF_OUT',
              'S4QF_EDGES_STANDIN', 'S4QG_STANDIN'):
        if k in os.environ:
            sys.exit(f"stage 4QH read: unset {k} and run again")
    outp = (os.environ.get('S4QH_READ_OUT', '') or 'data/stage4qh_read.txt'
            ).replace('\\', '/')
    outabs = outp if os.path.isabs(outp) else os.path.join(ROOT, outp)
    if os.path.exists(outabs):
        sys.exit("stage 4QH read: the output exists and is not overwritten; "
                 "name a new output with env S4QH_READ_OUT")
    qlog_h = os.environ.get('S4QH_QLOG', '') or QLOG_H
    if qlog_h != QLOG_H:
        assert not os.path.abspath(outabs).lower().startswith(
            os.path.join(ROOT, 'data').lower()), 'S4QH_QLOG needs a test output'
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    t0 = time.time()
    os.chdir(ROOT)
    import dr4_t3_read as R           # no pairs are loaded in this process
    import stage4qe_reads as M        # its readers, parsers and Tables
    import stage4qf_edges_read as ER  # the legs and the posteriors
    import stage4qg_split as SP       # the per-bin leg, combiner, summary
    assert not M.ALT and ER.SEED == 31
    lse = R.C11B['lse_cells']

    out(f"STAGE 4QH, the read (plan calcs/stage4qh_spec.md, lines W1, W2, W3, "
        f"W5; W4 in calcs/stage4qh_synth.py). Script calcs/stage4qh_read.py. "
        f"Run {stamp}. Stored tables only; EDR3 only; no DR4 table; no GPU; "
        f"moves no credence."
        + ("" if qlog_h == QLOG_H else
           f" TEST READ (queue log replaced by {show(qlog_h)})."))
    out("Shared-fit read: the path of calcs/stage4qg_read2.py (tables rebuilt "
        "on pair velocities with the axis turn removed, T3_ROT=1; E, E10, A "
        "by the sources of calcs/stage11b_r1read.py and "
        "calcs/stage11h_fcompladder.py as calcs/stage4qe_reads.py runs them; "
        "Q1-Q3 jointly, FPM and SQ per stratum, FC FF KW WS shared, measured "
        "companion prior, flat over the 13 amplitude nodes and every nuisance "
        "node). Split read: the path of calcs/stage4qg_split3.py (WS own value "
        "per separation bin 0.2-2, 2-6, 6-20, 20-50 kAU, flat over its nodes "
        "in each bin).")
    out("E = -(lnZ(0.5) - lnZ(0)); E10 = the same at companion node 0.10; A = "
        "marginal amplitude; p0 = share of the amplitude posterior on 0. lnZ "
        "= totJ - ln(n_KW) (totJ = logsumexp of the joint of the clean strata"
        "; constants common to runs of the same grids left out: only "
        "differences within one family and one model population mean "
        "anything). Joint noise grid FPM " + ', '.join(f'{x:g}' for x in FPM_J)
        + "; WS " + ', '.join(f'{x:g}' for x in WS_J) + " km/s.")
    out("The weight marginalized (W2): lzA_w(a) = logsumexp of the joint over "
        "every axis but the amplitude, minus ln(n_KW); lzM(a) = logsumexp over "
        "the six weights of lzA_w(a) (flat prior over the six nodes; its ln 6 "
        "cancels); pM = exp(lzM - logsumexp lzM) = the mixture of the six "
        "amplitude posteriors weighted by exp(lnZ_w); E of the marginal = "
        "-(lzM(0.5) - lzM(0)); D0 = largest ln pM(a) - ln pM(0) over a > 0.")
    kws = G2.kw_default_from_source()
    check('kw-source', kws == KW_STD,
          f"the KW grid of calcs/stage9i_finealpha.py {kws} equals the "
          f"constant {KW_STD} used for every run but k10s, k10b")

    # ------------------------------------------------ runs and gates
    cells, absent, held = [], [], []
    for rid, alias, law, tag, seed, w, kind, cks in RUNS:
        f = G2.files31(tag, law, 'data', seed=seed)
        c = dict(key=rid, id=rid, alias=alias, law=law, tag=tag, seed=seed,
                 w=w, kind=kind, checks=cks, f=f, kw=kw_of(rid))
        if not all(os.path.exists(p) for p in f.values()):
            if kind == 'ref' or kind == 'v':
                sys.exit(f"stage 4QH read: the files of {label(c)} are absent")
            absent.append(rid)
            continue
        if gate(c, qlog_h):
            cells.append(c)
        else:
            held.append(rid)
    out("runs read: " + ', '.join(f"{label(c)} ({c['law']} {c['seed']}, w "
                                  f"{c['w']:.2f}, tag {c['tag']})"
                                  for c in cells)
        + "; files absent (pending): " + (', '.join(absent) or 'none')
        + "; held by a failed check (iii): " + (', '.join(held) or 'none'))
    out('')
    byid = {c['id']: c for c in cells}

    vals = {}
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
        del B

        tape = M.Tape()
        S12, _ = M.take12(R, tape)
        zref = {}
        for c in cells:
            for kind in 'ij':
                kk = (kind, c['law'], c['seed'])
                if kk not in zref:
                    with np.load(f"data/stage9{kind}_tables_{c['seed']}_"
                                 f"{c['law']}.npz", allow_pickle=True) as z:
                        zref[kk] = {k_: z[k_] for k_ in
                                    ('A_FINE', 'A_EXT', 'LNPI') if k_ in z.files}

        class OwnTables(M.Tables):
            """the class of stage4qe_reads, serving the run's own stored file
            (as in calcs/stage4qg_read2.py)"""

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

        for c in cells:
            k = c['key']
            with np.load(c['f']['t9i']) as z_, np.load(c['f']['t9j']) as y_:
                zi = {k_: z_[k_] for k_ in ('A_FINE', 'LNPI', 'FPM')}
                zj = {k_: y_[k_] for k_ in ('A_EXT', 'LNPI')}
            for kind, z, keys in (('i', zi, ('A_FINE', 'LNPI')),
                                  ('j', zj, ('A_EXT', 'LNPI'))):
                for key in keys:
                    assert np.array_equal(
                        z[key], zref[(kind, c['law'], c['seed'])][key]), \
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
                     j=jv, aJ=aJ, agrid=agrid, LNPI=np.asarray(LNPI))
            v['fpm'] = [float(x) for x in zi['FPM']]
            v['nws'] = ALL.shape[7]
            assert ALL.shape[5] == len(c['kw']), (k, ALL.shape, c['kw'])
            v['pf'], totf = ER.post_fpm_joint(ALL, LNPI, lse)
            v['totJ'] = float(logsumexp(J))
            v['totf'] = totf
            v['lnZ'] = v['totJ'] - float(np.log(len(c['kw'])))
            v['pws'] = ER.post_shared(J, 'ws')
            v['pkw'] = ER.post_shared(J, 'kw')
            lza = logsumexp(J, axis=(1, 2, 3, 4))
            v['lzA'] = lza - float(np.log(len(c['kw'])))
            v['pa'] = np.exp(lza - logsumexp(lza))
            lzc = logsumexp(J, axis=(0, 2, 3, 4))
            v['pfc'] = np.exp(lzc - logsumexp(lzc))
            i0 = int(np.argmin(np.abs(agrid)))
            i5 = int(np.argmin(np.abs(agrid - 0.5)))
            assert agrid[i0] == 0.0 and abs(agrid[i5] - 0.5) < 1e-12
            v['EJ'] = -float(lza[i5] - lza[i0])
            v['p0'] = float(v['pa'][i0])
            # the split read (the leg of calcs/stage4qg_split.py)
            d = SP.run_leg(tmp, dict(key=k, law=c['law'], seed=c['seed'],
                                     f=c['f']))
            ALLb = d['ALLb']
            assert np.array_equal(d['LNPI'], LNPI)
            assert np.array_equal(np.asarray(d['gS'], float), agrid)
            v['dsb'] = max(float(np.max(np.abs(ALLb.sum(axis=-1) - ALL))),
                           float(np.max(np.abs(ALLb.sum(axis=-1) - d['full']))))
            seq = SP.summarize(SP.combine(ALLb, LNPI, SP.TUP_EQ, False),
                               agrid, SP.TUP_EQ)
            v['deq'] = max(abs(seq['E'] - v['EJ']), abs(seq['p0'] - v['p0']))
            Js = SP.combine(ALLb, LNPI, SP.TUP_ALL, False)
            v['sp'] = SP.summarize(Js, agrid, SP.TUP_ALL)
            del ALLb, d, Js, J
            vals[k] = v
        del A

    # ------------------------------------------------ machinery checks
    da = max(abs(vals[c['key']]['aJ'] - vals[c['key']]['A']) for c in cells)
    check('P01', da <= 1e-6,
          f"the amplitude of the kept-axis sum equals the reader's A in every "
          f"run: largest |difference| {da:.2e} (bar 1e-6)")
    dt = max(abs(vals[c['key']]['totf'][q] - vals[c['key']]['totJ'])
             for c in cells for q in CLEAN)
    check('P02', dt <= 1e-8,
          f"the per-stratum noise posterior sums to the same total as the "
          f"shared one: largest |difference| in lnZ {dt:.2e} (bar 1e-8)")
    de = max(abs(vals[c['key']]['EJ'] - vals[c['key']]['E']) for c in cells)
    check('EJ', de <= 1e-6,
          f"E from the joint (-(lzA(0.5) - lzA(0)), the form used for the "
          f"marginal) equals the reader's E in every run: largest |difference|"
          f" {de:.2e} (bar 1e-6; the reader's value is parsed from its text)")
    ds = max(vals[c['key']]['dsb'] for c in cells)
    check('S0b', ds <= TOL,
          f"the per-bin tables of the leg of calcs/stage4qg_split.py sum over "
          f"the four separation bins to the reader's table and to the full "
          f"product of the same leg, every run: largest |difference| "
          f"{ds:.2e} (bar {TOL:g})")
    dq = max(vals[c['key']]['deq'] for c in cells)
    check('S0', dq <= 1e-8,
          f"the split combiner with WS forced equal in the four bins returns "
          f"the shared E and share on zero, every run: largest |difference| "
          f"{dq:.2e} (bar 1e-8)")

    # ------------------------------------------------ check (i)
    com2, si2 = G2.parse_read(READ2)
    comA, siA = G2.parse_read(READ_ALL)
    assert not si2 and not siA
    ok_i = True
    for rid, alias, src, com in (('w10s', 'R6', READ2, com2),
                                 ('w10b', 'R7', READ2, com2),
                                 ('w30s', 'R0', READ_ALL, comA),
                                 ('w30b', 'R2', READ_ALL, comA)):
        v = vals[rid]
        mine = dict(E=f"{v['E']:.5f}", E10=f"{v['E10']:.5f}", A=f"{v['A']:.6f}",
                    p0=f"{v['p0']:.4f}")
        theirs = dict(com[alias])
        theirs['p0'] = p0_of(theirs.get('pa'))
        bad = [x for x in mine if mine[x] != theirs.get(x)]
        ok_i &= not bad
        check(f"i-{alias}", not bad,
              f"{alias} read here: E {mine['E']}, E10 {mine['E10']}, A "
              f"{mine['A']}, share on 0 {mine['p0']}; printed in {src}: E "
              f"{theirs.get('E')}, E10 {theirs.get('E10')}, A {theirs.get('A')}"
              f", share on 0 {theirs.get('p0')}"
              + (f"; differing: {bad}" if bad else ''))

    # ------------------------------------------------ check (ii)
    s3 = parse_split3(SPLIT3)
    for rid, alias in (('w10s', 'R6'), ('w10b', 'R7')):
        s = vals[rid]['sp']
        ag = vals[rid]['agrid']
        mine = dict(E=f"{s['E']:.5f}", E10=f"{s['E10']:.5f}", A=f"{s['A']:.6f}",
                    p0=f"{s['p0']:.4f}", pa=G2.fmt(s['pa'], ag))
        for j in range(NB):
            mine['ws' + SBN[j]] = G2.fmt(s['pws'][j], WS_J)
        th = dict(s3.get(alias, {}))
        for j in range(NB):
            th['ws' + SBN[j]] = th.get('ws', {}).get(SBN[j])
        bad = [x for x in mine if mine[x] != th.get(x)]
        check(f"ii-{alias}", not bad,
              f"{alias} split read here: E {mine['E']}, E10 {mine['E10']}, A "
              f"{mine['A']}, share on 0 {mine['p0']}, amplitude posterior and "
              f"WS posterior of the four bins; {SPLIT3}: E {th.get('E')}, E10 "
              f"{th.get('E10')}, A {th.get('A')}, share on 0 {th.get('p0')}"
              + (f"; differing: {bad}" if bad else '; every printed digit the '
                 'same'))
    out('')

    # ------------------------------------------------ per run
    out("PER RUN (corrected velocities). Line 'RUN': the shared fit; line "
        "'SPLIT': WS own value per separation bin.")
    for c in cells:
        v = vals[c['key']]
        assert v['fpm'] == FPM_J and v['nws'] == len(WS_J), (v['fpm'], v['nws'])
        ag = v['agrid']
        out(f"  RUN {c['id']} ({c['law']} {c['seed']}, w {c['w']:.2f}, KW "
            + '/'.join(f'{x:g}' for x in c['kw'])
            + (f", = {c['alias']}" if c['alias'] else '')
            + f", tag {c['tag']}): E {v['E']:.5f}; E10 {v['E10']:.5f}; A "
            f"{v['A']:.6f}; share on 0 {v['p0']:.4f}; lnZ {v['lnZ']:.5f}")
        out(f"    amplitude posterior: {G2.fmt(v['pa'], ag)}; largest on "
            f"{float(ag[int(np.argmax(v['pa']))]):g}")
        out(f"    companion-fraction posterior: {G2.fmt(v['pfc'], FCN)}")
        for q in CLEAN:
            w = v['pf'][q]
            out(f"    FPM of Q{q + 1} in the joint fit: {G2.fmt(w, FPM_J)}; "
                f"mean {float(np.sum(w*np.asarray(FPM_J))):.4f}")
        out(f"    WS: {G2.fmt(v['pws'], WS_J)}; largest on "
            f"{WS_J[int(np.argmax(v['pws']))]:g}")
        out(f"    KW: {G2.fmt(v['pkw'], c['kw'])}; largest on "
            f"{c['kw'][int(np.argmax(v['pkw']))]:g}")
        out(f"    totJ {v['totJ']:.5f}; n_KW {len(c['kw'])}")
        s = v['sp']
        out(f"  SPLIT {c['id']}: E {s['E']:.5f}; E10 {s['E10']:.5f}; A "
            f"{s['A']:.6f}; share on 0 {s['p0']:.4f}; largest WS node per bin "
            + ', '.join(f"{SBN[j]} {WS_J[int(np.argmax(s['pws'][j]))]:g}"
                        for j in range(NB)))
        out(f"    amplitude posterior: {G2.fmt(s['pa'], ag)}")
        for j in range(NB):
            out(f"    WS in bin {SBN[j]} kAU: {G2.fmt(s['pws'][j], WS_J)}")
    out('')

    # ------------------------------------------------ W1 and W2
    ident = [n for n, ok in CHECKS if n.startswith(('i-', 'ii-', 'Q01', 'P01',
                                                    'P02', 'EJ', 'S0'))
             and not ok]
    out("LINES (calcs/stage4qh_spec.md, applied word for word)")
    if ident:
        out(f"  an identity check FAILED ({', '.join(ident)}): no line is "
            f"applied; the numbers below are description only.")

    def lw(word):
        return 'NOT APPLIED (an identity check failed)' if ident else word
    scan = {}
    for law in FAMS:
        scan[law] = {}
        for c in cells:
            if c['law'] == law and c['seed'] == 31 and \
                    not c['id'].startswith('k10'):
                scan[law][round(c['w'], 2)] = c['id']
    complete = {law: all(round(w, 2) in scan[law] for w in WGRID)
                for law in FAMS}
    w1 = {}
    for law in FAMS:
        have = [w for w in WGRID if round(w, 2) in scan[law]]
        lz = {w: vals[scan[law][round(w, 2)]]['lnZ'] for w in have}
        top = max(lz.values())
        out(f"  W1 [{law}] lnZ against the weight (model population 31; "
            f"difference to the largest present):")
        for w in WGRID:
            if w in lz:
                out(f"      w {w:.2f} ({scan[law][round(w, 2)]}): lnZ "
                    f"{lz[w]:.5f}; difference {lz[w] - top:+.5f}")
            else:
                out(f"      w {w:.2f}: pending")
        if not complete[law]:
            out(f"    W1 [{law}]: pending ({6 - len(have)} of the six weights "
                f"not read)")
            continue
        ws = list(WGRID)
        im = int(np.argmax([lz[w] for w in ws]))
        wb = ws[im]
        if wb == 0.00:
            word = 'AT ZERO'
        elif wb != 0.30 and lz[ws[im - 1]] <= lz[wb] - 3 and \
                lz[ws[im + 1]] <= lz[wb] - 3:
            word = 'BRACKETED'
        else:
            word = 'NOT BRACKETED'
        nb = '' if wb in (0.00, 0.30) else (
            f"; neighbours {ws[im - 1]:.2f} lower by "
            f"{lz[wb] - lz[ws[im - 1]]:.5f}, {ws[im + 1]:.2f} lower by "
            f"{lz[wb] - lz[ws[im + 1]]:.5f} (needed 3 each)")
        w1[law] = (word, wb)
        out(f"    W1 [{law}]: largest lnZ at w {wb:.2f}{nb} -> {lw(word)}")
    out('')

    # W2
    m2 = {}
    for law in FAMS:
        ids = [scan[law][round(w, 2)] for w in WGRID if round(w, 2) in scan[law]]
        ag = vals[ids[0]]['agrid']
        for i in ids:
            assert np.array_equal(vals[i]['agrid'], ag)
        samep = all(np.array_equal(vals[i]['LNPI'], vals[ids[0]]['LNPI'])
                    for i in ids)
        lzM = marginal([vals[i]['lzA'] for i in ids])
        ms = msumm(lzM, ag)
        lnz = np.array([vals[i]['lnZ'] for i in ids])
        wpost = np.exp(lnz - logsumexp(lnz))
        mix = np.sum(wpost[:, None]*np.array([vals[i]['pa'] for i in ids]),
                     axis=0)
        dmix = float(np.max(np.abs(mix - ms['pm'])))
        check(f"W2-mix-{law}", dmix <= 1e-12,
              f"[{law}] pM by logsumexp of lzA_w against the mixture of the "
              f"posteriors weighted by exp(lnZ_w): largest |difference| "
              f"{dmix:.2e} (bar 1e-12; {len(ids)} weights)")
        m2[law] = dict(ms=ms, ids=ids, ag=ag, wpost=wpost)
        out(f"  W2 [{law}] the amplitude with the weight marginalized over "
            f"{'the six' if complete[law] else 'the PRESENT'} weights ("
            + ', '.join(f"{byid[i]['w']:.2f}" for i in ids)
            + f"){'' if complete[law] else ' (INCOMPLETE: description only)'}"
            f"; the companion prior LNPI is {'the same' if samep else 'NOT the same'}"
            f" in these runs")
        out(f"      posterior of the weight (flat prior): " + ', '.join(
            f"{byid[i]['w']:.2f}: {p:.4f}" for i, p in zip(ids, wpost)))
        out(f"      marginal amplitude posterior: {G2.fmt(ms['pm'], ag)}")
        out(f"      share on 0 {ms['p0']:.4f}; E {ms['E']:.5f}; D0 "
            f"{ms['D0']:.5f} (on {ms['D0at']:g}); A {ms['A']:.6f}")
    # W2-one: with a single weight the marginal returns that run's E
    worst = 0.0
    bad1 = []
    for c in cells:
        v = vals[c['key']]
        ms = msumm(marginal([v['lzA']]), v['agrid'])
        d = max(abs(ms['E'] - v['EJ']), float(np.max(np.abs(ms['pm'] - v['pa']))))
        worst = max(worst, d)
        if f"{ms['E']:.5f}" != f"{v['E']:.5f}":
            bad1.append(c['id'])
    check('W2-one', worst <= TOL and not bad1,
          f"the marginal over a single weight returns that run's E (and "
          f"amplitude posterior), every run read: largest |difference| "
          f"{worst:.2e} against E from the joint (bar {TOL:g}); E as printed "
          f"(5 decimals) equal to the reader's in every run"
          + (f"; differing: {bad1}" if bad1 else ''))
    if all(complete.values()):
        p0s = [m2[law]['ms']['p0'] for law in FAMS]
        es = [m2[law]['ms']['E'] for law in FAMS]
        d0s = [m2[law]['ms']['D0'] for law in FAMS]
        out(f"    W2 share on zero (0.90 / 0.50 in both families): "
            f"{lw(zword(p0s))} (simple {p0s[0]:.4f}, BE {p0s[1]:.4f})")
        out(f"    W2 exclusion of 0.5 (E at least 5 / at least 0 in both): "
            f"{lw(xword(es))} (simple {es[0]:.5f}, BE {es[1]:.5f})")
        out(f"    W2 the other side (D0 at least 10 in both / below 3 in at "
            f"least one): {lw(dword(d0s))} (simple {d0s[0]:.5f}, BE {d0s[1]:.5f})")
    else:
        out("    W2: pending (needs all six weights in both families; read: "
            + ', '.join(f"{law} {len(m2[law]['ids'])} of 6" for law in FAMS)
            + ")")
    out('')

    # W3
    if 'p101s' in byid and 'p101b' in byid:
        ps = [vals[i]['p0'] for i in ('p101s', 'p101b')]
        tops = [float(vals[i]['agrid'][int(np.argmax(vals[i]['pa']))])
                for i in ('p101s', 'p101b')]
        if all(p < 0.50 for p in ps) and all(round(t, 6) in (0.3, 0.4)
                                             for t in tops):
            w3 = 'REPRODUCED'
        elif any(p >= 0.90 for p in ps):
            w3 = 'NOT REPRODUCED'
        else:
            w3 = 'MIXED'
        out(f"  W3 (second model population at w 0.10): {lw(w3)} (share on zero "
            f"simple {ps[0]:.4f}, BE {ps[1]:.4f}; largest share on "
            f"{tops[0]:g} and {tops[1]:g})")
    else:
        out("  W3: pending (needs p101s and p101b; read: "
            + (', '.join(i for i in ('p101s', 'p101b') if i in byid) or 'neither')
            + ")")
    # W5
    for i in ('k10s', 'k10b'):
        if i not in byid:
            out(f"  W5 [{i}]: pending (not read)")
            continue
        v = vals[i]
        out(f"  W5 [{i}] (wobble factor free at w 0.10, thresholds of W2 for "
            f"this family): share on zero {v['p0']:.4f} -> {lw(zword([v['p0']]))}; "
            f"E {v['E']:.5f} -> {lw(xword([v['E']]))}")
        out(f"      wobble-factor posterior: {G2.fmt(v['pkw'], byid[i]['kw'])}")
        out(f"      companion-fraction posterior: {G2.fmt(v['pfc'], FCN)}")
    out('')

    nbad = [n for n, ok in CHECKS if not ok]
    out(f"done ({(time.time() - t0) / 60:.1f} min)")
    out(f"checks: {len(CHECKS) - len(nbad)} of {len(CHECKS)} PASS"
        + (f"; FAILED: {', '.join(nbad)}" if nbad else ''))
    with io.open(outabs, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(lines) + '\n')
    print(f"saved: {show(outp)}")
    sys.exit(1 if nbad else 0)


if __name__ == '__main__':
    main()
