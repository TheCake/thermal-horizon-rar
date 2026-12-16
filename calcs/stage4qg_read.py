# -*- coding: utf-8 -*-
"""
Stage 4QG, the read (plan calcs/stage4qg_spec.md, section "What is read, and
the lines"; no GPU, EDR3 only, no DR4 table).

Runs of calcs/stage4qg.sh (realization 31, the joint noise grid: FPM 1.2 to
3.0 with 4.2 and 6.0 added, WS 0.0 and 0.045 with 0.10 and 0.20 added):
  R0  simple family, depth term off  (tag c20j0s)
  R1  simple family, depth term on   (tag c20j1s)
  R2  occupation family (BE), off    (tag c20j0b)
  R3  occupation family (BE), on     (tag c20j1b)
Part H (addition of 2026-12-16 07:22 UTC of the plan), realization 101 on
the same joint grid, depth term off:
  R4  simple family                  (tag c20j0s101)
  R5  occupation family (BE)         (tag c20j0b101)
Every run whose four files exist is read, beside the cell of tag c20 of the
same family and realization (for R4 and R5: tag c20, cell 101, the tables
stage 4QF read for realization 101). R4 and R5 are read only if check H1
(calcs/stage4qg_identity.py, run by calcs/stage4qg.sh) is on record as PASS
in data/stage4qg.log; a run that fails H1 is not read. The two cells of tag
c20 for realization 101 are read in every run of this script.

The path is that of calcs/stage4qf_edges_read.py, whose functions are
imported: the stratified tables are rebuilt on pair velocities with the turn
of the axes removed (one child process per state of the switch T3_ROT, the
functions of calcs/dr4_t3_read.py), then read by run11b and run11h of
calcs/stage4qe_reads.py and their parsers, each cell served from its own
stored files.

Per run, on corrected velocities:
  E    = -(lnZ(0.5) - lnZ(0)) of the clean strata Q1-Q3 jointly over the
         measured companion prior;
  E10  = the same at the companion node 0.10;
  A    = the marginal amplitude of the clean strata;
  the posterior of the amplitude and of the companion fraction; the posterior
  of FPM of each clean stratum IN THE JOINT FIT with its mean (beside it, as
  description, the mean of the stratum fitted alone, as the paper prints
  it); the posterior of WS. All in the model of E and A (the combiner of
  calcs/stage11b_r1read.py: Q1-Q3 jointly, FPM and SQ per stratum, the other
  nuisances shared, the measured companion prior, flat over the thirteen
  amplitude nodes).

Lines for a run with the depth term off (R0, R2), per axis, as made exact in
calcs/stage4qf_spec.md (addition of 2026-12-15 07:08 UTC), with the change of
E and A taken against tag c20 of the same family:
  RESOLVED   the two added nodes together hold less than 0.20 of the axis'
             posterior, and E moves by less than 3 and A by less than 0.02;
  BRACKETED  the two added nodes together hold 0.20 or more, the outermost
             added node holds less than 0.50 and the largest posterior is
             not on it;
  CARRIED    the outermost added node holds 0.50 or more, or the largest
             posterior is on it;
  BETWEEN    otherwise;
  WEAKENS    E below 5 or A above 0.05;  FAILS  E below 0.
  For FPM the posterior part is taken per clean stratum and combined as in
  calcs/stage4qf_edges_read.py: CARRIED if it holds in any clean stratum,
  "less than 0.20" only if it holds in every clean stratum.

Lines for a run with the depth term on against the run without it (R1
against R0; R3 against R2), calcs/stage4qg_spec.md:
  GEOMETRY EXPLAINS   with the term, A is at most 0.05 and the largest share
                      of the amplitude posterior is on zero, where without it
                      A was above 0.05; or, if A is at most 0.05 already
                      without it: the posterior mean of FPM of the first and
                      of the third quartile (joint fit) falls by at least 0.5
                      (applied here as: both fall by at least 0.5);
  DOES NOT EXPLAIN    A changes by less than 0.03 and the posterior means of
                      FPM of the first and third quartiles change by less
                      than 0.2 (both);
  PARTLY              otherwise;
  FAILS               in every read, if E is below 0.

Identity of the reader:
  - the cell of tag c20 read by this script returns the committed E, E10, A
    (data/stage4qe_reads_c20.txt, rows U50, U02, U51, column "2.0
    corrected") to every printed digit;
  - the same for the two cells of tag c20 for realization 101 (checks
    R-E-simple-101 ... R-A-BE-101), whose committed values are also those
    printed in data/stage4qf_realizations.txt (simple: E 30.73794, E10
    18.39908, A 0.000070; BE: E 25.90417, E10 13.64522, A 0.007899);
  - R0 RESTRICTED TO THE OLD NODES of both axes (a copy of its four files
    cut to the first six FPM nodes and the first two WS nodes, written to a
    temporary directory outside the repository and removed afterwards)
    returns the same committed values of c20 31 simple to every printed
    digit; R4 and R5, when read, the same against c20 101 of their family.

Lines of part H (R4 and R5 together; printed only when both are read):
  Z  zero preferred: REPRODUCED if the share of the amplitude posterior on
     the node 0 is at least 0.90 in both runs; PARTLY if it is at least 0.50
     in both and below 0.90 in at least one; NOT REPRODUCED if it is below
     0.50 in at least one;
  X  the exclusion of an amplitude of 0.5: HOLDS if E is at least 5 in both
     runs; WEAKENED if E is at least 0 in both and below 5 in at least one;
     FAILS if E is below 0 in at least one;
  F  the floor: REPRODUCED if the second width is BRACKETED (line of stage
     4QF part D, as above, against c20 101 of the family) with its largest
     share on 0.10 in both runs; MOVED otherwise, and the posterior is
     printed.
  The companion-fraction posterior and the noise factor are printed without
  a line.

run from the repository root:  py -X utf8 calcs/stage4qg_read.py
writes data/stage4qg_read.txt; an existing output is never overwritten (a
later read, with more runs present: env S4QG_OUT=data/<new name>.txt)
"""
import datetime
import io
import os
import sys
import tempfile
import time

import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SEED = 31
REF = 'data/stage4qe_reads_c20.txt'
TOL = 1e-9
RUNS4 = [('R0', 'simple', False, 'c20j0s'), ('R1', 'simple', True, 'c20j1s'),
         ('R2', 'BE', False, 'c20j0b'), ('R3', 'BE', True, 'c20j1b')]
SEED_H = 101                                    # part H
RUNS_H = [('R4', 'simple', False, 'c20j0s101'), ('R5', 'BE', False, 'c20j0b101')]
QLOG = 'data/stage4qg.log'
QF_REAL = 'data/stage4qf_realizations.txt'
E31_PLAN = {'simple': 29.47, 'BE': 18.97}       # the plan's values of R0, R2
FPM_J = [1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0]
WS_J = [0.0, 0.045, 0.10, 0.20]
NF_OLD, NW_OLD = 6, 2
FCN = (0.0, 0.10, 0.20, 0.35, 0.50, 0.70)     # as in calcs/stage9i_finealpha.py
CLEAN = (0, 1, 2)
NOT_IN = ("Not in the depth term: the turn of the axes and the "
          "radial-velocity term inside the model's selection step (the "
          "catalogue was cut on the plain difference), and the "
          "radial-velocity term of the pairs without a catalogue radial "
          "velocity.")
lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(s)


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


def cut_old(a):
    """an array with the table axes (A, NQ, FC, FF, FPM, KW, SQ, WS, ...) cut
    to the old nodes of FPM and WS"""
    assert a.shape[4] == len(FPM_J) and a.shape[7] == len(WS_J), a.shape
    sl = [slice(None)]*a.ndim
    sl[4] = slice(0, NF_OLD)
    sl[7] = slice(0, NW_OLD)
    return a[tuple(sl)]


def build_restricted(src, dst):
    """R0's four files cut to the old nodes -> the files dst"""
    for st, keys in (('9i', ('STD', 'SYN')), ('9j', ('STDX',))):
        with np.load(src['t' + st]) as z:
            Z = {k: z[k] for k in z.files}
        for k in keys:
            Z[k] = np.ascontiguousarray(cut_old(Z[k]))
        assert [float(x) for x in Z['FPM']] == FPM_J, Z['FPM']
        Z['FPM'] = Z['FPM'][:NF_OLD]
        np.savez(dst['t' + st], **Z)
        L = np.load(src['l' + st], mmap_mode='r')
        np.save(dst['l' + st], np.ascontiguousarray(cut_old(L)))
        del L


def shares(w, n_old):
    """added share, share of the outermost added node (the last one), whether
    the largest posterior is on it, the node index of the largest"""
    w = np.asarray(w)
    im = int(np.argmax(w))
    return float(w[n_old:].sum()), float(w[-1]), im == len(w) - 1, im


def axis_line(res, dE, dA):
    """res = [(added, outermost, largest on outermost, index)] over the
    posteriors of the axis (one, or one per clean stratum)"""
    carried = any(o >= 0.50 or top for _, o, top, _ in res)
    small = all(a < 0.20 for a, _, _, _ in res)
    if carried:
        return 'CARRIED'
    if small and abs(dE) < 3 and abs(dA) < 0.02:
        return 'RESOLVED'
    if not small:
        return 'BRACKETED'
    return 'BETWEEN'


def fmt(w, grid, nd=4):
    return ', '.join(f"{float(g):g}: {float(x):.{nd}f}" for g, x in zip(grid, w))


def files_s(tag, law, seed, d='data'):
    """the four files of a cell of any realization (the pattern of
    calcs/stage4qf_edges_read.py, files(), whose seed is fixed at 31)"""
    return dict(
        t9i=f'{d}/stage9i_tables_t3{tag}_{seed}_{law}.npz',
        t9j=f'{d}/stage9j_tables_t3{tag}_{seed}_{law}.npz',
        l9i=f'{d}/stage9i_lpp_t3{tag}_{seed}_{law}.npy',
        l9j=f'{d}/stage9j_lpp_t3{tag}_{seed}_{law}.npy')


def h1_on_record(tag):
    """'PASS' | 'FAIL' | 'none': the last line of check H1 of the tag in the
    log of calcs/stage4qg.sh (as the queue itself reads it)"""
    if not os.path.exists(QLOG):
        return 'none'
    hit = [l for l in io.open(QLOG, encoding='utf-8').read().split('\n')
           if f'H1 identity {tag} ' in l]
    if not hit:
        return 'none'
    return 'PASS' if ': PASS' in hit[-1] else 'FAIL'


def qf_quoted(name):
    """the committed value quoted by check NAME of data/stage4qf_realizations.txt"""
    import re
    for l in io.open(QF_REAL, encoding='utf-8').read().split('\n'):
        m = re.match(rf'^{re.escape(name)} PASS: .* against the committed '
                     r'(\S+) ', l)
        if m:
            return m.group(1)
    return None


def ref_key(c):
    """key of the reference cell of tag c20 of a run (same family and
    realization)"""
    return f"c20_{c['law']}" + ('' if c['seed'] == SEED else f"_{c['seed']}")


def main():
    for k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_ROT',
              'S4QE_STRATA', 'S4QE_STRATA_DIR', 'S4QE_OUT', 'S4QF_OUT',
              'S4QF_EDGES_STANDIN'):
        if k in os.environ:
            sys.exit(f"stage 4QG read: unset {k} and run again")
    outp = (os.environ.get('S4QG_OUT', '') or 'data/stage4qg_read.txt'
            ).replace('\\', '/')
    outabs = outp if os.path.isabs(outp) else os.path.join(ROOT, outp)
    if os.path.exists(outabs):
        sys.exit(f"stage 4QG read: {outp} exists and is not overwritten; "
                 f"name a new output with env S4QG_OUT")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    t0 = time.time()
    sys.path.insert(0, HERE)
    os.chdir(ROOT)
    import dr4_t3_read as R           # no pairs are loaded in this process
    import stage4qe_reads as M        # its readers, parsers and Tables
    import stage4qf_realizations_read as QA   # committed(), same_digits()
    import stage4qf_edges_read as ER  # the legs and the posteriors
    assert not M.ALT and ER.SEED == SEED
    lse = R.C11B['lse_cells']

    # tests only: S4QG_STANDIN = a directory outside the repository that
    # holds stand-in files of the runs (the output must then be outside data/)
    sdir = os.environ.get('S4QG_STANDIN', '')
    if sdir:
        assert not os.path.abspath(outabs).lower().startswith(
            os.path.join(ROOT, 'data').lower()), outp
        sdir = os.path.abspath(sdir).replace('\\', '/')
        assert not sdir.lower().startswith(ROOT.replace('\\', '/').lower())
    present, held = [], []
    for name, law, depth, tag in RUNS4:
        f = ER.files(tag, law, sdir) if sdir else ER.files(tag, law)
        if all(os.path.exists(p) for p in f.values()):
            present.append(dict(key=name, name=name, law=law, depth=depth,
                                tag=tag, f=f, seed=SEED))
    for name, law, depth, tag in RUNS_H:
        f = files_s(tag, law, SEED_H, sdir or 'data')
        if all(os.path.exists(p) for p in f.values()):
            h1 = h1_on_record(tag)
            if h1 != 'PASS' and not sdir:
                held.append(f"{name} (tag {tag}): its files exist but check "
                            f"H1 is {'FAIL' if h1 == 'FAIL' else 'not'} on "
                            f"record{'' if h1 == 'FAIL' else ' as PASS'} in "
                            f"{QLOG}; not read")
                continue
            present.append(dict(key=name, name=name, law=law, depth=depth,
                                tag=tag, f=f, seed=SEED_H))
    if not present:
        print("stage 4QG read: no run of the stage exists yet; nothing written")
        return
    fams = [law for law in ('simple', 'BE')
            if any(c['law'] == law and c['seed'] == SEED for c in present)]
    cells = [dict(key=f'c20_{law}', name=f'c20 {law}', law=law, depth=False,
                  tag='c20', f=ER.files('c20', law), seed=SEED) for law in fams]
    # the two cells of realization 101 of tag c20: read in every run (the
    # reference of R4 and R5, and two identity checks of the reader)
    cells += [dict(key=f'c20_{law}_{SEED_H}', name=f'c20 {law} {SEED_H}',
                   law=law, depth=False, tag='c20', seed=SEED_H,
                   f=files_s('c20', law, SEED_H)) for law in ('simple', 'BE')]
    cells += present
    r0 = next((c for c in present if c['name'] == 'R0'), None)
    cuts = [c for c in present if c['name'] in ('R0', 'R4', 'R5')]

    out(f"STAGE 4QG, the read (plan calcs/stage4qg_spec.md). Run {stamp}. "
        "EDR3 only; no DR4 table; no GPU; moves no credence."
        + (" STAND-IN READ (a test of the reader; not a result)."
           if sdir else ""))
    out("Realization 31 (R0 to R3) and 101 (R4, R5, part H; the cells of tag "
        "c20 for 101 are read in every run); joint noise grid (FPM 1.2, 1.5, "
        "1.8, 2.1, 2.4, 3.0 "
        "with 4.2 and 6.0 added; WS 0.0, 0.045 with 0.10 and 0.20 added); "
        "tables rebuilt on pair velocities with the axis turn removed "
        "(T3_ROT=1) and read by the sources of calcs/stage11b_r1read.py and "
        "calcs/stage11h_fcompladder.py as calcs/stage4qe_reads.py runs them.")
    out("E = -(lnZ(0.5) - lnZ(0)), clean strata Q1-Q3 jointly, measured "
        "companion prior; E10 = the same at companion node 0.10; A = marginal "
        "amplitude of the clean strata.")
    out("runs present: " + ', '.join(
        f"{c['name']} ({c['law']}, depth term {'on' if c['depth'] else 'off'}"
        f", tag {c['tag']})" for c in present)
        + "; not present: " + (', '.join(
            n for n, _, _, _ in RUNS4 + RUNS_H
            if not any(c['name'] == n for c in present)) or 'none'))
    for h in held:
        out(h)
    out(NOT_IN)
    out('')

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        tmpf = tmp.replace('\\', '/')
        assert not os.path.abspath(tmp).lower().startswith(ROOT.lower()), tmp
        for c in cuts:
            ko = c['name'].lower() + 'old'
            fr = files_s(ko, c['law'], c['seed'], tmpf)
            build_restricted(c['f'], fr)
            cells.append(dict(key=ko, name=f"{c['name']} cut to the old nodes",
                              law=c['law'], depth=False, tag=ko, f=fr,
                              seed=c['seed']))
        legc = [dict(key=c['key'], law=c['law'], f=c['f']) for c in cells]
        B = ER.run_leg('off', tmp, legc)
        A = ER.run_leg('on', tmp, legc)
        assert int(B['n']) == int(A['n']) == 14071, (B['n'], A['n'])
        dmax = max(float(B['d_' + c['key']]) for c in cells)
        check('Q01', dmax <= TOL,
              f"switch off, the rebuilt strata tables equal the stored tables "
              f"of every cell read: largest |difference| {dmax:.2e} (bar "
              f"{TOL:g} in lnL; {len(cells)} cells)")

        tape = M.Tape()
        S12, _ = M.take12(R, tape)
        zref = {(kind, c['law'], c['seed']): np.load(
            f"data/stage9{kind}_tables_{c['seed']}_{c['law']}.npz",
            allow_pickle=True) for kind in 'ij' for c in cells}

        class OwnTables(M.Tables):
            """the class of stage4qe_reads, serving the cell's own stored
            file (as in calcs/stage4qf_edges_read.py)"""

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
                     j=jv, j10=H[slot]['0.10'][0], aJ=aJ, agrid=agrid)
            v['fpm'] = [float(x) for x in zi['FPM']]
            v['nws'] = ALL.shape[7]
            v['e3'] = {q: ER.e3_mean(ALL, LNPI, q, v['fpm']) for q in CLEAN}
            v['pf'], totf = ER.post_fpm_joint(ALL, LNPI, lse)
            v['totJ'] = float(logsumexp(J))
            v['totf'] = totf
            v['pws'] = ER.post_shared(J, 'ws')
            lza = logsumexp(J, axis=(1, 2, 3, 4))
            v['pa'] = np.exp(lza - logsumexp(lza))
            lzc = logsumexp(J, axis=(0, 2, 3, 4))
            v['pfc'] = np.exp(lzc - logsumexp(lzc))
            vals[k] = v

    da = max(abs(vals[c['key']]['aJ'] - vals[c['key']]['A']) for c in cells)
    check('P01', da <= 1e-6,
          f"the amplitude of the kept-axis sum equals the reader's A in every "
          f"cell: largest |difference| {da:.2e} (bar 1e-6; A is parsed from "
          f"twelve decimals)")
    dt = max(abs(vals[c['key']]['totf'][q] - vals[c['key']]['totJ'])
             for c in cells for q in CLEAN)
    check('P02', dt <= 1e-8,
          f"the per-stratum noise posterior sums to the same total as the "
          f"shared one: largest |difference| in lnZ {dt:.2e} (bar 1e-8)")

    # identity of the reader
    ref = QA.committed()
    for law in fams:
        v = vals[f'c20_{law}']
        for key, nm, x in (('U50', 'E', v['j']), ('U02', 'E10', v['j10']),
                           ('U51', 'A', v['A'])):
            ok, got = QA.same_digits(x, ref[(key, law, SEED)])
            check(f'R-{nm}-{law}', ok,
                  f"c20 {SEED} {law}: {nm} read {got} against the committed "
                  f"{ref[(key, law, SEED)]} ({REF}, {key}, column '2.0 "
                  f"corrected')")
    for law in ('simple', 'BE'):
        v = vals[f'c20_{law}_{SEED_H}']
        for key, nm, x in (('U50', 'E', v['j']), ('U02', 'E10', v['j10']),
                           ('U51', 'A', v['A'])):
            cm = ref[(key, law, SEED_H)]
            ok, got = QA.same_digits(x, cm)
            q4 = qf_quoted(f'R-{nm}-{law}-{SEED_H}')
            check(f'R-{nm}-{law}-{SEED_H}', ok and q4 == cm,
                  f"c20 {SEED_H} {law}: {nm} read {got} against the committed "
                  f"{cm} ({REF}, {key}, column '2.0 corrected'; the value "
                  f"quoted in {QF_REAL}: {q4})")
    if r0 is not None:
        v, vc = vals['r0old'], vals['c20_simple']
        for key, nm, x in (('U50', 'E', v['j']), ('U02', 'E10', v['j10']),
                           ('U51', 'A', v['A'])):
            ok, got = QA.same_digits(x, ref[(key, 'simple', SEED)])
            check(f'I-{nm}', ok,
                  f"R0 cut to the old nodes of FPM and WS: {nm} read {got} "
                  f"against the committed {ref[(key, 'simple', SEED)]} of c20 "
                  f"31 simple ({REF}, {key}, column '2.0 corrected')")
        same = (v['j'] == vc['j'] and v['j10'] == vc['j10']
                and v['A'] == vc['A'])
        check('I-c20', same,
              f"R0 cut to the old nodes reads the same numbers as tag c20 "
              f"read here: lnZ(0.5)-lnZ(0) {v['j']!r} and {vc['j']!r}, at "
              f"node 0.10 {v['j10']!r} and {vc['j10']!r}, A {v['A']!r} and "
              f"{vc['A']!r}")
    for c in cuts:                      # R4, R5 (part H), as R0 above
        if c['name'] == 'R0':
            continue
        v, vc = vals[c['name'].lower() + 'old'], vals[ref_key(c)]
        for key, nm, x in (('U50', 'E', v['j']), ('U02', 'E10', v['j10']),
                           ('U51', 'A', v['A'])):
            cm = ref[(key, c['law'], c['seed'])]
            ok, got = QA.same_digits(x, cm)
            check(f"I-{nm}-{c['name']}", ok,
                  f"{c['name']} cut to the old nodes of FPM and WS: {nm} read "
                  f"{got} against the committed {cm} of c20 {c['seed']} "
                  f"{c['law']} ({REF}, {key}, column '2.0 corrected')")
        same = (v['j'] == vc['j'] and v['j10'] == vc['j10']
                and v['A'] == vc['A'])
        check(f"I-c20-{c['name']}", same,
              f"{c['name']} cut to the old nodes reads the same numbers as tag "
              f"c20 {c['seed']} {c['law']} read here: lnZ(0.5)-lnZ(0) "
              f"{v['j']!r} and {vc['j']!r}, at node 0.10 {v['j10']!r} and "
              f"{vc['j10']!r}, A {v['A']!r} and {vc['A']!r}")
    out('')

    # ---------------------------------------------------------- per run
    out("PER RUN (corrected velocities), each beside tag c20 of the same "
        "family and realization")
    info = {}
    for c in present:
        v, r = vals[c['key']], vals[ref_key(c)]
        cl = 'c20' if c['seed'] == SEED else f"c20 {c['seed']}"
        assert v['fpm'] == FPM_J and v['nws'] == len(WS_J), (v['fpm'], v['nws'])
        dE, dA = v['E'] - r['E'], v['A'] - r['A']
        out(f"  {c['name']} ({c['law']} {c['seed']}, depth term "
            f"{'ON' if c['depth'] else 'off'}, tag {c['tag']}): E {v['E']:.5f} "
            f"({cl} {r['E']:.5f}, change {dE:+.5f}); E10 {v['E10']:.5f} ({cl} "
            f"{r['E10']:.5f}); A {v['A']:.6f} ({cl} {r['A']:.6f}, change "
            f"{dA:+.6f})")
        out(f"    amplitude posterior: {fmt(v['pa'], v['agrid'])}")
        out(f"      ({cl}: {fmt(r['pa'], r['agrid'])})")
        out(f"    companion-fraction posterior: {fmt(v['pfc'], FCN)}")
        out(f"      ({cl}: {fmt(r['pfc'], FCN)})")
        resf, means = [], {}
        for q in CLEAN:
            w = v['pf'][q]
            sh = shares(w, NF_OLD)
            means[q] = float(np.sum(w*np.asarray(FPM_J)))
            mr = float(np.sum(r['pf'][q]*np.asarray(r['fpm'])))
            out(f"    FPM of Q{q + 1} in the joint fit: {fmt(w, FPM_J)}; mean "
                f"{means[q]:.4f} ({cl} {mr:.4f}); added nodes {sh[0]:.4f}, "
                f"on 6.0 {sh[1]:.4f}, largest on {FPM_J[sh[3]]:g}")
            out(f"       Q{q + 1} fitted alone (as the paper prints, "
                f"description): mean {v['e3'][q][1]:.4f} ({cl} "
                f"{r['e3'][q][1]:.4f}), added nodes "
                f"{float(v['e3'][q][0][NF_OLD:].sum()):.4f}")
            resf.append(sh)
        w = v['pws']
        assert len(w) == len(WS_J)
        shw = shares(w, NW_OLD)
        out(f"    WS: {fmt(w, WS_J)}; added nodes {shw[0]:.4f}, on 0.20 "
            f"{shw[1]:.4f}, largest on {WS_J[shw[3]]:g}")
        out(f"      ({cl}: {fmt(r['pws'], WS_J[:NW_OLD])})")
        lf = axis_line(resf, dE, dA)
        lw = axis_line([shw], dE, dA)
        weak = 'FAILS (E below 0)' if v['E'] < 0 else (
            'WEAKENS (E below 5 or A above 0.05)'
            if (v['E'] < 5 or v['A'] > 0.05) else 'neither WEAKENS nor FAILS')
        per = ', '.join(f"Q{q + 1} {axis_line([resf[i]], dE, dA)}"
                        for i, q in enumerate(CLEAN))
        tail = '' if not c['depth'] else \
            ' (description: these lines are the plan\'s for the runs without the term)'
        out(f"    LINES of stage 4QF part D against {cl}: FPM {lf} ({per}); "
            f"WS {lw}; {weak}{tail}")
        info[c['name']] = dict(v=v, means=means, lf=lf, lw=lw, weak=weak,
                               shw=shw)
    out('')

    # ---------------------------------------------- with against without
    pairs = [('R1', 'R0'), ('R3', 'R2')]
    geo = {}
    for on, off in pairs:
        if on not in info or off not in info:
            continue
        a, b = info[on], info[off]
        A1, A0 = a['v']['A'], b['v']['A']
        top0 = int(np.argmax(a['v']['pa'])) == 0 and \
            float(a['v']['agrid'][0]) == 0.0
        fall = {q: b['means'][q] - a['means'][q] for q in (0, 2)}
        if A0 > 0.05:
            explains = (A1 <= 0.05) and top0
            how = (f"A without the term {A0:.6f} is above 0.05; with it "
                   f"{A1:.6f}, largest amplitude share on zero: "
                   f"{'yes' if top0 else 'no'}")
        else:
            explains = all(fall[q] >= 0.5 for q in (0, 2))
            how = (f"A without the term {A0:.6f} is at most 0.05; the mean "
                   f"FPM falls by {fall[0]:+.4f} (Q1) and {fall[2]:+.4f} (Q3),"
                   f" needed 0.5 in both")
        doesnot = abs(A1 - A0) < 0.03 and all(abs(fall[q]) < 0.2
                                              for q in (0, 2))
        if explains and doesnot:
            ln = ('GEOMETRY EXPLAINS and DOES NOT EXPLAIN are both met; the '
                  'plan does not say which goes first')
        elif explains:
            ln = 'GEOMETRY EXPLAINS'
        elif doesnot:
            ln = 'DOES NOT EXPLAIN'
        else:
            ln = 'PARTLY'
        geo[on] = ln
        out(f"{on} AGAINST {off} (the plan's lines, applied mechanically)")
        out(f"  E {b['v']['E']:.5f} -> {a['v']['E']:.5f}; E10 "
            f"{b['v']['E10']:.5f} -> {a['v']['E10']:.5f}; A {A0:.6f} -> "
            f"{A1:.6f} (change {A1 - A0:+.6f})")
        out("  mean FPM in the joint fit: " + '; '.join(
            f"Q{q + 1} {b['means'][q]:.4f} -> {a['means'][q]:.4f} "
            f"({a['means'][q] - b['means'][q]:+.4f})" for q in CLEAN))
        out(f"  {how}")
        out(f"  A changes by {abs(A1 - A0):.6f} (line 0.03); the mean FPM of "
            f"Q1 and Q3 changes by {abs(fall[0]):.4f} and {abs(fall[2]):.4f} "
            f"(line 0.2)")
        out(f"  LINE: {ln}" + ("; FAILS (E below 0)" if a['v']['E'] < 0
                               else ""))
        out('')

    # ---------------------------------------------- the plan's statements
    out("THE STATEMENTS OF THE PLAN, as far as the runs present decide them "
        "(each with its probability as written)")
    if 'R0' in info:
        v = info['R0']['v']
        out(f"  in R0 A is above 0.05 (0.50): "
            f"{'YES' if v['A'] > 0.05 else 'NO'} (A {v['A']:.6f})")
        both = info['R0']['lf'] != 'CARRIED' and info['R0']['lw'] != 'CARRIED'
        out(f"  in R0 both noise axes are RESOLVED or BRACKETED, neither "
            f"CARRIED (0.55): {'YES' if both else 'NO'} (FPM "
            f"{info['R0']['lf']}, WS {info['R0']['lw']})")
    if 'R1' in geo:
        out(f"  R1 against R0 (GEOMETRY EXPLAINS 0.15, PARTLY 0.40, DOES NOT "
            f"EXPLAIN 0.45): {geo['R1']}")
    # the statement of the first plan is about its four runs (R0 to R3)
    i4 = [n for n in info if n in [x[0] for x in RUNS4]]
    if i4:
        emin = min(info[n]['v']['E'] for n in i4)
        out(f"  E is at least 5 in every read of this stage (0.90): "
            f"{'YES' if emin >= 5 else 'NO'} so far (smallest E {emin:.5f} "
            f"over {', '.join(i4)})"
            + ("" if len(i4) == len(RUNS4) else
               "; PROVISIONAL, not every run is present"))
    out('')

    # ---------------------------------------------- part H (realization 101)
    out("PART H, realization 101 on the open noise grid (addition of "
        "2026-12-16 07:22 UTC of the plan; lines applied mechanically)")
    hs = [n for n, _, _, _ in RUNS_H if n in info]
    if len(hs) < len(RUNS_H):
        out(f"  not decided: the lines need both R4 and R5; read here: "
            f"{', '.join(hs) or 'neither'}"
            + (f" ({'; '.join(held)})" if held else ''))
    for n in hs:
        v = info[n]['v']
        out(f"  {n}: share of the amplitude posterior on 0 "
            f"{float(v['pa'][0]):.4f} (node {float(v['agrid'][0]):g}); E "
            f"{v['E']:.5f}; WS {fmt(v['pws'], WS_J)} (line of stage 4QF part "
            f"D: {info[n]['lw']}, largest on {WS_J[info[n]['shw'][3]]:g})")
    if len(hs) == len(RUNS_H):
        for n in hs:
            assert float(info[n]['v']['agrid'][0]) == 0.0, n
        p0 = [float(info[n]['v']['pa'][0]) for n in hs]
        es = [info[n]['v']['E'] for n in hs]
        if all(p >= 0.90 for p in p0):
            lz = 'REPRODUCED'
        elif all(p >= 0.50 for p in p0):
            lz = 'PARTLY'
        else:
            lz = 'NOT REPRODUCED'
        if all(e >= 5 for e in es):
            lx = 'HOLDS'
        elif all(e >= 0 for e in es):
            lx = 'WEAKENED'
        else:
            lx = 'FAILS'
        fl = all(info[n]['lw'] == 'BRACKETED'
                 and WS_J[info[n]['shw'][3]] == 0.10 for n in hs)
        lfl = 'REPRODUCED' if fl else 'MOVED'
        out(f"  LINE Z (zero preferred; 0.90 and 0.50 on the share on 0 in "
            f"both runs): {lz} ({', '.join(f'{n} {p:.4f}' for n, p in zip(hs, p0))})")
        out(f"  LINE X (exclusion of 0.5; E at least 5 / at least 0 in both "
            f"runs): {lx} ({', '.join(f'{n} {e:.5f}' for n, e in zip(hs, es))})")
        out(f"  LINE F (the floor; WS BRACKETED with its largest share on 0.10 "
            f"in both runs): {lfl}"
            + ('' if fl else ' (posteriors: ' + '; '.join(
                f"{n} {fmt(info[n]['v']['pws'], WS_J)}" for n in hs) + ')'))
        out("  printed without a line: the companion-fraction posterior and "
            "the noise factor of each run, in its block above")
        e31 = {}
        for law, n31 in (('simple', 'R0'), ('BE', 'R2')):
            if n31 in info:
                e31[law] = (info[n31]['v']['E'], f'{n31} read here')
            else:
                e31[law] = (E31_PLAN[law], 'the value written in the plan')
        above = all(info[n]['v']['E'] > e31[law][0]
                    for n, law, _, _ in RUNS_H)
        out("  THE STATEMENTS OF PART H (each with its probability as "
            "written)")
        out(f"    Z REPRODUCED (0.70): {'YES' if lz == 'REPRODUCED' else 'NO'}")
        out(f"    X HOLDS (0.95): {'YES' if lx == 'HOLDS' else 'NO'}")
        out(f"    F REPRODUCED (0.75): {'YES' if fl else 'NO'}")
        out(f"    E above the values of realization 31 in both runs (0.60): "
            f"{'YES' if above else 'NO'} (" + '; '.join(
                f"{n} {info[n]['v']['E']:.5f} against {e31[law][0]:.5f} "
                f"({e31[law][1]})" for n, law, _, _ in RUNS_H) + ")")
    out('')

    nbad = [n for n, ok in CHECKS if not ok]
    out(f"checks: {len(CHECKS) - len(nbad)} of {len(CHECKS)} PASS"
        + (f"; FAILED: {', '.join(nbad)}" if nbad else ''))
    out(f"done ({(time.time() - t0) / 60:.1f} min)")
    with io.open(outabs, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')
    print(f"saved: {outp}")
    sys.exit(1 if nbad else 0)


if __name__ == '__main__':
    main()
