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
Every run whose four files exist is read, beside the cell of tag c20 of the
same family.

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
  - R0 RESTRICTED TO THE OLD NODES of both axes (a copy of its four files
    cut to the first six FPM nodes and the first two WS nodes, written to a
    temporary directory outside the repository and removed afterwards)
    returns the same committed values of c20 31 simple to every printed
    digit.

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
    present = []
    for name, law, depth, tag in RUNS4:
        f = ER.files(tag, law, sdir) if sdir else ER.files(tag, law)
        if all(os.path.exists(p) for p in f.values()):
            present.append(dict(key=name, name=name, law=law, depth=depth,
                                tag=tag, f=f))
    if not present:
        print("stage 4QG read: no run of the stage exists yet; nothing written")
        return
    fams = [law for law in ('simple', 'BE')
            if any(c['law'] == law for c in present)]
    cells = [dict(key=f'c20_{law}', name=f'c20 {law}', law=law, depth=False,
                  tag='c20', f=ER.files('c20', law)) for law in fams]
    cells += present
    r0 = next((c for c in present if c['name'] == 'R0'), None)

    out(f"STAGE 4QG, the read (plan calcs/stage4qg_spec.md). Run {stamp}. "
        "EDR3 only; no DR4 table; no GPU; moves no credence."
        + (" STAND-IN READ (a test of the reader; not a result)."
           if sdir else ""))
    out("Realization 31; joint noise grid (FPM 1.2, 1.5, 1.8, 2.1, 2.4, 3.0 "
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
            n for n, _, _, _ in RUNS4
            if not any(c['name'] == n for c in present)) or 'none'))
    out(NOT_IN)
    out('')

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        tmpf = tmp.replace('\\', '/')
        assert not os.path.abspath(tmp).lower().startswith(ROOT.lower()), tmp
        if r0 is not None:
            fr = ER.files('r0old', 'simple', tmpf)
            build_restricted(r0['f'], fr)
            cells.append(dict(key='r0old', name='R0 cut to the old nodes',
                              law='simple', depth=False, tag='r0old', f=fr))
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
        zref = {(kind, law): np.load(
            f'data/stage9{kind}_tables_{SEED}_{law}.npz', allow_pickle=True)
            for kind in 'ij' for law in fams}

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
    out('')

    # ---------------------------------------------------------- per run
    out("PER RUN (corrected velocities), each beside tag c20 of the same "
        "family")
    info = {}
    for c in present:
        v, r = vals[c['key']], vals[f"c20_{c['law']}"]
        assert v['fpm'] == FPM_J and v['nws'] == len(WS_J), (v['fpm'], v['nws'])
        dE, dA = v['E'] - r['E'], v['A'] - r['A']
        out(f"  {c['name']} ({c['law']} {SEED}, depth term "
            f"{'ON' if c['depth'] else 'off'}, tag {c['tag']}): E {v['E']:.5f} "
            f"(c20 {r['E']:.5f}, change {dE:+.5f}); E10 {v['E10']:.5f} (c20 "
            f"{r['E10']:.5f}); A {v['A']:.6f} (c20 {r['A']:.6f}, change "
            f"{dA:+.6f})")
        out(f"    amplitude posterior: {fmt(v['pa'], v['agrid'])}")
        out(f"      (c20: {fmt(r['pa'], r['agrid'])})")
        out(f"    companion-fraction posterior: {fmt(v['pfc'], FCN)}")
        out(f"      (c20: {fmt(r['pfc'], FCN)})")
        resf, means = [], {}
        for q in CLEAN:
            w = v['pf'][q]
            sh = shares(w, NF_OLD)
            means[q] = float(np.sum(w*np.asarray(FPM_J)))
            mr = float(np.sum(r['pf'][q]*np.asarray(r['fpm'])))
            out(f"    FPM of Q{q + 1} in the joint fit: {fmt(w, FPM_J)}; mean "
                f"{means[q]:.4f} (c20 {mr:.4f}); added nodes {sh[0]:.4f}, "
                f"on 6.0 {sh[1]:.4f}, largest on {FPM_J[sh[3]]:g}")
            out(f"       Q{q + 1} fitted alone (as the paper prints, "
                f"description): mean {v['e3'][q][1]:.4f} (c20 "
                f"{r['e3'][q][1]:.4f}), added nodes "
                f"{float(v['e3'][q][0][NF_OLD:].sum()):.4f}")
            resf.append(sh)
        w = v['pws']
        assert len(w) == len(WS_J)
        shw = shares(w, NW_OLD)
        out(f"    WS: {fmt(w, WS_J)}; added nodes {shw[0]:.4f}, on 0.20 "
            f"{shw[1]:.4f}, largest on {WS_J[shw[3]]:g}")
        out(f"      (c20: {fmt(r['pws'], WS_J[:NW_OLD])})")
        lf = axis_line(resf, dE, dA)
        lw = axis_line([shw], dE, dA)
        weak = 'FAILS (E below 0)' if v['E'] < 0 else (
            'WEAKENS (E below 5 or A above 0.05)'
            if (v['E'] < 5 or v['A'] > 0.05) else 'neither WEAKENS nor FAILS')
        per = ', '.join(f"Q{q + 1} {axis_line([resf[i]], dE, dA)}"
                        for i, q in enumerate(CLEAN))
        tail = '' if not c['depth'] else \
            ' (description: these lines are the plan\'s for the runs without the term)'
        out(f"    LINES of stage 4QF part D against c20: FPM {lf} ({per}); "
            f"WS {lw}; {weak}{tail}")
        info[c['name']] = dict(v=v, means=means, lf=lf, lw=lw, weak=weak)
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
    emin = min(info[n]['v']['E'] for n in info)
    out(f"  E is at least 5 in every read of this stage (0.90): "
        f"{'YES' if emin >= 5 else 'NO'} so far (smallest E {emin:.5f} over "
        f"{', '.join(info)})"
        + ("" if len(info) == len(RUNS4) else
           "; PROVISIONAL, not every run is present"))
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
