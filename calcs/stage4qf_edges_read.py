# -*- coding: utf-8 -*-
"""
Stage 4QF, part D, the read (calcs/stage4qf_spec.md, the dated addition
"Part D"; no GPU, EDR3 only, no DR4 table).

For every cell of calcs/stage4qf_edges.sh whose tables exist (realization 31,
both families, one nuisance axis extended by two nodes: kw, fpm, ws, ff; tags
c20<axis>31s and c20<axis>31b) and for the two cells of tag c20 at
realization 31 beside them, the stratified tables are rebuilt on pair
velocities with the turn of the axes removed and read, by the path of
calcs/stage4qf_realizations_read.py (which is the path of
calcs/stage4qe_reads.py with S4QE_STRATA): the functions of
calcs/dr4_t3_read.py that rebuild_tables() composes, one child process per
state of the switch T3_ROT, then the readers run11b and run11h of
calcs/stage4qe_reads.py and their parsers. The readers are handed a table
class that serves each cell's own stored file (the extended shapes differ
from the committed EDR3 tables, which the class of stage4qe_reads asserts).

Per cell: E = -(lnZ(0.5) - lnZ(0)) of the clean strata Q1-Q3 jointly over the
measured companion prior (S50 of the reads), E10 = the same at the companion
node 0.10 (S02), A = the marginal amplitude of the clean strata (S51).

Posterior of the extended axis on the clean strata: the model of E and A
(the combiner marg_shared of calcs/stage11b_r1read.py: Q1-Q3 jointly, the
noise factor and the speed-scale axis per stratum, the other nuisances
shared, the measured companion prior, flat over the thirteen amplitude
nodes), with the axis kept instead of summed:
  - kw, ws, ff (shared): one posterior per cell;
  - fpm (per stratum): the posterior of each clean stratum's own noise
    factor in the same joint fit, with its mean.
Beside it, for fpm, the per-stratum mean of the noise posterior as the
paper prints it (stage11e_paperreads.py, block E3: each stratum alone), on
all nodes of the table.
Checks: the amplitude of the kept-axis sum equals A (to 1e-9), and the
generalized E3 mean on the c20 cells equals the committed S27-S29 values of
data/stage4qe_reads_c20.txt (column after the arrow) to every printed digit.

Lines of the plan, per axis and cell, applied mechanically:
  RESOLVED  the two added nodes together hold less than 0.20 of the axis'
            posterior, or its maximum is at a node with a neighbour on both
            sides (nodes in increasing order); and |E - E(c20)| < 3 and
            |A - A(c20)| < 0.02.
  CARRIED   the outermost added node holds 0.50 or more.
  BETWEEN   otherwise.
  WEAKENS   E < 5 or A > 0.05;  FAILS  E < 0 (stated whatever the line).
  For fpm the posterior part is taken per clean stratum: CARRIED if it holds
  in any clean stratum, the posterior part of RESOLVED only if it holds in
  every clean stratum (my aggregation; the plan names the strata, not how
  they combine).

IDENTITY of the reader (stand-in): with --standin-build DIR a copy of the
tables of c20 31 simple is written to DIR (outside the repository) with two
nodes appended along kw and, separately, along fpm, whose cell
log-probabilities are -700 in every histogram bin (NaN where the bin is
skipped, as the fitter writes); the stored tables at those nodes are the
fitter's sum over bins. Then, with S4QF_EDGES_STANDIN=DIR and S4QF_OUT set
to a path outside data/, the reader reads those two stand-in cells as if
they were the kw and fpm cells of the simple family: E, E10 and A must
equal the committed values of c20 31 simple (U50, U02, U51, column "2.0
corrected") to every printed digit, and the added nodes' share must be 0.

run from the repo root:  py -X utf8 calcs/stage4qf_edges_read.py
writes data/stage4qf_edges.txt (env S4QF_OUT for a later read; an existing
       output is never overwritten); writes nothing if no extended cell exists
"""
import datetime
import io
import json
import math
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
FAMS = ('simple', 'BE')
SEED = 31
REF = 'data/stage4qe_reads_c20.txt'
TOL = 1e-9
LOW = -700.0
# axis -> (axis of the table (A, NQ, FC, FF, FPM, KW, SQ, WS), grid as
# stored in the fit (new nodes appended), the outermost added node)
AX = {
    'kw': (5, [0.7, 1.0, 1.4, 0.35, 0.5], 0.35),
    'fpm': (4, [1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 3.6, 4.2], 4.2),
    'ws': (7, [0.0, 0.045, 0.07, 0.10], 0.10),
    'ff': (3, [0.05, 0.10, 0.0, 0.02], 0.0),
}
NOLD = {'kw': 3, 'fpm': 6, 'ws': 2, 'ff': 2}
ORDER = ('kw', 'fpm', 'ws', 'ff')
CLEAN = (0, 1, 2)
lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(s)


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


def tag_of(axis, law):
    return f"c20{axis}{SEED}{'s' if law == 'simple' else 'b'}"


def files(tag, law, d='data'):
    return dict(
        t9i=f'{d}/stage9i_tables_t3{tag}_{SEED}_{law}.npz',
        t9j=f'{d}/stage9j_tables_t3{tag}_{SEED}_{law}.npz',
        l9i=f'{d}/stage9i_lpp_t3{tag}_{SEED}_{law}.npy',
        l9j=f'{d}/stage9j_lpp_t3{tag}_{SEED}_{law}.npy')


def scfg(f):
    return {'tables': [f['t9i'] + '#STD#A_FINE', f['t9j'] + '#STDX#A_EXT'],
            'lpp': [f['l9i'], f['l9j']]}


# ------------------------------------------------------------ child: a leg
def leg(state, store, cells_json):
    if state == 'on':
        os.environ['T3_ROT'] = '1'
    else:
        os.environ.pop('T3_ROT', None)
    sys.path.insert(0, HERE)
    os.chdir(ROOT)
    import dr4_t3_read as R
    assert R.rot_on() == (state == 'on')
    cells = json.loads(cells_json)
    pp = R.pairs({'source': 'edr3'})
    assert pp['same'], 'per-pair cells do not rebuild the loader histogram'
    assert bool(pp['L']['rot']) == (state == 'on')
    keep = dict(n=pp['n'])
    H0q = None
    for c in cells:
        sc = scfg(c['f'])
        ALL, gS, LNPI = R.load_strata(sc, SEED, c['law'])
        mats, shp, _ = R.strata_mats(R.load_strata_lpp(sc, SEED, c['law']))
        assert shp == ALL.shape, (shp, ALL.shape)
        if H0q is None:
            _, H0q = R.boot_hists(pp, 1, list(range(shp[1])), identity=True)
        A0 = R.strata_from_hist(H0q, mats, shp)[0]
        del mats
        k = c['key']
        keep['d_' + k] = float(np.max(np.abs(A0 - ALL)))
        keep['ALL_' + k], keep['gS_' + k], keep['LNPI_' + k] = A0, gS, LNPI
    np.savez(store, **keep)


def run_leg(state, tmp, cells):
    store = os.path.join(tmp, f'leg_{state}.npz')
    env = dict(os.environ)
    env.pop('T3_ROT', None)
    r = subprocess.run([sys.executable, '-X', 'utf8', os.path.abspath(__file__),
                        '--leg', state, store, json.dumps(cells)],
                       env=env, cwd=ROOT)
    if r.returncode != 0:
        sys.exit(f"stage 4QF part D read: the leg '{state}' did not finish")
    with np.load(store) as z:
        return {k: z[k] for k in z.files}


# ------------------------------------------------------------ posteriors
def joint(ALL, LNPI, lse):
    """(A, FC, FF, KW, WS): the summand of marg_shared over Q1-Q3 before
    its final sum (lse_cells of stage11b; the cell counts are constants and
    are left at 1)"""
    J = []
    for ai in range(ALL.shape[0]):
        S = LNPI[:, None, None, None].copy()
        for qi in CLEAN:
            S = S + lse(ALL[ai, qi], (2, 4), 1)
        J.append(S)
    return np.array(J)


def post_shared(J, axis):
    ax = {'ff': 2, 'kw': 3, 'ws': 4}[axis]
    lz = logsumexp(J, axis=tuple(i for i in range(J.ndim) if i != ax))
    return np.exp(lz - logsumexp(lz))


def amp_of(J, agrid):
    lz = logsumexp(J, axis=(1, 2, 3, 4))
    w = np.exp(lz - logsumexp(lz))
    return float(np.sum(w*agrid)), float(logsumexp(J))


def post_fpm_joint(ALL, LNPI, lse):
    """{q: posterior of stratum q's own noise factor} in the joint fit of
    Q1-Q3 (the model of marg_shared, flat over amplitude), and the total
    lnZ as a consistency number"""
    res, tot = {}, {}
    for q in CLEAN:
        acc = []
        for ai in range(ALL.shape[0]):
            oth = 0.0
            for qj in CLEAN:
                if qj != q:
                    oth = oth + lse(ALL[ai, qj], (2, 4), 1)
            M = logsumexp(ALL[ai, q], axis=4)          # (FC, FF, FPM, KW, WS)
            Jq = LNPI[:, None, None, None, None] + oth[:, :, None, :, :] + M
            acc.append(logsumexp(Jq, axis=(0, 1, 3, 4)))
        lz = logsumexp(np.array(acc), axis=0)
        res[q] = np.exp(lz - logsumexp(lz))
        tot[q] = float(logsumexp(lz))
    return res, tot


def e3_mean(ALL, LNPI, q, fvals):
    """block E3 of calcs/stage11e_paperreads.py (each stratum alone, the
    companion prior, flat over amplitude) on all noise nodes of the table"""
    nf = ALL.shape[4]
    lnZ = np.full(nf, -np.inf)
    for pi in range(nf):
        S = LNPI[:, None, None, None] + \
            (logsumexp(ALL[:, q][:, :, :, pi:pi+1, :, :, :],
                       axis=(0, 3, 5)) - math.log(4))
        lnZ[pi] = logsumexp(S) - math.log(12)
    w = np.exp(lnZ - logsumexp(lnZ))
    return w, float(np.sum(w*np.asarray(fvals)))


def shares(w, grid, axis):
    """added share, outermost share, maximum interior (increasing order)"""
    g = np.asarray(grid)
    n0 = NOLD[axis]
    add = float(w[n0:].sum())
    outer = float(w[int(np.argmin(np.abs(g - AX[axis][2])))])
    order = np.argsort(g)
    im = int(np.argmax(w[order]))
    interior = 0 < im < len(g) - 1
    return add, outer, interior, float(g[order][im])


def fmt_post(w, grid):
    order = np.argsort(grid)
    return ', '.join(f"{grid[i]:g}: {w[i]:.4f}" for i in order)


# ------------------------------------------------------------ stand-in
def build_standin(d):
    d = os.path.abspath(d)
    assert not d.lower().startswith(os.path.join(ROOT, 'data').lower()), d
    os.makedirs(d, exist_ok=True)
    src = files('c20', 'simple')
    for axis, tag in (('kw', 'sikw31s'), ('fpm', 'sifpm31s')):
        ax = AX[axis][0]
        dst = files(tag, 'simple', d.replace('\\', '/'))
        for st, tk in (('9i', 'STD'), ('9j', 'STDX')):
            z = np.load(src['t' + st])
            Z = {k: z[k] for k in z.files}
            L = np.load(src['l' + st])
            sl = [slice(None)]*L.ndim
            sl[ax] = slice(L.shape[ax] - 1, L.shape[ax])
            last = L[tuple(sl)]
            blk = np.where(np.isnan(last), np.nan, LOW)
            blk = np.concatenate([blk, blk], axis=ax)
            Lx = np.concatenate([L, blk], axis=ax)
            # the stored table at the new nodes: the fitter's sum over the
            # separation bins in order, skipping NaN bins (L of stage 9I/9J:
            # STD = 0.0 + sum_bi np.sum(D2[qi, bi]*LPP[..., bi]))
            def tab_of(LP, D2s, nq):
                T = np.zeros(LP.shape[:-3])
                for qi in range(nq):
                    for bi in range(LP.shape[-3]):
                        lg = LP[:, qi, ..., bi, :, :]
                        nanb = np.isnan(lg).all(axis=(-2, -1))
                        val = np.sum(D2s[qi][bi]*np.nan_to_num(lg, nan=0.0),
                                     axis=(-2, -1))
                        T[:, qi] = T[:, qi] + np.where(nanb, 0.0, val)
                return T
            blkT = tab_of(blk, Z['D2'], blk.shape[1])
            Z[tk] = np.concatenate([Z[tk], blkT], axis=ax)
            if st == '9i':
                blkS = tab_of(blk[:, :3], Z['synD2'], 3)
                Z['SYN'] = np.concatenate([Z['SYN'], blkS], axis=ax)
            if axis == 'fpm':
                Z['FPM'] = np.concatenate([Z['FPM'], np.array([3.6, 4.2])])
            np.savez(dst['t' + st], **Z)
            np.save(dst['l' + st], Lx)
            print(f"stand-in {axis}: {dst['t' + st]} {tk} {Z[tk].shape}; "
                  f"{dst['l' + st]} {Lx.shape}", flush=True)


# ------------------------------------------------------------ main
def committed_s27():
    """S27-S29 (Q1-Q3 mean of the noise posterior), the value after the
    arrow (corrected) for realization 31 of both families, as strings"""
    got = {}
    for l in io.open(REF, encoding='utf-8').read().split('\n'):
        m = re.match(r'^(S27|S28|S29) ', l)
        if not m:
            continue
        for law, seed, a, b in re.findall(
                r'(simple|BE) (\d+) (\S+) -> (\S+) \(', l):
            if int(seed) == SEED:
                got[(int(m.group(1)[1:]) - 27, law)] = b
    assert len(got) == 6, got
    return got


def main():
    for k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_ROT',
              'S4QE_STRATA', 'S4QE_STRATA_DIR', 'S4QE_OUT'):
        if k in os.environ:
            sys.exit(f"stage 4QF part D read: unset {k} and run again")
    sdir = os.environ.get('S4QF_EDGES_STANDIN', '')
    outp = os.environ.get('S4QF_OUT', '')
    if sdir:
        assert outp, 'the stand-in read needs S4QF_OUT (outside data/)'
        ao = os.path.abspath(outp).lower()
        assert not ao.startswith(os.path.join(ROOT, 'data').lower()), outp
        sdir = os.path.abspath(sdir).replace('\\', '/')
    outp = (outp or 'data/stage4qf_edges.txt').replace('\\', '/')
    outabs = outp if os.path.isabs(outp) else os.path.join(ROOT, outp)
    if os.path.exists(outabs):
        sys.exit(f"stage 4QF part D read: {outp} exists and is not "
                 f"overwritten; name a new output with env S4QF_OUT")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    t0 = time.time()
    sys.path.insert(0, HERE)
    os.chdir(ROOT)
    import dr4_t3_read as R           # no pairs are loaded in this process
    import stage4qe_reads as M        # its readers, parsers and Tables
    import stage4qf_realizations_read as QA   # committed(), same_digits()
    assert not M.ALT
    lse = R.C11B['lse_cells']

    # cells: the two c20 references, then the extended cells present
    cells = []
    for law in FAMS:
        cells.append(dict(key=f'c20_{law}', axis=None, law=law,
                          tag='c20', f=files('c20', law)))
    expected = []
    for axis in ORDER:
        for law in FAMS:
            if sdir:
                if law != 'simple' or axis not in ('kw', 'fpm'):
                    continue
                tag = f'si{axis}31s'
                f = files(tag, law, sdir)
            else:
                tag = tag_of(axis, law)
                f = files(tag, law)
            expected.append((axis, law, tag))
            if all(os.path.exists(p) for p in f.values()):
                cells.append(dict(key=f'{tag}_{law}', axis=axis, law=law,
                                  tag=tag, f=f))
    ext = [c for c in cells if c['axis']]
    if not ext:
        print("stage 4QF part D read: no extended cell exists yet; "
              "nothing written")
        return
    miss = [e for e in expected
            if not any(c['axis'] == e[0] and c['law'] == e[1] for c in ext)]

    out(f"STAGE 4QF, part D, the read (calcs/stage4qf_spec.md, addition "
        f"\"Part D\"). Run {stamp}. EDR3 only; no DR4 table; no GPU."
        + (" STAND-IN READ (identity of the reader; not a result)."
           if sdir else ""))
    out("Realization 31; one nuisance axis extended per cell; tables "
        "rebuilt on pair velocities with the axis turn removed (T3_ROT=1) "
        "and read by the sources of calcs/stage11b_r1read.py and "
        "calcs/stage11h_fcompladder.py as calcs/stage4qe_reads.py runs them.")
    out("E = -(lnZ(0.5) - lnZ(0)), clean strata Q1-Q3 jointly, measured "
        "companion prior (S50); E10 = the same at companion node 0.10 (S02); "
        "A = marginal amplitude of the clean strata (S51).")
    out(f"extended cells expected {len(expected)}, present {len(ext)}"
        + (f"; MISSING: " + ', '.join(f'{a} {l}' for a, l, _ in miss)
           if miss else ''))
    out('')

    legc = [dict(key=c['key'], law=c['law'], f=c['f']) for c in cells]
    with tempfile.TemporaryDirectory() as tmp:
        B = run_leg('off', tmp, legc)
        A = run_leg('on', tmp, legc)
    assert int(B['n']) == int(A['n']) == 14071, (B['n'], A['n'])
    dmax = max(float(B['d_' + c['key']]) for c in cells)
    check('Q01', dmax <= TOL,
          f"switch off, the rebuilt strata tables equal the stored tables of "
          f"every cell read: largest |difference| {dmax:.2e} (bar {TOL:g} "
          f"in lnL; {len(cells)} cells)")

    tape = M.Tape()
    S12, _ = M.take12(R, tape)
    zref = {(kind, law): np.load(f'data/stage9{kind}_tables_{SEED}_{law}.npz',
                                 allow_pickle=True)
            for kind in 'ij' for law in FAMS}

    class OwnTables(M.Tables):
        """the class of stage4qe_reads, serving the cell's own stored file
        (every entry of it, the lnL table replaced by the rebuilt one)"""

        def __init__(self, ALL, f):
            super().__init__(ALL)
            self.f = f

        def _file(self, kind, seed, law):
            z = np.load(self.f['t9' + kind], allow_pickle=True)
            d = {k: z[k] for k in z.files}
            a = self.ALL[(law, int(seed))]
            key, part = ('STD', a[:7]) if kind == 'i' else ('STDX', a[7:])
            assert d[key].shape == part.shape, (d[key].shape, part.shape)
            d[key] = part
            return d

    vals = {}
    for c in cells:
        k = c['key']
        zi, zj = np.load(c['f']['t9i']), np.load(c['f']['t9j'])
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
            assert Xb['A'][r] == Xb['A'][slot] and Xb['C'][r] == Xb['C'][slot] \
                and H[r]['0.10'] == H[slot]['0.10'], (k, r)
        jv = Xb['A'][slot][4]
        assert f"{jv:+.2f}" == f"{Xn['A'][slot][4]:+.2f}" and \
            f"{Xb['C'][slot]['DROP']:.3f}" == f"{Xn['C'][slot]['DROP']:.3f}", k
        agrid = np.asarray(A['gS_' + k], float)
        J = joint(ALL, LNPI, lse)
        aJ, _ = amp_of(J, agrid)
        v = dict(E=-jv, E10=-H[slot]['0.10'][0], A=Xb['C'][slot]['DROP'],
                 j=jv, j10=H[slot]['0.10'][0], aJ=aJ)
        fv = [float(x) for x in zi['FPM']]
        v['fpm'] = fv
        v['e3'] = {q: e3_mean(ALL, LNPI, q, fv) for q in CLEAN}
        v['pf'], totf = post_fpm_joint(ALL, LNPI, lse)
        v['totJ'] = float(logsumexp(J))
        v['totf'] = totf
        for axis in ('kw', 'ws', 'ff'):
            v['p_' + axis] = post_shared(J, axis)
        # description only: the posteriors of the amplitude and of the
        # companion fraction in the same joint sum
        lza = logsumexp(J, axis=(1, 2, 3, 4))
        v['pa'] = np.exp(lza - logsumexp(lza))
        v['agrid'] = agrid
        lzc = logsumexp(J, axis=(0, 2, 3, 4))
        v['pfc'] = np.exp(lzc - logsumexp(lzc))
        vals[k] = v

    # checks of the posterior machinery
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

    # identity of the reader on the two c20 cells
    ref = QA.committed()
    s27 = committed_s27()
    for law in FAMS:
        v = vals[f'c20_{law}']
        for key, name, x in (('U50', 'E', v['j']), ('U02', 'E10', v['j10']),
                             ('U51', 'A', v['A'])):
            ok, got = QA.same_digits(x, ref[(key, law, SEED)])
            check(f'R-{name}-{law}', ok,
                  f"c20 {SEED} {law}: {name} read {got} against the committed "
                  f"{ref[(key, law, SEED)]} ({REF}, {key}, column '2.0 "
                  f"corrected')")
        for q in CLEAN:
            ok, got = QA.same_digits(v['e3'][q][1], s27[(q, law)])
            check(f'R-E3-Q{q + 1}-{law}', ok,
                  f"c20 {SEED} {law}: mean noise factor of Q{q + 1} alone "
                  f"{got} against the committed {s27[(q, law)]} ({REF}, "
                  f"S{27 + q}, after the arrow)")
    out('')

    # stand-in identity: the stand-in cells must read as c20 31 simple
    if sdir:
        for c in ext:
            v = vals[c['key']]
            for key, name, x in (('U50', 'E', v['j']), ('U02', 'E10', v['j10']),
                                 ('U51', 'A', v['A'])):
                ok, got = QA.same_digits(x, ref[(key, 'simple', SEED)])
                check(f'S-{name}-{c["axis"]}', ok,
                      f"stand-in {c['axis']}: {name} read {got} against the "
                      f"committed {ref[(key, 'simple', SEED)]} of c20 31 simple")
            if c['axis'] == 'fpm':
                for q in CLEAN:
                    w = v['pf'][q]
                    add = float(w[6:].sum())
                    check(f'S-share-fpm-Q{q + 1}', add == 0.0,
                          f"stand-in fpm, Q{q + 1}: share of the added nodes "
                          f"{add:.3e} (must be 0)")
                    ok, got = QA.same_digits(v['e3'][q][1], s27[(q, 'simple')])
                    check(f'S-E3-Q{q + 1}', ok and float(v['e3'][q][0][6:].sum())
                          == 0.0, f"stand-in fpm, Q{q + 1} alone: mean {got} "
                          f"against {s27[(q, 'simple')]}, added share "
                          f"{float(v['e3'][q][0][6:].sum()):.3e}")
            else:
                w = v['p_' + c['axis']]
                add = float(w[NOLD[c['axis']]:].sum())
                check(f"S-share-{c['axis']}", add == 0.0,
                      f"stand-in {c['axis']}: share of the added nodes "
                      f"{add:.3e} (must be 0)")
        out('')

    # per cell and the lines
    out("PER CELL (corrected velocities), each beside c20 of the same family")
    verdicts = {}
    for c in ext:
        axis, law = c['axis'], c['law']
        v, r = vals[c['key']], vals[f'c20_{law}']
        dE, dA = v['E'] - r['E'], v['A'] - r['A']
        out(f"  axis {axis}, {law} {SEED} (tag {c['tag']}): E {v['E']:.5f} "
            f"(c20 {r['E']:.5f}, change {dE:+.5f}); E10 {v['E10']:.5f} (c20 "
            f"{r['E10']:.5f}); A {v['A']:.6f} (c20 {r['A']:.6f}, change "
            f"{dA:+.6f})")

        def few(w, g, n):
            return ', '.join(f"{float(g[i]):g}: {float(w[i]):.3f}"
                             for i in range(min(n, len(w))))
        FCN = (0.0, 0.10, 0.20, 0.35, 0.50, 0.70)   # as in stage9i_finealpha
        out(f"    description, amplitude posterior (nodes up to 0.6): "
            f"{few(v['pa'], v['agrid'], 7)} | c20: "
            f"{few(r['pa'], r['agrid'], 7)}")
        out(f"    description, companion-fraction posterior: "
            f"{few(v['pfc'], FCN, 6)} | c20: {few(r['pfc'], FCN, 6)}")
        res = []
        if axis == 'fpm':
            grid = np.asarray(v['fpm'])
            assert grid.tolist() == AX['fpm'][1], grid
            for q in CLEAN:
                w = v['pf'][q]
                add, outer, inter, at = shares(w, grid, axis)
                mean = float(np.sum(w*grid))
                wr = r['pf'][q]
                gr = np.asarray(r['fpm'])
                out(f"    Q{q + 1} own noise factor, joint fit: {fmt_post(w, grid)}"
                    f"; mean {mean:.4f} (c20 {float(np.sum(wr*gr)):.4f}); "
                    f"added {add:.4f}, outermost {outer:.4f}, maximum at {at:g}"
                    f"{' (interior)' if inter else ' (an end)'}")
                out(f"       Q{q + 1} alone (as the paper prints): mean "
                    f"{v['e3'][q][1]:.4f} (c20 {r['e3'][q][1]:.4f}), added "
                    f"{float(v['e3'][q][0][6:].sum()):.4f}")
                res.append((add, outer, inter, at))
        else:
            grid = np.asarray(AX[axis][1])
            w = v['p_' + axis]
            assert len(w) == len(grid), (axis, len(w))
            add, outer, inter, at = shares(w, grid, axis)
            wr = r['p_' + axis]
            gr = grid[:NOLD[axis]]
            out(f"    posterior: {fmt_post(w, grid)}; added {add:.4f}, "
                f"outermost {outer:.4f}, maximum at {at:g}"
                f"{' (interior)' if inter else ' (an end)'}")
            out(f"    c20 posterior: {fmt_post(wr, gr)}")
            res.append((add, outer, inter, at))
        # the lines as made exact in the plan's addition of 2026-12-15 07:08
        # UTC (written before any run of part D): RESOLVED loses its clause
        # on an interior maximum, BRACKETED is added
        omost = AX[axis][2]
        carried = any(o >= 0.50 or abs(t - omost) < 1e-12
                      for _, o, _, t in res)
        small = all(a < 0.20 for a, _, _, _ in res)
        if carried:
            ln = 'CARRIED'
        elif small and abs(dE) < 3 and abs(dA) < 0.02:
            ln = 'RESOLVED'
        elif not small:
            ln = 'BRACKETED'
        else:
            ln = 'BETWEEN'
        extra = []
        if v['E'] < 0:
            extra.append('FAILS (E below 0)')
        elif v['E'] < 5 or v['A'] > 0.05:
            extra.append('WEAKENS (E below 5 or A above 0.05)')
        out(f"    LINE: {ln}" + (f"; {'; '.join(extra)}" if extra else
                                   "; neither WEAKENS nor FAILS"))
        verdicts[(axis, law)] = dict(line=ln, dE=dE, dA=dA, res=res,
                                     weak=bool(extra), E=v['E'], A=v['A'])
    out('')

    if not sdir:
        out("THE STATEMENTS OF THE PLAN, as far as the cells present decide "
            "them (each with its probability as signed)")

        def have(axis):
            return [verdicts[(a, l)] for a, l in verdicts if a == axis]
        for axis, txt in (
                ('kw', 'the added nodes hold at least 0.20 in at least one '
                 'cell (0.60)'),
                ('fpm', 'the added nodes hold at least 0.20 in a clean '
                 'stratum of at least one cell (0.70)')):
            h = have(axis)
            if h:
                hit = any(a >= 0.20 for d in h for a, _, _, _ in d['res'])
                out(f"  {axis}: {txt}: {'YES' if hit else 'NO'} "
                    f"({len(h)} of 2 cells)")
        h = have('kw')
        if h:
            out(f"  kw: E falls by more than 3 in at least one cell (0.40): "
                f"{'YES' if any(d['dE'] < -3 for d in h) else 'NO'}")
            out(f"  kw: the result WEAKENS under kw (0.20): "
                f"{'YES' if any(d['weak'] for d in h) else 'NO'}")
        h = have('fpm')
        if h:
            out(f"  fpm: E moves by more than 3 in either direction (0.30): "
                f"{'YES' if any(abs(d['dE']) > 3 for d in h) else 'NO'}")
        h = have('ws') + have('ff')
        if h:
            out(f"  ws and ff: no change of E beyond 3 in any cell (0.70): "
                f"{'YES' if all(abs(d['dE']) <= 3 for d in h) else 'NO'} "
                f"({len(h)} of 4 cells)")
        if miss:
            out("  PROVISIONAL: cells missing (above)")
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
    if len(sys.argv) == 5 and sys.argv[1] == '--leg':
        leg(*sys.argv[2:])
    elif len(sys.argv) == 3 and sys.argv[1] == '--standin-build':
        build_standin(sys.argv[2])
    else:
        main()
