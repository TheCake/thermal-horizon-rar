# -*- coding: utf-8 -*-
"""
Stage 4QF, part A, the read (calcs/stage4qf_spec.md; no GPU, EDR3 only, no
DR4 table).

For every cell (tag, realization, family) of the stratified fits of Paper 1
whose tables exist: the four cells of tag c20 (calcs/stage4qe_strata_c20.sh)
and the cells of calcs/stage4qf_realizations.sh (tag c20r<seed>s for the
simple family, c20r<seed>b for the occupation family), the stratified tables
are rebuilt on pair velocities with the turn of the axes removed and read,
as calcs/stage4qe_reads.py does with S4QE_STRATA=c20:
  - tables: histogram of the pairs x the stored cell log-probabilities, by
    the functions of calcs/dr4_t3_read.py that rebuild_tables() composes
    (pairs, boot_hists with identity=True, load_strata, load_strata_lpp,
    strata_mats, strata_from_hist), one child process per state of the
    switch T3_ROT (set before the loader is imported). rebuild_tables()
    itself also loads a full-sample cube per realization, which the new
    realizations do not have; the strata part is the same calls in the same
    order. The switch-off rebuild must equal the stored tables within 1e-9.
  - readers: run11b and run11h of calcs/stage4qe_reads.py (the sources of
    calcs/stage11b_r1read.py and calcs/stage11h_fcompladder.py executed with
    their table loads replaced by the rebuilt tables, number formats widened
    to twelve decimals) and its parsers. The readers loop over the slots
    (simple, BE) x (31, 101); every slot is handed the table of the cell
    under read, the four slots must agree, slot (simple, 31) is read.
Per cell: E = -(lnZ(0.5) - lnZ(0)) of the clean strata Q1-Q3 jointly over the
measured companion prior (key S50 of the reads), E10 = the same at the
companion node 0.10 (key S02), A = the marginal amplitude of the clean strata
(key S51), the weakest clean stratum (the largest of the per-quartile
lnZ(0.5) - lnZ(0) of Q1-Q3, keys S52-S54, as row P45 chooses it), and the
power-test line of the fit's own 9I text. Per family: mean and standard
deviation (ddof 1) over realizations. Then the lines of the plan, applied
mechanically.

IDENTITY: on the four cells of tag c20 the values of E, E10 and A must equal
the committed column '2.0 corrected' of the section UNROUNDED of
data/stage4qe_reads_c20.txt to every printed digit (one line per check). If
the identity cell c20id0 exists, its values must equal those of c20 31 simple
exactly. The script exits non-zero if a check fails.

run from the repo root:  py -X utf8 calcs/stage4qf_realizations_read.py
writes data/stage4qf_realizations.txt (env S4QF_OUT for tests or a later
       read; an existing output is never overwritten)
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

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUTP = (os.environ.get('S4QF_OUT', '') or
        'data/stage4qf_realizations.txt').replace('\\', '/')
REF = 'data/stage4qe_reads_c20.txt'
FAMS = ('simple', 'BE')
PRESENT = [('c20', 31), ('c20', 101)]
NEW = (202, 303, 404, 505)
MORE = (606, 707, 808, 909)
TOL = 1e-9
lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(s)


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


def newtag(seed, law):
    return f"c20r{seed}{'s' if law == 'simple' else 'b'}"


def files(tag, seed, law):
    return dict(
        t9i=f'data/stage9i_tables_t3{tag}_{seed}_{law}.npz',
        t9j=f'data/stage9j_tables_t3{tag}_{seed}_{law}.npz',
        l9i=f'data/stage9i_lpp_t3{tag}_{seed}_{law}.npy',
        l9j=f'data/stage9j_lpp_t3{tag}_{seed}_{law}.npy',
        x9i=f'data/stage9i_finealpha_t3{tag}.txt',
        x9j=f'data/stage9j_stdext_t3{tag}.txt')


def scfg(tag):
    return {'tables': [f'data/stage9i_tables_t3{tag}_{{seed}}_{{law}}.npz'
                       f'#STD#A_FINE',
                       f'data/stage9j_tables_t3{tag}_{{seed}}_{{law}}.npz'
                       f'#STDX#A_EXT'],
            'lpp': [f'data/stage9i_lpp_t3{tag}_{{seed}}_{{law}}.npy',
                    f'data/stage9j_lpp_t3{tag}_{{seed}}_{{law}}.npy']}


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
    for tag, seed, law in cells:
        sc = scfg(tag)
        ALL, gS, LNPI = R.load_strata(sc, seed, law)
        mats, shp, _ = R.strata_mats(R.load_strata_lpp(sc, seed, law))
        assert shp == ALL.shape, (shp, ALL.shape)
        if H0q is None:
            _, H0q = R.boot_hists(pp, 1, list(range(shp[1])), identity=True)
        A0 = R.strata_from_hist(H0q, mats, shp)[0]
        del mats
        k = f'{tag}_{seed}_{law}'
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
        sys.exit(f"stage 4QF read: the leg '{state}' did not finish")
    with np.load(store) as z:
        return {k: z[k] for k in z.files}


# ------------------------------------------------------------ committed
def committed():
    """column '2.0 corrected' of U02, U50, U51 of the reads of tag c20, as
    printed strings"""
    got = {}
    for l in io.open(REF, encoding='utf-8').read().split('\n'):
        m = re.match(r'^(U02|U50|U51) ', l)
        if not m:
            continue
        for law, seed, a, b, c, d in re.findall(
                r'(simple|BE) (\d+) (\S+) \| (\S+) \| (\S+) \| ([^;\s]+)', l):
            got[(m.group(1), law, int(seed))] = d
    assert len(got) == 12, got
    return got


def same_digits(v, s):
    nd = len(s.split('.')[1])
    f = f'{v:+.{nd}f}' if s[0] in '+-' else f'{v:.{nd}f}'
    return f == s, f


def own_line(path, rx):
    if not os.path.exists(path):
        return None
    for l in io.open(path, encoding='utf-8').read().split('\n'):
        if re.match(rx, l.strip()):
            return l.strip()
    return None


def gates_line(path):
    if not os.path.exists(path):
        return 'text missing'
    t = io.open(path, encoding='utf-8').read()
    if 'GATES FAILED' in t:
        return 'GATES FAILED'
    m = re.search(r'^GATES: .*$', t, re.M)
    return m.group(0) if m else 'no gates line'


# ------------------------------------------------------------ main
def main():
    for k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_ROT',
              'S4QE_STRATA', 'S4QE_STRATA_DIR', 'S4QE_OUT'):
        if k in os.environ:
            sys.exit(f"stage 4QF read: unset {k} and run again")
    if os.path.exists(os.path.join(ROOT, OUTP)):
        sys.exit(f"stage 4QF read: {OUTP} exists and is not overwritten; "
                 f"name a new output with env S4QF_OUT")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    t0 = time.time()
    sys.path.insert(0, HERE)
    os.chdir(ROOT)
    import dr4_t3_read as R           # no pairs are loaded in this process
    import stage4qe_reads as M        # its readers, parsers and Tables
    assert not M.ALT

    # which cells exist
    want = [(t, s, l) for t, s in PRESENT for l in FAMS]
    for s in NEW:
        want += [(newtag(s, l), s, l) for l in FAMS]
    if any(os.path.exists(files(newtag(s, l), s, l)['x9j'])
           or os.path.exists(files(newtag(s, l), s, l)['t9i'])
           for s in MORE for l in FAMS):
        for s in MORE:
            want += [(newtag(s, l), s, l) for l in FAMS]
    idc = ('c20id0', 31, 'simple')

    def exists(c):
        return all(os.path.exists(p) for p in files(*c).values())
    have = [c for c in want if exists(c)]
    miss = [c for c in want if not exists(c)]
    read = have + ([idc] if exists(idc) else [])

    out(f"STAGE 4QF, part A, the read (calcs/stage4qf_spec.md). Run {stamp}. "
        f"EDR3 only; no DR4 table; no GPU.")
    out("Stratified tables rebuilt on pair velocities with the axis turn "
        "removed (T3_ROT=1) from the stored cell log-probabilities of each "
        "cell; read by the sources of calcs/stage11b_r1read.py and "
        "calcs/stage11h_fcompladder.py as calcs/stage4qe_reads.py runs them.")
    out("E = -(lnZ(0.5) - lnZ(0)), clean strata Q1-Q3 jointly, measured "
        "companion prior (key S50); E10 = the same at companion node 0.10 "
        "(S02); A = marginal amplitude of the clean strata (S51); weakest = "
        "the clean stratum with the smallest exclusion (S52-S54, as row P45).")
    out(f"cells expected {len(want)}, present {len(have)}"
        + (f"; MISSING {len(miss)}: " + ', '.join(
            f'{t} {s} {l}' for t, s, l in miss) if miss else '')
        + ("; identity cell c20id0 31 simple present" if exists(idc)
           else "; identity cell c20id0 not present"))
    out('')

    with tempfile.TemporaryDirectory() as tmp:
        B = run_leg('off', tmp, read)
        A = run_leg('on', tmp, read)
    assert int(B['n']) == int(A['n']) == 14071, (B['n'], A['n'])
    dmax = max(float(B['d_' + f'{t}_{s}_{l}']) for t, s, l in read)
    check('Q01', dmax <= TOL,
          f"switch off, the rebuilt strata tables equal the stored tables of "
          f"every cell read: largest |difference| {dmax:.2e} (bar {TOL:g} "
          f"in lnL; {len(read)} cells)")

    tape = M.Tape()
    S12, _ = M.take12(R, tape)
    zref = {(kind, law): np.load(f'data/stage9{kind}_tables_{s}_{law}.npz',
                                 allow_pickle=True)
            for kind in 'ij' for law in FAMS for s in (31,)}
    vals = {}
    nshare = 0
    for c in read:
        t, s, l = c
        k = f'{t}_{s}_{l}'
        # the entries the readers take from the stored file of the slot
        # (all but the lnL table) are the cell's own
        zi, zj = np.load(files(*c)['t9i']), np.load(files(*c)['t9j'])
        for kind, z, keys in (('i', zi, ('A_FINE', 'LNPI')),
                              ('j', zj, ('A_EXT', 'LNPI'))):
            for law_ in FAMS:
                for key in keys:
                    nshare += 1
                    assert np.array_equal(z[key], zref[(kind, law_)][key]), \
                        (c, kind, key)
        assert np.array_equal(A['LNPI_' + k], zi['LNPI'])
        tabs = M.Tables({r: A['ALL_' + k] for r in M.RUNS})
        Xb = M.parse11b(M.run11b(S12, tabs, wide=True))
        H = M.parse11h(M.run11h(S12, tabs, wide=True))
        Xn = M.parse11b(M.run11b(S12, tabs, wide=False))
        slot = ('simple', 31)
        for r in M.RUNS:
            assert Xb['A'][r] == Xb['A'][slot] and Xb['C'][r] == Xb['C'][slot] \
                and H[r]['0.10'] == H[slot]['0.10'], (c, r)
        joint = Xb['A'][slot][4]
        # the widened pass against the reader's own digits (as C06)
        assert f"{joint:+.2f}" == f"{Xn['A'][slot][4]:+.2f}" and \
            f"{Xb['C'][slot]['DROP']:.3f}" == f"{Xn['C'][slot]['DROP']:.3f}", c
        qv = Xb['A'][slot][:3]
        v, qw = max((qv[q], q) for q in range(3))
        vals[c] = dict(E=-joint, E10=-H[slot]['0.10'][0],
                       A=Xb['C'][slot]['DROP'], j=joint, j10=H[slot]['0.10'][0],
                       weak=-v, wq=qw, qs=qv,
                       power=own_line(files(*c)['x9i'],
                                      rf"^\[{l} {s}\] G9I-P power"),
                       g9i=gates_line(files(*c)['x9i']),
                       g9j=gates_line(files(*c)['x9j']))
    out(f"(the {nshare} grid entries the readers take from the stored files "
        f"of their slots, A_FINE, A_EXT and LNPI, equal each cell's own)")

    # identity of the reader on the four cells of tag c20
    ref = committed()
    for law in FAMS:
        for s in (31, 101):
            c = ('c20', s, law)
            if c not in vals:
                check(f'R{law[0]}{s}', False, f'cell c20 {s} {law} missing')
                continue
            for key, name, v in (('U50', 'E', vals[c]['j']),
                                 ('U02', 'E10', vals[c]['j10']),
                                 ('U51', 'A', vals[c]['A'])):
                ok, got = same_digits(v, ref[(key, law, s)])
                check(f'R-{name}-{law}-{s}', ok,
                      f"{law} {s}: {name} read {got} against the committed "
                      f"{ref[(key, law, s)]} ({REF}, {key}, column '2.0 "
                      f"corrected')")
    if idc in vals:
        a, b = vals[idc], vals[('c20', 31, 'simple')]
        ok = all(a[k] == b[k] for k in ('j', 'j10', 'A', 'weak', 'wq'))
        check('R-id0', ok, f"identity cell c20id0 31 simple against c20 31 "
              f"simple: E {a['E']:.12f} / {b['E']:.12f}, E10 "
              f"{a['E10']:.12f} / {b['E10']:.12f}, A {a['A']:.12f} / "
              f"{b['A']:.12f}")
    out('')

    # per cell
    out("PER CELL (corrected velocities; tag, realization, family)")
    real = [c for c in have]
    for c in real:
        v = vals[c]
        t, s, l = c
        out(f"  {t:<9} {s:>3} {l:<6}  E {v['E']:6.2f} ({v['E']:.5f})  "
            f"E10 {v['E10']:6.2f} ({v['E10']:.5f})  A {v['A']:.3f} "
            f"({v['A']:.6f})  weakest Q{v['wq'] + 1} {v['weak']:.2f} "
            f"(Q1-Q3: " + '/'.join(f"{-x:.2f}" for x in v['qs']) + ")")
        out(f"            power: {v['power'] or 'no power line in the 9I text'}")
        out(f"            gates: 9I {v['g9i']}; 9J {v['g9j']}")
    out('')

    # per family
    out("PER FAMILY (over the realizations present; standard deviation with "
        "ddof 1)")
    for l in FAMS:
        cs = [c for c in real if c[2] == l]
        if not cs:
            out(f"  {l}: no cell")
            continue
        for key in ('E', 'E10', 'A'):
            x = np.array([vals[c][key] for c in cs])
            sd = float(np.std(x, ddof=1)) if len(x) > 1 else float('nan')
            out(f"  {l:<6} {key:<3} n {len(x)}: mean {x.mean():.4f}, sd "
                f"{sd:.4f}, min {x.min():.4f}, max {x.max():.4f}")
    out('')

    # the lines of the plan
    Es = [vals[c]['E'] for c in real]
    E10s = [vals[c]['E10'] for c in real]
    As = [vals[c]['A'] for c in real]
    if not real:
        out("no cell: no line applied")
    else:
        emin = min(Es)
        cmin = real[int(np.argmin(Es))]
        e10min = min(E10s)
        c10 = real[int(np.argmin(E10s))]
        nexp = len(want)
        prov = len(real) < nexp
        out(f"THE LINES OF THE PLAN (calcs/stage4qf_spec.md, part A), on "
            f"{len(real)} of {nexp} cells"
            + (" -- PROVISIONAL, cells missing" if prov else ""))
        out(f"  smallest E {emin:.4f} ({cmin[0]} {cmin[1]} {cmin[2]}); "
            f"smallest E10 {e10min:.4f} ({c10[0]} {c10[1]} {c10[2]}); "
            f"largest A {max(As):.6f}")
        if emin < 0:
            ve = 'FAILS (an E below 0)'
        elif emin < 5:
            ve = 'WEAKENED (an E between 0 and 5, none below 0)'
        elif max(As) <= 0.05:
            ve = 'HOLDS (every E at least 5, every A at most 0.05)'
        else:
            ve = ('NONE OF THE THREE: every E at least 5 but an A above 0.05 '
                  '(the plan names no line for this case)')
        out(f"  E: {ve}")
        if e10min < 0:
            v10 = 'FAILS (an E10 below 0)'
        elif e10min < 2:
            v10 = 'NOT ESTABLISHED (an E10 between 0 and 2)'
        else:
            v10 = 'HOLDS (every E10 at least 2)'
        out(f"  E10: {v10}")
        more = 5 <= emin < 10
        out(f"  four further realizations (606, 707, 808, 909): "
            f"{'ASKED FOR' if more else 'not asked for'} (smallest E "
            f"{emin:.2f}; the rule asks for them if it lies between 5 and 10"
            + (", read on the twelve cells" if not prov else
               "; to be read again when all cells exist") + ")")
        npw = sum(1 for c in real if c[0] != 'c20' and vals[c]['power']
                  and vals[c]['power'].endswith('FAIL'))
        nnew = sum(1 for c in real if c[0] != 'c20')
        out(f"  power test failed in {npw} of {nnew} new cells")
    out('')
    nbad = [n for n, ok in CHECKS if not ok]
    out(f"checks: {len(CHECKS) - len(nbad)} of {len(CHECKS)} PASS"
        + (f"; FAILED: {', '.join(nbad)}" if nbad else ''))
    out(f"done ({(time.time() - t0) / 60:.1f} min)")
    with io.open(os.path.join(ROOT, OUTP), 'w', encoding='utf-8',
                 newline='\n') as f:
        f.write('\n'.join(lines) + '\n')
    print(f"saved: {OUTP}")
    sys.exit(1 if nbad else 0)


if __name__ == '__main__':
    if len(sys.argv) == 5 and sys.argv[1] == '--leg':
        leg(*sys.argv[2:])
    else:
        main()
