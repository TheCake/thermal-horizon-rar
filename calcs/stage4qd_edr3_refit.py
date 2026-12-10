# -*- coding: utf-8 -*-
"""
STAGE 4QD: the EDR3 fit numbers behind Paper 1 on velocities with the axis
turn removed. (EDR3 catalogue only; no DR4 table is read.)

Stage 4QB found that the loader differenced the proper-motion components of
the two stars of a pair without removing the turn of the east/north axes
between them (loader env T3_ROT=1 removes it). The fitted numbers of the EDR3
sample were made on the uncorrected velocities. The identity regression of
the registration (calcs/dr4_t3_cfg_identity.json: strata tables b2id,
full-sample cube a2id, leakage rule) stores the model log-probability of
every histogram cell, so a table on corrected velocities needs no new fit:
table = histogram of the pairs x stored cell log-probabilities
(rebuild_tables of calcs/dr4_t3_read.py).

Two legs, each in its own process (the reader caches the pairs it loads, so
one process = one state of the switch): T3_ROT unset ("before") and T3_ROT=1
("after"). The child sets or removes T3_ROT before it imports the reader.

Readers, taken from their source (only the named definitions are executed;
no formula is retyped here):
  strata       the combiner of calcs/stage11b_r1read.py (marg_shared, a_of,
               d05), as gate R1 of calcs/dr4_t3_read.py uses it: the drop
               lnZ(0.5) - lnZ(0) per quality quartile and for the joint of
               the clean strata Q1-Q3, the marginal amplitude of the clean
               strata (M-DROP) and of all four (M-STD).
  full sample  calcs/stage7jz_read.py (the LANDED-CONV lines and seed means
               of data/stage12a_kernel_read.txt; five-node noise grid) and
               the pinned-fraction block of calcs/paper1_figures.py (six-node
               noise grid), run as calcs/stage12a_kernel_read.py runs them:
               its reader_A, reader_C and loaders, with the cube load
               returning the cube handed in.

Gates (pass marks fixed in calcs/dr4_t3_spec_D.md, addition of 2026-12-10
11:59 UTC, before the run):
  G1 with the switch unset the rebuilt strata tables and full-sample cubes
     equal the stored ones within 1e-9.
  G2 with the switch unset the printed numbers are reproduced to their
     printed digits: for the strata the "new" rows of
     data/stage11b_r1read.txt (the drop at amplitude 0.5 per quartile and
     joint, the marginal amplitudes); for the full sample the per-run and
     seed-mean values of the amplitude and of the gain over Newton under the
     adopted companion prior in data/stage12a_kernel_read.txt (0.64 at +10.0
     and 0.68 at +8.7 as seed means). If the identity tables are not the
     tables behind a printed file, the script says which and by how much,
     and that part of G2 is reported as not checkable, not as passed.
  G3 the two loads hold the same 14,071 pairs with the same quality quartile
     and the same separation bin.
The statements E2 to E4 of the same addition are read at the end (HIT or
MISSED, on unrounded values; a different outcome on the printed digits is
said in the line). The script exits non-zero if G1, G3 or a checkable part
of G2 fails, and then does not read the corrected tables.

Option --cube a2c (second run; addition of 2026-12-10 12:14 UTC headed
"stage 4QD, first run"). The first run found that the identity cube a2id is
not the cube behind data/stage12a_kernel_read.txt. With --cube a2c the
full-sample entry of the identity config points at
data/stage7j_cube_full_lker90_t3a2c_{seed}_{law}.npy and its cell
log-probabilities data/stage7j_logpp_full_lker90_t3a2c_{seed}_{law}.npy
(check A2c of calcs/dr4_t3_cmp.py: the two-epoch build at the identity
point, equal to the lker90 cubes); the config is changed in memory, in the
legs and in the parent, and nothing else in it changes (same five amplitude
nodes 0, 0.5, 1, 1.5, 2; the strata block as it is). Pass marks as above,
with the full-sample part of G2 checkable: the six printed values must be
reproduced with the switch unset (PASS or FAIL), and the corrected tables
are read only if G1, both parts of G2 and G3 pass. Statements E2 to E4 as
written at 11:59 and E5 of the addition of 12:14. Without the option
(--cube a2id) the script is the first run.

run from the repo root:  py -X utf8 calcs/stage4qd_edr3_refit.py
                         py -X utf8 calcs/stage4qd_edr3_refit.py --cube a2c
reads  calcs/dr4_t3_cfg_identity.json and the tables, cubes and cell
       log-probabilities it names (with --cube a2c the a2c cube and its
       cell log-probabilities in place of a2id's); data/edr3_binaries.fits.gz
       (through calcs/dr4_t3_loader.py); data/stage9i_tables_*,
       data/stage9j_tables_* and data/stage7j_cube_full_lker90_* (the tables
       behind the two printed files); data/stage11b_r1read.txt,
       data/stage12a_kernel_read.txt; data/stage7jz_prior.npz and
       data/stage7j_prior.npz (the companion priors, read by
       calcs/stage7jz_read.py)
writes data/stage4qd_edr3_refit.txt; with --cube a2c
       data/stage4qd_edr3_refit_a2c.txt
"""
import argparse
import contextlib
import datetime
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUTS = {'a2id': 'data/stage4qd_edr3_refit.txt',
        'a2c': 'data/stage4qd_edr3_refit_a2c.txt'}
RUNS =[('simple', 31), ('simple', 101), ('BE', 31), ('BE', 101)]
FAMS = ('simple', 'BE')
QN = ('Q1', 'Q2', 'Q3', 'Q4')
NPAIRS = 14071                 # G3
TOL = 1e-9                     # G1
PRINTED_S = 'data/stage11b_r1read.txt'
PRINTED_F = 'data/stage12a_kernel_read.txt'
CUBE_PRINTED = 'lker90'        # the tag stage12a_kernel_read.py measures on
# check A2c of calcs/dr4_t3_cmp.py: the two-epoch build at the identity
# point against the lker90 cubes, with stored cell log-probabilities
CUBE_A2C = 'data/stage7j_cube_full_lker90_t3a2c_{seed}_{law}.npy'
LPP_A2C = 'data/stage7j_logpp_full_lker90_t3a2c_{seed}_{law}.npy'
lines = []
T0 = time.time()


def out(s=''):
    print(s, flush=True)
    lines.append(s)


def config(R, cube):
    """the identity config; with cube 'a2c' its full-sample entry (leakage
    rule) points at the a2c cube and its cell log-probabilities. Built in
    memory; no other key changes: the amplitude grid of the entry is the
    five-node grid the a2c cube was built on (calcs/stage7j_marginal.py,
    A_GRID without T3_AGRID=fine; load_option of the reader asserts the
    cube's first axis against it), and its flag 'coarse' (a grid other than
    the registered fine one) holds for a2c as for a2id and is not read by
    rebuild_tables"""
    cfg = json.load(io.open(R.IDENTITY_CFG, encoding='utf-8'))
    assert cube in OUTS, cube
    if cube == 'a2c':
        fc = cfg['options']['base']['full']['leak']
        fc['cube'], fc['lpp'] = CUBE_A2C, LPP_A2C
    return cfg


# ------------------------------------------------------------- one leg
def leg(state, store, cube):
    """one state of the switch in one process: T3_ROT is set or removed
    BEFORE the reader (and with it the loader) is imported; the rebuilt
    tables and the per-pair arrays go to the file `store`"""
    if state == 'on':
        os.environ['T3_ROT'] = '1'
    else:
        os.environ.pop('T3_ROT', None)
    sys.path.insert(0, HERE)
    import dr4_t3_read as R
    from dr4_t3_loader import NV, NG
    cfg = config(R, cube)
    assert cfg.get('source', 'edr3') == 'edr3'
    assert R.rot_on() == (state == 'on')
    t0 = time.time()
    tables, dmax, dfull, notes = R.rebuild_tables(cfg)
    assert not notes and dfull is not None, notes   # every cube was rebuilt
    pp = R.pairs(cfg)
    assert pp['same'], 'per-pair cells do not rebuild the loader histogram'
    assert bool(pp['L']['rot']) == (state == 'on')
    keep = dict(dmax=dmax, dfull=dfull, n=pp['n'],
                rows=np.flatnonzero(pp['L']['ok']), strat=pp['strat'],
                cell=pp['cell'], sepbin=pp['cell'] // (NV*NG))
    for (opt, law, seed), (ALL, gS, LNPI, cubes, gF, _, _) in tables.items():
        assert opt == 'base' and list(cubes) == ['leak'], (opt, list(cubes))
        k = f'{law}_{seed}'
        keep['ALL_' + k], keep['gS_' + k], keep['LNPI_' + k] = ALL, gS, LNPI
        keep['CUBE_' + k], keep['gF_' + k] = cubes['leak'], gF['leak']
    np.savez(store, **keep)
    print(f"  leg T3_ROT={R.rot_state()}: {pp['n']} pairs, tables rebuilt in "
          f"{time.time() - t0:.0f} s", flush=True)


def run_leg(state, tmp, cube):
    """run this script as a child for one leg -> dict of its arrays"""
    store = os.path.join(tmp, f'leg_{state}.npz')
    env = dict(os.environ)
    env.pop('T3_ROT', None)
    r = subprocess.run([sys.executable, '-X', 'utf8',
                        os.path.abspath(__file__), '--leg', state,
                        '--store', store, '--cube', cube], env=env, cwd=ROOT)
    if r.returncode != 0:
        sys.exit(f"stage 4QD: the leg '{state}' did not finish")
    with np.load(store) as z:
        return {k: z[k] for k in z.files}


# ------------------------------------------------------------- readers
def strata_read(R, ALL, gS, LNPI, law, seed):
    """the stage11b numbers of one run and their printed strings, formed
    as gate R1 of calcs/dr4_t3_read.py forms them"""
    marg_shared, a_of, d05 = (R.C11B['marg_shared'], R.C11B['a_of'],
                              R.C11B['d05'])
    assert ALL.shape[0] == len(gS) == 13, (ALL.shape, len(gS))
    dj = d05(marg_shared(ALL, LNPI, (0, 1, 2), 13), gS)
    am, _ = a_of(marg_shared(ALL, LNPI, (0, 1, 2), 13), gS)
    amS, _ = a_of(marg_shared(ALL, LNPI, (0, 1, 2, 3), 13), gS)
    rowq = [d05(marg_shared(ALL, LNPI, (q,), 13), gS) for q in range(4)]
    strings = [
        f'  [{law} {seed}] new  ' + ' '.join(
            f'{q}:{v:+7.2f}' for q, v in zip(QN, rowq)) +
        f'  M-DROP joint {dj:+8.2f}',
        f'  [{law} {seed}] M-DROP: new {am:.3f}',
        f'  [{law} {seed}] M-STD: new {amS:.3f}']
    return dict(q=rowq, joint=dj, mdrop=am, mstd=amS, strings=strings)


class Shelf:
    """stands in for numpy inside loaders() of
    calcs/stage12a_kernel_read.py: load(path) returns the cube handed in
    for the (seed, law) of the path, so the three slices of loaders() (the
    six-node cube, its fpm <= 2.4 part, that part at sq = 0) stay the
    source's own"""
    RX = re.compile(r'data/stage7j_cube_full_shelf_(\d+)_(simple|BE)\.npy')

    def __init__(self, cubes):
        self.cubes = cubes

    def load(self, path):
        m = self.RX.fullmatch(path)
        assert m, path
        return self.cubes[(m.group(2), int(m.group(1)))]


def shelf_loaders(R, cubes):
    ns, _, _ = R.ast_take('calcs/stage12a_kernel_read.py',
                          funcs=('loaders',), inject=dict(np=Shelf(cubes)))
    return ns['loaders']('shelf')


def full_read(S12, ld):
    """the two full-sample readers on the cubes behind the loaders ld ->
    unrounded numbers and the readers' own printed lines"""
    nsA, txA = S12['reader_A'](ld)
    nsC, txC = S12['reader_C'](ld)
    os.chdir(ROOT)
    op = nsA['OPER']
    assert op == 'LANDED-CONV', op
    la = txA.split('\n')

    def one(start):
        hit = [l for l in la if l.startswith(start)]
        assert len(hit) == 1, (start, len(hit))
        return hit[0]
    cell, line = {}, {}
    for law, seed in RUNS:
        am, dn, _ = nsA['res'][(law, seed, op)]
        cell[(law, seed)] = (float(am), float(dn))
        line[(law, seed)] = one(f'[{law} {seed}] {op}: ')
    mean = {v[0]: (float(v[1]), float(v[2])) for v in nsA['verdict_lines']}
    mline = {law: one(f'{law} seed-mean @ {op}: ') for law in FAMS}
    pin = {(l, s, fv): tuple(map(float, nsC['pin'][(l, s, fv)]))
           for l, s in RUNS for fv in (0.10, 0.20, 0.35)}
    # the amplitude and the gain as the reader prints them (its own format)
    digits = [line[c].split(' P(sq)=')[0] for c in RUNS] + \
             [mline[law].split(' | ')[0] for law in FAMS]
    return dict(cell=cell, line=line, mean=mean, mline=mline, pin=pin,
                digits=digits, textA=la, textC=txC.strip('\n'),
                agrid=np.asarray(nsA['A_GRID'], float))


def share(line, name):
    """a posterior share list as the reader's line prints it"""
    return re.search(r'P\(' + name + r'\)=(\[[^\]]*\])', line).group(1)


def finish(gates, cube):
    bad = [g for g, v in gates.items() if v == 'FAIL']
    out(f"\nruntime {time.time() - T0:.0f} s")
    out("gates: " + ', '.join(f"{g} {v}" for g, v in gates.items()))
    out(f"gates {'FAIL' if bad else 'PASS'}"
        + ('' if bad or 'NOT CHECKABLE' not in gates.values() else
           ' where checkable (a part reported NOT CHECKABLE is not a pass)'))
    with open(OUTS[cube], 'w', encoding='ascii', errors='backslashreplace',
              newline='\n') as f:
        f.write('\n'.join(lines) + '\n')
    sys.exit(1 if bad else 0)


def verdict(raw, printed):
    s = 'HIT' if raw else 'MISSED'
    if raw != printed:
        s += f" (on the printed digits: {'HIT' if printed else 'MISSED'})"
    return s


# -------------------------------------------------------------- parent
def main(cube='a2id'):
    for k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR'):
        if k in os.environ:
            sys.exit(f"stage 4QD is EDR3 only: unset {k} and run again")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    sys.path.insert(0, HERE)
    import dr4_t3_read as R          # no pairs are loaded in this process
    os.chdir(ROOT)
    S12, H12, _ = R.ast_take(
        'calcs/stage12a_kernel_read.py',
        funcs=('src_of', 'sub', 'cut', 'line_of', 'loaders', 'run',
               'reader_A', 'reader_C'),
        consts=('L6',),
        inject=dict(os=os, io=io, contextlib=contextlib, HERE=R.HERE))
    sha = lambda n: hashlib.sha256(                         # noqa: E731
        S12['src_of'](n).encode('utf-8')).hexdigest()[:16]
    first = cube == 'a2id'           # the first run, wording unchanged
    cfg = config(R, cube)
    sc = cfg['options']['base']['strata']
    fc = cfg['options']['base']['full']['leak']
    assert [(l, s) for l in cfg['laws'] for s in cfg['seeds']] == RUNS
    ref_s = io.open(PRINTED_S, encoding='utf-8').read().splitlines()
    ref_f = io.open(PRINTED_F, encoding='utf-8').read().splitlines()
    gates = {}

    out(f"STAGE 4QD: the EDR3 fit numbers behind Paper 1 on velocities with "
        f"the axis turn removed. Run {stamp}")
    if first:
        out("EDR3 catalogue only, no DR4 table. Tables = histogram of the "
            "pairs x stored cell log-probabilities")
        out(f"of the identity regression ({R.IDENTITY_CFG}: strata tables "
            f"b2id, full-sample cube a2id,")
        out("leakage rule), rebuilt by rebuild_tables of "
            "calcs/dr4_t3_read.py with the loader switch T3_ROT unset")
        out('("before") and set to 1 ("after"), each in its own process.')
    else:
        out(f"Second run, option --cube {cube}. EDR3 catalogue only, no DR4 "
            f"table. Tables = histogram of the pairs x stored")
        out(f"cell log-probabilities: strata tables b2id of the identity "
            f"regression ({R.IDENTITY_CFG});")
        out(f"full-sample cube {cube}, leakage rule ({fc['cube']}")
        out(f"with {fc['lpp']}), in place of the identity")
        out("cube a2id. Rebuilt by rebuild_tables of calcs/dr4_t3_read.py "
            "with the loader switch T3_ROT unset")
        out('("before") and set to 1 ("after"), each in its own process.')
    out(f"readers from source: strata combiner calcs/stage11b_r1read.py "
        f"(sha256 {R.H11B}); full sample")
    out(f"calcs/stage7jz_read.py (sha256 {sha('stage7jz_read.py')}) and the "
        f"pinned-fraction block of calcs/paper1_figures.py")
    out(f"(sha256 {sha('paper1_figures.py')}), run through reader_A, "
        f"reader_C and loaders of calcs/stage12a_kernel_read.py")
    if first:
        out(f"(sha256 {H12}). Pass marks and statements: "
            f"calcs/dr4_t3_spec_D.md, addition of 2026-12-10 11:59 UTC.")
    else:
        out(f"(sha256 {H12}). Pass marks and statements: "
            f"calcs/dr4_t3_spec_D.md, additions of 2026-12-10 11:59 UTC and")
        out('12:14 UTC (the one headed "stage 4QD, first run").')

    # ---------------- which stored tables are behind the printed files
    out(f"\nare the {'identity tables' if first else 'tables read here'} "
        f"the tables behind the printed files? "
        "(max |difference| per run, in the order")
    out("simple 31, simple 101, BE 31, BE 101)")
    ds, grid_same = [], True
    stored_s, stored_c, printed_c = {}, {}, {}
    ld_printed = S12['loaders'](CUBE_PRINTED)
    for law, seed in RUNS:
        Ai, gi, Li = R.load_strata(sc, seed, law)
        Ap, gp, Lp = R.load_strata(R.STRATA_EDR3, seed, law)
        same = (Ai.shape == Ap.shape and np.array_equal(gi, gp)
                and np.array_equal(Li, Lp))
        grid_same &= same
        ds.append(float(np.max(np.abs(Ai - Ap))) if same else float('nan'))
        stored_s[(law, seed)] = (Ai, gi, Li)
        stored_c[(law, seed)] = np.load(fc['cube'].format(seed=seed, law=law))
        printed_c[(law, seed)] = ld_printed['KC6'](seed, law)
    s_ident = grid_same and max(ds) == 0.0
    out(f"  strata: b2id against data/stage9i_tables_{{seed}}_{{law}}.npz + "
        f"data/stage9j_tables_{{seed}}_{{law}}.npz")
    out(f"    (the tables {PRINTED_S} was printed from): "
        + ("same 13 amplitude nodes, same companion prior, same shape; "
           if grid_same else "THE GRIDS DIFFER; ")
        + ', '.join(f"{v:.2e}" for v in ds)
        + (" -> identical" if s_ident else " -> NOT identical"))
    shp_same = all(stored_c[c].shape == printed_c[c].shape for c in RUNS)
    dc = [float(np.max(np.abs(stored_c[c] - printed_c[c]))) if shp_same
          else float('nan') for c in RUNS]
    c_ident = shp_same and max(dc) == 0.0
    out(f"  full sample: {cube} against data/stage7j_cube_full_"
        f"{CUBE_PRINTED}_{{seed}}_{{law}}.npy")
    out(f"    (the cubes {PRINTED_F} was printed from): "
        + ("same shape; " if shp_same else "THE SHAPES DIFFER; ")
        + ', '.join(f"{v:.2e}" for v in dc)
        + (" -> identical" if c_ident else " -> NOT identical"))
    if first and not c_ident:
        # which cube the identity cube is, and where a rebuild of the
        # printed file's cubes with stored cell probabilities lies
        p_old = R.EDR3_CFG['options']['base']['full']['leak']['cube']
        if all(os.path.exists(p_old.format(seed=s, law=l)) for l, s in RUNS):
            d = [float(np.max(np.abs(stored_c[(l, s)] - np.load(
                p_old.format(seed=s, law=l))))) for l, s in RUNS]
            out(f"    a2id against {p_old}: "
                + ', '.join(f"{v:.2e}" for v in d))
            out("    (the cube of stage 8L-b, tag lker: legacy selection "
                "switches and the eccentricity sector at 0.95, checks A1")
            out("    and A2 of calcs/dr4_t3_cmp.py; the lker90 cubes are "
                "the build of stage 12A with the sector at 0.90)")
        if all(os.path.exists(p.format(seed=s, law=l)) for l, s in RUNS
               for p in (CUBE_A2C, LPP_A2C)):
            d = [float(np.max(np.abs(printed_c[(l, s)] - np.load(
                CUBE_A2C.format(seed=s, law=l))))) for l, s in RUNS]
            out(f"    the {CUBE_PRINTED} cubes against {CUBE_A2C}: "
                + ', '.join(f"{v:.2e}" for v in d))
            out("    (check A2c of calcs/dr4_t3_cmp.py; its cell "
                "log-probabilities are stored, so the same rebuild is "
                "possible on")
            out("    that cube; the addition names the identity cube, and "
                "only that one is read here)")

    with tempfile.TemporaryDirectory(prefix='stage4qd_') as tmp:
        # ------------------------------------------- leg before, G1, G2
        out('\nleg "before" (T3_ROT unset)')
        B = run_leg('off', tmp, cube)
        gates['G1'] = 'PASS' if (float(B['dmax']) <= TOL
                                 and float(B['dfull']) <= TOL) else 'FAIL'
        out(f"G1 rebuilt against stored, largest |difference|: strata tables "
            f"{float(B['dmax']):.3e}, full-sample cubes "
            f"{float(B['dfull']):.3e} (mark {TOL:g} each) -> {gates['G1']}")
        if gates['G1'] == 'FAIL':
            out("stopped: the corrected tables are not read")
            finish(gates, cube)

        sb, n_ok, n_all, miss = {}, 0, 0, []
        for law, seed in RUNS:
            k = f'{law}_{seed}'
            sb[(law, seed)] = strata_read(R, B['ALL_' + k], B['gS_' + k],
                                          B['LNPI_' + k], law, seed)
            for s in sb[(law, seed)]['strings']:
                hit = any(l == s or l.startswith(s + ' ') for l in ref_s)
                n_all += 1
                n_ok += hit
                if not hit:
                    miss.append(s.strip())
        if s_ident:
            ga = 'PASS' if n_ok == n_all else 'FAIL'
        else:
            ga = 'NOT CHECKABLE'
        out(f"G2 strata: {n_ok}/{n_all} printed strings of {PRINTED_S} "
            f"reproduced (per run: the row of drops Q1-Q4 with the joint, "
            f"M-DROP, M-STD)"
            + ('' if s_ident else f"; the identity tables differ from the "
               f"tables behind the file by up to {np.nanmax(ds):.2e}")
            + f" -> {ga}" + (f"; not reproduced: {miss}" if miss else ''))

        fb = full_read(S12, shelf_loaders(R, {
            c: B[f'CUBE_{c[0]}_{c[1]}'] for c in RUNS}))
        fs = full_read(S12, shelf_loaders(R, stored_c))
        fp = full_read(S12, ld_printed)
        # the amplitude nodes of the config entry are the reader's own
        assert all(np.array_equal(B[f'gF_{l}_{s}'], fb['agrid'])
                   for l, s in RUNS)

        def nhit(fr):
            return sum(any(l.startswith('  ' + s + ' ') for l in ref_f)
                       for s in fr['digits'])
        n_text = sum(('  ' + l) in ref_f for l in fp['textA'][:-1])
        if c_ident or not first:
            # second run: checkable by its pass mark, PASS or FAIL
            gb = 'PASS' if nhit(fb) == 6 else 'FAIL'
        else:
            gb = 'NOT CHECKABLE'
        out(f"G2 full sample: {nhit(fb)}/6 printed values of {PRINTED_F} "
            f"reproduced (amplitude and gain: four runs, two seed means)"
            + ('' if c_ident else
               f"; the {'identity cube' if first else 'cube ' + cube} is "
               f"not the cube "
               f"behind the file (it differs by up to {np.nanmax(dc):.2e})")
            + f" -> {gb}")
        out(f"   reader check, not a gate: the same reader path on the "
            f"stored {CUBE_PRINTED} cubes reproduces {nhit(fp)}/6 of these "
            f"values,")
        out(f"   {n_text}/{len(fp['textA']) - 1} lines of reader A's text "
            f"and the pinned-fraction line "
            f"({'yes' if ('  ' + fp['textC']) in ref_f else 'NO'}) "
            f"of {PRINTED_F}")
        same_sb = fs['digits'] == fb['digits']
        dsb = max(max(abs(fs['cell'][c][i] - fb['cell'][c][i])
                      for c in RUNS for i in (0, 1)),
                  max(abs(fs['mean'][l][i] - fb['mean'][l][i])
                      for l in FAMS for i in (0, 1)))
        if first:
            out("   the stored (not rebuilt) identity cube a2id through the "
                "same reader, the like-for-like \"before\":")
        else:
            out(f"   the stored (not rebuilt) cube {cube} through the same "
                f"reader:")
        for s in fs['digits']:
            out(f"     {s}")
        out(f"   rebuilt with the switch unset: "
            f"{'the same six printed values' if same_sb else 'DIFFERENT'}"
            f" (largest |difference| of an unrounded value {dsb:.1e})")
        gates['G2 strata'], gates['G2 full sample'] = ga, gb
        # second run: the corrected tables are read only on PASS of both
        if 'FAIL' in (ga, gb) or not same_sb or (
                not first and (ga, gb) != ('PASS', 'PASS')):
            if not same_sb:
                gates['G2 full sample'] = 'FAIL'
            out("stopped: the corrected tables are not read")
            finish(gates, cube)

        # ----------------------------------------------- leg after, G3
        out('\nleg "after" (T3_ROT=1)')
        A = run_leg('on', tmp, cube)
    g3 = (int(B['n']) == int(A['n']) == NPAIRS
          and np.array_equal(B['rows'], A['rows'])
          and np.array_equal(B['strat'], A['strat'])
          and np.array_equal(B['sepbin'], A['sepbin']))
    gates['G3'] = 'PASS' if g3 else 'FAIL'
    moved = B['cell'] != A['cell'] if len(B['cell']) == len(A['cell']) \
        else np.zeros(0, bool)
    out(f"G3 pairs {int(B['n'])} and {int(A['n'])} (mark {NPAIRS}); same "
        f"catalogue rows: {np.array_equal(B['rows'], A['rows'])}; same "
        f"quality quartile for every pair: "
        f"{np.array_equal(B['strat'], A['strat'])}; same separation bin: "
        f"{np.array_equal(B['sepbin'], A['sepbin'])} -> {gates['G3']}")
    if not g3:
        out("stopped: the corrected tables are not read")
        finish(gates, cube)
    out(f"   pairs in another (velocity, angle) cell after the correction: "
        f"{int(moved.sum())} of {len(moved)}; by separation bin "
        + ', '.join(str(int(moved[B['sepbin'] == b].sum()))
                    for b in range(int(B['sepbin'].max()) + 1)))
    out(f"   rebuilt \"after\" against stored, largest |difference|: strata "
        f"tables {float(A['dmax']):.2f}, full-sample cubes "
        f"{float(A['dfull']):.2f} (the size of the correction in lnL)")

    # --------------------------------------------- before -> after
    sa = {}
    for law, seed in RUNS:
        k = f'{law}_{seed}'
        sa[(law, seed)] = strata_read(R, A['ALL_' + k], A['gS_' + k],
                                      A['LNPI_' + k], law, seed)
    fa = full_read(S12, shelf_loaders(R, {
        c: A[f'CUBE_{c[0]}_{c[1]}'] for c in RUNS}))

    out("\nBEFORE -> AFTER (T3_ROT unset -> T3_ROT=1), same stored cell "
        "log-probabilities, same pairs")
    out("\nstrata (tables b2id, stage11b combiner): drop lnZ(0.5) - lnZ(0) "
        "per quality quartile alone and for the")
    out("joint of the clean strata Q1-Q3")
    for c in RUNS:
        b, a = sb[c], sa[c]
        out(f"  [{c[0]} {c[1]}] " + ' | '.join(
            f"{q} {vb:+.2f} -> {va:+.2f}"
            for q, vb, va in zip(QN, b['q'], a['q']))
            + f" | joint {b['joint']:+.2f} -> {a['joint']:+.2f}")
    out("strata: marginal amplitude, clean strata (M-DROP) and all four "
        "(M-STD)")
    for c in RUNS:
        b, a = sb[c], sa[c]
        out(f"  [{c[0]} {c[1]}] M-DROP {b['mdrop']:.3f} -> {a['mdrop']:.3f}"
            f" | M-STD {b['mstd']:.3f} -> {a['mstd']:.3f}")
    out(f"\nfull sample (cube {cube}, leakage rule; reader "
        "calcs/stage7jz_read.py, companion prior LANDED-CONV, five-node")
    out("noise grid): amplitude a_marg, gain over Newton dN, posterior "
        "shares of the noise-factor nodes")
    out("(1.2, 1.5, 1.8, 2.1, 2.4) and of the companion-fraction nodes "
        "(0, 0.10, 0.20, 0.35, 0.50, 0.70)")
    for c in RUNS:
        (ab, nb), (aa, na) = fb['cell'][c], fa['cell'][c]
        out(f"  [{c[0]} {c[1]}] a_marg {ab:.3f} -> {aa:.3f} | dN {nb:+.2f} "
            f"-> {na:+.2f}")
        for nm in ('fpm', 'fcomp'):
            out(f"      P({nm}) {share(fb['line'][c], nm)} -> "
                f"{share(fa['line'][c], nm)}")
    for law in FAMS:
        (ab, nb), (aa, na) = fb['mean'][law], fa['mean'][law]
        out(f"  {law} seed mean: a_marg {ab:.3f} -> {aa:.3f} | dN {nb:+.2f} "
            f"-> {na:+.2f}")
    out("the reader's own lines, before:")
    for c in RUNS:
        out(f"  {fb['line'][c]}")
    for law in FAMS:
        out(f"  {fb['mline'][law]}")
    out("the reader's own lines, after:")
    for c in RUNS:
        out(f"  {fa['line'][c]}")
    for law in FAMS:
        out(f"  {fa['mline'][law]}")
    out("\nfull sample, companion fraction pinned at a node (pinned-fraction "
        "block of calcs/paper1_figures.py, six-node")
    out("noise grid): a_marg/dN")
    for c in RUNS:
        out(f"  [{c[0]} {c[1]}] " + ' | '.join(
            f"{fv:.2f}: {fb['pin'][c + (fv,)][0]:.2f}/"
            f"{fb['pin'][c + (fv,)][1]:+.1f} -> "
            f"{fa['pin'][c + (fv,)][0]:.2f}/{fa['pin'][c + (fv,)][1]:+.1f}"
            for fv in (0.10, 0.20, 0.35)))

    # ------------------------------------------------- statements
    if first:
        out("\nstatements of the addition (probability given there in "
            "brackets), on unrounded values")
    else:
        out("\nstatements of the additions (probability given there in "
            "brackets), on unrounded values: E2, E3 and E4 as")
        out("written at 11:59 (E2 and E3 with the starting values 0.64 at "
            "+10.0 and 0.68 at +8.7 as seed means, which")
        out(f"the cube {cube} reproduces with the switch unset: G2, full "
            f"sample), E5 from the addition of 12:14")
    if first and not c_ident:
        out("  E2 and E3 name +10.0, +8.7, 0.64 and 0.68 as the uncorrected "
            f"values. Those are the values of the {CUBE_PRINTED}")
        out("  cubes (G2, full sample: NOT CHECKABLE). They are read here "
            "on the identity cube, as the change between")
        out("  the two legs on the same cube; its uncorrected values are "
            "the \"before\" column above.")
    r1 = lambda v, n: float(f'{v:.{n}f}')                    # noqa: E731
    fall = {l: fb['mean'][l][1] - fa['mean'][l][1] for l in FAMS}
    fall_p = {l: r1(fb['mean'][l][1], 1) - r1(fa['mean'][l][1], 1)
              for l in FAMS}
    out("  E2 [0.65] full sample: the gain over Newton (seed mean) falls by "
        "at least 3 in both families: "
        + ', '.join(f"{l} {fb['mean'][l][1]:+.2f} -> {fa['mean'][l][1]:+.2f}"
                    f" (fall {fall[l]:+.2f})" for l in FAMS) + " -> "
        + verdict(all(fall[l] >= 3 for l in FAMS),
                  all(fall_p[l] >= 3 - 1e-9 for l in FAMS)))
    am = {l: fa['mean'][l][0] for l in FAMS}
    out("  E3 [0.5] full sample: the amplitude (seed mean) is below 0.55 in "
        "both families: "
        + ', '.join(f"{l} {fb['mean'][l][0]:.3f} -> {am[l]:.3f}"
                    for l in FAMS) + " -> "
        + verdict(all(am[l] < 0.55 for l in FAMS),
                  all(r1(am[l], 2) < 0.55 for l in FAMS))
        + "; [0.75] it stays above 0.20 in both -> "
        + verdict(all(am[l] > 0.20 for l in FAMS),
                  all(r1(am[l], 2) > 0.20 for l in FAMS)))
    big = [abs(sa[c]['joint']) > abs(sb[c]['joint']) for c in RUNS]
    big_p = [abs(r1(sa[c]['joint'], 2)) > abs(r1(sb[c]['joint'], 2))
             for c in RUNS]
    md = [sa[c]['mdrop'] for c in RUNS]
    out("  E4 [0.7] strata: the joint drop at amplitude 0.5 is larger in "
        "size than uncorrected in at least three of the four runs: "
        + ', '.join(f"{sb[c]['joint']:+.2f} -> {sa[c]['joint']:+.2f}"
                    for c in RUNS)
        + f" ({sum(big)} of 4 larger) -> "
        + verdict(sum(big) >= 3, sum(big_p) >= 3)
        + "; [0.85] the marginal amplitude of the clean strata stays at or "
        "below 0.05 in all four: "
        + ', '.join(f"{v:.3f}" for v in md) + " -> "
        + verdict(all(v <= 0.05 for v in md),
                  all(r1(v, 3) <= 0.05 for v in md)))
    if not first:
        # E5: the size of the change of the seed means between the legs
        da = {l: fa['mean'][l][0] - fb['mean'][l][0] for l in FAMS}
        dn = {l: fa['mean'][l][1] - fb['mean'][l][1] for l in FAMS}
        da_p = {l: round(abs(r1(fa['mean'][l][0], 2)
                             - r1(fb['mean'][l][0], 2)), 6) for l in FAMS}
        dn_p = {l: round(abs(r1(fa['mean'][l][1], 1)
                             - r1(fb['mean'][l][1], 1)), 6) for l in FAMS}
        out(f"  E5 [0.8] full sample on {cube}: the seed-mean amplitude "
            f"changes by less than 0.08 in both families: "
            + ', '.join(f"{l} {da[l]:+.3f}" for l in FAMS) + " -> "
            + verdict(all(abs(da[l]) < 0.08 for l in FAMS),
                      all(da_p[l] < 0.08 for l in FAMS))
            + "; [0.65] the seed-mean gain over Newton changes by less than "
            "3 in size in both: "
            + ', '.join(f"{l} {dn[l]:+.2f}" for l in FAMS) + " -> "
            + verdict(all(abs(dn[l]) < 3 for l in FAMS),
                      all(dn_p[l] < 3 for l in FAMS)))
    finish(gates, cube)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--leg', choices=('off', 'on'))
    ap.add_argument('--store')
    ap.add_argument('--cube', choices=tuple(OUTS), default='a2id')
    a = ap.parse_args()
    if a.leg:
        leg(a.leg, a.store, a.cube)
    else:
        main(a.cube)
