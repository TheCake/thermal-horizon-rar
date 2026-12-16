"""Stage 4QG (calcs/stage4qg_spec.md): run calcs/stage9i_finealpha.py or
calcs/stage9j_stdext.py with the JOINT noise grid of the plan and, by a
switch, with the depth term in the forward model. The fit scripts are not
edited (the manner of calcs/stage4qf_edges_run.py: the source is read, a few
exact pieces of text are replaced, each asserted to occur the expected number
of times, and the result is executed).

The joint grid (plan, "The runs"):
  FPM  noise factor         1.2 ... 3.0 (six nodes)  + 4.2, 6.0
       through the scripts' own switch T3_FPMX (set here; if the caller sets
       it, it must be exactly "4.2,6.0")
  WS   second noise width   0.0, 0.045               + 0.10, 0.20
       by replacement of the one definition of WS2_GRID, the new nodes
       APPENDED after the old ones
Everything else as in tag c20 (the caller sets the environment of the run:
T3MODE=two T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1
T3_ETAWR=1.05,0.30, one tag per cell).

Replacements for the grid (the same in both fit scripts; the last two are
those of calcs/stage4qf_edges_run.py and are imported from it):
  1. the one definition of WS2_GRID;
  2. the shapes of the stored tables in the two-epoch mode, which hard-code
     the lengths of FFLY, KW and WS: "6, 2, len(FPM_G9), 3, 4, 2)" (twice
     per script) becomes length-generic; at the old lengths the same shape;
  3. "NC_SHR = 2*3*2" becomes the product of the three lengths (a constant
     subtracted from every lnZ; no stored table depends on it).

Switches (environment):
  S4QG_DEPTH        unset or 0 = the depth term is off and NOT ONE line of
                    the model is touched (only the grid replacements above);
                    1 = on: the replacements of calcs/stage4qg_depth.py
                    (function depth_reps) are applied as well. That module
                    is imported only in this case.
  S4QG_DEPTH_SCALE  optional, default 1: a factor on the depth term (0 = the
                    term multiplied by zero, check G2). Only with
                    S4QG_DEPTH=1; read by calcs/stage4qg_depth.py.
  S4QG_REDUCED      unset = the joint grid. A name = a reduced grid for the
                    checks G2 to G5 only, defined in calcs/stage4qg_depth.py
                    (function reduced_grid); the tag must then start with
                    c20jg, and a tag starting with c20jg is refused without
                    this switch.

No stored output is overwritten: the wrapper refuses to run if any output of
the given stage and tag exists.

Usage (repository root, the environment of the run set by the caller):
  py -X utf8 calcs/stage4qg_run.py calcs/stage9i_finealpha.py
  py -X utf8 calcs/stage4qg_run.py calcs/stage9j_stdext.py
  py -X utf8 calcs/stage4qg_run.py --check
      builds the transformed sources of both scripts for the joint grid with
      the depth term off and, if calcs/stage4qg_depth.py exists, with the
      depth term on and for every reduced grid; prints every replaced piece
      of text, old and new; compiles; runs nothing; no GPU.
"""
import glob
import os
import sys

from stage4qf_edges_run import SCRIPTS, SHAPE, NCSHR

FPMX_JOINT = '4.2,6.0'
WS_OLD = "WS2_GRID = np.array([0.0, 0.045])\n"
WS_JOINT = "WS2_GRID = np.array([0.0, 0.045, 0.10, 0.20])\n"
DEPTH_MODULE = 'calcs/stage4qg_depth.py'


def grid_reps(ws_new):
    """the replacements of a grid whose WS line is ws_new"""
    return [(WS_OLD, ws_new, 1, 'grid: second noise width'),
            SHAPE + ('grid: stored shapes made generic in the lengths',),
            NCSHR + ('grid: number of shared cells',)]


def apply_reps(src, reps, path, label, verbose=True):
    """replace old by new, each asserted to occur exactly n times in the
    source AS READ (before any replacement) and new exactly n times after
    its replacement; print every occurrence, old and new, in full"""
    where = []          # line numbers in the source AS READ, per replacement
    for old, new, n, note in reps:
        k = src.count(old)
        assert k == n, (f'{path}: {old.strip()[:70]!r} occurs {k} times, '
                        f'expected {n}; the script is not as it was read')
        lns, pos = [], 0
        for _ in range(n):
            pos = src.find(old, pos)
            lns.append(src.count('\n', 0, pos) + 1)
            pos += len(old)
        where.append(lns)
    for (old, new, n, note), lns in zip(reps, where):
        k = src.count(old)
        assert k == n, (f'{path}: {old.strip()[:70]!r} occurs {k} times '
                        f'after earlier replacements, expected {n}')
        if verbose:
            for ln in lns:
                print(f"stage4qg_run [{label}] {path} L{ln} of the script as "
                      f"it stands  ({note})", flush=True)
                for tx, nm in ((old, 'old'), (new, 'new')):
                    for li in tx.rstrip('\n').split('\n'):
                        print(f"    {nm}: {li}", flush=True)
        src = src.replace(old, new)
        assert src.count(new) == n, (path, new[:70])
    return src


def build(path, depth, reduced, verbose=True):
    """-> (transformed source, the T3_FPMX string of the grid)"""
    assert path in SCRIPTS, path
    src = open(path, encoding='utf-8').read()
    label = 'joint grid'
    ws_new, fpmx, extra = WS_JOINT, FPMX_JOINT, []
    dm = None
    if depth or reduced:
        import stage4qg_depth as dm
    if reduced:
        ws_new, fpmx, extra = dm.reduced_grid(reduced, path)
        label = f'reduced grid {reduced}'
    reps = grid_reps(ws_new) + list(extra)
    if depth:
        reps = reps + list(dm.depth_reps(path))
        label += ', depth term on'
    src = apply_reps(src, reps, path, label, verbose)
    return src, fpmx


def outputs_of(path, tag):
    st = '9i' if path == SCRIPTS[0] else '9j'
    txt = (f'data/stage9i_finealpha_t3{tag}.txt' if st == '9i'
           else f'data/stage9j_stdext_t3{tag}.txt')
    return ([txt] + glob.glob(f'data/stage{st}_tables_t3{tag}_*')
            + glob.glob(f'data/stage{st}_lpp_t3{tag}_*'))


def check():
    have = os.path.exists(DEPTH_MODULE)
    combos = [(False, '')]
    if have:
        import stage4qg_depth as dm
        combos.append((True, ''))
        for name in dm.REDUCED_NAMES:
            combos.append((False, name))
            combos.append((True, name))
    for depth, reduced in combos:
        for path in SCRIPTS:
            s, fpmx = build(path, depth, reduced)
            compile(s, path, 'exec')
            print(f"stage4qg_run [{'depth on' if depth else 'depth off'}, "
                  f"{'reduced grid ' + reduced if reduced else 'joint grid'}"
                  f", T3_FPMX={fpmx!r}] {path}: compiles; nothing run",
                  flush=True)
    if not have:
        print(f"stage4qg_run: {DEPTH_MODULE} is not present; only the joint "
              f"grid with the depth term off was checked", flush=True)


def main():
    args = sys.argv[1:]
    if args == ['--check']:
        check()
        return
    assert len(args) >= 1 and args[0] in SCRIPTS, \
        'usage: stage4qg_run.py SCRIPT  |  --check'
    path = args[0]
    assert os.environ.get('T3MODE') == 'two', 'T3MODE=two is required'
    dsw = os.environ.get('S4QG_DEPTH', '')
    assert dsw in ('', '0', '1'), f'S4QG_DEPTH={dsw!r}: unset, 0 or 1'
    depth = (dsw == '1')
    if not depth:
        assert 'S4QG_DEPTH_SCALE' not in os.environ, \
            'S4QG_DEPTH_SCALE is set but S4QG_DEPTH is not 1'
    reduced = os.environ.get('S4QG_REDUCED', '')
    tag = os.environ.get('T3_TAG', '')
    assert tag, 'T3_TAG is required'
    assert bool(reduced) == tag.startswith('c20jg'), \
        'a reduced grid needs a tag starting with c20jg, and only it'
    exist = [f for f in outputs_of(path, tag) if os.path.exists(f)]
    if exist:
        raise SystemExit(f'stage4qg_run: outputs of tag {tag} exist '
                         f'({exist[0]} ...); nothing is overwritten. '
                         f'Stopped before any work.')
    src, fpmx = build(path, depth, reduced)
    if os.environ.get('T3_FPMX', '') not in ('', fpmx):
        raise SystemExit(f"stage4qg_run: T3_FPMX={os.environ['T3_FPMX']!r} "
                         f"but this grid needs {fpmx!r}")
    if fpmx:
        os.environ['T3_FPMX'] = fpmx
    else:
        os.environ.pop('T3_FPMX', None)
    print(f"stage4qg_run: {path}, tag {tag}, "
          f"{'reduced grid ' + reduced if reduced else 'joint grid'} "
          f"(T3_FPMX={fpmx!r}), depth term "
          + (f"ON (factor {os.environ.get('S4QG_DEPTH_SCALE', '1')})"
             if depth else "OFF"), flush=True)
    sys.argv = [path] + args[1:]
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    exec(compile(src, path, 'exec'), {'__name__': '__main__',
                                      '__file__': path})


if __name__ == '__main__':
    main()
