"""Stage 4QG, part K (calcs/stage4qg_spec.md, the dated addition of
2026-12-16 07:46 UTC, run R8): run calcs/stage9i_finealpha.py or
calcs/stage9j_stdext.py on the JOINT noise grid of calcs/stage4qg_run.py
(its replacements, imported from it, unchanged) AND with the wobble-factor
grid KW on the nodes 0.25, 0.35, 0.5, 0.7 IN PLACE OF 0.7, 1.0, 1.4. The
depth term is off. The fit scripts are not edited (the manner of
calcs/stage4qf_edges_run.py: the source is read, exact pieces of text are
replaced, each asserted to occur the expected number of times in the source
as read, and the result is executed). Nothing on disk is changed.

Replacements in addition to those of the joint grid:
  K1. the one definition of KW_GRID becomes the new grid, and a second name
      KW_TRUTH_GRID = np.array([0.7, 1.0, 1.4]) (the old grid) is defined
      on the next line;
  K2. in the synthetic-sky functions (9I: eval_pp_cell and eval_pp_cell_two,
      2 occurrences; 9J: eval_pp_cell_two, 1 occurrence, never called there)
      "kwv = KW_GRID[ki]" becomes "kwv = KW_TRUTH_GRID[ki]".
Why K2: the pre-registered synthetic truth of 9I names its wobble node by
INDEX (TRUTH = (fi, yi, fpm, ki, sq) with ki = 1, "kw = 1.0 (ki 1)"). Under
the new grid index 1 would be 0.35, which would silently change the truth
of the power test G9I-P and the synthetic draw synD2. With K2 the truth
stays kw = 1.0, the draw synD2 is bit for bit that of run R0, and SYN at
the node 0.7 equals SYN of R0 at its node 0.7 (check K0). The truth is then
OFF the fitted grid (1.0 is not a node any more); G9I-P is printed as
information and is not one of the gates whose failure stops the queue
(G9I-0..3).
Unchanged and length-generic: the loops over KW_GRID (enumerate), the
shapes of out (len(KW_GRID)), the stored shapes in the two-epoch mode (made
generic by the joint-grid replacement SHAPE), NC_SHR (made the product of
the three lengths by NCSHR: 2*4*4 = 32 here against 2*3*4 = 24 in R0, a
constant subtracted from every lnZ). The legacy-mode shapes that hard-code
3 (9I L866-867, 9J L783-784) are overwritten in the two-epoch mode before
use, as in calcs/stage4qf_edges_run.py. The stored tables carry NO axis of
KW (the .npz holds FPM and SQ only): a reader of tag c20j0sk must take KW
= 0.25, 0.35, 0.5, 0.7 by position (axis 5 of STD, SYN, STDX and the
log-probability arrays) from KW_NEW below.

Usage (repository root, the environment of the run set by the caller, as
calcs/stage4qg_more.sh sets it):
  py -X utf8 calcs/stage4qg_runk.py calcs/stage9i_finealpha.py
  py -X utf8 calcs/stage4qg_runk.py calcs/stage9j_stdext.py
  py -X utf8 calcs/stage4qg_runk.py --check      (or S4QG_CHECK_ONLY=1)
      builds the transformed sources of both scripts, prints every replaced
      piece of text (old and new) and the resulting grids, compiles; runs
      nothing; no GPU.
"""
import os
import re
import sys

import numpy as np

from stage4qg_run import (SCRIPTS, FPMX_JOINT, WS_JOINT, grid_reps,
                          apply_reps, outputs_of)

KW_OLD = [0.7, 1.0, 1.4]
KW_NEW = [0.25, 0.35, 0.5, 0.7]
KW_LINE_OLD = "KW_GRID = np.array([0.7, 1.0, 1.4])\n"
KW_LINE_NEW = ("KW_GRID = np.array([0.25, 0.35, 0.5, 0.7])\n"
               "KW_TRUTH_GRID = np.array([0.7, 1.0, 1.4])\n")
TRUTH_OLD = "fcm = FCOMP_GRID[fi]; kwv = KW_GRID[ki]; ff = FFLY_GRID[yi]\n"
TRUTH_NEW = ("fcm = FCOMP_GRID[fi]; kwv = KW_TRUTH_GRID[ki]; "
             "ff = FFLY_GRID[yi]\n")
TRUTH_N = {SCRIPTS[0]: 2, SCRIPTS[1]: 1}
TAG_PREFIX = 'c20j0sk'


def kw_reps(path):
    return [(KW_LINE_OLD, KW_LINE_NEW, 1,
             'part K: wobble-factor grid replaced; old grid kept as '
             'KW_TRUTH_GRID'),
            (TRUTH_OLD, TRUTH_NEW, TRUTH_N[path],
             'part K: synthetic truth keeps kw = 1.0 (TRUTH names ki 1 of '
             'the OLD grid)')]


def build(path, verbose=True):
    """-> (transformed source, the T3_FPMX string of the grid)"""
    assert path in SCRIPTS, path
    src = open(path, encoding='utf-8').read()
    reps = grid_reps(WS_JOINT) + kw_reps(path)
    src = apply_reps(src, reps, path, 'joint grid, KW part K', verbose)
    # nothing else may name the old KW values or a fixed KW index
    assert src.count('KW_GRID = np.array(') == 1, path
    assert src.count('KW_TRUTH_GRID') == 1 + TRUTH_N[path], path
    return src, FPMX_JOINT


def grids_of(src):
    """the grid definitions of a transformed source, evaluated alone"""
    g = {}
    for name in ('FFLY_GRID', 'FPM_GRID', 'KW_GRID', 'KW_TRUTH_GRID',
                 'SQ_GRID', 'WS2_GRID'):
        m = re.findall(rf'^{name} = (np\.array\(\[[^\]]*\]\))$', src, re.M)
        assert len(m) == 1, (name, m)
        g[name] = eval(m[0], {'np': np})
    m = re.findall(r'^NC_SHR = (.*)$', src, re.M)
    assert len(m) == 1, m
    g['NC_SHR'] = eval(m[0], {'len': len}, g)
    g['FPM_G9'] = np.concatenate([g['FPM_GRID'],
                                  [float(x) for x in FPMX_JOINT.split(',')]])
    return g


def check():
    for path in SCRIPTS:
        s, fpmx = build(path)
        compile(s, path, 'exec')
        g = grids_of(s)
        assert g['KW_GRID'].tolist() == KW_NEW, g['KW_GRID']
        assert g['KW_TRUTH_GRID'].tolist() == KW_OLD, g['KW_TRUTH_GRID']
        nfc, na = 6, (7 if path == SCRIPTS[0] else 6)
        shp = (na, 4, nfc, len(g['FFLY_GRID']), len(g['FPM_G9']),
               len(g['KW_GRID']), len(g['SQ_GRID']), len(g['WS2_GRID']))
        print(f"stage4qg_runk [joint grid, KW part K, depth off, "
              f"T3_FPMX={fpmx!r}] {path}: compiles; nothing run", flush=True)
        for k in ('FFLY_GRID', 'FPM_G9', 'KW_GRID', 'KW_TRUTH_GRID',
                  'SQ_GRID', 'WS2_GRID'):
            print(f"    {k} = {g[k].tolist()}", flush=True)
        print(f"    NC_SHR = {g['NC_SHR']}; table "
              f"{'STD and SYN (SYN 3 strata)' if na == 7 else 'STDX'} "
              f"shape {shp}; KW is axis 5, node 0.7 at index "
              f"{KW_NEW.index(0.7)} (R0: index {KW_OLD.index(0.7)})",
              flush=True)


def main():
    args = sys.argv[1:]
    if args == ['--check'] or os.environ.get('S4QG_CHECK_ONLY', '') == '1':
        check()
        return
    assert len(args) >= 1 and args[0] in SCRIPTS, \
        'usage: stage4qg_runk.py SCRIPT  |  --check'
    path = args[0]
    assert os.environ.get('T3MODE') == 'two', 'T3MODE=two is required'
    assert os.environ.get('S4QG_DEPTH', '') in ('', '0'), \
        'S4QG_DEPTH=1: part K runs with the depth term off'
    for k in ('S4QG_DEPTH_SCALE', 'S4QG_REDUCED'):
        assert k not in os.environ, \
            f'{k} is set; part K runs with the depth term off on the joint grid'
    tag = os.environ.get('T3_TAG', '')
    assert tag.startswith(TAG_PREFIX), \
        f'T3_TAG must start with {TAG_PREFIX} under this wrapper ({tag!r})'
    exist = [f for f in outputs_of(path, tag) if os.path.exists(f)]
    if exist:
        raise SystemExit(f'stage4qg_runk: outputs of tag {tag} exist '
                         f'({exist[0]} ...); nothing is overwritten. '
                         f'Stopped before any work.')
    src, fpmx = build(path)
    if os.environ.get('T3_FPMX', '') not in ('', fpmx):
        raise SystemExit(f"stage4qg_runk: T3_FPMX={os.environ['T3_FPMX']!r} "
                         f"but this grid needs {fpmx!r}")
    os.environ['T3_FPMX'] = fpmx
    print(f"stage4qg_runk: {path}, tag {tag}, joint grid (T3_FPMX="
          f"{fpmx!r}), KW = {KW_NEW} in place of {KW_OLD} (synthetic truth "
          f"kw = 1.0 kept), depth term OFF", flush=True)
    sys.argv = [path] + args[1:]
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    exec(compile(src, path, 'exec'), {'__name__': '__main__',
                                      '__file__': path})


if __name__ == '__main__':
    main()
