"""Stage 4QF, part D (calcs/stage4qf_spec.md, the dated addition "Part D"):
run calcs/stage9i_finealpha.py or calcs/stage9j_stdext.py with ONE nuisance
axis of the stratified tables extended by two nodes beyond its end, without
editing the fit script (the manner of calcs/dr4_t3_cs1414.py: the source is
read, a few exact lines are replaced, each asserted to occur the expected
number of times, and the result is executed).

Axes handled here (the noise factor FPM has its own switch, T3_FPMX, and is
not run through this wrapper):
  kw   wobble scale factor  KW_GRID   0.7, 1.0, 1.4   + 0.35, 0.5
  ws   second noise width   WS2_GRID  0.0, 0.045      + 0.07, 0.10
  ff   share of unbound     FFLY_GRID 0.05, 0.10      + 0.0, 0.02

The two new nodes are APPENDED after the old ones (the grid is then not in
increasing order for kw and ff). Reason: every cell of a table is computed
on its own (no random number is drawn inside the grid loops), and the
synthetic-sky truth of stage 9I names its nodes by index (TRUTH: ffly index
0 = 0.05, kw index 1 = 1.0); appended nodes leave every old index and so
every old cell and the synthetic draw unchanged, which the identity step of
calcs/stage4qf_edges.sh checks bit for bit. The readers sort for display.

Replacements (the same in both fit scripts):
  1. the one definition of the grid of the axis;
  2. the shapes of the stored tables in the two-epoch mode, which hard-code
     the lengths of FFLY, KW and WS (9I: STD and SYN; 9J: the shape check of
     the reloaded 9I table and STDX): the text
       "6, 2, len(FPM_G9), 3, 4, 2)"  (2 occurrences per script)
     becomes "6, len(FFLY_GRID), len(FPM_G9), len(KW_GRID), 4,
     len(WS2_GRID))"; at the old lengths this is the same shape;
  3. "NC_SHR = 2*3*2" (the number of shared cells, a flat prior over the
     shared nodes) becomes the product of the three lengths. It enters only
     as a constant subtracted from every lnZ (no stored table, no weight,
     no a_marg changes with it).
Everything else (the legacy-mode shapes, which the two-epoch mode
overwrites before use, and every other line) is untouched.

Usage (repo root, with the environment of the run set by the caller):
  py -X utf8 calcs/stage4qf_edges_run.py AXIS calcs/stage9i_finealpha.py
  py -X utf8 calcs/stage4qf_edges_run.py --check   (all axes x both scripts:
      build, print the replaced lines, compile; runs nothing; no GPU)
"""
import os
import sys

SCRIPTS = ('calcs/stage9i_finealpha.py', 'calcs/stage9j_stdext.py')

AXES = {
    'kw': ("KW_GRID = np.array([0.7, 1.0, 1.4])\n",
           "KW_GRID = np.array([0.7, 1.0, 1.4, 0.35, 0.5])\n"),
    'ws': ("WS2_GRID = np.array([0.0, 0.045])\n",
           "WS2_GRID = np.array([0.0, 0.045, 0.07, 0.10])\n"),
    'ff': ("FFLY_GRID = np.array([0.05, 0.10])\n",
           "FFLY_GRID = np.array([0.05, 0.10, 0.0, 0.02])\n"),
}
SHAPE = ("6, 2, len(FPM_G9), 3, 4, 2)",
         "6, len(FFLY_GRID), len(FPM_G9), len(KW_GRID), 4, len(WS2_GRID))",
         2)
NCSHR = ("NC_SHR = 2*3*2\n",
         "NC_SHR = len(FFLY_GRID)*len(KW_GRID)*len(WS2_GRID)\n", 1)


def line_of(src, pos):
    a = src.rfind('\n', 0, pos) + 1
    b = src.find('\n', pos)
    return src.count('\n', 0, pos) + 1, src[a:b]


def transform(axis, path, verbose=True):
    src = open(path, encoding='utf-8').read()
    old_g, new_g = AXES[axis]
    reps = [(old_g, new_g, 1), SHAPE, NCSHR]
    for old, new, n in reps:
        k = src.count(old)
        assert k == n, (f'{path}: {old.strip()!r} occurs {k} times, '
                        f'expected {n}; the script is not as it was read')
    for old, new, n in reps:
        pos = 0
        for _ in range(n):
            pos = src.find(old, pos)
            ln, before = line_of(src, pos)
            after = before.replace(old.rstrip('\n'), new.rstrip('\n'))
            if verbose:
                print(f"stage4qf_edges_run [{axis}] {path} L{ln}:\n"
                      f"    old: {before.strip()}\n    new: {after.strip()}",
                      flush=True)
            pos += len(old)
        src = src.replace(old, new)
    for old, new, n in reps:
        assert src.count(new) == n, (path, new)
    return src


def main():
    args = sys.argv[1:]
    if args == ['--check']:
        for axis in AXES:
            for path in SCRIPTS:
                s = transform(axis, path)
                compile(s, path, 'exec')
                print(f"stage4qf_edges_run [{axis}] {path}: compiles; "
                      f"nothing run", flush=True)
        return
    assert len(args) >= 2 and args[0] in AXES and args[1] in SCRIPTS, \
        'usage: stage4qf_edges_run.py kw|ws|ff SCRIPT  |  --check'
    axis, path = args[0], args[1]
    assert os.environ.get('T3MODE') == 'two', 'T3MODE=two is required'
    assert not os.environ.get('T3_FPMX'), \
        'one axis at a time: T3_FPMX must be unset under this wrapper'
    src = transform(axis, path)
    sys.argv = [path] + args[2:]
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    exec(compile(src, path, 'exec'), {'__name__': '__main__',
                                      '__file__': path})


if __name__ == '__main__':
    main()
