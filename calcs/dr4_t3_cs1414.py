"""DR4 Test 3, block B1, gates B1/B2/B6 only: run calcs/stage9i_finealpha.py
or calcs/stage9j_stdext.py in the configuration that produced the
COMMITTED tables data/stage9i_tables_*.npz and data/stage9j_tables_*.npz.

Those tables were written 2026-10-10 12:14-14:15 (commit 1c74ab3) by the
scripts as they stood then: corrections #22/#23 in (V0_CEIL = 2.106,
ADAPT default 1, SEL_LEGACY unset), but the per-axis ceiling width still
CS_CEIL = 1.4142. Commit 662e4af (2026-10-11, amendment A8) changed the
default to CS_CEIL = 2.0 without rebuilding these tables (git log of the
npz files; mtimes). No environment of the current scripts restores 1.4142,
so this runner executes the script source with exactly that one literal
changed back (asserted to occur once) and nothing else. Never a DR4 run.

Usage (repo root): py -X utf8 calcs/dr4_t3_cs1414.py calcs/stage9i_finealpha.py
"""
import os, sys

path = sys.argv[1]
src = open(path, encoding='utf-8').read()
old = "CS_CEIL = 2.8284 if _os_sel.environ.get('SEL_LEGACY') == '1' else 2.0\n"
assert src.count(old) == 1, 'the CS_CEIL line is not where it was'
src = src.replace(old, old.replace('else 2.0', 'else 1.4142'))
print("dr4_t3_cs1414: CS_CEIL default 2.0 -> 1.4142 (configuration of "
      "1c74ab3, the committed 9I/9J tables)", flush=True)
# optional `--seeds 101`: restart after an interruption (power loss of
# 2026-12-07) with the remaining seed only. Cells are independent
# (build_pop(seed) has its own generator; the synthetic-sky generator
# default_rng(9) is re-created per cell), so a seed-split run writes the
# same tables; only the printed text file then lists that seed alone.
rest = sys.argv[2:]
if rest[:1] == ['--seeds']:
    seeds = tuple(int(x) for x in rest[1].split(','))
    olds = "SEEDS = (31, 101)\n"
    assert src.count(olds) == 1, 'the SEEDS line is not where it was'
    src = src.replace(olds, f"SEEDS = {seeds!r}\n")
    print(f"dr4_t3_cs1414: SEEDS -> {seeds} (restart)", flush=True)
    rest = rest[2:]
sys.argv = [path] + rest
sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
exec(compile(src, path, 'exec'), {'__name__': '__main__', '__file__': path})
