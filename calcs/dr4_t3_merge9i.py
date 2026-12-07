"""DR4 Test 3, block B1, restart after the power loss of 2026-12-07 (gates
only): the 9I printed text of a tag, data/stage9i_finealpha_t3<tag>.txt,
was written by the seed-101 restart alone; calcs/stage9j_stdext.py reads the
printed a_marg of all four cells from it (its internal gate G9J-2). This
prepends the seed-31 lines printed by the interrupted run (its console log)
so that the file lists all four cells. The tables themselves are not
touched (each cell is an independent npz).

Usage: py -X utf8 calcs/dr4_t3_merge9i.py <tag> <console log of the
interrupted run>
"""
import io, re, sys

tag, log = sys.argv[1], sys.argv[2]
fn = f'data/stage9i_finealpha_t3{tag}.txt'
new = io.open(fn, encoding='utf-8').read()
assert '[simple 31]' not in new and '[simple 101]' in new, 'already merged?'
old = [ln for ln in io.open(log, encoding='utf-8', errors='replace')
       .read().splitlines() if re.match(r"\[(simple|BE) 31\] ", ln)]
assert sum(1 for ln in old if re.match(
    r"\[(simple|BE) 31\] M-(DROP|STD) {0,2}fine: .*a_marg = ", ln)) == 4, old
hdr = (f"(merged by calcs/dr4_t3_merge9i.py: the seed-31 lines below come "
       f"from the console log of the run interrupted by the power loss of "
       f"2026-12-07; the rest is the seed-101 restart)")
io.open(fn, 'w', encoding='utf-8').write(
    hdr + "\n" + "\n".join(old) + "\n\n" + new)
print(f"merged {len(old)} seed-31 lines into {fn}")
