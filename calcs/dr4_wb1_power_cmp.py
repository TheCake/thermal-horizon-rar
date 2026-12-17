"""Independent line comparison of two outputs of calcs/dr4_wb1_power.py.

  py -X utf8 calcs/dr4_wb1_power_cmp.py
      compares data/dr4_wb1_power.txt (the first read of the forecast) with
      data/dr4_wb1_power_tier10.txt (the same read repeated with the same seed
      and number of skies, with the description of the tier 10 added) and
      writes data/dr4_wb1_power_tier10_cmp.txt.

Why it exists: the repeated read carries a failed check of its own (ID-first-all),
because its comparison was made before the closing line of the output had been
printed. This script makes the comparison on the two finished files, with its own
list of the lines that are allowed to differ. Mock skies only; moves no credence.
"""
import io
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
A = os.path.join(ROOT, 'data', 'dr4_wb1_power.txt')
B = os.path.join(ROOT, 'data', 'dr4_wb1_power_tier10.txt')
OUT = os.path.join(ROOT, 'data', 'dr4_wb1_power_tier10_cmp.txt')

# lines allowed to differ: the header (line 1), the list line, the pilot and the
# number of skies (the repeat takes it from the first read, without a pilot), timing,
# the gate lines on finished runs (the repeat does not open the queue log), the
# repeat's own identity checks, the count of checks, and the added description
SKIP_START = ('LIST:', 'PILOT ', 'NSKY ', 'TIME:', 'run time', 'checks:', 'done-',
              'first-', 'ID-first')
SKIP_HAS = (' s elapsed)', 'description, under no line of the signed rules')


def kept(path):
    lines = io.open(path, encoding='utf-8').read().split('\n')
    if lines and lines[-1] == '':
        lines = lines[:-1]
    return lines, [l for l in lines[1:]
                   if not l.startswith(SKIP_START) and not any(s in l for s in SKIP_HAS)]


la, ka = kept(A)
lb, kb = kept(B)
n = max(len(ka), len(kb))
bad = [k for k in range(n) if k >= len(ka) or k >= len(kb) or ka[k] != kb[k]]
res = []
res.append('Comparison of data/dr4_wb1_power.txt with data/dr4_wb1_power_tier10.txt '
           '(calcs/dr4_wb1_power_cmp.py)')
res.append(f'lines: {len(la)} and {len(lb)}; compared after leaving out the lines allowed '
           f'to differ: {len(ka)} and {len(kb)}')
res.append(f'differing: {len(bad)}' + ('' if not bad else f'; first at {bad[:5]}'))
for k in bad[:3]:
    res.append(f'  first read: {ka[k] if k < len(ka) else None!r}')
    res.append(f'  repeat    : {kb[k] if k < len(kb) else None!r}')
fails = [l for l in lb if ' FAIL' in l.split(':')[0]]
res.append(f'check lines of the repeat that read FAIL: {len(fails)}')
for l in fails:
    res.append('  ' + l[:400])
tier = [l for l in lb if 'the range over tables and directions' in l]
for l in tier:
    res.append('tier 10, as printed by the repeat: ' + l.strip())
res.append('RESULT: ' + ('IDENTICAL' if not bad and len(ka) > 0 else 'DIFFERENT'))
io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(res) + '\n')
print('\n'.join(res))
