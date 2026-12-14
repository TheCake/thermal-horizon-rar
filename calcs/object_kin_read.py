"""object_kin_read.py: do the published kinematic remarks single out the disks that take a heavy disk?
(OBJECT-TABLE.md, addition of 2026-12-14, section K)

The grades (data/object_kin_grades.csv) were given by a reader who had the 41 first-half names of the band
66.2 < V <= 163 km/s in alphabetical order and was not told which of them ask. Sources: S = Swaters et al. 2009
(A&A 493, 871; arXiv:0901.4222), V = Verheijen and Sancisi 2001 (arXiv:astro-ph/0101404; DOI 10.1051/0004-6361:20010090).
A = the authors state doubt about the rotation curve or about a quantity it rests on; B = an asymmetry or a
disturbance is reported with no stated doubt about the curve; 0 = a note with neither; none = no note or remark.
A question mark = the reader was unsure and gave the lower grade. Column `source` = where the name occurs at all;
`remark_in` = the paper that carries the remark the grade rests on (six names occur in both papers but have only a
row of numbers in the 2009 one). This script sets the grades beside the asking (own disk factor 10**own0 above 2)
and reads the line on the share graded A or B.

first half of the object table only; reads the committed tables; nothing is fitted

usage, from the repository root:
    py -I -X utf8 calcs/object_kin_read.py data/object_kin_grades.csv data/object_own.csv data/object_kin_read.txt
"""
import csv
import sys

VLO, VHI = 66.2, 163.0                      # the band, km/s
OUT, NOT = 0.40, 0.15                       # the line's two numbers
UP = {'0': 'B', 'B': 'A', 'A': 'A', 'none': '0'}

with open(sys.argv[1], encoding='utf-8', newline='') as f:
    G = {x['name']: x for x in csv.DictReader(f)}
with open(sys.argv[2], encoding='utf-8', newline='') as f:
    O = {x['name']: x for x in csv.DictReader(f)}
band = sorted(n for n, x in O.items() if x['half'] == 'first' and VLO < float(x['V']) <= VHI)
assert len(band) == 41 and sorted(G) == band
asks = {n: 10**float(O[n]['own0']) > 2 for n in band}
gd = {n: O[n]['gas_dominated'] == '1' for n in band}
ask = [n for n in band if asks[n]]
oth = [n for n in band if not asks[n]]
assert (len(ask), len(oth)) == (12, 29)


def grade(n, mode):
    g = G[n]['grade']
    if mode == 'raised' and g.endswith('?'):
        return UP[g.rstrip('?')]
    return g.rstrip('?')


def share(names, mode='as given', src=None):
    use = [n for n in names if grade(n, mode) in ('A', 'B', '0') and (src is None or G[n]['remark_in'] == src)]
    return len(use), sum(1 for n in use if grade(n, mode) in ('A', 'B')), sum(1 for n in use if grade(n, mode) == 'A')


def reading(na, aba, no, abo):
    if na < 4 or no < 8:
        return 'too few to say'
    d = aba/na - abo/no
    return (f'shares {aba/na:.2f} and {abo/no:.2f}, difference {d:+.2f}: '
            + ('the remarks single the askers out' if d >= OUT else 'THE REMARKS DO NOT SINGLE THE ASKERS OUT' if d <= NOT else 'UNDECIDED'))


L = ['object_kin_read.py: do the published kinematic remarks single out the disks that take a heavy disk? (OBJECT-TABLE.md, addition of 2026-12-14, section K)',
     'first half only; the band 66.2 < V <= 163 km/s: 12 ask (9 gas-dominated, 3 star-dominated), 29 do not. Grades by a reader not told which ask.',
     '', 'the 41 names with a note or remark in either source:', '    name       gas-dominated asks remark in  grade']
for n in band:
    if grade(n, 'as given') in ('A', 'B', '0'):
        L.append(f'    {n:10s} {int(gd[n])}             {int(asks[n])}    {G[n]["remark_in"]:9s}  {G[n]["grade"]}')
na, aba, aa = share(ask)
no, abo, ao = share(oth)
L += ['', f'askers with a note {na} of {len(ask)}, graded A or B {aba} (A {aa}); others with a note {no} of {len(oth)}, graded A or B {abo} (A {ao})',
      f'THE LINE (fewer than 4 askers or 8 others with a note: too few; difference of the shares >= {OUT:.2f}: single out; <= {NOT:.2f}: do not; between: undecided):',
      '    ' + reading(na, aba, no, abo), f'    grade A alone: {aa} of {na} and {ao} of {no}', '', 'beside, not the line:',
      f'    the room the line had: with the others at {abo} of {no}, all {na} askers graded A or B would give a difference of {1 - abo/no:+.3f}']
for tag, src in (('remarks of Swaters et al. 2009 alone', 'S'), ('marks and remarks of Verheijen and Sancisi 2001 alone', 'V')):
    a, b = share(ask, src=src), share(oth, src=src)
    L.append(f'    {tag}: askers {a[1]} of {a[0]} graded A or B, others {b[1]} of {b[0]}; ' + reading(a[0], a[1], b[0], b[1]))
a, b = share(ask, 'raised'), share(oth, 'raised')
L.append(f'    every grade with a question mark raised by one step (a "none?" counted as a note graded 0): askers {a[1]} of {a[0]}, others {b[1]} of {b[0]}; '
         + reading(a[0], a[1], b[0], b[1]))
nine = [n for n in ask if gd[n]]
a = share(nine)
L.append(f'    the nine gas-dominated askers alone: {a[0]} with a note, {a[1]} graded A or B, {a[2]} graded A; without a note: '
         + ', '.join(n for n in nine if grade(n, 'as given') == 'none'))
L.append('    grades with a question mark: ' + ', '.join(f'{n} {G[n]["grade"]}' for n in band if G[n]['grade'].endswith('?')))
with open(sys.argv[3], 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(L) + '\n')
print('\n'.join(L))
