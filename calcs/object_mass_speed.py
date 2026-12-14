"""object_mass_speed.py: would the heavy disks agree with the mass that the outer speed asks for?
(OBJECT-TABLE.md, addition of 2026-12-14, section T)

In a law of the family g = g_N nu(g_N/a0) the outer speed fixes the total mass (far out, V^4 = G M a0). For each
first-half disk of the band 66.2 < V <= 163 km/s: m = log10((0.5 L[3.6] + 1.33 MHI) / V^4); the reference is the
median of m over the band disks that do not ask (own disk factor 10**own0 not above 2); d_cat = m - reference;
d_heavy = the same with the galaxy's own disk factor in place of 1. The line is read on the medians over the nine
gas-dominated disks that ask. V is the table's speed column: the catalogue's flat speed where it gives one, the
largest observed speed otherwise.

The last block of the output was added after the first run, on the objections of a checker who read the first
output (the reference disks are faster than the nine; the margins over the line's marks are small). It is not the
line and changes nothing above it.

first half of the object table only; reads the committed tables; nothing is fitted

usage, from the repository root:
    py -I -X utf8 calcs/object_mass_speed.py data/object_table.csv data/object_own.csv data/object_mass_speed.txt
"""
import csv
import math
import random
import statistics
import sys

ML, HE = 0.5, 1.33                          # the catalogue's mass-to-light ratio at 3.6 micron; helium on the atomic gas
VLO, VHI = 66.2, 163.0                      # the band, km/s
G, A0 = 4.30091e-6, 1.2e-10*3.0857e19/1e6   # kpc (km/s)^2 / solar mass; a0 in (km/s)^2 / kpc
LIGHT, NEAR, HEAVY = -0.10, 0.10, 0.15      # the line's three numbers, dex
SEED, NDRAW, VCUT = 1216, 20000, 100.0      # the added block only: resampling, and the speed below which the nine mostly lie

with open(sys.argv[1], encoding='utf-8', newline='') as f:
    T = {x['name']: x for x in csv.DictReader(f) if x['kind'] == 'disk'}
with open(sys.argv[2], encoding='utf-8', newline='') as f:
    O = {x['name']: x for x in csv.DictReader(f)}
band = sorted(n for n, x in O.items() if x['half'] == 'first' and VLO < float(x['V']) <= VHI)
assert all(T[n]['half'] == 'first' for n in band) and len(band) == 41


def m(n, factor):
    t = T[n]
    return math.log10((factor*ML*float(t['L36']) + HE*float(t['MHI']))*1e9/float(t['V'])**4)


def pct(v, p):
    v = sorted(v)
    x = p*(len(v) - 1)
    i = int(x)
    return v[i] + (x - i)*(v[min(i + 1, len(v) - 1)] - v[i])


def spread(v):
    return 0.5*(pct(v, 0.84) - pct(v, 0.16))


def line(mc, mh):
    if mc <= LIGHT and abs(mh) < abs(mc):
        return 'consistent'
    if abs(mc) <= NEAR and mh >= HEAVY:
        return 'shape'
    return 'undecided'


WORDS = {'consistent': 'the nine are light for their speed and heavy disks mend it: hidden mass is a consistent reading',
         'shape': 'the nine hold the mass their speed asks for at the catalogue\'s weights and heavy disks would make them too heavy: '
                  'A SHAPE AND NOT MASS',
         'undecided': 'UNDECIDED'}
L = ['object_mass_speed.py: would the heavy disks agree with the mass that the outer speed asks for? (OBJECT-TABLE.md, addition of 2026-12-14, section T)',
     'first half only. m = log10((0.5 L[3.6] + 1.33 MHI) / V^4), solar masses and km/s; d = m minus the median of m over the band disks that do not ask.']
for tag, text in (('own0', 'c1 = 0, the line\'s'), ('own1', 'c1 = 1/2, beside')):
    asks = {n: 10**float(O[n][tag]) > 2 for n in band}
    nine = [n for n in band if asks[n] and O[n]['gas_dominated'] == '1']
    three = [n for n in band if asks[n] and O[n]['gas_dominated'] != '1']
    rest = [n for n in band if not asks[n]]
    if tag == 'own0':
        assert (len(nine), len(three), len(rest)) == (9, 3, 29)
    ref = statistics.median(m(n, 1.0) for n in rest)
    dc = {n: m(n, 1.0) - ref for n in band}
    dh = {n: m(n, 10**float(O[n][tag])) - ref for n in band}
    L.append('')
    L.append(f'{tag} ({text}): {len(nine)} gas-dominated that ask, {len(three)} star-dominated that ask, {len(rest)} that do not ask')
    L.append(f'    reference: median m of those that do not ask {ref:.3f}; for comparison log10(1 / (G a0)) = {-math.log10(G*A0):.3f}; '
             f'spread of m among them (half the 16th-to-84th range) {spread([m(n, 1.0) for n in rest]):.3f} dex')
    if tag == 'own0':
        L.append('    name        V    own factor   d_cat  d_heavy   distance factor that would undo d_heavy')
        for n in nine:
            end = '*' if O[n]['end0'] == '1' else ' '
            L.append(f'    {n:10s} {float(O[n]["V"]):6.1f}  {10**float(O[n][tag]):6.2f}{end}    {dc[n]:+.3f}  {dh[n]:+.3f}   {10**(-dh[n]/2):.2f}')
        L.append('    (* = the own factor is at the upper end of its grid: that factor and d_heavy are lower bounds, the distance factor an upper bound)')
    mc, mh = statistics.median(dc[n] for n in nine), statistics.median(dh[n] for n in nine)
    closer = sum(1 for n in nine if abs(dh[n]) < abs(dc[n]))
    L.append(f'    the gas-dominated that ask: median d_cat {mc:+.3f}, median d_heavy {mh:+.3f}; |d_heavy| below |d_cat| in {closer} of {len(nine)}; '
             f'median distance factor that would undo d_heavy {statistics.median(10**(-dh[n]/2) for n in nine):.2f}')
    if three:
        L.append(f'    the star-dominated that ask: median d_cat {statistics.median(dc[n] for n in three):+.3f}, '
                 f'median d_heavy {statistics.median(dh[n] for n in three):+.3f}')
    if tag == 'own0':
        L.append(f'    THE LINE (median d_cat <= {LIGHT:+.2f} and d_heavy nearer zero: consistent; |median d_cat| <= {NEAR:.2f} and '
                 f'median d_heavy >= {HEAVY:+.2f}: a shape and not mass; otherwise undecided): {WORDS[line(mc, mh)]}')

# added after the first run (see the docstring); own0 only; not the line
asks = {n: 10**float(O[n]['own0']) > 2 for n in band}
nine = [n for n in band if asks[n] and O[n]['gas_dominated'] == '1']
rest = [n for n in band if not asks[n]]
V = {n: float(O[n]['V']) for n in band}
mcat = {n: m(n, 1.0) for n in band}
mhev = {n: m(n, 10**float(O[n]['own0'])) for n in band}
law = -math.log10(G*A0)
L += ['', 'ADDED AFTER THE FIRST RUN, on a checker\'s objections; own0; not the line.',
      f'    median speed: the nine {statistics.median(V[n] for n in nine):.1f} km/s, the 29 that do not ask {statistics.median(V[n] for n in rest):.1f} km/s; '
      f'of the 29, {sum(1 for n in rest if O[n]["gas_dominated"] != "1")} are star-dominated',
      f'    against V^4 / (G a0) itself: the nine at the catalogue\'s weights {statistics.median(mcat[n] for n in nine) - law:+.3f}, '
      f'with the heavy disks {statistics.median(mhev[n] for n in nine) - law:+.3f}; the 29 {statistics.median(mcat[n] for n in rest) - law:+.3f}']
x = [math.log10(V[n]) for n in rest]
y = [mcat[n] for n in rest]
xm, ym = statistics.fmean(x), statistics.fmean(y)
sxx = sum((a - xm)**2 for a in x)
b = sum((a - xm)*(c - ym) for a, c in zip(x, y))/sxx
a = ym - b*xm
se = math.sqrt(sum((c - a - b*q)**2 for q, c in zip(x, y))/(len(x) - 2)/sxx)
tc = statistics.median(mcat[n] - a - b*math.log10(V[n]) for n in nine)
th = statistics.median(mhev[n] - a - b*math.log10(V[n]) for n in nine)
L.append(f'    m against log10 V among the 29: least-squares slope {b:+.2f} +/- {se:.2f} per dex. Against that line at each galaxy\'s own speed: '
         f'the nine median d_cat {tc:+.3f}, median d_heavy {th:+.3f}; by the line\'s marks: {line(tc, th)}')
slow_r = [n for n in rest if V[n] <= VCUT]
slow_n = [n for n in nine if V[n] <= VCUT]
r2 = statistics.median(mcat[n] for n in slow_r)
sc, sh = statistics.median(mcat[n] - r2 for n in slow_n), statistics.median(mhev[n] - r2 for n in slow_n)
L.append(f'    at or below {VCUT:.0f} km/s only: {len(slow_n)} of the nine against {len(slow_r)} of the 29 (their median m {r2:.3f}): '
         f'median d_cat {sc:+.3f}, median d_heavy {sh:+.3f}; by the line\'s marks: {line(sc, sh)}')
rng = random.Random(SEED)
tally = {'shape': 0, 'undecided': 0, 'consistent': 0}
for _ in range(NDRAW):
    rr = [rng.choice(rest) for _ in rest]
    nn = [rng.choice(nine) for _ in nine]
    r = statistics.median(mcat[n] for n in rr)
    tally[line(statistics.median(mcat[n] - r for n in nn), statistics.median(mhev[n] - r for n in nn))] += 1
L.append(f'    the nine and the 29 drawn again with replacement ({NDRAW} draws, seed {SEED}): the line reads a shape and not mass in '
         f'{tally["shape"]/NDRAW:.2f}, undecided in {tally["undecided"]/NDRAW:.2f}, consistent in {tally["consistent"]/NDRAW:.2f}')
L.append('    a higher speed undoes d_heavy as well as a nearer distance (V^4 goes as 1 / sin^4 of the inclination): the factor on the speed, and the')
L.append('    change of the table\'s inclination that would give it (degrees; "-" where none is needed or no inclination is in the table):')
fs = []
for n in nine:
    d = mhev[n] - statistics.median(mcat[k] for k in rest)
    f4 = 10**(d/4)
    fs.append(f4)
    inc = T[n]['Inc']
    if d <= 0 or inc == '':
        L.append(f'    {n:10s} speed factor {f4:.2f}   -')
    else:
        i0 = float(inc)
        L.append(f'    {n:10s} speed factor {f4:.2f}   inclination {i0:.0f} -> {math.degrees(math.asin(math.sin(math.radians(i0))/f4)):.0f} '
                 f'({math.degrees(math.asin(math.sin(math.radians(i0))/f4)) - i0:+.0f})')
L.append(f'    median speed factor {statistics.median(fs):.2f}')
with open(sys.argv[3], 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(L) + '\n')
print('\n'.join(L))
