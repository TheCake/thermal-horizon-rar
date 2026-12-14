"""paper2_sec8_co.py: the extra stellar-disk mass that UGC 12732 prefers, the part of it that an exponential disk
of the catalogue's scale length places inside the beam of a published CO search, and that search's limit

the CO search: Boeker, Lisenfeld and Schinnerer 2003 (A&A 406, 87; arXiv:astro-ph/0305508), Table 2: M(H2) < 2.6e6
solar masses with a constant conversion factor and < 6.7e6 with a luminosity-dependent one, in the 21 arcsec beam
of the IRAM 30 m telescope at 115 GHz, for their distance of 12.4 Mpc (Table 1)

first half of the object table only (UGC 12732 is of the first half); reads the committed tables

usage, from the repository root:
    py -I -X utf8 calcs/paper2_sec8_co.py data/object_table.csv data/object_own.csv data/paper2_sec8_co.txt
"""
import csv
import math
import sys

NAME = 'UGC12732'
BEAM, D_CO = 21.0, 12.4                     # arcsec (full width at half power), Mpc
LIMITS = (2.6e6, 6.7e6)                     # solar masses at D_CO
ML = 0.5                                    # the catalogue's mass-to-light ratio at 3.6 micron

with open(sys.argv[1], encoding='utf-8', newline='') as f:
    t = {x['name']: x for x in csv.DictReader(f) if x['kind'] == 'disk'}[NAME]
with open(sys.argv[2], encoding='utf-8', newline='') as f:
    o = {x['name']: x for x in csv.DictReader(f)}[NAME]
assert t['half'] == 'first'
L = []
d, l36, rd, mhi = float(t['D']), float(t['L36'])*1e9, float(t['Rdisk']), float(t['MHI'])*1e9
for tag, text in (('own0', 'c1 = 0'), ('own1', 'c1 = 1/2')):
    factor = 10.0**float(o[tag])
    extra = (factor - 1.0)*ML*l36
    radius = 0.5*BEAM*d*1e3*math.pi/(180.0*3600.0)          # kpc, half the beam width at the catalogue's distance
    x = radius/rd
    inside = 1.0 - (1.0 + x)*math.exp(-x)                    # share of an exponential disk inside that radius
    lim = [m*(d/D_CO)**2 for m in LIMITS]                    # the limits moved to the catalogue's distance
    L.append(f"{NAME}, {text}: own disk factor {factor:.2f}; extra disk mass {extra:.2e} solar masses "
             f"({extra/(1.33*mhi):.2f} of the catalogued gas mass)")
    L.append(f"    beam radius {radius:.3f} kpc at {d} Mpc = {x:.3f} scale lengths; an exponential disk holds {inside:.3f} of its mass "
             f"inside: {inside*extra:.2e} solar masses")
    L.append(f"    CO limits at that distance: {lim[0]:.2e} and {lim[1]:.2e} solar masses; the extra mass inside the beam is "
             f"{inside*extra/lim[1]:.0f} to {inside*extra/lim[0]:.0f} times the limit; the whole extra mass {extra/lim[1]:.0f} to {extra/lim[0]:.0f} times")
print('\n'.join(L))
with open(sys.argv[3], 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(L) + '\n')
