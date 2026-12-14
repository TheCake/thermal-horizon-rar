"""paper2_sec8_full.py: is the disk factor of the FULL-sample fit (149 galaxies) of the section-8 engine at a bound?

The gas-dominated fit of paper 2's section 8 lay at the upper bound (2.5) of the stellar disk factor (correction 26).
This prints the fitted disk factor of the full-sample fit and of the two kinds on the same engine, with the bound at
2.5 and at 10, a0 free and a0 held. Fits over whole sets only; nothing is computed galaxy by galaxy.

usage, from the repository root:
    py -I -X utf8 calcs/paper2_sec8_full.py data/paper2_sec8_full.txt
"""
import datetime
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


S2 = module('seed_bands2')
SB = S2.SB
L = []


def out(s=''):
    print(s, flush=True)
    L.append(s)


E = SB.engine()
out(f"paper2_sec8_full.py, run {datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')}")
out("the fitted disk factor (1 = the catalogue's mass-to-light ratio) on the engine of section 8; lambda = 2 c1")
out("  ^ = at the upper bound of the fit; flag as in seed_bands.py (* an optimum at an end of the grid of lambda)")
SETS = (('full sample', E['GD_LIST'] + E['DD_LIST']), ('gas-dominated', E['GD_LIST']), ('disk-dominated', E['DD_LIST']))
for name, gals in SETS:
    inst = S2.inst(E, gals)
    out(f"  {name} ({inst['n']} galaxies)")
    for held in (False, True):
        for fmax in (2.5, S2.FOPEN):
            r = S2.solve(E, inst, held, None, fmax)
            out(f"    a0 {'held' if held else 'free'}, factor free up to {fmax:4.1f}: lambda {r['lam']:+.3f}{r['flag'] or ' '} c1 {r['lam']/2:+.3f}; "
                f"disk factor {r['f']:.2f}{'^' if r['f'] > fmax - 0.005 else ' '}; a0 {r['a0']:.2f}e-10")
with open(sys.argv[1], 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(L) + '\n')
