"""object_own_balance.py: the balance of the two halves inside the gas-dominated middle band, PROPERTIES ONLY
(medians and counts, as in section 4 of OBJECT-TABLE.md; no measure of any disk is read or computed)

usage, from the repository root:
    py -I -X utf8 calcs/object_own_balance.py data/object_table.csv data/object_own_balance.txt
"""
import csv
import datetime
import sys

import numpy as np

NUM = ('V', 'n_points', 'Q', 'gas_to_star', 'gas_share', 'Inc', 'D', 'L36', 'MHI', 'SBdisk', 'T', 'rlast_over_rdisk',
       'med_logy', 'range_logy', 'theta_eff')
VLO, VHI = 66.2, 163.0
L = []


def out(s=''):
    print(s, flush=True)
    L.append(s)


rows = [x for x in csv.DictReader(open(sys.argv[1], encoding='utf-8', newline='')) if x['kind'] == 'disk']
out(f"object_own_balance.py, run {datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')}")
out("the two halves inside the gas-dominated middle band (V above 66.2 km/s): properties only, medians and counts")
gd = [r for r in rows if r['gas_dominated'] == '1' and float(r['V']) > VLO]
a, b = [r for r in gd if r['half'] == 'first'], [r for r in gd if r['half'] == 'locked']
ok = len(gd) == 19 and all(float(r['V']) <= VHI + 0.05 for r in gd)
out(f"  CHECK {'pass' if ok else 'FAIL'}: the band holds the 19 disks of the tenth note ({len(gd)}; first {len(a)}, locked {len(b)})")
out("    property              first |   locked     (medians)")
for k in NUM:
    xa = np.array([float(r[k]) for r in a if r[k] != ''])
    xb = np.array([float(r[k]) for r in b if r[k] != ''])
    out(f"    {k:18s} {np.median(xa):9.3f} | {np.median(xb):9.3f}     with a value: {len(xa)} | {len(xb)}")
for k in ('hubble_flow_distance', 'bulge'):
    out(f"    {k:18s} {sum(r[k] == '1' for r in a):9d} | {sum(r[k] == '1' for r in b):9d}     (count of yes)")
out(f"    quality flag 1     {sum(float(r['Q']) == 1 for r in a):9d} | {sum(float(r['Q']) == 1 for r in b):9d}     (count)")
with open(sys.argv[2], 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(L) + '\n')
sys.exit(0 if ok else 1)
