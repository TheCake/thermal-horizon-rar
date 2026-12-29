"""The names, sizes and SHA-256 of the files of the 36 model tables built at shares 0.05, 0 and 0.15
(calcs/dr4_wt_build.py), copied from the lists the builder wrote beside the tables when each was finished
(<tag>.complete.json). The check of the build (mode check of the builder) compared every file with these
lists. No table is opened here: only the 36 small lists are read.

    py -X utf8 calcs/dr4_wt_hashes.py        writes data/dr4_wt_build_hashes.txt

Written 2026-12-29, before the look on these tables, so that the tables are named publicly by their
SHA-256 before anything of the statistic is computed on them.
"""
import glob
import json
import os

ROOT = 'A:/PhysicsResearch_ws'
OUT = 'data/dr4_wt_build_hashes.txt'

lines, n_lists = [], 0
for w in ('05', '00', '15'):
    lists = sorted(glob.glob(f'{ROOT}/tables_w{w}/ws4q*w{w}rnp*.complete.json'))
    assert len(lists) == 12, (w, len(lists))
    for fn in lists:
        n_lists += 1
        tag = os.path.basename(fn)[:-len('.complete.json')]
        d = json.load(open(fn, encoding='utf-8'))
        for name in sorted(d):
            lines.append(f'{w}  {tag:<20s} {name:<46s} {d[name]["bytes"]:>11d}  {d[name]["sha256"]}')
big = [x for x in lines if '.npy' in x or '.npz' in x]
head = [
    'Files of the 36 model tables at shares 0.05, 0 and 0.15 (calcs/dr4_wt_hashes.py): share, tag, file, bytes, SHA-256',
    f'copied from the {n_lists} lists the builder wrote beside the tables ({ROOT}/tables_w<share>/<tag>.complete.json); no table opened',
    f'{len(lines)} files, of which {len(big)} are the tables themselves (.npz and .npy)',
]
with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(head + lines) + '\n')
print('\n'.join(head))
