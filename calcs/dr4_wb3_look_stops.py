# -*- coding: utf-8 -*-
"""
WB3 AFTER ITS POWER MARK 3: WHICH CLAUSE OF THE STOP AT THE READ STOPS THE MOCK SKIES.

A count, made after the verdict of the gate and without a plan committed before it: it reads only the work parts that the
registered power mark 3 of WB3 wrote (its first run and its repeat), that is, mock skies; no pair of the real sky.
For every reading unit (boost table of the read, direction), every boost table that drew the sky and the truths 0 and 1,
the registered program stored for each of the first 200 mock real skies two sets: the (axis, stratum, end) with more than
0.5 of the nuisance posterior under amplitude 0 and under amplitude 1 (calcs/dr4_wb3_decide.py, stop_sets_sky and
stop_set). This program counts, per case: the skies stopped, a sky counting as stopped if in one of the two readings a clause is in
both of its sets (the count that reproduces the share printed by the gate, checked below against the gate's records), and
how many skies each clause stops.

Record: data/dr4_wb3_look_stops.txt; never overwritten.
Run: py -X utf8 calcs/dr4_wb3_look_stops.py
"""
import sys
import os
sys.dont_write_bytecode = True
import glob
import hashlib
import pickle
import re
import collections

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb3_look_stops.py')), 'run from the repository root'
OUT = 'data/dr4_wb3_look_stops.txt'
NAME = {('fpm', 0, 'top'): 'noise factor Q1, top node', ('fpm', 1, 'top'): 'noise factor Q2, top node',
        ('sq', 0, 'top'): 'spread Q1, top node', ('sq', 1, 'top'): 'spread Q2, top node',
        ('ws', None, 'top'): 'second width, top node', ('kw', None, 'low'): 'companion scale, low end',
        ('kw', None, 'high'): 'companion scale, high end', ('fc', None, 'low'): 'companion fraction, low end of the box',
        ('fc', None, 'high'): 'companion fraction, high end of the box', ('w', None, 'low'): 'eccentricity weight, low end',
        ('w', None, 'high'): 'eccentricity weight, high end'}


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def main():
    if os.path.exists(OUT):
        sys.exit(f'{OUT} exists; nothing is overwritten')
    L = ['WB3 after its power mark 3: the clauses of the stop at the read on the mock real skies (calcs/dr4_wb3_look_stops.py)',
         'A count made after the verdict of the gate, without a plan committed before it; mock skies only.',
         f'program SHA-256 {sha(os.path.join("calcs", "dr4_wb3_look_stops.py"))}']
    dirs = sorted(d for d in glob.glob('data/dr4_wb3_decide_work_*') if os.path.isdir(d))
    printed = {}
    for rec in ('data/dr4_wb3_decide_mark3.txt', 'data/dr4_wb3_decide_mark3_repeat.txt'):
        if not os.path.isfile(rec):
            continue
        pr = {}
        for line in open(rec, encoding='utf-8'):
            m = re.match(r'\s*mark 3 H0 (\d+) (A->B|B->A) truth (0|1):.*posterior STOP \(one direction\) ([0-9.]+)', line)
            if m:
                pr[(int(m.group(1)), 0 if m.group(2) == 'A->B' else 1, float(m.group(3)))] = float(m.group(4))
        printed[rec] = pr
        L.append(f'shares printed by the gate in {rec}: ' + ', '.join(f'{k}: {v:.3f}' for k, v in sorted(pr.items())))
    oks, matched = [], []
    for d in dirs:
        parts = sorted(glob.glob(os.path.join(d, 'reach_h*_rn_d*.pkl')))
        if not parts:
            continue
        L.append(f'work directory {d.replace(os.sep, "/")}: {len(parts)} reach parts')
        S = {}
        for f in parts:
            m = re.search(r'reach_h(\d+)_rn_d(\d)\.pkl$', f)
            with open(f, 'rb') as fh:
                S[(int(m.group(1)), int(m.group(2)))] = pickle.load(fh)['data'][1]
        share = {}
        for sh in (674, 730):
            for dr in (0, 1):
                hs = sorted(h for (h, d_) in S if d_ == dr)
                for a in (0.0, 1.0):
                    ks = sorted(k[2] for k in S[(hs[0], dr)] if k[0] == sh and k[1] == a)
                    n = len(ks)
                    # per sky: the clauses that fire under both amplitudes in a reading; the sky is stopped if a reading has one
                    per = [set().union(*[S[(h, dr)][(sh, a, k)][0] & S[(h, dr)][(sh, a, k)][1] for h in hs]) for k in ks]
                    ns = sum(bool(s) for s in per)
                    c = collections.Counter(cl for s in per for cl in s)
                    share[(sh, dr, a)] = ns/n
                    L.append(f'  sky drawn at H0 {sh/10:g}, direction {"A->B" if dr == 0 else "B->A"}, truth {a:g}: {n} skies, read '
                             f'with H0 {" and ".join(f"{h/10:g}" for h in hs)}; stopped (in a reading, a clause under both '
                             f'amplitudes) {ns} ({ns/n:.3f}); skies per clause: '
                             + ('; '.join(f'{NAME.get(k, str(k))} {v}' for k, v in sorted(c.items(), key=lambda t: -t[1])) or 'none'))
        hit = [rec for rec, pr in printed.items()
               if len(pr) == 8 and all(abs(share.get(k, -1) - v) < 5e-4 for k, v in pr.items())]
        oks.append(len(hit) == 1)
        matched += hit
        L.append(f'CHECK: these eight shares equal the eight printed in exactly one record of the gate: {hit} -> '
                 f'{"PASS" if len(hit) == 1 else "FAIL"}')
    oks.append(sorted(matched) == sorted(printed))
    L.append(f'CHECK: every record of the gate is matched by one work directory: {"PASS" if oks[-1] else "FAIL"}')
    L.append(f'checks: {sum(oks)} of {len(oks)} PASS')
    with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(L) + '\n')
    print('\n'.join(L))
    sys.exit(0 if oks and all(oks) else 1)


if __name__ == '__main__':
    main()
