# -*- coding: utf-8 -*-
"""
WB3: THE EDGE RULE ON THE REAL CLOSE PAIRS AT BOTH BOOST TABLES, before the registration is frozen.

calcs/dr4_wb3_regress.py makes this check at H0 = 67.4 only (its check (iii)). This program makes the same check with
the same calls at H0 = 67.4 (to show that it reproduces that record) and at H0 = 73.0, on the tables of the hash list
data/dr4_wb3_tables.sha256, through the decision program's own loader (unit_tables). Read: the real close pairs only
(data/dr4_wb1_data_B1.npz and its per-pair csv, the close bin; fetched and read by WB1 and WB2). No wide pair, no random
number, nothing written but this program's record.

PASS MARK, fixed before the run: at H0 = 73.0, in both halves of the simulated populations, no STOP clause of the edge
rule fires on the grid 7 scale nodes x 6 second widths (amplitudes 0 and 1 averaged, as the rule reads the close pairs);
and at H0 = 67.4 the clauses fired are those of data/dr4_wb3_regress.txt (none). A failed mark is reported as failed.

Record: data/dr4_wb3_edge730.txt; never overwritten.
Run: py -X utf8 calcs/dr4_wb3_edge730.py
"""
import sys
import os
sys.dont_write_bytecode = True
import hashlib
import time

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb3_edge730.py')), 'run from the repository root'
sys.path.insert(0, os.path.join(ROOT, 'calcs'))
OUT = 'data/dr4_wb3_edge730.txt'


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def main():
    if os.path.exists(OUT):
        sys.exit(f'{OUT} exists; nothing is overwritten')
    assert 'WB3_AS_WB2' not in os.environ, 'identity mode is set'
    import dr4_wb3_regress as R
    D = R.imp('dr4_wb3_decide')
    F = D.F
    assert not D.WB3_ID and D.TAG2 == 'wb3'
    t0 = time.time()
    L = ['WB3: the edge rule on the real close pairs at both boost tables (calcs/dr4_wb3_edge730.py)',
         f'machine clock at start {time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())} UTC',
         'program SHA-256s: ' + ', '.join(f'{n} {sha(os.path.join("calcs", n))}' for n in
                                          ('dr4_wb3_edge730.py', 'dr4_wb3_regress.py', 'dr4_wb3_decide.py', 'dr4_wb3_cfg.json')),
         f'table list data/dr4_wb3_tables.sha256 SHA-256 {sha("data/dr4_wb3_tables.sha256")}']
    counts, _, meta = D.load_data(R.DATA, R.PAIRS)
    cfg = D.cfg_of('q')
    L.append(f'grid {list(cfg["kwgrid"])} x {list(cfg["wsgrid"])}; weights {list(cfg["weights"])}; hs {list(cfg["hs"])}; '
             f'truth amplitudes {list(cfg["truth_amps"])}')
    assert tuple(cfg['hs']) == (674, 730), cfg['hs']
    oks = {}
    for h in cfg['hs']:
        t1 = time.time()
        halves, cq = D.unit_tables(cfg, h, 'n')
        p = R.posts(D, F, halves, cfg, counts)
        fires = {g: [(x['kind'], x['end'], x['value'], round(x['share'], 3)) for x in p[('fires', g)]] for g in ('A', 'B')}
        oks[h] = not any(fires.values())
        L.append(f'CHECK H0 {h/10:g}: the edge rule on the real close pairs, grid 7 x 6, both halves (amplitudes 0 and 1 '
                 f'averaged): clauses fired {fires} -> {"PASS (no clause fires)" if oks[h] else "FAIL (a clause fires)"}'
                 f'  ({time.time() - t1:.0f} s)')
        for g in ('A', 'B'):
            e = p[('edge', g)]
            L.append(f'  H0 {h/10:g} half {g} (averaged): companion scale '
                     + ', '.join(f'{v:g}:{x:.3f}' for v, x in zip(cfg['kwgrid'], e['kw'][0]))
                     + '; second width ' + ', '.join(f'{v:g}:{x:.3f}' for v, x in zip(cfg['wsgrid'], e['ws'][0]))
                     + '; top spread ' + ', '.join(f'Q{q + 1} {e[f"sq{q}"][0, -1]:.3f}' for q in D.CLEAN))
            for a in cfg['truth_amps']:
                pa = p[('amp', g, a)]
                L.append(f'  H0 {h/10:g} half {g} law {a:g}: companion scale '
                         + ', '.join(f'{v:g}:{x:.3f}' for v, x in zip(cfg['kwgrid'], pa['kw'][0]))
                         + '; second width ' + ', '.join(f'{v:g}:{x:.3f}' for v, x in zip(cfg['wsgrid'], pa['ws'][0])))
        del halves, p
    bad = [n for n, ok in F.CHECKS if not ok]
    oks['load'] = not bad
    L.append(f'CHECK loader: the decision program\'s checks while loading (grid-<tag>, probs-<tag>, data locks): '
             f'{len(F.CHECKS)} run, failed {bad} -> {"PASS" if not bad else "FAIL"}')
    ref = 'data/dr4_wb3_regress.txt'
    want = [x.split('companion scale', 1)[1].strip() for x in open(ref, encoding='utf-8').read().splitlines()
            if x.startswith('  half ') and '(averaged)' in x]
    got = [x.split('companion scale', 1)[1].strip() for x in L if x.startswith('  H0 67.4 half ') and '(averaged)' in x]
    oks['same674'] = len(want) == 2 and want == got
    L.append(f'CHECK identity at H0 67.4: the two lines of the averaged marginals equal those printed in {ref}: '
             f'{"PASS" if oks["same674"] else "FAIL"}')
    ok = all(oks.values())
    L.append(f'run time {time.time() - t0:.0f} s')
    L.append(f'VERDICT: {"PASS" if ok else "FAIL"} ({sum(oks.values())} of {len(oks)} checks)')
    with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(L) + '\n')
    print('\n'.join(L))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
