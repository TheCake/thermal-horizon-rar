"""dr4_wb5_look_sums.py: sums over velocity cells of the tables that calcs/dr4_wb5_look.py printed for the reading
H0 674 A->B (data/dr4_wb5_look.txt). Descriptive; no table is loaded, nothing is fitted. Output data/dr4_wb5_look_sums.txt.
Columns of a table line: cell, observed, expected under Newton, expected under the law (each at its own joint best node),
contribution to the difference of log likelihood (law minus Newton)."""
import hashlib, io, os, re
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = os.path.join(ROOT, 'data', 'dr4_wb5_look.txt')
OUT = os.path.join(ROOT, 'data', 'dr4_wb5_look_sums.txt')
GROUPS = (('cells 0-9, scaled velocity below 0.346', range(0, 10)), ('cells 10-11, 0.346 to 0.613', (10, 11)),
          ('cell 12, 0.613 to 0.815', (12,)), ('cells 13-14, 0.815 to 1.442', (13, 14)),
          ('cells 15-19, above 1.442', range(15, 20)))


def main():
    raw = open(SRC, 'rb').read()
    L = raw.decode('utf-8').replace('\r\n', '\n').split('\n')
    cur, tab = None, {}
    for l in L:
        m = re.match(r'^-- (Q\d) bin (\d) N (\d+): contribution total ([-+.\d]+)', l)
        if m:
            cur = (m.group(1), int(m.group(2)))
            assert cur not in tab
            tab[cur] = dict(N=int(m.group(3)), tot=float(m.group(4)), v={})
            continue
        m = re.match(r'^   v\s+(\d+):\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([-+.\d]+)', l)
        if m and cur and len(tab[cur]['v']) < 20:
            tab[cur]['v'][int(m.group(1))] = (int(m.group(2)), float(m.group(3)), float(m.group(4)), float(m.group(5)))
    assert sorted(tab) == [(q, b) for q in ('Q1', 'Q2') for b in (1, 2, 3)], sorted(tab)
    for k, t in tab.items():
        assert len(t['v']) == 20 and sum(x[0] for x in t['v'].values()) == t['N'], k
        assert abs(sum(x[1] for x in t['v'].values()) - t['N']) < 0.5 and abs(sum(x[2] for x in t['v'].values()) - t['N']) < 0.5, k

    def agg(keys, cells):
        return tuple(sum(tab[k]['v'][c][i] for k in keys for c in cells) for i in range(4))
    o = [f'Sums over velocity cells of data/dr4_wb5_look.txt (SHA-256 {hashlib.sha256(raw).hexdigest()}), reading H0 674 A->B.',
         'Each line: observed pairs; expected under Newton; expected under the law (each at its own joint best node); '
         'contribution to the difference of log likelihood, law minus Newton.',
         'Checks: six tables found (clean strata Q1, Q2 x wide bins 1, 2, 3), twenty cells each, observed counts sum to N, '
         'expected counts sum to N within 0.5: PASS', '']
    sets = [(f'{q} bin {b} (N {tab[(q, b)]["N"]})', [(q, b)]) for q in ('Q1', 'Q2') for b in (1, 2, 3)]
    sets.append((f'ALL WIDE BINS, both clean strata (N {sum(t["N"] for t in tab.values())})', sorted(tab)))
    for name, keys in sets:
        o.append(name)
        for gname, cells in GROUPS:
            ob, en, el, d = agg(keys, cells)
            o.append(f'  {gname}: observed {ob}; Newton {en:.1f}; law {el:.1f}; contribution {d:+.1f}')
        o.append('')
    io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(o))
    print('\n'.join(o[-7:]))


if __name__ == '__main__':
    main()
