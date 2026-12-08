"""DR4 Test 3, descriptive read: the reader's lines on the DR4 velocities
(data/dr4_t3_read_read_letters.txt) in summary, and the forecast F2 to F4
of data/dr4_t3_gates_forecast.txt scored against them.

Written 2026-12-08 after the fits had finished and before their outputs
were opened. Row parsing as in calcs/dr4_t3_gates_forecast.py, plus the
option field of the reader's line (calcs/dr4_t3_read.py, run_letters).
Test 3 has stopped under its lost-pair rule: no letter fires and no
credence moves, whatever is printed here.

Pass marks (fixed before the run): 36 rows parsed for each option of the
read and for the EDR3 reference; exactly one line "LETTER (data" in the
read; no table text of the read starts with the stand-in line of the
build (EV_LINE), every table text of the gates does.

    py -X utf8 calcs/dr4_t3_read_score.py [letters file] [output file]
"""
import io
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dr4_t3_build import EV_LINE  # noqa: E402

READ = sys.argv[1] if len(sys.argv) > 1 else 'data/dr4_t3_read_read_letters.txt'
OUT = sys.argv[2] if len(sys.argv) > 2 else 'data/dr4_t3_read_score.txt'
EDR3 = 'data/dr4_t3_read_edr3x_letters.txt'
NEST = 'dn'
TEXTS = ['data/stage9i_finealpha_t3%s.txt', 'data/stage9j_stdext_t3%s.txt']
ROW = re.compile(r'^  \[(\S+)\s+(\d+) \| node (0\.\d\d) \| (\S+)\s*\| (\S+)\] '
                 r'a_S (\d\.\d\d) \((\d\.\d\d)\) D0 ([+-]\d+\.\d\d) '
                 r'X05 ([+-]\d+\.\d\d) X01 ([+-]\d+\.\d\d) ')
F2 = {'unnamed': 0.80, 'LIMIT': 0.10, 'SMALL-AMPLITUDE': 0.04,
      'DETECTION': 0.04, 'NULL': 0.02}
L = []


def P(s=''):
    print(s)
    L.append(s)


def rows_of(path):
    """-> {option: [(law, seed, node, cv, a_S, mean, D0, X05, X01)]}, other
    lines"""
    by, rest = {}, []
    for s in io.open(path, encoding='utf-8').read().split('\n'):
        m = ROW.match(s)
        if m:
            g = m.groups()
            by.setdefault(g[4], []).append(
                (g[0], int(g[1]), g[2], g[3]) + tuple(float(x) for x in g[5:]))
        elif not s.startswith('  ['):
            rest.append(s)
    return by, rest


def summary(name, rows):
    nodes = sorted({r[2] for r in rows})
    P(f"  {name}: {len(rows)} configurations")
    for nd in nodes:
        a = sorted(r[4] for r in rows if r[2] == nd)
        P(f"    node {nd}: a_S grid value smallest {a[0]:.2f}, median "
          f"{a[len(a) // 2]:.2f}, largest {a[-1]:.2f}; posterior mean "
          f"smallest {min(r[5] for r in rows if r[2] == nd):.2f}, largest "
          f"{max(r[5] for r in rows if r[2] == nd):.2f}")
    k = max(rows, key=lambda r: r[6])
    P(f"    D0 smallest {min(r[6] for r in rows):+.2f}, largest {k[6]:+.2f} "
      f"({k[0]} {k[1]} node {k[2]} {k[3]}); X05 smallest "
      f"{min(r[7] for r in rows):+.2f}, largest "
      f"{max(r[7] for r in rows):+.2f}; X01 largest "
      f"{max(r[8] for r in rows):+.2f}")


def main():
    ok = True
    P("DR4 Test 3, descriptive read: the reader's lines on the DR4 "
      "velocities and the forecast F2 to F4, "
      + time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()))
    P("DESCRIPTIVE READ (dated addition of 2026-12-08 to PREREG-DR4-T3T4.md): "
      "Test 3 has stopped under its lost-pair rule and contributes 0; no "
      "letter fires and no credence moves.")
    by, rest = rows_of(READ)
    P(f"{READ}: {rest[0]}")
    P()
    P("TABLE TEXTS (first line; the build prints its stand-in line only "
      "with EDR3 velocities)")
    for tags, want in ((('dn', 'd0', 'd1'), False), (('evn', 'ev0', 'ev1'),
                                                     True)):
        for t in tags:
            for f in TEXTS:
                p = f % t
                first = io.open(p, encoding='utf-8').readline().rstrip('\n')
                good = (first == EV_LINE) == want
                ok &= good
                P(f"  {p}: stand-in line {first == EV_LINE} (expected "
                  f"{want}) -> {'PASS' if good else 'FAIL'}")
    P()
    P("ROWS (a_S: preferred amplitude on the grid, posterior mean in "
      "brackets in the reader's file)")
    for o, rows in by.items():
        summary(f"DR4 velocities, option {o}", rows)
        good = len(rows) == 36
        ok &= good
        P(f"    36 rows parsed: {'PASS' if good else 'FAIL'}")
    e, _ = rows_of(EDR3)
    for o, rows in e.items():
        summary(f"EDR3 velocities of the frozen 14,071 pairs, option {o} "
                f"({EDR3})", rows)
        good = len(rows) == 36
        ok &= good
        P(f"    36 rows parsed: {'PASS' if good else 'FAIL'}")
    P()
    P("READER'S LINES (verbatim)")
    let = [s for s in rest if s.startswith('LETTER (data')]
    for s in rest:
        if (s.startswith('LETTER') or s.startswith('largest clean-quartile')
                or s.startswith('EDGE RULE')
                or 'conjunction over every k' in s or 'clause' in s
                or s.startswith('DESCRIPTIVE')):
            P("  " + s.strip())
    good = len(let) == 1 and NEST in by
    ok &= good
    P(f"  one LETTER line and option {NEST} present: "
      f"{'PASS' if good else 'FAIL'}")
    P()
    P("FORECAST (data/dr4_t3_gates_forecast.txt, committed before pull B)")
    if good:
        # the descriptive tag of the read stands before the colon (first run
        # of this script stopped here: it looked for the name after "): ")
        name = let[0].rsplit(': ', 1)[1].strip()
        P(f"  F2 reader's line before the vetoes: {name} (given "
          f"{F2.get(name, float('nan')):.2f})")
        n = by[NEST]
        a35 = max(r[4] for r in n if r[2] == '0.35')
        P(f"  F3 node 0.35, largest a_S over {sum(r[2] == '0.35' for r in n)}"
          f" configurations of the nested option: {a35:.2f}; 'at most 0.1 in "
          f"all' was given 0.70 -> {'hit' if a35 <= 0.1 + 1e-9 else 'miss'}")
        a10 = max(r[4] for r in n if r[2] == '0.10')
        b = ('below 0.2, given 0.25' if a10 < 0.2 - 1e-9 else
             '0.2 to 0.6, given 0.55' if a10 <= 0.6 + 1e-9 else
             'above 0.6, given 0.20')
        P(f"  F3 node 0.10, largest a_S over {sum(r[2] == '0.10' for r in n)}"
          f" configurations of the nested option: {a10:.2f} ({b})")
        d = max(r[6] for r in n)
        b = ('below 10, given 0.35' if d < 10 else
             '10 to 25, given 0.40' if d < 25 else '25 or more, given 0.25')
        P(f"  F4 largest D0 over the {len(n)} configurations of the nested "
          f"option: {d:+.2f} ({b})")
    P()
    P(f"checks of this script: {'PASS' if ok else 'FAIL'}")
    io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
