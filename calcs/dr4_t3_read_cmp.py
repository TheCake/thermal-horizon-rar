"""DR4 Test 3, descriptive read: two letters files of the reader compared
row by row (same family, realization, node, noise convention; options
matched by their last character: n, 0, 1).

Written 2026-12-08 before the second file of any pair existed. Used for
the rounds of the f_pm grid extension (calcs/dr4_t3_spec_D.md, addition
of 2026-12-08 19:19 UTC) and for the co-reads of its section 2. Test 3
has stopped: no letter fires and no credence moves.

With --identity-env the check of the addition is applied, pass mark as
fixed there: in the conventions "f_pm at most 1.5" and "f_pm at most
1.8" (72 rows) a_S is equal as printed and D0, X05, X01 are within 0.01
of the printed values.

    py -X utf8 calcs/dr4_t3_read_cmp.py <first> <second> [--identity-env]
"""
import io
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dr4_t3_read_score import rows_of  # noqa: E402

L = []


def P(s=''):
    print(s)
    L.append(s)


def tag(path):
    return re.sub(r'^dr4_t3_read_|_letters\.txt$', '', os.path.basename(path))


def keyed(path):
    by, rest = rows_of(path)
    d = {}
    for o, rows in by.items():
        for r in rows:
            d[(o[-1],) + r[:4]] = r[4:]
    return d, rest


def main():
    a_path, b_path = sys.argv[1], sys.argv[2]
    ident = '--identity-env' in sys.argv[3:]
    A, ra = keyed(a_path)
    B, rb = keyed(b_path)
    ok = len(A) == 108 and set(A) == set(B)
    P(f"DR4 Test 3, descriptive read: {b_path} against {a_path}")
    P("DESCRIPTIVE READ (dated addition of 2026-12-08 to PREREG-DR4-T3T4.md): "
      "Test 3 has stopped under its lost-pair rule and contributes 0; no "
      "letter fires and no credence moves.")
    P(f"first:  {ra[0]}")
    P(f"second: {rb[0]}")
    P(f"rows: {len(A)} and {len(B)}, same keys: {set(A) == set(B)} -> "
      f"{'PASS' if ok else 'FAIL'}")
    if not ok:
        P("checks of this script: FAIL")
        return 1
    P()
    P("PER OPTION AND CONVENTION (first -> second): largest a_S; largest "
      "D0; smallest X05; largest X01; rows whose a_S differs; largest "
      "absolute difference of D0, X05, X01")
    worst = 0.0
    same_a = True
    for o in 'n01':
        for cv in ('ext', 'env1.5', 'env1.8'):
            ks = sorted(k for k in A if k[0] == o and k[4] == cv)
            a, b = [A[k] for k in ks], [B[k] for k in ks]
            na = sum(x[0] != y[0] for x, y in zip(a, b))
            dd = [max(abs(x[i] - y[i]) for x, y in zip(a, b))
                  for i in (2, 3, 4)]
            if cv != 'ext':
                worst = max(worst, *dd)
                same_a &= na == 0
            P(f"  option {o} {cv:<6} ({len(ks)} rows): a_S "
              f"{max(x[0] for x in a):.2f} -> {max(x[0] for x in b):.2f}; "
              f"D0 {max(x[2] for x in a):+.2f} -> {max(x[2] for x in b):+.2f}"
              f"; X05 {min(x[3] for x in a):+.2f} -> "
              f"{min(x[3] for x in b):+.2f}; X01 {max(x[4] for x in a):+.2f}"
              f" -> {max(x[4] for x in b):+.2f}; a_S differs in {na}; "
              f"|dD0| {dd[0]:.2f} |dX05| {dd[1]:.2f} |dX01| {dd[2]:.2f}")
    P()
    P("PER NODE, all options and conventions (first -> second): largest a_S")
    for nd in sorted({k[3] for k in A}):
        ks = [k for k in A if k[3] == nd]
        P(f"  node {nd}: {max(A[k][0] for k in ks):.2f} -> "
          f"{max(B[k][0] for k in ks):.2f}")
    P()
    for name, rest in (('first', ra), ('second', rb)):
        P(f"READER'S LINES, {name} (verbatim)")
        for s in rest:
            if (s.startswith('LETTER') or s.startswith('EDGE RULE')
                    or s.startswith('largest clean-quartile')
                    or 'conjunction over every k' in s):
                P("  " + s.strip())
    if ident:
        good = same_a and worst <= 0.01 + 1e-9
        ok &= good
        P()
        P(f"identity of the conventions f_pm at most 1.5 and at most 1.8 "
          f"(72 rows): a_S equal {same_a}, largest absolute difference of "
          f"D0, X05, X01 {worst:.2f} (pass mark 0.01) -> "
          f"{'PASS' if good else 'FAIL'}")
    P()
    P(f"checks of this script: {'PASS' if ok else 'FAIL'}")
    out = f"data/dr4_t3_read_cmp_{tag(a_path)}_{tag(b_path)}.txt"
    io.open(out, 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
