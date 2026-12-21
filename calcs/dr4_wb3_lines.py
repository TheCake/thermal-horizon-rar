"""Arithmetic behind two lines of the error-rate gate of test WB3 (PREREG-DR4-WB3.md, section 3, item 4).

No data of any pair is read. Binomial probabilities only.

The word of the test is built so that a wrong word needs a p-value at or below 0.01 under the true hypothesis
(P_LO = 0.01 in the decision program), so its designed rate is about 1 in 100. The gate of WB1 and WB2 allowed at
most 2 wrong words among the skies read of 200 per truth, for three truths. This program prints how often a gate
line "at most m wrong of 200" is passed for a given true rate, for one truth and for three truths together, and the
same for a line on wrong letters.

Observed in the gate of WB2 (data/dr4_wb2_decide_rates_combine.txt): wrong words 2 of 118, 0 of 130 and 1 of 129
skies read (Newton, the law at 1, the law at 0.8); no wrong letter among those 377 skies read.

Usage (repository root): py -X utf8 calcs/dr4_wb3_lines.py   -> data/dr4_wb3_lines.txt
"""
import hashlib
import os
import sys

from scipy.stats import beta, binom

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'data', 'dr4_wb3_lines.txt')


def cp(k, n, lvl=0.95):
    a = (1 - lvl) / 2
    lo = 0.0 if k == 0 else beta.ppf(a, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(1 - a, k + 1, n - k)
    return lo, hi


def main():
    L = []
    out = L.append
    sha = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()
    out('WB3: ARITHMETIC OF THE LINES ON WRONG WORDS AND WRONG LETTERS (binomial; no pair is read)')
    out(f'program calcs/dr4_wb3_lines.py SHA-256 {sha}')
    out('')
    out('observed in the gate of WB2, with exact 95 per cent intervals:')
    for name, k, n in (('wrong words, Newton', 2, 118), ('wrong words, the law at 1', 0, 130),
                       ('wrong words, the law at 0.8', 1, 129), ('wrong words, pooled', 3, 377),
                       ('wrong letters, the 377 skies read of the three truths', 0, 377)):
        lo, hi = cp(k, n)
        out(f'  {name}: {k} of {n} = {k / n:.4f} [{lo:.4f}, {hi:.4f}]')
    out('')
    out('chance that ONE truth passes a line "at most m wrong of 200", by the true rate per sky:')
    rates = (0.003, 0.005, 0.008, 0.010, 0.017, 0.030, 0.050)
    out('  m    ' + '  '.join(f'{p:>6.3f}' for p in rates))
    for m in (1, 2, 4, 5, 6):
        out(f'  {m}    ' + '  '.join(f'{binom.cdf(m, 200, p):>6.3f}' for p in rates))
    out('')
    out('chance that THREE truths all pass (the same rate under each), by the true rate per sky:')
    out('  m    ' + '  '.join(f'{p:>6.3f}' for p in rates))
    for m in (1, 2, 4, 5, 6):
        out(f'  {m}    ' + '  '.join(f'{binom.cdf(m, 200, p) ** 3:>6.3f}' for p in rates))
    out('')
    checks = []
    a = binom.cdf(2, 200, 0.01) ** 3
    b = binom.cdf(5, 200, 0.01) ** 3
    c = binom.cdf(5, 200, 0.05)
    d = binom.cdf(1, 200, 0.02)
    out(f'at the designed rate of 0.010 a correct test passes the line of 2 under all three truths with {a:.3f}, the line of 5 with {b:.3f}')
    out(f'a test with a wrong-word rate of 0.050 passes the line of 5 under one truth with {c:.3f}')
    out(f'a test with a wrong-letter rate of 0.020 passes the line of 1 under one truth with {d:.3f}')
    checks.append(('cdf-sums', abs(sum(binom.pmf(k, 200, 0.01) for k in range(201)) - 1) < 1e-12))
    checks.append(('line-order', a < b and binom.cdf(1, 200, 0.003) > binom.cdf(1, 200, 0.02)))
    for name, ok in checks:
        out(f'CHECK {name}: -> {"PASS" if ok else "FAIL"}')
    out(f'checks: {sum(ok for _, ok in checks)} of {len(checks)} PASS')
    open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
    print('\n'.join(L))
    return 0 if all(ok for _, ok in checks) else 1


if __name__ == '__main__':
    sys.exit(main())
