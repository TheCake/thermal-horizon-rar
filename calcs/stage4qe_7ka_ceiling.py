# -*- coding: utf-8 -*-
"""
STAGE 4QE, a diagnosis (not a result): why data/stage7ka_median.txt, the
stored output of the forward median (stage 7K-a), is not reproduced by
calcs/stage7ka_median.py as it stands.

Found by calcs/stage4qe_gpu_runs.sh: run with the correction off, the script
gives every control of the stored output again but its ratios at the fitted
cells are higher by 0.001. The stored text of stage 11G
(data/stage11g_censusmatched.txt, line "co-read") says of a sibling output
of the same afternoon, 2026-10-11, that it predates the change of the noise
term of the model's selection ceiling from 1.4142 to 2.0 sigma.

This script tests that reading. It executes the source of
calcs/stage7ka_median.py with ONE substitution, made on the exact text and
counted (the noise term of the ceiling, 2.0 -> 1.4142; the escape-form
branch of the same line is not touched), with the switch T3_ROT unset and
the output tag cs14142, and compares the output with the stored file line
for line, the printed run time apart.

If the lines agree, the stored output and the numbers of Paper 1 that were
taken from it (model ratio of medians at the fitted cells, the excess and
the share derived from it) belong to the ceiling with 1.4142 sigma, and the
model as it stands (2.0 sigma) gives the values of
data/stage7ka_median_off4qe.txt. Which of the two the paper prints is not
decided here.

run from the repo root (GPU, about 5.5 min):
    py -X utf8 calcs/stage4qe_7ka_ceiling.py
writes data/stage7ka_median_cs14142.txt (a new name; no stored output is
touched)
"""
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TAG = 'cs14142'
STORED = 'data/stage7ka_median.txt'
OUT = f'data/stage7ka_median_{TAG}.txt'
LINE = "CS_CEIL = 2.8284 if _os_sel.environ.get('SEL_LEGACY') == '1' else 2.0"


def lines_of(path):
    t = io.open(path, encoding='utf-8', errors='replace').read()
    t = [re.sub(r"\(\d+(\.\d+)? min\)", "<time>", l.rstrip())
         for l in t.replace('\r\n', '\n').split('\n')]
    while t and t[-1] == '':
        t.pop()
    return t


def main():
    os.chdir(ROOT)
    for k in ('T3_ROT', 'SEL_LEGACY', 'ADAPT'):
        if k in os.environ:
            sys.exit(f"stage 4QE ceiling diagnosis: unset {k} and run again")
    os.environ['S7K_TAG'] = TAG
    src = io.open('calcs/stage7ka_median.py', encoding='utf-8').read()
    assert src.count(LINE) == 1, 'the line of the selection ceiling moved'
    src = src.replace(LINE, LINE[:-3] + '1.4142')
    sys.path.insert(0, HERE)
    exec(compile(src, 'stage7ka_median.py (noise term 1.4142)', 'exec'),
         {'__name__': '__main__',
          '__file__': os.path.join(HERE, 'stage7ka_median.py')})
    os.chdir(ROOT)
    a, b = lines_of(STORED), lines_of(OUT)
    n = sum(x == y for x, y in zip(a, b))
    same = a == b
    msg = (f"DIAGNOSIS (stage 4QE): calcs/stage7ka_median.py with the noise "
           f"term of the selection ceiling at 1.4142 sigma in place of 2.0, "
           f"switch unset: {n} of {max(len(a), len(b))} lines equal to "
           f"{STORED} (run time apart) -> "
           f"{'THE STORED OUTPUT IS THAT OF THE 1.4142 CEILING' if same else 'the stored output is NOT reproduced this way either'}")
    print(msg, flush=True)
    with io.open(OUT, 'a', encoding='utf-8') as f:
        f.write(msg + "\n")


if __name__ == '__main__':
    main()
