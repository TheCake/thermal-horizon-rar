"""DR4 Test 3, descriptive read: the model-free ratio of medians (median
scaled velocity of the pairs at 6-30 kAU over that of the pairs at 0.2-2
kAU) with and without the turn of the coordinate axes between the two
stars (env T3_ROT of calcs/dr4_t3_loader.py), no model, no fit.

    py -X utf8 calcs/dr4_t3_rot_ratio.py <edr3|dr4> <output path>

For `dr4` the environment of the pull is needed (T3_MATCH=src T3_VEL=pull
T3_PULLDIR=...), as for the reader. The script loads the same pairs twice,
with T3_ROT unset and with T3_ROT=1. The velocity is the loader's scaled
velocity vt_d; ratio and interval follow calcs/stage4qb_rotation.py (stage
4Q's definition: 400 resamples of each bin, 16 and 84 percent, generator
seed 11, the draws for all kept pairs first, before then after). Rows: all
kept pairs, the three clean quality quartiles together, each quartile.

Checks (exit 1 if one fails, after writing the output):
  1 the two loads keep the same pairs, separations, masses and quality
    statistic (exact);
  2 for `edr3`: the row of all kept pairs prints the two values of
    data/stage4qb_rotation.txt, 1.0784 (1.0537-1.1012) before and 1.0600
    (1.0368-1.0844) after.
"""
import datetime
import io
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
from astropy.io import fits  # noqa: E402
import dr4_t3_loader as LDR  # noqa: E402

REF_EDR3 = ('1.0784 (1.0537-1.1012)', '1.0600 (1.0368-1.0844)')
L_ = []


def P(s=''):
    L_.append(s)
    print(s, flush=True)


def load(source, d, rot):
    old = os.environ.get('T3_ROT')
    if rot:
        os.environ['T3_ROT'] = '1'
    else:
        os.environ.pop('T3_ROT', None)
    try:
        return LDR.t3_load(source, 'table' if source == 'dr4' else 'scale:1',
                           d=d)
    finally:
        if old is None:
            os.environ.pop('T3_ROT', None)
        else:
            os.environ['T3_ROT'] = old


def main():
    if len(sys.argv) != 3 or sys.argv[1] not in ('edr3', 'dr4'):
        print(__doc__)
        return 2
    source, opath = sys.argv[1], sys.argv[2]
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
    L0, L1 = load(source, d, False), load(source, d, True)
    ok = True
    same = (np.array_equal(L0['ok'], L1['ok'])
            and np.array_equal(L0['s_d'], L1['s_d'])
            and np.array_equal(L0['Mtot_d'], L1['Mtot_d'])
            and np.array_equal(L0['qual'], L1['qual']))
    ok &= same
    Q = LDR.t3_strata(L0)['qmasks']
    s = L0['s_d']
    v0, v1 = L0['vt_d'], L1['vt_d']
    ANCH = (s >= 0.2) & (s < 2)
    WIDE = (s >= 6) & (s < 30)
    rng11 = np.random.default_rng(11)

    def boots_ratio(a, b, n=400):
        ra_ = [np.median(rng11.choice(a, len(a)))
               / np.median(rng11.choice(b, len(b))) for _ in range(n)]
        return np.percentile(ra_, [16, 84])

    P(f"DR4 Test 3, descriptive read: ratio of medians 6-30 kAU over 0.2-2 "
      f"kAU with and without the axis turn, source {source}, {stamp}")
    if source == 'dr4':
        P("DESCRIPTIVE READ (dated addition of 2026-12-08 to "
          "PREREG-DR4-T3T4.md): Test 3 has stopped under its lost-pair rule "
          "and contributes 0; no letter fires and no credence moves.")
    P(f"kept pairs {int(L0['ok'].sum())}; T3_ROT of the two loads: "
      f"{L0.get('rot')} and {L1.get('rot')}")
    P(f"check 1, same pairs, separations, masses and quality statistic in "
      f"both loads: {'PASS' if same else 'FAIL'}")
    P("")
    P("rows: pairs at 0.2-2 kAU, pairs at 6-30 kAU | medians before | "
      "ratio before (68%) | medians after | ratio after (68%)")
    rows = [('all kept pairs', np.ones(s.size, bool)),
            ('quartiles 1 to 3', Q[0] | Q[1] | Q[2])] + \
           [(f'quartile {q + 1}', Q[q]) for q in range(4)]
    first = None
    for name, m in rows:
        a, w = m & ANCH, m & WIDE
        cell = []
        for v in (v0, v1):
            lo, hi = boots_ratio(v[w], v[a])
            cell.append((np.median(v[a]), np.median(v[w]),
                         f"{np.median(v[w])/np.median(v[a]):.4f} "
                         f"({lo:.4f}-{hi:.4f})"))
        if first is None:
            first = (cell[0][2], cell[1][2])
        P(f"  {name:<17} {int(a.sum()):>5} {int(w.sum()):>5} | "
          f"{cell[0][0]:.4f} {cell[0][1]:.4f} | {cell[0][2]} | "
          f"{cell[1][0]:.4f} {cell[1][1]:.4f} | {cell[1][2]}")
    if source == 'edr3':
        hit = first == REF_EDR3
        ok &= hit
        P("")
        P(f"check 2, the row of all kept pairs against "
          f"data/stage4qb_rotation.txt {REF_EDR3}: "
          f"{'PASS' if hit else 'FAIL'}")
    P("")
    P(f"checks of this script: {'PASS' if ok else 'FAIL'}")
    io.open(opath, 'w', encoding='utf-8', newline='\n').write(
        '\n'.join(L_) + '\n')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
