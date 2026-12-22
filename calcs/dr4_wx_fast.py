"""Step N-e of DR4-OPEN-READ.md (second dated addition): where the fast pairs are.

Three groups of pairs: on the chi-square list of N-a (data/dr4_wx_dflag_pairs.txt: the relative
proper motion changed between EDR3 and DR4), with a companion flag of N-d (DR4's own
non-single-star origin of the adopted solution), and with neither. A pair with both marks is
counted in each of the first two. Per stratum and separation bin, for each group: the number of
pairs, the median of ln v~ and the share of pairs above v~ = 1.7, each with a resampling error
(500 resamples, fixed seed). Then the reading fixed in the plan: in the clean strata (0 and 1,
each separation bin and all bins together), is the share above 1.7 among listed or flagged pairs
larger than among the others by more than three times the combined resampling error?

    py -X utf8 calcs/dr4_wx_fast.py      -> data/dr4_wx_fast.txt
"""
import datetime
import hashlib
import io
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import dr4_wx_common as WX  # noqa: E402

OUT = 'data/dr4_wx_fast.txt'
LIST = 'data/dr4_wx_dflag_pairs.txt'
TAIL = 1.7
NBOOT = 500
SEED = 20261222
SB = ('0.2-2 kAU', '2-6 kAU', '6-20 kAU', '20-50 kAU', 'all bins')


def stats(v, rng):
    """v: scaled velocities of a group -> (n, median ln v, se, share above TAIL, se)"""
    n = len(v)
    if n < 5:
        return n, np.nan, np.nan, (float(np.mean(v > TAIL)) if n else np.nan), np.nan
    lv = np.log(v)
    idx = rng.integers(0, n, (NBOOT, n))
    med_se = float(np.std(np.median(lv[idx], axis=1), ddof=1))
    tl = v > TAIL
    tl_se = float(np.std(np.mean(tl[idx], axis=1), ddof=1))
    return n, float(np.median(lv)), med_se, float(np.mean(tl)), tl_se


def main():
    if os.path.exists(OUT) and '--force' not in sys.argv:
        raise SystemExit('record exists, not overwritten: ' + OUT)
    lines = []

    def say(s=''):
        print(s)
        lines.append(s)

    P = WX.load_pairs()
    ids = np.array([int(x) for x in io.open(LIST, encoding='utf-8').read().split('\n')
                    if x.strip() and not x.startswith('#')], dtype=np.int64)
    listed = np.isin(P['pair'], ids)
    flagged = P['flag_comp'].astype(bool)
    neither = ~listed & ~flagged
    say('dr4_wx_fast.py: step N-e, where the fast pairs are')
    say('UTC (clock): ' + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
    for p in ('calcs/dr4_wx_fast.py', 'calcs/dr4_wx_common.py', LIST):
        say('sha256 ' + p + ' ' + hashlib.sha256(io.open(p, 'rb').read()).hexdigest())
    say('pairs %d; listed %d; flagged %d; both %d; neither %d'
        % (len(listed), int(listed.sum()), int(flagged.sum()), int((listed & flagged).sum()), int(neither.sum())))
    say('v~ above %.1f is the fast tail of step R; errors from %d resamples' % (TAIL, NBOOT))
    rng = np.random.default_rng(SEED)
    verdict = []
    for st in range(4):
        say()
        say('stratum %d' % st)
        say('%-10s %-9s %6s %9s %6s %8s %6s' % ('bin', 'group', 'N', 'med ln v', 'se', '>1.7', 'se'))
        for b in range(5):
            mb = (P['stratum'] == st) & ((P['sbin'] == b) if b < 4 else True)
            row = {}
            for name, g in (('listed', listed), ('flagged', flagged), ('neither', neither)):
                n, med, mse, tl, tse = stats(P['vt'][mb & g], rng)
                row[name] = (n, tl, tse)
                say('%-10s %-9s %6d %+9.3f %6.3f %8.4f %6.4f' % (SB[b], name, n, med, mse, tl, tse))
            if st <= 1:
                for name in ('listed', 'flagged'):
                    n, tl, tse = row[name]
                    n0, tl0, tse0 = row['neither']
                    if n >= 5 and n0 >= 5:
                        z = (tl - tl0) / max(np.hypot(tse, tse0), 1e-12)
                        verdict.append((st, SB[b], name, tl, tl0, z))
    say()
    say('the reading (clean strata): share above 1.7 in the group against the pairs with neither mark,')
    say('difference over the combined resampling error; "yes" if above 3')
    for st, b, name, tl, tl0, z in verdict:
        say('  stratum %d %-10s %-8s %.4f against %.4f  ratio %+6.1f  %s' % (st, b, name, tl, tl0, z, 'yes' if z > 3 else 'no'))
    io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')
    print('written ' + OUT)


if __name__ == '__main__':
    main()
