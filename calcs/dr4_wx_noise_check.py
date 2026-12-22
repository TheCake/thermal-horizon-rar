"""Step N-c of DR4-OPEN-READ.md, the comparison with the published calibration.

The EDR3 parallax differences of the pairs, treated as the catalogue's paper treats them
(El-Badry, Rix and Heintz 2021, arXiv:2101.05282v3, section 5: pairs with a depth ratio
above 0.05 excluded, a normal distribution cut at |z| = 3 fitted by maximum likelihood,
their equations 14 and 15), against the function the paper gives for the inflation of
the parallax error of a single source (section 5.4, equation 16):

    f(G) = A exp[-(G - G0)^2 / b^2] + p0 + p1 G + p2 G^2
    A = 0.21, G0 = 12.65, b = 0.90, p0 = 1.141, p1 = 0.0040, p2 = -0.00062

fitted there on pairs with angular separation above 5 arcsec and ruwe below 1.4 for both
stars, and stated as appropriate for 7 < G < 21. For a pair, the predicted width of
z = (plx1 - plx2) / sqrt(e1^2 + e2^2) is sqrt((f1^2 e1^2 + f2^2 e2^2) / (e1^2 + e2^2));
for a set of pairs, the root mean square of that.

Differences from the paper, stated: the ruwe used here is DR4's (the paper used EDR3's);
no parallax zero point is applied (the median of z is removed per set instead).

    py -X utf8 calcs/dr4_wx_noise_check.py        -> data/dr4_wx_noise_check.txt
"""
import datetime
import hashlib
import io
import os
import sys

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import erf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import dr4_wx_common as C  # noqa: E402

OUT = 'data/dr4_wx_noise_check.txt'
A, G0, B, P0, P1, P2 = 0.21, 12.65, 0.90, 1.141, 0.0040, -0.00062
CUT = 3.0
PASS_MARK = 0.15


def f_of_g(g):
    return A * np.exp(-(g - G0) ** 2 / B ** 2) + P0 + P1 * g + P2 * g ** 2


def ml_width(z, b=CUT):
    """sigma of a zero-mean normal cut at |z| < b, by maximum likelihood (paper eqs. 14, 15)"""
    z = z[np.abs(z) < b]

    def nll(s):
        return (np.sum(z ** 2) / (2 * s * s) + len(z) * np.log(np.sqrt(2 * np.pi) * s
                                                              * erf(b / (np.sqrt(2) * s))))
    r = minimize_scalar(nll, bounds=(0.3, 6.0), method='bounded', options=dict(xatol=1e-6))
    return float(r.x), len(z)


def boot(z, n=300, seed=20261222):
    rng = np.random.default_rng(seed)
    return float(np.std([ml_width(z[rng.integers(0, len(z), len(z))])[0] for _ in range(n)]))


def main():
    lines = []

    def say(s=''):
        print(s)
        lines.append(s)

    P = C.load_pairs()
    e2 = P['eplx1_e'] ** 2 + P['eplx2_e'] ** 2
    z = (P['plx1_e'] - P['plx2_e']) / np.sqrt(e2)
    s_pc = P['s_kau'] * 1000.0 / 206264.806
    depth = P['plx'] ** 2 * s_pc / 1000.0 / np.sqrt(e2)
    fp = np.sqrt((f_of_g(P['g1_e']) ** 2 * P['eplx1_e'] ** 2
                  + f_of_g(P['g2_e']) ** 2 * P['eplx2_e'] ** 2) / e2)
    gf = np.maximum(P['g1_e'], P['g2_e'])
    ruwe_ok = (P['ruwe1_d'] < 1.4) & (P['ruwe2_d'] < 1.4)
    base = (depth < 0.05) & ruwe_ok & np.isfinite(z)
    say('dr4_wx_noise_check.py: EDR3 parallax differences against the published calibration')
    say('UTC (clock): ' + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
    for p in ('calcs/dr4_wx_noise_check.py', 'calcs/dr4_wx_common.py'):
        say('sha256 ' + p + ' ' + hashlib.sha256(io.open(p, 'rb').read()).hexdigest())
    say('function: f(G) = %.2f exp[-(G - %.2f)^2 / %.2f^2] + %.3f + %.4f G + (%.5f) G^2'
        % (A, G0, B, P0, P1, P2))
    say('sample: depth ratio < 0.05, DR4 ruwe < 1.4 for both stars; median of z removed per set;')
    say('ours = width of a normal cut at |z| < 3 by maximum likelihood; published = rms over the')
    say('pairs of sqrt((f1^2 e1^2 + f2^2 e2^2)/(e1^2 + e2^2)); se = 300 resamples')
    say('pairs: all %d; depth ratio < 0.05: %d; and ruwe: %d' % (len(z), int((depth < 0.05).sum()),
                                                                int(base.sum())))
    say()
    say('%-34s %6s %7s %6s %9s %7s' % ('set', 'N', 'ours', 'se', 'published', 'diff'))
    verdict = None
    sets = [('theta > 5 arcsec', base & (P['theta_arcsec'] > 5)),
            ('theta > 4 arcsec', base & (P['theta_arcsec'] > 4)),
            ('theta 2-4 arcsec', base & (P['theta_arcsec'] > 2) & (P['theta_arcsec'] <= 4)),
            ('theta < 2 arcsec', base & (P['theta_arcsec'] <= 2))]
    for lo in range(9, 19):
        sets.append(('theta > 5, fainter G %d-%d' % (lo, lo + 1),
                     base & (P['theta_arcsec'] > 5) & (gf >= lo) & (gf < lo + 1)))
    for st in range(4):
        sets.append(('theta > 5, stratum %d (no ruwe cut)' % st,
                     (depth < 0.05) & np.isfinite(z) & (P['theta_arcsec'] > 5) & (P['stratum'] == st)))
    for name, m in sets:
        if m.sum() < 100:
            say('%-34s %6d   (fewer than 100 pairs)' % (name, int(m.sum())))
            continue
        zz = z[m] - np.median(z[m])
        w, n = ml_width(zz)
        se = boot(zz)
        pub = float(np.sqrt(np.mean(fp[m] ** 2)))
        say('%-34s %6d %7.3f %6.3f %9.3f %+7.3f' % (name, n, w, se, pub, w - pub))
        if name == 'theta > 4 arcsec':
            verdict = (w, pub)
    say()
    w, pub = verdict
    ok = abs(w - pub) <= PASS_MARK
    say('pass mark of the plan: pairs wider than 4 arcsec, |ours - published| <= %.2f: %.3f against %.3f -> %s'
        % (PASS_MARK, w, pub, 'PASS' if ok else 'FAIL'))
    if os.path.exists(OUT) and '--force' not in sys.argv:
        print('record exists, not overwritten: ' + OUT)
        return
    io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')
    print('written ' + OUT)


if __name__ == '__main__':
    main()
