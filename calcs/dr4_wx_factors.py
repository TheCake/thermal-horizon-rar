"""The inputs that step R of DR4-OPEN-READ.md takes from step N.

1. The noise factor per pair: the N-b width (DR4 parallax differences over their formal
   errors, robust width, depth ratio below 0.3) of the pair's angular-separation slice,
   measured on the clean strata (0 and 1) without pairs that carry a companion flag.
2. The factor on the EDR3 errors of the selection step: the N-a width of the slice in the
   same sample (root mean square of the widths along and across the separation).
3. A list of pairs whose relative proper motion changed between the two releases by more
   than a normal vector does in 0.27 per cent of cases (chi-square of D with covariance
   C_E - C_D above 11.83, two components): a variant of step R leaves them out.

    py -X utf8 calcs/dr4_wx_factors.py <pull directory>
        -> data/dr4_wx_factors.txt (record), data/dr4_wx_factors_kke.txt (two lines of five
           numbers: k, kE), data/dr4_wx_dflag_pairs.txt (pair ids)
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
import dr4_wx_noise as N    # noqa: E402

TH_EDGES = (0.0, 2.0, 4.0, 10.0, 30.0, np.inf)
CHI2_3SIG_2D = 11.829          # P(chi2_2 > x) = 0.0027
OUT, OUT_K, OUT_D = 'data/dr4_wx_factors.txt', 'data/dr4_wx_factors_kke.txt', 'data/dr4_wx_dflag_pairs.txt'


def main(argv):
    if len(argv) < 2:
        raise SystemExit('usage: dr4_wx_factors.py <pull directory> [--force]')
    for p in (OUT, OUT_K, OUT_D):
        if os.path.exists(p) and '--force' not in argv:
            raise SystemExit('record exists, not overwritten: ' + p)
    lines = []

    def say(s=''):
        print(s)
        lines.append(s)

    P = WX.load_pairs()
    say('dr4_wx_factors.py: the inputs of step R from step N')
    say('UTC (clock): ' + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
    pull = os.path.join(argv[1], 'pull.csv').replace(os.sep, '/')
    for p in ('calcs/dr4_wx_factors.py', 'calcs/dr4_wx_noise.py', 'calcs/dr4_wx_common.py', pull):
        say('sha256 ' + p + ' ' + hashlib.sha256(io.open(p, 'rb').read()).hexdigest())

    # N-a components
    rd = np.stack([P['pmra1_d'] - P['pmra2_d'], P['pmdec1_d'] - P['pmdec2_d']], 1)
    re = np.stack([P['pmra1_e'] - P['pmra2_e'], P['pmdec1_e'] - P['pmdec2_e']], 1)
    Dv = rd - re
    W = WX.pm_cov(P, 'e') - WX.pm_cov(P, 'd')
    Z, pd = N.na_components(Dv, W, P['pa_deg'])          # z1, z2, par, perp
    chi2 = Z[0] ** 2 + Z[1] ** 2
    CD, CE = WX.pm_cov(P, 'd'), WX.pm_cov(P, 'e')
    rvar = (CD[:, 0, 0] + CD[:, 1, 1]) / (CE[:, 0, 0] + CE[:, 1, 1])
    say('r = variance of the relative proper motion in DR4 over that in EDR3 (traces): median %.3f, '
        '16th to 84th percentile %.3f to %.3f (all pairs)' % (np.median(rvar), np.percentile(rvar, 16),
                                                               np.percentile(rvar, 84)))

    # N-b z
    U = N.read_pull_csv(pull)
    key = {(int(s), int(i)): j for j, (s, i) in enumerate(zip(U['star'], U['source_id']))}
    J = {}
    for c in '12':
        st = 2 * P['pair'] + (0 if c == '1' else 1)
        J[c] = np.array([key.get((int(a), int(b)), -1) for a, b in zip(st, P['source_id%s_d' % c])])

    def g(nm, c):
        return np.where(J[c] >= 0, U[nm][np.maximum(J[c], 0)], np.nan)
    e1, e2 = g('parallax_error', '1'), g('parallax_error', '2')
    zb = (g('parallax', '1') - g('parallax', '2')) / np.sqrt(e1 ** 2 + e2 ** 2)
    r = N.depth_ratio(P['plx'], P['s_kau'], e1, e2)

    clean = (P['stratum'] <= 1) & ~P['flag_comp']
    th = P['theta_arcsec']
    say()
    say('sample: strata 0 and 1, no companion flag; %d pairs' % int(clean.sum()))
    say('%-18s %6s %8s %6s | %6s %7s %7s %7s' % ('theta (arcsec)', 'N', 'k (N-b)', 'se', 'N', 'par', 'perp', 'kE'))
    ks, kes = [], []
    for lo, hi in zip(TH_EDGES[:-1], TH_EDGES[1:]):
        m = clean & (th >= lo) & (th < hi)
        mb = m & (r < 0.3) & np.isfinite(zb)
        sb = N.widths(zb[None, mb])
        ma = m & pd
        sa = N.widths(Z[2:4][:, ma])
        ke = float(np.sqrt(np.mean(sa['w'] ** 2)))
        ks.append(float(sb['w'][0]))
        kes.append(ke)
        say('%-18s %6d %8.3f %6.3f | %6d %7.3f %7.3f %7.3f'
            % ('%g-%g' % (lo, hi), sb['n'], sb['w'][0], sb['se'][0], sa['n'], sa['w'][0], sa['w'][1], ke))
    say()
    say('k  (DR4 factor per slice):  ' + ' '.join('%.3f' % x for x in ks))
    say('kE (EDR3 factor per slice): ' + ' '.join('%.3f' % x for x in kes))

    flag = pd & (chi2 > CHI2_3SIG_2D)
    say()
    say('pairs with chi-square of D above %.3f: %d of %d with a positive definite covariance (%d without one are not listed)'
        % (CHI2_3SIG_2D, int(flag.sum()), int(pd.sum()), int((~pd).sum())))
    say('share per stratum and separation bin (listed / evaluable):')
    for st in range(4):
        row = []
        for b in range(4):
            m = (P['stratum'] == st) & (P['sbin'] == b) & pd
            row.append('%5d/%-5d (%.3f)' % (int((flag & m).sum()), int(m.sum()), (flag & m).sum() / max(1, m.sum())))
        say('  stratum %d: ' % st + '  '.join(row))
    main_s = clean & (th > 4)
    say('in the main sample of step R (clean strata, theta > 4, no companion flag): %d of %d'
        % (int((flag & main_s).sum()), int(main_s.sum())))
    say('overlap with the companion flags of DR4: %d of the %d listed pairs carry one' % (int((flag & P['flag_comp']).sum()), int(flag.sum())))

    io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')
    io.open(OUT_K, 'w', encoding='utf-8', newline='\n').write(
        ' '.join('%.3f' % x for x in ks) + '\n' + ' '.join('%.3f' % x for x in kes) + '\n')
    io.open(OUT_D, 'w', encoding='utf-8', newline='\n').write(
        '# pair ids with chi-square of D above %.3f (dr4_wx_factors.py)\n' % CHI2_3SIG_2D
        + '\n'.join(str(int(x)) for x in P['pair'][flag]) + '\n')
    print('written', OUT, OUT_K, OUT_D)


if __name__ == '__main__':
    main(sys.argv)
