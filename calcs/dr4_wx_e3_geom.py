"""WX looks, step X, a check on simulated pairs only: how much of the Newtonian
ratio of medians (6-30 kAU over 0.2-2 kAU) comes from the two geometric terms
that the data hold (the depth term, and the radial-velocity term of pairs
without a radial velocity).

The ladder X3 of calcs/dr4_wx_e3.py (mode mock) starts from "thermal
eccentricities, no noise, no cut", which still holds both terms. This script
runs the same ladder a second time with both terms switched off in the pair
properties (mean tangential velocity set to zero, so the depth term vanishes;
every pair treated as having a radial velocity with a zero perspective term),
and prints the two runs side by side. No sky velocity is read: the pair dict is
loaded without velocities, exactly as mode mock does.

Usage: py -X utf8 calcs/dr4_wx_e3_geom.py        -> data/dr4_wx_e3_geom.txt
"""
import argparse
import datetime
import io
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import dr4_wx_e3 as E3     # noqa: E402  (asserts the hashes of the two imported programs)

OUT = os.path.join(HERE, '..', 'data', 'dr4_wx_e3_geom.txt')
# index per bin fitted on each sample's own DR4 angles (data/dr4_wx_e3_sky_p1.txt, "X3 below uses"),
# and step E of the WB5 main sample (data/dr4_wx_sky.txt)
ALPHAS = {'p1': {'main': [1.5, 2.1, 1.3, 0.6], 'q123': [1.6, 2.0, 1.2, 0.7], 'all': [1.4, 1.8, 1.2, 0.7]},
          'wb5': None}
STEPS = ('(i) index 1.0, noise ~0, no cut', '(ii) index per bin, noise ~0, no cut', '(iv) + cut, DR4 noise',
         '(iv) + cut, EDR3 measured')


def geometry_off(P):
    Q = dict(P)
    n = len(Q['pair'])
    Q['vtan_ra'] = np.zeros(n)
    Q['vtan_dec'] = np.zeros(n)
    Q['has_rv'] = np.ones(n, dtype=Q['has_rv'].dtype)
    Q['pmcor'] = np.zeros(n)
    return Q


def main():
    lines = []

    def log(s=''):
        lines.append(s)
        print(s, flush=True)
    log('dr4_wx_e3_geom.py; started ' + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
        + ' (UTC, from the clock)')
    log('simulated pairs only; no sky velocity is loaded')
    res = {}
    for loader in ('p1', 'wb5'):
        args = argparse.Namespace(loader=loader, alpha=None, kfile=os.path.join('data', 'dr4_wx_factors_kke.txt'), K=200)
        P, src, _ = E3.load(loader, keep_velocities=False)
        for tag, PP in (('geometry on', P), ('geometry off', geometry_off(P))):
            log('')
            log(f'===== loader {loader}, {tag} =====')
            res[(loader, tag)] = E3.mock(args, log, P=dict(PP), src=src + ' [' + tag + ']', alphas=ALPHAS[loader])
    log('')
    log('SUMMARY: ratio of medians 6-30 kAU over 0.2-2 kAU of a Newtonian sky; on - off = the two geometric terms')
    for loader in ('p1', 'wb5'):
        on, off = res[(loader, 'geometry on')], res[(loader, 'geometry off')]
        for sname in on:
            for st in STEPS:
                if st in on[sname] and st in off[sname]:
                    a, b = on[sname][st][2], off[sname][st][2]
                    log(f'  {loader:4s} {sname:6s} {st:40s} on {a:.4f}  off {b:.4f}  on - off {a - b:+.4f}')
    log('')
    off_i = [res[(ld, 'geometry off')][s]['(i) index 1.0, noise ~0, no cut'][2] for ld in ('p1', 'wb5')
             for s in res[(ld, 'geometry off')]]
    ok = all(abs(x - 1.0) <= 0.005 for x in off_i)
    log(f'CHECK (pass mark fixed in the script): with geometry off, thermal eccentricities, no noise and no cut the ratio is 1 '
        f'within 0.005 in every sample (the reference is scale-free): values {[round(float(x), 4) for x in off_i]} -> '
        + ('PASS' if ok else 'FAILED'))
    log('finished ' + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
    io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
