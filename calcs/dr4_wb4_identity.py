# -*- coding: utf-8 -*-
"""
WB4, THE IDENTITY GATE of calcs/dr4_wb4_decide.py: in its identity mode (environment WB4_AS_WB3=1, every setting, grid,
table, hash list, seed and line WB3's, outputs data/dr4_wb4id_*) the copy must reproduce WB3's registered records, read
only. Modelled on calcs/dr4_wb3_identity.py (not changed).
  b1     data/dr4_wb4id_decide_b1_all.{txt,pkl} against data/dr4_wb3_decide_b1_all.{txt,pkl}: every line of the record
         equal after the normalisation below; in the .pkl the verdict, box, grown box, stops, best nodes, goodness of fit
         and every posterior array equal bit for bit (difference 0)
  ref <H> <r> <d> <work directory of the copy>: the copy's reference part of power mark 3 for one unit and direction
         (ref_h<H>_r<r>_d<d>.pkl) against WB3's stored part in data/dr4_wb3_decide_work_09d95b03f5fe4b92: every array of
         its data bit for bit, the same keys, the same check names and results, the same configuration SHA-256, and the
         identity fields equal except the b1 result's SHA-256 and the program's (which name other files)
  seeds  (no table read) the seed families of the program in both modes, from the program's own constants and
         functions (two subprocesses, one per mode): every seed base of WB4 = WB3's + 1,000,000,000; the identity
         mode's = WB3's registered values; no seed value of WB4 is one of WB3 (every family enumerated); every seed
         of WB4 inside 32 bits signed
Normalisation (the only differences allowed in record lines): clock stamps, run times, seconds counts ("in 202 s"),
64-hex hashes, and the names dr4_wb3_decide_ / dr4_wb4id_decide_.
Output: data/dr4_wb4_identity_<name>.txt (b1, ref, seeds; never overwritten). Exit 0 only when every check passes.
Run from the repository root: py -X utf8 calcs/dr4_wb4_identity.py b1 | ref 674 n 0 <work dir> | seeds
"""
import sys
import os
sys.dont_write_bytecode = True
import json
import pickle
import re
import subprocess
import numpy as np

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb4_identity.py')), 'run from the repository root'
LINES, CHK = [], []
WB3_WORK = 'data/dr4_wb3_decide_work_09d95b03f5fe4b92'
RAISE = 1_000_000_000
WB3_SEED = dict(mark2=20261220, mark3=20261221, boot=20261222, rates=1_020_261_223)   # calcs/dr4_wb3_decide.py L145, L249


def p(s=''):
    LINES.append(s)
    print(s, flush=True)


def chk(name, ok, txt):
    CHK.append((name, bool(ok)))
    p(f'CHECK {name}: {txt} -> {"PASS" if ok else "FAIL"}')


HEX = re.compile(r'\b[0-9a-f]{64}\b')


def norm(s):
    s = re.sub(r'\d{4}-\d\d-\d\d \d\d:\d\d:\d\d UTC', '<clock>', s)
    s = re.sub(r'run time \d+ s', 'run time <t> s', s)
    s = re.sub(r'in \d+ s\b', 'in <t> s', s)
    s = re.sub(r'; \d+ s\)', '; <t> s)', s)
    s = s.replace('dr4_wb4id_decide_', 'dr4_wb3_decide_').replace('dr4_wb4id_', 'dr4_wb3_')
    s = HEX.sub('<sha>', s)
    return s


def eq(a, b, path='', out=None):
    """deep equality, arrays bit for bit -> list of differing paths"""
    out = [] if out is None else out
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            out.append(f'{path}: keys {sorted(map(str, set(a) ^ set(b)))[:4]}')
        for k in set(a) & set(b):
            eq(a[k], b[k], f'{path}/{k}', out)
    elif isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if len(a) != len(b):
            out.append(f'{path}: length {len(a)} / {len(b)}')
        for i, (x, y) in enumerate(zip(a, b)):
            eq(x, y, f'{path}[{i}]', out)
    elif isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        a_, b_ = np.asarray(a), np.asarray(b)
        if a_.shape != b_.shape or a_.dtype != b_.dtype or not np.array_equal(a_, b_, equal_nan=a_.dtype.kind == 'f'):
            out.append(f'{path}: array differs')
    elif isinstance(a, float) and isinstance(b, float) and np.isnan(a) and np.isnan(b):
        pass
    elif a != b:
        out.append(f'{path}: {str(a)[:60]} / {str(b)[:60]}')
    return out


def narr(x):
    if isinstance(x, np.ndarray):
        return 1
    if isinstance(x, dict):
        return sum(narr(v) for v in x.values())
    if isinstance(x, (list, tuple)):
        return sum(narr(v) for v in x)
    return 0


def read(path):
    return open(path, encoding='utf-8').read().splitlines()


def b1():
    A, B = 'data/dr4_wb3_decide_b1_all', 'data/dr4_wb4id_decide_b1_all'
    la, lb = read(A + '.txt'), read(B + '.txt')
    na, nb = [norm(x) for x in la], [norm(x) for x in lb]
    diff = [(i, x, y) for i, (x, y) in enumerate(zip(na, nb)) if x != y]
    chk('b1-record-lines', len(la) == len(lb) and not diff,
        f'{len(la)} / {len(lb)} lines; differing after normalisation {len(diff)}' + (f'; first {diff[:2]}' if diff else ''))
    raw = [(i, x, y) for i, (x, y) in enumerate(zip(la, lb)) if x != y]
    p(f'  lines differing before normalisation: {len(raw)}; examples:')
    for i, x, y in raw[:6]:
        p(f'    line {i + 1}: WB3 {x[:160]!r}')
        p(f'    line {i + 1}: copy {y[:160]!r}')
    for key in ('B1:', 'f_c box ends', 'joint best node', 'EDGE CLAUSE'):
        sa = [x for x in la if key in x]
        sb = [x for x in lb if key in x]
        chk(f'b1-lines-{key.strip(":").replace(" ", "-")}', sa == sb and (sa or key == 'EDGE CLAUSE'),
            f'{len(sa)} lines of WB3 holding {key!r}, equal in the copy (verbatim): {sa == sb}')
    with open(A + '.pkl', 'rb') as f:
        RA = pickle.load(f)
    with open(B + '.pkl', 'rb') as f:
        RB = pickle.load(f)
    for k in ('verdict', 'box', 'grown', 'stops', 'stopped_by', 'units', 'ok', 'kind', 'gof', 'bestnode', 'b1_close_sha256', 'list_sha256'):
        d = eq(RA.get(k), RB.get(k), k)
        chk(f'b1-pkl-{k}', not d, f'{k}: ' + ('equal' if not d else f'{d[:3]}'))
    d = eq(RA['posterior'], RB['posterior'], 'posterior')
    chk('b1-pkl-posterior', not d and len(RA['posterior']) == 12,
        f'{len(RA["posterior"])} posteriors ({narr(RA["posterior"])} arrays): every array equal bit for bit (difference 0)'
        + (f'; {d[:3]}' if d else ''))
    d = eq(dict(RA['cfg']), dict(RB['cfg']), 'cfg')
    chk('b1-pkl-cfg', not d, 'the configuration dict stored with the result equal' + (f'; {d[:3]}' if d else ''))
    p(f'  WB3 verdict {RA["verdict"]}, copy verdict {RB["verdict"]}; box {RA["box"]} / {RB["box"]}')


def ref(h, r, d, work):
    fn = f'ref_h{h}_r{r}_d{d}.pkl'
    with open(os.path.join(WB3_WORK, fn), 'rb') as f:
        XA = pickle.load(f)
    with open(os.path.join(work, fn), 'rb') as f:
        XB = pickle.load(f)
    p(f'  WB3 {WB3_WORK}/{fn}; copy {work.replace(os.sep, "/")}/{fn}')
    chk('ref-keys', set(XA) == set(XB), f'top-level keys {sorted(XA)} / {sorted(XB)}')
    dd = eq(XA['data'], XB['data'], 'data')
    chk('ref-data', not dd and narr(XA['data']) > 0,
        f'{narr(XA["data"])} arrays of the reference part (T, Tq, T4, wdev per case; the counts of the mock skies): every '
        f'array equal bit for bit, same dtype and shape' + (f'; {dd[:3]}' if dd else ''))
    ia = {k: v for k, v in XA['ident'].items() if k not in ('b1', 'program')}
    ib = {k: v for k, v in XB['ident'].items() if k not in ('b1', 'program')}
    di = eq(ia, ib, 'ident')
    chk('ref-ident', not di, f'identity fields but b1 and program equal: {json.dumps(ia, default=str)[:300]}'
        + (f'; {di[:3]}' if di else ''))
    p(f'  b1 SHA-256 WB3 {XA["ident"].get("b1")} / copy {XB["ident"].get("b1")}; program WB3 {XA["ident"].get("program")} / '
      f'copy {XB["ident"].get("program")}')
    dc = eq(XA['checks'], XB['checks'], 'checks')
    chk('ref-checks', not dc, f'{len(XA["checks"])} checks (name, result) equal' + (f'; {dc[:3]}' if dc else ''))
    chk('ref-configuration', XA['configuration_sha256'] == XB['configuration_sha256'],
        f'configuration SHA-256 {XA["configuration_sha256"]} / {XB["configuration_sha256"]}')


SEED_PROBE = r'''
import json, sys, os
sys.argv = ['x']
sys.path.insert(0, 'calcs')
import dr4_wb4_decide as D
fam, sets = {}, {}
def iv(name, vals):
    vals = sorted(set(int(v) for v in vals))
    fam[name] = [vals[0], vals[-1]]
    sets[name] = vals
S = dict(D.SEED)
# every value seed_case(base, ih, r, ist, d, a, it) can take over ih < 2, r in n/0/1, ist < 10, d < 2, the three
# amplitudes, it < 100 (a superset of what the steps use), by the program's own function
adds = [D.seed_case(0, ih, r, ist, d, a, it) for ih in (0, 1) for r in ('n', '0', '1') for ist in range(10)
        for d in (0, 1) for a in (0.0, 1.0, 0.8) for it in range(100)]
for k in ('mark2', 'mark3'):
    for rep in (0, D.REPEAT_OFFSET):
        b = S[k] + rep
        iv(f'{k}{"-repeat" if rep else ""} reference and mock skies (seed_case)', [b + x for x in adds])
        iv(f'{k}{"-repeat" if rep else ""} goodness of fit (+GOF_OFFSET)', [b + D.GOF_OFFSET + x for x in adds])
iv('mark3 others (+OTHERS_OFFSET)', [S['mark3'] + D.OTHERS_OFFSET + x for x in adds])
iv('boot', [S['boot']])
seen = []
for which in D.RATES_ALL:
    for k in range(D.RATES_N[which]):
        m, b, refs, gofs = D.rates_seeds(which, k)
        seen += [m, m + 500] + list(refs) + list(gofs)
iv('rates (every mock, +500, reference and goodness-of-fit seed of rates_seeds)', seen)
print('JSON ' + json.dumps(dict(seed=S, fam=fam, sets=sets, nrates=len(seen), fpm=list(D.FPM_REAL), tag2=D.TAG2,
                                 list=os.path.relpath(D.TABLES_SHA_LIST, os.getcwd()).replace(os.sep, '/'),
                                 repeat=D.REPEAT_OFFSET, ss_base=S['mark3'])))
'''


def probe(identity):
    env = {k: v for k, v in os.environ.items() if not k.startswith(('WB1', 'WB2', 'WB3', 'WB4', 'T3', 'S4QG'))}
    if identity:
        env['WB4_AS_WB3'] = '1'
    pr = subprocess.run([sys.executable, '-X', 'utf8', '-c', SEED_PROBE], cwd=ROOT, capture_output=True, text=True,
                        encoding='utf-8', errors='replace', env=env)
    js = [l for l in pr.stdout.splitlines() if l.startswith('JSON ')]
    if pr.returncode != 0 or not js:
        p(f'  probe ({"identity" if identity else "WB4"}) failed: exit {pr.returncode}; {pr.stderr.strip()[-400:]}')
        return None
    return json.loads(js[-1][5:])


def seeds():
    A, B = probe(True), probe(False)
    chk('seeds-probe', A is not None and B is not None, 'the program imported in both modes')
    if A is None or B is None:
        return
    chk('seeds-identity-wb3', A['seed'] == WB3_SEED and A['tag2'] == 'wb4id' and len(A['fpm']) == 12
        and A['list'] == 'data/dr4_wb3_tables.sha256',
        f'identity mode: SEED {A["seed"]} (WB3: {WB3_SEED}), outputs dr4_{A["tag2"]}_*, {len(A["fpm"])} factors, list {A["list"]}')
    want = {k: v + RAISE for k, v in WB3_SEED.items()}
    chk('seeds-wb4-raised', B['seed'] == want and B['repeat'] == 500 and B['tag2'] == 'wb4' and len(B['fpm']) == 14
        and B['fpm'][-2:] == [23.1, 32.3] and B['list'] == 'data/dr4_wb4_tables.sha256',
        f'WB4 mode: SEED {B["seed"]} (WB3 + 1,000,000,000: {want}); repeat offset {B["repeat"]}; {len(B["fpm"])} factors '
        f'ending {B["fpm"][-3:]}; list {B["list"]}')
    p('  seed intervals (lowest, highest) per family:')
    for nm in A['fam']:
        p(f'    {nm}: WB3 {A["fam"][nm]}  WB4 {B["fam"][nm]}')
    meet = [(a, b) for a, ia in A['fam'].items() for b, ib in B['fam'].items() if ia[0] <= ib[1] and ib[0] <= ia[1]]
    p(f'  intervals (WB3, WB4) that meet: {meet if meet else "none"} (a meeting interval is not yet a shared seed)')
    sa = set().union(*[set(v) for v in A['sets'].values()])
    sb = set().union(*[set(v) for v in B['sets'].values()])
    common = sorted(sa & sb)
    chk('seeds-disjoint', not common, f'{len(sa):,} seed values of WB3 and {len(sb):,} of WB4 (every family above, '
        f'enumerated by the program\'s own seed_case and rates_seeds): ' + ('no value shared' if not common else
                                                                            f'{len(common)} shared, first {common[:5]}'))
    hi = max(v[1] for v in B['fam'].values())
    chk('seeds-32bit', hi < 2**31 - 1, f'the largest seed of WB4 {hi:,} below 2^31 - 1 = {2**31 - 1:,}')
    p(f'  the reach of power mark 3 seeds SeedSequence([base, 7, ih, d, amplitude code, k]): base WB3 {A["ss_base"]} / '
      f'WB4 {B["ss_base"]} (repeat + {B["repeat"]}); other entropy, other streams')
    p(f'  rates seeds enumerated: WB3 {A["nrates"]}, WB4 {B["nrates"]}')


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else ''
    if mode == 'b1' and len(sys.argv) == 2:
        name = 'b1'
        b1()
    elif mode == 'ref' and len(sys.argv) == 6:
        name = 'ref'
        ref(int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5])
    elif mode == 'seeds' and len(sys.argv) == 2:
        name = 'seeds'
        seeds()
    else:
        sys.exit('usage: py -X utf8 calcs/dr4_wb4_identity.py b1 | ref <H> <r> <d> <work directory> | seeds')
    n = sum(ok for _, ok in CHK)
    p(f'checks: {n} of {len(CHK)} PASS')
    p(f'IDENTITY {name}: {"PASS" if CHK and n == len(CHK) else "FAIL"}')
    path = f'data/dr4_wb4_identity_{name}.txt'
    if os.path.exists(path):
        sys.exit(f'{path} exists; nothing is overwritten')
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    sys.exit(0 if CHK and n == len(CHK) else 1)


if __name__ == '__main__':
    main()
