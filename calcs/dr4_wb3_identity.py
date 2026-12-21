# -*- coding: utf-8 -*-
"""
WB3, THE IDENTITY GATE of calcs/dr4_wb3_decide.py: in its identity mode (environment WB3_AS_WB2=1, every setting, grid,
tag, seed and line WB2's, outputs data/dr4_wb3id_*) the copy must reproduce WB2's registered records, read only:
  b1     data/dr4_wb3id_decide_b1_all.{txt,pkl} against data/dr4_wb2_decide_b1_all.{txt,pkl}: every line of the record
         equal after the normalisation below; in the .pkl the verdict, box, grown box, stops, best nodes, goodness of fit
         and every posterior array equal bit for bit (difference 0)
  rates <truth> <k0> <k1> <work directory of the copy>: the copy's part files of that range against the part of WB2 that
         holds them (data/dr4_wb2_decide_rates_work_265584df5169e7bf/rates_<truth>_<a>_<b>.pkl and its record
         data/dr4_wb2_decide_rates_<truth>_<a>_<b>.txt): every sky's stored result (status, clauses, T, word, side word,
         letters, truth, goodness of fit) equal, and every line of the record naming a sky of the range equal after
         normalisation.
Normalisation (the only differences allowed): clock stamps, run times, seconds counts ("in 202 s"), the program's
SHA-256, the result's SHA-256 and the names dr4_wb2_decide_ / dr4_wb3id_decide_ / the configuration lines.
Output: data/dr4_wb3_identity_<name>.txt (never overwritten). Exit 0 only when every check passes.
"""
import sys
import os
sys.dont_write_bytecode = True
import pickle
import re
import numpy as np

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb3_identity.py')), 'run from the repository root'
LINES, CHK = [], []
WB2_WORK = 'data/dr4_wb2_decide_rates_work_265584df5169e7bf'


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
    s = s.replace('dr4_wb3id_decide_', 'dr4_wb2_decide_').replace('dr4_wb3id_', 'dr4_wb2_')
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
        if a_.shape != b_.shape or not np.array_equal(a_, b_, equal_nan=a_.dtype.kind == 'f'):
            out.append(f'{path}: array differs')
    elif isinstance(a, float) and isinstance(b, float) and np.isnan(a) and np.isnan(b):
        pass
    elif a != b:
        out.append(f'{path}: {str(a)[:60]} / {str(b)[:60]}')
    return out


def read(path):
    return open(path, encoding='utf-8').read().splitlines()


def b1():
    A, B = 'data/dr4_wb2_decide_b1_all', 'data/dr4_wb3id_decide_b1_all'
    la, lb = read(A + '.txt'), read(B + '.txt')
    na, nb = [norm(x) for x in la], [norm(x) for x in lb]
    diff = [(i, x, y) for i, (x, y) in enumerate(zip(na, nb)) if x != y]
    chk('b1-record-lines', len(la) == len(lb) and not diff,
        f'{len(la)} / {len(lb)} lines; differing after normalisation {len(diff)}' + (f'; first {diff[:2]}' if diff else ''))
    raw = [(i, x, y) for i, (x, y) in enumerate(zip(la, lb)) if x != y]
    p(f'  lines differing before normalisation: {len(raw)}; examples:')
    for i, x, y in raw[:6]:
        p(f'    line {i + 1}: WB2 {x[:160]!r}')
        p(f'    line {i + 1}: copy {y[:160]!r}')
    for key in ('B1:', 'f_c box ends', 'joint best node', 'EDGE CLAUSE'):
        sa = [x for x in la if key in x]
        sb = [x for x in lb if key in x]
        chk(f'b1-lines-{key.strip(":").replace(" ", "-")}', sa == sb and (sa or key == 'EDGE CLAUSE'),
            f'{len(sa)} lines of WB2 holding {key!r}, equal in the copy (verbatim): {sa == sb}')
    with open(A + '.pkl', 'rb') as f:
        RA = pickle.load(f)
    with open(B + '.pkl', 'rb') as f:
        RB = pickle.load(f)
    for k in ('verdict', 'box', 'grown', 'stops', 'stopped_by', 'units', 'ok', 'kind', 'gof', 'bestnode', 'b1_close_sha256', 'list_sha256'):
        d = eq(RA.get(k), RB.get(k), k)
        chk(f'b1-pkl-{k}', not d, f'{k}: ' + ('equal' if not d else f'{d[:3]}'))
    d = eq(RA['posterior'], RB['posterior'], 'posterior')
    def narr(x):
        if isinstance(x, np.ndarray):
            return 1
        if isinstance(x, dict):
            return sum(narr(v) for v in x.values())
        if isinstance(x, (list, tuple)):
            return sum(narr(v) for v in x)
        return 0
    nar = narr(RA['posterior'])
    chk('b1-pkl-posterior', not d, f'{len(RA["posterior"])} posteriors ({nar} arrays): every array equal bit for bit (difference 0)'
        + (f'; {d[:3]}' if d else ''))
    ca, cb = dict(RA['cfg']), dict(RB['cfg'])
    d = eq(ca, cb, 'cfg')
    chk('b1-pkl-cfg', not d, 'the configuration dict stored with the result equal' + (f'; {d[:3]}' if d else ''))
    p(f'  WB2 verdict {RA["verdict"]}, copy verdict {RB["verdict"]}; box {RA["box"]} / {RB["box"]}')


def rates(which, k0, k1, work):
    parts = [f for f in os.listdir(WB2_WORK) if re.fullmatch(rf'rates_{re.escape(which)}_(\d+)_(\d+)\.pkl', f)]
    src = None
    for f in parts:
        a, b = map(int, re.fullmatch(rf'rates_{re.escape(which)}_(\d+)_(\d+)\.pkl', f).groups())
        if a <= k0 and k1 <= b:
            src = (f, a, b)
    if src is None:
        sys.exit(f'no part of WB2 holds {which} {k0}-{k1}')
    f, a, b = src
    with open(os.path.join(WB2_WORK, f), 'rb') as fi:
        XA = pickle.load(fi)
    resA = {r['k']: r for r in XA['res']}
    resB = {}
    for fn in sorted(os.listdir(work)):
        m = re.fullmatch(rf'rates_{re.escape(which)}_(\d+)_(\d+)\.pkl', fn)
        if m:
            with open(os.path.join(work, fn), 'rb') as fi:
                x = pickle.load(fi)
            for r in x['res']:
                resB[r['k']] = r
    ks = list(range(k0, k1))
    chk('rates-skies-present', all(k in resB for k in ks), f'the copy holds skies {sorted(resB)} of {which}; needed {k0}-{k1 - 1}')
    nd = 0
    for k in ks:
        if k not in resB:
            continue
        d = eq(resA[k], resB[k], f'sky {k}')
        nd += bool(d)
        ra, rb = resA[k], resB[k]
        p(f'  sky {k}: WB2 status {ra["status"]} word {ra["word"]} T {ra["T"]} | copy status {rb["status"]} word {rb["word"]} '
          f'T {rb["T"]}' + (f'  DIFF {d[:2]}' if d else ''))
    chk('rates-results', nd == 0, f'{len(ks)} skies: stored result (truth, status, clauses, T, word, side word, letters, '
        f'goodness of fit) equal in {len(ks) - nd}')
    # record lines naming a sky of the range
    rec_a = read(f'data/dr4_wb2_decide_rates_{which}_{a}_{b}.txt')
    pat = re.compile(rf'(rates {re.escape(which)} sky (\d+)\b|rates-draw-{re.escape(which)}-(\d+) )')
    rec_b = []
    for fn in sorted(os.listdir('data')):
        m = re.fullmatch(rf'dr4_wb3id_decide_rates_{re.escape(which)}_(\d+)_(\d+)\.txt', fn)
        if m:
            rec_b += read(os.path.join('data', fn))

    def sky_lines(L):
        o = {}
        for x in L:
            m = pat.search(x)
            if m:
                k = int(m.group(2) or m.group(3))
                if k0 <= k < k1:
                    o.setdefault(k, []).append(norm(x))
        return o
    sa, sb = sky_lines(rec_a), sky_lines(rec_b)
    bad = [k for k in ks if sa.get(k) != sb.get(k)]
    chk('rates-record-lines', not bad and sum(len(v) for v in sa.values()) > 0,
        f'{sum(len(v) for v in sa.values())} lines of WB2\'s record name a sky of the range; equal in the copy\'s records for '
        f'{len(ks) - len(bad)} of {len(ks)} skies' + (f'; differ {bad[:5]}' if bad else ''))
    for k in bad[:3]:
        p(f'    sky {k} WB2: {sa.get(k)}')
        p(f'    sky {k} copy: {sb.get(k)}')


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else ''
    if mode == 'b1':
        name = 'b1'
        b1()
    elif mode == 'rates' and len(sys.argv) == 6:
        which, k0, k1, work = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
        name = f'rates_{which}_{k0}_{k1}'
        rates(which, k0, k1, work)
    else:
        sys.exit('usage: py -X utf8 calcs/dr4_wb3_identity.py b1 | rates <truth> <k0> <k1> <work directory>')
    n = sum(ok for _, ok in CHK)
    p(f'checks: {n} of {len(CHK)} PASS')
    p(f'IDENTITY {name}: {"PASS" if CHK and n == len(CHK) else "FAIL"}')
    path = f'data/dr4_wb3_identity_{name}.txt'
    if os.path.exists(path):
        sys.exit(f'{path} exists; nothing is overwritten')
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    sys.exit(0 if CHK and n == len(CHK) else 1)


if __name__ == '__main__':
    main()
