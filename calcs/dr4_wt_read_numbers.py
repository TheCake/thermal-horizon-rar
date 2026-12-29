# Numbers of the draft of the outcome (look on tables built at shares 0.05, 0 and 0.15).
# Reads text records only: data/dr4_wt_read.txt, data/dr4_wt_build_hashes.txt, data/dr4_ws_full.txt,
# data/dr4_ws_low.txt, data/dr4_ws_sens.txt, data/dr4_wt_read_gates.txt, data/dr4_wt_read_plan_public.txt and the plan in DR4-WB5-LOOK.md. No table is opened,
# no program of the look is imported. Run: py -X utf8 outcome_numbers.py REPOSITORY_FOLDER > outcome_numbers.txt
import hashlib, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = sys.argv[1] if len(sys.argv) > 1 else '.'
RD = ['H0 674 A->B', 'H0 674 B->A', 'H0 730 A->B', 'H0 730 B->A']
TSG = ('T', 'S', 'G')
SH = ['0.15', '0.05', '0']
LINE_D = 5.0
STATED = {('0.05', 1): 2.2, ('0.05', 2): 3.0, ('0', 1): 8.0, ('0', 2): 8.0}   # the lines fixed in the plan
FAILS, USED = [], set()


def text(p):
    with open(os.path.join(REPO, p), encoding='utf-8') as f:
        return f.read()


def check(ok, what):
    print(f"  {'PASS' if ok else 'FAIL'}  {what}")
    if not ok:
        FAILS.append(what)


def use(label, vals, where):
    """print numbers as the draft writes them, with the line(s) of the record; keep them for the check of the draft"""
    vals = vals if isinstance(vals, (list, tuple)) else [vals]
    USED.update(re.findall(r'\d+(?:\.\d+)?', ' '.join(vals)))
    print(f"  {label}: {'  '.join(vals)}   [{where}]")


NUM = r'([+-]?\d+\.\d+)'
STAT = re.compile(r'^\s+(H0 \d+ [AB]->[AB]): T ' + NUM + '; S ' + NUM + r'; G \(two nodes\) ' + NUM +
                  r'(?:; G \(all nodes\) ' + NUM + r')?; ln Z Newton ' + NUM + ', law ' + NUM)


def parse(L):
    """blocks of the record: title, rows by reading, best nodes, d, short, c, the printed line on the thresholds"""
    B, cur, part = [], None, None
    for n, s in enumerate(L, 1):
        if re.match(r'^(E[1-5] |F[1-4] |L[1-4] )', s):
            cur = dict(title=s, n=n, full={}, short={}, best={}, d={}, c={1: {}, 2: {}}, met=None, metall=None)
            B.append(cur)
            part = 'full'
        elif s and not s.startswith(' '):
            cur = None
        if cur is None:
            continue
        if s.startswith('  short:'):
            part = 'short'
        m = re.match(r'^  c([12]) = ', s)
        if m:
            part = int(m[1])
        m = STAT.match(s)
        if m and part in ('full', 'short'):
            r = m[1]
            cur[part][r] = dict(T=float(m[2]), S=float(m[3]), G=float(m[4]), Ga=float(m[5]) if m[5] else None,
                                N=float(m[6]), L=float(m[7]), n=n)
            last = r
        m = re.match(r'^\s+best (Newton|law): (.*)', s)
        if m:
            cur['best'][part, last, m[1]] = (m[2], n)
        m = re.match(r'^    d = ' + NUM, s)
        if m:
            cur['d'][last] = (float(m[1]), n)
        m = re.match(r'^    (H0 \d+ [AB]->[AB]): T ' + NUM + '; S ' + NUM + '; G ' + NUM + r' \(continued T ' + NUM +
                     ', S ' + NUM + ', G ' + NUM, s)
        if m and part in (1, 2):
            cur['c'][part][m[1]] = dict(T=float(m[2]), S=float(m[3]), G=float(m[4]), cT=float(m[5]), cS=float(m[6]),
                                        cG=float(m[7]), n=n)
        if s.startswith('  thresholds (T'):
            cur['met'] = (s.rstrip().endswith('yes'), n)
        if s.startswith('  thresholds with G of all'):
            cur['metall'] = (s.rstrip().endswith('yes'), n)
    return B


def misses(v, g='G'):
    return [f'{k} {v[k2]:.4f}' for k, k2, bad in (('T', 'T', not v['T'] <= -10), ('S', 'S', not v['S'] < 0),
                                                   (g, g, not v[g] <= -5)) if bad]


REC = text('data/dr4_wt_read.txt')
L = REC.splitlines()
B = parse(L)
E1 = {s: next(b for b in B if b['title'].startswith(f'E1 share {s} ')) for s in SH}
E = {k: [b for b in B if b['title'].startswith(k + ' ')] for k in ('E1', 'E2', 'E3', 'E4', 'E5')}


def at(pat, start=1):
    return next(n for n, s in enumerate(L, 1) if n >= start and re.search(pat, s))


f4 = lambda x: f'{x:.4f}'
p4 = lambda x: f'{x:+.4f}'
rng = lambda ns: f'line {ns[0]}' if len(ns) == 1 else 'lines ' + ', '.join(map(str, ns))

print('NUMBERS OF THE OUTCOME DRAFT, from data/dr4_wt_read.txt unless another file is named')
print('SHA-256 of the record', hashlib.sha256(open(os.path.join(REPO, 'data/dr4_wt_read.txt'), 'rb').read()).hexdigest())
print('readings, in the order of the record:', '; '.join(RD))

print('\n0. MAY THE RECORD BE READ')
nl = [n for n, s in enumerate(L, 1) if s.strip()][-1]
check(any(s == 'VALUES COMPUTED ON THE NEW TABLES FOLLOW' for s in L), 'marker VALUES COMPUTED ON THE NEW TABLES FOLLOW')
check(L[nl - 1] == 'END OF THE RECORD', f'the last line (line {nl}) is END OF THE RECORD')
check([len(E[k]) for k in ('E1', 'E2', 'E3', 'E4', 'E5')] == [3, 20, 2, 1, 3], 'blocks E1 to E5: 3, 20, 2, 1, 3')
check(all(set(b['full']) == set(RD) for b in B), 'four readings in every block')
n = at('IDENTITY at 0.15')
check('PASS' in L[n - 1], f'identity at 0.15 [line {n}]: ' + L[n - 1].strip())
use('identity, largest difference', re.search(r'difference (\S+),', L[n - 1])[1], f'line {n}')
low = text('data/dr4_ws_low.txt').splitlines()
w = 0.
for r in RD:
    m = next(re.search('T ' + NUM + '; S ' + NUM + '; G ' + NUM, s) for s in low if f'share 0.15 {r}: T' in s)
    w = max([w] + [abs(E1['0.15']['short'][r][k] - float(m[i + 1])) for i, k in enumerate(TSG)])
check(w < 1e-9, f'the same identity from printed decimals: short cut at 0.15 against data/dr4_ws_low.txt lines 21 to 24, largest {w:.1e}')

print('\n1. THE 72 TABLE FILES AGAINST data/dr4_wt_build_hashes.txt')
rec = {m[1]: (int(m[2]), m[3]) for s in L for m in [re.match(r'^    (stage9i\S+) (\d+) bytes SHA-256 ([0-9a-f]{64})$', s)] if m}
pub = {m[1]: (int(m[2]), m[3]) for s in text('data/dr4_wt_build_hashes.txt').splitlines()
       for m in [re.match(r'^\d\d\s+\S+\s+(\S+\.np[yz])\s+(\d+)\s+([0-9a-f]{64})$', s)] if m}
check(len(rec) == 72 and len(pub) == 72, f'files listed: record {len(rec)}, published list {len(pub)}')
check(set(rec) == set(pub), 'the same file names in both')
check(all(rec[k] == pub.get(k) for k in rec), f'bytes and SHA-256 equal: {sum(rec[k] == pub.get(k) for k in rec)} of {len(rec)}')

print('\n2. RUN, GATES')
n = at('^started')
use('started', L[n - 1].split('started ')[1], f'line {n}')
n = at('^elapsed')
use('finished', re.search('finished (.*)', L[n - 1])[1], f'line {n}')
pn = text('data/dr4_wt_read_plan_public.txt')
print('  plan public (data/dr4_wt_read_plan_public.txt):', re.search(r'git record: ([^)]*)', pn)[1], '/', re.search(r'at (\S+ \S+ UTC) \(clock', pn)[1])
m = re.search(r'calcs/dr4_wt_read.py SHA-256 ([0-9a-f]{64})', REC)
look = text('DR4-WB5-LOOK.md')
plan = ' '.join(look[look.index('## Dated addition, 2026-12-29, 12:10 UTC'):].split())
check(m[1] in plan, 'the program of the record is the program named in the plan, by SHA-256')
for g in ('g1', 'g2'):
    n = at(f'^GATE {g}: (PASS|FAIL)')
    check('PASS' in L[n - 1], f'line {n}: {L[n - 1]}')
gt = text('data/dr4_wt_read_gates.txt')
check(gt.rstrip().endswith('RESULT: PASS') and all(f'{g} PASS' in gt for g in ('g1', 'g2', 'g3', 'g4', 'g5', 'g6', 'g7', 'g8', 'g9')),
      'data/dr4_wt_read_gates.txt: nine gates PASS')

print('\n3. E1, THE THREE SHARES THAT ARE READ')
for s in SH:
    b = E1[s]
    print(f' share {s} (T, S, G, d)')
    for r in RD:
        v = b['full'][r]
        use(r, [f4(v[k]) for k in TSG] + [p4(b['d'][r][0])], f"lines {v['n']}, {b['d'][r][1]}")
    w = max(abs(b['full'][r]['T'] - b['short'][r]['T'] - b['d'][r][0]) for r in RD)
    check(w < 1.6e-4, f'share {s}: d equals T(full) minus T(short) from the printed decimals, largest difference {w:.1e}')
for s in SH[1:]:
    b = E1[s]
    print(f' share {s}, the short cut: T; c1 for T, S, G; c2 for T, S, G')
    for r in RD:
        use(r, [f4(b['short'][r]['T'])] + [p4(b['c'][f][r][k]) for f in (1, 2) for k in TSG],
            f"lines {b['short'][r]['n']}, {b['c'][1][r]['n']}, {b['c'][2][r]['n']}")
    w = max(abs(b['short'][r][k] - b['c'][f][r]['c' + k] - b['c'][f][r][k]) for r in RD for f in (1, 2) for k in TSG)
    check(w < 1.6e-4, f'share {s}: c equals built minus continued from the printed decimals, largest difference {w:.1e}')
    w = 0.
    LB = parse(low)
    for f in (1, 2):
        lb = next(x for x in LB if x['title'].startswith(f'L1 share {s} ') and x['title'].endswith(f'form {f}'))
        w = max([w] + [abs(lb['full'][r][k] - b['c'][f][r]['c' + k]) for r in RD for k in TSG])
    check(w < 1e-9, f'share {s}: the continued values are those of data/dr4_ws_low.txt, largest difference {w:.1e}')

print('\n4. THE FIXED SENTENCES: the rule applied to the parsed numbers, against the sentence printed')
start = at('^THE SENTENCES FIXED')
printed = [(n, s.strip()) for n, s in enumerate(L, 1) if n > start and re.match(r'^  [123]\. ', s)]
OUT = []
for s in SH:
    bad = [f'{r} {x}' for r in RD for x in misses(E1[s]['full'][r])]
    OUT.append(f'1. with tables built on the grid of the read, the three numbers of the rule stay beyond their thresholds at a share of {s}'
               if not bad else f'1. with tables built on the grid of the read, the three numbers of the rule do not all stay beyond their thresholds at a share of {s}')
for s in SH:
    d = max(abs(E1[s]['d'][r][0]) for r in RD)
    OUT.append(f'2. the end of the shorter grid at 1.4 is not what carried the numbers at a share of {s}' if d <= LINE_D
               else f'2. the end of the shorter grid moved T by up to {d:.4f} at a share of {s}')
for s in SH[1:]:
    for f in (1, 2):
        c = {r: E1[s]['c'][f][r]['T'] for r in RD}
        w = max(map(abs, c.values()))
        OUT.append(f'3. the continued tables gave T within their stated error at a share of {s} (form {f})' if w <= STATED[s, f]
                   else f'3. the continued tables were off by up to {w:.4f} at a share of {s} (form {f}), more than their stated error of '
                   f'{STATED[s, f]:.1f}: ' + '; '.join(f'{r} {c[r]:+.4f}' for r in RD))
check(len(printed) == len(OUT) == 10, f'{len(printed)} sentences printed, {len(OUT)} given by the rules')
for (n, a), b in zip(printed, OUT):
    check(a == b, f'line {n}: {b}')
for q in ('with tables built on the grid of the read, the three numbers of the rule stay beyond their thresholds at a share of s',
          'the end of the shorter grid at 1.4 is not what carried the numbers at a share of s',
          'the continued tables gave T within their stated error at a share of s (form f)',
          'the continued tables were off by up to [the largest size of c] at a share of s (form f), more than their stated error of [it]',
          '2.2 for form 1 and 3.0 for form 2 at 0.05; 8.0 for both at 0'):
    check(q in plan, 'wording in the plan: ' + q)
USED.update(['2.2', '3.0', '8.0'])

print('\n5. LARGEST SIZES OF d AND c')
for s in SH:
    d = {r: E1[s]['d'][r][0] for r in RD}
    use(f'share {s}: d, largest size; readings toward zero (d above 0)', [f'{max(map(abs, d.values())):.4f}', str(sum(x > 0 for x in d.values()))],
        rng([E1[s]['d'][r][1] for r in RD]))
    for h, k in (('Newton', 'N'), ('law', 'L')):
        use(f'share {s}: ln Z {h}, full minus short, by reading', [p4(E1[s]['full'][r][k] - E1[s]['short'][r][k]) for r in RD],
            rng([x for r in RD for x in (E1[s]['full'][r]['n'], E1[s]['short'][r]['n'])]))
    for k in 'SG':
        use(f'share {s}: {k}, full minus short, by reading', [p4(E1[s]['full'][r][k] - E1[s]['short'][r][k]) for r in RD],
            rng([x for r in RD for x in (E1[s]['full'][r]['n'], E1[s]['short'][r]['n'])]))
for s in SH[1:]:
    for f in (1, 2):
        for k in TSG:
            c = [E1[s]['c'][f][r][k] for r in RD]
            w = max(map(abs, c))
            over = [f'{r} {x:+.4f}' for r, x in zip(RD, c) if abs(x) > STATED[s, f]]
            use(f'share {s}, form {f}, c of {k}: largest size', f'{w:.4f}', rng([E1[s]['c'][f][r]['n'] for r in RD]))
            print(f"      against {STATED[s, f]}: {'ABOVE in ' + '; '.join(over) if over else 'not above in any reading'}; below zero in {sum(x < 0 for x in c)} of 4")

check(all((E1[s]['c'][f][r][k] > 0) == (E1[s]['c'][f][r]['T'] > 0) for s in SH[1:] for f in (1, 2) for r in RD for k in 'SG'),
      'c for S and for G has the sign of c for T in every reading, share and form')

print('\n6. BEST NODES')


def node(b, r, h, ax, part='full'):
    t, n = b['best'][part, r, h]
    return re.search(r'(?:^|; )' + ax + r' ([\d.]+\*?)', t)[1], n


for s in SH:
    for h in ('law', 'Newton'):
        x = [node(E1[s], r, h, 'kw') for r in RD]
        use(f'share {s}, {h}, companion motion factor by reading', [a for a, _ in x], rng([b for _, b in x]))
        x = [(re.search(r'Q1 fpm ([\d.]+\*?)', E1[s]['best']['full', r, h][0])[1], re.search(r'Q2 fpm ([\d.]+\*?)', E1[s]['best']['full', r, h][0])[1]) for r in RD]
        use(f'share {s}, {h}, noise factor Q1/Q2 by reading', ['/'.join(a) for a in x], rng([E1[s]['best']['full', r, h][1] for r in RD]))
        use(f'share {s}, {h}, companion fractions close and wide, difference', [' '.join(re.search(r'fc_c ([\d.]+\*?); fc_w ([\d.]+\*?) \(minus fc_c (\S+)\)', E1[s]['best']['full', r, h][0]).groups()) for r in RD],
            rng([E1[s]['best']['full', r, h][1] for r in RD]))
top = [(b['title'][:60], r, h, t) for b in B for (p, r, h), (t, n) in b['best'].items() if p == 'full'
       and re.search(r'kw 4\*|ws 0\.45|32\.3', t)]
check(not top, f'no best node of any block E1 to E5 on the upper end of the full grid in kw (4), ws (0.45) or fpm (32.3): {len(top)} found')
for b in B:
    x = [(r, h, node(b, r, h, 'kw')) for r in RD for h in ('Newton', 'law') if float(node(b, r, h, 'kw')[0].strip('*')) > 1.4]
    for r, h, (v, n) in x:
        use(f"factor beyond 1.4: {b['title'][:75]} | {r} {h}", v, f'line {n}')
n4 = at(r'^  4\. best nodes')
for n in range(n4 + 1, n4 + 13):
    print(f'  [line {n}] {L[n - 1].strip()}')

print('\n7. BESIDE E1: E2 TO E5; the thresholds recomputed for every reading of every block')
nmiss = 0
for b in B:
    bad = [f'{r}: {x}' for r in RD for x in misses(b['full'][r])]
    badall = [f'{r}: {x}' for r in RD for x in (misses(b['full'][r], 'Ga') if b['full'][r]['Ga'] is not None else [])]
    nmiss += len(bad) + len(badall)
    ok = b['met'][0] == (not bad) and (b['metall'] is None or b['metall'][0] == (not badall))
    print(f"  {'PASS' if ok else 'FAIL'}  {'met' if not bad else 'MISSED ' + '; '.join(bad)}"
          f"{'' if b['metall'] is None else '; G of all nodes ' + ('met' if not badall else 'MISSED ' + '; '.join(badall))}: {b['title'][:88]} [line {b['met'][1]}]")
    if not ok:
        FAILS.append('thresholds ' + b['title'])
for s in SH:
    bad = [x for r in RD for x in misses(E1[s]['short'][r])]
    nmiss += len(bad)
    print(f"  {'met' if not bad else 'MISSED'}: E1 share {s}, the short cut")
print(f'  readings that miss a threshold, over all blocks: {nmiss}')
use('E2, T from smallest to largest size', [f4(max(b['full'][r]['T'] for b in E['E2'] for r in RD)), f4(min(b['full'][r]['T'] for b in E['E2'] for r in RD))],
    rng([min((b['full'][r]['T'], b['full'][r]['n']) for b in E['E2'] for r in RD)[1], max((b['full'][r]['T'], b['full'][r]['n']) for b in E['E2'] for r in RD)[1]]))
use('E2, largest S and largest G', [f4(max(b['full'][r][k] for b in E['E2'] for r in RD)) for k in 'SG'], 'all E2')
for b in E['E2']:
    a, c = re.match(r'E2 share (\S+) in the close bin, (\S+) in', b['title']).groups()
    use(f'E2 {a}/{c} T', [f4(b['full'][r]['T']) for r in RD], rng([b['full'][r]['n'] for r in RD]))
for b in E['E3']:
    use(b['title'][:40] + ' T', [f4(b['full'][r]['T']) for r in RD], rng([b['full'][r]['n'] for r in RD]))
LB = parse(low)
for a, b in zip([x for x in LB if x['title'].startswith('L3') and x['title'].endswith('form 1')], E['E3']):
    use('  beside: continued, form 1 (data/dr4_ws_low.txt)', [f4(a['full'][r]['T']) for r in RD], 'lines of that file ' + ', '.join(str(a['full'][r]['n']) for r in RD))
n = at('^T NEAREST TO ZERO')
one = {}
for k, s in ((1, '0.10'), (2, '0.20')):
    one[s] = {r: float(re.search(re.escape(r) + ' ' + NUM, L[n + k - 1])[1]) for r in RD}
for i, r in enumerate(RD):
    s = L[n + 2 + i]
    m = re.search(r'T ' + NUM + r' \((.*)\); largest S ' + NUM + ', largest G ' + NUM, s)
    use(f'nearest to zero, {r}', [m[1], m[3], m[4]], f'line {n + 3 + i}: {m[2]}')
    cand = [(b['full'][r]['T'], b['title'][:58]) for k in ('E1', 'E2', 'E3') for b in E[k]] + [(one[x][r], 'one share ' + x) for x in one]
    w = max(cand)
    check(len(cand) == 27 and abs(w[0] - float(m[1])) < 1e-9, f'{r}: the largest T over {len(cand)} lines, recomputed: {w[0]:.4f} ({w[1]})')
b = E['E4'][0]
use('E4 T', [f4(b['full'][r]['T']) for r in RD], rng([b['full'][r]['n'] for r in RD]))
use('E4 T minus E1 T at 0.15', [p4(b['full'][r]['T'] - E1['0.15']['full'][r]['T']) for r in RD], 'same lines and E1')
print(' log evidence by share')
n0 = at('^LOG EVIDENCE BY SHARE')
ev = {}
for n in range(n0 + 1, n0 + 9):
    m = re.match(r'  (H0 \d+ \S+) (Newton|law): largest at (\S+); ln Z minus the largest: (.*)', L[n - 1])
    ev[m[1], m[2]] = (m[3], {a: float(x) for a, x in re.findall(r'(\S+) ([+-][\d.]+)', m[4])}, n)
check(all(v[0] == '0.15' for v in ev.values()), 'the largest log evidence is at 0.15 for both hypotheses in all four readings')
for h in ('Newton', 'law'):
    for s in ('0', '0.05', '0.10', '0.20'):
        z = {r: next((i, s2) for i, s2 in enumerate(L, 1) if s2.startswith(f'  {r} ln Z {h}: ')) for r in RD}
        z = {r: (i, {a: float(q) for a, q in re.findall(r'(0(?:\.\d\d)?) (-\d+\.\d+)', t)}) for r, (i, t) in z.items()}
        x = sorted(z[r][1]['0.15'] - z[r][1][s] for r in RD)
        assert all(abs(z[r][1]['0.15'] - z[r][1][s] + ev[r, h][1][s]) < 0.0052 for r in RD)
        use(f'{h}, share {s}: lower than at 0.15 by', [f'{x[0]:.1f}', f'{x[-1]:.1f}'], rng([z[r][0] for r in RD]))
FB = parse(text('data/dr4_ws_full.txt').splitlines())
f1 = next(x for x in FB if x['title'].startswith('F1 '))
print(' which pair of shares (close/wide) has the largest log evidence among the 25 on the full grid (no measurement of the share)')
for r in RD:
    for h, k in (('Newton', 'N'), ('law', 'L')):
        n = next(i for i, s in enumerate(L, 1) if s.startswith(f'  {r} ln Z {h}: '))
        z = {f'{a}/{a}': float(x) for a, x in re.findall(r'(0(?:\.\d\d)?) (-\d+\.\d+)', L[n - 1])}
        z.update({'/'.join(re.match(r'E2 share (\S+) in the close bin, (\S+) in', b['title']).groups()): b['full'][r][k] for b in E['E2']})
        o = sorted(z, key=z.get, reverse=True)
        assert len(z) == 25
        use(f'{r} {h}: largest at {o[0]}, next {o[1]} lower by', f'{z[o[0]] - z[o[1]]:.1f}', f'line {n} and E2')
print(' E5')
for b in E['E5']:
    use(b['title'][:16] + ' G of all nodes', [f4(b['full'][r]['Ga']) for r in RD], rng([b['full'][r]['n'] for r in RD]))
    use('   minus G with two nodes', [f"{b['full'][r]['Ga'] - b['full'][r]['G']:+.1f}" for r in RD], 'same lines')

print('\n8. T BY SHARE, tables built on the full grid')
use('0', [f4(E1['0']['full'][r]['T']) for r in RD], 'E1')
use('0.05', [f4(E1['0.05']['full'][r]['T']) for r in RD], 'E1')
use('0.10', [f4(f1['full'][r]['T']) for r in RD], 'data/dr4_ws_full.txt lines ' + ', '.join(str(f1['full'][r]['n']) for r in RD))
use('0.15', [f4(E1['0.15']['full'][r]['T']) for r in RD], 'E1')
rd5 = {r: float(re.search(r'record T ' + NUM, next(s for s in L if s.startswith(f'  {r}: T') and 'record T' in s))[1]) for r in RD}
use('0.20', [f4(rd5[r]) for r in RD], 'gate g1, the registered values of data/dr4_wb5_read.txt')
check(all(f1['full'][r]['T'] == one['0.10'][r] and rd5[r] == one['0.20'][r] for r in RD), 'the values at 0.10 and 0.20 recomputed in this run equal the earlier records')
tb = {'0': E1['0'], '0.05': E1['0.05'], '0.10': f1, '0.15': E1['0.15']}
for r in RD:
    print(f"  {r}: smallest size among the five shares at", max(list(tb), key=lambda s: tb[s]['full'][r]['T']))

print('\n9. AFTER THE SECOND READING: what the changes M1 to M10 bring into the draft')
print(' M3: times')
use('plan committed and noted as pushed', [re.search(r'git record: \S+ (\S+) UTC', pn)[1], re.search(r'at \S+ (\S+) UTC \(clock', pn)[1]], 'data/dr4_wt_read_plan_public.txt')
print(' M1, M2: the companion motion factor at a share of 0')
for part in ('full', 'short'):
    lw = [node(E1['0'], r, 'law', 'kw', part) for r in RD]
    nw = [node(E1['0'], r, 'Newton', 'kw', part) for r in RD]
    use(f'law, {part} grid', [a for a, _ in lw], rng([b for _, b in lw]))
    use(f'Newton, {part} grid', [a for a, _ in nw], rng([b for _, b in nw]))
    check(all(a == '0.5*' for a, _ in lw) and not any('*' in a for a, _ in nw), f'{part} grid, share 0: the law on 0.5, the lower end, in 4 of 4; Newton on an end in 0 of 4')
sens = text('data/dr4_ws_sens.txt').splitlines()
v5 = [(n, re.search(r'share (\S+) in every bin', s)[1]) for n, s in enumerate(sens, 1) if s.startswith('V5 companion motion factor 0.25 to 1.4; share')]
use('shares at which the factor was extended to 0.25 (V5, shorter grid)', [a for _, a in v5], 'data/dr4_ws_sens.txt lines ' + ', '.join(str(n) for n, _ in v5))
check([a for _, a in v5] == ['0.10', '0.15', '0.20', '0.25'], 'the factor was extended at 0.10 to 0.25 only; no such line at 0.05 or 0')
i25 = next(i for i, s in enumerate(sens) if s.startswith('V1 share 0.25 in every bin'))
k25 = [re.search(r'kw ([\d.]+\*?)', s)[1] for s in sens[i25:i25 + 14] if s.startswith('    best law')]
use('the law, one share of 0.25 (M10)', k25, f'data/dr4_ws_sens.txt from line {i25 + 1}')
check(k25 == ['0.7'] * 4, 'the best factor of the law at one share of 0.25 is 0.7 in all four readings')

print(' M7, M8: c for S and G, by reading; the direction of c for T')
for s in SH[1:]:
    for f in (1, 2):
        for k in 'SG':
            use(f'share {s}, form {f}, {k}', [p4(E1[s]['c'][f][r][k]) for r in RD], rng([E1[s]['c'][f][r]['n'] for r in RD]))
        c = [E1[s]['c'][f][r]['T'] for r in RD]
        print(f'      T farther from zero in {sum(x < 0 for x in c)}, nearer in', '; '.join(f'{r} by {x:.4f}' for r, x in zip(RD, c) if x > 0) or 'none')

print(' M4: E2 and E3, built (full grid) minus continued (shorter grid), T, S, G; * = more than the error stated for the form')
PAIR, WORST = [], {}
for x in LB:
    m = re.match(r'L2 share (\S+) in the close bin \(stored\), (\S+) in', x['title'])
    f = 1 if x['title'].endswith('form 1') else 2
    if m:
        b, nm, e = next(q for q in E['E2'] if q['title'].startswith(f'E2 share {m[1]} in the close bin, {m[2]} in')), f'{m[1]}/{m[2]}', STATED[m[2], f]
    elif x['title'].startswith('L3 '):
        i = 0 if 'first set' in x['title'] else 1
        b, nm, e = E['E3'][i], ('0.10, 0.10, 0, 0', '0.10, 0.10, 0.05, 0')[i], STATED['0', f]
    else:
        continue
    PAIR.append((nm, f, e, {k: {r: b['full'][r][k] - x['full'][r][k] for r in RD} for k in TSG}, b, x))
check(len(PAIR) == 16 and len(LB) == 22, f'{len(PAIR)} lines compared (six of E2 and two of E3, two forms); the outcome of 06:01 UTC had {len(LB)}')
over = []
for nm, f, e, D, b, x in PAIR:
    for k in TSG:
        r = max(RD, key=lambda q: abs(D[k][q]))
        ov = [q for q in RD if abs(D[k][q]) > e]
        use(f'{nm}, form {f}, {k}', [p4(D[k][q]) for q in RD], f"{rng([b['full'][q]['n'] for q in RD])}; data/dr4_ws_low.txt " + ', '.join(str(x['full'][q]['n']) for q in RD))
        print(f"      largest {D[k][r]:+.4f} in {r}; stated error {e}: {'* MORE in ' + ', '.join(ov) if ov else 'within'}")
        if ov:
            over.append((nm, f, k, r, ov, D[k][r]))
ovT = [o for o in over if o[2] == 'T']
check([(o[0], o[1]) for o in ovT] == [('0.10/0', 1), ('0.15/0', 1), ('0.20/0.05', 1), ('0.20/0', 1), ('0.15/0', 2)],
      f'T is over the stated error in {len(ovT)} lines: ' + '; '.join(f'{o[0]} form {o[1]} {o[5]:+.4f}' for o in ovT))
check(all(o[4] == ['H0 730 B->A'] and o[5] < 0 for o in ovT), 'each of them in the reading H0 730 B->A only, and there the built T is farther from zero')
print('      over the stated error in S or G:', '; '.join(f'{o[2]} {o[0]} form {o[1]} {o[5]:+.4f} ({", ".join(o[4])})' for o in over if o[2] != 'T'))
e3 = max(abs(v) for nm, f, e, D, b, x in PAIR if ', ' in nm for v in D['T'].values())
use('E3, largest T in size', f'{e3:.4f}', 'as above')

print(' M3 (a): the largest misses of the whole look in the place of the stated errors')
ALL = {k: [abs(D[k][r]) for nm, f, e, D, b, x in PAIR for r in RD] + [abs(E1[s]['c'][f][r][k]) for s in SH[1:] for f in (1, 2) for r in RD] for k in TSG}
WORST = {k: max(v) for k, v in ALL.items()}
use('largest difference built minus continued, T, S, G, over E1, E2, E3 and both forms', [f'{WORST[k]:.4f}' for k in TSG], 'above')
use('  to one decimal', [f'{WORST[k]:.1f}' for k in TSG], 'above')
near = {k: max(x['full'][r][k] for x in LB for r in RD) for k in TSG}
use('continued values nearest to zero, T, S, G, over the 22 lines', [f'{near[k]:.1f}' for k in TSG], 'data/dr4_ws_low.txt')
use('  moved toward zero by the largest misses', [f'{near[k] + WORST[k]:.1f}' for k in TSG], 'sum of the two')
ok = all(x['full'][r]['T'] + WORST['T'] <= -10 and x['full'][r]['S'] + WORST['S'] < 0 and x['full'][r]['G'] + WORST['G'] <= -5 for x in LB for r in RD)
check(ok, 'the verdict of 2026-12-24 06:01 UTC survives: each of its 22 lines, in each reading, stays beyond the thresholds with the largest misses as errors')
check('by continuation of the tables the three numbers stay beyond their thresholds down to a share of 0' in ' '.join(low), 'that verdict stands in data/dr4_ws_low.txt')

print(' M3 (d), M5: the log evidence at 0.05 and 0 below that at 0.15, built beside continued')
pref = [m for s in low for m in [re.match(r'  (H0 \d+ \S+) (Newton|law): largest at 0\.15; .*: 0\.00 (-[\d.]+), 0\.05 (-[\d.]+),', s)] if m]
check(len(pref) == 16, f'{len(pref)} lines of the continued log evidence (four readings, two hypotheses, two forms), largest at 0.15 in all')
for s, g in (('0.05', 4), ('0', 3)):
    c = sorted(-float(m[g]) for m in pref)
    b = sorted(E1['0.15']['full'][r][k] - E1[s]['full'][r][k] for r in RD for k in 'NL')
    use(f'share {s}: continued, lowest and highest', [f'{c[0]:.0f}', f'{c[-1]:.0f}'], 'data/dr4_ws_low.txt, WHICH OF THE SIX SHARES')
    use(f'share {s}: built (full grid), lowest and highest', [f'{b[0]:.1f}', f'{b[-1]:.1f}'], 'E1, ln Z')
    check(b[0] > c[0] - 1, f'share {s}: the built log evidence lies at least about as low as the continued one at the near end ({b[0]:.1f} against {c[0]:.1f})')

print(' M6: T nearest to zero, beside the outcome of 06:01 UTC')
for i, r in enumerate(RD):
    t, nm = max((x['full'][r]['T'], x['title']) for x in LB)
    use(f'{r}: earlier', f'{t:.1f}', f'data/dr4_ws_low.txt: {t:.4f}, {nm[:62]}; form {nm[-1]}')
o = next(x for x in LB if x['title'].startswith('L2 share 0.10 in the close bin (stored), 0.05') and x['title'].endswith('form 1'))
b = next(x for x in E['E2'] if x['title'].startswith('E2 share 0.10 in the close bin, 0.05'))
r = 'H0 730 A->B'
use('the line 0.10/0.05 in the third reading, continued form 1 and built', [f4(o['full'][r]['T']), f4(b['full'][r]['T'])], f"data/dr4_ws_low.txt line {o['full'][r]['n']}; line {b['full'][r]['n']}")

print(' E5: G of all nodes minus G with two nodes, in every earlier look')
old = [(v['Ga'] - v['G'], t) for nm in ('data/dr4_ws_sens.txt', 'data/dr4_ws_full.txt') for t in [nm] for q in text(nm).splitlines() for m in [STAT.match(q)] if m and m[5] for v in [dict(Ga=float(m[5]), G=float(m[4]))]]
new5 = [E['E5'][2]['full'][r]['Ga'] - E['E5'][2]['full'][r]['G'] for r in RD]
use('largest earlier move toward zero', f'{max(old)[0]:.1f}', max(old)[1] + ', V4 at a share of 0.25')
check(min(new5) > max(abs(x) for x, _ in old), f'each move at a share of 0 ({min(new5):.1f} to {max(new5):.1f}) is larger than any earlier one')
k5 = {h: [node(E['E5'][2], r, h, 'kw')[0] for r in RD] for h in ('law', 'Newton')}
use('best factor in E5 at a share of 0, law', k5['law'], 'lines 661 to 670')
use('best factor in E5 at a share of 0, Newton', k5['Newton'], 'lines 660 to 669')

print('\n10. THE DRAFT AGAINST THE NUMBERS ABOVE')
p = os.path.join(HERE, 'OUTCOME_DRAFT.md')
if os.path.exists(p):
    D = open(p, encoding='utf-8').read()
    lines = D.rstrip('\n').split('\n')
    tab = [x for x in lines[1:] if not x.startswith('    ')]
    check(max(map(len, tab)) <= 100, f'{len(lines)} lines, the longest outside the heading and the tables {max(map(len, tab))} characters')
    check('\u2014' not in D and '\u2013' not in D and 'hfili' not in D, 'no long dash, no user name')
    long4 = set(re.findall(r'\d+\.\d{4}\b', D))
    check(long4 <= USED, f'{len(long4)} different numbers of four decimals, not printed above: {sorted(long4 - USED)}')
    # numbers that are settings, dates or quotations of the plan and earlier additions, not results of this record
    other = sorted(set(re.findall(r'(?<![\d.:-])\d+\.\d{1,3}(?![\d.])', D)) - USED)
    settings = {'0.25', '0.20', '67.4', '73.0'}
    check(set(other) <= settings, 'every other decimal number of the draft is printed above or is a setting (0.20, 0.25, 67.4, 73.0)')
    print('  numbers with one to three decimals in the draft that are not results printed above (settings, earlier records):', ', '.join(other))
    flat = ' '.join(D.split())
    for n, a in printed:
        check('"' + a[3:] + '"' in flat, f'the draft holds the sentence of line {n} as printed')
    for r, q in (('E1', [f4(E1[s]['full'][r][k]) for s in SH for r in RD for k in TSG]),):
        check(all(x in D for x in q), 'every T, S and G of E1 stands in the draft')
else:
    print('  no draft yet')
print('\nRESULT:', 'PASS' if not FAILS else f'FAIL ({len(FAILS)}): ' + ' | '.join(FAILS))
