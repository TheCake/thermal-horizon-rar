# DR4 Test 3, block C: the three GPU gates (calcs/dr4_t3_spec_C.md, C.4
# item 6), read from the outputs of their runs and appended to
# data/dr4_t3_gates_C.txt. Run after `py -X utf8 calcs/dr4_t3_build.py
# gates` (that command rewrites the gate file) and after the three runs:
#   C8  7j fast gates through T3_SRC=dr4 on the EDR3 stand-in (tag c8)
#   C10 the same on the stand-in with 7 pairs removed (tag c10)
#   C9  9i then 9j, cell 31:simple, pull A only with T3_VEL=edr3 (tag
#       evc9), in the configuration of the EDR3 baseline run (tag id20)
# The command lines are in the spec. EDR3 data only; no DR4 table read.
#
# Usage (repo root): py -X utf8 calcs/dr4_t3_gates_c_gpu.py
import hashlib, re, time

GA, GC = 'data/dr4_t3_gates_A.txt', 'data/dr4_t3_gates_C.txt'
out = []


def block(tag):
    """lines of the last block of the 7j gate file written under `tag`"""
    L = open(GA, encoding='utf-8').read().splitlines()
    heads = [i for i, s in enumerate(L) if s.startswith('DR4 Test 3, code')]
    mine = [i for i in heads if f"_t3{tag}," in L[i]]
    if not mine:
        return None
    i0 = mine[-1]
    nxt = [i for i in heads if i > i0]
    return L[i0:(nxt[0] if nxt else len(L))]


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()


def cell_lines(path, cell):
    """the printed lines of one cell, minutes and tags masked"""
    keep, on = [], False
    for s in open(path, encoding='utf-8').read().splitlines():
        if s.startswith('['):
            on = s.startswith(f'[{cell}]')
        elif not s.startswith('    '):
            on = False
        if on:
            s = re.sub(r'\(\s*[\d.]+ min\)', '(MIN)', s)
            keep.append(re.sub(r't3(evc9|id20)', 'TAG', s))
    return keep


for tag, name, what in (
        ('c8', 'C8', 'the EDR3 stand-in (pulls A+B)'),
        ('c10', 'C10', 'the stand-in with 7 pairs removed (pulls A+B)')):
    B = block(tag)
    if B is None:
        out.append(f"{name} NOT RUN -> FAIL (not run)")
        continue
    x1 = [s for s in B if s.startswith('X1')]
    fails = [s.split(' ', 1)[0] for s in B if '-> FAIL' in s]
    x1ok = len(x1) == 1 and '= 0.00e+00' in x1[0] and '-> PASS' in x1[0]
    if tag == 'c8':
        ok = x1ok and not fails
        note = f"lines marked FAIL: {len(fails)} (expect 0)"
    else:
        # A8 compares the script's arrays with the full EDR3 sample of
        # 14,071 pairs and cannot hold on 14,064: its FAIL is expected
        ok = x1ok and fails == ['A8']
        note = (f"lines marked FAIL: {fails} (expect ['A8']: that gate "
                f"compares with the full EDR3 sample of 14,071 pairs)")
    out.append(f"{name} fast gates of calcs/stage7j_marginal.py with "
               f"T3_SRC=dr4 on {what}, block of tag {tag} in {GA}: X1 "
               f"identity = 0.00e+00 {x1ok}; {note} -> "
               f"{'PASS' if ok else 'FAIL'}")

res = []
for st, txt in (('9i', 'data/stage9i_finealpha_t3{}.txt'),
                ('9j', 'data/stage9j_stdext_t3{}.txt')):
    try:
        h1 = sha(f'data/stage{st}_lpp_t3evc9_31_simple.npy')
        h0 = sha(f'data/stage{st}_lpp_t3id20_31_simple.npy')
        a = cell_lines(txt.format('id20'), 'simple 31')
        b = cell_lines(txt.format('evc9'), 'simple 31')
        nd = sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))
        first = open(txt.format('evc9'), encoding='utf-8').readline()
        res.append((st, h1 == h0, h1[:16], len(b), nd,
                    first.startswith('DATA VELOCITIES: EDR3')))
    except FileNotFoundError as e:
        res.append((st, False, 'missing', 0, -1, False))
ok9 = all(r[1] and r[3] > 0 and r[4] == 0 and r[5] for r in res)
out.append("C9 9i then 9j, cell 31:simple, pull A only with T3_VEL=edr3 "
           "(tag evc9) against the EDR3 baseline run (tag id20): "
           + "; ".join(f"{st} bin log-probability file SHA-256 equal {eq} "
                       f"({h}), {n} printed lines of the cell compared, "
                       f"{nd} differ, stand-in line first {fl}"
                       for st, eq, h, n, nd, fl in res)
           + f" -> {'PASS' if ok9 else 'FAIL'}")
stamp = time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())
with open(GC, 'a', encoding='utf-8') as f:
    f.write(f"GPU gates C8-C10 read {stamp} by "
            f"calcs/dr4_t3_gates_c_gpu.py\n" + "\n".join(out) + "\n")
print("\n".join(out))
