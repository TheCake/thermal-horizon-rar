# -*- coding: utf-8 -*-
"""
THE STATISTIC OF WB5 ON TABLES BUILT AT SHARES OF 0.15, 0.05 AND 0 ON THE GRID OF THE READ.

The look planned in DR4-WB5-LOOK.md on 2026-12-29 ("tables built at shares of 0.05, 0 and 0.15 on the read's grid; plan").
This is a description of data already read, made after the registered T is known: it names no letter, fills no cell and
changes no record. No simulated sky is drawn, so no variant has a rate of wrong outcomes.

The share is the part of the simulated orbits with an eccentricity of 0.95 to 0.995. The same look at a share of 0.10 was
made on 2026-12-24 by calcs/dr4_ws_full.py (W below). That program, calcs/dr4_ws_sens.py (S), calcs/dr4_ws_low.py (LOW),
the builder calcs/dr4_wt_build.py (T) and through them the frozen programs are imported as libraries; no mode and no writer
of theirs is called. T, S, G, ln Z per hypothesis, best nodes, cuts and printed lines are made by their functions.

Names replaced in memory, in this process only:
  D.files_of     (calcs/dr4_wb4_decide.py) for the tags wb1q and wb4q: the large file of a stored table lies in
                 A:/PhysicsResearch_data since 2026-12-25, its small partner in data/. The two names are those of the
                 function stored() of calcs/dr4_wt_build.py.
  D.kw_declared  for the tag ws4q, by the context declared() of W, while built tables are loaded.
  S.LINES        a list that also writes each line to the record of the run as it is said.
An audit hook of the interpreter refuses every attempt to open a file in the directories of the three new shares, unless
the mode is run and its record has been created.

Modes:
  py -X utf8 calcs/dr4_wt_read.py gates   only tables read by earlier looks; returns numbers already in the records
                                          -> data/dr4_wt_read_gates.txt
  py -X utf8 calcs/dr4_wt_read.py run     once: gates g1 and g2 again, then variants E1 to E5 and the fixed sentences
                                          -> data/dr4_wt_read.txt, written as it goes
run refuses unless data/dr4_wt_read_gates.txt ends with RESULT: PASS and names this program (and every program it imports)
with its present SHA-256, data/dr4_wt_read_plan_public.txt exists, and data/dr4_wt_read.txt does not exist.
"""
import hashlib
import io
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv
sys.argv = [os.path.join(HERE, 'dr4_ws_full.py')]
import dr4_ws_full as W                  # noqa: E402  as a library: its modes run only under its own name
import dr4_ws_low as LOW                 # noqa: E402  the same
import dr4_wt_build as T                 # noqa: E402  the same: names, directories, node lists
sys.argv = _argv
import numpy as np                       # noqa: E402

S, B = W.S, W.B
R5, D, F = S.R5, S.D, S.F
say, rname, READINGS, Failed = S.say, S.rname, S.READINGS, S.Failed
FULL, SHARED = S.G_READ, S.G_SHARED
assert LOW.S is S and tuple(F.CLOSE_BINS) == (0,)
OUT_GATES = os.path.join(S.DATA, 'dr4_wt_read_gates.txt')
OUT_RUN = os.path.join(S.DATA, 'dr4_wt_read.txt')
PLAN_PUBLIC = os.path.join(S.DATA, 'dr4_wt_read_plan_public.txt')
FULL_TXT = os.path.join(S.DATA, 'dr4_ws_full.txt')
FULL_SHA = '416238b1c86e4c0a4a429b56124f69d510bcc9e0f264381494177bcf79f4c54b'
LOW_TXT = os.path.join(S.DATA, 'dr4_ws_low.txt')
LOW_SHA = '05e46d704a35593bae438be1b300a3bc64e0291d63bb3942170d729ab97d140d'
LOOK_MD = os.path.join(R5.ROOT, 'DR4-WB5-LOOK.md')
MOVE_LIST = T.BIG + '/moved_tables_1225.txt'
PROGRAMS = ('dr4_wt_read.py', 'dr4_ws_full.py', 'dr4_ws_low.py', 'dr4_ws_sens.py', 'dr4_wt_build.py', 'dr4_ws_build.py',
            'dr4_wb5_read.py', 'dr4_wb5_free.py', 'dr4_wb4_decide.py', 'dr4_wb1_power_full.py')
TOL, PRINTED, NUM, D_LINE = W.TOL, W.PRINTED, W.NUM, W.D_LINE
NEW = (0.15, 0.05, 0.0)                  # the three shares of this look, in the order of the plan
CODE = {0.15: '15', 0.05: '05', 0.0: '00'}
FIVE = (0.0, 0.05, 0.10, 0.15, 0.20)     # every share with tables on the full grid
E3 = ((0.10, 0.10, 0.0, 0.0), (0.10, 0.10, 0.05, 0.0))
STATED = {(0.05, 1): 2.2, (0.05, 2): 3.0, (0.0, 1): 8.0, (0.0, 2): 8.0}       # errors as fixed in the plan
MARKER = 'VALUES COMPUTED ON THE NEW TABLES FOLLOW'
RUN = dict(open=False, printed=False)


# ------------------------------------------------------------ guards, output
def folder(p):
    return os.path.normcase(os.path.abspath(p)) + os.sep


SEALED = tuple(folder(T.out_of(c)) for c in CODE.values())
OPENED = {}


def hook(event, args):
    if event != 'open' or not isinstance(args[0], (str, bytes, os.PathLike)):
        return
    p = os.path.normcase(os.path.abspath(os.fsdecode(args[0])))
    if p.startswith(SEALED) and not RUN['open']:
        raise RuntimeError('a file of the tables of the three new shares was asked for outside the run')
    if p.endswith('.npy'):
        OPENED.setdefault(os.path.dirname(p).replace(os.sep, '/'), set()).add(p)


sys.addaudithook(hook)


class Record(list):
    """the lines of the run, each written to the record at once"""
    def __init__(self, fo):
        super().__init__()
        self.fo = fo

    def append(self, s):
        super().append(s)
        self.fo.write((s + '\n').encode('ascii'))
        self.fo.flush()
        os.fsync(self.fo.fileno())


def write_gates(text):
    tmp = f'{OUT_GATES}.partial{os.getpid()}'
    with open(tmp, 'xb') as fo:
        fo.write(text.encode('ascii'))
        fo.flush()
        os.fsync(fo.fileno())
    os.replace(tmp, OUT_GATES)


def clean(e):
    return W.clean(e)


def sw(s):
    """a share in words, as the sentences write it"""
    return f'{s:.2f}' if s else '0'


# ------------------------------------------------------------ the tables
_files_of = D.files_of


def files_of(cfg, tag, p):
    """files_of of calcs/dr4_wb4_decide.py; stored tables in the two places of stored() of calcs/dr4_wt_build.py"""
    f = _files_of(cfg, tag, p)
    if tag.startswith(('wb1q', 'wb4q')):
        a, b = T.stored(tag, p)
        assert (os.path.basename(a), os.path.basename(b)) == (os.path.basename(f['t9i']), os.path.basename(f['l9i']))
        f = dict(f, t9i=a, l9i=b)
    return f


D.files_of = files_of


def verify_stored(tagset, shares):
    """the stored tables: large files against the list written when they were moved (bytes, SHA-256); both files of the
    tables of the read also against data/dr4_wb4_tables.sha256"""
    moved, listed = {}, {}
    for ln in io.open(MOVE_LIST, encoding='utf-8'):
        m = re.fullmatch(r'(\S+) (\d+) ([0-9a-f]{64}) \d+\s*', ln)
        if m:
            moved[m.group(1)] = (int(m.group(2)), m.group(3))
    for ln in io.open(W.READ_HASHES, encoding='utf-8'):
        m = re.fullmatch(r'([0-9a-f]{64})  data/(\S+)\s*', ln)
        if m:
            listed[m.group(2)] = m.group(1)
    n = 0
    for s in shares:
        for h in B.H0S:
            for p in B.POPS:
                small, big = (os.path.join(R5.ROOT, f) for f in T.stored(f'{tagset}{h}w{int(round(s*100)):02d}rnp{p}', p))
                a, b = os.path.basename(small), os.path.basename(big)
                sha = R5.sha_file(big)
                if moved.get(b) != (os.path.getsize(big), sha):
                    raise Failed(f'{b} is not the file of the list of the move')
                if tagset == 'wb4q' and (listed.get(b) != sha or listed.get(a) != R5.sha_file(small)):
                    raise Failed(f'{a} or {b} is not the file of the list of the read')
                n += 1
    say(f'  {n} stored tables {tagset}, share {", ".join(sw(s) for s in shares)}: bytes and SHA-256 of the large files as in the '
        'list of the move' + ('; both files as in data/dr4_wb4_tables.sha256' if tagset == 'wb4q' else
                              '; no list holds their small files, which the frozen loader checks by value'))


def new_source(s, code=None):
    """the twelve tables of one new share; the SHA-256 are those written by the builder at the end of each build"""
    code = code or CODE[s]
    hashes = {}
    for h in B.H0S:
        for p in B.POPS:
            tag = T.tag_of(code, h, p)
            js = json.load(io.open(f'{T.out_of(code)}/{tag}.complete.json', encoding='utf-8'))
            for nm in B.names(tag, p)[:2]:
                hashes[nm] = (int(js[nm]['bytes']), js[nm]['sha256'])
    src = W.Source('ws4q', s, T.out_of(code), hashes)
    assert all(src.tag(h, p) == T.tag_of(code, h, p) for h in B.H0S for p in B.POPS)
    return src


def build_check(s, txt=None):
    """the record of the check of the build: twelve tables PASS and RESULT: PASS"""
    if txt is None:
        txt = io.open(os.path.join(S.DATA, f'dr4_wt_build_check_w{CODE[s]}.txt'), encoding='utf-8').read()
    lines = txt.rstrip('\n').split('\n')
    good = {ln.split(':')[0] for ln in lines if ln.startswith('ws4q') and ln.endswith('-> PASS')}
    return lines[-1] == 'RESULT: PASS' and good == {T.tag_of(CODE[s], h, p) for h in B.H0S for p in B.POPS}


# ------------------------------------------------------------ the records
def text_of(path, sha):
    raw = io.open(path, 'rb').read().replace(b'\r\n', b'\n')
    if hashlib.sha256(raw).hexdigest() != sha:
        raise Failed(f'{R5.rel(path)} is not the record this program was written for')
    return raw.decode('utf-8')


def block(path, sha, title):
    txt = text_of(path, sha)
    if txt.count(f'\n{title}\n') != 1:
        raise Failed(f'"{title}" is not once in {R5.rel(path)}')
    return txt.split(f'\n{title}\n')[1].split('\n\n')[0]


def values(part):
    """{reading: T, S, G, ln Z Newton, ln Z law} of the lines of one variant"""
    rec = {(int(h), 0 if dr == 'A->B' else 1): np.array([float(x) for x in v]) for h, dr, *v in re.findall(
        rf'^  H0 (\d+) (A->B|B->A): T {NUM}; S {NUM}; G \(two nodes\) {NUM}(?:; G \(all nodes\) [-+0-9.]+)?; ln Z Newton {NUM}, '
        rf'law {NUM}$', part, re.M)}
    if set(rec) != set(READINGS):
        raise Failed('the four readings of a recorded variant were not found')
    return rec


def continued():
    """{(share, form): {reading: five numbers}} of the outcome of 06:01 UTC, one share in every bin"""
    return {(s, f): values(block(LOW_TXT, LOW_SHA, f'L1 share {s:g} in every bin; form {f}')) for s in (0.05, 0.0) for f in (1, 2)}


# ------------------------------------------------------------ the variants
def joined(P, r, ws):
    """the array of one reading with the share ws[b] in separation bin b; P {share: {reading: array on one grid}}"""
    if len(set(ws)) == 1:
        return P[ws[0]][r]
    return LOW.join([P[w][r] for w in ws])


def words(ws, mark=''):
    if len(set(ws[1:])) == 1:
        return f'close {ws[0]:g}{mark} wide {ws[1]:g}{mark}'
    return 'by bin, from the close bin outward, ' + ' '.join(f'{w:g}{mark}' for w in ws)


def one(X, P, name, wss, marks=None, free=False, short=None):
    """one variant through variant() of calcs/dr4_ws_full.py: the evidence averaged over the entries of wss"""
    return W.variant(X, name, lambda r: [joined(P, r, ws) for ws in wss],
                     [words(ws, m) for ws, m in zip(wss, marks or ['']*len(wss))], free=free, short=short)


def short_stats(X, L):
    """T, S, G, ln Z of the same tables cut to the shorter grid, and the best nodes there"""
    res = {}
    for r in READINGS:
        c = S.cut(L[r], FULL, SHARED)
        v = res[r] = S.stats([c], X.pairs, X.lp)
        for ai in (0, 1):
            nd = D.profile_fit([c], X.pairs, ai, S.ALLB, S.ALLB)[1][0]
            v[S.HYP[ai]] = S.node_text(dict(nd, w=0), X, SHARED, [(0.0, 0.0)]).split('; ', 1)[1]
    return res


def fives(res):
    return {r: W.five(res[r]) for r in READINGS}


def say_short(short):
    say('  short: the same tables cut to the shorter grid (* = an end of the shorter grid)')
    for r in READINGS:
        v = short[r]
        say(f'    {rname(*r)}: T {v["T"]:+.4f}; S {v["S"]:+.4f}; G (two nodes) {v["G"]:+.4f}; ln Z Newton {v["z"][0]:.4f}, law '
            f'{v["z"][1]:.4f}')
        for h in S.HYP:
            say(f'      best {h}: {v[h]}')


def say_continued(s, short, cont):
    """-> {form: {reading: c}}"""
    C = {}
    for f in (1, 2):
        say(f'  c{f} = short, built, minus continued, form {f} (data/dr4_ws_low.txt, four decimals)')
        C[f] = {}
        for r in READINGS:
            c = W.five(short[r])[:3] - cont[(s, f)][r][:3]
            C[f][r] = float(c[0])
            say(f'    {rname(*r)}: T {c[0]:+.4f}; S {c[1]:+.4f}; G {c[2]:+.4f} (continued T {cont[(s, f)][r][0]:+.4f}, '
                f'S {cont[(s, f)][r][1]:+.4f}, G {cont[(s, f)][r][2]:+.4f})')
    return C


def variants(X, P, stored15, cont):
    """E1 to E5. P {share of FIVE: {reading: array, full grid}}; stored15 {reading: five numbers} recomputed from the stored
    tables at 0.15 on the shorter grid. -> what the sentences need"""
    say('')
    say('HOW TO READ THE LINES. Newton = amplitude 0, law = amplitude 1; T = ln Z law - ln Z Newton, so negative favours '
        'Newton.')
    say('Best nodes (largest likelihood over all four bins, clean strata, flat): fc_c, fc_w companion fraction of close and '
        'wide pairs; ff far-field share;')
    say('kw companion motion factor; ws second width (km/s); per stratum fpm noise factor and sq spread. * = an end of its '
        'grid (ff has two nodes only, so')
    say('it always carries the mark; 0 is a natural lower end of fc, ws and sq). ln Z is an unnormalised sum over the grid nodes.')
    for nm, g in (('Full grid', FULL), ('Shorter grid', SHARED)):
        say(f'{nm}: fpm {" ".join(f"{x:g}" for x in g["fpm"])}; kw {" ".join(f"{x:g}" for x in g["kw"])}; '
            f'ws {" ".join(f"{x:g}" for x in g["ws"])}')
    say('d = T on the full grid minus T of the same tables on the shorter grid; the full grid is longer in kw, ws and fpm at once')
    pool, E1, C, ident = {}, {}, {}, None
    for s in NEW:
        short = short_stats(X, P[s])
        res = one(X, P, f'E1 share {sw(s)} in every bin, full grid', [(s,)*4], short=fives(short))
        say_short(short)
        E1[s] = pool[f'E1 share {sw(s)}'] = res
        if s == 0.15:
            e = max(float(np.max(np.abs(W.five(short[r]) - stored15[r]))) for r in READINGS)
            ident = e <= TOL
            for r in READINGS:
                say(f'    {rname(*r)}: T short minus T of the stored tables at 0.15: {short[r]["T"] - stored15[r][0]:+.1e}')
            say(f'  IDENTITY at 0.15, T, S, G and both ln Z, built and cut against stored: {"PASS" if ident else "FAIL"} (largest '
                f'difference {e:.2e}, line {TOL:g})')
        else:
            C[s] = say_continued(s, short, cont)
    for a in FIVE:
        for b in FIVE:
            if a != b:
                k = f'E2 share {sw(a)} in the close bin, {sw(b)} in the wide bins'
                pool[k] = one(X, P, k + ', full grid', [(a, b, b, b)])
    for ws in E3:
        k = 'E3 shares ' + ', '.join(sw(w) for w in ws) + ' from the close bin outward'
        pool[k] = one(X, P, k + ', full grid', [ws])
    ref = {s: {r: S.stats([P[s][r]], X.pairs, X.lp) for r in READINGS} for s in (0.10, 0.20)}
    say('')
    say('T NEAREST TO ZERO in each reading, over E1, E2, E3 and one share for all bins at 0.10 and 0.20 (both already in the '
        'record; recomputed here)')
    for s in (0.10, 0.20):
        pool[f'one share {sw(s)}, in the record'] = ref[s]
        say(f'  one share {sw(s)}: T ' + '; '.join(f'{rname(*r)} {ref[s][r]["T"]:+.4f}' for r in READINGS))
    for r in READINGS:
        k = min(pool, key=lambda k: abs(pool[k][r]['T']))
        say(f'  {rname(*r)}: T {pool[k][r]["T"]:+.4f} ({k}); largest S {max(v[r]["S"] for v in pool.values()):+.4f}, largest G '
            f'{max(v[r]["G"] for v in pool.values()):+.4f} over the same {len(pool)} lines')
    E4 = one(X, P, 'E4 flat average of the evidence over the five shares 0, 0.05, 0.10, 0.15, 0.20, one share for all bins, full '
             'grid (best node: over the five)', [(w,)*4 for w in FIVE], ['*' if w in (FIVE[0], FIVE[-1]) else '' for w in FIVE])
    by = {sw(w): (E1[w] if w in E1 else ref[w]) for w in FIVE}
    S.say_preferred('LOG EVIDENCE BY SHARE (one share for all bins, full grid). This is not a measurement of the share', by)
    for r in READINGS:
        for ai in (0, 1):
            say(f'  {rname(*r)} ln Z {S.HYP[ai]}: ' + ', '.join(f'{k} {v[r]["z"][ai]:.4f}' for k, v in by.items()))
    E5 = {s: one(X, P, f'E5 share {sw(s)} in every bin, full grid, the noise factor of the wide pairs entirely free of that of the '
                 'close pairs (ln Z and best nodes with that freedom)', [(s,)*4], free=True) for s in NEW}
    return dict(E1=E1, C=C, ident=ident, pool=pool, E4=E4, E5=E5)


# ------------------------------------------------------------ the sentences fixed in the plan
def sentence1(s, res):
    bad = [r for r in READINGS if not S.met(res[r])]
    if not bad:
        return ('with tables built on the grid of the read, the three numbers of the rule stay beyond their thresholds at a share '
                f'of {sw(s)}')
    return ('with tables built on the grid of the read, the three numbers of the rule do not all stay beyond their thresholds at '
            f'a share of {sw(s)}: ' + '; '.join(
                f'{rname(*r)} T {res[r]["T"]:+.4f}, S {res[r]["S"]:+.4f}, G {res[r]["G"]:+.4f}' for r in bad))


def sentence2(s, res):
    ds = {r: res[r]['d'] for r in READINGS}
    if all(abs(x) <= D_LINE for x in ds.values()):
        return f'the end of the shorter grid at 1.4 is not what carried the numbers at a share of {sw(s)}'
    return (f'the end of the shorter grid moved T by up to {max(abs(x) for x in ds.values()):.4f} at a share of {sw(s)}: '
            + '; '.join(f'{rname(*r)} {x:+.4f} ({W.direction(res[r], x)})' for r, x in ds.items()))


def sentence3(s, f, c):
    e = STATED[(s, f)]
    if all(abs(x) <= e for x in c.values()):
        return f'the continued tables gave T within their stated error at a share of {sw(s)} (form {f})'
    return (f'the continued tables were off by up to {max(abs(x) for x in c.values()):.4f} at a share of {sw(s)} (form {f}), more '
            f'than their stated error of {e:.1f}: ' + '; '.join(f'{rname(*r)} {x:+.4f}' for r, x in c.items()))


def sentences(V):
    say('')
    say('THE SENTENCES FIXED IN THE PLAN, chosen by the program; under each the numbers that chose it')
    say('thresholds: T <= -10, S < 0, G <= -5 (two nodes), all four readings; line for d: 5 in size')
    for s in NEW:
        res = V['E1'][s]
        say('  1. ' + sentence1(s, res))
        say('       ' + '; '.join(f'{rname(*r)} T {res[r]["T"]:+.4f} S {res[r]["S"]:+.4f} G {res[r]["G"]:+.4f}' for r in READINGS))
    for s in NEW:
        say('  2. ' + sentence2(s, V['E1'][s]))
        say('       d: ' + '; '.join(f'{rname(*r)} {V["E1"][s][r]["d"]:+.4f}' for r in READINGS))
    for s in (0.05, 0.0):
        for f in (1, 2):
            say('  3. ' + sentence3(s, f, V['C'][s][f]))
            say(f'       c{f}: ' + '; '.join(f'{rname(*r)} {x:+.4f}' for r, x in V['C'][s][f].items())
                + f'; stated error {STATED[(s, f)]:.1f}')
    say('  4. best nodes of E1 that sit on an end of the full grid, axis and value (ff has two nodes only; 0 is a natural lower '
        'end of fc, ws and sq):')
    for s in NEW:
        for r in READINGS:
            say(f'       share {sw(s)}, {rname(*r)}: ' + '; '.join(
                f'{h} {", ".join(W.ends(V["E1"][s][r][h])) or "none"}' for h in S.HYP))
    say('  5. E2 to E5 have no sentence. The log evidence by share is not read as a measurement of the share.')
    say(f'  beside: the identity at 0.15 inside this run: {"PASS" if V["ident"] else "FAIL"}')


# ------------------------------------------------------------ the gates
RESULT = {}


def gate(g, ok, what):
    RESULT[g] = RESULT.get(g, True) and bool(ok)
    say(f'  {what}: {"PASS" if ok else "FAIL"}')


def two(c, w):
    return (c, w, w, w)


F_LIST = (                               # name in data/dr4_ws_full.txt, shares by bin, marks, free, (close, wide) of d
    ('F1 share 0.10 in every bin, full grid', [two(0.1, 0.1)], None, False, (0.10, 0.10)),
    ('F2 share 0.20 in the close bin, 0.10 in the wide bins, full grid', [two(0.2, 0.1)], None, False, (0.20, 0.10)),
    ('F2 the reverse: share 0.10 in the close bin, 0.20 in the wide bins, full grid', [two(0.1, 0.2)], None, False, (0.10, 0.20)),
    ('F3 flat average of the evidence over the shares 0.10 and 0.20, one share for all bins, full grid (best node: over the two)',
     [two(0.1, 0.1), two(0.2, 0.2)], '**', False, None),
    ('F3 flat average of the evidence over the four combinations of F1, F2 and the registered setting, full grid (best node: over '
     'the four)', [two(0.1, 0.1), two(0.2, 0.1), two(0.1, 0.2), two(0.2, 0.2)], '****', False, None),
    ('F4 the tables of F1, the noise factor of the wide pairs entirely free of that of the close pairs (ln Z and best nodes with '
     'that freedom)', [two(0.1, 0.1)], None, True, None))


def against_full(X, P, item, name=None):
    """one variant by the path of the run, its lines against those of data/dr4_ws_full.txt -> (all lines equal, largest
    difference of T, S, G and ln Z, results)"""
    title, wss, marks, free, cw = item
    n = len(S.LINES)
    res = one(X, P, name or title, wss, marks, free=free, short=W.short_record(*cw) if cw else None)
    rec = block(FULL_TXT, FULL_SHA, title)
    v = values(rec)
    e = max(float(np.max(np.abs(np.concatenate([W.five(res[r])[:3], res[r]['zshow']]) - v[r]))) for r in READINGS)
    return '\n'.join(S.LINES[n + 2:]) == rec, e, res


def g3(X, P):
    say('')
    say('GATE g3: the paths of the run (F1 one share, F2 two shares, F3 averages, F4 free noise) against data/dr4_ws_full.txt')
    say('the lines printed below are compared with the lines of the record, character by character: T, S, G, d, ln Z, best nodes')
    for item in F_LIST:
        same, e, res = against_full(X, P, item)
        gate('g3', same and e <= PRINTED, f'every line as in the record; largest difference of T, S, G, ln Z {e:.1e}')
        if item[4]:
            sh = {r: S.stats([S.cut(joined(P, r, item[1][0]), FULL, SHARED)], X.pairs, X.lp) for r in READINGS}
            e = max(abs((res[r]['T'] - sh[r]['T']) - res[r]['d']) for r in READINGS)
            gate('g3', e <= PRINTED, f'd as the run forms it (both T unrounded) against d of the record (short T with four decimals): '
                 f'largest difference {e:.1e}, line {PRINTED:g}')


def g4(X):
    say('')
    say('GATE g4: the stored tables wb1q at a share of 0.15 on the shorter grid, against the outcome of 05:26 UTC')
    say(f'  two paths: load_L and cut of calcs/dr4_ws_sens.py, make_L of calcs/dr4_ws_low.py (line {TOL:g}); and against '
        f'data/dr4_ws_sens.txt, four decimals (line {PRINTED:g})')
    rec, res = W.short_record(0.15, 0.15), stored_015(X)
    a = b = 0.0
    for r in READINGS:
        v = W.five(S.stats([LOW.make_L(X, {0.15: 1.0}, *r)[0]], X.pairs, X.lp))
        a, b = max(a, float(np.max(np.abs(v - res[r])))), max(b, float(np.max(np.abs(res[r] - rec[r]))))
        say(f'  {rname(*r)}: T {res[r][0]:+.4f} S {res[r][1]:+.4f} G {res[r][2]:+.4f}; record T {rec[r][0]:+.4f} S {rec[r][1]:+.4f} '
            f'G {rec[r][2]:+.4f}')
    gate('g4', a <= TOL and b <= PRINTED, f'largest difference of the two paths {a:.2e}, from the record {b:.2e}')
    return res


def stored_015(X):
    return {r: W.five(S.stats([S.cut(S.load_L(X, S.TAG_SET[0.15], 0.15, S.G_FIRST, *r), S.G_FIRST, SHARED)], X.pairs, X.lp))
            for r in READINGS}


def g5():
    say('')
    say('GATE g5: the continued values of data/dr4_ws_low.txt against those printed in the outcome of 2026-12-24, 06:01 UTC')
    cont = continued()
    md = io.open(LOOK_MD, encoding='utf-8').read()
    sec = md.split('## Dated addition, 2026-12-24, 06:01 UTC:')[1].split('\n## ')[0]
    n = r'\s+(-\d+\.\d)'*4
    rows = {float(m[0]): m[1:] for m in re.findall(rf'^\s+share ([0-9.]+),\s+form 1{n}\s+form 2{n}$', sec, re.M)}
    if set(rows) != {0.05, 0.0}:
        raise Failed('the two lines of the outcome of 06:01 UTC were not found')
    for s in (0.05, 0.0):
        for f in (1, 2):
            got = tuple(f'{cont[(s, f)][r][0]:.1f}' for r in READINGS)
            want = tuple(rows[s][4*(f - 1):4*f])
            gate('g5', got == want, f'share {sw(s)}, form {f}: T {" ".join(got)}; printed {" ".join(want)}')
    e = {k: float(re.search(rf'^{k} = {NUM}', text_of(LOW_TXT, LOW_SHA), re.M).group(1)) for k in ('e1', 'e2', 'e3')}
    m = {(0.05, 1): e['e1'], (0.05, 2): e['e3'], (0.0, 1): e['e2'], (0.0, 2): max(e['e2'], e['e3'])}
    gate('g5', all(round(m[k], 1) == STATED[k] for k in m), 'stated errors 2.2, 3.0, 8.0, 8.0 are the recorded '
         + ', '.join(f'{x:.4f}' for x in m.values()) + ' to one decimal')
    return cont


def g6(X, P):
    say('')
    say('GATE g6: a comparison that must fail: g3 F1 with the tables at a share of 0.20 in the place of those at 0.10')
    same, e, _ = against_full(X, {0.10: P[0.20]}, F_LIST[0], 'the tables of the read (share 0.20) under the label 0.10; the share and d '
                              'printed in these lines are wrong on purpose')
    gate('g6', not same and e > 1000*PRINTED, f'the comparison does not pass: largest difference {e:.4f}')


def g7(X, cont):
    say('')
    say('GATE g7 (added to the list of the plan): a share of its own in every bin, the path of E3, and c, the path of E1 at 0.05 '
        'and 0')
    say('  tables continued from the stored ones at 0.10 and 0.15 (form 1), shorter grid, against data/dr4_ws_low.txt, four decimals')
    P = {0.10: {}, 0.05: {}, 0.0: {}}
    for r in READINGS:
        P[0.10][r] = LOW.make_L(X, {0.10: 1.0}, *r)[0]
        for s in (0.05, 0.0):
            P[s][r] = LOW.make_L(X, LOW.FORMS[(1, s)][1], *r)[0]
    for name, ws in zip(('first', 'second'), E3):
        rec = values(block(LOW_TXT, LOW_SHA, f'L3 {name} set, bin by bin from the close bin outward: '
                           + ', '.join(f'{w:g}' for w in ws) + '; form 1'))
        got = {r: W.five(S.stats([joined(P, r, ws)], X.pairs, X.lp)) for r in READINGS}
        e = max(float(np.max(np.abs(got[r] - rec[r]))) for r in READINGS)
        gate('g7', e <= PRINTED, f'shares {", ".join(sw(w) for w in ws)}: T ' + ' '.join(f'{got[r][0]:+.4f}' for r in READINGS)
             + f'; largest difference of T, S, G, ln Z {e:.1e}')
    for s in (0.05, 0.0):
        sh = {r: S.stats([P[s][r]], X.pairs, X.lp) for r in READINGS}
        e = max(float(np.max(np.abs(W.five(sh[r]) - cont[(s, 1)][r]))) for r in READINGS)
        gate('g7', e <= PRINTED, f'c is zero when the continued tables at {sw(s)} stand in the place of the built ones: {e:.1e}')


def g8():
    say('')
    say('GATE g8 (added): parts that no earlier table reaches; names and made-up numbers only')
    ok = True
    for s in NEW:
        src = W.Source('ws4q', s, T.out_of(CODE[s]), {})
        for h in B.H0S:
            for p in B.POPS:
                tag = T.tag_of(CODE[s], h, p)
                f = D.files_of(dict(root=src.root), tag, p)
                with W.declared():
                    kw = D.kw_declared(tag)
                ok = ok and src.tag(h, p) == tag and kw == FULL['kw'] and \
                    (f['t9i'], f['l9i']) == tuple(f'{T.out_of(CODE[s])}/{x}' for x in B.names(tag, p)[:2])
    gate('g8', ok, 'tags, file names and companion factors of the 36 new tables, loader against builder (no file opened)')
    a, b = new_source(0.10, '10'), W.new_source()
    gate('g8', len(a.hashes) == 24 and all(b.hashes.get(k) == v for k, v in a.hashes.items()) and a.root == b.root,
         'the builder\'s own lists beside the tables, read as '
         'the run reads them, for the tables at 0.10: the 24 sizes and SHA-256 of data/dr4_ws_build_check.txt')
    txt = {s: io.open(os.path.join(S.DATA, f'dr4_wt_build_check_w{CODE[s]}.txt'), encoding='utf-8').read() for s in NEW}
    gate('g8', all(build_check(s) for s in NEW) and not build_check(0.05, txt[0.0]) and
         not build_check(0.15, txt[0.15].replace('-> PASS', '-> FAIL', 1)) and
         not build_check(0.0, txt[0.0].replace('RESULT: PASS', 'RESULT: FAIL')),
         'the three records of the check of the build are PASS for twelve tables each; three altered ones are refused')
    n = 0
    for w in CODE.values():
        try:
            open(f'{T.out_of(w)}/no_such_file', 'rb')
        except RuntimeError:
            n += 1
        except OSError:
            pass
    gate('g8', n == 3, f'attempts to open a file in the three new directories: {n} of 3 refused before the file system is asked')

    def made(T_=-30.0, S_=-30.0, G_=-30.0, d=0.0, last=None):
        res = {r: dict(T=T_, S=S_, G=G_, d=d, short=[T_ - d]) for r in READINGS}
        res[READINGS[3]].update(last or {})
        return res
    a = []
    for s, w in ((0.15, '0.15'), (0.05, '0.05'), (0.0, '0')):
        yes = f'with tables built on the grid of the read, the three numbers of the rule stay beyond their thresholds at a share of {w}'
        no = ('with tables built on the grid of the read, the three numbers of the rule do not all stay beyond their thresholds at a '
              f'share of {w}: H0 730 B->A T ')
        a.append(sentence1(s, made(-10.0, -0.1, -5.0)) == yes)
        a += [sentence1(s, made(last=x)).startswith(no) for x in (dict(T=-9.99), dict(S=0.0), dict(G=-4.99))]
        end = f'the end of the shorter grid at 1.4 is not what carried the numbers at a share of {w}'
        a += [sentence2(s, made(d=x)) == end for x in (5.0, -5.0)]
        t = sentence2(s, made(d=2.0, last=dict(d=-7.5, short=[-22.5])))
        a += [t.startswith(f'the end of the shorter grid moved T by up to 7.5000 at a share of {w}: '), t.count('(toward zero)') == 3,
              t.count('(away from zero)') == 1]
    for (s, f), e in STATED.items():
        c = {r: e for r in READINGS}
        a.append(sentence3(s, f, c) == f'the continued tables gave T within their stated error at a share of {sw(s)} (form {f})')
        t = sentence3(s, f, {**c, READINGS[1]: -e - 0.01})
        a.append(t.startswith(f'the continued tables were off by up to {e + 0.01:.4f} at a share of {sw(s)} (form {f}), more than '
                              f'their stated error of {e:.1f}: ') and f'H0 674 B->A {-e - 0.01:+.4f}' in t)
    gate('g8', all(a), f'both outcomes of sentences 1 to 3 on made-up numbers, {len(a)} cases')
    sha = {nm: 'a'*64 for nm in PROGRAMS}
    good = '\n'.join(f'program calcs/{k} SHA-256 {v}' for k, v in sha.items()) + '\nRESULT: PASS\n'
    cases = [refusals(good, sha, True, False) == []] + [len(x) == 1 for x in (
        refusals(None, sha, True, False), refusals(good.replace('PASS', 'FAIL'), sha, True, False),
        refusals(good, dict(sha, **{'dr4_wt_read.py': 'b'*64}), True, False),
        refusals(good, dict(sha, **{'dr4_ws_sens.py': 'b'*64}), True, False),
        refusals(good, sha, False, False), refusals(good, sha, True, True))]
    gate('g8', all(cases), f'the refusals of the mode run on made-up states, {len(cases)} cases')


def g9(X, P, cont):
    """the whole of variants() and sentences() with tables already read under the labels of the new shares"""
    say('')
    say('GATE g9 (added): the whole chain of the run, E1 to E5 and the sentences, with tables already read under the new labels')
    say('  0.15 and 0: the tables at 0.20; 0.05: the tables at 0.10. Its lines are wrong by label and are not kept')
    real = {0.0: 0.20, 0.05: 0.10, 0.10: 0.10, 0.15: 0.20, 0.20: 0.20}
    keep, echo = len(S.LINES), S.ECHO['on']
    S.ECHO['on'] = False
    try:
        V = variants(X, {k: P[v] for k, v in real.items()}, {r: v for r, v in W.short_record(0.15, 0.15).items()}, cont)
        sentences(V)
        lines = S.LINES[keep:]
    finally:
        S.ECHO['on'] = echo
        del S.LINES[keep:]
    reg = S.record_values(X.rec_txt)
    rec = {(0.10, 0.10): values(block(FULL_TXT, FULL_SHA, F_LIST[0][0])), (0.20, 0.10): values(block(FULL_TXT, FULL_SHA, F_LIST[1][0])),
           (0.10, 0.20): values(block(FULL_TXT, FULL_SHA, F_LIST[2][0]))}
    z20 = W.record('THE REGISTERED SETTING (no variant): share 0.20, the read\'s tables, full grid')
    rec[(0.20, 0.20)] = {r: np.array([float(x) for x in reg[r]] + list(z20[r][3:])) for r in READINGS}
    e, n = 0.0, 0
    for a in FIVE:
        for b in FIVE:
            k = f'E1 share {sw(a)}' if a == b else f'E2 share {sw(a)} in the close bin, {sw(b)} in the wide bins'
            if k in V['pool']:
                n += 1
                e = max([e] + [float(np.max(np.abs(W.five(V['pool'][k][r]) - rec[(real[a], real[b])][r]))) for r in READINGS])
    gate('g9', n == 23 and e <= PRINTED, f'{n} lines of E1 and E2 return the recorded values of the tables behind the labels: largest '
         f'difference {e:.1e}')
    e = max(float(np.max(np.abs(V['E4'][r]['z'] - S.mean_z([rec[(real[w],)*2][r][3:] for w in FIVE])))) for r in READINGS)
    gate('g9', e <= PRINTED, f'E4: both ln Z against the flat average of the five recorded evidences: {e:.1e}')
    e = max(abs(V['E1'][0.05][r]['d'] - (rec[(0.10, 0.10)][r][0] - W.short_record(0.10, 0.10)[r][0])) for r in READINGS)
    gate('g9', e <= 2*PRINTED, f'd of the tables at 0.10 against the records (both have four decimals): {e:.1e}')
    gate('g9', V['ident'] is False, 'the identity at 0.15 fails when other tables stand in its place')
    f4 = re.findall(rf'; G \(all nodes\) {NUM};', block(FULL_TXT, FULL_SHA, F_LIST[5][0]))
    gate('g9', [f'{V["E5"][0.05][r]["Gfree"]:+.4f}' for r in READINGS] == f4, 'E5: G with all nodes as recorded for those tables')
    heads = [sum(ln.startswith(h) for ln in lines) for h in ('E1 ', 'E2 ', 'E3 ', 'E4 ', 'E5 ', '  1. ', '  2. ', '  3. ', '  4. ', '  5. ')]
    gate('g9', heads == [3, 20, 2, 1, 3, 3, 3, 4, 1, 1], f'number of lines E1 to E5 and of sentences 1 to 5: {heads}')


# ------------------------------------------------------------ the modes
def program_hashes():
    return {nm: R5.sha_file(os.path.join(HERE, nm)) for nm in PROGRAMS}


def say_head(X, title):
    say(title)
    say('plan: DR4-WB5-LOOK.md, dated addition of 2026-12-29; a description of data already read: no letter, no cell')
    say('no simulated sky is drawn, so no variant has a rate of wrong outcomes')
    say(f'started {R5.stamp()}')
    for nm, v in program_hashes().items():
        say(f'program calcs/{nm} SHA-256 {v}')
    say(f'data {R5.rel(R5.REAL_DATA)} SHA-256 {X.data_sha}')
    for f in (W.SENS_TXT, FULL_TXT, LOW_TXT, W.BUILD_CHECK, W.READ_HASHES):
        say(f'record {R5.rel(f)} SHA-256 {R5.sha_file(f)}')


def say_opened():
    say('large table files opened, by directory: ' + '; '.join(f'{k} {len(v)}' for k, v in sorted(OPENED.items())))


def gates_mode():
    ok = False
    try:
        X = S.setup()
        say_head(X, 'GATES of the look on tables built at shares of 0.15, 0.05 and 0: only tables read by earlier looks are opened')
        say('')
        say('THE STORED TABLES')
        verify_stored('wb4q', (0.20,))
        verify_stored('wb1q', (0.10, 0.15))
        L4, LN = W.gates(X, W.new_source())
        RESULT['g1'] = RESULT['g2'] = True                   # gates() raises at the first that fails
        P = {0.10: LN, 0.20: L4}
        g3(X, P)
        g4(X)
        cont = g5()
        g6(X, P)
        g7(X, cont)
        g8()
        g9(X, P, cont)
        say('')
        S.say_guard()
        S.say_tables()
        say_opened()
        gate('g8', not any(k.startswith(tuple(x.replace(os.sep, '/').rstrip('/') for x in SEALED)) for k in OPENED),
             'no table of the three new shares was opened')
        ok = set(RESULT) == {f'g{i}' for i in range(1, 10)} and all(RESULT.values())
    except (Exception, SystemExit) as e:
        say(f'STOPPED: FAIL: {type(e).__name__}: {clean(e)}')
    S.end_line()
    say('gates: ' + ', '.join(f'{k} {"PASS" if v else "FAIL"}' for k, v in RESULT.items()))
    say(f'RESULT: {"PASS" if ok else "FAIL"}')
    write_gates('\n'.join(S.LINES) + '\n')
    sys.exit(0 if ok else 1)


def refusals(gates_text, now, plan, record):
    """why the run may not start; now {program: SHA-256 at this moment}"""
    why = []
    if gates_text is None or gates_text.rstrip('\n').split('\n')[-1] != 'RESULT: PASS':
        why.append('data/dr4_wt_read_gates.txt is absent or does not end with RESULT: PASS')
    else:
        was = dict(re.findall(r'^program calcs/(\S+) SHA-256 ([0-9a-f]{64})$', gates_text, re.M))
        bad = [k for k in now if was.get(k) != now[k]]
        if bad:
            why.append('the gates were made with another version of ' + ', '.join(bad))
    if not plan:
        why.append('data/dr4_wt_read_plan_public.txt is absent: the plan is not public')
    if record:
        why.append('data/dr4_wt_read.txt exists: the run is made once and never overwritten')
    return why


def run_mode():
    gt = io.open(OUT_GATES, encoding='utf-8').read() if os.path.exists(OUT_GATES) else None
    why = refusals(gt, program_hashes(), os.path.exists(PLAN_PUBLIC), os.path.exists(OUT_RUN))
    why += [f'the record of the check of the build at a share of {sw(s)} is not PASS' for s in NEW if not build_check(s)]
    if why:
        sys.exit('dr4_wt_read: refused, nothing is computed and nothing is written: ' + '; '.join(why))
    with open(OUT_RUN, 'xb') as fo:
        S.LINES = Record(fo)
        try:
            X = S.setup()
            say_head(X, 'THE STATISTIC OF WB5 ON TABLES BUILT AT SHARES OF 0.15, 0.05 AND 0 ON THE GRID OF THE READ')
            for f in (OUT_GATES, PLAN_PUBLIC):
                say(f'record {R5.rel(f)} SHA-256 {R5.sha_file(f)}')
            say('')
            say('TABLES READ BY EARLIER LOOKS')
            verify_stored('wb4q', (0.20,))
            verify_stored('wb1q', (0.10, 0.15))
            L4, LN = W.gates(X, W.new_source())
            P = {0.10: LN, 0.20: L4}
            rec, st = W.short_record(0.15, 0.15), stored_015(X)
            e = max(float(np.max(np.abs(st[r] - rec[r]))) for r in READINGS)
            say('')
            say(f'  stored tables at 0.15 on the shorter grid against data/dr4_ws_sens.txt: largest difference {e:.1e}, line {PRINTED:g}')
            if not e <= PRINTED:
                raise Failed('the stored tables at 0.15 do not return the recorded values')
            cont = continued()
            say('')
            say('THE NEW TABLES (SHA-256 as written by the builder at the end of each build, computed again here)')
            RUN['open'] = True           # the record exists with its header
            for s in NEW:
                src = new_source(s)
                W.verify(src)
                for nm, (n, h) in src.hashes.items():
                    say(f'    {nm} {n} bytes SHA-256 {h}')
                P[s] = {r: W.load_new(X, src, *r) for r in READINGS}
            say('')
            RUN['printed'] = True
            say(MARKER)
            V = variants(X, P, st, cont)
            say('')
            S.say_guard()
            S.say_tables()
            say_opened()
            S.end_line()
            sentences(V)
            say('END OF THE RECORD')
        except BaseException as e:
            say(f'STOPPED: {type(e).__name__}: {clean(e)}')
            say('values of the new tables ' + ('MAY HAVE BEEN PRINTED: nothing is repeated without the author\'s word' if RUN['printed']
                                               else 'had not been printed when it stopped'))
            sys.exit(1)
    print(f'written data/dr4_wt_read.txt SHA-256 {R5.sha_file(OUT_RUN)}')


if __name__ == '__main__':
    MODES = dict(gates=gates_mode, run=run_mode)
    if len(sys.argv) != 2 or sys.argv[1] not in MODES:
        sys.exit('usage: py -X utf8 calcs/dr4_wt_read.py gates | run')
    MODES[sys.argv[1]]()
