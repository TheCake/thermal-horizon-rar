# -*- coding: utf-8 -*-
"""
THE STATISTIC OF WB5 ON TABLES BUILT AT A SHARE OF 0.10 ON THE GRID OF THE READ.

The look planned in DR4-WB5-LOOK.md on 2026-12-24 ("tables built at a share of 0.10 on the read's grid; plan", 10:43 UTC).
This is a description of data already read, made after the registered T is known: it names no letter, fills no cell and
changes no record. No simulated sky is drawn, so no variant has a rate of wrong outcomes.

The frozen programs, calcs/dr4_ws_sens.py (the second look) and calcs/dr4_ws_build.py (the build of the new tables: its
file names, node lists and directory) are imported as libraries; no mode and no writer of theirs is called. Data, per-bin
log likelihoods, T, S, G, ln Z per hypothesis, best nodes, cuts and splices are those of calcs/dr4_ws_sens.py.

One name of a frozen module is replaced in memory while the new tables are loaded, and put back after: kw_declared, the
function that names the companion motion factors of a table by its tag. It does not know the tag ws4q; for that tag it
answers with the list of calcs/dr4_ws_build.py. The factors and widths stored in each new table are also compared by value.

Modes:
  py -X utf8 calcs/dr4_ws_full.py rehearse  the whole path with the read's own tables (share 0.20) in place of the new
                                            ones; every number must return a stored one -> data/dr4_ws_full_rehearsal.txt
  py -X utf8 calcs/dr4_ws_full.py gates     gates g1 and g2 of the plan on the new tables -> data/dr4_ws_full_gates.txt
  py -X utf8 calcs/dr4_ws_full.py run       once: the gates again, then variants F1 to F4 -> data/dr4_ws_full.txt
"""
import contextlib
import copy
import hashlib
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv
sys.argv = [os.path.join(HERE, 'dr4_ws_sens.py')]
import dr4_ws_sens as S                  # noqa: E402  as a library: its modes run only under its own name
import dr4_ws_build as B                 # noqa: E402  as a library: names, node lists, directory
sys.argv = _argv
import numpy as np                       # noqa: E402

R5, D, F = S.R5, S.D, S.F
say, rname, READINGS, Failed = S.say, S.rname, S.READINGS, S.Failed
FULL, SHARED = S.G_READ, S.G_SHARED
SENS_TXT = os.path.join(S.DATA, 'dr4_ws_sens.txt')
SENS_SHA = '4dcc489bccedec743306a45d47ec6f99a7ca0d4930ebba3fdb4a65c4079e9243'
SENS_SELF = os.path.join(S.DATA, 'dr4_ws_sens_selftest.txt')
BUILD_CHECK = os.path.join(S.DATA, 'dr4_ws_build_check.txt')
READ_HASHES = os.path.join(S.DATA, 'dr4_wb4_tables.sha256')
OUT_REH = os.path.join(S.DATA, 'dr4_ws_full_rehearsal.txt')
OUT_GATES = os.path.join(S.DATA, 'dr4_ws_full_gates.txt')
OUT_RUN = os.path.join(S.DATA, 'dr4_ws_full.txt')
OVERWRITE = {OUT_REH: True, OUT_GATES: True, OUT_RUN: False}      # the only names this program writes
TOL = 1e-6
PRINTED = 0.5e-4 + TOL                   # half a unit of the last printed decimal of a record
D_LINE = 5.0
NUM = r'([-+]?[0-9.]+)'
FREE_ALL = S.all_offsets(len(S.FPM14))
BEYOND = 'with tables built on the grid of the read, the three numbers of the rule stay beyond their thresholds at a share of 0.10'
NOT_BEYOND = ('with tables built on the grid of the read, the three numbers of the rule do not all stay beyond their thresholds '
              'at a share of 0.10')
END_NOT = 'the end of the shorter grid at 1.4 is not what carried the numbers at this share'


def clean(e):
    """an error message without local paths, ASCII"""
    s = str(e)
    for v in (B.OUT, B.OUT.replace('/', '\\')):
        s = s.replace(v, '<tables>')
    return R5.mask(s).encode('ascii', 'replace').decode()


def write_text(path, text):
    """the one writer of this program; to a temporary name in data/, then renamed"""
    overwrite = OVERWRITE[path]
    tmp = f'{path}.partial{os.getpid()}'
    with open(tmp, 'xb') as fo:
        fo.write(text.encode('ascii'))
        fo.flush()
        os.fsync(fo.fileno())
    if overwrite:
        os.replace(tmp, path)
    else:
        os.rename(tmp, path)             # refuses an existing destination on Windows


# ------------------------------------------------------------ the new tables (or, in the rehearsal, the read's in their place)
class Source:
    """where the tables under study lie: tag set, share, directory, {file name: (bytes, SHA-256)}"""
    def __init__(self, tagset, share, root, hashes):
        self.tagset, self.share, self.root, self.hashes = tagset, share, root.replace('\\', '/'), hashes

    def tag(self, h, p):
        return f'{self.tagset}{h}w{int(round(self.share*100)):02d}rnp{p}'


def parse_check(txt):
    """{file name: (bytes, SHA-256)} of the record of the build's check; refused unless its last line is RESULT: PASS"""
    lines = txt.rstrip('\n').split('\n')
    if lines[-1] != 'RESULT: PASS':
        raise Failed('the record of the check of the build does not end in RESULT: PASS')
    res = {}
    for ln in lines:
        m = re.fullmatch(r'  (\S+) (\d+) bytes SHA-256 ([0-9a-f]{64})', ln)
        if m:
            if m.group(1) in res:
                raise Failed(f'{m.group(1)} is twice in the record of the check of the build')
            res[m.group(1)] = (int(m.group(2)), m.group(3))
    return res


def new_source():
    if not os.path.exists(BUILD_CHECK):
        raise Failed('data/dr4_ws_build_check.txt does not exist')
    src = Source('ws4q', 0.10, B.OUT, parse_check(io.open(BUILD_CHECK, encoding='utf-8').read()))
    assert all(src.tag(h, p) == B.tag_of(h, p) for h in B.H0S for p in B.POPS)
    return src


def verify(src):
    """the SHA-256 of the two files of each of the twelve tables against the record"""
    n = 0
    for h in B.H0S:
        for p in B.POPS:
            tag = src.tag(h, p)
            for nm in B.names(tag, p)[:2]:
                if nm not in src.hashes:
                    raise Failed(f'{nm} is not in the record of the hashes')
                f = f'{src.root}/{nm}'
                if os.path.getsize(f) != src.hashes[nm][0] or R5.sha_file(f) != src.hashes[nm][1]:
                    raise Failed(f'{nm} is not the file of the record (size or SHA-256)')
                n += 1
            with np.load(f'{src.root}/{B.names(tag, p)[0]}', allow_pickle=True) as z:
                if 'KW' not in z.files or 'WS' not in z.files:
                    raise Failed(f'{tag}: companion factors or widths not stored')
                got = tuple(tuple(float(x) for x in z[k]) for k in ('FPM', 'KW', 'WS')) + (float(z['wr']),)
            if got[:3] != (FULL['fpm'], FULL['kw'], FULL['ws']) or abs(got[3] - src.share) > 1e-12:
                raise Failed(f'{tag}: stored noise factors, companion factors, widths or share are not those of the plan')
    say(f'  {n} files of the twelve tables {src.tagset} at a share of {src.share:.2f}: sizes and SHA-256 as recorded; stored '
        'noise factors, companion factors, widths and share as planned')


def kw_declared(tag, old=D.kw_declared):
    return B.KW if tag.startswith('ws4q') else old(tag)


@contextlib.contextmanager
def declared():
    """the frozen loader knows the companion factors of the tag ws4q inside this block only"""
    old = D.kw_declared
    D.kw_declared = kw_declared
    try:
        yield
    finally:
        D.kw_declared = old


def load_new(X, src, h, d):
    """load_L of calcs/dr4_ws_sens.py on the tables of src: only the directory differs"""
    Y = copy.copy(X)
    Y.cfg = dict(X.cfg, root=src.root)
    assert X.lnpi is not None            # the companion nodes of the read's tables, loaded before
    for p in dict(A=F.HALF_A6, B=F.HALF_B6)[D.DIRS[d][3]]:
        f = D.files_of(Y.cfg, src.tag(h, p), p)
        assert (f['t9i'], f['l9i']) == tuple(f'{src.root}/{n}' for n in B.names(src.tag(h, p), p)[:2])
    with declared():
        return S.load_L(Y, src.tagset, src.share, FULL, h, d)


# ------------------------------------------------------------ the records
def five(v):
    return np.array([v['T'], v['S'], v['G'], v['z'][0], v['z'][1]], dtype=float)


def block(title):
    """the lines of one variant of data/dr4_ws_sens.txt"""
    if hashlib.sha256(io.open(SENS_TXT, 'rb').read().replace(b'\r\n', b'\n')).hexdigest() != SENS_SHA:
        raise Failed('data/dr4_ws_sens.txt is not the record of the second look')
    txt = io.open(SENS_TXT, encoding='utf-8').read()
    if txt.count(f'\n{title}\n') != 1:
        raise Failed(f'"{title}" is not once in data/dr4_ws_sens.txt')
    return txt.split(f'\n{title}\n')[1].split('\n\n')[0]


def record(title):
    """{reading: T, S, G, ln Z Newton, ln Z law} of one variant of the outcome of 05:26 UTC, four decimals"""
    rec = {(int(h), 0 if dr == 'A->B' else 1): np.array([float(x) for x in v]) for h, dr, *v in re.findall(
        rf'^  H0 (\d+) (A->B|B->A): T {NUM}; S {NUM}; G \(two nodes\) {NUM}; ln Z Newton {NUM}, law {NUM}$', block(title), re.M)}
    if set(rec) != set(READINGS):
        raise Failed(f'the four readings of "{title}" were not found')
    return rec


def short_record(close, wide):
    if close == wide:
        return record(f'V1 share {close:.2f} in every bin, shared grid')
    return record(f'V2 share {close:.2f} in the close bin, {wide:.2f} in the wide bins, shared grid')


# ------------------------------------------------------------ the gates
def gates(X, src):
    """g1 and g2 of the plan; raises Failed at the first that fails. -> per-bin log likelihoods, full grid, of the read's
    tables and of the new ones"""
    say('')
    say('GATE g1: the read\'s tables (wb4q, share 0.20), full grid, against data/dr4_wb5_read.txt to the four printed decimals')
    rec, L4, ok = S.record_values(X.rec_txt), {}, True
    for r in READINGS:
        L4[r] = S.load_L(X, 'wb4q', 0.20, FULL, *r)
        v = S.stats([L4[r]], X.pairs, X.lp)
        got = tuple(f'{v[k]:+.4f}' for k in 'TSG')
        ok = ok and got == rec[r]
        say(f'  {rname(*r)}: T {got[0]} S {got[1]} G {got[2]}; record T {rec[r][0]} S {rec[r][1]} G {rec[r][2]}: '
            f'{"equal" if got == rec[r] else "DIFFERENT"}')
    say(f'GATE g1: {"PASS" if ok else "FAIL"}')
    if not ok:
        raise Failed('gate g1')
    say('')
    say(f'GATE g2: the tables {src.tagset} at a share of {src.share:.2f} cut to the shared grid, against the outcome of 05:26 UTC')
    verify(src)
    say(f'  T, S, G and both ln Z against values recomputed by the path of calcs/dr4_ws_sens.py from the tables wb1q (line '
        f'{TOL:g}), and the recomputed')
    say(f'  values against data/dr4_ws_sens.txt, which has four decimals (line: half a unit of the last, plus {TOL:g})')
    LN, w_new, w_rec = {}, 0.0, 0.0
    rec = short_record(src.share, src.share)
    for r in READINGS:
        LN[r] = load_new(X, src, *r)
        v = S.stats([S.cut(LN[r], FULL, SHARED)], X.pairs, X.lp)
        old = S.stats([S.cut(S.load_L(X, S.TAG_SET[src.share], src.share, S.G_FIRST, *r), S.G_FIRST, SHARED)], X.pairs, X.lp)
        a, b = float(np.max(np.abs(five(v) - five(old)))), float(np.max(np.abs(five(old) - rec[r])))
        if not (np.isfinite(a) and np.isfinite(b)):
            raise Failed('gate g2: a value that is not finite')
        w_new, w_rec = max(w_new, a), max(w_rec, b)
        say(f'  {rname(*r)}: T {v["T"]:+.4f} S {v["S"]:+.4f} G {v["G"]:+.4f}; largest difference from the recomputed values '
            f'{a:.1e}; of those from the record {b:.1e}')
    ok = w_new <= TOL and w_rec <= PRINTED
    say(f'GATE g2: {"PASS" if ok else "FAIL"} (largest differences {w_new:.2e} and {w_rec:.2e})')
    if not ok:
        raise Failed('gate g2')
    return L4, LN


# ------------------------------------------------------------ the variants
def best_text(nd, X):
    """the best node on every axis but the share, by value, * at an end of the full grid"""
    return S.node_text(dict(nd, w=0), X, FULL, [(0.0, 0.0)]).split('; ', 1)[1]


def ends(text):
    """the axes of a best node that carry the mark, by value"""
    res = []
    for part in text.split('; '):
        q = re.match(r'Q\d ', part)
        for ax, v in re.findall(r'(minus fc_c|fc_c|fc_w|ff|kw|ws|fpm|wide|sq) ([-+0-9.e]+)\*', part):
            res.append((q.group(0) if q else '') + f'{ax} {v}')
    assert len(res) == text.count('*')
    return res


def variant(X, name, make, share_text, free=False, short=None):
    """one variant in the four readings. make(reading) -> list of arrays, share_text one text per array; free: G, ln Z and
    the best nodes with the noise factor of the wide pairs entirely free; short: the record on the shorter grid, for d"""
    say('')
    say(name)
    res = {}
    for r in READINGS:
        Ls = make(r)
        assert len(Ls) == len(share_text)
        v = res[r] = S.stats(Ls, X.pairs, X.lp, offs=(FREE_ALL,) if free else ())
        z = v['z']
        s = f'  {rname(*r)}: T {v["T"]:+.4f}; S {v["S"]:+.4f}; G (two nodes) {v["G"]:+.4f}'
        if free:
            z, v['Gfree'] = v['free'][0]
            s += f'; G (all nodes) {v["Gfree"]:+.4f}'
        v['zshow'] = z
        say(s + f'; ln Z Newton {z[0]:.4f}, law {z[1]:.4f}')
        for ai in (0, 1):
            nd = S.best_free(Ls[0], X.pairs, ai, FREE_ALL) if free else D.profile_fit(Ls, X.pairs, ai, S.ALLB, S.ALLB)[1][0]
            v[S.HYP[ai]] = best_text(nd, X)
            say(f'    best {S.HYP[ai]}: share {share_text[nd["w"]]}; {v[S.HYP[ai]]}')
        if short is not None:
            v['short'] = short[r]
            v['d'] = float(v['T'] - short[r][0])
            say(f'    d = {v["d"]:+.4f} (T on the full grid minus {short[r][0]:+.4f} on the shorter grid)')
    say(f'  thresholds (T <= -10, S < 0, G <= -5, G with two nodes) met in all four readings: '
        f'{"yes" if all(S.met(v) for v in res.values()) else "NO"}')
    if free:
        say('  thresholds with G of all nodes in the place of G met in all four readings: '
            f'{"yes" if all(S.met(dict(v, G=v["Gfree"])) for v in res.values()) else "NO"}')
    return res


def arrays(L4, LN):
    """the arrays of every variant, per reading; L4 the tables at 0.20, LN those at the share under study"""
    A = {}
    for r in READINGS:
        new_wide, new_close = S.splice(L4[r], LN[r]), S.splice(LN[r], L4[r])      # splice(close bin from, wide bins from)
        A[r] = {'F1': [LN[r]], 'F2 wide': [new_wide], 'F2 close': [new_close], 'F3 two': [LN[r], L4[r]],
                'F3 four': [LN[r], new_wide, new_close, L4[r]], 'F4': [LN[r]]}
    return A


def variants(X, src, L4, LN):
    n = src.share
    say('')
    say('HOW TO READ THE LINES. Newton = amplitude 0, law = amplitude 1; T = ln Z law - ln Z Newton, so negative favours '
        'Newton.')
    say('Best nodes (largest likelihood over all four bins, clean strata, flat): fc_c, fc_w companion fraction of close and '
        'wide pairs; ff far-field share;')
    say('kw companion motion factor; ws second width (km/s); per stratum fpm noise factor and sq spread. * = an end of its '
        'grid (ff, and the share in F3,')
    say('have two nodes only, so they always carry the mark; 0 is a natural lower end of fc, ws and sq). ln Z is an '
        'unnormalised sum over the grid nodes.')
    say(f'Full grid: fpm {" ".join(f"{x:g}" for x in FULL["fpm"])}; kw {" ".join(f"{x:g}" for x in FULL["kw"])}; '
        f'ws {" ".join(f"{x:g}" for x in FULL["ws"])}')
    say('d uses the values of data/dr4_ws_sens.txt, which have four decimals')

    def two(c, w, m=''):
        return f'close {c:g}{m} wide {w:g}{m}'
    A = arrays(L4, LN)
    V = {}
    V['F1'] = variant(X, f'F1 share {n:.2f} in every bin, full grid', lambda r: A[r]['F1'], [two(n, n)], short=short_record(n, n))
    V['F2 wide'] = variant(X, f'F2 share 0.20 in the close bin, {n:.2f} in the wide bins, full grid', lambda r: A[r]['F2 wide'],
                           [two(0.2, n)], short=short_record(0.20, n))
    V['F2 close'] = variant(X, f'F2 the reverse: share {n:.2f} in the close bin, 0.20 in the wide bins, full grid',
                            lambda r: A[r]['F2 close'], [two(n, 0.2)], short=short_record(n, 0.20))
    V['F3 two'] = variant(X, f'F3 flat average of the evidence over the shares {n:.2f} and 0.20, one share for all bins, full '
                          'grid (best node: over the two)', lambda r: A[r]['F3 two'], [two(n, n, '*'), two(0.2, 0.2, '*')])
    V['F3 four'] = variant(X, 'F3 flat average of the evidence over the four combinations of F1, F2 and the registered '
                           'setting, full grid (best node: over the four)',
                           lambda r: A[r]['F3 four'],
                           [two(n, n, '*'), two(0.2, n, '*'), two(n, 0.2, '*'), two(0.2, 0.2, '*')])
    V['F4'] = variant(X, 'F4 the tables of F1, the noise factor of the wide pairs entirely free of that of the close pairs '
                      '(ln Z and best nodes with that freedom)', lambda r: A[r]['F4'], [two(n, n)], free=True)
    return V


# ------------------------------------------------------------ the reading fixed in the plan
def sentence_rule(res):
    bad = [r for r in READINGS if not S.met(res[r])]
    if not bad:
        return BEYOND
    return NOT_BEYOND + ': ' + '; '.join(f'{rname(*r)} T {res[r]["T"]:+.4f}, S {res[r]["S"]:+.4f}, G {res[r]["G"]:+.4f}'
                                         for r in bad)


def direction(one, x):
    """where a change x of T leads, seen from the value on the shorter grid"""
    if x == 0:
        return 'no change'
    if x*one['short'][0] >= 0:
        return 'away from zero'
    if one['T']*one['short'][0] < 0:
        return 'toward zero and past it, to T ' + format(one['T'], '+.4f')
    return 'toward zero'


def sentence_end(res):
    ds = {r: res[r]['d'] for r in READINGS}
    big = max(abs(x) for x in ds.values())
    if all(abs(x) <= D_LINE for x in ds.values()):
        return END_NOT
    return f'the end of the shorter grid moved T by up to {big:.4f} at this share: ' + '; '.join(
        f'{rname(*r)} {x:+.4f} ({direction(res[r], x)})' for r, x in ds.items())


def reading(V):
    say('')
    say('THE READING FIXED IN THE PLAN (F1; F2, F3 and F4 stand beside it and have no sentence)')
    say('  ' + sentence_rule(V['F1']))
    say('  ' + sentence_end(V['F1']))
    say('  best nodes of F1 that sit on an end of the full grid, axis and value:')
    for r in READINGS:
        say(f'    {rname(*r)}: ' + '; '.join(f'{h} {", ".join(ends(V["F1"][r][h])) or "none"}' for h in S.HYP))


# ------------------------------------------------------------ the rehearsal
def rehearsal_source():
    """the read's tables, with their recorded hashes brought to the form of the record of the build's check"""
    rows = [ln.split() for ln in io.open(READ_HASHES, encoding='utf-8').read().split('\n') if ln.strip()]
    lines = [f'  {os.path.basename(f)} {os.path.getsize(os.path.join(R5.ROOT, f))} bytes SHA-256 {s}' for s, f in rows]
    txt = '\n'.join(lines + ['RESULT: PASS']) + '\n'
    src = Source('wb4q', 0.20, S.DATA, parse_check(txt))
    refused = 0
    for bad in (txt.replace('RESULT: PASS', 'RESULT: FAIL'), '\n'.join(lines) + '\n', txt + lines[0] + '\n', lines[0] + '\n' + txt):
        try:
            parse_check(bad)
        except Failed:
            refused += 1
    try:                                 # one wrong hash in the first file
        nm = B.names(src.tag('674', '31'), '31')[0]
        ECHO, S.ECHO['on'] = S.ECHO['on'], False
        verify(Source('wb4q', 0.20, S.DATA, dict(src.hashes, **{nm: (src.hashes[nm][0], '0'*64)})))
    except Failed:
        refused += 1
    finally:
        S.ECHO['on'] = ECHO
    need(refused == 5, f'records of the check that must be refused (ending, no ending, line after it, a file twice, a wrong '
         f'hash): {refused} of 5 refused')
    return src


def need(ok, what):
    say(f'  {what}: {"PASS" if ok else "FAIL"}')
    if not ok:
        raise Failed(what)


def rehearse_parts():
    """the parts that the read's tables cannot exercise: the names and factors of the tag ws4q, and the two sentences"""
    say('')
    say('PARTS THAT THE STAND-IN TABLES DO NOT REACH')
    src = Source('ws4q', 0.10, 'X:/tables', {})
    ok = True
    for h in B.H0S:
        for p in B.POPS:
            f = D.files_of(dict(root=src.root), src.tag(h, p), p)
            ok = ok and src.tag(h, p) == B.tag_of(h, p) and \
                (f['t9i'], f['l9i']) == tuple(f'{src.root}/{x}' for x in B.names(B.tag_of(h, p), p)[:2]) and \
                os.path.join(D.ROOT, f['l9i']) == f['l9i']
    need(ok, 'tags and file names of the new tables, frozen loader against calcs/dr4_ws_build.py')
    old = D.kw_declared
    with declared():
        ok = D.kw_declared('ws4q674w10rnp31') == FULL['kw'] and D.kw_declared('wb4q674w20rnp31') == FULL['kw'] and \
            D.kw_declared('wb1q674w10rnp31') == S.G_FIRST['kw']
    need(ok and D.kw_declared is old, 'companion factors by tag, and the frozen function in its place afterwards')
    need((B.FPM_LOW + B.FPM_UP, B.KW, B.WS) == (FULL['fpm'], FULL['kw'], FULL['ws']), 'grid of the build equal to the grid of the read')

    def made(T=-30.0, Sv=-30.0, G=-30.0, d=0.0, last=None):
        res = {r: dict(T=T, S=Sv, G=G, d=d, short=[T - d]) for r in READINGS}
        res[READINGS[3]].update(last or {})
        return res
    a = [sentence_rule(made(-10.0, -0.1, -5.0)) == BEYOND] + [
        sentence_rule(made(last=x)).startswith(NOT_BEYOND + ': H0 730 B->A') for x in (dict(T=-9.99), dict(S=0.0), dict(G=-4.99))]
    b = [sentence_end(made(d=5.0)) == END_NOT, sentence_end(made(d=-5.0)) == END_NOT]
    s = sentence_end(made(d=2.0, last=dict(T=-30.0, d=-7.5, short=[-22.5])))
    b += [s.startswith('the end of the shorter grid moved T by up to 7.5000 at this share'), s.count('(toward zero)') == 3,
          s.count('(away from zero)') == 1]
    s = sentence_end(made(d=2.0, last=dict(T=3.0, d=37.0, short=[-34.0])))
    b += [s.count('(toward zero and past it, to T +3.0000)') == 1, s.count('(toward zero)') == 3]
    need(all(a + b), f'the two outcomes of each sentence on made-up numbers, {len(a + b)} cases')


def rehearse_order(X, L4):
    """with one share everywhere an exchange of close and wide bins would not show: the arrays of F1 to F3 are formed here
    from two shares on the shorter grid (the read's tables cut, and the stored tables at 0.10) and compared with the record"""
    say('')
    say('WHICH TABLES GO WHERE: the arrays of F1 to F3 formed on the shorter grid from the stored tables at 0.20 and 0.10,')
    say('T, S, G and both ln Z against data/dr4_ws_sens.txt (F3: ln Z against the flat average of the recorded evidences)')
    A = arrays({r: S.cut(L4[r], FULL, SHARED) for r in READINGS},
               {r: S.cut(S.load_L(X, S.TAG_SET[0.10], 0.10, S.G_FIRST, *r), S.G_FIRST, SHARED) for r in READINGS})
    rec = {(c, w): short_record(c, w) for c in (0.10, 0.20) for w in (0.10, 0.20)}
    for k, cw in (('F1', (0.10, 0.10)), ('F2 wide', (0.20, 0.10)), ('F2 close', (0.10, 0.20))):
        e = max(float(np.max(np.abs(five(S.stats(A[r][k], X.pairs, X.lp)) - rec[cw][r]))) for r in READINGS)
        need(e <= PRINTED, f'{k}: close bin {cw[0]:.2f}, wide bins {cw[1]:.2f} (largest difference {e:.1e})')
    for k, cws in (('F3 two', ((0.10, 0.10), (0.20, 0.20))), ('F3 four', ((0.10, 0.10), (0.20, 0.10), (0.10, 0.20), (0.20, 0.20)))):
        e = max(float(np.max(np.abs(S.stats(A[r][k], X.pairs, X.lp)['z'] - S.mean_z([rec[c][r][3:] for c in cws]))))
                for r in READINGS)
        need(e <= PRINTED, f'{k}: average over {len(cws)} (largest difference {e:.1e})')


def rehearse_compare(X, V):
    """every number of the stand-in run against a stored one"""
    say('')
    say('THE STAND-IN RUN AGAINST THE RECORDS (nothing here is a result)')
    rec = S.record_values(X.rec_txt)
    for k in ('F1', 'F2 wide', 'F2 close', 'F3 two', 'F3 four'):
        need(all(tuple(f'{V[k][r][x]:+.4f}' for x in 'TSG') == rec[r] for r in READINGS),
             f'{k}: T, S, G of the registered read to four decimals, four readings')
    title = 'THE REGISTERED SETTING (no variant): share 0.20, the read\'s tables, full grid'
    free = 'V4 noise factor of the wide pairs free, all nodes; share 0.20, the read\'s tables, full grid'
    for k, t in (('F1', title), ('F2 wide', title), ('F2 close', title), ('F3 two', title), ('F3 four', title), ('F4', free)):
        txt = block(t)
        z = re.findall(rf'; ln Z Newton {NUM}, law {NUM}$', txt, re.M)
        nodes = re.findall(r'^    best (Newton|law): share close \S+ wide \S+; (.*)$', txt, re.M)
        got = [(f'{V[k][r]["zshow"][0]:.4f}', f'{V[k][r]["zshow"][1]:.4f}') for r in READINGS]
        need(got == z and [(h, V[k][r][h]) for r in READINGS for h in S.HYP] == nodes,
             f'{k}: both ln Z to four decimals and the best nodes with their marks, as in data/dr4_ws_sens.txt')
    g = re.findall(rf'; G \(all nodes\) {NUM};', block(free))
    need([f'{V["F4"][r]["Gfree"]:+.4f}' for r in READINGS] == g, 'F4: G with all nodes as in data/dr4_ws_sens.txt')
    cost = {(int(h), 0 if dr == 'A->B' else 1): [float(x) for x in v] for h, dr, *v in re.findall(
        rf'^  H0 (\d+) (A->B|B->A): T {NUM} \({NUM}\); S {NUM} \({NUM}\); G {NUM} \({NUM}\)$',
        io.open(SENS_SELF, encoding='utf-8').read(), re.M)}
    if set(cost) != set(READINGS):
        raise Failed('the cost of the shorter grid was not found in data/dr4_ws_sens_selftest.txt')
    say('  cost of the shorter grid, printed there as shorter minus full; here with the sign of d, full minus shorter:')
    worst = 0.0
    for r in READINGS:
        w = -np.array(cost[r][1::2])
        full = {k: np.array([V[k][r][x] for x in 'TSG']) - V[k][r]['short'][:3] for k in ('F1', 'F2 wide', 'F2 close')}
        assert all(abs(full[k][0] - V[k][r]['d']) < 1e-12 for k in full)
        worst = max([worst] + [float(np.max(np.abs(x - w))) for x in full.values()])
        say(f'    {rname(*r)}: d {V["F1"][r]["d"]:+.4f}, record {w[0] + 0.0:+.4f}; the same difference for S {full["F1"][1]:+.4f}, '
            f'record {w[1] + 0.0:+.4f}; for G {full["F1"][2]:+.4f}, record {w[2] + 0.0:+.4f}')
    need(worst <= 2*PRINTED, f'd of F1 and F2 (and the same for S and G) equal to that cost (largest difference {worst:.1e}; both '
         'records have four decimals)')
    need(END_NOT == sentence_end(V['F1']) and BEYOND == sentence_rule(V['F1']), 'the two sentences of the stand-in run')


# ------------------------------------------------------------ the modes
def say_head(X, title, src):
    say(title)
    say('plan: DR4-WB5-LOOK.md, dated addition of 2026-12-24, 10:43 UTC; a description of data already read: no letter, no cell')
    say('no simulated sky is drawn, so no variant has a rate of wrong outcomes')
    say(f'started {R5.stamp()}')
    for nm in ('dr4_ws_full.py', 'dr4_ws_build.py', 'dr4_ws_sens.py', 'dr4_wb5_read.py', 'dr4_wb5_free.py', 'dr4_wb4_decide.py',
               'dr4_wb1_power_full.py'):
        say(f'program calcs/{nm} SHA-256 {R5.sha_file(os.path.join(HERE, nm))}')
    say(f'data {R5.rel(R5.REAL_DATA)} SHA-256 {X.data_sha}')
    for f in (SENS_TXT, READ_HASHES if src is None else BUILD_CHECK):
        say(f'record {R5.rel(f)} SHA-256 {R5.sha_file(f)}')


def say_foot():
    say('')
    S.say_guard()
    S.say_tables()


def rehearse_mode():
    ok = False
    try:
        X = S.setup()
        say_head(X, 'REHEARSAL of the look on tables built at a share of 0.10: the read\'s own tables (wb4q, share 0.20) stand in '
                 'for the new ones', None)
        say('nothing below is a result at a share of 0.10; the fixed sentences are printed only to rehearse their choice')
        rehearse_parts()
        say('')
        say('THE HASHES')
        src = rehearsal_source()
        L4, LN = gates(X, src)
        V = variants(X, src, L4, LN)
        reading(V)
        rehearse_compare(X, V)
        rehearse_order(X, L4)
        say_foot()
        ok = True
    except (Exception, SystemExit) as e:
        say(f'STOPPED: FAIL: {type(e).__name__}: {clean(e)}')
    S.end_line()
    say(f'RESULT: {"PASS" if ok else "FAIL"}')
    write_text(OUT_REH, '\n'.join(S.LINES) + '\n')
    sys.exit(0 if ok else 1)


def source_or_exit():
    try:
        return new_source()
    except Failed as e:
        sys.exit(f'dr4_ws_full: {clean(e)}; refused, nothing is computed and nothing is written')


def gates_mode():
    src = source_or_exit()
    ok = False
    try:
        X = S.setup()
        say_head(X, 'GATES g1 and g2 of the look on tables built at a share of 0.10; no variant is computed', src)
        gates(X, src)
        say_foot()
        ok = True
    except (Exception, SystemExit) as e:
        say(f'STOPPED: FAIL: {type(e).__name__}: {clean(e)}')
    S.end_line()
    say(f'RESULT: {"PASS" if ok else "FAIL"}')
    write_text(OUT_GATES, '\n'.join(S.LINES) + '\n')
    sys.exit(0 if ok else 1)


def run_mode():
    if os.path.exists(OUT_RUN):
        sys.exit('dr4_ws_full: data/dr4_ws_full.txt exists; the run is made once and never overwritten')
    src = source_or_exit()
    S.ECHO['on'] = False                 # nothing is shown before the record is complete
    try:
        X = S.setup()
        say_head(X, 'THE STATISTIC OF WB5 ON TABLES BUILT AT A SHARE OF 0.10 ON THE GRID OF THE READ', src)
        L4, LN = gates(X, src)
    except (Exception, SystemExit) as e:
        print('\n'.join(S.LINES))
        sys.exit(f'dr4_ws_full: the gates did not pass ({type(e).__name__}: {clean(e)}); no variant is computed, nothing is '
                 'written')
    reading(variants(X, src, L4, LN))
    say_foot()
    S.end_line()
    text = '\n'.join(S.LINES) + '\n'
    write_text(OUT_RUN, text)
    print(text)
    print(f'written data/dr4_ws_full.txt SHA-256 {R5.sha_file(OUT_RUN)}')


if __name__ == '__main__':
    MODES = dict(rehearse=rehearse_mode, gates=gates_mode, run=run_mode)
    if len(sys.argv) != 2 or sys.argv[1] not in MODES:
        sys.exit('usage: py -X utf8 calcs/dr4_ws_full.py rehearse | gates | run')
    MODES[sys.argv[1]]()
