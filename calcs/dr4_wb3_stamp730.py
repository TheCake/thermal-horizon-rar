# -*- coding: utf-8 -*-
"""
WB3, THE TABLES OF H0 = 73.0: THE NODE VALUES OF THE TWO LONGER GRIDS WRITTEN INTO THE SMALL TABLE FILE.

The builder (calcs/stage9i_finealpha.py through calcs/dr4_wb3_tables.py) stores the arrays of a table but not the node
values of the companion scale and of the second width; the join program stores them (keys KW, WS) in the tables of
H0 = 67.4 that it writes, and the decision program refuses a table of this test without them. The six tables of
H0 = 73.0 were built in one piece and never passed through the join, so they lack the two keys
(data/dr4_wb3_join_check730_run1_FAIL.txt: 6 of 30 checks failed on exactly this). This program adds the two keys.

For each population P of 31, 101, 202, 303, 404, 505 it requires, before it writes anything:
  (a) the build's console data/dr4_wb3_tables_console_wb3q730w20rnp<P>.txt holds, once each, the two lines of the
      printed source diff that set the grids of the build,
          +KW_GRID = np.array([0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0])
          +WS2_GRID = np.array([0.0, 0.045, 0.1, 0.2, 0.3, 0.45])
      no other line of that diff beginning with + or - apart from the two removed lines and the two file names, the tag
      of this table, and the builder's line 'saved:';
  (b) the small file has no key KW or WS; its STD has 7 scale nodes (axis 5) and 6 widths (axis 7); the large file
      (lpp) has 7 and 6 on the same axes.
Then it writes a new small file with every stored array unchanged and the two keys added (as the join program does it:
numpy savez), reads it back, requires every earlier array equal (dtype, shape, values, NaN alike; object arrays element
by element) and the two keys equal to the grids, keeps the built file beside it under the name
data/stage9i_tables_t3wb3q730w20rnp<P>_<P>_BE.built.npz, and puts the new file in its place. The large file is not
touched (its SHA-256 before and after is printed). Nothing else is read or written; no random number.

Record: data/dr4_wb3_stamp730.txt; never overwritten. A population already stamped stops the run.
Run: py -X utf8 calcs/dr4_wb3_stamp730.py
"""
import sys
import os
sys.dont_write_bytecode = True
import hashlib
import time
import numpy as np

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb3_stamp730.py')), 'run from the repository root'
POPS = ('31', '101', '202', '303', '404', '505')
KW = (0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0)
WS = (0.0, 0.045, 0.1, 0.2, 0.3, 0.45)
LINE_KW = '+KW_GRID = np.array([0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0])'
LINE_WS = '+WS2_GRID = np.array([0.0, 0.045, 0.1, 0.2, 0.3, 0.45])'
OUT = 'data/dr4_wb3_stamp730.txt'
L, OKS = [], []


def p(s=''):
    L.append(s)
    print(s, flush=True)


def chk(name, ok, txt):
    OKS.append((name, bool(ok)))
    p(f'CHECK {name}: {txt} -> {"PASS" if ok else "FAIL"}')
    return bool(ok)


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def same(a, b):
    a, b = np.asarray(a), np.asarray(b)
    if a.dtype != b.dtype or a.shape != b.shape:
        return False
    if a.dtype == object:
        return all(same(x, y) for x, y in zip(a.ravel(), b.ravel()))
    if a.dtype.kind in 'fc':
        return bool(np.array_equal(a, b, equal_nan=True))
    return bool(np.array_equal(a, b))


def diff_lines(con):
    """the + / - lines of the printed source diff of the build (between 'diff (twin -> new):' and the next line that
    names the program), file-name lines apart"""
    t = con.splitlines()
    i = next(k for k, x in enumerate(t) if x.startswith('diff (twin -> new):'))
    j = next(k for k in range(i + 1, len(t)) if t[k].startswith('dr4_wb3_tables:'))
    return [x for x in t[i + 1:j] if x[:1] in '+-' and not x.startswith(('---', '+++'))]


def main():
    if os.path.exists(OUT):
        sys.exit(f'{OUT} exists; nothing is overwritten')
    t0 = time.time()
    p('WB3 TABLES, H0 73.0: THE NODE VALUES KW AND WS WRITTEN INTO THE SMALL TABLE FILES (calcs/dr4_wb3_stamp730.py)')
    p(f'machine clock at start {time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())} UTC; program SHA-256 '
      f'{sha(os.path.join("calcs", "dr4_wb3_stamp730.py"))}')
    p(f'grids: companion scale {list(KW)}; second width {list(WS)} km/s')
    plan = []
    for P in POPS:
        tag = f'wb3q730w20rnp{P}'
        zf = f'data/stage9i_tables_t3{tag}_{P}_BE.npz'
        lf = f'data/stage9i_lpp_t3{tag}_{P}_BE.npy'
        bf = f'data/stage9i_tables_t3{tag}_{P}_BE.built.npz'
        cf = f'data/dr4_wb3_tables_console_{tag}.txt'
        present = all(os.path.isfile(x) for x in (zf, lf, cf)) and not os.path.exists(bf)
        if not chk(f'present-{tag}', present, f'{zf}, {lf}, {cf} exist and {bf} does not'):
            continue
        con = open(cf, encoding='utf-8', errors='replace').read()
        dl = diff_lines(con)
        plus = [x for x in dl if x.startswith('+')]
        minus = [x for x in dl if x.startswith('-')]
        ok_a = (sorted(plus) == sorted([LINE_KW, LINE_WS]) and len(minus) == 2
                and minus[0].startswith('-KW_GRID = ') and minus[1].startswith('-WS2_GRID = ')
                and f'tag {tag},' in con and any(x.startswith('saved:') for x in con.splitlines()))
        chk(f'console-{tag}', ok_a, f'the build\'s printed diff adds {plus} and removes {minus}; tag and the line saved: present')
        with np.load(zf, allow_pickle=True) as z:
            keys = list(z.files)
            std = tuple(z['STD'].shape)
        lsh = tuple(np.load(lf, mmap_mode='r').shape)
        ok_b = ('KW' not in keys and 'WS' not in keys and std[5] == len(KW) and std[7] == len(WS)
                and lsh[5] == len(KW) and lsh[7] == len(WS))
        chk(f'file-{tag}', ok_b, f'keys {sorted(keys)}; STD {std}; lpp {lsh}')
        if ok_a and ok_b:
            plan.append((tag, zf, lf, bf))
    if len(plan) != len(POPS) or not all(ok for _, ok in OKS):
        p('a requirement fails: nothing written to any table')
    else:
        for tag, zf, lf, bf in plan:
            s_z, s_l = sha(zf), sha(lf)
            with np.load(zf, allow_pickle=True) as z:
                old = {k: z[k] for k in z.files}
            out = dict(old)
            out['KW'] = np.array(KW)
            out['WS'] = np.array(WS)
            tmp = zf[:-4] + '.stamp.partial.npz'
            np.savez(tmp, **out)
            with np.load(tmp, allow_pickle=True) as z:
                new = {k: z[k] for k in z.files}
            eq = [k for k in old if k in new and same(old[k], new[k])]
            ok = (sorted(new) == sorted(list(old) + ['KW', 'WS']) and len(eq) == len(old)
                  and tuple(float(x) for x in new['KW']) == KW and tuple(float(x) for x in new['WS']) == WS)
            if not chk(f'readback-{tag}', ok, f'{len(eq)} of {len(old)} earlier arrays equal in the new file; KW '
                       f'{[float(x) for x in new["KW"]]}; WS {[float(x) for x in new["WS"]]}'):
                os.remove(tmp)
                continue
            os.replace(zf, bf)
            os.replace(tmp, zf)
            chk(f'placed-{tag}', sha(bf) == s_z and sha(lf) == s_l and os.path.isfile(zf),
                f'the built file kept as {bf} with its SHA-256; the large file unchanged')
            p(f'  {tag}: built small file SHA-256 {s_z} ({bf}); new small file SHA-256 {sha(zf)} ({zf}); large file '
              f'SHA-256 {s_l} ({lf})')
    n = sum(ok for _, ok in OKS)
    good = n == len(OKS) and len(OKS) == 5*len(POPS)
    p(f'checks: {n} of {len(OKS)} PASS (expected {5*len(POPS)}); run time {time.time() - t0:.0f} s')
    p(f'VERDICT: {"PASS" if good else "FAIL"}')
    with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(L) + '\n')
    sys.exit(0 if good else 1)


if __name__ == '__main__':
    main()
