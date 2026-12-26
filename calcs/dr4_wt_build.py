"""Model tables at shares 0.05, 0.00 and 0.15 of very eccentric orbits on the
grid of the registered read (test WB5): calcs/dr4_ws_build.py (which built the
share 0.10 on 2026-12-24) with the share as a parameter. Descriptive; no
existing program is changed.

36 tables, tag ws4q<H>w<S>rnp<P> (S = 05, 00, 15; H = 674, 730; P = 31, 101,
202, 303, 404, 505), 588 cells each, in A:/PhysicsResearch_ws/tables_w<S>.

What is reused and what is new:
  - the node lists, the source, its checks, the build, the guard against
    writing inside the repository, the partial directory and the list of files
    written last are the functions of calcs/dr4_ws_build.py, imported (a
    private copy of the module, B). TWO of its functions are replaced in that
    copy: set_env and logged_env, both below;
  - set_env takes the environment of the stored table at a share of 0.10 and
    then sets ONE variable, T3_ETAWR = '1.05,0.<S>', for every share (0.10 and
    0.15 too, so the identity builds test this path). For a share with a stored
    table (0.10, 0.15, 0.20) the result is compared with the logged environment
    of that table; for another share with the logged environment at 0.10 with
    the one variable replaced;
  - queue, status, stop, check and smoke are new.

Usage (repository root):
  py -X utf8 calcs/dr4_wt_build.py plan           checks for all 36; builds nothing
  py -X utf8 calcs/dr4_wt_build.py smoke          the gates G1 to G5 (four small builds)
  py -X utf8 calcs/dr4_wt_build.py one <S> <H> <P>  one table
  py -X utf8 calcs/dr4_wt_build.py queue [N]      all 36, N side by side (default 6);
                                                  can be started again after any stop
  py -X utf8 calcs/dr4_wt_build.py status         progress (reads only)
  py -X utf8 calcs/dr4_wt_build.py stop           start no more tables; those running finish
  py -X utf8 calcs/dr4_wt_build.py stop now       end the running builds too (their work is lost)
  py -X utf8 calcs/dr4_wt_build.py check <S>      the finished tables of one share
"""
import ctypes
import importlib.util
import io
import json
import os
import re
import shutil
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)


def load_ws():
    """a private copy of calcs/dr4_ws_build.py"""
    sp = importlib.util.spec_from_file_location('dr4_ws_build_copy', os.path.join(HERE, 'dr4_ws_build.py'))
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    return m


WS_SHA = '9f883b2ab94b034d05662fdb131ae3611afb060ae90d00066834dbcf926493f0'
B = load_ws()
assert B.sha256(os.path.join(HERE, 'dr4_ws_build.py')) == WS_SHA, 'calcs/dr4_ws_build.py is not the committed one'
SHARES = ('05', '00', '15')             # the order of the queue
STORED = ('10', '15', '20')             # shares with a stored table wb1q
WSROOT = 'A:/PhysicsResearch_ws'
BIG = 'A:/PhysicsResearch_data'         # the large files of data/ since 2026-12-25
SMOKE_OUT = WSROOT + '/smoke_1227'
SMOKE_TXT = 'data/dr4_wt_build_smoke.txt'
LOG = 'data/dr4_wt_build_log.txt'
QLOCK = WSROOT + '/dr4_wt_queue.lock'
STOP = WSROOT + '/dr4_wt_stop.txt'
MARK = B.MARK
TRIES = 2                               # builds of one table in one queue run
CELL4 = dict(kw=(0.5, 1.4), ws=(0.2,), flow=(0.9,), fup=(16.5,))
SMOKES = {                              # all H0 67.4, population 31
    'g2': dict(w='10', grid=dict(kw=(0.7, 4.0), ws=(0.045, 0.45), flow=(1.8,), fup=(32.3,))),
    'g3': dict(w='15', grid=CELL4),
    'g4a': dict(w='00', grid=CELL4),
    'g4b': dict(w='05', grid=CELL4),
}


def out_of(w):
    return f'{WSROOT}/tables_w{w}'


def tag_of(w, h, p):
    return f'ws4q{h}w{w}rnp{p}'


def stored(tag, p, folder=None):
    """[small file, large file] of a stored table"""
    a, b = B.names(tag, p)[:2]
    return [f'{folder}/{a}', f'{folder}/{b}'] if folder else [f'data/{a}', f'{BIG}/{b}']


# ------------------------------------------- the two replaced functions
_set_env, _logged_env = B.set_env, B.logged_env


def set_env(h, p, w):
    """the environment of the stored table at 0.10, then the share"""
    assert re.fullmatch(r'\d\d', w), w
    twin, e = _set_env(h, p, '10')
    old = e['T3_ETAWR']
    assert old == '1.05,0.10' and os.environ['T3_ETAWR'] == old, old
    e = dict(e, T3_ETAWR=f'1.05,0.{w}')
    os.environ['T3_ETAWR'] = e['T3_ETAWR']
    return (f'wb1q{h}w{w}rnp{p}' if w in STORED else twin), e


def logged_env(twin):
    """the logged environment of the stored table; when the share of this
    build has none, that of 0.10 with the share replaced"""
    e = _logged_env(twin)
    w = os.environ['T3_ETAWR'].split('0.')[-1]
    if e and w not in STORED:
        assert e['T3_ETAWR'] == '1.05,0.10' and 'w10r' in twin, (twin, e['T3_ETAWR'])
        print(f'share 0.{w}: no stored table; compared with the logged environment of {twin} with T3_ETAWR replaced')
        e['T3_ETAWR'] = f'1.05,0.{w}'
    return e


B.set_env, B.logged_env = set_env, logged_env


# --------------------------------------------------------- queue
def table_list():
    return [(w, h, p) for w in SHARES for h in B.H0S for p in B.POPS]


def log(s):
    line = f'{B.now()} {s}'
    print(line, flush=True)
    with io.open(LOG, 'a', encoding='ascii', newline='\n') as f:
        f.write(line + '\n')


def child(w, h, p):
    return [sys.executable, '-X', 'utf8', '-u', os.path.abspath(__file__), 'one', w, h, p]


def busy(w, tag):
    """a build of this table runs (left by an earlier queue)"""
    f = os.path.join(out_of(w), f'{tag}.lock')
    if not os.path.exists(f):
        return False
    lk = B.lock(f)
    if lk is None:
        return True
    lk.close()
    return False


def stop_word():
    try:
        return io.open(STOP, encoding='ascii').read().strip()
    except OSError:
        return ''


def queue(n):
    assert 1 <= n <= 12, n
    lk = B.lock(QLOCK)
    if lk is None:
        raise SystemExit('another queue runs')
    if os.path.exists(STOP):
        os.remove(STOP)
    todo, run, left, tries, bad = [], {}, {}, {}, []
    log(f'queue start, {n} side by side; program SHA-256 {B.sha256(__file__)}')
    for w, h, p in table_list():
        os.makedirs(out_of(w), exist_ok=True)
        tag = tag_of(w, h, p)
        if busy(w, tag):
            log(f'{tag} is being built by a process of an earlier queue; waited for')
            left[tag] = (w, h, p)
            continue
        B.recover(out_of(w), tag, p)
        if B.finished(out_of(w), tag, p) == 'done':
            log(f'{tag} already finished, skipped')
        else:
            todo.append((w, h, p))
    last, waiting, word = 0.0, False, ''

    def after(w, h, p, tag, st, code):
        """a table that is not there after its build: once more, if nothing
        of it is in the way"""
        if st == 'done' and code in (0, None):
            return
        if st == 'todo' and tries.get(tag, 0) < TRIES and not word:
            log(f'{tag} goes to the end of the list for another try')
            todo.append((w, h, p))
        else:
            bad.append(tag)

    while todo or run or left:
        if not word and stop_word():
            word = stop_word()
            log(f'stop asked for ({word}): {len(todo)} tables not started; {len(run) + len(left)} running')
            todo = []
            if word == 'now':
                for tag, (pr, *_r) in run.items():
                    pr.terminate()
                    log(f'{tag}: process {pr.pid} ended')
                if left:
                    log('not ended (processes of an earlier queue): ' + ', '.join(left))
                    left = {}
        for tag, (pr, f, t0, k) in list(run.items()):
            if pr.poll() is None:
                continue
            f.close()
            del run[tag]
            st = B.finished(out_of(k[0]), tag, k[2])
            log(f'end {tag} exit {pr.returncode} after {(time.time() - t0)/60:.1f} min: {st}')
            after(*k, tag, st, pr.returncode)
        for tag, k in list(left.items()):
            if not busy(k[0], tag):
                del left[tag]
                B.recover(out_of(k[0]), tag, k[2])
                st = B.finished(out_of(k[0]), tag, k[2])
                log(f'end {tag} (earlier queue): {st}')
                after(*k, tag, st, None)
        if todo and len(run) + len(left) < n and time.time() - last >= 15:
            _, _, free, commit = B.memory()
            disk = shutil.disk_usage(WSROOT).free/2.0**30
            if min(free, commit) < 10 or disk < 40:
                if not waiting:
                    log(f'waiting: free memory {free:.1f} GiB, commit {commit:.1f} GiB (needs 10), disk {disk:.0f} GiB '
                        f'(needs 40)')
                waiting = True
            else:
                waiting = False
                w, h, p = todo.pop(0)
                tag = tag_of(w, h, p)
                f = open(os.path.join(out_of(w), f'console_{tag}_{B.stamp()}.txt'), 'x', encoding='utf-8')
                pr = subprocess.Popen(child(w, h, p), cwd=ROOT, stdout=f, stderr=subprocess.STDOUT)
                last = time.time()
                tries[tag] = tries.get(tag, 0) + 1
                run[tag] = (pr, f, last, (w, h, p))
                log(f'start {tag} (process {pr.pid})')
        time.sleep(5)
    done = sum(B.finished(out_of(w), tag_of(w, h, p), p) == 'done' for w, h, p in table_list())
    log(f'queue end: {done} of {len(table_list())} finished' + (f'; not finished in this run: {", ".join(bad)}' if bad else ''))
    sys.exit(0 if done == len(table_list()) else 1)


def alive(pid):
    k = ctypes.windll.kernel32
    k.OpenProcess.restype = ctypes.c_void_p
    h = k.OpenProcess(0x1000, False, pid)
    if not h:
        return False
    c = ctypes.c_ulong()
    k.GetExitCodeProcess(ctypes.c_void_p(h), ctypes.byref(c))
    k.CloseHandle(ctypes.c_void_p(h))
    return c.value == 259


def status():
    lines = io.open(LOG, encoding='ascii').read().splitlines() if os.path.exists(LOG) else []
    pid = {}
    for x in lines:
        m = re.match(r'(\S+) start (ws4q\S+) \(process (\d+)\)', x)
        if m:
            pid[m.group(2)] = (m.group(1), int(m.group(3)))
        m = re.match(r'\S+ end (ws4q\S+)', x)
        if m:
            pid.pop(m.group(1), None)
    for w in SHARES:
        st = {tag_of(w, h, p): B.finished(out_of(w), tag_of(w, h, p), p) for h in B.H0S for p in B.POPS}
        print(f'share 0.{w}: {sum(v == "done" for v in st.values())} of 12 finished')
        for t, v in st.items():
            if v not in ('done', 'todo'):
                print(f'  {t}: {v}')
    import calendar
    for t, (t0, n) in pid.items():
        m = (time.time() - calendar.timegm(time.strptime(t0, '%Y-%m-%dT%H:%M:%SZ')))/60
        print(f'  {t}: process {n} ' + (f'runs, {m:.0f} min (a table took 216 to 226 min)' if alive(n)
                                        else 'is GONE without an end line'))
    print(f'stop asked for: {stop_word() or "no"}\nlast lines of {LOG}:')
    print('\n'.join('  ' + x for x in lines[-6:]))


# --------------------------------------------------------- modes that check
def plan():
    for i, (w, h, p) in enumerate(table_list()):
        tag = tag_of(w, h, p)
        print(f'\n{tag}', flush=True)
        B.prepare(h, p, w, tag, B.FULL, os.path.join(out_of(w), f'partial_{tag}_x'), quiet=i % 12 > 0)
        print(f'  T3_ETAWR={os.environ["T3_ETAWR"]}: all checks PASS; state: {B.finished(out_of(w), tag, p)}', flush=True)
    print(f'\nPLAN: all checks PASS for {len(table_list())} tables; nothing built')


def sums(A):
    """largest |sum of the probabilities of a bin - 1|, entries not finite"""
    import numpy as np
    off, nan = 0.0, 0
    for i in range(A.shape[0]):
        for q in range(A.shape[1]):
            a = np.asarray(A[i, q])
            nan += int((~np.isfinite(a)).sum())
            off = max(off, float(np.nanmax(np.abs(np.exp(a).sum(axis=(-2, -1)) - 1.0))))
    return off, nan


def writer(path):
    if os.path.exists(path):
        raise SystemExit(f'{path} exists; nothing is overwritten')
    L = []

    def say(s):
        L.append(s)
        print(s, flush=True)

    def save():
        with io.open(path, 'x', encoding='ascii', newline='\n') as f:
            f.write('\n'.join(L) + '\n')
    return say, save


def check(w):
    import numpy as np
    say, save = writer(f'data/dr4_wt_build_check_w{w}.txt')
    good = True
    kw = [k for k in B.KW if k in B.KW_SHORT]
    fpm = B.FPM_LOW + B.FPM_UP[:5]
    say(f'Tables at a share of 0.{w} (calcs/dr4_wt_build.py check {w}); program SHA-256 {B.sha256(__file__)}; started {B.now()}')
    say(f'pass lines, fixed: probabilities of a bin sum to 1 within {MARK:g}; every entry finite; files as listed'
        + (f'; largest |difference| from the stored table wb1q on the shared cells <= {MARK:g}' if w in STORED else
           '; no stored table exists at this share'))
    for h in B.H0S:
        for p in B.POPS:
            tag = tag_of(w, h, p)
            st = B.finished(out_of(w), tag, p)
            if st != 'done':
                say(f'{tag}: {st} -> FAIL')
                good = False
                continue
            new = stored(tag, p, out_of(w))
            off, nan = sums(np.load(new[1], mmap_mode='r'))
            fa, ka, sa, o = B.axes_of(new[0], tag)
            grid = tuple(fa) == B.FPM_LOW + B.FPM_UP and tuple(ka) == B.KW and tuple(sa) == B.WS
            wr = float(o['wr']) == float('0.' + w)
            want = json.load(open(os.path.join(out_of(w), f'{tag}.complete.json'), encoding='utf-8'))
            files = all(B.sha256(f) == want[os.path.basename(f)]['sha256'] for f in new)
            ok = off <= MARK and nan == 0 and grid and wr and files
            t = ''
            if w in STORED:
                old = f'wb1q{h}w{w}rnp{p}'
                d, alike, nf, ne = B.compare(new, tag, stored(old, p), old, fpm, kw, B.WS_SHORT)
                ok = ok and d <= MARK and alike and nf > 0 and not ne
                t = f'; against {old} {d:.3e} over {nf} entries, other arrays that differ: {ne or "none"}'
            good &= ok
            say(f'{tag}: |sum - 1| {off:.1e}; not finite {nan}; full grid {grid}; share as asked {wr}; files as listed '
                f'{files}{t} -> {"PASS" if ok else "FAIL"}')
    say(f'ended {B.now()}')
    say(f'RESULT: {"PASS" if good else "FAIL"}')
    save()
    sys.exit(0 if good else 1)


def cells_of(files, tag, g):
    """the table cut to the cells of g (by value)"""
    import numpy as np
    A = np.load(files[1], mmap_mode='r')
    f, k, s, _ = B.axes_of(files[0], tag)
    i = [B.where(f, g['flow'] + g['fup'], 'noise'), B.where(k, g['kw'], 'factor'), B.where(s, g['ws'], 'width')]
    return np.stack([np.stack([np.asarray(A[a, q])[:, :, i[0]][:, :, :, i[1]][:, :, :, :, :, i[2]]
                               for q in range(A.shape[1])]) for a in range(A.shape[0])])


def smoke():
    import numpy as np
    say, save = writer(SMOKE_TXT)
    if os.path.exists(SMOKE_OUT):
        raise SystemExit(f'{SMOKE_OUT} exists; nothing is overwritten')
    os.makedirs(SMOKE_OUT)
    res = {}

    def gate(g, ok, s):
        res[g] = res.get(g, True) and bool(ok)
        say(f'{g} {s} -> {"PASS" if ok else "FAIL"}')

    say('Gates before the build of the tables at shares 0.05, 0.00, 0.15 (calcs/dr4_wt_build.py smoke)')
    say(f'program SHA-256 {B.sha256(__file__)}; started {B.now()}; identity line: largest |difference| in log '
        f'probability <= {MARK:g}, fixed')
    # G1
    for h in B.H0S:
        for p in B.POPS:
            t = {w: f'wb1q{h}w{w}rnp{p}' for w in STORED}
            e = {w: _logged_env(t[w]) for w in STORED}
            keys = sorted(set().union(*e.values()))
            dif = [k for k in keys if len({e[w].get(k) for w in STORED}) > 1]
            gate('G1', all(e.values()) and dif == ['T3_ETAWR'] and all(e[w]['T3_ETAWR'] == f'1.05,0.{w}' for w in STORED),
                 f'H0 {h} population {p}: {len(keys)} logged variables at shares 0.10, 0.15, 0.20; differing: '
                 + '; '.join(f'{k} = {" | ".join(str(e[w].get(k)) for w in STORED)}' for k in dif)
                 + (f'; names: {" | ".join(t.values())}' if (h, p) == ('674', '31') else ''))
    # G2, source
    old = 'ws4q674w10rnp31'
    con = [f for f in os.listdir(out_of('10')) if f.startswith(f'console_{old}_')]
    m = re.search(r'build \S+ in (\S+); source SHA-256 (\w+)', io.open(os.path.join(out_of('10'), con[0]), encoding='utf-8').read())
    part = os.path.join(out_of('10'), m.group(1))   # the name is part of the source; nothing is written there
    import hashlib

    def sh(mod, w):
        s = mod.prepare('674', '31', w, tag_of(w, '674', '31'), B.FULL, part, quiet=True)[1]
        return hashlib.sha256(s.encode('utf-8')).hexdigest(), s
    a, b = sh(load_ws(), '10')[0], sh(B, '10')
    gate('G2', len(con) == 1 and a == b[0] == m.group(2), f'prepared source of {old}, full grid: old program {a}, new program {b[0]}, '
         f'printed when the table was built {m.group(2)}')
    more = {w: sh(B, w)[0] for w in SHARES}
    gate('G2', set(more.values()) == {a}, f'the prepared source is the same at shares {", ".join("0." + w for w in more)} (same directory name)')
    # builds
    fin = {}
    for s, c in SMOKES.items():
        tag, g = f'wt4{s}674w{c["w"]}rnp31', c['grid']
        n = len(g['flow'] + g['fup'])*len(g['kw'])*len(g['ws'])
        base, peak, t0 = B.gpu_used(), 0, time.time()
        with open(os.path.join(SMOKE_OUT, f'console_{tag}.txt'), 'x', encoding='utf-8') as f:
            pr = subprocess.Popen([sys.executable, '-X', 'utf8', '-u', os.path.abspath(__file__), 'smoke-build', s],
                                  cwd=ROOT, stdout=f, stderr=subprocess.STDOUT)
            while pr.poll() is None:
                peak = max(peak, B.gpu_used())
                time.sleep(1)
        x = [y for y in io.open(os.path.join(SMOKE_OUT, f'console_{tag}.txt'), encoding='utf-8') if y.startswith('FINISHED')]
        if pr.returncode != 0 or not x:
            gate('G5', False, f'build {tag} ended with exit code {pr.returncode}; see its console')
            save()
            sys.exit(1)
        fin[s] = (tag, stored(tag, '31', SMOKE_OUT), float(re.search(r': ([\d.]+) min', x[0]).group(1)),
                  float(re.search(r'peak private ([\d.]+)', x[0]).group(1)), n)
        say(f'build {tag}: share 0.{c["w"]}, noise {list(g["flow"] + g["fup"])} x factor {list(g["kw"])} x width {list(g["ws"])} '
            f'= {n} cells, {(time.time() - t0)/60:.2f} min; card memory {peak - base} MiB above {base}; {x[0].strip().split("; ", 1)[1]}')

    def same(g, s, ot, of, must):
        c = SMOKES[s]['grid']
        d, alike, nf, ne = B.compare(fin[s][1], fin[s][0], of, ot, c['flow'] + c['fup'], c['kw'], c['ws'])
        if must:
            gate(g, d <= MARK and alike and nf > 0 and not ne, f'share 0.{SMOKES[s]["w"]} against {ot}: largest |difference| '
                 f'{d:.3e} over {nf} finite entries; NaN alike {alike}; other stored arrays that differ: {ne or "none"}')
        else:
            gate(g, d > 1000*MARK, f'the comparison can fail: against {ot} the largest |difference| is {d:.3e} (needs > {1000*MARK:g})')
    w10 = stored(old, '31', out_of('10'))
    same('G2', 'g2', old, w10, True)
    same('G2', 'g2', 'wb4q674w20rnp31', stored('wb4q674w20rnp31', '31'), False)
    same('G3', 'g3', 'wb1q674w15rnp31', stored('wb1q674w15rnp31', '31'), True)
    for t in ('wb1q674w10rnp31', 'wb1q674w20rnp31'):
        same('G3', 'g3', t, stored(t, '31'), False)
    # G4
    src = b[1]
    use = [x.strip() for x in src.splitlines() if re.search(r"\bwr\b", x) and not x.lstrip().startswith('#')]
    say('G4 every line of the prepared source that names the share (wr):')
    for x in use:
        say('    ' + x)
    gate('G4', src.count("return np.where(p['u_mix'] < wr, e_rad, e_pow)") == 1 and src.count("p['u_mix']") == 2
         and src.count("p['u_mix'] = rng.random(N)") == 1 and not re.search(r'/\s*wr\b|log\w*\(\s*wr\b|\bif wr\b', src),
         'the share is used in one comparison only, u_mix < wr with u_mix drawn in [0, 1): at exactly 0 it is never true and '
         'every orbit takes the ordinary eccentricity; no branch for zero, no division by it, no logarithm of it, so no build at 0.001')
    T = {'0.00': cells_of(fin['g4a'][1], fin['g4a'][0], CELL4), '0.05': cells_of(fin['g4b'][1], fin['g4b'][0], CELL4),
         '0.10': cells_of(w10, old, CELL4), '0.15': cells_of(fin['g3'][1], fin['g3'][0], CELL4),
         '0.20': cells_of(stored('wb4q674w20rnp31', '31'), 'wb4q674w20rnp31', CELL4)}
    for k in ('0.00', '0.05'):
        off = float(np.abs(np.exp(T[k]).sum(axis=(-2, -1)) - 1).max())
        gate('G4', np.isfinite(T[k]).all() and off <= MARK, f'share {k}: {int(np.isfinite(T[k]).sum())} of {T[k].size} entries finite; '
             f'largest |sum of probabilities - 1| {off:.1e}')
    say('G4 the four cells side by side (stratum 1, first companion share, first spread, first fly-by share, widest separation bin): '
        'probability of the upper half of the velocity bins at amplitude 0 / at amplitude 1')
    say('    noise factor width | ' + ' | '.join(f'share {k}' for k in T))
    for i, f in enumerate(CELL4['flow'] + CELL4['fup']):
        for j, k in enumerate(CELL4['kw']):
            v = [[float(np.exp(a[ai, 0, 0, 0, i, j, 0, 0, 3])[10:].sum()) for ai in (0, 2)] for a in T.values()]
            say(f'    {f:5} {k:6} {CELL4["ws"][0]:5} | ' + ' | '.join(f'{x[0]:.6f} / {x[1]:.6f}' for x in v))
    P = {k: np.exp(v) for k, v in T.items()}
    for x, y in (('0.00', '0.05'), ('0.05', '0.10'), ('0.10', '0.15'), ('0.15', '0.20'), ('0.00', '0.10')):
        say(f'    shares {x} and {y}: mean |difference| of probability {np.abs(P[x] - P[y]).mean():.3e}, largest {np.abs(P[x] - P[y]).max():.3e}')
    for x, y, z in (('0.00', '0.05', '0.10'), ('0.05', '0.10', '0.15'), ('0.10', '0.15', '0.20')):
        say(f'    share {y} against the mean of {x} and {z}: mean |difference| {np.abs(P[y] - (P[x] + P[z])/2).mean():.3e}')
    # G5
    t = [float(x) for x in re.findall(r'exit 0 after ([\d.]+) min: done', io.open(B.LOG, encoding='ascii').read())]
    per = sum(t)/len(t)
    r = fin['g2'][2]/6.71
    free = shutil.disk_usage(WSROOT).free/1e9
    need = 36*(2601123968 + 9513408)/1e9
    say(f'G5 small build of 8 cells: {fin["g2"][2]:.2f} min, the same size on 2026-12-24 6.71 min, ratio {r:.3f}; a full table took '
        f'{per:.1f} min on 2026-12-24 ({len(t)} tables, six side by side)')
    say(f'G5 forecast, 36 tables six side by side: 6 x {per:.1f} min = {6*per/60:.1f} h; times the ratio {6*per*r/60:.1f} h; each share a third')
    say(f'G5 memory: peak private {max(v[3] for v in fin.values()):.2f} GiB here (5.14 on 2026-12-24), 7.55 GiB for a full table')
    gate('G5', free > need + 50, f'space on A: free {free:.0f} GB, needed {need:.1f} GB')
    say(f'ended {B.now()}')
    say('RESULT: ' + ', '.join(f'{k} {"PASS" if v else "FAIL"}' for k, v in sorted(res.items())))
    save()
    sys.exit(0 if all(res.values()) else 1)


def main():
    a = sys.argv[1:]
    os.chdir(ROOT)
    if a == ['plan']:
        plan()
    elif a == ['smoke']:
        smoke()
    elif len(a) == 2 and a[0] == 'smoke-build' and a[1] in SMOKES:
        c = SMOKES[a[1]]
        B.build('674', '31', c['w'], f'wt4{a[1]}674w{c["w"]}rnp31', c['grid'], SMOKE_OUT)
    elif len(a) == 4 and a[0] == 'one' and a[1] in SHARES and a[2] in B.H0S and a[3] in B.POPS:
        B.build(a[2], a[3], a[1], tag_of(*a[1:]), B.FULL, out_of(a[1]))
    elif a[:1] == ['queue'] and len(a) <= 2:
        queue(int(a[1]) if len(a) == 2 else 6)
    elif a == ['status']:
        status()
    elif a in (['stop'], ['stop', 'now']):
        with io.open(STOP, 'w', encoding='ascii') as f:
            f.write('now' if len(a) == 2 else 'finish')
        print(f'asked: {STOP}; the queue answers within some seconds in {LOG}')
    elif len(a) == 2 and a[0] == 'check' and a[1] in SHARES:
        check(a[1])
    else:
        raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
