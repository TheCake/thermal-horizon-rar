"""Model tables at a share of 0.10 of very eccentric orbits on the grid of the
registered read (test WB5), for the look planned in DR4-WB5-LOOK.md on
2026-12-24. Descriptive; frozen programs unchanged.

Twelve tables, tag ws4q<H>w10rnp<P> (H = 674, 730; P = 31, 101, 202, 303, 404,
505), each built whole in ONE pass: 14 noise factors x 7 companion motion
factors x 6 widths = 588 cells. The read's own tables (wb4q, share 0.20) were
put together from three builds; the builder is the same here.

How a table is built (the method of calcs/dr4_wb4_tables.py, full build):
  - the source of calcs/stage9i_finealpha.py is taken as the frozen wrapper
    calcs/dr4_wb1_real_run.py builds it for the stored table wb1q<H>w10rnp<P>;
  - three lines that hold the node lists (KW_GRID, WS2_GRID, FPM_GRID) are
    replaced, each found exactly once (FPM_GRID changes in the smoke run only),
    and T3_FPMX gives the upper noise factors;
  - the three output paths of the source are pointed at a working directory
    under DR4_WS_TABLES (default A:/PhysicsResearch_ws/tables_w10), each found
    exactly once; nothing is written under data/ by a build;
  - the environment is that of the stored table (real_env of the frozen
    wrapper). The share enters only as T3_ETAWR = '1.05,0.10'. `plan` compares
    the environment with the one written in data/dr4_wb1_real.log for the
    stored table, and the source with the SHA-256 printed when the read's
    tables were built.

Nothing that exists can be overwritten: during a build every attempt to open a
file for writing, to rename or to delete inside the repository is refused (an
audit hook of the interpreter); a table is written in a new directory
partial_<tag>_<time> and moved to its final names at the end, the list of its
files (<tag>.complete.json) last. A table without that list is not finished.

Usage (repository root):
  py -X utf8 calcs/dr4_ws_build.py plan         checks and commands; builds nothing
  py -X utf8 calcs/dr4_ws_build.py smoke        two small builds against stored tables
  py -X utf8 calcs/dr4_ws_build.py one <H> <P>  one table
  py -X utf8 calcs/dr4_ws_build.py queue <N>    all twelve, N side by side; can be
                                                started again after a stop
  py -X utf8 calcs/dr4_ws_build.py check        the 192 cells shared with wb1q, all twelve
"""
import ctypes
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

OUT = os.environ.get('DR4_WS_TABLES', '') or 'A:/PhysicsResearch_ws/tables_w10'
SMOKE_OUT = 'A:/PhysicsResearch_ws/smoke'
POPS = ('31', '101', '202', '303', '404', '505')
H0S = ('674', '730')
KW = (0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0)
WS = (0.0, 0.045, 0.1, 0.2, 0.3, 0.45)
FPM_LOW = (0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0)
FPM_UP = (4.2, 6.0, 8.4, 11.8, 16.5, 23.1, 32.3)
FULL = dict(kw=KW, ws=WS, flow=FPM_LOW, fup=FPM_UP)
# stored short grid (wb1q): the file holds the noise factors, not these two
KW_SHORT = (0.25, 0.35, 0.5, 0.7, 1.0, 1.4)
WS_SHORT = (0.0, 0.045, 0.1, 0.2)
MARK = 1e-6
ENV_PREFIXES = ('T3', 'WB1_', 'WB1R_', 'S4QG', 'SEL_LEGACY', 'ADAPT')
SMOKE_TXT = 'data/dr4_ws_build_smoke.txt'
CHECK_TXT = 'data/dr4_ws_build_check.txt'
LOG = 'data/dr4_ws_build_log.txt'
SMOKES = {
    'a': dict(h='674', p='31', w='10', stored='wb1q674w10rnp31', other='wb1q674w20rnp31',
              grid=dict(kw=(0.5, 1.4), ws=(0.0, 0.2), flow=(0.9,), fup=(16.5,))),
    'b': dict(h='730', p='202', w='20', stored='wb4q730w20rnp202', other='wb4q674w20rnp202',
              grid=dict(kw=(2.0, 4.0), ws=(0.3,), flow=(23.1,), fup=(32.3,))),
}


def now():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


def stamp():
    return time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())


def tag_of(h, p):
    return f'ws4q{h}w10rnp{p}'


def names(tag, p):
    """small file, large file, text (the builder's name pattern)"""
    return (f'stage9i_tables_t3{tag}_{p}_BE.npz', f'stage9i_lpp_t3{tag}_{p}_BE.npy',
            f'stage9i_finealpha_t3{tag}.txt')


def stored_files(tag, p):
    return [f'data/{n}' for n in names(tag, p)[:2]]


def sha256(f):
    h = hashlib.sha256()
    with open(f, 'rb') as fi:
        for b in iter(lambda: fi.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()


def norm(f):
    return os.path.normcase(os.path.abspath(f))


def in_repo(f):
    r = norm(ROOT)
    f = norm(f)
    return f == r or f.startswith(r + os.sep)


# --------------------------------------------------------- configuration
def set_env(h, p, w):
    """clear the caller's run variables and set those of the stored table
    wb1q<H>w<w>rnp<P>; then forget the modules of calcs/, so that each is
    imported again under this environment"""
    for k in [k for k in os.environ if k.startswith(ENV_PREFIXES)]:
        del os.environ[k]
    twin = f'wb1q{h}w{w}rnp{p}'
    os.environ.update(WB1_SAMPLE='cand', WB1_LIST='v4', WB1R_ERR='real', WB1R_QUAL='dr4',
                      WB1R_KEEP='pull', WB1R_ADIR='data/dr4_wb1_pull_A_20261219T112642Z')
    import dr4_wb1_real as W
    import dr4_wb1_real_run as RR
    e = RR.real_env(twin, W.GRID_Q)
    os.environ.update(e)
    here = os.path.normcase(HERE)
    for nm, m in list(sys.modules.items()):
        f = getattr(m, '__file__', None)
        if nm != '__main__' and f and os.path.normcase(os.path.dirname(os.path.abspath(f))) == here:
            del sys.modules[nm]
    return twin, e


def logged_env(twin):
    """the environment the log of the stored tables names for this table"""
    pat = re.compile(r' start \S+ tag ' + re.escape(twin) + r' \((.*?)\s*\)')
    hit = [m.group(1) for m in map(pat.search, io.open('data/dr4_wb1_real.log', encoding='utf-8')) if m]
    return dict(x.split('=', 1) for x in hit[-1].split()) if hit else {}


def printed_sha(con, what):
    m = re.search(r'^source SHA-256: new (\w+); twin (\w+)', io.open(
        con, encoding='utf-8', errors='replace').read(), re.M)
    return m.group(1 if what == 'new' else 2)


def lst(v):
    return '[' + ', '.join(repr(float(x)) for x in v) + ']'


def once(src, old, new, what, chk):
    chk(src.count(old) == 1, f'the source holds {what} once')
    return src.replace(old, new)


def prepare(h, p, w, tag, grid, outdir, quiet=False):
    """environment and source of one build; every check must pass"""
    fails = []

    def chk(ok, what):
        if not ok:
            fails.append(what)
        if not ok or not quiet:
            print(f'check: {what} -> {"PASS" if ok else "FAIL"}', flush=True)

    twin, e = set_env(h, p, w)
    import dr4_wb1_real as W
    import dr4_wb1_real_run as RR
    import dr4_wb1_model as MD
    os.environ['T3_TAG'] = tag
    chk(MD.DEPTH == 'dev' and MD.CAND and not W.IDENTITY and not W.REHEARSE,
        'the model module reads the configuration of the real tables')
    ok, why = W.gate_status(W.ADIR)
    chk(ok and W.GATE == W.REAL_GATE, f'gate of the error pull reads PASS ({why or "ok"})')
    chk(e['T3_ETAWR'] == f'1.05,0.{w}' and e['T3_CELLS'] == f'{p}:BE', f'T3_ETAWR {e["T3_ETAWR"]}, cells {e["T3_CELLS"]}')
    chk(e['WB1_TABLE'] == f'data/efe_boost_be_h{h}.npy' and os.path.exists(e['WB1_TABLE']),
        f'boost table {e["WB1_TABLE"]}')
    # the environment against the log of the stored table
    have = {k: v for k, v in os.environ.items() if k.startswith(ENV_PREFIXES) and k != 'T3_TAG'}
    logged = logged_env(twin)
    chk(bool(logged) and have == logged,
        f'environment equal to the logged one of {twin} ({len(logged)} variables; T3_FPMX and T3_TAG aside)')
    src, fpmx = RR.build(RR.R.S9I, False, e=RR.R.env(), tag=twin)
    chk(fpmx == ','.join(repr(x) for x in FPM_UP[:5]), f'upper noise factors of {twin}: {fpmx}')
    con = {'674': 'data/dr4_wb4_tables_x_console_wb4xq674w20rnp31.txt',
           '730': 'data/dr4_wb3_tables_console_wb3q730w20rnp31.txt'}[h]
    sha = hashlib.sha256(src.encode('utf-8')).hexdigest()
    chk(sha == printed_sha(con, 'twin'), f'source before the changes: SHA-256 {sha[:16]} as printed in {con}')
    # the node lists
    src = once(src, 'KW_GRID = np.array([0.25, 0.35, 0.5, 0.7, 1.0, 1.4])\n',
               f'KW_GRID = np.array({lst(grid["kw"])})\n', 'the KW_GRID line', chk)
    src = once(src, 'WS2_GRID = np.array([0.0, 0.045, 0.10, 0.20])\n',
               f'WS2_GRID = np.array({lst(grid["ws"])})\n', 'the WS2_GRID line', chk)
    src = once(src, 'FPM_GRID = np.array([0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0])\n',
               f'FPM_GRID = np.array({lst(grid["flow"])})\n', 'the FPM_GRID line', chk)
    os.environ['T3_FPMX'] = ','.join(repr(x) for x in grid['fup'])
    if grid is FULL and h == '730':
        sha = hashlib.sha256(src.encode('utf-8')).hexdigest()
        chk(sha == printed_sha(con, 'new'), f'source with the new node lists: SHA-256 {sha[:16]} as printed for wb3q730')
    # the output paths
    o = os.path.abspath(outdir).replace('\\', '/')
    assert re.fullmatch(r'[A-Za-z]:[A-Za-z0-9_./-]*', o), f'directory name {o!r}'
    chk(not in_repo(o), 'the output directory is outside the repository')
    for old in ("np.savez(f'data/stage9i_tables{TAGS}_", "lpath = f'data/stage9i_lpp{TAGS}_",
                "with open(f'data/stage9i_finealpha{TAGS}.txt', 'w')",
                'print(f"\\nsaved: data/stage9i_finealpha{TAGS}.txt")'):
        src = once(src, old, old.replace('data/', o + '/'), f'the output path {old[:40]!r}', chk)
    n_w = (src.count('np.savez('), src.count('np.save('), len(re.findall(r"open\([^\n]*'[wax]b?'", src)))
    chk(n_w == (1, 1, 1), f'writing calls in the source (savez, save, open for writing): {n_w}')
    compile(src, RR.R.S9I, 'exec')
    if fails:
        raise SystemExit(f'dr4_ws_build: {len(fails)} check(s) FAILED: ' + '; '.join(fails) + '. Nothing is run.')
    return RR.R.S9I, src


# --------------------------------------------------------- one build
def guard():
    """refuse any writing, renaming or deleting inside the repository"""
    wr = os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND

    def hook(ev, args):
        if ev == 'open':
            path, mode, flags = args
            if not isinstance(path, (str, bytes)):
                return
            bad = any(c in mode for c in 'wax+') if isinstance(mode, str) else bool((flags or 0) & wr)
            paths = [path] if bad else []
        elif ev in ('os.rename', 'os.link', 'os.symlink', 'shutil.move', 'shutil.copyfile'):
            paths = args[:2]
        elif ev in ('os.remove', 'os.rmdir', 'os.truncate', 'os.mkdir', 'shutil.rmtree'):
            paths = args[:1]
        else:
            return
        for f in paths:
            if isinstance(f, (str, bytes)) and in_repo(os.fsdecode(f)):
                raise PermissionError(f'dr4_ws_build: {ev} inside the repository refused')
    sys.addaudithook(hook)


def memory():
    """(peak working set, peak private) of this process and (free memory, free
    commit) of the machine, GiB"""
    class PMC(ctypes.Structure):
        _fields_ = [('cb', ctypes.c_ulong), ('faults', ctypes.c_ulong)] + [
            (x, ctypes.c_size_t) for x in ('peak_ws', 'ws', 'a', 'b', 'c', 'd', 'page', 'peak_page')]

    class MSX(ctypes.Structure):
        _fields_ = [('n', ctypes.c_ulong), ('load', ctypes.c_ulong)] + [
            (x, ctypes.c_ulonglong) for x in ('tp', 'ap', 'tc', 'ac', 'tv', 'av', 'ae')]
    a, b = PMC(), MSX()
    a.cb, b.n = ctypes.sizeof(a), ctypes.sizeof(b)
    k = ctypes.windll.kernel32
    k.GetCurrentProcess.restype = ctypes.c_void_p
    ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(k.GetCurrentProcess()), ctypes.byref(a), a.cb)
    k.GlobalMemoryStatusEx(ctypes.byref(b))
    g = 2.0**30
    return a.peak_ws/g, a.peak_page/g, b.ap/g, b.ac/g


def lock(path):
    """a lock the system drops when the process ends; None if held elsewhere"""
    import msvcrt
    f = open(path, 'a+')
    try:
        f.seek(0)
        msvcrt.locking(f.fileno(), msvcrt.LK_NBLCK, 1)
    except OSError:
        f.close()
        return None
    return f


def finished(out, tag, p):
    """'done' (list of files present, every size right), 'todo' (no final
    file) or a description of what is wrong"""
    fs = [os.path.join(out, n) for n in names(tag, p)]
    js = os.path.join(out, f'{tag}.complete.json')
    there = [os.path.basename(f) for f in fs + [js] if os.path.exists(f)]
    if not there:
        return 'todo'
    if len(there) < 4:
        return 'incomplete: only ' + ', '.join(there)
    want = json.load(open(js, encoding='utf-8'))
    bad = [n for n in names(tag, p) if os.path.getsize(os.path.join(out, n)) != want[n]['bytes']]
    return 'done' if not bad else 'sizes differ: ' + ', '.join(bad)


def move_in(part, out, tag, p):
    """move the files of a finished working directory to their final names,
    the list last; can be repeated after an interruption"""
    js = f'{tag}.complete.json'
    for n in names(tag, p) + (js,):
        a, b = os.path.join(part, n), os.path.join(out, n)
        if os.path.exists(a):
            os.rename(a, b)             # fails if b exists
        assert os.path.exists(b), b
    try:
        os.rmdir(part)
    except OSError:
        pass


def recover(out, tag, p):
    """a build stopped between its last check and its final names"""
    for d in sorted(os.listdir(out)):
        part = os.path.join(out, d)
        if d.startswith(f'partial_{tag}_') and os.path.exists(os.path.join(part, f'{tag}.complete.json')):
            move_in(part, out, tag, p)
            print(f'{tag}: finished working directory {d} moved in', flush=True)
            return


def build(h, p, w, tag, grid, out):
    import numpy as np
    t0 = time.time()
    os.makedirs(out, exist_ok=True)
    lk = lock(os.path.join(out, f'{tag}.lock'))
    if lk is None:
        raise SystemExit(f'{tag}: another process builds it')
    recover(out, tag, p)
    st = finished(out, tag, p)
    if st != 'todo':
        raise SystemExit(f'{tag}: final files exist ({st}); nothing is overwritten')
    part = os.path.join(out, f'partial_{tag}_{stamp()}')
    path, src = prepare(h, p, w, tag, grid, part)
    os.mkdir(part)
    guard()
    print(f'{now()} build {tag} in {os.path.basename(part)}; source SHA-256 '
          f'{hashlib.sha256(src.encode("utf-8")).hexdigest()}', flush=True)
    print('environment: ' + ' '.join(f'{k}={v}' for k, v in sorted(os.environ.items())
                                     if k.startswith(ENV_PREFIXES)), flush=True)
    sys.argv = [path]
    exec(compile(src, path, 'exec'), {'__name__': '__main__', '__file__': path})
    # checks of the built files, then the node lists into the small file
    zf, lf, tf = (os.path.join(part, n) for n in names(tag, p))
    t = io.open(tf, encoding='utf-8').read()
    assert re.search(r'(?m)^GATES: .* - ALL PASS$', t) and 'G9I-2 synthetic census (counts == ND, 3 strata) -> PASS' in t, \
        'gate lines of the builder'
    with np.load(zf, allow_pickle=True) as z:
        old = {k: z[k] for k in z.files}
    fpm = grid['flow'] + grid['fup']
    shape = (3, 4, 12, 2, len(fpm), len(grid['kw']), 4, len(grid['ws']), 4, 20, 6)
    a = np.load(lf, mmap_mode='r')
    assert tuple(old['FPM']) == fpm and a.shape == shape and old['STD'].shape == shape[:8], (a.shape, shape)
    assert float(old['eta']) == 1.05 and float(old['wr']) == float('0.' + w), (old['eta'], old['wr'])
    del a
    assert 'KW' not in old and 'WS' not in old
    built = os.path.join(part, 'built.npz')
    os.rename(zf, built)
    np.savez(zf, **old, KW=np.array(grid['kw']), WS=np.array(grid['ws']))
    with np.load(zf, allow_pickle=True) as z:
        assert set(z.files) == set(old) | {'KW', 'WS'} and all(
            np.array_equal(z[k], old[k], equal_nan=(old[k].dtype.kind == 'f')) for k in old), 'read-back'
    os.remove(built)
    rec = {}
    for f in (zf, lf, tf):
        with open(f, 'rb+') as g:
            os.fsync(g.fileno())
        rec[os.path.basename(f)] = dict(bytes=os.path.getsize(f), sha256=sha256(f))
    js = os.path.join(part, f'{tag}.complete.json')
    with open(js + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        json.dump(rec, f, indent=1)
        f.flush()
        os.fsync(f.fileno())
    os.rename(js + '.tmp', js)
    move_in(part, out, tag, p)
    ws_, pr_, _, _ = memory()
    import cupy as cp
    pool = cp.get_default_memory_pool().total_bytes()/2.0**30
    print(f'FINISHED {tag}: {(time.time() - t0)/60:.2f} min; peak working set {ws_:.2f} GiB, peak private '
          f'{pr_:.2f} GiB; array pool on the card {pool:.2f} GiB', flush=True)


# --------------------------------------------------------- comparison by value
def where(vals, want, what):
    """index of each wanted value; each must occur exactly once"""
    vals = [float(x) for x in vals]
    for v in want:
        assert vals.count(float(v)) == 1, f'{what}: {v} in {vals}'
    return [vals.index(float(v)) for v in want]


def axes_of(npz, tag):
    """noise factors, companion factors and widths of a table"""
    import numpy as np
    with np.load(npz, allow_pickle=True) as z:
        f = [float(x) for x in z['FPM']]
        k = [float(x) for x in z['KW']] if 'KW' in z.files else None
        s = [float(x) for x in z['WS']] if 'WS' in z.files else None
        other = {x: z[x] for x in ('A_FINE', 'LNPI', 'SQ', 'D2', 'eta', 'wr')}
    if k is None:
        assert tag.startswith('wb1q'), tag      # its lists are in the builder's text only
        k, s = list(KW_SHORT), list(WS_SHORT)
    return f, k, s, other


def compare(new, ntag, old, otag, fpm, kw, ws):
    """largest |difference| of the log probabilities over the cells fpm x kw x
    ws, sliced by value in both tables; also NaN alike, the number of finite
    entries, and whether the other stored arrays are equal"""
    import numpy as np
    A, B = np.load(new[1], mmap_mode='r'), np.load(old[1], mmap_mode='r')
    (fa, ka, sa, oa), (fb, kb, sb, ob) = axes_of(new[0], ntag), axes_of(old[0], otag)
    assert A.shape[4:8:1] == (len(fa), len(ka), 4, len(sa)) and B.shape[4:8] == (len(fb), len(kb), 4, len(sb))
    ia = [where(fa, fpm, 'noise'), where(ka, kw, 'factor'), where(sa, ws, 'width')]
    ib = [where(fb, fpm, 'noise'), where(kb, kw, 'factor'), where(sb, ws, 'width')]
    d, alike, nfin = 0.0, True, 0
    for i in range(A.shape[0]):
        for q in range(A.shape[1]):
            a, b = np.asarray(A[i, q]), np.asarray(B[i, q])      # fc, ff, noise, factor, spread, width, ...
            a = a[:, :, ia[0]][:, :, :, ia[1]][:, :, :, :, :, ia[2]]
            b = b[:, :, ib[0]][:, :, :, ib[1]][:, :, :, :, :, ib[2]]
            assert a.shape == b.shape, (a.shape, b.shape)
            na, nb = np.isnan(a), np.isnan(b)
            alike &= bool(np.array_equal(na, nb))
            m = ~na & ~nb
            nfin += int(m.sum())
            if m.any():
                d = max(d, float(np.abs(a[m] - b[m]).max()))
    same = [k for k in oa if np.array_equal(oa[k], ob[k])]
    return d, alike, nfin, sorted(set(oa) - set(same))


# --------------------------------------------------------- modes
def table_list():
    return [(h, p) for h in H0S for p in POPS]


def plan():
    print(f'output directory: {OUT} (environment variable DR4_WS_TABLES)')
    print(f'cells per table: {len(FPM_LOW + FPM_UP)} x {len(KW)} x {len(WS)} = '
          f'{len(FPM_LOW + FPM_UP)*len(KW)*len(WS)}')
    print(f'noise factors {list(FPM_LOW + FPM_UP)}\ncompanion factors {list(KW)}\nwidths {list(WS)}')
    lpp = 3*4*12*2*14*7*4*6*4*20*6*8 + 128
    print(f'size: {lpp} bytes for the large file of a table, {12*lpp/1e9:.1f} GB for twelve')
    for i, (h, p) in enumerate(table_list()):
        tag = tag_of(h, p)
        print(f'\n{tag}: py -X utf8 calcs/dr4_ws_build.py one {h} {p}', flush=True)
        _, src = prepare(h, p, '10', tag, FULL, os.path.join(OUT, f'partial_{tag}_x'), quiet=i > 0)
        fs = [os.path.join(OUT, n) for n in names(tag, p)] + [os.path.join(OUT, f'{tag}.complete.json')]
        assert not any(in_repo(f) for f in fs)
        print('  environment: ' + ' '.join(f'{k}={v}' for k, v in sorted(os.environ.items())
                                           if k.startswith(ENV_PREFIXES)))
        print(f'  all checks PASS; final files outside the repository, existing now: '
              f'{sum(os.path.exists(f) for f in fs)} of {len(fs)}', flush=True)
    print('\nPLAN: all checks PASS; nothing built')


def gpu_used():
    r = subprocess.run(['nvidia-smi', '--query-gpu=memory.used', '--format=csv,noheader,nounits'],
                       capture_output=True, text=True)
    return int(r.stdout.split()[0])


def smoke():
    if os.path.exists(SMOKE_TXT):
        raise SystemExit(f'{SMOKE_TXT} exists; nothing is overwritten')
    out = f'{SMOKE_OUT}_{stamp()}'
    os.makedirs(out)
    L, good = [], True

    def say(s):
        L.append(s)
        print(s, flush=True)

    say('Small identity builds before the build of the tables at a share of 0.10 (calcs/dr4_ws_build.py smoke)')
    say(f'program SHA-256 {sha256(__file__)}; started {now()}; pass line: largest |difference| <= {MARK:g}, fixed')
    for s, c in SMOKES.items():
        g, tag = c['grid'], f'ws4s{s}{c["h"]}w{c["w"]}rnp{c["p"]}'
        fpm = g['flow'] + g['fup']
        n = len(fpm)*len(g['kw'])*len(g['ws'])
        say(f'({s}) share 0.{c["w"]}, H0 {c["h"][:2]}.{c["h"][2]}, population {c["p"]}: noise {list(fpm)} x factor '
            f'{list(g["kw"])} x width {list(g["ws"])} = {n} cells; stored table {c["stored"]}')
        con = os.path.join(out, f'console_{tag}.txt')
        base, peak, t0 = gpu_used(), 0, time.time()
        with open(con, 'x', encoding='utf-8') as f:
            pr = subprocess.Popen([sys.executable, '-X', 'utf8', '-u', os.path.abspath(__file__), 'smoke-build', s, out],
                                  cwd=ROOT, stdout=f, stderr=subprocess.STDOUT)
            while pr.poll() is None:
                peak = max(peak, gpu_used())
                time.sleep(1)
        dt = (time.time() - t0)/60
        if pr.returncode != 0:
            say(f'({s}) the build ended with exit code {pr.returncode}; see its console')
            good = False
            continue
        fin = [x for x in io.open(con, encoding='utf-8') if x.startswith('FINISHED')]
        say(f'({s}) built in {dt:.2f} min ({dt/n:.3f} min per cell, start-up included); card memory {base} MiB before, '
            f'peak {peak} MiB, difference {peak - base} MiB; {fin[-1].strip().split("; ", 1)[1]}')
        new = [os.path.join(out, x) for x in names(tag, c['p'])[:2]]
        d, alike, nf, ne = compare(new, tag, stored_files(c['stored'], c['p']), c['stored'], fpm, g['kw'], g['ws'])
        ok = d <= MARK and alike and nf > 0 and not ne
        good &= ok
        say(f'({s}) largest |difference| in log probability against {c["stored"]}: {d:.3e} over {nf} finite entries; '
            f'NaN alike {alike}; other stored arrays that differ: {ne or "none"} -> {"PASS" if ok else "FAIL"}')
        d2, _, _, _ = compare(new, tag, stored_files(c['other'], c['p']), c['other'], fpm, g['kw'], g['ws'])
        ok2 = d2 > MARK
        good &= ok2
        say(f'({s}) the comparison can fail: against {c["other"]} the largest |difference| is {d2:.3e} -> '
            f'{"PASS" if ok2 else "FAIL"}')
    say(f'ended {now()}')
    say(f'RESULT: {"PASS" if good else "FAIL"}')
    with io.open(SMOKE_TXT, 'x', encoding='ascii', newline='\n') as f:
        f.write('\n'.join(L) + '\n')
    sys.exit(0 if good else 1)


def log(s):
    line = f'{now()} {s}'
    print(line, flush=True)
    with io.open(LOG, 'a', encoding='ascii', newline='\n') as f:
        f.write(line + '\n')


def queue(n):
    assert 1 <= n <= 12, n
    os.makedirs(OUT, exist_ok=True)
    lk = lock(os.path.join(OUT, 'queue.lock'))
    if lk is None:
        raise SystemExit('another queue runs')
    log(f'queue start, {n} side by side; program SHA-256 {sha256(__file__)}')
    todo, run, bad = [], {}, []
    for h, p in table_list():
        tag = tag_of(h, p)
        st = finished(OUT, tag, p)
        if st == 'done':
            log(f'{tag} already finished, skipped')
        else:
            todo.append((h, p, tag))
    last, waiting = 0.0, False
    while todo or run:
        for tag, (pr, f, t0, p) in list(run.items()):
            if pr.poll() is None:
                continue
            f.close()
            del run[tag]
            st = finished(OUT, tag, p)
            log(f'end {tag} exit {pr.returncode} after {(time.time() - t0)/60:.1f} min: {st}')
            if pr.returncode != 0 or st != 'done':
                bad.append(tag)
        if todo and len(run) < n and time.time() - last >= 15:
            _, _, free, commit = memory()
            if min(free, commit) < 10:
                if not waiting:
                    log(f'waiting for memory: free {free:.1f} GiB, commit {commit:.1f} GiB (needs 10)')
                waiting = True
            else:
                waiting = False
                h, p, tag = todo.pop(0)
                f = open(os.path.join(OUT, f'console_{tag}_{stamp()}.txt'), 'x', encoding='utf-8')
                pr = subprocess.Popen([sys.executable, '-X', 'utf8', '-u', os.path.abspath(__file__), 'one', h, p],
                                      cwd=ROOT, stdout=f, stderr=subprocess.STDOUT)
                last = time.time()
                run[tag] = (pr, f, last, p)
                log(f'start {tag} (process {pr.pid})')
        time.sleep(5)
    done = sum(finished(OUT, tag_of(h, p), p) == 'done' for h, p in table_list())
    log(f'queue end: {done} of 12 finished' + (f'; not finished in this run: {", ".join(bad)}' if bad else ''))
    sys.exit(0 if done == 12 else 1)


def check():
    import numpy as np
    if os.path.exists(CHECK_TXT):
        raise SystemExit(f'{CHECK_TXT} exists; nothing is overwritten')
    L, good = [], True

    def say(s):
        L.append(s)
        print(s, flush=True)

    kw = [k for k in KW if k in KW_SHORT]
    fpm = FPM_LOW + FPM_UP[:5]
    n = len(fpm)*len(kw)*len(WS_SHORT)
    say(f'Tables at a share of 0.10 against the stored tables wb1q at the same share, on the {n} shared cells '
        f'(calcs/dr4_ws_build.py check)')
    say(f'program SHA-256 {sha256(__file__)}; started {now()}; pass line: largest |difference| <= {MARK:g}, fixed')
    for h, p in table_list():
        tag, old = tag_of(h, p), f'wb1q{h}w10rnp{p}'
        st = finished(OUT, tag, p)
        if st != 'done':
            say(f'{tag}: {st} -> FAIL')
            good = False
            continue
        new = [os.path.join(OUT, x) for x in names(tag, p)]
        d, alike, nf, ne = compare(new, tag, stored_files(old, p), old, fpm, kw, WS_SHORT)
        # every cell of the full grid: probabilities of a bin sum to 1
        A = np.load(new[1], mmap_mode='r')
        off, nan = 0.0, 0
        for i in range(A.shape[0]):
            for q in range(A.shape[1]):
                s = np.exp(np.asarray(A[i, q])).sum(axis=(-2, -1))
                nan += int(np.isnan(s).sum())
                off = max(off, float(np.nanmax(np.abs(s - 1.0))))
        fa, ka, sa, _ = axes_of(new[0], tag)
        grid = tuple(fa) == FPM_LOW + FPM_UP and tuple(ka) == KW and tuple(sa) == WS
        ok = d <= MARK and alike and nf > 0 and not ne and off <= MARK and grid
        good &= ok
        say(f'{tag}: largest |difference| {d:.3e} over {nf} finite entries; NaN alike {alike}; other stored arrays '
            f'that differ: {ne or "none"}; full grid {grid}; largest |sum of probabilities - 1| {off:.1e}, bins '
            f'without a value {nan} -> {"PASS" if ok else "FAIL"}')
        want = json.load(open(os.path.join(OUT, f'{tag}.complete.json'), encoding='utf-8'))
        for f in new:
            b, s = os.path.basename(f), sha256(f)
            same = s == want[b]['sha256']
            good &= same
            say(f'  {b} {os.path.getsize(f)} bytes SHA-256 {s}' + ('' if same else ' DIFFERS from the build -> FAIL'))
    say(f'ended {now()}')
    say(f'RESULT: {"PASS" if good else "FAIL"}')
    with io.open(CHECK_TXT, 'x', encoding='ascii', newline='\n') as f:
        f.write('\n'.join(L) + '\n')
    sys.exit(0 if good else 1)


def main():
    a = sys.argv[1:]
    os.chdir(ROOT)
    assert not in_repo(OUT), 'DR4_WS_TABLES must be outside the repository'
    if a == ['plan']:
        plan()
    elif a == ['smoke']:
        smoke()
    elif len(a) == 3 and a[0] == 'smoke-build' and a[1] in SMOKES:
        c = SMOKES[a[1]]
        build(c['h'], c['p'], c['w'], f'ws4s{a[1]}{c["h"]}w{c["w"]}rnp{c["p"]}', c['grid'], a[2])
    elif len(a) == 3 and a[0] == 'one' and a[1] in H0S and a[2] in POPS:
        build(a[1], a[2], '10', tag_of(a[1], a[2]), FULL, OUT)
    elif len(a) == 2 and a[0] == 'queue':
        queue(int(a[1]))
    elif a == ['check']:
        check()
    else:
        raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
