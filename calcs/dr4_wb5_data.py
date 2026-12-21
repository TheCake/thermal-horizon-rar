"""dr4_wb5_data.py: the data side of the wide pairs for the plain test WB5
(WB1's mode unblind-B2), run by WB1's data program calcs/dr4_wb1_data.py,
imported UNCHANGED (SHA-256 checked against WB1's registered value), with only
what must differ for WB5 redirected in the imported module objects (this
process only; no file of WB1 to WB4 is written or edited). A copy of
calcs/dr4_wb4_data.py (never run: WB4 stopped before its pull) with the WB4
names replaced by WB5 names and two changes of substance:

  gates     WB4's mark3 and rates gates are replaced by ONE gate,
            data/dr4_wb5_gate.txt (kind wb5; written by
            `calcs/dr4_wb5_read.py identity`). GATE_B1 -> WB4's
            data/dr4_wb4_gate_B1.txt (the close-pair step, read only);
            GATE_A, GATE_MARK2 stay WB1's. WB1's unblind() names the mark3
            gate in two literal lines, so unblind_wb5 is WB1's unblind()
            compiled from WB1's own source text with exactly four
            replacements, each asserted to occur once (REPL below): its name;
            the dict of real gates (mark3 -> wb5); the list of gates the
            lock checks (mark3 -> wb5); and the reconcile line of the pull
            directories (B1 must end COMPLETE, B2 COMPLETE or GAPS). It runs
            in WB1's module namespace. The lock checks the wb5 gate as every
            other (kind line, PASS, list q, the list's SHA-256, pull B1's
            manifest, no rehearsal marker) and writes gate_wb5_sha256 into
            the meta in place of gate_mark3_sha256.
  missing   SPEC section 3 and its refinement of 2026-12-21: a wide pair is
            read if both its stars returned a complete row (a motion row
            with the manifest's DR4 identifier, pmra and pmdec not missing,
            and a completed radial-velocity part). The step goes ahead only
            if (a) no close pair is lost, (b) at most MAX_LOST = 56 of the
            11,348 wide pairs are lost in all (0.5 per cent), and (c) in
            EVERY CLEAN stratum x wide bin (the clean strata of the
            configuration calcs/dr4_wb4_cfg.json, key `clean`, read at run
            time; strata from the manifest kept_pairs.csv of pull A, known
            before any motion) at most 1 per cent of the kept pairs are lost
            (lost * 100 <= kept); the other strata count only toward (b).
            The lost count per stratum and bin is printed (every stratum,
            the clean ones marked). The check runs twice: V9, before the
            lock, from the pull directory's gaps.csv (identifiers and
            reasons, no motion; a refusal writes nothing), and again in
            data_side_wb5 from pullB.vot (which must give the same pairs).
            The lost pairs are listed by pair id in the meta (lost_pairs) and
            in <prefix>_lost.csv (pair, sep_bin, stratum).
  checks    data_side_wb5 also asserts: the pair ids used are unique, each is
            a row of the candidate list (0 <= id < its length, identifiers
            equal to the list's); every cell index written is in range
            (stratum 0-3, bin 0-3, speed cell 0-19, angle cell 0-5).
  meta      META_KEYS: WB1's minus gate_mark3_sha256, plus gate_wb5_sha256,
            n_lost, n_wide_kept, lost_pairs; need_keys likewise
            (gate_wb5_sha256, n_lost, n_wide_kept required for which=all).
            load_data() of this module (WB1's, with these redirects) is the
            reference consumer. NOTE for readers: calcs/dr4_wb4_decide.py's
            own load_data(need_test4=True) asks gate_mark3_sha256 and would
            refuse a WB5 file.
  outputs   real_prefix('unblind-B2') -> data/dr4_wb5_data_all (npz,
            _pairs.csv, _test4.csv, _lost.csv, .attempt, _status.txt,
            _status_FAILED_<k>.txt, .lock.d); REAL_PREFIXES ->
            ('dr4_wb5_data_all',); every name written is asserted not to start
            with dr4_wb1 .. dr4_wb4.
  job record  pull A and B1 jobs are in data/dr4_wb1_jobs.jsonl, pull B2's
            in data/dr4_wb5_jobs.jsonl; dr4_wb1_real.jobs_for is replaced (in
            this process) by a function that reads both and joins them. A B2
            directory made by `dr4_wb5_pull.py B2again` names its source
            directory in from.txt; the jobs of the source are added to the
            meta under the source's name (jobs_for is asked for both).
  record    INPUT_MODULES += dr4_wb5_data.py, dr4_wb5_pull.py.
  Not redirected: the velocity rules, the arithmetic, the attempt / resume /
  status logic: WB1's.

Checks of WB5 before WB1's lock (nothing loaded, nothing written):
  V1 WB5_UNBLIND=1; V2 calcs/dr4_wb1_data.py has WB1's registered SHA-256;
  V3 the directories are WB1's pull A and pull B1 and a
     data/dr4_wb5_pull_B2_* directory; V4 data/dr4_wb5_gate.txt passes the
     pull wrapper's gate5_ok (kind wb5, list, pull B1 manifest, list q,
     test WB5, mark3 pkl SHA-256 now, PASS); V4b WB4's gate B1 holds
     `test: WB4`; V5 pull B2's jobs are in data/dr4_wb5_jobs.jsonl and none in
     WB1's to WB4's records; V6 no data/dr4_wb1..4_data_all* file exists;
     V7 calcs/dr4_wb2..4_data.py not imported; V8 every redirected name is a
     WB5 name; V9 pull B2's reconcile.txt ends COMPLETE or GAPS and its
     gaps.csv passes the allowance (a), (b), (c) above (56 in all; 1 per
     cent per clean cell).

Modes (repository root; environment WB1_SAMPLE=cand WB1_LIST=v4, as WB1's
data side, because it imports calcs/dr4_wb1_real.py and calcs/dr4_wb1_model.py):
  check <dirA> <dirB1> <dirB2>
      V1 is not required; V2-V9 printed; if they hold, WB1's whole lock is
      run and stopped just before the step lock: nothing written, no motion read.
  unblind-B2 <dirA> <dirB1> <dirB2> [--resume]
      the data side (WB5_UNBLIND=1).
"""
import csv
import hashlib
import inspect
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

WB1_DATA_SHA = 'e75265b1cb8486276ba38113e33d82016e6784860d13905e9233cbe5f8582de2'
WB1_DATA_PATH = os.path.join(HERE, 'dr4_wb1_data.py')
WB1_ADIR = 'data/dr4_wb1_pull_A_20261219T112642Z'
WB1_B1DIR = 'data/dr4_wb1_pull_B1_20261220T040924Z'
WB1_JOBS = 'data/dr4_wb1_jobs.jsonl'
OLD_JOBS = ('data/dr4_wb2_jobs.jsonl', 'data/dr4_wb3_jobs.jsonl', 'data/dr4_wb4_jobs.jsonl')   # read only (V5)
OLD_PREFIXES = ('dr4_wb1', 'dr4_wb2', 'dr4_wb3', 'dr4_wb4')
WB5_JOBS = 'data/dr4_wb5_jobs.jsonl'
GATE5 = 'data/dr4_wb5_gate.txt'
GATE_B1_WB4 = 'data/dr4_wb4_gate_B1.txt'
PREFIX5 = 'data/dr4_wb5_data_all'
MAX_LOST = 56                    # of the 11,348 wide pairs (0.5 per cent; coordinator's final form, 2026-12-21)
CFG = 'calcs/dr4_wb4_cfg.json'   # the configuration WB5 shares with WB4; its key `clean` names the clean strata
CFG_SHA = '7145caa660edfa05e8de15089ac437f3c15a40519f1028a0b7c50fe4590dbd29'   # WB4's, named in its gate B1
CELL_PERCENT = 1                 # at most 1 per cent lost in every CLEAN stratum x wide bin
N_WIDE = 11348


def _sha_path(p):
    with open(p, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


def assert_wb5_name(p):
    b = os.path.basename(os.path.normpath(p))
    if b.startswith(OLD_PREFIXES):
        raise SystemExit(f'REFUSED: a WB1-WB4 name: {p}')
    return p


_DATA_SHA_NOW = _sha_path(WB1_DATA_PATH)
_OTHER_DATA_IMPORTED = [m for m in ('dr4_wb2_data', 'dr4_wb3_data', 'dr4_wb4_data') if m in sys.modules]
import dr4_wb1_data as D                                        # noqa: E402
import dr4_wb5_pull as PW                                       # noqa: E402  (installs GATE_KIND wb5 in dr4_wb1_pull)

ORIG = dict(GATE_B1=D.GATE_B1, GATE_MARK3=D.GATE_MARK3, REAL_PREFIXES=D.REAL_PREFIXES,
            INPUT_MODULES=D.INPUT_MODULES, META_KEYS=D.META_KEYS)
D.GATE_B1 = GATE_B1_WB4
D.GATE_WB5 = GATE5
D.REAL_PREFIXES = ('dr4_wb5_data_all',)
D.INPUT_MODULES = tuple(D.INPUT_MODULES) + ('dr4_wb5_data.py', 'dr4_wb5_pull.py', 'dr4_wb4_cfg.json')  # + the configuration
D.META_KEYS = tuple(k for k in D.META_KEYS if k != 'gate_mark3_sha256') + (
    'gate_wb5_sha256', 'n_lost', 'n_wide_kept', 'lost_pairs', 'lost_csv_sha256')
_wb1_need_keys = D.need_keys


def _need_keys_wb5(meta):
    k = [x for x in _wb1_need_keys(meta) if x != 'gate_mark3_sha256']
    if meta.get('which') == 'all':
        k += ['gate_wb5_sha256', 'n_lost', 'n_wide_kept', 'lost_csv_sha256']
    return k


D.need_keys = _need_keys_wb5


def _real_prefix_wb5(mode):
    if mode != 'unblind-B2':
        raise SystemExit(f'dr4_wb5_data: mode {mode!r}: only unblind-B2 exists in WB5')
    return PREFIX5


D.real_prefix = _real_prefix_wb5


# ---------------------------------------------------------------- the lost pairs
def read_gaps(b2):
    """gaps.csv of a WB5 pull B2 directory -> list of (pair, star, source_id, reason); no motion read"""
    p = os.path.join(b2, 'gaps.csv')
    with io.open(p, encoding='utf-8') as f:
        r = list(csv.reader(f))
    if not r or ','.join(r[0]) != PW.GAPS_HEAD:
        raise SystemExit(f'{p}: header is not {PW.GAPS_HEAD!r}')
    return [(int(a), int(b), int(c), d) for a, b, c, d in r[1:]]


def clean_strata(cfg_path=None):
    """the clean strata (0-based) of the configuration, key `clean`; never hard-coded"""
    import json
    p = cfg_path or os.path.join(ROOT, CFG)
    if cfg_path is None and _sha_path(p) != CFG_SHA:
        raise SystemExit(f'REFUSED: {CFG} has SHA-256 {_sha_path(p)}, not the registered {CFG_SHA}')
    c = json.load(io.open(p, encoding='utf-8'))['clean']
    if not (c and all(isinstance(x, int) and 0 <= x < 4 for x in c)):
        raise SystemExit(f'REFUSED: clean strata {c!r} in {p}')
    return tuple(sorted(c))


def allowance(lost_pairs, K, clean=None):
    """SPEC section 3, final form: -> (ok, why, table lines). K: the manifest (pair, sep_bin, stratum) of
    pull A. (a) no close pair lost, (b) at most MAX_LOST wide pairs lost in all, (c) in every CLEAN stratum
    (clean_strata(), from the configuration) x wide bin (1-3) lost * 100 <= CELL_PERCENT * kept; the other strata
    count toward (b) only. A lost id that is not a kept pair refuses."""
    import numpy as np
    clean = clean_strata() if clean is None else tuple(clean)
    pair = np.asarray(K['pair'])
    pos = {int(p): i for i, p in enumerate(pair.tolist())}
    lost = sorted(set(int(x) for x in lost_pairs))
    alien = [p for p in lost if p not in pos]
    idx = np.array([pos[p] for p in lost if p in pos], dtype=np.int64)
    lb = np.asarray(K['sep_bin'])[idx] if len(idx) else np.zeros(0, dtype=np.int64)
    lq = np.asarray(K['stratum'])[idx] if len(idx) else np.zeros(0, dtype=np.int64)
    lines, over = [], []
    for b in (1, 2, 3):
        cells = []
        for q in range(4):
            n = int(np.sum((np.asarray(K['sep_bin']) == b) & (np.asarray(K['stratum']) == q)))
            m = int(np.sum((lb == b) & (lq == q)))
            cells.append(f'q{q + 1}{"*" if q in clean else ""} {m}/{n}')
            if q in clean and m*100 > CELL_PERCENT*n:
                over.append(f'stratum {q + 1} bin {b}: {m} of {n}')
        lines.append(f'  lost per stratum, wide bin {b}: ' + ', '.join(cells))
    nclose = int(np.sum(lb == 0))
    nwide = len(lost) - nclose - len(alien)
    lines.insert(0, f'  lost pairs: close {nclose} (none allowed), wide {nwide} (at most {MAX_LOST} of {N_WIDE:,}), '
                    f'not kept pairs {len(alien)}; clean strata (*, from {CFG}): '
                    f'{[q + 1 for q in clean]}, at most {CELL_PERCENT} per cent lost in each of their wide cells')
    why = []
    if alien:
        why.append(f'{len(alien)} lost ids are not kept pairs of the manifest: {alien[:10]}')
    if nclose:
        why.append(f'{nclose} close pairs lost (the close bin must be complete)')
    if nwide > MAX_LOST:
        why.append(f'{nwide} wide pairs lost, more than {MAX_LOST} of {N_WIDE:,}')
    if over:
        why.append(f'more than {CELL_PERCENT} per cent lost in clean ' + '; '.join(over))
    return (not why), ('; '.join(why) or f'{nwide} wide pairs lost (at most {MAX_LOST}), every clean cell at most '
                                         f'{CELL_PERCENT} per cent'), lines


def lost_of(K, use, key, allB, rv_failed):
    """the kept pairs of `use` (indices into the manifest K) whose two stars are not both in pull B with the
    manifest's DR4 identifier, a pmra and pmdec not missing, and (B2) a completed radial-velocity part.
    key: {(star, source_id): row of allB}; rv_failed: set of stars. -> (bool array over use, jj {c: rows})"""
    import numpy as np
    import dr4_wb1_real as W
    k = np.asarray(use)
    lost = np.zeros(len(k), dtype=bool)
    jj = {}
    for c in '12':
        st = 2*K['pair'][k] + (0 if c == '1' else 1)
        j_ = np.array([key.get((int(s_), int(i_)), -1) for s_, i_ in zip(st, K['source_id' + c][k])],
                      dtype=np.int64)
        lost |= j_ < 0
        for nm in ('pmra', 'pmdec'):
            v = np.full(len(k), np.nan)
            v[j_ >= 0] = allB[nm][j_[j_ >= 0]]
            lost |= W.missing(v)
        lost |= np.isin(st, np.array(sorted(rv_failed), dtype=np.int64))
        jj[c] = j_
    return lost, jj


def check_ids_cells(pair_ids, n_list, stratum, sbin, iv, ig):
    """the refinement's checks on what is written: unique pair ids, each a row of the candidate list, every
    cell index in range. -> list of problems (empty = holds)"""
    import numpy as np
    bad = []
    p = np.asarray(pair_ids)
    if len(np.unique(p)) != len(p):
        bad.append(f'{len(p) - len(np.unique(p))} pair ids repeated')
    if len(p) and (p.min() < 0 or p.max() >= n_list):
        bad.append(f'pair ids outside the candidate list (0..{n_list - 1})')
    for nm, a, hi in (('stratum', stratum, 4), ('sbin', sbin, 4), ('iv', iv, D.NV), ('ig', ig, D.NG)):
        a = np.asarray(a)
        if len(a) and (a.min() < 0 or a.max() >= hi):
            bad.append(f'{nm} outside 0..{hi - 1}')
    return bad


def data_side_wb5(d, rows, i1, i2, adir, bdirs, rot, rv, which):
    """WB1's data_side (dr4_wb1_data.py L266-334) with SPEC section 3: the lost wide pairs are dropped and
    listed (allowance) instead of a STOP at the first missing star"""
    import numpy as np
    import dr4_wb1_real as W
    K = W.read_kept(adir)
    if not W.check_kept(K):
        raise SystemExit('STOP: the manifest edges or strata do not check')
    if not (np.array_equal(i1[K['pair']], K['edr3_source_id1'])
            and np.array_equal(i2[K['pair']], K['edr3_source_id2'])):
        raise SystemExit('STOP: manifest: identifiers differ from the list')
    use = (K['sep_bin'] == 0) if which == 'B1' else np.ones(len(K['pair']), dtype=bool)
    Bt = {k_: W.read_vot(os.path.join(dr, 'pullB.vot')) for k_, dr in bdirs.items() if dr}
    cols = ('pmra', 'pmdec', 'radial_velocity', 'radial_velocity_error')
    allB = {c: np.concatenate([np.asarray(Bt[k_][c], dtype=np.float64) for k_ in sorted(Bt)]) for c in cols}
    allstar = np.concatenate([np.asarray(Bt[k_]['star'], dtype=np.int64) for k_ in sorted(Bt)])
    allsid = np.concatenate([np.asarray(Bt[k_]['source_id'], dtype=np.int64) for k_ in sorted(Bt)])
    key = {}
    for j, (s_, i_) in enumerate(zip(allstar, allsid)):
        if (int(s_), int(i_)) in key:
            raise SystemExit('STOP: pull B returned a star twice')
        key[(int(s_), int(i_))] = j
    gaps = read_gaps(bdirs['B2']) if bdirs.get('B2') else []
    rv_failed = {g[1] for g in gaps if g[3] == 'rv_part_failed'}
    k0 = np.nonzero(use)[0]
    lost, _ = lost_of(K, k0, key, allB, rv_failed)
    lost_pairs = sorted(int(x) for x in K['pair'][k0][lost])
    ok, why, table = allowance(lost_pairs, K)
    print('\n'.join(['data side, the lost pairs counted from pullB.vot:'] + table))
    if not ok:
        raise SystemExit(f'STOP: {why}')
    gap_pairs = sorted({g[0] for g in gaps})
    if lost_pairs != gap_pairs:
        raise SystemExit(f'STOP: the lost pairs counted from pullB.vot ({len(lost_pairs)}) differ from the pull\'s '
                         f'gaps.csv ({len(gap_pairs)})')
    k = k0[~lost]
    _, jj = lost_of(K, k, key, allB, rv_failed)
    if not all(np.all(jj[c] >= 0) for c in '12'):
        raise SystemExit('STOP: a kept pair without its star rows after the lost pairs were dropped')
    n = len(d)
    rows_u = rows[K['pair'][k]]
    keep = np.zeros(n, dtype=bool)
    keep[rows_u] = True
    pm = {}
    for nm in ('pmra', 'pmdec'):
        for c in '12':
            a = np.full(n, np.nan)
            a[rows_u] = allB[nm][jj[c]]
            pm[nm + c] = a
    view, rvcnt = D.rv_view(d, rows_u, jj, allB, rv)
    V = D.velocities(view, keep, pm, rot)
    order = np.argsort(rows_u)
    if not np.array_equal(rows_u[order], np.nonzero(keep)[0]):
        raise SystemExit('STOP: catalogue rows of the kept pairs repeated or out of order')
    ko = k[order]
    if not np.array_equal(W.sbin_of(V['s_d']), K['sep_bin'][ko]):
        raise SystemExit('STOP: bins differ from the manifest')
    D2, iv, ig = D.strata_D2(V['vt_d'], V['gam_d'], K['stratum'][ko], K['sep_bin'][ko])
    bad = check_ids_cells(K['pair'][ko], len(i1), K['stratum'][ko], K['sep_bin'][ko], iv, ig)
    if bad:
        raise SystemExit('STOP: ' + '; '.join(bad))
    wide = K['sep_bin'][k0] > 0
    posk = {int(p): i for i, p in enumerate(K['pair'].tolist())}
    return dict(D2=D2, stratum=K['stratum'][ko], sbin=K['sep_bin'][ko],
                iv=iv, ig=ig, q=K['ruwe_max'][ko], vt=V['vt_d'],
                gam=V['gam_d'], s_d=V['s_d'], pair=K['pair'][ko],
                row=rows_u[order], sid1=K['edr3_source_id1'][ko],
                sid2=K['edr3_source_id2'][ko], rv_counts=rvcnt, rvs=V['rvs'],
                n_used=len(k), n_kept=len(K['pair']), edges=K['edges'],
                lost_pairs=lost_pairs, n_wide_kept=int(wide.sum()),
                lost_rows=[(p, int(K['sep_bin'][posk[p]]), int(K['stratum'][posk[p]])) for p in lost_pairs])


D.data_side = data_side_wb5
_wb1_write_data = D.write_data


def _write_data_wb5(prefix, R, meta, which, cls, names=None):
    """WB1's write_data with the lost pairs: for which=all, <prefix>_lost.csv is written whole to the temporary
    name unblind_wb5 gives (names['lost']; published exclusively with the other outputs by WB1's publish loop and
    compared byte for byte on a resume), its SHA-256 in meta lost_csv_sha256 and in the status file, the ids in
    meta lost_pairs; every name refused if it is a WB1-WB4 name"""
    names = dict(names or {})
    for p_ in [prefix] + list(names.values()):
        assert_wb5_name(p_)
    if which == 'all':
        lost_path = names.pop('lost', None)
        if lost_path is None:
            raise SystemExit('STOP: no temporary name for the lost-pairs file')
        if os.path.exists(lost_path):
            raise SystemExit(f'STOP: {lost_path} exists')
        txt = 'pair,sep_bin,stratum\n' + ''.join(f'{p},{b},{q}\n' for p, b, q in R['lost_rows'])
        with io.open(lost_path, 'x', encoding='utf-8', newline='\n') as f:
            f.write(txt)
            f.flush()
            os.fsync(f.fileno())
        meta = dict(meta, n_lost=len(R['lost_pairs']), n_wide_kept=R['n_wide_kept'],
                    lost_pairs=list(R['lost_pairs']), lost_csv_sha256=_sha_path(lost_path))
    m = _wb1_write_data(prefix, R, meta, which, cls, names=names or None)
    if which == 'all':
        m = dict(m, lost_csv_sha256=meta['lost_csv_sha256'])
    return m


D.write_data = _write_data_wb5

REPL = (('def unblind(mode, adir, b1, b2,', 'def unblind_wb5(mode, adir, b1, b2,'),
        ("real = dict(A=GATE_A, mark2=GATE_MARK2, B1=GATE_B1, mark3=GATE_MARK3)",
         "real = dict(A=GATE_A, mark2=GATE_MARK2, B1=GATE_B1, wb5=GATE_WB5)"),
        ("need_g = ['mark2', 'B1', 'mark3'] if mode == 'unblind-B2' else ['mark2']",
         "need_g = ['mark2', 'B1', 'wb5'] if mode == 'unblind-B2' else ['mark2']"),
        ("if not os.path.isfile(os.path.join(bdir, 'pullB.vot')) or last != 'COMPLETE':",
         "if not os.path.isfile(os.path.join(bdir, 'pullB.vot')) or last not in "
         "(('COMPLETE', 'GAPS') if bdir == b2 else ('COMPLETE',)):"),
        ("[('test4', prefix + '_test4.csv')] if which == 'all' else [])",
         "[('test4', prefix + '_test4.csv'), ('lost', prefix + '_lost.csv')] if which == 'all' else [])"),
        ('return _unblind_locked(mode, prefix,', 'return _unblind_locked_wb5(mode, prefix,'))
REPL_L = (('def _unblind_locked(mode, prefix,', 'def _unblind_locked_wb5(mode, prefix,'),
          ("""[f'test4_csv_sha256: {meta["test4_csv_sha256"]}']""",
           """[f'test4_csv_sha256: {meta["test4_csv_sha256"]}', f'lost_csv_sha256: {meta["lost_csv_sha256"]}']"""))


def _build_unblind_wb5():
    out = []
    for fn, repl, new in ((D._unblind_locked, REPL_L, '_unblind_locked_wb5'), (D.unblind, REPL, 'unblind_wb5')):
        src = inspect.getsource(fn)
        for a, b in repl:
            n = src.count(a)
            if n != 1:
                raise SystemExit(f'REFUSED: the source of dr4_wb1_data.{fn.__name__} holds {a!r} {n} times, '
                                 f'not once')
            src = src.replace(a, b)
        exec(compile(src, f'{WB1_DATA_PATH} ({fn.__name__} -> {new}, {len(repl)} replacements)', 'exec'),
             D.__dict__)
        out.append(src)
    return D.__dict__['unblind_wb5'], out[1] + '\n' + out[0]


unblind_wb5, UNBLIND_WB5_SRC = _build_unblind_wb5()


def load_data(npz, consumer_class, pairs_csv=None, test4_csv=None):
    """WB1's reference consumer with the WB5 meta form, refused unless the status file <prefix>_status.txt says
    `status: DONE` and names this npz's SHA-256 and the hashes of the pairs, test4 and lost files that the meta
    names, and those files (given, or beside the npz) have them; the lost file's ids equal meta lost_pairs and
    n_lost <= MAX_LOST"""
    pre = npz[:-4]
    pairs_csv = pairs_csv or pre + '_pairs.csv'
    counts, pairs, meta = D.load_data(npz, consumer_class, pairs_csv, test4_csv)
    stat = pre + '_status.txt'
    sl = io.open(stat, encoding='utf-8').read().splitlines() if os.path.isfile(stat) else []
    sv = {x.split(': ', 1)[0]: x.split(': ', 1)[1] for x in sl[1:] if ': ' in x}
    if not sl or sl[0] != 'status: DONE' or sv.get('npz_sha256') != _sha_path(npz) \
            or sv.get('pairs_csv_sha256') != meta.get('pairs_csv_sha256') or sv.get('class') != meta.get('class'):
        raise SystemExit(f'REFUSED: {stat} absent, not DONE, of another class, or not naming this npz and its '
                         f'pairs file')
    if meta.get('which') == 'all':
        t4 = test4_csv or pre + '_test4.csv'
        lc = pre + '_lost.csv'
        for path, key in ((t4, 'test4_csv_sha256'), (lc, 'lost_csv_sha256')):
            if not os.path.isfile(path) or _sha_path(path) != meta.get(key) or sv.get(key) != meta.get(key):
                raise SystemExit(f'REFUSED: {path}: SHA-256 differs from meta or status {key}')
        rows_ = [ln.split(',') for ln in io.open(lc, encoding='utf-8').read().splitlines()[1:] if ln]
        got = [int(r[0]) for r in rows_]
        if got != list(meta['lost_pairs']) or len(got) != meta['n_lost'] or meta['n_lost'] > MAX_LOST:
            raise SystemExit(f'REFUSED: {lc}: lost pairs differ from the meta or exceed {MAX_LOST}')
    return counts, pairs, meta


_W = None
_wb1_jobs_for = None


def _jobs_for_both(dirs, jobs=None):
    """WB1's jobs_for on WB1's record and on WB5's, joined per directory (WB1's first); a B2again directory
    also brings the jobs of the directories it took parts from (from.txt), under their own names"""
    dirs = list(dirs)
    for x in list(dirs):
        for src in PW.from_dirs(x):
            if src not in dirs:
                dirs.append(src)
    a = _wb1_jobs_for(dirs, WB1_JOBS)
    b = _wb1_jobs_for(dirs, WB5_JOBS)
    return {k: a[k] + b[k] for k in a}


def install_jobs():
    """import dr4_wb1_real (needs WB1_SAMPLE=cand) and replace its jobs_for in this process"""
    global _W, _wb1_jobs_for
    if _W is None:
        import dr4_wb1_real as W
        _W, _wb1_jobs_for = W, W.jobs_for
        W.jobs_for = _jobs_for_both
    return _W


def redirect_problems():
    """V8: every name this wrapper redirects is a WB5 name (asserted before anything runs)"""
    bad = []
    if D.real_prefix('unblind-B2') != PREFIX5 or D.REAL_PREFIXES != ('dr4_wb5_data_all',):
        bad.append(f'real_prefix / REAL_PREFIXES = {D.REAL_PREFIXES}')
    if D.GATE_B1 != GATE_B1_WB4 or D.GATE_WB5 != GATE5:
        bad.append(f'GATE_B1 = {D.GATE_B1}, GATE_WB5 = {D.GATE_WB5}')
    if 'dr4_wb5_data.py' not in D.INPUT_MODULES:
        bad.append('INPUT_MODULES lacks dr4_wb5_data.py')
    if D.data_side is not data_side_wb5 or D.write_data is not _write_data_wb5 or D.need_keys is not _need_keys_wb5:
        bad.append('data_side, write_data or need_keys not the WB5 function')
    if 'gate_mark3_sha256' in D.META_KEYS or 'gate_wb5_sha256' not in D.META_KEYS:
        bad.append('META_KEYS not the WB5 form')
    if 'GATE_MARK3' in UNBLIND_WB5_SRC or "'mark3'" in UNBLIND_WB5_SRC or '_unblind_locked_wb5(' not in UNBLIND_WB5_SRC:
        bad.append('unblind_wb5 still names the mark3 gate')
    if _W is not None and _W.jobs_for is not _jobs_for_both:
        bad.append('dr4_wb1_real.jobs_for is not the joined WB1 + WB5 function')
    try:
        assert_wb5_name(PREFIX5)
    except SystemExit as ex:
        bad.append(str(ex))
    return bad


_BAD = redirect_problems()
if _BAD:
    raise SystemExit('REFUSED: redirection of the data module incomplete: ' + '; '.join(_BAD))


def v9_check(b2, adir):
    """V9 from the pull directory alone (identifiers and reasons; no motion): (ok, text, table lines)"""
    try:
        rc = io.open(os.path.join(b2, 'reconcile.txt'), encoding='utf-8').read().splitlines()
        last = rc[-1] if rc else ''
        gaps = read_gaps(b2)
        import dr4_wb1_real as W
        K = W.read_kept(adir)
        ok, why, table = allowance([g[0] for g in gaps], K)
        ok = ok and last in ('COMPLETE', 'GAPS') and ((last == 'COMPLETE') == (not gaps))
        return ok, f"V9 pull B2 reconcile.txt ends {last!r}; gaps.csv: {len(gaps)} stars; {why}", table
    except (Exception, SystemExit) as ex:
        return False, (f"V9 pull B2's reconcile.txt or gaps.csv not readable ({type(ex).__name__}: "
                       f"{str(ex)[:120]})"), []


def wb5_checks(adir, b1, b2, need_go=True):
    install_jobs()
    c = []
    if need_go:
        c.append(('V1 WB5_UNBLIND=1', os.environ.get('WB5_UNBLIND') == '1'))
    c.append((f"V2 calcs/dr4_wb1_data.py has WB1's registered SHA-256 {WB1_DATA_SHA[:16]}... "
              f"(now {_DATA_SHA_NOW[:16]}...)", _DATA_SHA_NOW == WB1_DATA_SHA))
    nb2 = os.path.normpath(b2 or '').replace(os.sep, '/')
    c.append((f"V3 directories: WB1's pull A {WB1_ADIR}, WB1's pull B1 {WB1_B1DIR}, a WB5 pull B2 "
              f"data/dr4_wb5_pull_B2_* (given {adir}, {b1}, {b2})",
              os.path.normpath(adir) == os.path.normpath(WB1_ADIR)
              and os.path.normpath(b1) == os.path.normpath(WB1_B1DIR)
              and nb2.startswith('data/dr4_wb5_pull_B2_') and os.path.isdir(b2 or '')))
    try:
        import dr4_wb1_model as M
        man1, why1 = PW.P.verify_manifest(b1)
        okg, whyg = PW.gate5_ok(M.CAND_SHA, man1) if man1 else (False, why1)
    except (Exception, SystemExit) as ex:
        okg, whyg = False, f'{type(ex).__name__}: {str(ex)[:120]}'
    c.append((f"V4 {GATE5} passes gate5_ok (kind wb5, list, pull B1 manifest, list q, test WB5, mark3 pkl, PASS)"
              + (f" ({whyg})" if whyg else ''), okg))
    c.append((f"V4b {GATE_B1_WB4} holds 'test: WB4'", os.path.isfile(GATE_B1_WB4)
              and 'test: WB4' in io.open(GATE_B1_WB4, encoding='utf-8').read().splitlines()))
    j5 = _wb1_jobs_for([b2], WB5_JOBS)[b2] if b2 else []
    jo = {j: (len(_wb1_jobs_for([b2], j)[b2]) if (b2 and os.path.exists(j)) else 0) for j in (WB1_JOBS,) + OLD_JOBS}
    c.append((f"V5 pull B2's job records: {len(j5)} in {WB5_JOBS}, " + ', '.join(f'{n} in {j}' for j, n in jo.items()),
              len(j5) > 0 and not any(jo.values())))
    old = sorted(x for x in os.listdir('data') if x.startswith(tuple(f'{p}_data_all' for p in OLD_PREFIXES)))
    c.append((f"V6 no data/dr4_wb1..4_data_all* exists ({len(old)})", not old))
    now_other = [m for m in ('dr4_wb2_data', 'dr4_wb3_data', 'dr4_wb4_data') if m in sys.modules]
    c.append((f'V7 calcs/dr4_wb2..4_data.py not imported in this process ({_OTHER_DATA_IMPORTED + now_other})',
              not _OTHER_DATA_IMPORTED and not now_other))
    bad = redirect_problems()
    c.append((f"V8 every redirected name is a WB5 name ({'; '.join(bad) or 'none other'})", not bad))
    ok9, t9, table = v9_check(b2, adir) if b2 else (False, 'V9 no pull B2 directory', [])
    c.append((t9 + ('\n' + '\n'.join(table) if table else ''), ok9))
    return c


class _LockReached(BaseException):
    pass


def run(adir, b1, b2, resume=False, check_only=False, rehearse=False, gates=None, prefix=None,
        letter=None, catalogue_path='default', jobs=None, standin=None):
    """unblind_wb5('unblind-B2', ...) with the WB5 names. check_only: WB1's lock is run and stopped at the step
    lock (nothing written). rehearse / gates / prefix / letter / standin: WB1's rehearsal class (gates and prefix
    must then be stand-ins; gates = dict(A, mark2, B1, wb5); standin = dict(rows, i1, i2, list_name, list_sha,
    cat) of a synthetic list and catalogue, rehearsal only)."""
    install_jobs()
    if not rehearse:                       # the mandatory WB5 checks, inside run(): an imported call cannot skip them
        cs = wb5_checks(adir, b1, b2, need_go=not check_only)
        for t, ok in cs:
            print(f'  {ok}  {t}')
        if not all(ok for _, ok in cs):
            raise SystemExit('REFUSED: ' + '; '.join(t.split('\n')[0] for t, ok in cs if not ok)
                             + ' (nothing loaded, nothing written)')
    if standin is not None:
        if not rehearse:
            raise SystemExit('dr4_wb5_data: a stand-in list and catalogue only in the rehearsal class')
        rows, i1, i2 = standin['rows'], standin['i1'], standin['i2']
        list_name, list_sha, cat = standin['list_name'], standin['list_sha'], standin['cat']
        catalogue_path = None if catalogue_path == 'default' else catalogue_path
    else:
        import dr4_wb1_model as M
        rows, i1, i2 = M.read_candidates()
        list_name, list_sha, cat = M.LIST, M.CAND_SHA, None
    real_gates = dict(A=D.GATE_A, mark2=D.GATE_MARK2, B1=D.GATE_B1, wb5=D.GATE_WB5)
    gates = real_gates if gates is None else gates
    prefix = (PREFIX5 if not rehearse else None) if prefix is None else prefix
    assert_wb5_name(prefix)
    keep = D.take_step_lock
    if check_only:
        def _stop(p):
            raise _LockReached(p)
        D.take_step_lock = _stop
    try:
        return unblind_wb5('unblind-B2', adir, b1, b2, rows, i1, i2, list_name, list_sha,
                           D.catalogue() if cat is None else cat, gates, prefix, rehearse=rehearse, resume=resume,
                           letter=letter, jobs=jobs or WB1_JOBS,
                           catalogue_path=(D.LDR.CATALOGUE if catalogue_path == 'default' else catalogue_path))
    except _LockReached:
        print(f'check: WB1\'s lock of unblind-B2 holds for {adir}, {b1}, {b2}; stopped before the '
              f'step lock of {prefix}: nothing written, no motion read')
        return None
    finally:
        D.take_step_lock = keep


def main():
    os.chdir(ROOT)
    a = sys.argv[1:]
    resume = '--resume' in a
    a = [x for x in a if x != '--resume']
    if len(a) == 4 and a[0] in ('check', 'unblind-B2'):
        mode, adir, b1, b2 = a
        if mode == 'check' and resume:
            raise SystemExit('check takes no --resume')
        print(f"dr4_wb5_data.py {mode}: redirected in the imported modules (this process only): "
              f"GATE_B1 {ORIG['GATE_B1']} -> {D.GATE_B1}; GATE_MARK3 {ORIG['GATE_MARK3']} not used, gate wb5 "
              f"{D.GATE_WB5}; GATE_A {D.GATE_A}, GATE_MARK2 {D.GATE_MARK2} kept; outputs {PREFIX5}*; job records "
              f"{WB1_JOBS} + {WB5_JOBS}; INPUT_MODULES + dr4_wb5_data.py, dr4_wb5_pull.py; unblind -> unblind_wb5 "
              f"({len(REPL)} replacements); data_side -> data_side_wb5 (at most {MAX_LOST} wide pairs lost, at "
              f"most {CELL_PERCENT} per cent in every clean stratum x wide bin, none close)")
        run(adir, b1, b2, resume=resume, check_only=(mode == 'check'))     # V1-V9 are checked inside run()
        return
    raise SystemExit('usage: py -X utf8 calcs/dr4_wb5_data.py check|unblind-B2 <dirA> <dirB1> <dirB2> '
                     '[--resume]  (env WB1_SAMPLE=cand WB1_LIST=v4; unblind-B2 also WB5_UNBLIND=1)')


if __name__ == '__main__':
    main()
