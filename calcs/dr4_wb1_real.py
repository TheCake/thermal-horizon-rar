"""WB1, the model tables on the REAL DR4 errors (PREREG-DR4-WB1.md, Sections 2, 4
and 9).

The module that calcs/dr4_wb1_real_run.py puts into calcs/stage9i_finealpha.py
in place of calcs/dr4_wb1_model.py (one replaced import line, one added line
after the script's ruwe). It delegates every model piece to the committed
dr4_wb1_model (blind catalogue, candidate list and its checks, stand-in data
side, depth stand-in) and changes three things only, all taken from the
manifest (PREREG-DR4-WB1.md, Section 2) that pull A writes (kept_pairs.csv in the pull A
directory, written by calcs/dr4_wb1_pull.py kept_pairs()) and from nowhere
else:
  - the kept pairs (those of the manifest);
  - the strata: the manifest's stratum of each pair; as checks only, the
    edges are recomputed from the manifest's own ruwe column and compared
    with its first line, and the script's quartile rule is asserted to give
    the manifest's strata;
  - sigma_O: the loader's sig_c expression on the DR4 pmra_error and
    pmdec_error of pull A for the manifest's DR4 counterparts, with the EDR3
    pair parallax (as Test 3's build).
The separation bins the script computes are asserted equal to the
manifest's. Pull A holds errors and quality columns only; this module reads
no proper motion, parallax or radial velocity of any candidate.

Environment (read at import):
  WB1R_ADIR   the pull A directory; required unless WB1R_KEEP=all
  WB1R_ERR    real (default) | forecast (identity point)
  WB1R_QUAL   dr4 (default) | edr3 (identity point)
  WB1R_KEEP   pull (default) | all (identity point)
  WB1R_REHEARSE  1 = a rehearsal on a stand-in pull A (the checks, and the
              rehearsal set k of rulings Q): the gate is WB1R_GATE, which
              must carry the rehearsal marker and must not be
              data/dr4_wb1_gate_A.txt; tags wb1rr... (the identity point) or
              wb1k... (set k: gate data/dr4_wb1_k_gate_A.txt, line `list: k`)
  WB1R_GATE   rehearsal only; in the real mode the gate is
              data/dr4_wb1_gate_A.txt and nothing else (WB1R_GATE is
              refused)
plus the WB1_* variables of dr4_wb1_model (WB1_SAMPLE=cand, WB1_LIST, ...).

The real gate of pull A (written by the gateA mode of the data-side script) is accepted
only if: its first line is `kind: A`; calcs/dr4_wb1_pull.py gate_ok accepts
it for the list and the directory's MANIFEST.sha256; it carries no
rehearsal marker; the directory's list.txt says `match: matchlocal`; and the
job record file holds jobs of that very directory (canonical path).
"""
import hashlib
import io
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import dr4_wb1_model as M                                      # noqa: E402
import dr4_t3_loader as LDR                                    # noqa: E402

ADIR = os.environ.get('WB1R_ADIR', '')
ERR = os.environ.get('WB1R_ERR', '') or 'real'
QUAL = os.environ.get('WB1R_QUAL', '') or 'dr4'
KEEP = os.environ.get('WB1R_KEEP', '') or 'pull'
REAL_GATE = 'data/dr4_wb1_gate_A.txt'
JOBS = 'data/dr4_wb1_jobs.jsonl'
# PREREG-DR4-WB1.md, Section 4: the grids of the real tables (letter q), fixed; noise factors
# 0.9 (WB1_FPMLOW), the joint grid's 1.2 ... 3.0, and 4.2 ... 16.5 (WB1_FPMX):
# twelve nodes; the companion motion scale (KW, the fit script's KW_GRID) on
# six nodes 0.25 ... 1.4 (rulings, Q1: the two top nodes appended to the
# forecast's four). Identical to the forecast configuration h but for the
# noise factors 11.8, 16.5 and the scale nodes 1.0, 1.4. The rehearsal set k
# has the grids of q. The scale grid is no environment variable: it follows
# the class of the tag (dr4_wb1_real_queue.kw_of_tag; calcs/dr4_wb1_real_run.py
# R3), and the wrapper asserts GRID_Q['KW'] for every wb1q and wb1k tag.
import dr4_wb1_real_queue as _Q                                # noqa: E402
GRID_Q = dict(FPMX='4.2,6.0,8.4,11.8,16.5', FPMLOW='0.9', WSX='', WTS='10 15 20',
              KW=_Q.KW6)
GRID_H = dict(FPMX='4.2,6.0,8.4', FPMLOW='0.9', WSX='', WTS='10 15 20', KW=_Q.KW4)
K_GATE = 'data/dr4_wb1_k_gate_A.txt'        # the stand-in gate of set k (a rehearsal gate)
MARK = 'rehearsal: STAND-IN (checks only; no real mode accepts it)'
REHEARSE = os.environ.get('WB1R_REHEARSE', '') == '1'
if REHEARSE:
    GATE = os.environ.get('WB1R_GATE', '')
    assert GATE and os.path.normcase(os.path.abspath(GATE)) != \
        os.path.normcase(os.path.abspath(REAL_GATE)), \
        'WB1R_REHEARSE: WB1R_GATE must be a gate other than the real one'
else:
    assert not os.environ.get('WB1R_GATE'), \
        'WB1R_GATE is refused in the real mode: the gate is ' + REAL_GATE
    GATE = REAL_GATE
assert ERR in ('real', 'forecast'), f'WB1R_ERR={ERR!r}'
assert QUAL in ('dr4', 'edr3'), f'WB1R_QUAL={QUAL!r}'
assert KEEP in ('pull', 'all'), f'WB1R_KEEP={KEEP!r}'
IDENTITY = (ERR, QUAL, KEEP) == ('forecast', 'edr3', 'all')
assert IDENTITY or (ERR, QUAL, KEEP) == ('real', 'dr4', 'pull'), \
    ('WB1R: either the identity point (forecast, edr3, all) or the real '
     f'tables (real, dr4, pull); got {(ERR, QUAL, KEEP)}')

CAND = M.CAND
assert CAND, 'dr4_wb1_real needs WB1_SAMPLE=cand'
blind = M.blind
standin = M.standin
depth_setup = M.depth_setup
SBINS = LDR.SBINS
KEPT = 'kept_pairs.csv'
KEPT_HEAD = ('pair,edr3_source_id1,edr3_source_id2,source_id1,source_id2,'
             'sep_bin,ruwe_max,stratum')
STATE = {}


def sha_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def missing(a):
    """null (NaN after reading) or the 1e20 fill"""
    a = np.asarray(a, dtype=np.float64)
    return ~np.isfinite(a) | (np.abs(a) >= 1e19)


def read_vot(path):
    """calcs/dr4_t3_build.py _read_one (nulls -> NaN in float columns,
    names in lower case), then the 1e20 fill -> NaN"""
    import dr4_t3_build as B
    out = B._read_one(path)
    for k, v in list(out.items()):
        if isinstance(v, np.ndarray) and v.dtype.kind == 'f':
            bad = np.isfinite(v) & (np.abs(v) >= 1e19)
            if bad.any():
                v = v.copy()
                v[bad] = np.nan
                out[k] = v
    return out


# ------------------------------------------------- the manifest (A6)
def read_kept(adir):
    """kept_pairs.csv of a pull A directory: the edges of its first line and
    its rows as arrays (pair, edr3_source_id1/2, source_id1/2 = DR4,
    sep_bin, ruwe_max, stratum)"""
    with io.open(os.path.join(adir, KEPT), encoding='utf-8') as f:
        lines = f.read().splitlines()
    assert lines[0].startswith('#') and lines[1] == KEPT_HEAD, \
        f'{KEPT}: first line or header'
    edges = [float(x) for x in lines[0].rsplit(') ', 1)[1].split(', ')]
    assert len(edges) == 3, f'{KEPT}: edges'
    f = [s.split(',') for s in lines[2:]]
    out = {c: np.array([int(r[j]) for r in f], dtype=np.int64)
           for j, c in enumerate(KEPT_HEAD.split(','))
           if c != 'ruwe_max'}
    out['ruwe_max'] = np.array([float(r[6]) for r in f])
    out['edges'] = edges
    return out


def read_counterparts(adir):
    """counterparts.csv of a pull A directory -> star, EDR3 id, DR4 id (-1 =
    no counterpart)"""
    with io.open(os.path.join(adir, 'counterparts.csv'), encoding='utf-8') as f:
        lines = f.read().splitlines()
    assert lines[0].startswith('pair,star,edr3_source_id,source_id'), \
        'counterparts.csv: header'
    f = [s.split(',') for s in lines[1:] if s]
    return (np.array([int(r[1]) for r in f], dtype=np.int64),
            np.array([int(r[2]) for r in f], dtype=np.int64),
            np.array([int(r[3]) for r in f], dtype=np.int64))


def edges_of(q):
    """25th, 50th, 75th percentiles, linear interpolation (PREREG-DR4-WB1.md, Section 4)"""
    return np.percentile(q, [25, 50, 75])


def strata_of(q, e):
    """a value equal to an edge goes to the cleaner stratum"""
    return np.sum(np.asarray(q)[:, None] > np.asarray(e)[None, :], axis=1)


def sbin_of(s_kau):
    """[0.2, 2), [2, 6), [6, 20), [20, 50] kAU (PREREG-DR4-WB1.md, Section 2)"""
    b = np.full(len(s_kau), -1)
    for k, (lo, hi) in enumerate(SBINS):
        top = (s_kau <= hi) if k == len(SBINS) - 1 else (s_kau < hi)
        b[(s_kau >= lo) & top] = k
    return b


def check_kept(K):
    """checks only: the manifest's edges from its own ruwe column, its
    strata from those edges"""
    e = edges_of(K['ruwe_max'])
    return ([float(x) for x in e] == K['edges']
            and np.array_equal(strata_of(K['ruwe_max'], e), K['stratum']))


def canon(p):
    return os.path.normcase(os.path.abspath(str(p)))


def jobs_for(dirs, jobs=JOBS):
    """the end records of the archive jobs of each directory (canonical
    path); -> {dir: [records]}; a directory without any is in the dict with
    an empty list"""
    import json
    want = {canon(x): x for x in dirs if x}
    out = {x: [] for x in want.values()}
    if not os.path.exists(jobs):
        return out
    for ln in io.open(jobs, encoding='utf-8'):
        j = json.loads(ln)
        c = canon(j.get('dir', ''))
        if c in want and j.get('end_time'):
            out[want[c]].append({k: j.get(k) for k in (
                'name', 'job_id', 'creation_time', 'end_time', 'phase',
                'result_file_sha256')})
    return out


def match_line(adir):
    for ln in io.open(os.path.join(adir, 'list.txt'),
                      encoding='utf-8').read().splitlines():
        if ln.startswith('match: '):
            return ln[len('match: '):]
    return ''


def env_grids():
    """the grids the environment of a run asks for, in GRID_Q's form"""
    w = os.environ.get('T3_ETAWR', '')
    return dict(FPMX=os.environ.get('WB1_FPMX', ''),
                FPMLOW=os.environ.get('WB1_FPMLOW', ''),
                WSX=os.environ.get('WB1_WSX', ''),
                W=w.split(',')[1] if ',' in w else '')


def gate_kind(path):
    with io.open(path, encoding='utf-8') as f:
        first = f.readline().rstrip('\n')
    return first[len('kind: '):] if first.startswith('kind: ') else ''


def gate_status(adir, gate=None, rehearse=None, list_sha=None, jobs=JOBS):
    """(ok, why) for the gate of pull A of directory adir (see the module
    docstring); rehearsal: the marker is required instead of refused, and
    the match line and the job records are not required"""
    import dr4_wb1_pull as PULL
    gate = GATE if gate is None else gate
    rehearse = REHEARSE if rehearse is None else rehearse
    list_sha = M.CAND_SHA if list_sha is None else list_sha
    if not os.path.isfile(gate):
        return False, f'{gate}: missing'
    if gate_kind(gate) != 'A':
        return False, f'{gate}: first line is not "kind: A"'
    man, why = PULL.verify_manifest(adir)
    if man is None:
        return False, why
    # the pull script's gate_ok refuses a marked gate unless told it is a
    # rehearsal, and then requires the marker (rehearsal=True/False only)
    ok, why = PULL.gate_ok(gate, list_sha, man, kind='A', rehearsal=bool(rehearse))
    if not ok:
        return ok, why
    glines = io.open(gate, encoding='utf-8').read().splitlines()
    marked = MARK in glines
    if rehearse:
        if not marked:
            return False, 'rehearsal: the gate has no rehearsal marker'
        if not any(f'list: {x}' in glines for x in ('f', 'g', 'h', 'k')):
            return False, 'rehearsal: the gate names no stand-in table set'
        return True, ''
    if marked:
        return False, f'{gate}: a rehearsal gate; no real mode accepts it'
    if 'list: q' not in glines:
        return False, f'{gate}: no line "list: q" (the real table set)'
    if canon(gate) != canon(REAL_GATE):
        return False, f'{gate}: the real gate is {REAL_GATE}'
    if match_line(adir) != 'matchlocal':
        return False, f'{adir}: list.txt does not say "match: matchlocal"'
    if not jobs_for([adir], jobs)[adir]:
        return False, f'{adir}: no job record of this directory in {jobs}'
    return True, ''


# ------------------------------------------------ the fit script's hooks
def sample_ok(d, ok_paper1):
    ok = M.sample_ok(d, ok_paper1)        # the list, its rule, its checks
    if KEEP == 'all':
        STATE['ok'] = ok
        return ok
    g, why = gate_status(ADIR)
    assert g, f'WB1R: gate of pull A not PASS: {why}'
    K = read_kept(ADIR)
    assert check_kept(K), 'WB1R: the manifest edges or strata do not check'
    rows, i1, i2 = M.read_candidates()
    assert np.array_equal(i1[K['pair']], K['edr3_source_id1']) \
        and np.array_equal(i2[K['pair']], K['edr3_source_id2']), \
        'manifest: identifiers differ from the list'
    crow = rows[K['pair']]
    n = len(d)
    keep = np.zeros(n, dtype=bool)
    keep[crow] = True
    assert int(keep.sum()) == len(crow) and not np.any(keep & ~ok), \
        'manifest: repeated pairs or pairs outside the list'
    s_kau = np.asarray(d['sep_AU'], dtype=np.float64)[crow]/1e3
    assert np.array_equal(sbin_of(s_kau), K['sep_bin']), \
        'manifest: bins differ from the catalogue separations'
    A = read_vot(os.path.join(ADIR, 'pullA.vot'))
    key = {(int(s), int(i)): j for j, (s, i) in enumerate(zip(
        np.asarray(A['star'], dtype=np.int64),
        np.asarray(A['source_id'], dtype=np.int64)))}
    err = {}
    for c, dc in (('1', 'source_id1'), ('2', 'source_id2')):
        st = 2*K['pair'] + (0 if c == '1' else 1)
        jj = np.array([key[(int(s), int(i))] for s, i in zip(st, K[dc])],
                      dtype=np.int64)
        for nm in ('pmra_error', 'pmdec_error'):
            col = A[nm]
            a = np.full(n, np.nan, dtype=col.dtype)
            a[crow] = col[jj]
            err[nm + c] = a
    q = np.full(n, np.nan)
    q[crow] = K['ruwe_max']
    strat = np.full(n, -1)
    strat[crow] = K['stratum']
    ok = ok & keep
    STATE.update(ok=ok, err=err, qual_rows=q, strat_rows=strat,
                 edges=K['edges'], n_kept=int(ok.sum()), n_list=M.CAND_N)
    M.STATE['ok'] = ok
    return ok


def quality(ruwe_edr3):
    """the strata statistic of the kept pairs, catalogue order: in the real
    mode the manifest's ruwe_max, asserted to give the manifest's edges and
    strata under the script's quartile rule"""
    if QUAL == 'edr3':
        return ruwe_edr3
    ok = STATE['ok']
    q = STATE['qual_rows'][ok]
    e = edges_of(q)
    assert [float(x) for x in e] == STATE['edges'], \
        f'WB1R: strata edges {list(e)} differ from the manifest'
    assert np.array_equal(strata_of(q, e), STATE['strat_rows'][ok]), \
        'WB1R: the quartile rule does not give the manifest strata'
    return q


def cand_load(d, ok, s_d, Mtot_d, vt_d, gam_d, sig_ok, ruwe, data_2d,
              noise_pool):
    if ERR == 'forecast':
        return M.cand_load(d, ok, s_d, Mtot_d, vt_d, gam_d, sig_ok, ruwe,
                           data_2d, noise_pool)
    plx = 0.5*(d['parallax1'] + d['parallax2'])
    sig_O = np.asarray(LDR._sig_c(plx, STATE['err']), dtype=np.float64)[ok]
    assert np.all(np.isfinite(sig_O)), 'a kept pair without DR4 errors'
    pool_O = []
    for b in SBINS:
        m = (s_d >= b[0]) & (s_d < b[1])
        pool_O.append(sig_O[m])
    STATE['sig_O'] = sig_O
    M.STATE['sig_O'] = sig_O
    return dict(ok=ok, s_d=s_d, Mtot_d=Mtot_d, vt_d=vt_d, gam_d=gam_d,
                sig_c=None, sig_S=sig_ok, sig_O=sig_O, qual=ruwe,
                data_2d=data_2d, noise_pool=noise_pool,
                noise_pool_O=pool_O, rot=False)


def notes(nodes, ai_true, table):
    out = M.notes(nodes, ai_true, table)
    if IDENTITY:
        out.insert(0, "WB1R IDENTITY POINT: forecast errors, EDR3 ruwe strata, "
                      "every candidate (calcs/dr4_wb1_real_run.py).")
    else:
        out.insert(0, f"WB1R REAL ERRORS: sigma_O = DR4 errors of pull A; "
                      f"kept pairs, strata and bins from {KEPT} of pull A "
                      f"(SHA-256 {sha_file(os.path.join(ADIR, KEPT))}); kept "
                      f"{STATE.get('n_kept')} of {STATE.get('n_list')}. The "
                      f"'forecast DR4 errors' of the next line do not apply "
                      f"to this run.")
    return out
