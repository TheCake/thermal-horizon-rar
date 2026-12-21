"""dr4_wb4_data.py: the data side of the wide pairs for the successor test WB4
(WB1's mode unblind-B2), run by WB1's data program calcs/dr4_wb1_data.py,
imported UNCHANGED (SHA-256 checked against WB1's registered value), with only
what must differ for WB4 redirected in the imported module objects (this
process only; no file of WB1, WB2 or WB3 is written or edited). A copy of
calcs/dr4_wb3_data.py (never run by WB3; itself a copy of calcs/dr4_wb2_data.py)
with the WB3 names replaced by WB4 names and V5, V6, V7 widened to WB3's names:

  gates     GATE_B1    -> data/dr4_wb4_gate_B1.txt
            GATE_MARK3 -> data/dr4_wb4_gate_mark3.txt
            GATE_A, GATE_MARK2 stay WB1's. unblind() builds its dict of real
            gates from these module globals at call time, checks each gate's
            kind, list q, rehearsal marker and the manifest it names
            (B1, mark3: pull B1; mark2: pull A) and writes the SHA-256 of each
            into the meta as gate_A_sha256, gate_mark2_sha256, gate_B1_sha256,
            gate_mark3_sha256: the keys the WB4 decision program's read
            (read_real: read-gate-<kind>-as-data, gate_path = WB1's mark 2,
            WB4's B1 and mark 3) and Test 4 compare with the gate files.
            The rates gate is not required by WB1's lock (as in WB1: the pull
            and the read require it); V4 below requires it.
            The lock of dr4_wb1_data.py unblind (L1008-1024: gates mark2, B1,
            mark3 of their kinds, PASS, naming the right manifests) is NOT
            replaced: it reads the redirected names with WB1's own code.
  outputs   real_prefix('unblind-B2') -> data/dr4_wb4_data_all (npz, _pairs.csv,
            _test4.csv, .attempt, _status.txt, _status_FAILED_<k>.txt,
            .lock.d); REAL_PREFIXES -> ('dr4_wb4_data_all',) (write_data's
            class-by-name assertion)
  job record  the archive jobs of pull A and B1 are in data/dr4_wb1_jobs.jsonl,
            those of pull B2 in data/dr4_wb4_jobs.jsonl (calcs/dr4_wb4_pull.py);
            WB1's jobs_for reads ONE file and its default argument jobs=JOBS
            (dr4_wb1_real.py L202) and unblind's argument jobs=JOBS are bound
            at import to WB1's: dr4_wb1_real.jobs_for is replaced (in this
            process) by a function that reads WB1's and WB4's records and
            joins them per directory; WB4's own checks below require pull
            B2's jobs to be in WB4's record only
  record    INPUT_MODULES += dr4_wb4_data.py (its SHA-256 goes into the attempt
            record; the meta's program_sha256 stays that of
            calcs/dr4_wb1_data.py, the program that computes)
  Not redirected: the meta's form (META_KEYS, no new key), the velocity
  rules, the arithmetic, the attempt / resume / status logic: WB1's.

Extra checks of WB4 before WB1's lock (nothing loaded, nothing written):
  V1 WB4_UNBLIND=1;  V2 calcs/dr4_wb1_data.py has WB1's registered SHA-256;
  V3 the directories are WB1's pull A and pull B1 and a data/dr4_wb4_pull_B2_*
     directory; V4 the three WB4-side gates (B1, mark3, rates) exist and hold
     `test: WB4`, and V4b the rates gate passes the pull program's gate_ok
     (kind rates, list, pull A manifest, PASS), as the pull's R4; V5 pull B2's jobs are in data/dr4_wb4_jobs.jsonl and none in
     WB1's, WB2's or WB3's record; V6 no data/dr4_wb1_data_all*,
     data/dr4_wb2_data_all* or data/dr4_wb3_data_all* file exists (none of
     WB1, WB2, WB3 read the wide pairs); V7 calcs/dr4_wb2_data.py and
     calcs/dr4_wb3_data.py are not imported in this process (either would
     redirect the same module objects to WB2's or WB3's names); V8 every
     redirected name is a WB4 name.

Modes (repository root; environment WB1_SAMPLE=cand WB1_LIST=v4, as WB1's
data side, because it imports calcs/dr4_wb1_real.py and calcs/dr4_wb1_model.py):
  check <dirA> <dirB1> <dirB2>
      V1 is not required; V2-V8 printed; if they hold, WB1's whole lock is
      run (catalogue, list, gates, manifests, job records, pull B2 COMPLETE)
      and stopped just before the step lock: nothing written, no motion read.
  unblind-B2 <dirA> <dirB1> <dirB2> [--resume]
      the data side (WB4_UNBLIND=1 and WB1_UNBLIND is not used). Only this
      mode: no gateA, no unblind-B1, no devplay, no devdata.
"""
import hashlib
import io
import json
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
WB2_JOBS = 'data/dr4_wb2_jobs.jsonl'      # read only: V5 requires no job of the B2 directory in it
WB3_JOBS = 'data/dr4_wb3_jobs.jsonl'      # read only: V5 requires no job of the B2 directory in it
WB4_JOBS = 'data/dr4_wb4_jobs.jsonl'
GATE_RATES4 = 'data/dr4_wb4_gate_rates.txt'
PREFIX4 = 'data/dr4_wb4_data_all'


def _sha_path(p):
    with open(p, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


_DATA_SHA_NOW = _sha_path(WB1_DATA_PATH)
_WB2_DATA_IMPORTED = 'dr4_wb2_data' in sys.modules
_WB3_DATA_IMPORTED = 'dr4_wb3_data' in sys.modules
import dr4_wb1_data as D                                        # noqa: E402

ORIG = dict(GATE_B1=D.GATE_B1, GATE_MARK3=D.GATE_MARK3, REAL_PREFIXES=D.REAL_PREFIXES,
            INPUT_MODULES=D.INPUT_MODULES)
D.GATE_B1 = 'data/dr4_wb4_gate_B1.txt'
D.GATE_MARK3 = 'data/dr4_wb4_gate_mark3.txt'
D.REAL_PREFIXES = ('dr4_wb4_data_all',)
D.INPUT_MODULES = tuple(D.INPUT_MODULES) + ('dr4_wb4_data.py',)


def _real_prefix_wb4(mode):
    if mode != 'unblind-B2':
        raise SystemExit(f'dr4_wb4_data: mode {mode!r}: only unblind-B2 exists in WB4')
    return PREFIX4


D.real_prefix = _real_prefix_wb4
_W = None
_wb1_jobs_for = None


def _jobs_for_both(dirs, jobs=None):
    """WB1's jobs_for on WB1's record and on WB4's, joined per directory (WB1's first)"""
    a = _wb1_jobs_for(dirs, WB1_JOBS)
    b = _wb1_jobs_for(dirs, WB4_JOBS)
    return {k: a[k] + b[k] for k in a}


def install_jobs():
    """import dr4_wb1_real (needs WB1_SAMPLE=cand) and replace its jobs_for in this process"""
    global _W, _wb1_jobs_for
    if _W is None:
        import dr4_wb1_real as W
        _W, _wb1_jobs_for = W, W.jobs_for
        W.jobs_for = _jobs_for_both
    return _W


def _has_test_line(g):
    return os.path.isfile(g) and 'test: WB4' in io.open(g, encoding='utf-8').read().splitlines()


def redirect_problems():
    """V8: every name this wrapper redirects is a WB4 name (asserted before anything runs)"""
    bad = [f'{k} = {v}' for k, v in (('GATE_B1', D.GATE_B1), ('GATE_MARK3', D.GATE_MARK3),
                                     ('real_prefix', D.real_prefix('unblind-B2')))
           if not v.startswith('data/dr4_wb4_')]
    if D.REAL_PREFIXES != ('dr4_wb4_data_all',):
        bad.append(f'REAL_PREFIXES = {D.REAL_PREFIXES}')
    if 'dr4_wb4_data.py' not in D.INPUT_MODULES:
        bad.append('INPUT_MODULES lacks dr4_wb4_data.py')
    if _W is not None and _W.jobs_for is not _jobs_for_both:
        bad.append('dr4_wb1_real.jobs_for is not the joined WB1 + WB4 function')
    return bad


_BAD = redirect_problems()
if _BAD:
    raise SystemExit('REFUSED: redirection of the data module incomplete: ' + '; '.join(_BAD))


def wb4_checks(adir, b1, b2, need_go=True):
    W = install_jobs()
    c = []
    if need_go:
        c.append(('V1 WB4_UNBLIND=1', os.environ.get('WB4_UNBLIND') == '1'))
    c.append((f"V2 calcs/dr4_wb1_data.py has WB1's registered SHA-256 {WB1_DATA_SHA[:16]}... "
              f"(now {_DATA_SHA_NOW[:16]}...)", _DATA_SHA_NOW == WB1_DATA_SHA))
    nb2 = os.path.normpath(b2 or '').replace(os.sep, '/')
    c.append((f"V3 directories: WB1's pull A {WB1_ADIR}, WB1's pull B1 {WB1_B1DIR}, a WB4 pull B2 "
              f"data/dr4_wb4_pull_B2_* (given {adir}, {b1}, {b2})",
              os.path.normpath(adir) == os.path.normpath(WB1_ADIR)
              and os.path.normpath(b1) == os.path.normpath(WB1_B1DIR)
              and nb2.startswith('data/dr4_wb4_pull_B2_') and os.path.isdir(b2 or '')))
    for g in (D.GATE_B1, D.GATE_MARK3, GATE_RATES4):
        c.append((f"V4 {g} exists and holds 'test: WB4'", _has_test_line(g)))
    # V4b: the rates gate by the pull program's own gate_ok, as the pull's R4 checks it (kind rates, PASS, the list's
    # SHA-256 and pull A's manifest, no rehearsal marker); WB1's lock below does not check the rates gate
    try:
        import dr4_wb1_model as M
        import dr4_wb1_pull as PULL
        manA, why = PULL.verify_manifest(adir)
        okr, whyr = PULL.gate_ok(GATE_RATES4, M.CAND_SHA, manA, kind='rates') if manA else (False, why)
    except (Exception, SystemExit) as ex:
        okr, whyr = False, f'{type(ex).__name__}: {str(ex)[:120]}'
    c.append((f"V4b {GATE_RATES4} passes the pull program's gate_ok (kind rates, list, pull A manifest, PASS)"
              + (f" ({whyr})" if whyr else ''), okr))
    j1 = _wb1_jobs_for([b2], WB1_JOBS)[b2] if b2 else []
    j2 = _wb1_jobs_for([b2], WB2_JOBS)[b2] if (b2 and os.path.exists(WB2_JOBS)) else []
    j3 = _wb1_jobs_for([b2], WB4_JOBS)[b2] if b2 else []
    j2b = _wb1_jobs_for([b2], WB3_JOBS)[b2] if (b2 and os.path.exists(WB3_JOBS)) else []
    c.append((f"V5 pull B2's job records: {len(j3)} in {WB4_JOBS}, {len(j1)} in {WB1_JOBS}, "
              f"{len(j2)} in {WB2_JOBS}, {len(j2b)} in {WB3_JOBS}",
              len(j3) > 0 and len(j1) == 0 and len(j2) == 0 and len(j2b) == 0))
    old = sorted(x for x in os.listdir('data') if x.startswith(('dr4_wb1_data_all', 'dr4_wb2_data_all',
                                                                  'dr4_wb3_data_all')))
    c.append((f"V6 no data/dr4_wb1_data_all*, data/dr4_wb2_data_all* or data/dr4_wb3_data_all* exists "
              f"({len(old)})", not old))
    c.append(('V7 calcs/dr4_wb2_data.py and calcs/dr4_wb3_data.py not imported in this process',
              not _WB2_DATA_IMPORTED and not _WB3_DATA_IMPORTED and 'dr4_wb2_data' not in sys.modules
              and 'dr4_wb3_data' not in sys.modules))
    bad = redirect_problems()
    c.append((f"V8 every redirected name is a WB4 name ({'; '.join(bad) or 'none other'})", not bad))
    return c


class _LockReached(BaseException):
    pass


def run(adir, b1, b2, resume=False, check_only=False, rehearse=False, gates=None, prefix=None,
        letter=None, catalogue_path='default', jobs=None, standin=None):
    """WB1's unblind('unblind-B2', ...) with the WB4 names. check_only: WB1's lock is run and
    stopped at the step lock (nothing written). rehearse / gates / prefix / letter / standin: WB1's
    rehearsal class, for the chain rehearsal (gates and prefix must then be stand-ins; standin =
    dict(rows, i1, i2, list_name, list_sha, cat) of a synthetic list and catalogue, rehearsal only)."""
    W = install_jobs()
    if standin is not None:
        if not rehearse:
            raise SystemExit('dr4_wb4_data: a stand-in list and catalogue only in the rehearsal class')
        rows, i1, i2 = standin['rows'], standin['i1'], standin['i2']
        list_name, list_sha, cat = standin['list_name'], standin['list_sha'], standin['cat']
        catalogue_path = None if catalogue_path == 'default' else catalogue_path
    else:
        import dr4_wb1_model as M
        rows, i1, i2 = M.read_candidates()
        list_name, list_sha, cat = M.LIST, M.CAND_SHA, None
    real_gates = dict(A=D.GATE_A, mark2=D.GATE_MARK2, B1=D.GATE_B1, mark3=D.GATE_MARK3)
    gates = real_gates if gates is None else gates
    prefix = (PREFIX4 if not rehearse else None) if prefix is None else prefix
    keep = D.take_step_lock
    if check_only:
        def _stop(p):
            raise _LockReached(p)
        D.take_step_lock = _stop
    try:
        return D.unblind('unblind-B2', adir, b1, b2, rows, i1, i2, list_name, list_sha,
                         D.catalogue() if cat is None else cat, gates, prefix, rehearse=rehearse, resume=resume,
                         letter=letter, jobs=jobs or WB1_JOBS,
                         catalogue_path=(D.LDR.CATALOGUE if catalogue_path == 'default'
                                         else catalogue_path))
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
        print(f"dr4_wb4_data.py {mode}: redirected in the imported modules (this process only): "
              f"GATE_B1 {ORIG['GATE_B1']} -> {D.GATE_B1}; GATE_MARK3 {ORIG['GATE_MARK3']} -> "
              f"{D.GATE_MARK3}; GATE_A {D.GATE_A}, GATE_MARK2 {D.GATE_MARK2} kept; outputs "
              f"{PREFIX4}*; job records {WB1_JOBS} + {WB4_JOBS}; INPUT_MODULES + dr4_wb4_data.py")
        cs = wb4_checks(adir, b1, b2, need_go=(mode != 'check'))
        for t, ok in cs:
            print(f'  {ok}  {t}')
        if not all(ok for _, ok in cs):
            raise SystemExit('REFUSED: ' + '; '.join(t for t, ok in cs if not ok)
                             + ' (nothing loaded, nothing written)')
        run(adir, b1, b2, resume=resume, check_only=(mode == 'check'))
        return
    raise SystemExit('usage: py -X utf8 calcs/dr4_wb4_data.py check|unblind-B2 <dirA> <dirB1> <dirB2> '
                     '[--resume]  (env WB1_SAMPLE=cand WB1_LIST=v4; unblind-B2 also WB4_UNBLIND=1)')


if __name__ == '__main__':
    main()
