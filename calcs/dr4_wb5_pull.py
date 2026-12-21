# -*- coding: utf-8 -*-
"""dr4_wb5_pull.py: pull B2 of the plain test WB5 (the motions of the 11,348
wide pairs of the kept-pair manifest of WB1's pull A), run with WB1's pull
program calcs/dr4_wb1_pull.py imported UNCHANGED (its SHA-256 is checked
against the value registered for WB1 before anything else). A copy of
calcs/dr4_wb4_pull.py (never run: WB4 stopped before its pull) with the WB4
names replaced by WB5 names and three changes of substance:

  1. gates   the power-mark-3 and error-rate gates of WB4 are replaced by ONE
             gate, data/dr4_wb5_gate.txt (kind wb5), written by
             `calcs/dr4_wb5_read.py identity` when all its checks pass; its
             form is checked by WB1's own gate_ok with kind 'wb5' (added to
             GATE_KIND in this process) plus the lines `test: WB5` and
             `mark3_pkl_sha256: <SHA-256 of data/dr4_wb4_decide_mark3.pkl>`.
             The close-pair gate is WB4's data/dr4_wb4_gate_B1.txt (read only);
             gates A and mark2 stay WB1's.
  2. tries   every part (3,000 stars) of each of the two statements is asked
             up to TRIES = 3 times for TRANSPORT failures only (an end other
             than COMPLETED, a network error while polling or downloading
             after the job id and creation time are on record, a download
             that does not parse whole); RETRY_WAIT_S between tries. A
             submission whose answer is lost or lacks the job id or the
             creation time, a disk or a hashing failure: a plain Stop, never
             a resubmission. A part counts as completed only when its bytes
             parse whole into at most one row per uploaded star, its file is
             written whole (temporary name, fsync, exclusive publish),
             re-read with the job record's result SHA-256, and a line is
             synced to journal.jsonl (file, SHA-256, rows, job id, creation
             time). A part that fails three times does not stop the pull: its
             stars are recorded as gaps. Every exit path (also an
             interruption, or every part of a statement failing) writes
             gaps.csv, reconcile.txt (last line COMPLETE, GAPS, INCOMPLETE or
             INTERRUPTED), jobs.txt (submitted jobs without an end record
             marked) and MANIFEST.sha256; an ordinary B2 is refused once a
             verified completed part is on record (then only B2again, from the
             LATEST eligible directory); a program lock
             data/dr4_wb5_pull_B2.lock.d guards the run.
  3. gaps    a wide pair is kept by the data side if both its stars return a
             complete row (a motion row with pmra and pmdec not missing, and
             their radial-velocity part completed). Every star without one is
             written to gaps.csv (pair, star, source_id, reason). reconcile.txt
             ends COMPLETE (no gap), GAPS (gaps, no structural fault) or
             INCOMPLETE (a row naming a star not uploaded, a star twice, or
             another DR4 identifier: the pull refuses as WB1's does). The
             allowance itself (at most MAX_LOST = 56 of 11,348 pairs lost) is
             applied by calcs/dr4_wb5_data.py BEFORE anything is opened; this
             program only prints whether it would hold.

  redirected in the imported module (this process only):
             JOBS -> data/dr4_wb5_jobs.jsonl (a new file); PREREG ->
             PREREG-DR4-WB5.md; HELPERS += calcs/dr4_wb5_pull.py;
             GATE_B1 -> data/dr4_wb4_gate_B1.txt; GATE_KIND gets
             data/dr4_wb5_gate.txt -> wb5; prior_attempts -> counts the pull
             directories of WB5 with a submitted job named wb5B2* in the
             CURRENT JOBS; DRY_OUT None. real() of WB1 is NOT used: the B2
             branch is in real_b2_wb5 below (job names wb5B2m_part_<i>,
             wb5B2r_part_<i>, tries _t2, _t3; directory
             data/dr4_wb5_pull_B2_<UTC>).
  Not redirected (said so): the environment variables of the pull program
  (WB1_LIST, WB1_MATCH, WB1_PULL_GO, read once when it is imported); the
  query texts ADQL_BM and ADQL_BR (WB1's, bit for bit).

Conditions of a real run (printed as `  True|False  ...`; all must hold):
  W0 every redirected name is a WB5 name; nothing written by this program can
     start with dr4_wb1 .. dr4_wb4 (asserted at import as well)
  W1 WB5_PULL_GO=1
  W2 WB1_LIST=v4 (the pull program's default is `baseline`, 27,007 pairs)
  W3 calcs/dr4_wb1_pull.py has the SHA-256 registered for WB1 (9c25bb67...)
  W4 the directories given are WB1's pull A and pull B1 directories
  W5 the wide pairs were never pulled: no data/dr4_wb1..4_pull_B2_* directory
     and no B2 job in data/dr4_wb1..4_jobs.jsonl (those that exist)
  W6 data/dr4_wb5_gate.txt: WB1's gate_ok with kind wb5 (first line
     `kind: wb5`, the list's SHA-256, pull B1's manifest SHA-256, last line
     PASS, no rehearsal marker), lines `list: q` and `test: WB5`, and
     `mark3_pkl_sha256:` equal to data/dr4_wb4_decide_mark3.pkl now
  W7 none of calcs/dr4_wb2_pull.py, dr4_wb3_pull.py, dr4_wb4_pull.py imported
  W8 the request is exactly the 11,348 wide kept pairs = 22,696 stars of list
     v4 (distinct DR4 identifiers), none of them in pull B1's upload
  R2 PREREG-DR4-WB5.md regular, in origin/main and equal to it
  R3 WB1's pull program, its helpers, this file and the list: tracked, = HEAD
  R4 gates A and mark2 (WB1's, naming pull A's manifest) and B1 (WB4's,
     naming pull B1's manifest) by WB1's gate_ok
  R5 pull A and pull B1 directories verify against their manifests
  R6 earlier WB5 B2 attempts on record in data/dr4_wb5_jobs.jsonl: fewer than
     MAX_B_ATTEMPTS (2)

Modes (repository root):
  check B2 <dir A> <dir B1>
      no network (the archive client is replaced by one that refuses), no
      archive, nothing written: the pull program's code tests (synthetic data
      in a temporary directory of the system), this program's own tests of
      the tries and the gaps (a stand-in archive), the query texts, the
      request, and every condition as the real run would print them. Exit 0:
      a real run would go to the archive; exit 1: it would refuse.
  B2 <dir A> <dir B1>
      the real pull B2 (network). Writes data/dr4_wb5_pull_B2_<UTC>/ and
      appends every archive job to data/dr4_wb5_jobs.jsonl (job id and
      creation time as soon as the archive returns them); jobs.txt in the
      directory lists them again. At most two first runs in all (R6).
  check B2again <dir A> <dir B1> <WB5 B2 dir>, B2again <dir A> <dir B1> <WB5 B2 dir>
      (coordinator's refinement of 2026-12-21: the pull may be run again later
      for the missing chunks only, without touching completed chunks.) A new
      directory data/dr4_wb5_pull_B2_<UTC>/ with from.txt naming the source:
      the parts completed in the source are copied byte for byte (same file
      names, SHA-256 in reconcile.txt), only the FAILED parts are asked (up to
      TRIES tries each); the upload must equal the source's. Conditions as B2
      except R6, replaced by R6a (at most MAX_AGAIN = 3 B2again runs) and R7
      (the source verifies against its manifest, ends GAPS, has a FAILED part).
      The data side reads the newest directory only.
"""
import hashlib
import io
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

WB1_PULL_SHA = '9c25bb67e2e2c624efb43a6087648139c45a7a4642cba660ff41f503208972bc'
WB1_PULL_PATH = os.path.join(HERE, 'dr4_wb1_pull.py')
WB1_ADIR = 'data/dr4_wb1_pull_A_20261219T112642Z'
WB1_B1DIR = 'data/dr4_wb1_pull_B1_20261220T040924Z'
OLD_JOBS = ('data/dr4_wb1_jobs.jsonl', 'data/dr4_wb2_jobs.jsonl', 'data/dr4_wb3_jobs.jsonl',
            'data/dr4_wb4_jobs.jsonl')
OLD_PREFIXES = ('dr4_wb1', 'dr4_wb2', 'dr4_wb3', 'dr4_wb4')
ME = 'calcs/dr4_wb5_pull.py'
GATE5 = 'data/dr4_wb5_gate.txt'
GATE_B1_WB4 = 'data/dr4_wb4_gate_B1.txt'
MARK3_PKL = 'data/dr4_wb4_decide_mark3.pkl'
JOBS5 = 'data/dr4_wb5_jobs.jsonl'
PREREG5 = 'PREREG-DR4-WB5.md'
TRIES = 3                  # tries per part (SPEC section 3)
RETRY_WAIT_S = 60          # seconds between tries of a part
MAX_LOST = 56              # pairs; applied by calcs/dr4_wb5_data.py (with the clean-cell rule), printed here
MAX_AGAIN = 3              # B2again runs (only the failed parts of an earlier WB5 directory)
GAPS_HEAD = 'pair,star,source_id,reason'
REASONS = ('motion_part_failed', 'no_motion_row', 'motion_missing', 'rv_part_failed')


def _sha_path(p):
    with open(p, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


def assert_wb5_name(p):
    """no file or directory this program writes may carry a WB1-WB4 name"""
    b = os.path.basename(os.path.normpath(p))
    if b.startswith(OLD_PREFIXES) or not b.startswith('dr4_wb5_'):
        raise SystemExit(f'REFUSED: not a WB5 name: {p}')
    return p


_PULL_SHA_NOW = _sha_path(WB1_PULL_PATH)        # before the import: the text that runs
_OTHER_PULL_IMPORTED = [m for m in ('dr4_wb2_pull', 'dr4_wb3_pull', 'dr4_wb4_pull') if m in sys.modules]
import dr4_wb1_pull as P                          # noqa: E402  (os.chdir(ROOT) inside)

# ---------------------------------------------------------------- redirection
ORIG = dict(GATE_B1=P.GATE_B1, JOBS=P.JOBS, PREREG=P.PREREG, HELPERS=P.HELPERS)
ORIG_GATE_KIND = dict(P.GATE_KIND)
_wb1_prior_attempts = P.prior_attempts
P.GATE_B1 = GATE_B1_WB4
P.GATE_KIND = dict(P.GATE_KIND)
P.GATE_KIND[GATE_B1_WB4] = 'B1'
P.GATE_KIND[GATE5] = 'wb5'
P.JOBS = assert_wb5_name(JOBS5)
P.PREREG = PREREG5
P.HELPERS = tuple(P.HELPERS) + (ME,)
P.DRY_OUT = None                                  # dry-all is not offered here


def from_dirs(d):
    """the directories a B2again directory took completed parts from (its from.txt, every generation); [] else"""
    p = os.path.join(d or '', 'from.txt')
    if not os.path.isfile(p):
        return []
    return [s[len('from: '):] for s in io.open(p, encoding='utf-8').read().splitlines() if s.startswith('from: ')]


def _prior_attempts_wb5(mode='B2', jobs=None, again=False):
    """the pull directories in which a WB5 B2 pull submitted a job (any part, any try): the attempt count;
    again=False counts the first runs (no from.txt), again=True the B2again runs (with from.txt)"""
    jobs = P.JOBS if jobs is None else jobs
    if not os.path.exists(jobs):
        return 0
    dirs = set()
    for s in io.open(jobs, encoding='utf-8'):
        j = json.loads(s)
        if str(j.get('name', '')).startswith(f'wb5{mode}') and j.get('stage') == 'submitted':
            dirs.add(j.get('dir'))
    return len([x for x in dirs if bool(from_dirs(x)) == again])


P.prior_attempts = _prior_attempts_wb5


def redirect_problems():
    """W0: every name this wrapper redirects is a WB5 name"""
    bad = []
    if P.JOBS != JOBS5:
        bad.append(f'JOBS = {P.JOBS}')
    if P.PREREG != PREREG5:
        bad.append(f'PREREG = {P.PREREG}')
    if ME not in P.HELPERS:
        bad.append('HELPERS lacks ' + ME)
    if P.prior_attempts is not _prior_attempts_wb5:
        bad.append('prior_attempts is not the WB5 function')
    if P.GATE_KIND.get(GATE5) != 'wb5' or P.GATE_B1 != GATE_B1_WB4:
        bad.append('GATE_KIND or GATE_B1 not redirected')
    try:
        assert_wb5_name(P.JOBS)
        assert_wb5_name('data/dr4_wb5_pull_B2_x')
    except SystemExit as ex:
        bad.append(str(ex))
    return bad


_BAD = redirect_problems()
if _BAD:
    raise SystemExit('REFUSED: redirection of the pull module incomplete: ' + '; '.join(_BAD))


def wb1_code_tests():
    """WB1's code tests run on WB1's own names: two of them compare GATE_KIND with WB1's five gate names and count
    attempts by WB1's job names (wb1B1m_part_000), which this wrapper redirects; the WB1 values are put back for the
    tests only and the WB5 values restored after them (asserted)"""
    keep = (P.GATE_B1, P.GATE_KIND, P.prior_attempts)
    P.GATE_B1, P.GATE_KIND, P.prior_attempts = ORIG['GATE_B1'], ORIG_GATE_KIND, _wb1_prior_attempts
    try:
        return P.code_tests()
    finally:
        P.GATE_B1, P.GATE_KIND, P.prior_attempts = keep
        if redirect_problems():
            raise SystemExit('REFUSED: the WB5 redirection was not restored after the WB1 code tests')


class _NoNet:
    """the archive client of the check mode: any use refuses"""

    def __init__(self, *a, **k):
        raise SystemExit('REFUSED: check mode: no archive client may be created')


# ------------------------------------------------------------ WB5 conditions
def _b2_attempts(jobs):
    if not os.path.exists(jobs):
        return 0
    n = 0
    for s in io.open(jobs, encoding='utf-8'):
        j = json.loads(s)
        if 'B2' in str(j.get('name', '')) or 'pull_B2' in str(j.get('dir', '')):
            n += 1
    return n


def gate5_ok(list_sha, man_b1):
    """(ok, why) for data/dr4_wb5_gate.txt (format: private note GATE_FORMAT, copied in the head of this file)"""
    ok, why = P.gate_ok(GATE5, list_sha, man_b1, kind='wb5')
    if not ok:
        return False, why
    lines = io.open(GATE5, encoding='utf-8').read().splitlines()
    if 'list: q' not in lines or 'test: WB5' not in lines:
        return False, f'{GATE5}: lacks the line "list: q" or "test: WB5"'
    m3 = _sha_path(MARK3_PKL) if os.path.isfile(MARK3_PKL) else None
    if m3 is None or f'mark3_pkl_sha256: {m3}' not in lines:
        return False, f'{GATE5}: does not name the SHA-256 of {MARK3_PKL} now ({m3})'
    return True, ''


B2_PAIRS, B2_STARS = 11348, 22696      # the wide kept pairs of list v4 and their stars (registration)


def b2_selection(adir, s1, s2, s_kau, list_sha):
    """the kept wide pairs and their stars, by the selection code of WB1's real() (dr4_wb1_pull.py
    L1586-1601: counterparts, b_pairs('B2'), the kept-pair identity loop). -> (cp, okp, star, bad_identity)"""
    import numpy as np
    cp = P.counterparts_of(adir, s1, s2, list_sha)
    sel, shared, _, _ = P.b_pairs('B2', s1, s2, s_kau)
    kp = {r[0]: r for r in P.read_kept(adir)}
    bad_id = sum(1 for p, r in kp.items() if not (r[1] == s1[p] and r[2] == s2[p] and cp[2*p] == r[3]
                                                    and cp[2*p + 1] == r[4]))
    okp = np.zeros(len(s1), dtype=bool)
    okp[[p for p in kp]] = True
    okp &= sel
    star = np.sort(np.concatenate([2*np.nonzero(okp)[0], 2*np.nonzero(okp)[0] + 1]))
    return cp, okp, star, bad_id, int(shared.sum())


def b2_request(adir, b1dir):
    """the pairs and stars pull B2 will request and the DR4 identifiers of pull B1's upload (its t3cp.csv).
    Reads identifiers only; no motion. -> dict"""
    name, e, path, head, s1, s2, s_kau = P.read_list()
    cp, okp, star, bad_id, _ = b2_selection(adir, s1, s2, s_kau, e['sha'])
    seq, seqw = selection_matches_manifest(adir, okp)
    sid = cp[star]
    with io.open(os.path.join(b1dir, 't3cp.csv'), encoding='utf-8') as f:
        rows = [ln.split(',') for ln in f.read().splitlines()[1:] if ln.strip()]
    b1_star = {int(a) for a, _ in rows}
    b1_sid = {int(b) for _, b in rows}
    return dict(list=name, pairs=int(okp.sum()), stars=len(star), distinct_sid=len(set(sid.tolist())),
                shared_star_b1=len(set(star.tolist()) & b1_star), shared_sid_b1=len(set(sid.tolist()) & b1_sid),
                b1_stars=len(b1_star), bad_identity=bad_id, parts=-(-len(star)//P.NROW), nrow=P.NROW,
                set_equal=seq, set_why=seqw)


def w8_condition(adir, b1dir):
    try:
        r = b2_request(adir, b1dir)
    except (Exception, SystemExit) as ex:
        return (f"W8 the request of pull B2 could not be computed ({type(ex).__name__}: {str(ex)[:120]})", False)
    ok = (r['pairs'] == B2_PAIRS and r['stars'] == B2_STARS and r['distinct_sid'] == B2_STARS
          and r['shared_star_b1'] == 0 and r['shared_sid_b1'] == 0 and r['bad_identity'] == 0 and r['set_equal'])
    return (f"W8 the request is exactly the {B2_PAIRS:,} wide kept pairs = {B2_STARS:,} stars of list v4, none in pull "
            f"B1's upload: list {r['list']}, pairs {r['pairs']:,}, stars {r['stars']:,} ({r['distinct_sid']:,} distinct "
            f"DR4 identifiers), shared with pull B1 ({r['b1_stars']:,} stars): {r['shared_star_b1']} by star, "
            f"{r['shared_sid_b1']} by identifier; kept pairs differing from list or counterparts {r['bad_identity']}; "
            f"{r['parts']} parts of at most {r['nrow']} rows per statement, two statements; the selected pair ids "
            f"equal the manifest's rows in bins 1-3 as sets: {r['set_equal']} ({r['set_why']})", ok)


def wb5_conditions(adir, b1dir, list_path, list_sha, src=None):
    c = []
    bad = redirect_problems()
    c.append((f"W0 every redirected name is a WB5 name ({'; '.join(bad) or 'none other'})", not bad))
    c.append(('W1 WB5_PULL_GO=1', os.environ.get('WB5_PULL_GO', '') == '1'))
    c.append((f"W2 WB1_LIST is v4 (read once by the pull program: {P.ENV['WB1_LIST']!r}; "
              f"its default is baseline)", P.ENV['WB1_LIST'] == 'v4'))
    c.append((f"W3 calcs/dr4_wb1_pull.py has WB1's registered SHA-256 {WB1_PULL_SHA[:16]}... "
              f"(now {_PULL_SHA_NOW[:16]}...)", _PULL_SHA_NOW == WB1_PULL_SHA))
    c.append((f"W4 the directories given are WB1's pull A {WB1_ADIR} and pull B1 {WB1_B1DIR}",
              os.path.normpath(adir or '') == os.path.normpath(WB1_ADIR)
              and os.path.normpath(b1dir or '') == os.path.normpath(WB1_B1DIR)))
    old = sorted(x for x in os.listdir('data') if x.startswith(tuple(f'{p}_pull_B2' for p in OLD_PREFIXES)))
    na = {j: _b2_attempts(j) for j in OLD_JOBS}
    c.append((f"W5 the wide pairs were never pulled: no data/dr4_wb1..4_pull_B2_* ({len(old)}), B2 jobs in "
              + ', '.join(f'{j} {n}' for j, n in na.items()), not old and not any(na.values())))
    manA, whyA = P.verify_manifest(adir) if adir else (None, 'no directory')
    man1, why1 = P.verify_manifest(b1dir) if b1dir else (None, 'no directory')
    okg, whyg = gate5_ok(list_sha, man1) if man1 else (False, 'pull B1 manifest does not verify')
    c.append((f"W6 {GATE5}: kind wb5, list, pull B1 manifest, list: q, test: WB5, mark3_pkl_sha256 now, PASS"
              + (f" ({whyg})" if whyg else ''), okg))
    now_other = [m for m in ('dr4_wb2_pull', 'dr4_wb3_pull', 'dr4_wb4_pull') if m in sys.modules]
    c.append((f"W7 calcs/dr4_wb2_pull.py, dr4_wb3_pull.py, dr4_wb4_pull.py not imported in this process "
              f"({_OTHER_PULL_IMPORTED + now_other})", not _OTHER_PULL_IMPORTED and not now_other))
    c.append(w8_condition(adir, b1dir))
    c.append((f"R2 {P.PREREG} regular, in the tree of origin/main and equal to it (local remote-tracking ref)",
              P.regular(P.PREREG)
              and P._git('rev-parse', '--verify', '--quiet', 'origin/main') == 0
              and P._git('cat-file', '-e', f'origin/main:{P.PREREG}') == 0
              and P._git('diff', '--quiet', 'origin/main', '--', P.PREREG) == 0))
    c += P.tree_ok((P.SCRIPT,) + P.HELPERS + (list_path,))
    c.append((f"R5 pull A directory verifies against its manifest" + (f" ({whyA})" if whyA else ''), manA is not None))
    ok, why = P.gate_ok(P.GATE_A, list_sha, manA)
    c.append((f"R4 {P.GATE_A}" + (f" ({why})" if why else ''), ok))
    ok, why = P.gate_ok(P.GATE_MARK2, list_sha, manA)
    c.append((f"R4 {P.GATE_MARK2} (names the list and the pull A manifest)" + (f" ({why})" if why else ''), ok))
    c.append((f"R5 pull B1 directory verifies against its manifest" + (f" ({why1})" if why1 else ''), man1 is not None))
    ok, why = P.gate_ok(P.GATE_B1, list_sha, man1, kind='B1')
    c.append((f"R4 {P.GATE_B1} (WB4's close-pair step; names the list and the pull B1 manifest)"
              + (f" ({why})" if why else ''), ok))
    if src is None:
        n = P.prior_attempts('B2')
        anyc, whyc = completed_on_record()
        c.append((f"R6 earlier first-run B2 attempts of WB5 on record in {P.JOBS}: {n}; at most "
                  f"{P.MAX_B_ATTEMPTS} in all; and no completed WB5 B2 part on record ({whyc}; once one is, only "
                  f"B2again runs)", n < P.MAX_B_ATTEMPTS and not anyc))
    else:
        n = P.prior_attempts('B2', again=True)
        try:
            okS, whyS = again_source_ok(src)
        except (Exception, SystemExit) as ex:
            okS, whyS = False, f'{type(ex).__name__}: {str(ex)[:120]}'
        c.append((f"R6a earlier B2again runs of WB5 on record in {P.JOBS}: {n}; at most {MAX_AGAIN}", n < MAX_AGAIN))
        c.append((f"R7 the source directory {src}: " + whyS, okS))
    return c


class Stop(SystemExit):
    """a plain stop of the run (no retry): an ambiguous submission, a disk or hashing failure, a refused input"""


def stop_unless(cond, msg):
    if not cond:
        raise Stop(f'STOP: {msg}')


def _transport_errors():
    import http.client
    import socket
    import urllib.error
    return (urllib.error.URLError, http.client.HTTPException, ConnectionError, TimeoutError, socket.timeout)


class _GuardNet:
    """wraps the archive client: a submission whose answer is lost (an exception from submit) or that lacks the
    job id or the creation time stops the run (no blind resubmission: the archive may hold an unidentified job);
    poll and fetch pass through (their transport failures are retried by run_parts_wb5, after the job is on record)"""

    def __init__(self, inner):
        self.inner = inner

    def submit(self, query, vb, table):
        try:
            url, info = self.inner.submit(query, vb, table)
        except Exception as ex:
            raise Stop(f'STOP: a submission got no answer ({type(ex).__name__}: {str(ex)[:200]}); the archive may '
                       f'hold a job that is not on record. Not resubmitted. Reconcile by hand with the archive '
                       f'(job list of the session) before any further run.')
        if not (info or {}).get('jobId') or not (info or {}).get('creationTime'):
            raise Stop(f'STOP: the archive answered a submission without a job id or a creation time ({info!r}); '
                       f'not resubmitted.')
        return url, info

    def poll(self, url):
        return self.inner.poll(url)

    def fetch(self, url):
        return self.inner.fetch(url)


# ------------------------------------------------------------ the record of completed parts
JOURNAL = 'journal.jsonl'


def _append_synced(path, line):
    with io.open(path, 'a', encoding='utf-8', newline='\n') as f:
        f.write(line + '\n')
        f.flush()
        os.fsync(f.fileno())


def _write_part_file(path, b):
    """write whole to a temporary name, fsync, publish under the final name exclusively (a hard link; refused if
    the name exists), remove the temporary name. Any failure is a Stop (disk), never a retry."""
    tmp = path + f'.part-{os.getpid()}-{os.urandom(4).hex()}'
    try:
        with open(tmp, 'xb') as f:
            f.write(b)
            f.flush()
            os.fsync(f.fileno())
        os.link(tmp, path)
        os.remove(tmp)
    except OSError as ex:
        raise Stop(f'STOP: writing {path} failed ({type(ex).__name__}: {ex}); a disk failure is not retried')


def _parse_part(b, up_star):
    """-> (table, rows) when the bytes are a whole VOTable whose stars are distinct and all in the part's upload;
    None otherwise. The expected number of rows: at most one per uploaded star (a star the archive does not hold
    returns no row, which is a gap, not a fault)"""
    import numpy as np
    from astropy.table import Table
    try:
        t = Table.read(io.BytesIO(b), format='votable')
    except Exception:
        return None
    cn = {c.lower(): c for c in t.colnames}
    if 'star' not in cn:
        return None
    st = np.asarray(t[cn['star']], dtype=np.int64)
    if len(st) > len(up_star) or len(np.unique(st)) != len(st) or not set(st.tolist()) <= set(up_star):
        return None
    return t, len(t)


def _job_end(jobs, job_id, sha=None):
    """the end record of the job with this id (and, if given, this result SHA-256), or None"""
    if not os.path.exists(jobs) or not job_id:
        return None
    for s in io.open(jobs, encoding='utf-8'):
        j = json.loads(s)
        if j.get('job_id') == job_id and j.get('stage') == 'end' and (sha is None or j.get('result_sha256') == sha):
            return j
    return None


def journal_parts(d, name, nparts, star, jobs):
    """the parts of `name` recorded as completed in d/journal.jsonl that still verify: the file exists, its
    SHA-256 is the recorded one and the job record's result SHA-256, it parses whole into the recorded number of
    rows of stars of the part's upload, and the job id and creation time are on record. -> ({i: (file name, bytes,
    entry)}, [lines on parts that do not verify])"""
    out, bad = {}, []
    p = os.path.join(d, JOURNAL)
    if not os.path.isfile(p):
        return out, bad
    seen = {}
    for s in io.open(p, encoding='utf-8'):
        try:
            e = json.loads(s)
        except ValueError:
            bad.append(f'{p}: a torn line (not counted)')
            continue
        if e.get('name') == name:
            seen.setdefault(int(e['part']), []).append(e)
    for i, es in sorted(seen.items()):
        if len(es) != 1 or not 0 <= i < nparts:
            bad.append(f'{name} part {i}: {len(es)} journal lines (refused as a completed part)')
            continue
        e = es[0]
        f = os.path.join(d, 'parts', e['file'])
        if not os.path.isfile(f):
            bad.append(f'{name} part {i}: file {e["file"]} missing')
            continue
        b = open(f, 'rb').read()
        sl = slice(i*P.NROW, (i + 1)*P.NROW)
        pp = _parse_part(b, set(star[sl].tolist()))
        j = _job_end(jobs, e.get('job_id'), e.get('sha256'))
        why = ('SHA-256 differs from the journal' if P.sha_bytes(b) != e.get('sha256') else
               'does not parse whole into stars of its upload' if pp is None else
               f'{pp[1]} rows, the journal says {e.get("rows")}' if pp[1] != e.get('rows') else
               'job id or creation time missing' if not (e.get('job_id') and e.get('creation_time')) else
               'no end record of its job with that result SHA-256' if (j is None or j.get('result_sha256')
                                                                           != e.get('sha256')) else '')
        if why:
            bad.append(f'{name} part {i}: {why} (asked again)')
            continue
        out[i] = (e['file'], b, e)
    return out, bad


def b2_dirs(base='data'):
    """every WB5 pull B2 directory under base, oldest first (the names carry the UTC stamp)"""
    if not os.path.isdir(base):
        return []
    return [os.path.join(base, x).replace(os.sep, '/') for x in sorted(os.listdir(base))
            if x.startswith('dr4_wb5_pull_B2_') and os.path.isdir(os.path.join(base, x))]


def completed_on_record(base='data', jobs=None):
    """(any, text): a completed WB5 B2 part on record = a journal line of a WB5 B2 directory under base that
    verifies (file, SHA-256, rows, job id and creation time, the job's end record); unverifiable journal lines are
    counted beside"""
    jobs = P.JOBS if jobs is None else jobs
    nv, nb = 0, 0
    for d in b2_dirs(base):
        if not os.path.isfile(os.path.join(d, 't3cp.csv')):
            continue
        star = _upload_star(d)
        npart = -(-len(star)//P.NROW)
        for nm in ('wb5B2m', 'wb5B2r'):
            ok_, bad_ = journal_parts(d, nm, npart, star, jobs)
            nv += len(ok_)
            nb += len(bad_)
    return nv > 0, f'{nv} verified completed parts in WB5 B2 directories under {base}, {nb} that do not verify'


def again_source_ok(src, base='data', jobs=None, star=None):
    """a B2again source: the LATEST WB5 pull B2 directory under base that holds at least one verified completed
    part, with at least one part not completed; its manifest, if written, verifies (an interrupted run may have
    none: its parts are verified one by one from the journal). -> (ok, why)"""
    jobs = P.JOBS if jobs is None else jobs
    ns = os.path.normpath(src or '').replace(os.sep, '/')
    if not os.path.isdir(src or '') or not os.path.basename(ns).startswith('dr4_wb5_pull_B2_'):
        return False, 'not a WB5 pull B2 directory'
    if star is None:
        star = _upload_star(src)
    npart = -(-len(star)//P.NROW)
    elig = []
    for d in b2_dirs(base):
        n = sum(len(journal_parts(d, nm, npart, star, jobs)[0]) for nm in ('wb5B2m', 'wb5B2r'))
        if n:
            elig.append((d, n))
    if not elig:
        return False, 'no WB5 B2 directory holds a verified completed part'
    latest = elig[-1][0]
    if os.path.normpath(latest) != os.path.normpath(src):
        return False, f'not the latest eligible directory ({latest})'
    if os.path.isfile(os.path.join(src, 'MANIFEST.sha256')):
        man, why = P.verify_manifest(src)
        if man is None:
            return False, why
    done = elig[-1][1]
    if done >= 2*npart:
        return False, f'every part of both statements is completed in {src}: nothing to ask again'
    return True, f'latest eligible directory; {done} of {2*npart} parts verified complete, {2*npart - done} to ask'


def _upload_star(d):
    import numpy as np
    with io.open(os.path.join(d, 't3cp.csv'), encoding='utf-8') as f:
        return np.array([int(ln.split(',')[0]) for ln in f.read().splitlines()[1:] if ln.strip()], dtype=np.int64)


# ------------------------------------------------------------ the parts, with tries
def run_parts_wb5(net, jobs, d, name, query, table, cols, wait_s=None, reuse=None, src=None, st=None):
    """WB1's run_parts with: up to TRIES tries per part for TRANSPORT failures only (a poll or download error, an
    end other than COMPLETED, a download that does not parse); a lost or unidentified submission, a disk or a
    hashing failure is a Stop. A part is completed only when its bytes parse whole into at most one row per
    uploaded star, its file is written whole and published under its final name, re-read with the job record's
    result SHA-256, and a journal line (file, SHA-256, rows, job id, creation time) is appended and synced.
    reuse = {i: (file name, bytes, journal entry)} from the latest eligible directory `src` (B2again): copied, not
    asked. st (dict, filled in place so that an interruption leaves the progress): got {i: table}, lines.
    -> (table of the completed parts in upload order with lower-case column names or None, failed [(i, slice)],
    lines)"""
    from astropy.table import vstack
    wait_s = RETRY_WAIT_S if wait_s is None else wait_s
    reuse = reuse or {}
    st = {} if st is None else st
    st.setdefault('got', {})
    st.setdefault('lines', [])
    nrow = P.NROW
    n = len(next(iter(cols.values())))
    nparts = -(-n//nrow)
    st['nparts'] = nparts
    pdir = os.path.join(d, 'parts')
    os.makedirs(pdir, exist_ok=True)
    jr = os.path.join(d, JOURNAL)
    TR = _transport_errors()
    gnet = net if isinstance(net, _GuardNet) else _GuardNet(net)
    for i in range(nparts):
        sl = slice(i*nrow, (i + 1)*nrow)
        up_star = set(cols['star'][sl].tolist())
        fn = f'{name}_{i:03d}.vot'
        if i in reuse:
            fn0, b, e0 = reuse[i]
            pp = _parse_part(b, up_star)
            stop_unless(pp is not None and fn0 == fn, f'{src}: part {i} of {name} does not verify')
            _write_part_file(os.path.join(pdir, fn), b)
            stop_unless(P.sha_file(os.path.join(pdir, fn)) == e0['sha256'], f'{fn}: re-read SHA-256 differs')
            _append_synced(jr, json.dumps(dict(e0, file=fn, taken_from=e0.get('taken_from') or src),
                                          sort_keys=True))
            st['lines'].append(f"{name} part {i:03d}: from {src} (SHA-256 {e0['sha256']}, job {e0['job_id']}, "
                               f"created {e0['creation_time']}): COMPLETED")
            st['got'][i] = pp[0]
            continue
        ends, done = [], False
        for k in range(1, TRIES + 1):
            sfx = '' if k == 1 else f'_t{k}'
            try:
                rec, r_ = P.run_job(gnet, jobs, f'{name}_part_{i:03d}{sfx}', query,
                                    {kk: v[sl] for kk, v in cols.items()}, table, out_path=None, d=d)
            except Stop:
                raise
            except TR as ex:
                ends.append(type(ex).__name__)
                print(f"{name}: part {i} try {k}: transport failure {type(ex).__name__}: {str(ex)[:200]}")
                rec, r_ = None, None
            except Exception as ex:
                raise Stop(f'STOP: {name} part {i} try {k}: {type(ex).__name__}: {str(ex)[:200]} (not a transport '
                           f'failure; not retried)')
            if rec is not None:
                ends.append(str(rec.get('phase')))
                if rec.get('phase') == 'COMPLETED' and r_ is not None:
                    pp = _parse_part(r_, up_star)
                    if pp is None:
                        ends[-1] = 'COMPLETED but the download does not parse whole'
                    else:
                        stop_unless(rec.get('job_id') and rec.get('creation_time'),
                                    f'{name} part {i}: job id or creation time not on record')
                        path = os.path.join(pdir, fn)
                        _write_part_file(path, r_)
                        try:
                            same = P.sha_file(path) == rec.get('result_sha256') == P.sha_bytes(r_)
                        except OSError as ex:
                            raise Stop(f'STOP: hashing {path} failed ({ex})')
                        stop_unless(same, f'{path}: SHA-256 differs from the job record')
                        _append_synced(jr, json.dumps(dict(name=name, part=i, file=fn, sha256=rec['result_sha256'],
                                                           rows=pp[1], job_name=rec.get('name'),
                                                           job_id=rec['job_id'],
                                                           creation_time=rec['creation_time']), sort_keys=True))
                        st['got'][i] = pp[0]
                        done = True
                        break
            if k < TRIES:
                print(f"{name}: part {i} try {k} ended {ends[-1]}; asked again in {wait_s} s")
                time.sleep(wait_s)
        st['lines'].append(f"{name} part {i:03d}: tries {len(ends)} ({', '.join(ends)}): "
                           + ('COMPLETED' if done else 'FAILED'))
    return _stack(st), [(i, slice(i*nrow, (i + 1)*nrow)) for i in range(nparts) if i not in st['got']], st['lines']


def _stack(st):
    from astropy.table import vstack
    got = [st['got'][i] for i in sorted(st.get('got', {}))]
    if not got:
        return None
    t = vstack(got, metadata_conflicts='silent')
    for c in t.colnames:
        if c != c.lower():
            t.rename_column(c, c.lower())
    return t


def gaps_of(tm, star, sid, failed_m, failed_r):
    """every uploaded star without a complete row: (star, source_id, reason), reasons in REASONS order of
    precedence (a part 'failed' = not completed: failed in its tries, or never reached in an interrupted run);
    tm = the motion rows returned (columns star, pmra, pmdec)"""
    import numpy as np
    star = np.asarray(star, dtype=np.int64)
    in_failed_m = set()
    for _, sl in failed_m:
        in_failed_m |= set(star[sl].tolist())
    in_failed_r = set()
    for _, sl in failed_r:
        in_failed_r |= set(star[sl].tolist())
    if tm is not None and len(tm):
        st = np.asarray(tm['star'], dtype=np.int64)
        bad = ~np.isfinite(P.null_count(np.ma.asarray(tm['pmra']))[0]) \
            | ~np.isfinite(P.null_count(np.ma.asarray(tm['pmdec']))[0])
        have, nullm = set(st.tolist()), set(st[bad].tolist())
    else:
        have, nullm = set(), set()
    out = []
    for s, i in zip(star.tolist(), np.asarray(sid, dtype=np.int64).tolist()):
        if s in in_failed_m:
            out.append((s, i, REASONS[0]))
        elif s not in have:
            out.append((s, i, REASONS[1]))
        elif s in nullm:
            out.append((s, i, REASONS[2]))
        elif s in in_failed_r:
            out.append((s, i, REASONS[3]))
    return out


def write_gaps(d, gaps):
    with io.open(os.path.join(d, 'gaps.csv'), 'x', encoding='utf-8', newline='\n') as f:
        f.write(GAPS_HEAD + '\n' + ''.join(f"{s//2},{s},{i},{r}\n" for s, i, r in gaps))
    return len({s//2 for s, _, _ in gaps})


def job_lines(d, jobs):
    """the archive job ids and creation times of a directory, from the job record (for publication): every end
    record, and every submitted record without an end record (marked)"""
    out = []
    if not os.path.exists(jobs):
        return out
    sub, end = {}, set()
    for s in io.open(jobs, encoding='utf-8'):
        j = json.loads(s)
        if os.path.normpath(str(j.get('dir', ''))) != os.path.normpath(d):
            continue
        if j.get('stage') == 'submitted':
            sub[(j.get('name'), j.get('job_id'))] = j
        elif j.get('stage') == 'end':
            end.add((j.get('name'), j.get('job_id')))
            out.append(f"job {j.get('name')}: id {j.get('job_id')}, created {j.get('creation_time')}, archive "
                       f"start {j.get('start_time')}, end {j.get('end_time')}, run time {j.get('run_s')} s, "
                       f"phase {j.get('phase')}" + (f", error {j.get('error')[:120]}" if j.get('error') else ''))
    for k, j in sub.items():
        if k not in end:
            out.append(f"job {j.get('name')}: id {j.get('job_id')}, created {j.get('creation_time')}: SUBMITTED, NO END "
                       f"RECORD (the run was interrupted)")
    return out


def selection_matches_manifest(adir, okp):
    """the pair ids selected for the wide bins EQUAL the manifest rows in separation bins 1 to 3 (as sets)"""
    import numpy as np
    sel = set(np.nonzero(okp)[0].tolist())
    man = {r[0] for r in P.read_kept(adir) if r[5] in (1, 2, 3)}
    return sel == man, f'selected {len(sel)}, manifest bins 1-3 {len(man)}, only selected {len(sel - man)}, ' \
                       f'only manifest {len(man - sel)}'


def real_b2_wb5(tests, adir, b1dir, net=None, wait_s=None, src=None, base='data'):
    """the B2 branch of WB1's real() (dr4_wb1_pull.py L1554-1648) with the WB5 changes of the head. src: a B2again
    run. net: only the synthetic client of the tests (a stand-in directory and job record), never another"""
    import numpy as np
    if net is not None and not isinstance(net, _StandInNet):
        raise Stop('STOP: a supplied archive client other than the tests\' stand-in is refused')
    name, e, path, head, s1, s2, s_kau = P.read_list()
    if net is None:
        P.refuse_unless(wb5_conditions(adir, b1dir, path, e['sha'], src=src))
    stop_unless(all(ok for _, ok in tests), "a code test fails")
    cp, okp, star, bad_id, shared = b2_selection(adir, s1, s2, s_kau, e['sha'])
    stop_unless(bad_id == 0, f"{adir}/{P.KEPT}: {bad_id} pairs differ from the list or the counterparts")
    okm, whym = selection_matches_manifest(adir, okp)
    stop_unless(okm, f"the selected wide pairs are not the manifest's rows in bins 1-3 ({whym})")
    stop_unless(len(star) > 0, "B2: no pair to pull")
    jobs = P.JOBS if net is None else net.jobs
    if src is not None:
        oks, whys = again_source_ok(src, base=base, jobs=jobs, star=star)
        stop_unless(oks, f'B2again source {src}: {whys}')
    lock = None
    if net is None:
        lock = assert_wb5_name('data/dr4_wb5_pull_B2.lock.d')
        try:
            os.mkdir(lock)
        except FileExistsError:
            raise Stop(f'STOP: {lock} exists: another WB5 pull runs (or one was killed: check, then remove it by '
                       f'hand)')
    try:
        d = assert_wb5_name(f"data/dr4_wb5_pull_B2_{time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())}") \
            if net is None else net.dir
        os.makedirs(d, exist_ok=False)
        net = P.RealNet() if net is None else net
        S = dict(m={}, r={}, last='INTERRUPTED', nlost=None, why='')
        try:
            cols = dict(star=star, source_id=cp[star])
            with io.open(os.path.join(d, 't3cp.csv'), 'x', encoding='utf-8', newline='\n') as f:
                f.write('star,source_id\n' + ''.join(f"{a},{b}\n" for a, b in zip(star, cp[star])))
            reuse = {}
            if src is not None:
                stop_unless(io.open(os.path.join(src, 't3cp.csv'), encoding='utf-8').read()
                            == io.open(os.path.join(d, 't3cp.csv'), encoding='utf-8').read(),
                            f"B2again: the upload of {src} differs from this one")
                npart = -(-len(star)//P.NROW)
                reuse, bad = {}, []
                for nm in ('wb5B2m', 'wb5B2r'):
                    reuse[nm], b_ = journal_parts(src, nm, npart, star, jobs)
                    bad += b_
                P.write_text(os.path.join(d, 'from.txt'),
                             [f"from: {x}" for x in [src] + from_dirs(src)]
                             + [f"parts taken: wb5B2m {sorted(reuse['wb5B2m'])}, wb5B2r {sorted(reuse['wb5B2r'])}"]
                             + [f"not taken: {x}" for x in bad])
            run_parts_wb5(net, jobs, d, 'wb5B2m', P.ADQL_BM, 't3cp', cols, wait_s, reuse.get('wb5B2m'), src, S['m'])
            run_parts_wb5(net, jobs, d, 'wb5B2r', P.ADQL_BR, 't3cp', cols, wait_s, reuse.get('wb5B2r'), src, S['r'])
            S['last'] = None
        except BaseException as ex:
            S['why'] = f'{type(ex).__name__}: {str(ex)[:300]}'
            raise
        finally:
            _finish(d, S, star, cp, okp, shared, jobs)
    finally:
        if lock:
            os.rmdir(lock)
    print(f"B2: {S['last']} ({S['nlost']} pairs lost) -> {d}")
    return d, S['last'], S['nlost']


def _finish(d, S, star, cp, okp, shared, jobs):
    """the records of every exit path: gaps.csv and reconcile.txt (from the parts completed so far), pullB.vot
    and nulls.txt when both statements have rows and no structural fault, jobs.txt, MANIFEST.sha256 last. An
    interrupted run ends INTERRUPTED; its journal keeps the completed parts for B2again."""
    import numpy as np
    try:
        nrow = P.NROW
        npart = -(-len(star)//nrow)
        allp = [(i, slice(i*nrow, (i + 1)*nrow)) for i in range(npart)]
        tm, tr = _stack(S['m']), _stack(S['r'])
        fm = [x for x in allp if x[0] not in S['m'].get('got', {})]
        fr = [x for x in allp if x[0] not in S['r'].get('got', {})]
        lines = [f"attempt record: first runs {P.prior_attempts('B2')}, again runs "
                 f"{P.prior_attempts('B2', again=True)} (job record {jobs})",
                 f"kept pairs of the bins of B2 (manifest {P.KEPT}): {int(okp.sum())}"]
        lines += S['m'].get('lines', []) + S['r'].get('lines', [])
        structural = False
        if tm is not None:
            tm = P.take_cols(tm, P.BM_COLS, 'pull B2 motions')
            rm = P.reconcile_B(tm, star, cp[star])
            mm = P.motions_missing(tm)
            structural |= P.bad_B(rm)
            lines += [f"motions {k}: {v}" for k, v in rm.items()]
            lines += [f"motions missing (pmra or pmdec null or 1e20): stars {mm[0]}, pairs {mm[1]}"]
        if tr is not None:
            tr = P.take_cols(tr, P.BR_COLS, 'pull B2 radial velocities')
            rr = P.reconcile_B(tr, star, cp[star])
            structural |= P.bad_B(rr)
            lines += [f"radial velocities {k}: {v}" for k, v in rr.items()]
        gaps = gaps_of(tm, star, cp[star], fm, fr)
        S['nlost'] = write_gaps(d, gaps)
        last = S['last'] or ('INCOMPLETE' if structural else ('COMPLETE' if not gaps else 'GAPS'))
        S['last'] = last
        lines += [f"close pairs set aside for B2 (shared star): {shared}",
                  f"parts not completed: motions {[i for i, _ in fm]}, radial velocities {[i for i, _ in fr]}",
                  f"stars without a complete row (gaps.csv): {len(gaps)}; by reason "
                  + ', '.join(f"{r} {sum(1 for g in gaps if g[2] == r)}" for r in REASONS),
                  f"pairs lost: {S['nlost']} of {int(okp.sum())} (the data side reads at most {MAX_LOST} in all, "
                  f"and checks the clean cells: {'within' if S['nlost'] <= MAX_LOST else 'ABOVE'})"]
        if S.get('why'):
            lines.append(f"ended by: {S['why']}")
        lines.append(last)
        P.write_text(os.path.join(d, 'reconcile.txt'), lines)
        if last in ('COMPLETE', 'GAPS') and tm is not None and tr is not None:
            t = P.merge_B(tm, tr)
            P.write_table(t, os.path.join(d, 'pullB.vot'))
            nul = []
            for c in t.colnames:
                a = np.ma.asarray(t[c])
                if a.dtype.kind in 'fiu':
                    _, nm, nf = P.null_count(a)
                    nul.append(f"{c}\tmasked {nm}\t1e20 {nf}")
            P.write_text(os.path.join(d, 'nulls.txt'), nul)
        if last == 'INCOMPLETE':
            print("B2: a returned row names a star not uploaded, a star twice or another DR4 identifier "
                  "(reconcile.txt); the attempt is not used")
    finally:
        try:
            jl = job_lines(d, jobs) or ['no job of this directory on record']
            for x in from_dirs(d):
                jl += [f'(parts taken from {x}) ' + s for s in job_lines(x, jobs)]
            P.write_text(os.path.join(d, 'jobs.txt'), jl)
        finally:
            P.write_manifest(d)


# ------------------------------------------------------------ own tests (stand-in archive)
class _StandInNet:
    """a stand-in archive for the tests: rows built from the upload; per part (key: (motion statement?, first
    star)) a list of actions consumed one per try: 'transport' (the poll raises ConnectionError after the job is
    on record), 'ERROR' (the job ends ERROR), 'truncate' (the download is cut short), 'nojobid' (the answer lacks
    the job id), 'lost' (the submission raises: answer lost), 'interrupt' (the poll raises KeyboardInterrupt);
    listed stars return no row or a null motion"""

    def __init__(self, d, jobs, fail=None, drop=(), null=()):
        self.dir, self.jobs, self.drop, self.null = d, jobs, set(drop), set(null)
        self.fail = {k: list(v) for k, v in (fail or {}).items()}
        self.n, self.q, self.act = 0, {}, {}
        self.tag = os.urandom(3).hex()          # job ids unique across stand-in runs, as the archive's are

    def submit(self, query, vb, table):
        from astropy.table import Table
        self.n += 1
        url = f'standin://job/{self.n}'
        self.q[url] = (query, Table.read(io.BytesIO(vb), format='votable'))
        key = (query == P.ADQL_BM, int(self.q[url][1]['star'][0]))
        a = self.fail[key].pop(0) if self.fail.get(key) else None
        self.act[url] = a
        if a == 'lost':
            raise ConnectionError('stand-in: the answer to a submission was lost')
        if a == 'nojobid':
            return url, dict(creationTime='T', phase='COMPLETED')
        if a == 'ERROR':
            return url, dict(jobId=f'S{self.tag}-{self.n}', creationTime=f'T{self.n}', phase='ERROR')
        if a in ('transport', 'interrupt'):
            return url, dict(jobId=f'S{self.tag}-{self.n}', creationTime=f'T{self.n}', phase='EXECUTING')
        return url, dict(jobId=f'S{self.tag}-{self.n}', creationTime=f'T{self.n}', phase='COMPLETED')

    def poll(self, url):
        a = self.act.get(url)
        if a == 'transport':
            raise ConnectionError('stand-in transport failure while polling')
        if a == 'interrupt':
            raise KeyboardInterrupt('stand-in interruption')
        return dict(jobId='S', creationTime='T', phase='COMPLETED')

    def fetch(self, url):
        import numpy as np
        from astropy.table import Table
        q, up = self.q[url]
        st = np.asarray(up['star'], dtype=np.int64)
        sid = np.asarray(up['source_id'], dtype=np.int64)
        keep = np.array([s not in self.drop for s in st.tolist()], dtype=bool)
        if q == P.ADQL_BM:
            pm = np.where(np.isin(st, list(self.null) or [-1]), np.nan, 1.0)
            t = Table(dict(star=st[keep], source_id=sid[keep], pmra=pm[keep], pmdec=pm[keep],
                           parallax=np.ones(int(keep.sum()))))
        else:
            t = Table(dict(star=st, source_id=sid, radial_velocity=np.full(len(st), np.nan),
                           radial_velocity_error=np.full(len(st), np.nan)))
        b = io.BytesIO()
        t.write(b, format='votable')
        v = b.getvalue()
        return v[:len(v)//2] if self.act.get(url) == 'truncate' else v


def own_tests():
    """the tries, the stops and the gaps on a stand-in archive, in a temporary directory of the system (removed)"""
    import tempfile
    import numpy as np
    global _write_part_file
    out = []
    keep_nrow = P.NROW
    with tempfile.TemporaryDirectory() as td:
        try:
            P.NROW = 10
            star = np.arange(40, dtype=np.int64)
            cols = dict(star=star, source_id=star + 1000)

            def go(tag, **kw):
                d = os.path.join(td, tag)
                os.makedirs(d)
                net = _StandInNet(d, os.path.join(td, f'{tag}.jsonl'), **kw)
                tm, fm, lm = run_parts_wb5(net, net.jobs, d, 'wb5B2m', P.ADQL_BM, 't3cp', cols, wait_s=0)
                tr, fr, lr = run_parts_wb5(net, net.jobs, d, 'wb5B2r', P.ADQL_BR, 't3cp', cols, wait_s=0)
                return gaps_of(tm, star, star + 1000, fm, fr), fm, fr, lm, d, net.jobs

            def stops(tag, **kw):
                try:
                    go(tag, **kw)
                except Stop as ex:
                    return str(ex)
                return ''

            g, fm, fr, lm, d, jb = go('clean')
            jp = journal_parts(d, 'wb5B2m', 4, star, jb)[0]
            out.append(('tries: a clean stand-in pull gives no gap and no failed part; the journal verifies all '
                        '4 motion parts', not g and not fm and not fr and sorted(jp) == [0, 1, 2, 3]))
            g, fm, fr, lm, d, jb = go('two', fail={(True, 10): ['transport', 'truncate']})
            out.append(('tries: a transport failure, then a truncated download: retried, completes at the third '
                        'try, no gap', not g and not fm and 'tries 3' in lm[1]))
            g, fm, fr, lm, d, jb = go('three', fail={(True, 10): ['transport', 'ERROR', 'transport']})
            out.append(('tries: a motion part failing three times is FAILED; its 10 stars are gaps '
                        'motion_part_failed (5 pairs), no file and no journal line for it',
                        len(fm) == 1 and len(g) == 10 and {x[2] for x in g} == {REASONS[0]}
                        and not os.path.exists(os.path.join(d, 'parts', 'wb5B2m_001.vot'))
                        and 1 not in journal_parts(d, 'wb5B2m', 4, star, jb)[0]))
            g, fm, fr, lm, d, jb = go('rv', fail={(False, 20): ['ERROR'] * 3})
            out.append(('tries: a radial-velocity part failing three times: its stars are gaps rv_part_failed',
                        len(fr) == 1 and len(g) == 10 and {x[2] for x in g} == {REASONS[3]}))
            g, fm, fr, lm, d, jb = go('rows', drop={3}, null={6, 7})
            out.append(('gaps: a star without a row (no_motion_row) and two null motions (motion_missing): '
                        '3 stars, 2 pairs (6 and 7 are pair 3)',
                        sorted((x[0], x[2]) for x in g) == [(3, REASONS[1]), (6, REASONS[2]), (7, REASONS[2])]
                        and len({x[0]//2 for x in g}) == 2))
            m = stops('nojob', fail={(True, 0): ['nojobid']})
            out.append((f'stops: an answer without a job id stops the run, no resubmission ({m[:60]})',
                        'without a job id' in m))
            m = stops('lost', fail={(True, 20): ['lost']})
            out.append((f'stops: a submission whose answer is lost stops the run, no resubmission ({m[:60]})',
                        'got no answer' in m))
            keep_w = _write_part_file

            def _diskfull(path, b):
                raise Stop(f'STOP: writing {path} failed (OSError: [Errno 28] No space left on device); '
                           f'a disk failure is not retried')
            _write_part_file = _diskfull
            try:
                m = stops('disk')
            finally:
                _write_part_file = keep_w
            out.append((f'stops: a disk failure while writing a part stops the run ({m[:60]})', 'disk failure' in m))
            g, fm, fr, lm, d, jb = go('trunc')
            f1 = os.path.join(d, 'parts', 'wb5B2m_002.vot')
            b = open(f1, 'rb').read()
            os.chmod(f1, 0o666)
            open(f1, 'wb').write(b[:len(b)//2])
            jp, bad = journal_parts(d, 'wb5B2m', 4, star, jb)
            out.append(('journal: a part file truncated after the run is not taken as completed',
                        sorted(jp) == [0, 1, 3] and any('part 2' in x for x in bad)))
        finally:
            P.NROW = keep_nrow
    bad = []
    for p in ('data/dr4_wb4_x', 'data/dr4_wb1_pull_B2_x', 'data/dr4_wb3_jobs.jsonl'):
        try:
            assert_wb5_name(p)
            bad.append(p)
        except SystemExit:
            pass
    out.append(('names: assert_wb5_name refuses WB1-WB4 names', not bad))
    return out


def redirection_lines():
    return [f"redirected in the imported module (this process only): GATE_B1 {ORIG['GATE_B1']} -> {P.GATE_B1}; "
            f"GATE_KIND + {GATE5} -> wb5; GATE_A {P.GATE_A} and GATE_MARK2 {P.GATE_MARK2} kept; GATE_MARK3 and "
            f"GATE_RATES not used; JOBS {ORIG['JOBS']} -> {P.JOBS} (prior_attempts reads it); PREREG "
            f"{ORIG['PREREG']} -> {P.PREREG}; HELPERS + {ME}; WB1's real() not used: real_b2_wb5 (directory "
            f"data/dr4_wb5_pull_B2_<UTC>, job names wb5B2m_part_<i>[_t2|_t3], wb5B2r_part_<i>[_t2|_t3])"]


def main():
    a = sys.argv[1:]
    if len(a) == 4 and a[:2] == ['check', 'B2']:
        P.RealNet = _NoNet                        # no archive client in this mode
        adir, b1dir = a[2], a[3]
        print('dr4_wb5_pull.py check B2: no network, no archive, nothing written')
        for s in redirection_lines():
            print(s)
        tests = wb1_code_tests()
        print("the pull program's code tests:")
        for t, ok in tests:
            print(f"  {'HOLDS' if ok else 'FAILS'}  {t}")
        own = own_tests()
        print("this program's tests (tries, gaps, names; stand-in archive):")
        for t, ok in own:
            print(f"  {'HOLDS' if ok else 'FAILS'}  {t}")
        name, e, path, head, s1, s2, s_kau = P.read_list()
        print(f"list {name}: {path}, identifier SHA-256 {e['sha']}")
        print(f"the query texts (WB1's ADQL_BM, SHA-256 {P.sha_text(P.ADQL_BM)}; ADQL_BR, SHA-256 "
              f"{P.sha_text(P.ADQL_BR)}), each run on the upload t3cp (star, DR4 source_id) in parts of {P.NROW} "
              f"rows, up to {TRIES} tries per part, {RETRY_WAIT_S} s between tries:")
        print(P.ADQL_BM)
        print()
        print(P.ADQL_BR)
        cw = wb5_conditions(adir, b1dir, path, e['sha'])
        print('conditions of a real run:')
        for t, ok in cw:
            print(f"  {ok}  {t}")
        ok = all(o for _, o in cw) and all(o for _, o in tests) and all(o for _, o in own)
        print('A REAL RUN WOULD GO TO THE ARCHIVE' if ok else
              'A REAL RUN WOULD REFUSE: ' + '; '.join(t for t, o in cw if not o)
              + ('; a test fails' if not (all(o for _, o in tests) and all(o for _, o in own)) else ''))
        sys.exit(0 if ok else 1)
    if len(a) == 5 and a[:2] == ['check', 'B2again']:
        P.RealNet = _NoNet
        adir, b1dir, src = a[2], a[3], a[4]
        print('dr4_wb5_pull.py check B2again: no network, no archive, nothing written')
        name, e, path, head, s1, s2, s_kau = P.read_list()
        cw = wb5_conditions(adir, b1dir, path, e['sha'], src=src)
        for t, ok in cw:
            print(f"  {ok}  {t}")
        ok = all(o for _, o in cw)
        print('A REAL RUN WOULD GO TO THE ARCHIVE' if ok else
              'A REAL RUN WOULD REFUSE: ' + '; '.join(t for t, o in cw if not o))
        sys.exit(0 if ok else 1)
    if (len(a) == 3 and a[0] == 'B2') or (len(a) == 4 and a[0] == 'B2again'):
        adir, b1dir = a[1], a[2]
        src = a[3] if a[0] == 'B2again' else None
        for s in redirection_lines():
            print(s)
        own = own_tests()
        P.need(all(o for _, o in own), 'a test of this program fails: ' + '; '.join(t for t, o in own if not o))
        real_b2_wb5(wb1_code_tests(), adir, b1dir, src=src)
        return
    raise SystemExit('usage: py -X utf8 calcs/dr4_wb5_pull.py check B2 <dir A> <dir B1> | B2 <dir A> <dir B1> | '
                     'check B2again <dir A> <dir B1> <WB5 B2 dir> | B2again <dir A> <dir B1> <WB5 B2 dir>')


if __name__ == '__main__':
    main()
