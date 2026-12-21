# -*- coding: utf-8 -*-
"""dr4_wb4_pull.py: pull B2 of the successor test WB4 (the motions of the wide
pairs of the kept-pair manifest of WB1's pull A), run by WB1's pull program
calcs/dr4_wb1_pull.py, imported UNCHANGED (its SHA-256 is checked against the
value registered for WB1 before anything else), with only what must differ
for WB4 redirected in the imported module object (this process only; no file
of WB1, WB2 or WB3 is written or edited). A copy of calcs/dr4_wb3_pull.py
(never run by WB3; itself a copy of calcs/dr4_wb2_pull.py) with the WB3 names
replaced by WB4 names and the conditions W0, W5 and W7 widened to WB3's names:

  gates      GATE_B1    -> data/dr4_wb4_gate_B1.txt     (WB4's close-pair step)
             GATE_MARK3 -> data/dr4_wb4_gate_mark3.txt  (WB4's power mark 3)
             GATE_RATES -> data/dr4_wb4_gate_rates.txt  (WB4's error rates)
             GATE_A, GATE_MARK2 stay WB1's (data/dr4_wb1_gate_A.txt,
             data/dr4_wb1_gate_mark2.txt): pull A and the close pairs are WB1's
             GATE_KIND is rebuilt from the five names (gate_ok looks the kind
             up BY PATH: without the rebuild every WB4 gate would be refused
             as "no gate kind belongs to this name")
  job record JOBS -> data/dr4_wb4_jobs.jsonl (a new file)
             prior_attempts is replaced by a function that reads the CURRENT
             JOBS (WB1's has the default argument jobs=JOBS, bound at import
             to data/dr4_wb1_jobs.jsonl: by assignment alone the attempts of
             WB4 would never be counted and the limit of two would not hold)
  registration PREREG -> PREREG-DR4-WB4.md (condition R2 of the pull program)
  tree check HELPERS += calcs/dr4_wb4_pull.py (condition R3: this file too
             must be tracked and equal to HEAD)
  directory  real() names its directory with a LITERAL
             (f"data/dr4_wb1_pull_{mode}_<UTC>"), which no assignment can
             redirect: the function real_wb4 is WB1's real() compiled from
             WB1's own source text with exactly two replacements, each
             asserted to occur once: the name of the function and
             "data/dr4_wb1_pull_" -> "data/dr4_wb4_pull_". Everything else in
             it is WB1's text, bit for bit (the source is taken from the file
             whose SHA-256 is checked), and it runs in WB1's module namespace,
             so every name it uses (JOBS, GATE_*, prior_attempts, conditions)
             is the redirected one.
  Not redirected (said so): the environment variables of the pull program
  (WB1_LIST, WB1_MATCH, WB1_PULL_GO, read once when it is imported); the
  archive job names (wb1B2m_part_*, wb1B2r_part_*), which are WB1's text and
  are counted by prior_attempts under that name in data/dr4_wb4_jobs.jsonl.
  The locks R4 of the pull program (dr4_wb1_pull.py conditions, the B2 branch:
  gates A, mark2, B1, mark3, rates by gate_ok) are NOT replaced: they read the
  redirected names above, with WB1's own gate_ok.

Extra conditions of WB4 (printed as `  True|False  W..`, checked BEFORE the
pull program's own R1-R6):
  W0 every redirected name is a WB4 name and the compiled real_wb4 names no
     WB1, WB2 or WB3 pull directory (also asserted at import: a failure refuses)
  W1 WB4_PULL_GO=1 (in addition to WB1_PULL_GO=1)
  W2 WB1_LIST=v4 (the pull program's default is `baseline`, 27,007 pairs, and
     none of its conditions stops a pull of the wrong list)
  W3 calcs/dr4_wb1_pull.py has the SHA-256 registered for WB1 (9c25bb67...)
  W4 the directories given are WB1's pull A and pull B1 directories
  W5 the wide pairs were never pulled: no data/dr4_wb1_pull_B2_*,
     data/dr4_wb2_pull_B2_*, data/dr4_wb3_pull_B2_* directory and no B2
     attempt in data/dr4_wb1_jobs.jsonl, data/dr4_wb2_jobs.jsonl or
     data/dr4_wb3_jobs.jsonl (WB3 never started a pull: the count of
     attempts of WB4 is its own, from data/dr4_wb4_jobs.jsonl)
  W6 each of the three WB4 gates holds the line `test: WB4` (written by
     calcs/dr4_wb4_decide.py in WB4 mode)
  W7 calcs/dr4_wb2_pull.py and calcs/dr4_wb3_pull.py are not imported in
     this process (either would redirect the same module object to WB2's
     or WB3's names)
  W8 the request is exactly the 11,348 wide kept pairs = 22,696 stars of
     list v4 (distinct DR4 identifiers), none of them in pull B1's upload
     (t3cp.csv), computed by real()'s own selection code (WB1's real()
     requires only more than zero pairs, L1600)

Modes (repository root; ONLY B2 exists here: no A, no B1, no dry-all, no
devtest):
  check B2 <dir A> <dir B1>
      no network, no archive client created, nothing written: the pull
      program's own code tests (synthetic data in a temporary directory of
      the system, removed), then every condition W0-W7 and R1-R6 as the real
      run would print them. Exit 0: a real run would go to the archive;
      exit 1: it would refuse.
  B2 <dir A> <dir B1>
      the real pull B2 (network). Writes data/dr4_wb4_pull_B2_<UTC>/ and
      appends every archive job to data/dr4_wb4_jobs.jsonl. At most two
      attempts in all (R6, counted from data/dr4_wb4_jobs.jsonl).
"""
import hashlib
import inspect
import io
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

WB1_PULL_SHA = '9c25bb67e2e2c624efb43a6087648139c45a7a4642cba660ff41f503208972bc'
WB1_PULL_PATH = os.path.join(HERE, 'dr4_wb1_pull.py')
WB1_ADIR = 'data/dr4_wb1_pull_A_20261219T112642Z'
WB1_B1DIR = 'data/dr4_wb1_pull_B1_20261220T040924Z'
WB1_JOBS = 'data/dr4_wb1_jobs.jsonl'
WB2_JOBS = 'data/dr4_wb2_jobs.jsonl'
WB3_JOBS = 'data/dr4_wb3_jobs.jsonl'
ME = 'calcs/dr4_wb4_pull.py'


def _sha_path(p):
    with open(p, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


_PULL_SHA_NOW = _sha_path(WB1_PULL_PATH)        # before the import: the text that runs
_WB2_PULL_IMPORTED = 'dr4_wb2_pull' in sys.modules
_WB3_PULL_IMPORTED = 'dr4_wb3_pull' in sys.modules
import dr4_wb1_pull as P                          # noqa: E402  (os.chdir(ROOT) inside)

# ---------------------------------------------------------------- redirection
ORIG = dict(GATE_B1=P.GATE_B1, GATE_MARK3=P.GATE_MARK3, GATE_RATES=P.GATE_RATES,
            JOBS=P.JOBS, PREREG=P.PREREG, HELPERS=P.HELPERS)
P.GATE_B1 = 'data/dr4_wb4_gate_B1.txt'
P.GATE_MARK3 = 'data/dr4_wb4_gate_mark3.txt'
P.GATE_RATES = 'data/dr4_wb4_gate_rates.txt'
P.GATE_KIND = {P.GATE_A: 'A', P.GATE_MARK2: 'mark2', P.GATE_B1: 'B1',
               P.GATE_MARK3: 'mark3', P.GATE_RATES: 'rates'}
P.JOBS = 'data/dr4_wb4_jobs.jsonl'
P.PREREG = 'PREREG-DR4-WB4.md'
P.HELPERS = tuple(P.HELPERS) + (ME,)
P.DRY_OUT = None                                  # dry-all is not offered here
_wb1_prior_attempts = P.prior_attempts


def _prior_attempts_wb4(mode, jobs=None):
    """WB1's prior_attempts on the job record named by P.JOBS at call time
    (WB1's default argument is bound to data/dr4_wb1_jobs.jsonl)"""
    return _wb1_prior_attempts(mode, P.JOBS if jobs is None else jobs)


P.prior_attempts = _prior_attempts_wb4

REPL = (('def real(mode, tests, adir=None, b1dir=None):',
         'def real_wb4(mode, tests, adir=None, b1dir=None):'),
        ('d = f"data/dr4_wb1_pull_{mode}_', 'd = f"data/dr4_wb4_pull_{mode}_'))


def _build_real_wb4():
    src = inspect.getsource(P.real)
    for a, b in REPL:
        n = src.count(a)
        if n != 1:
            raise SystemExit(f'REFUSED: the source of dr4_wb1_pull.real holds {a!r} {n} times, '
                             f'not once; nothing run')
        src = src.replace(a, b)
    exec(compile(src, f'{WB1_PULL_PATH} (real -> real_wb4, {len(REPL)} replacements)', 'exec'),
         P.__dict__)
    return P.__dict__['real_wb4'], src


real_wb4, REAL_WB4_SRC = _build_real_wb4()


def redirect_problems():
    """W0: every name this wrapper redirects is a WB4 name; nothing points at WB1's, WB2's or WB3's
    gates B1 / mark3 / rates, job record or pull directories"""
    bad = []
    for k in ('GATE_B1', 'GATE_MARK3', 'GATE_RATES', 'JOBS'):
        v = getattr(P, k)
        if not v.startswith('data/dr4_wb4_'):
            bad.append(f'{k} = {v}')
    if P.PREREG != 'PREREG-DR4-WB4.md':
        bad.append(f'PREREG = {P.PREREG}')
    if ME not in P.HELPERS:
        bad.append('HELPERS lacks ' + ME)
    if P.prior_attempts is not _prior_attempts_wb4:
        bad.append('prior_attempts is not the WB4 function')
    if set(P.GATE_KIND) != {P.GATE_A, P.GATE_MARK2, P.GATE_B1, P.GATE_MARK3, P.GATE_RATES}:
        bad.append('GATE_KIND not rebuilt from the five names')
    if 'data/dr4_wb4_pull_' not in REAL_WB4_SRC or 'dr4_wb1_pull_' in REAL_WB4_SRC \
            or 'dr4_wb2_' in REAL_WB4_SRC or 'dr4_wb3_' in REAL_WB4_SRC:
        bad.append('real_wb4 names a pull directory other than data/dr4_wb4_pull_')
    return bad


_BAD = redirect_problems()
if _BAD:
    raise SystemExit('REFUSED: redirection of the pull module incomplete: ' + '; '.join(_BAD))


# ------------------------------------------------------------ WB4 conditions
def _b2_attempts(jobs):
    if not os.path.exists(jobs):
        return 0
    n = 0
    for s in io.open(jobs, encoding='utf-8'):
        j = json.loads(s)
        if str(j.get('name', '')).startswith('wb1B2') or 'pull_B2' in str(j.get('dir', '')):
            n += 1
    return n


def _test_line(g):
    if not P.regular(g):
        return False
    return 'test: WB4' in io.open(g, encoding='utf-8').read().splitlines()


B2_PAIRS, B2_STARS = 11348, 22696      # the wide kept pairs of list v4 and their stars (registration)


def b2_request(adir, b1dir):
    """the pairs and stars pull B2 will request, by the selection code of WB1's real() (dr4_wb1_pull.py
    L1586-1601: counterparts, b_pairs('B2'), the kept-pair identity loop), and the DR4 identifiers of pull B1's
    upload (its t3cp.csv). Reads identifiers only; no motion. -> dict"""
    import numpy as np
    name, e, path, head, s1, s2, s_kau = P.read_list()
    cp = P.counterparts_of(adir, s1, s2, e['sha'])
    sel, shared, _, _ = P.b_pairs('B2', s1, s2, s_kau)
    kp = {r[0]: r for r in P.read_kept(adir)}
    bad_id = sum(1 for p, r in kp.items() if not (r[1] == s1[p] and r[2] == s2[p] and cp[2*p] == r[3]
                                                    and cp[2*p + 1] == r[4]))
    okp = np.zeros(len(s1), dtype=bool)
    okp[[p for p in kp]] = True
    okp &= sel
    star = np.sort(np.concatenate([2*np.nonzero(okp)[0], 2*np.nonzero(okp)[0] + 1]))
    sid = cp[star]
    with io.open(os.path.join(b1dir, 't3cp.csv'), encoding='utf-8') as f:
        rows = [ln.split(',') for ln in f.read().splitlines()[1:] if ln.strip()]
    b1_star = {int(a) for a, _ in rows}
    b1_sid = {int(b) for _, b in rows}
    return dict(list=name, pairs=int(okp.sum()), stars=len(star), distinct_sid=len(set(sid.tolist())),
                shared_star_b1=len(set(star.tolist()) & b1_star), shared_sid_b1=len(set(sid.tolist()) & b1_sid),
                b1_stars=len(b1_star), bad_identity=bad_id, parts=-(-len(star)//P.NROW), nrow=P.NROW)


def w8_condition(adir, b1dir):
    try:
        r = b2_request(adir, b1dir)
    except (Exception, SystemExit) as ex:
        return (f"W8 the request of pull B2 could not be computed ({type(ex).__name__}: {str(ex)[:120]})", False)
    ok = (r['pairs'] == B2_PAIRS and r['stars'] == B2_STARS and r['distinct_sid'] == B2_STARS
          and r['shared_star_b1'] == 0 and r['shared_sid_b1'] == 0 and r['bad_identity'] == 0)
    return (f"W8 the request is exactly the {B2_PAIRS:,} wide kept pairs = {B2_STARS:,} stars of list v4, none in pull "
            f"B1's upload: list {r['list']}, pairs {r['pairs']:,}, stars {r['stars']:,} ({r['distinct_sid']:,} distinct "
            f"DR4 identifiers), shared with pull B1 ({r['b1_stars']:,} stars): {r['shared_star_b1']} by star, "
            f"{r['shared_sid_b1']} by identifier; kept pairs differing from list or counterparts {r['bad_identity']}; "
            f"{r['parts']} parts of at most {r['nrow']} rows per statement", ok)


def wb4_conditions(adir, b1dir):
    c = []
    bad = redirect_problems()
    c.append((f"W0 every redirected name is a WB4 name ({'; '.join(bad) or 'none other'})", not bad))
    c.append(('W1 WB4_PULL_GO=1', os.environ.get('WB4_PULL_GO', '') == '1'))
    c.append((f"W2 WB1_LIST is v4 (read once by the pull program: {P.ENV['WB1_LIST']!r}; "
              f"its default is baseline)", P.ENV['WB1_LIST'] == 'v4'))
    c.append((f"W3 calcs/dr4_wb1_pull.py has WB1's registered SHA-256 {WB1_PULL_SHA[:16]}... "
              f"(now {_PULL_SHA_NOW[:16]}...)", _PULL_SHA_NOW == WB1_PULL_SHA))
    c.append((f"W4 the directories given are WB1's pull A {WB1_ADIR} and pull B1 {WB1_B1DIR}",
              os.path.normpath(adir or '') == os.path.normpath(WB1_ADIR)
              and os.path.normpath(b1dir or '') == os.path.normpath(WB1_B1DIR)))
    old = sorted(x for x in os.listdir('data')
                 if x.startswith(('dr4_wb1_pull_B2', 'dr4_wb2_pull_B2', 'dr4_wb3_pull_B2')))
    n1, n2, n3 = _b2_attempts(WB1_JOBS), _b2_attempts(WB2_JOBS), _b2_attempts(WB3_JOBS)
    c.append((f"W5 the wide pairs were never pulled: no data/dr4_wb1_pull_B2_*, data/dr4_wb2_pull_B2_* or "
              f"data/dr4_wb3_pull_B2_* ({len(old)}), no B2 job in {WB1_JOBS} ({n1}), {WB2_JOBS} ({n2}) or "
              f"{WB3_JOBS} ({n3})",
              not old and n1 == 0 and n2 == 0 and n3 == 0))
    for g in (P.GATE_B1, P.GATE_MARK3, P.GATE_RATES):
        c.append((f"W6 {g} holds the line 'test: WB4'", _test_line(g)))
    c.append(("W7 calcs/dr4_wb2_pull.py and calcs/dr4_wb3_pull.py not imported in this process",
              not _WB2_PULL_IMPORTED and not _WB3_PULL_IMPORTED and 'dr4_wb2_pull' not in sys.modules
              and 'dr4_wb3_pull' not in sys.modules))
    c.append(w8_condition(adir, b1dir))
    return c


def redirection_lines():
    return [f"redirected in the imported module (this process only): "
            f"GATE_B1 {ORIG['GATE_B1']} -> {P.GATE_B1}; GATE_MARK3 {ORIG['GATE_MARK3']} -> "
            f"{P.GATE_MARK3}; GATE_RATES {ORIG['GATE_RATES']} -> {P.GATE_RATES}; GATE_A "
            f"{P.GATE_A} and GATE_MARK2 {P.GATE_MARK2} kept; GATE_KIND rebuilt; JOBS "
            f"{ORIG['JOBS']} -> {P.JOBS} (prior_attempts reads it); PREREG {ORIG['PREREG']} -> "
            f"{P.PREREG}; HELPERS + {ME}; real -> real_wb4 (directory data/dr4_wb4_pull_B2_<UTC>)"]


def main():
    a = sys.argv[1:]
    if len(a) == 4 and a[:2] == ['check', 'B2']:
        adir, b1dir = a[2], a[3]
        print('dr4_wb4_pull.py check B2: no network, no archive, nothing written')
        for s in redirection_lines():
            print(s)
        tests = P.code_tests()
        print("the pull program's code tests:")
        for t, ok in tests:
            print(f"  {'HOLDS' if ok else 'FAILS'}  {t}")
        name, e, path, head, s1, s2, s_kau = P.read_list()
        print(f"list {name}: {path}, identifier SHA-256 {e['sha']}")
        cw = wb4_conditions(adir, b1dir)
        cr = P.conditions('B2', path, e['sha'], adir, b1dir)
        print('conditions of a real run (W: WB4, R: the pull program):')
        for t, ok in cw + cr:
            print(f"  {ok}  {t}")
        ok = all(o for _, o in cw + cr) and all(o for _, o in tests)
        print('A REAL RUN WOULD GO TO THE ARCHIVE' if ok else
              'A REAL RUN WOULD REFUSE: ' + '; '.join(t for t, o in cw + cr if not o))
        sys.exit(0 if ok else 1)
    if len(a) == 3 and a[0] == 'B2':
        adir, b1dir = a[1], a[2]
        for s in redirection_lines():
            print(s)
        P.refuse_unless(wb4_conditions(adir, b1dir))
        real_wb4('B2', P.code_tests(), adir=adir, b1dir=b1dir)
        return
    raise SystemExit('usage: py -X utf8 calcs/dr4_wb4_pull.py check B2 <dir A> <dir B1> | '
                     'B2 <dir A> <dir B1>   (only pull B2; see the head of this file)')


if __name__ == '__main__':
    main()
