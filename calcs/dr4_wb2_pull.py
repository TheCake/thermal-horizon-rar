# -*- coding: utf-8 -*-
"""dr4_wb2_pull.py: pull B2 of the successor test WB2 (the motions of the wide
pairs of the kept-pair manifest of WB1's pull A), run by WB1's pull program
calcs/dr4_wb1_pull.py, imported UNCHANGED (its SHA-256 is checked against the
value registered for WB1 before anything else), with only what must differ
for WB2 redirected in the imported module object (this process only; no file
of WB1 is written or edited):

  gates      GATE_B1    -> data/dr4_wb2_gate_B1.txt     (WB2's close-pair step)
             GATE_MARK3 -> data/dr4_wb2_gate_mark3.txt  (WB2's power mark 3)
             GATE_RATES -> data/dr4_wb2_gate_rates.txt  (WB2's error rates)
             GATE_A, GATE_MARK2 stay WB1's (data/dr4_wb1_gate_A.txt,
             data/dr4_wb1_gate_mark2.txt): pull A and the close pairs are WB1's
             GATE_KIND is rebuilt from the five names (gate_ok looks the kind
             up BY PATH: without the rebuild every WB2 gate would be refused
             as "no gate kind belongs to this name")
  job record JOBS -> data/dr4_wb2_jobs.jsonl
             prior_attempts is replaced by a function that reads the CURRENT
             JOBS (WB1's has the default argument jobs=JOBS, bound at import
             to data/dr4_wb1_jobs.jsonl: by assignment alone the attempts of
             WB2 would never be counted and the limit of two would not hold)
  registration PREREG -> PREREG-DR4-WB2.md (condition R2 of the pull program)
  tree check HELPERS += calcs/dr4_wb2_pull.py (condition R3: this file too
             must be tracked and equal to HEAD)
  directory  real() names its directory with a LITERAL
             (f"data/dr4_wb1_pull_{mode}_<UTC>"), which no assignment can
             redirect: the function real_wb2 is WB1's real() compiled from
             WB1's own source text with exactly two replacements, each
             asserted to occur once: the name of the function and
             "data/dr4_wb1_pull_" -> "data/dr4_wb2_pull_". Everything else in
             it is WB1's text, bit for bit (the source is taken from the file
             whose SHA-256 is checked), and it runs in WB1's module namespace,
             so every name it uses (JOBS, GATE_*, prior_attempts, conditions)
             is the redirected one.
  Not redirected (said so): the environment variables of the pull program
  (WB1_LIST, WB1_MATCH, WB1_PULL_GO, read once when it is imported); the
  archive job names (wb1B2m_part_*, wb1B2r_part_*), which are WB1's text and
  are counted by prior_attempts under that name in data/dr4_wb2_jobs.jsonl.

Extra conditions of WB2 (printed as `  True|False  W..`, checked BEFORE the
pull program's own R1-R6):
  W1 WB2_PULL_GO=1 (in addition to WB1_PULL_GO=1)
  W2 WB1_LIST=v4 (the pull program's default is `baseline`, 27,007 pairs, and
     none of its conditions stops a pull of the wrong list)
  W3 calcs/dr4_wb1_pull.py has the SHA-256 registered for WB1 (9c25bb67...)
  W4 the directories given are WB1's pull A and pull B1 directories
  W5 no data/dr4_wb1_pull_B2_* directory and no B2 attempt in
     data/dr4_wb1_jobs.jsonl (the wide pairs were never pulled by WB1)
  W6 each of the three WB2 gates holds the line `test: WB2` (written by
     calcs/dr4_wb2_decide.py in WB2 mode; identity-mode gates carry the
     prefix dr4_wb2id_ and never sit at these paths)

Modes (repository root; ONLY B2 exists here: no A, no B1, no dry-all, no
devtest):
  check B2 <dir A> <dir B1>
      no network, no archive client created, nothing written: the pull
      program's own code tests (synthetic data in a temporary directory of
      the system, removed), then every condition W1-W6 and R1-R6 as the real
      run would print them. Exit 0: a real run would go to the archive;
      exit 1: it would refuse.
  B2 <dir A> <dir B1>
      the real pull B2 (network). Writes data/dr4_wb2_pull_B2_<UTC>/ and
      appends every archive job to data/dr4_wb2_jobs.jsonl. At most two
      attempts in all (R6, counted from data/dr4_wb2_jobs.jsonl).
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
ME = 'calcs/dr4_wb2_pull.py'


def _sha_path(p):
    with open(p, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


_PULL_SHA_NOW = _sha_path(WB1_PULL_PATH)        # before the import: the text that runs
import dr4_wb1_pull as P                          # noqa: E402  (os.chdir(ROOT) inside)

# ---------------------------------------------------------------- redirection
ORIG = dict(GATE_B1=P.GATE_B1, GATE_MARK3=P.GATE_MARK3, GATE_RATES=P.GATE_RATES,
            JOBS=P.JOBS, PREREG=P.PREREG, HELPERS=P.HELPERS)
P.GATE_B1 = 'data/dr4_wb2_gate_B1.txt'
P.GATE_MARK3 = 'data/dr4_wb2_gate_mark3.txt'
P.GATE_RATES = 'data/dr4_wb2_gate_rates.txt'
P.GATE_KIND = {P.GATE_A: 'A', P.GATE_MARK2: 'mark2', P.GATE_B1: 'B1',
               P.GATE_MARK3: 'mark3', P.GATE_RATES: 'rates'}
P.JOBS = 'data/dr4_wb2_jobs.jsonl'
P.PREREG = 'PREREG-DR4-WB2.md'
P.HELPERS = tuple(P.HELPERS) + (ME,)
P.DRY_OUT = None                                  # dry-all is not offered here
_wb1_prior_attempts = P.prior_attempts


def _prior_attempts_wb2(mode, jobs=None):
    """WB1's prior_attempts on the job record named by P.JOBS at call time
    (WB1's default argument is bound to data/dr4_wb1_jobs.jsonl)"""
    return _wb1_prior_attempts(mode, P.JOBS if jobs is None else jobs)


P.prior_attempts = _prior_attempts_wb2

REPL = (('def real(mode, tests, adir=None, b1dir=None):',
         'def real_wb2(mode, tests, adir=None, b1dir=None):'),
        ('d = f"data/dr4_wb1_pull_{mode}_', 'd = f"data/dr4_wb2_pull_{mode}_'))


def _build_real_wb2():
    src = inspect.getsource(P.real)
    for a, b in REPL:
        n = src.count(a)
        if n != 1:
            raise SystemExit(f'REFUSED: the source of dr4_wb1_pull.real holds {a!r} {n} times, '
                             f'not once; nothing run')
        src = src.replace(a, b)
    exec(compile(src, f'{WB1_PULL_PATH} (real -> real_wb2, {len(REPL)} replacements)', 'exec'),
         P.__dict__)
    return P.__dict__['real_wb2'], src


real_wb2, REAL_WB2_SRC = _build_real_wb2()


# ------------------------------------------------------------ WB2 conditions
def _wb1_b2_attempts():
    if not os.path.exists(WB1_JOBS):
        return 0
    n = 0
    for s in io.open(WB1_JOBS, encoding='utf-8'):
        j = json.loads(s)
        if str(j.get('name', '')).startswith('wb1B2') or 'pull_B2' in str(j.get('dir', '')):
            n += 1
    return n


def _test_line(g):
    if not P.regular(g):
        return False
    return 'test: WB2' in io.open(g, encoding='utf-8').read().splitlines()


def wb2_conditions(adir, b1dir):
    c = []
    c.append(('W1 WB2_PULL_GO=1', os.environ.get('WB2_PULL_GO', '') == '1'))
    c.append((f"W2 WB1_LIST is v4 (read once by the pull program: {P.ENV['WB1_LIST']!r}; "
              f"its default is baseline)", P.ENV['WB1_LIST'] == 'v4'))
    c.append((f"W3 calcs/dr4_wb1_pull.py has WB1's registered SHA-256 {WB1_PULL_SHA[:16]}... "
              f"(now {_PULL_SHA_NOW[:16]}...)", _PULL_SHA_NOW == WB1_PULL_SHA))
    c.append((f"W4 the directories given are WB1's pull A {WB1_ADIR} and pull B1 {WB1_B1DIR}",
              os.path.normpath(adir or '') == os.path.normpath(WB1_ADIR)
              and os.path.normpath(b1dir or '') == os.path.normpath(WB1_B1DIR)))
    old = sorted(x for x in os.listdir('data') if x.startswith('dr4_wb1_pull_B2'))
    nb = _wb1_b2_attempts()
    c.append((f"W5 WB1 never pulled the wide pairs: no data/dr4_wb1_pull_B2_* ({len(old)}) and "
              f"no B2 job in {WB1_JOBS} ({nb})", not old and nb == 0))
    for g in (P.GATE_B1, P.GATE_MARK3, P.GATE_RATES):
        c.append((f"W6 {g} holds the line 'test: WB2'", _test_line(g)))
    return c


def redirection_lines():
    return [f"redirected in the imported module (this process only): "
            f"GATE_B1 {ORIG['GATE_B1']} -> {P.GATE_B1}; GATE_MARK3 {ORIG['GATE_MARK3']} -> "
            f"{P.GATE_MARK3}; GATE_RATES {ORIG['GATE_RATES']} -> {P.GATE_RATES}; GATE_A "
            f"{P.GATE_A} and GATE_MARK2 {P.GATE_MARK2} kept; GATE_KIND rebuilt; JOBS "
            f"{ORIG['JOBS']} -> {P.JOBS} (prior_attempts reads it); PREREG {ORIG['PREREG']} -> "
            f"{P.PREREG}; HELPERS + {ME}; real -> real_wb2 (directory data/dr4_wb2_pull_B2_<UTC>)"]


def main():
    a = sys.argv[1:]
    if len(a) == 4 and a[:2] == ['check', 'B2']:
        adir, b1dir = a[2], a[3]
        print('dr4_wb2_pull.py check B2: no network, no archive, nothing written')
        for s in redirection_lines():
            print(s)
        tests = P.code_tests()
        print("the pull program's code tests:")
        for t, ok in tests:
            print(f"  {'HOLDS' if ok else 'FAILS'}  {t}")
        name, e, path, head, s1, s2, s_kau = P.read_list()
        print(f"list {name}: {path}, identifier SHA-256 {e['sha']}")
        cw = wb2_conditions(adir, b1dir)
        cr = P.conditions('B2', path, e['sha'], adir, b1dir)
        print('conditions of a real run (W: WB2, R: the pull program):')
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
        P.refuse_unless(wb2_conditions(adir, b1dir))
        real_wb2('B2', P.code_tests(), adir=adir, b1dir=b1dir)
        return
    raise SystemExit('usage: py -X utf8 calcs/dr4_wb2_pull.py check B2 <dir A> <dir B1> | '
                     'B2 <dir A> <dir B1>   (only pull B2; see the head of this file)')


if __name__ == '__main__':
    main()
