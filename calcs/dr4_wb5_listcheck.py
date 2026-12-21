"""dr4_wb5_listcheck.py: the list of files by SHA-256 for the WB5 registration
(make), the check of the files against that list at a moment of the run
(check), and its plan (plan: what a check would read, nothing hashed or
written). A copy of calcs/dr4_wb4_listcheck.py with the WB4 names of what
is WRITTEN or registered replaced by WB5 names (the registration
PREREG-DR4-WB5.md, the outputs data/dr4_wb5_listcheck_<moment>_<UTC>.txt),
WB5's programs as entry points (calcs/dr4_wb5_read.py when it exists, the
pull and data wrappers, this file; WB4's decision program and its closure
are reached through the read's imports and also named as entry points), and
WB5's inputs: WB4's configuration, tables and hash list stay WB4's (WB5 uses
them unchanged, SPEC section 1), WB4's close-pair step (b1 pkl, gate B1), the
reference ensemble of power mark 3 (pkl, its .sha256 and record, first run
and repeat), and WB5's gate and check outputs when they exist.
DO NOT hash the real read's record here: the list is made before the read.
(Below, "WB4" in the group list means the inputs WB5 shares with WB4.)
As WB1 did it by hand (`git show <commit>:PREREG-DR4-WB1.md |
grep -E '^[0-9a-f]{64}  ' | sha256sum -c`, outputs data/dr4_wb1_listcheck_<moment>_<UTC>.txt).

  make [--no-big]
      prints the list, in groups, every line "SHA-256, two spaces, path"
      (the form the check reads; group headings and comments are lines that
      are not of that form):
        Programs: every file of calcs/ reached from the entry points (the WB4
          decision program, Test 4, the pull and data wrappers, this file, the
          join and table programs of WB4, the table programs of WB2 and of
          WB1's sets, whose tables the join reads) by imports (ast, at any
          depth, also inside functions), by string literals naming a file of
          calcs/ ('calcs/x.py', 'x.py', os.path.join(..., 'calcs', 'x.py')
          all reduce to a literal 'x.py' or 'calcs/x.py'), and by the
          calcs/ paths named in the shell scripts; walked to closure
        Configuration: calcs/dr4_wb4_cfg.json if it exists (+
          data/dr4_wb4_setting.txt if it exists)
        Tables: the hash list of WB4's tables data/dr4_wb4_tables.sha256
          that exist (written by calcs/dr4_wb4_join.py), each list itself and
          every file it names (the hash the list states must equal the file's)
        Close pairs: data/dr4_wb1_data_B1.npz, _pairs.csv, _status.txt, .attempt
        Pulls A and B1 and their gates: the MANIFEST.sha256 and kept_pairs.csv
          of WB1's pull A, the MANIFEST.sha256 of WB1's pull B1,
          data/dr4_wb1_gate_A.txt, data/dr4_wb1_gate_mark2.txt
        Fixed inputs: the lines of the "Fixed inputs" block of
          PREREG-DR4-WB1.md section 13, hashed again here
        Queue logs: data/dr4_wb1_real.log, data/dr4_wb2_tables.log (read by the
          queue gate of every decision step; hash them only after the last table)
        Check outputs: every data/dr4_wb4_* file named in CHECK_OUT that
          exists, and data/dr4_wb4_chain_rehearsal.txt (absent ones are named
          as absent)
        Candidates (comments only, not in the list): data/ files named by a
          string literal in the programs that exist and are not in a group
          above, for the main session to judge
      --no-big: the table files are not hashed (a comment says so); for tests.
  check <moment> (--list <file> | --commit <sha>) [--n N] [--out-dir <dir>]
      reads every line "64 hex digits, two spaces, path" of the file given
      (or of PREREG-DR4-WB4.md as committed in <sha>, by `git show`, read
      only), hashes each path and writes
      <out-dir>/dr4_wb4_listcheck_<moment>_<UTC>.txt (default out-dir data;
      refused if it exists): a head line, one line "path: OK" or
      "path: FAILED" or "path: FAILED open or read" per list line (repeated
      lines checked each time, as sha256sum -c does), "lines N, OK k",
      "check exit 0|1" and PASS or FAIL. PASS needs every line OK and, with
      --n, exactly N lines. Exit 0 on PASS, 1 otherwise.
  plan <moment> (--list <file> | --commit <sha>) [--n N] [--out-dir <dir>]
      reads the list as check does and prints, without hashing or writing
      anything: the source, the number of lines (and whether it equals N),
      every path with "present" or "ABSENT" and its size, repeated paths, the
      paths that are not under calcs/ or data/ or PREREG, and the name the
      check would write. Exit 0 when every path is present and the count
      holds, 1 otherwise.
"""
import ast
import datetime
import hashlib
import io
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)

ENTRY = ('calcs/dr4_wb4_decide.py', 'calcs/dr4_wb5_pull.py',
         'calcs/dr4_wb5_data.py', 'calcs/dr4_wb5_listcheck.py', 'calcs/dr4_wb4_join.py')
# entry points named when they exist (WB5's read, built by another helper; WB4's table programs: the full build and
# the extension; WB3's table program, whose tables the extension's join reads; WB2's and WB1's table programs)
ENTRY_IF = ('calcs/dr4_wb5_read.py',
            'calcs/dr4_wb4_tables.py', 'calcs/dr4_wb4_tables_x.py', 'calcs/dr4_wb3_tables.py',
            'calcs/dr4_wb2_look_tables_ws.py',
            'calcs/dr4_wb2_tables.sh', 'calcs/dr4_wb2_tables_run.py', 'calcs/dr4_wb2_tables_queue.py',
            'calcs/dr4_wb1_real.sh', 'calcs/dr4_wb1_real_run.py', 'calcs/dr4_wb1_real_queue.py')
CHECKS = ('calcs/dr4_wb4_chain_rehearsal.py',)
CFG = 'calcs/dr4_wb4_cfg.json'                  # WB5 uses WB4's configuration unchanged (SPEC section 1)
WB5_REG = 'PREREG-DR4-WB5.md'
QLOGS = ('data/dr4_wb1_real.log', 'data/dr4_wb2_tables.log')
# WB5's inputs from WB4's chain (frozen files, read only) and WB5's check outputs (named when they exist)
CHECK_OUT = ('data/dr4_wb4_join_674.txt', 'data/dr4_wb4_join_730.txt', 'data/dr4_wb4_identity_b1.txt',
             'data/dr4_wb4_identity_ref.txt', 'data/dr4_wb4_stoptrial.txt', 'data/dr4_wb4_chain_rehearsal.txt',
             'data/dr4_wb4_decide_b1_all.txt', 'data/dr4_wb4_decide_b1_all.pkl', 'data/dr4_wb4_decide_b1_all.pkl.sha256',
             'data/dr4_wb4_gate_B1.txt',
             'data/dr4_wb4_decide_mark3.pkl', 'data/dr4_wb4_decide_mark3.pkl.sha256', 'data/dr4_wb4_decide_mark3.txt',
             'data/dr4_wb4_decide_mark3_repeat.pkl', 'data/dr4_wb4_decide_mark3_repeat.pkl.sha256',
             'data/dr4_wb4_decide_mark3_repeat.txt',
             'data/dr4_wb5_gate.txt')
# WB5's own check outputs (written by calcs/dr4_wb5_read.py count / stress / identity / rehearse): every
# data/dr4_wb5_read_* file except the real read's record and attempt files, named when they exist
WB5_CHECK_PREFIX = 'data/dr4_wb5_read_'
WB5_NOT_CHECKS = ('data/dr4_wb5_read.txt', 'data/dr4_wb5_read.pkl', 'data/dr4_wb5_read.pkl.sha256')
MUST = ('calcs/dr4_wb1_power_full.py', 'calcs/dr4_wb4_decide.py',
        'calcs/dr4_wb5_pull.py', 'calcs/dr4_wb5_data.py', 'calcs/dr4_wb1_pull.py',
        'calcs/dr4_wb1_data.py', 'data/dr4_wb1_gate_mark2.txt', 'data/dr4_wb4_decide_mark3.pkl',
        'data/dr4_wb4_gate_B1.txt')
SETTING = 'data/dr4_wb4_setting.txt'
WB1_LOG = 'data/dr4_wb1_real.log'
WB4_LISTS_GLOB = 'data/dr4_wb4_tables.sha256'   # the list calcs/dr4_wb4_join.py writes (also read by calcs/dr4_wb4_decide.py)
CLOSE = ('data/dr4_wb1_data_B1.npz', 'data/dr4_wb1_data_B1_pairs.csv',
         'data/dr4_wb1_data_B1_status.txt', 'data/dr4_wb1_data_B1.attempt')
ADIR = 'data/dr4_wb1_pull_A_20261219T112642Z'
B1DIR = 'data/dr4_wb1_pull_B1_20261220T040924Z'
PULLS = (f'{ADIR}/MANIFEST.sha256', f'{ADIR}/kept_pairs.csv', f'{B1DIR}/MANIFEST.sha256',
         'data/dr4_wb1_gate_A.txt', 'data/dr4_wb1_gate_mark2.txt')
WB1_REG = 'PREREG-DR4-WB1.md'
LINE = re.compile(r'^([0-9a-f]{64})  (\S.*)$')
LIT_CALCS = re.compile(r'^(?:calcs/)?([A-Za-z0-9_]+\.(?:py|sh))$')
SH_CALCS = re.compile(r'calcs/([A-Za-z0-9_]+\.(?:py|sh))')
LIT_DATA = re.compile(r'^data/[A-Za-z0-9_./-]+$')


def sha_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def stamp():
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ')


# ------------------------------------------------------------------ the walk
def refs_py(path):
    """(imported calcs files, calcs files named by a string literal, data literals) of a Python file"""
    tree = ast.parse(io.open(path, encoding='utf-8').read(), path)
    mods, lits = set(), set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            for a in n.names:
                mods.add(a.name.split('.')[0])
        elif isinstance(n, ast.ImportFrom) and n.module and n.level == 0:
            mods.add(n.module.split('.')[0])
        elif isinstance(n, ast.Constant) and isinstance(n.value, str):
            lits.add(n.value)
    imp = {f'calcs/{m}.py' for m in mods if os.path.isfile(f'calcs/{m}.py')}
    named, data = set(), set()
    for s in lits:
        m = LIT_CALCS.match(s)
        if m and os.path.isfile(f'calcs/{m.group(1)}'):
            named.add(f'calcs/{m.group(1)}')
        for t in SH_CALCS.findall(s):                 # calcs/ paths inside longer strings
            if os.path.isfile(f'calcs/{t}'):
                named.add(f'calcs/{t}')
        if LIT_DATA.match(s):
            data.add(s)
    return imp, named, data


def refs_sh(path):
    """calcs/ paths on the lines of a shell script that are not comments (executed or read)"""
    txt = '\n'.join(s for s in io.open(path, encoding='utf-8').read().splitlines()
                    if not s.lstrip().startswith('#'))
    return {f'calcs/{t}' for t in SH_CALCS.findall(txt) if os.path.isfile(f'calcs/{t}')}, set(), set()


def walk(entry=None):
    """first group: the closure of the entry points by imports (any depth, also inside
    functions) and by the calcs/ paths of the shell scripts' command lines; second group:
    the calcs files named by a string literal in a first-group program and not in it
    (one step, not walked further: such a literal may be executed, as Test 4's reader,
    or only named in a message)"""
    if entry is None:
        entry = ENTRY + tuple(p for p in ENTRY_IF if os.path.isfile(p))
    seen, todo, data, why, named = set(), list(entry), set(), {}, {}
    while todo:
        p = todo.pop()
        if p in seen:
            continue
        if not os.path.isfile(p):
            raise SystemExit(f'listcheck make: {p} missing')
        seen.add(p)
        r, nm, d = refs_sh(p) if p.endswith('.sh') else refs_py(p)
        data |= d
        for q in nm:
            named.setdefault(q, p)
        for q in sorted(r - seen):
            why.setdefault(q, p)
            todo.append(q)
    second = {q: p for q, p in named.items() if q not in seen}
    return sorted(seen), data, why, second


# ------------------------------------------------------------------ the groups
def wb1_table_files():
    sys.path.insert(0, HERE)
    import dr4_wb1_real_queue as Q
    ids = []
    for ln in io.open(WB1_LOG, encoding='utf-8'):
        m = re.search(r' id done: (q\d+w\d+rnp(\d+)) tag (wb1q\S+)', ln)
        if m and (m.group(3), m.group(2)) not in ids:
            ids.append((m.group(3), m.group(2)))
    if len(ids) != 36:
        raise SystemExit(f'listcheck make: {len(ids)} done ids of set q in {WB1_LOG}, not 36')
    out = []
    for tag, pop in sorted(ids):
        out += [f.replace(os.sep, '/') for f in Q.files_of(tag, pop)]
    return out


def wb4_table_lines():
    import glob
    out = []
    lists = sorted(x.replace(os.sep, '/') for x in glob.glob(WB4_LISTS_GLOB))
    if not lists:
        out.append((None, f'# {WB4_LISTS_GLOB}: none now'))
    for lf in lists:
        out.append((lf, None))
        for ln in io.open(lf, encoding='utf-8'):
            if ln.startswith('#') or not ln.strip():
                continue
            f = ln.split()
            out.append((f[1], f[0]))               # path, the hash the queue wrote
    return out


def fixed_inputs():
    txt = io.open(WB1_REG, encoding='utf-8').read().splitlines()
    i = next(k for k, s in enumerate(txt) if s.startswith('Fixed inputs'))
    out = []
    for s in txt[i + 2:]:
        if s.startswith('```'):
            break
        m = LINE.match(s)
        if m:
            out.append(m.group(2))
    return out


def make(no_big=False):
    progs, data, why, second = walk()
    L = [f'# WB5 list of files by SHA-256 (calcs/dr4_wb5_listcheck.py make), machine clock {stamp()}']
    big_note = []

    def put(p, big=False, given=None):
        if big and no_big:
            big_note.append(p)
            L.append(f'# (not hashed, --no-big) {p}')
            return
        if not os.path.isfile(p):
            raise SystemExit(f'listcheck make: {p} missing')
        h = sha_file(p)
        if given and given != h:
            raise SystemExit(f'listcheck make: {p}: SHA-256 {h} differs from its hash list {given}')
        L.append(f'{h}  {p}')

    L += ['', 'Programs (the entry points and their closure by imports and shell command lines)', '```']
    for p in progs:
        put(p)
    L += ['```', '', 'Programs named by a string literal in a program above (one step; may be executed or only named)',
          '```']
    for p in sorted(second):
        put(p)
    L += ['```', '', 'Checks run before the signature', '```']
    for p in CHECKS:
        if os.path.isfile(p):
            put(p)
        else:
            L.append(f'# {p}: absent now')
    L += ['```', '', 'Configuration', '```']
    if os.path.isfile(CFG):
        put(CFG)
    else:
        L.append(f'# {CFG}: absent now')
    if os.path.isfile(SETTING):
        put(SETTING)
    else:
        L.append(f'# {SETTING}: absent now')
    L += ['```', '', "Tables (WB4's tables by their hash lists)", '```']
    for p, h in wb4_table_lines():
        if p is None:
            L.append(h)
        elif h is None:
            put(p)
        else:
            put(p, big=True, given=h)
    L += ['```', '', 'Close pairs (the data side of pull B1, WB1)', '```']
    for p in CLOSE:
        put(p)
    L += ['```', '', "Pull A and pull B1 of WB1 and their gates (used as they are)", '```']
    for p in PULLS:
        put(p)
    L += ['```', '', f'Fixed inputs (the block of {WB1_REG} section 13, hashed again)', '```']
    fx = fixed_inputs()
    for p in fx:
        put(p)
    L += ['```', '', 'Queue logs (read by the queue gate of every decision step)', '```']
    for p in QLOGS:
        put(p)
    L += ['```', '', 'Check outputs', '```']
    for p in CHECK_OUT:
        if os.path.isfile(p):
            put(p)
        else:
            L.append(f'# {p}: absent now')
    for p in sorted(x for x in os.listdir('data') if ('data/' + x).startswith(WB5_CHECK_PREFIX)):
        p = 'data/' + p
        if os.path.isfile(p) and p not in WB5_NOT_CHECKS and 'attempt' not in p:
            put(p)
    L += ['```']
    listed = {s.split('  ', 1)[1] for s in L if LINE.match(s)}
    miss = [p for p in MUST if p not in listed]
    if miss:
        raise SystemExit(f'listcheck make: files every WB5 step reads or imports are missing from the list: {miss}')
    cand = sorted(d for d in data if os.path.isfile(d) and d not in listed
                  and not re.match(r'data/dr4_wb[1234](id)?_(decide|data|gate|pull|listcheck|test4|jobs|tables_console|real_console)', d))
    L += ['', '# Candidates, NOT in the list (data/ files named by a literal in the programs; for the main session to judge):']
    L += [f'#   {d}' for d in cand]
    L += [f'# lines of the list: {sum(1 for s in L if LINE.match(s))}'
          + (f'; NOT HASHED (--no-big): {len(big_note)}' if big_note else '')]
    L += ['# where each program was reached from (first): ' + '; '.join(
        f'{q} <- {why[q]}' for q in sorted(why))]
    L += ['# named by a literal in: ' + '; '.join(f'{q} <- {second[q]}' for q in sorted(second))]
    cfgl = [CFG] if os.path.isfile(CFG) else []
    untracked = [p for p in progs + sorted(second) + cfgl
                 if subprocess.run(['git', 'ls-files', '--error-unmatch', p], capture_output=True).returncode != 0]
    changed = [p for p in progs + sorted(second) + cfgl if p not in untracked
               and subprocess.run(['git', 'diff', '--quiet', 'HEAD', '--', p], capture_output=True).returncode != 0]
    L += [f'# programs not tracked by git now (commit them with the registration): {untracked}',
          f'# programs that differ from HEAD now: {changed}']
    return L


# ------------------------------------------------------------------ the check
def list_lines(src_text):
    return [LINE.match(s).groups() for s in src_text.splitlines() if LINE.match(s)]


def list_source(moment, list_file=None, commit=None):
    if not re.match(r'^[A-Za-z0-9]+$', moment):
        raise SystemExit(f'moment {moment!r}: letters and digits only')
    if (list_file is None) == (commit is None):
        raise SystemExit('check needs exactly one of --list <file> and --commit <sha>')
    if commit is not None:
        if not re.match(r'^[0-9a-f]{7,40}$', commit):
            raise SystemExit(f'commit {commit!r}')
        r = subprocess.run(['git', 'show', f'{commit}:{WB5_REG}'], capture_output=True)
        if r.returncode != 0:
            raise SystemExit(f'git show {commit}:{WB5_REG} failed: {r.stderr.decode(errors="replace")}')
        return r.stdout.decode('utf-8'), f'{WB5_REG} as committed in {commit}'
    return io.open(list_file, encoding='utf-8').read(), f'the list file {list_file} (SHA-256 {sha_file(list_file)})'


def plan(moment, list_file=None, commit=None, n=None, out_dir='data'):
    """what check would read: nothing hashed, nothing written"""
    text, src = list_source(moment, list_file, commit)
    rows = list_lines(text)
    print(f'plan of a list check of {src}; moment {moment}; nothing hashed, nothing written')
    print(f'the check would write {os.path.join(out_dir, "dr4_wb5_listcheck_" + moment + "_<UTC>.txt")}'
          f' (refused if it exists)')
    absent, seen, rep, odd, total = [], set(), [], [], 0
    for h, p in rows:
        ok = os.path.isfile(p)
        size = os.path.getsize(p) if ok else 0
        total += size
        print(f'  {"present" if ok else "ABSENT "} {size:>14d}  {p}')
        if not ok:
            absent.append(p)
        if p in seen:
            rep.append(p)
        seen.add(p)
        if not (p.startswith(('calcs/', 'data/')) or p.startswith('PREREG')):
            odd.append(p)
    good = len(rows) > 0 and not absent and (n is None or len(rows) == n)
    print(f'lines {len(rows)}' + (f', expected {n}: {"equal" if len(rows) == n else "DIFFERENT"}' if n is not None else '')
          + f'; absent {len(absent)}; repeated {len(rep)} {rep}; outside calcs/, data/, PREREG: {odd}; '
          f'bytes to hash {total} ({total / 2**30:.1f} GiB)')
    print('PLAN: every path present' + (' and the count holds' if n is not None else '') if good else
          'PLAN: a check now would FAIL (' + ('absent paths; ' if absent else '') +
          ('count differs; ' if n is not None and len(rows) != n else '') + ('no line' if not rows else '') + ')')
    return good


def check(moment, list_file=None, commit=None, n=None, out_dir='data'):
    text, src = list_source(moment, list_file, commit)
    t = stamp()
    out = os.path.join(out_dir, f'dr4_wb5_listcheck_{moment}_{t}.txt')
    if os.path.exists(out):
        raise SystemExit(f'{out} exists')
    rows = list_lines(text)
    L = [f'List check of {src}; moment {moment}; machine clock '
         f'{datetime.datetime.strptime(t, "%Y%m%dT%H%M%SZ").strftime("%Y-%m-%dT%H:%M:%SZ")}']
    k = 0
    for h, p in rows:
        try:
            got = sha_file(p)
            st = 'OK' if got == h else 'FAILED'
        except OSError:
            st = 'FAILED open or read'
        k += st == 'OK'
        L.append(f'{p}: {st}')
    good = len(rows) > 0 and k == len(rows) and (n is None or len(rows) == n)
    L += [f'lines {len(rows)}, OK {k}' + (f', expected lines {n}' if n is not None else ''),
          f'check exit {0 if good else 1}', 'PASS' if good else 'FAIL']
    b_ = os.path.basename(out)
    if not b_.startswith('dr4_wb5_') or b_.startswith(('dr4_wb1', 'dr4_wb2', 'dr4_wb3', 'dr4_wb4')):
        raise SystemExit(f'REFUSED: not a WB5 output name: {out}')
    with io.open(out, 'x', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(L) + '\n')
    print(f'{out}: lines {len(rows)}, OK {k}: {"PASS" if good else "FAIL"}')
    return good


def main():
    a = sys.argv[1:]
    if a[:1] == ['make'] and set(a[1:]) <= {'--no-big'}:
        print('\n'.join(make(no_big='--no-big' in a)))
        return
    if len(a) >= 2 and a[0] in ('check', 'plan'):
        opts = dict(zip(a[2::2], a[3::2]))
        if len(a[2:]) % 2 or set(opts) - {'--list', '--commit', '--n', '--out-dir'}:
            raise SystemExit(__doc__)
        ok = (check if a[0] == 'check' else plan)(a[1], opts.get('--list'), opts.get('--commit'),
                   int(opts['--n']) if '--n' in opts else None, opts.get('--out-dir', 'data'))
        sys.exit(0 if ok else 1)
    raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
