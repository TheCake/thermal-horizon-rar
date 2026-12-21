"""WB4: a copy of calcs/dr4_wb3_chain_rehearsal.py with the WB3 names replaced by WB4 names (WB3's data/ files are
watched as frozen, WB3's real names must stay absent, WB3's environment variables are removed like WB2's).
WB3's paragraph, names now WB4's: the chain rehearsal of WB2 (calcs/dr4_wb2_chain_rehearsal.py) with the WB2 names
replaced by WB3 names:
calcs/dr4_wb4_decide.py, calcs/dr4_wb4_test4.py, calcs/dr4_wb4_pull.py, calcs/dr4_wb4_data.py, gates with
`test: WB4`, job record dr4_wb4_jobs.jsonl, pull directory dr4_wb4_pull_B2_*, test configuration WB4_CFG with the
one weight 0.20; the error-rate truths are those of the gate in WB4 mode (its RATES_GATE + RATES_ECC2, read from
the program at the start), one sky each. Output data/dr4_wb4_chain_rehearsal.txt; WB4_CHAIN_LIST for the letter.
The text below is WB2's.

WB2: THE CHAIN REHEARSAL, adapted from calcs/dr4_wb1_chain_rehearsal.py (which is imported for its
unchanged helpers: the synthetic sky, catalogue and pull directories, the real-class variants, the scan for
real-class files; that file is not changed). The real code paths of the WB2 programs, in the order of the WB2
registration (the order of its gates), in the REHEARSAL CLASS, on MOCK PAIRS, at toy sizes:

  4  one SYNTHETIC sky (the WB1 rehearsal's own draw: the decision program's mock_sky at its centre truth
     of the setting 'as DR4', from the stand-in tables, by default the forecast set h: amplitudes 0, 0.8 and 1,
     units rho n, 0, 1; WB2_CHAIN_LIST=f for the aliased first list), its synthetic list,
     catalogue, pull A / B1 directories and gate A (rehearsal)
  5  a stand-in mark-2 gate (WB2 runs no mark 2; the close pairs' data file records a mark-2 gate hash) and
     the data side of the close pairs (calcs/dr4_wb1_data.py unblind-B1, rehearsal class)
  7  close-pair step: calcs/dr4_wb2_decide.py b1 --units all -> gate B1 (consumer: the pull script's gate_ok)
  8b error rates: one sky of each of the 15 truths through `rates ... --b1`, then the combine, which must write
     no gate on incomplete truths; then the gate of the error rates as synthetic input 4b in write_gate's form
  8  power mark 3: ref / reach / combine (NEAR: the repeat and resolve; not PASS: synthetic input 3, as WB1's
     rehearsal)
  8c the hand-over to pull B2 through calcs/dr4_wb2_pull.py: its redirected gate_ok and B2 conditions on
     real-class twins of the rehearsal gates, then pull B2 itself (WB1's real() compiled as real_wb2) against a
     STAND-IN ARCHIVE (no network), in the scratch directory: its directory name, its job record, the attempt
     count, the reconciliation, the manifest
  9  the data side of the wide pairs through calcs/dr4_wb2_data.py (rehearsal class, stand-in list and
     catalogue), with an injected interruption (WB1_DATA_KILL_AT=publish) and --resume
 10  the read (bootstrap at a small number of resamples): refused without the rates gate (10a); a hard kill
     once THE REAL SKY is printed, a second call refused without --resume, a --resume with an injected crash
     after the attempt file (WB1_DECIDE_REHEARSE_CRASH), a --resume that completes (10, 10b)
 11  Test 4 (calcs/dr4_wb2_test4.py rehearse), with the refusals of a real-class data file and of a gate
     without the marker
 12  cells
Test configuration (WB2_CFG): clean [0, 1], weights [0.10, 0.15, 0.20] (the stand-in tables carry those
three), box [0, 0.35], t4_clause false. MOCK PAIRS ONLY; no network; no GPU beyond the decision
program's own use; writes only into the scratch directory, the output file and (the decision program's
fixed place for it) the rehearsal read-attempt files data/dr4_wb2_decide_rehearsal_read_attempt_<sha>.txt,
which it removes at the end.

Usage (repository root):  py -X utf8 calcs/dr4_wb2_chain_rehearsal.py <new scratch dir> [<output>]
      -> data/dr4_wb2_chain_rehearsal.txt (refuses to overwrite)
"""
import hashlib
import io
import json
import os
import pickle
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
OUT = 'data/dr4_wb4_chain_rehearsal.txt'
# the stand-in table set: h (the forecast tables, amplitudes 0, 0.8 and 1, units rho n, 0, 1: every one of the 15
# error-rate truths runs; Test 4 knows it), or f (aliased, amplitudes 0 and 1 only: the truths at 0.8 are refused by
# the decision program, 'amplitude 0.8 is not in these tables')
LETTER = os.environ.get('WB4_CHAIN_LIST', 'h')
DECIDE = 'calcs/dr4_wb4_decide.py'
T4PROG = 'calcs/dr4_wb4_test4.py'
BASE = ['--list', LETTER] + (['--alias'] if LETTER == 'f' else []) + ['--hs', '674']
SIZES = ['--nref', '20', '--nmockboot', '8', '--nmockstop', '8', '--nres', '10', '--nboot', '20', '--ngof', '20']
NBOOT_READ = 200          # the read's resamples (small; also the timing of the bootstrap)
STEP_LIMIT = 1800
NPAR = 4                  # decision-program processes side by side (the table queue runs beside)
TEST_CFG = {"clean": [0, 1], "weights": [0.20], "box": [0.0, 0.35], "t4_clause": False}   # WB4: one weight
TRUTHS15 = []            # WB4: filled at the start from the decision program's RATES_ALL (truths_of_decide)
SHOW = ('VERDICT', 'B1:', 'RESOLVE', 'ELIGIB', 'status:', 'refus', 'exists', 'CANDIDATE', 'PROVISIONAL', 'CELLS',
        'FAIL', 'STOP', 'LETTER', 'GATE OF', 'THE READ DID NOT', 'resumed', 'BOOTSTRAP:', 'reference skies in')
L_, RES, SCRUB = [], [], []
CREATED_ATT, PROBE_DIRS, TIMES = [], [], {}
ENV = {}


def scrub(s):
    s = str(s)
    for x in SCRUB:
        s = s.replace(x, '<scratch>')
    for x in (ROOT, ROOT.replace(os.sep, '/'), ROOT.replace(os.sep, '\\\\')):
        s = s.replace(x + os.sep, '').replace(x + '/', '').replace(x, '<repository>')
    # a path cut short before it could be replaced whole: nothing of a private directory is printed
    s = re.sub(r'[^\s;,()\[\]\'"]*private[\\/][^\s;,()\[\]\'"]*', '<scratch>', s)
    home = os.path.expanduser('~')
    for x in (home, home.replace(os.sep, '/'), home.replace(os.sep, '\\\\')):
        s = s.replace(x, '<home>')
    return s


def P(s=''):
    s = scrub(s)
    print(s, flush=True)
    L_.append(s)


def step(name, ok, detail=''):
    RES.append((name, ok))
    word = {True: 'PASS', False: 'FAIL', None: 'OPEN'}[ok]
    P(f"{name} {word}: {detail}")


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def sub_env(extra=None, keep_wb1=False):
    e = {k: v for k, v in os.environ.items()
         if not k.startswith(('WB2', 'WB3', 'WB4', 'T3', 'S4QG', 'WB1R')) and (keep_wb1 or not k.startswith('WB1'))}
    e.update(ENV)
    e.update(extra or {})
    return e


def dstep(T, argv, extra_env=None, quiet=False):
    """one decision-program step as its own process, class rehearsal; -> (rc, text, seconds)"""
    cmd = [sys.executable, '-X', 'utf8', DECIDE] + argv + ['--rehearsal', '--tmp', T]
    shown = ' '.join(a.replace(T, '<T>') for a in argv + ['--rehearsal', '--tmp', T])
    t0 = time.time()
    try:
        r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, encoding='utf-8', errors='replace',
                           timeout=STEP_LIMIT, env=sub_env(extra_env))
    except subprocess.TimeoutExpired:
        P(f"  $ py -X utf8 {DECIDE} {shown}: more than {STEP_LIMIT} s")
        return None, '', STEP_LIMIT
    dt = time.time() - t0
    txt = r.stdout + '\n' + r.stderr
    P(f"  $ py -X utf8 {DECIDE} {shown} -> exit {r.returncode} ({dt:.0f} s)")
    if not quiet:
        for ln in txt.split('\n'):
            if any(x in ln for x in SHOW):
                P(f"      {ln.strip()[:220]}")
    if 'Traceback' in r.stderr:
        P('      ' + r.stderr.strip().split('\n')[-1][:220])
    elif r.returncode not in (0,) and not quiet:
        P('      last message: ' + last_msg(txt)[:220])
    return r.returncode, txt, dt


def dsteps(T, argvs):
    """several decision-program steps side by side (NPAR); results in order"""
    with ThreadPoolExecutor(max_workers=NPAR) as ex:
        return list(ex.map(lambda a: dstep(T, a), argvs))


def rp(T, name):
    return os.path.join(T, 'dr4_wb4_decide_rehearsal_' + name)


def rl(path):
    if not os.path.isfile(path):
        return {}
    with open(path, 'rb') as f:
        return pickle.load(f)


def last_msg(txt):
    ls = [x.strip() for x in txt.split('\n') if x.strip()]
    hit = [x for x in ls if 'refus' in x or 'FAIL' in x or 'Error' in x or 'dr4_wb1_decide:' in x
           or 'dr4_wb2_decide:' in x or 'dr4_wb3_decide:' in x
           or 'dr4_wb4_decide:' in x]
    return (hit or ls or [''])[-1][:240]


def att_of(npz):
    return os.path.join(ROOT, 'data', 'dr4_wb4_decide_rehearsal_read_attempt_' + sha(npz) + '.txt')


def gate_lines_wb2(kind, W, lsha, man, rsha, note):
    """a rehearsal gate in the form of calcs/dr4_wb4_decide.py write_gate (WB4 mode, class rehearsal)"""
    cfgsha = sha(ENV['WB4_CFG'])
    return [f'kind: {kind}', W.MARK, f'list: {LETTER}', f'list_sha256: {lsha}', f'manifest_sha256: {man}',
            f'result_sha256: {rsha}', 'test: WB4', f'configuration_sha256: {cfgsha}', note, 'PASS']


TRUTHS_SRC = r'''
import json, sys
sys.argv = ['x']
sys.path.insert(0, 'calcs')
import dr4_wb4_decide as D
print('TRUTHS ' + json.dumps(list(D.RATES_GATE) + [w for w, _, _ in D.RATES_ECC2]))
'''


def truths_of_decide():
    """the error-rate truths the gate of the decision program reads in WB4 mode (RATES_GATE, plus the reported
    RATES_ECC2, none in WB4): the truths of the job list of the real run; RATES_ALL also holds truths the program
    refuses in WB2 / WB4 mode (N-pess, CT1-pess) and stress truths no WB2 / WB4 job runs"""
    r = subprocess.run([sys.executable, '-X', 'utf8', '-c', TRUTHS_SRC], cwd=ROOT, capture_output=True, text=True,
                       encoding='utf-8', errors='replace', env=sub_env(), timeout=600)
    m = [x for x in r.stdout.split('\n') if x.startswith('TRUTHS ')]
    assert r.returncode == 0 and len(m) == 1, (r.returncode, r.stderr[-300:])
    return json.loads(m[0][len('TRUTHS '):])


def twin(src, dst, W):
    """a real-class twin of a rehearsal gate (the marker line removed), for the pull script's strict gate_ok"""
    io.open(dst, 'w', encoding='utf-8', newline='\n').write(
        '\n'.join(x for x in io.open(src, encoding='utf-8').read().splitlines() if x != W.MARK) + '\n')


# ---------------------------------------------------------------- 0: the guards, read in the code
def guards_step():
    dec = io.open(os.path.join(ROOT, DECIDE), encoding='utf-8').read()
    dat = io.open(os.path.join(HERE, 'dr4_wb1_data.py'), encoding='utf-8').read()
    t4 = io.open(os.path.join(ROOT, T4PROG), encoding='utf-8').read()
    g = [
        ('decide: no class but real writes a real name (guard_write)',
         "if is_real_name(path) and RUN['cls'] != 'real':" in dec),
        ('decide: no mode writes any path with a part dr4_wb1*, dr4_wb2* or dr4_wb3* (guard_write, wb1_name)',
         'if wb1_name(path):' in dec and "startswith(('dr4_wb1', 'dr4_wb2', 'dr4_wb3'))" in dec),   # WB4: + WB3's names
        ('decide: class rehearsal refuses a real gate path or a real name in data/ as --gate-*',
         "refuses the gate path --gate-" in dec),
        ('decide: class rehearsal writes its steps under --tmp (out_path)',
         "if RUN['cls'] == 'rehearsal' and not RUN.get('report'):" in dec),
        ('decide: class rehearsal needs --tmp', "class rehearsal needs --tmp" in dec),
        ('decide: the read-attempt file of class rehearsal carries the rehearsal prefix in data/ (attempt_path_of)',
         "f'{PREFIX[RUN[\"cls\"]]}read_attempt_" in dec),
        ('data side (WB1): a rehearsal gate path must differ from every real gate, the output name carries '
         '"rehearsal" and is not data/dr4_wb1_data*', "'rehearsal: a real gate path'" in dat
         and "'rehearsal: the output name must carry \"rehearsal\" and not be a real name'" in dat),
        ('Test 4: the rehearse mode writes into its work directory only',
         "outp = os.path.join(workdir, f'dr4_wb1_test4_rehearsal_read_{letter}.txt')" in t4),
        ('this script: every decide call carries --rehearsal and --tmp <scratch>; the stand-in pull runs with the '
         'scratch directory as working directory and its job record and gates in the scratch directory; the data '
         'side with the rehearsal flag, stand-in gates and a rehearsal prefix', True),
    ]
    step('0 guards against real-class writes (read in the code before running)', all(ok for _, ok in g),
         '; '.join(f"{t}: {ok}" for t, ok in g))


def watched():
    """name, size, modification time of every data/ file this run could reach: every data/dr4_wb1_* (WB1's record)
    and the WB2 names of gates, job records, pull directories, data files and decision results; not the files of
    other WB2 programs at work beside it (the table queue's data/dr4_wb2_tables*, the decision program's trial and
    hand-test records data/dr4_wb2_decide_trial_* and data/dr4_wb2_decide_rehearsal_rehearse_*, the check outputs)"""
    out = {}
    for x in os.listdir(os.path.join(ROOT, 'data')):
        # WB4: every data/dr4_wb2_* (frozen) except the look files another helper writes, and the WB4 names of gates,
        # job record, pull directories, data files, decision results and Test 4
        # WB4: and every data/dr4_wb3_* (frozen; WB3's own trial and hand-test names and the look files another
        # session writes after WB3's stop excepted, as WB2's look files above: first run, data/dr4_wb3_look_stops.txt)
        if x.startswith('dr4_wb1_') or (x.startswith('dr4_wb2_') and not x.startswith('dr4_wb2_look_')) or (
                x.startswith('dr4_wb3_') and not x.startswith(('dr4_wb3_decide_trial_',
                                                               'dr4_wb3_decide_rehearsal_rehearse_',
                                                               'dr4_wb3_look_'))) or (
                x.startswith(('dr4_wb4_gate_', 'dr4_wb4_jobs', 'dr4_wb4_pull_', 'dr4_wb4_data_',
                              'dr4_wb4_decide_', 'dr4_wb4_test4'))
                and not x.startswith(('dr4_wb4_decide_trial_', 'dr4_wb4_decide_rehearsal_rehearse_'))):
            st = os.stat(os.path.join(ROOT, 'data', x))
            out[x] = (st.st_size, st.st_mtime_ns)
    return out


DRAW = r'''
import sys, numpy as np
out, ai, seed, kind, letter = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
w_sky = float(sys.argv[6])
sys.argv = ['x']
sys.path.insert(0, 'calcs')
import dr4_wb1_decide as Dd
cfg = dict(Dd.cfg_of(letter, letter == 'f'), hs=(674,))
halves, cq = Dd.unit_tables(cfg, 674, Dd.NESTED)
ctx0 = Dd.context(cfg, 'mark2')
nd0 = Dd.F.setting_nodes(cfg, ctx0['nodes'], 'as DR4', 0.0)[0]
t = ctx0['truths'][0]
tr = dict(ic=t['ic'], iw=t['iw'], **nd0)
c, pl = Dd.mock_sky(halves['A'][w_sky], dict(tr, a=ai), cq, seed)   # WB4: the configuration's weight
np.savez(out, counts=c, truth=np.array(repr(dict(tr, a=ai))))
'''


def draw_sky(ai, rng, sdir):
    """WB1's rehearsal draw (calcs/dr4_wb1_chain_rehearsal.py draw_sky) for the table set LETTER: the decision
    program's mock_sky at its centre truth of the setting 'as DR4' (boost table H674, half A), amplitude ai, at the
    weight of the test configuration (WB4: 0.20; WB2's rehearsal drew at 0.15, a weight its configuration fitted);
    exact values inside the cells by Test 4's pairs_from_cells"""
    import dr4_wb1_test4 as T4
    cq, why = T4.stored_counts(T4.CFG[LETTER])
    assert cq is not None, why
    out = os.path.join(sdir, 'sky_counts.npz')
    t0 = time.time()
    r = subprocess.run([sys.executable, '-X', 'utf8', '-c', DRAW, out, str(ai), str(776001 + ai), 'asdr4', LETTER,
                        repr(float(TEST_CFG['weights'][0]))],
                       cwd=ROOT, capture_output=True, text=True, env=sub_env(), timeout=STEP_LIMIT)
    assert r.returncode == 0, r.stderr[-400:]
    with np.load(out) as z:
        c = np.asarray(z['counts'], dtype=np.int64)
        truth = str(z['truth'])
    for q in range(4):
        assert np.array_equal(c[q].reshape(4, -1).sum(axis=1), cq[q]), 'counts'
    dd = T4.pairs_from_cells(rng, {q: c[q].reshape(-1) for q in range(4)}, 'lnv')
    return dd, cq, (f"the decision program's mock_sky (WB1's) at its centre truth, setting 'as DR4', tables {LETTER}, "
                    f"{truth} ({time.time() - t0:.0f} s)")


# ---------------------------------------------------------------- 8c: the stand-in archive
class StandinArchive:
    """answers the two statements of pull B with the synthetic sky's rows (motions from the synthetic pull B2
    table of WB1's rehearsal helper; radial velocities none): no network"""

    def __init__(self, PULL, table):
        self.PULL, self.res, self.n = PULL, {}, 0
        self.m = {int(s): (int(i), float(a), float(b), float(c)) for s, i, a, b, c in zip(
            table['star'], table['source_id'], table['pmra'], table['pmdec'], table['parallax'])}

    def submit(self, query, vb, table):
        from astropy.table import Table, MaskedColumn
        t = Table.read(io.BytesIO(vb), format='votable')
        st = np.asarray(t['star'], dtype=np.int64)
        sid = np.asarray(t['source_id'], dtype=np.int64)
        assert all(int(s) in self.m and self.m[int(s)][0] == int(i) for s, i in zip(st, sid)), 'upload'
        if query == self.PULL.ADQL_BM:
            out = Table(dict(star=st, source_id=sid, pmra=[self.m[int(s)][1] for s in st],
                             pmdec=[self.m[int(s)][2] for s in st], parallax=[self.m[int(s)][3] for s in st]))
        elif query == self.PULL.ADQL_BR:
            out = Table(dict(star=st, source_id=sid))
            for c in ('radial_velocity', 'radial_velocity_error'):
                out[c] = MaskedColumn(np.zeros(len(st)), mask=np.ones(len(st), dtype=bool))
        else:
            raise AssertionError('a statement other than pull B')
        buf = io.BytesIO()
        out.write(buf, format='votable')
        self.n += 1
        url = f'standin://job/{self.n}'
        self.res[url] = buf.getvalue()
        now = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
        return url, dict(jobId=f'STANDIN-{self.n}', creationTime=now, startTime=now, endTime=now, phase='COMPLETED')

    def poll(self, url):
        return dict(phase='COMPLETED')

    def fetch(self, url):
        return self.res[url]


def pull_handover(label, sdir, S, gates, fill, cand_id, W):
    """8c: the WB4 pull wrapper on the rehearsal: (a) its redirected gate_ok and B2 conditions on real-class twins
    of the rehearsal gates (placed in a probe directory, the module's gate paths pointed there and restored);
    (b) pull B2 itself (real_wb2) against the stand-in archive, working directory the scratch, job record in the
    scratch. -> the pull B2 directory (absolute) or None"""
    import dr4_wb4_pull as W2P
    PULL = W2P.P
    from astropy.table import Table
    keep = {k: getattr(PULL, k) for k in ('GATE_A', 'GATE_MARK2', 'GATE_B1', 'GATE_MARK3', 'GATE_RATES',
                                          'GATE_KIND', 'JOBS', 'read_list', 'conditions', 'RealNet')}
    tests = PULL.code_tests()
    Tp = os.path.join(sdir, 'pull_probe')
    os.makedirs(Tp)
    PROBE_DIRS.append(Tp)
    tw = {k: os.path.join(Tp, f'twin_gate_{k}.txt') for k in ('A', 'mark2', 'B1', 'mark3', 'rates')}
    for k, src in (('A', gates['A']), ('mark2', gates['mark2']), ('B1', gates['B1']), ('mark3', gates['mark3']),
                   ('rates', fill['gate_rates'])):
        twin(src, tw[k], W)
    pullroot = os.path.join(sdir, 'pullroot')
    os.makedirs(os.path.join(pullroot, 'data'))
    jobs = os.path.join(pullroot, 'data', 'dr4_wb4_jobs.jsonl')
    adir, b1dir = S['adir'], S['bd']['B1']
    cwd = os.getcwd()
    b2 = None
    try:
        PULL.GATE_A, PULL.GATE_MARK2, PULL.GATE_B1, PULL.GATE_MARK3, PULL.GATE_RATES = (
            tw['A'], tw['mark2'], tw['B1'], tw['mark3'], tw['rates'])
        PULL.GATE_KIND = {tw['A']: 'A', tw['mark2']: 'mark2', tw['B1']: 'B1', tw['mark3']: 'mark3',
                          tw['rates']: 'rates'}
        PULL.JOBS = jobs
        c = keep['conditions']('B2', cand_id, S['lsha'], adir, b1dir)
        r4 = [(t, ok) for t, ok in c if t.startswith(('R4', 'R5', 'R6'))]
        r13 = [(t, ok) for t, ok in c if t.startswith(('R1', 'R2', 'R3'))]
        w6 = [(t, ok) for t, ok in W2P.wb4_conditions(adir, b1dir) if t.startswith(('W6', 'W7'))]   # W0 is False here by design: the gate paths point at the twins
        # the rehearsal gates themselves (with the marker) are refused by the strict gate_ok of every real path
        strict = [PULL.gate_ok(fill[k], S['lsha'], None if k == 'x' else m, kind=kd)[0] for k, kd, m in
                  (('gate_B1', 'B1', S['man1']), ('gate_mark3', 'mark3', S['man1']), ('gate_rates', 'rates', S['manA']))]
        step(f'8c [{label}] the pull wrapper on the WB4 gates (real-class twins)', all(ok for _, ok in r4)
             and all(ok for _, ok in w6) and not any(strict) and all(ok for _, ok in tests),
             f"conditions R4-R6 of B2 through calcs/dr4_wb4_pull.py on the twins: "
             + '; '.join(f"{ok} {scrub(t)[:70]}" for t, ok in r4) + '; W6 (test: WB4), W7 ' + str([ok for _, ok in w6])
             + f"; the marked rehearsal gates refused by the strict gate_ok: {not any(strict)}; R1-R3 (go variables, "
             f"PREREG-DR4-WB4.md in origin/main, files tracked) as expected on a rehearsal: {[ok for _, ok in r13]}; "
             f"the pull program's {len(tests)} code tests hold: {all(ok for _, ok in tests)}")
        # (b) pull B2 against the stand-in archive
        n_before = PULL.prior_attempts('B2')
        syn = Table.read(os.path.join(S['bd']['B2'], 'pullB.vot'), format='votable')

        def read_list_standin():
            return ('rehearsal-synthetic', dict(sha=S['lsha'], path=cand_id), cand_id, [], S['i1'], S['i2'],
                    S['s_kau'])

        def cond_standin(mode, list_path=None, list_sha=None, adir_=None, b1dir_=None):
            return [(t + ' [stand-in: not required]', True) if t.startswith(('R1', 'R2', 'R3')) else (t, ok)
                    for t, ok in keep['conditions'](mode, list_path, list_sha, adir_, b1dir_)]
        PULL.read_list, PULL.conditions = read_list_standin, cond_standin
        PULL.RealNet = lambda: StandinArchive(PULL, syn)
        os.chdir(pullroot)
        t0 = time.time()
        W2P.real_wb4('B2', tests, adir=adir, b1dir=b1dir)
        TIMES['pull_B2_standin'] = time.time() - t0
        os.chdir(cwd)
        ds = [x for x in os.listdir(os.path.join(pullroot, 'data')) if x.startswith('dr4_wb4_pull_B2_')]
        b2 = os.path.join(pullroot, 'data', ds[0]) if len(ds) == 1 else None
        rc_last = io.open(os.path.join(b2, 'reconcile.txt'), encoding='utf-8').read().splitlines()[-1] if b2 else None
        recs = [json.loads(x) for x in io.open(jobs, encoding='utf-8')] if os.path.isfile(jobs) else []
        sub_ = [x for x in recs if x.get('stage') == 'submitted']
        n_after = PULL.prior_attempts('B2')
        man_ok = PULL.verify_manifest(b2)[0] is not None if b2 else False
        got = Table.read(os.path.join(b2, 'pullB.vot'), format='votable') if b2 else None
        same = got is not None and all(np.array_equal(np.asarray(got[c]), np.asarray(syn[c]))
                                       for c in ('star', 'source_id', 'pmra', 'pmdec', 'parallax'))
        real_dirs = [x for x in os.listdir(os.path.join(ROOT, 'data')) if x.startswith(('dr4_wb4_pull_', 'dr4_wb3_pull_B2', 'dr4_wb2_pull_B2',
                                                                                      'dr4_wb1_pull_B2'))]
        step(f'8c [{label}] pull B2 through calcs/dr4_wb4_pull.py (WB1 real() as real_wb4) against the stand-in '
             f'archive', bool(b2) and rc_last == 'COMPLETE' and man_ok and same and n_before == 0 and n_after == 1
             and len(sub_) > 0 and all(x.get('dir', '').startswith('data/dr4_wb4_pull_B2_') for x in recs)
             and not real_dirs and not os.path.exists(os.path.join(ROOT, 'data', 'dr4_wb4_jobs.jsonl'))
             and not os.path.exists(os.path.join(ROOT, 'data', 'dr4_wb3_jobs.jsonl'))
             and not os.path.exists(os.path.join(ROOT, 'data', 'dr4_wb2_jobs.jsonl')),
             f"directory data/{ds[0] if ds else None} (under the scratch working directory); reconcile {rc_last}; "
             f"manifest verifies {man_ok}; {len(sub_)} jobs on record (names {sorted({x['name'][:10] for x in sub_})}, "
             f"dir as written: relative data/dr4_wb4_pull_B2_...), attempts counted from the WB4 record "
             f"{n_before} -> {n_after} (limit {PULL.MAX_B_ATTEMPTS}); pullB.vot equal to the synthetic sky's "
             f"motions: {same}; nothing in the repository's data/ (no dr4_wb4_pull_*, no dr4_wb4_jobs.jsonl): "
             f"{not real_dirs}; {TIMES['pull_B2_standin']:.0f} s")
    finally:
        os.chdir(cwd)
        for k, v in keep.items():
            setattr(PULL, k, v)
    restored = (PULL.GATE_B1 == 'data/dr4_wb4_gate_B1.txt' and PULL.JOBS == 'data/dr4_wb4_jobs.jsonl'
                and PULL.GATE_KIND.get('data/dr4_wb4_gate_rates.txt') == 'rates' and not W2P.redirect_problems())
    step(f'8c [{label}] the pull module restored', restored, 'gate paths, GATE_KIND, JOBS, read_list, conditions, '
         'RealNet as the wrapper set them')
    return b2, pullroot, jobs


# ---------------------------------------------------------------- 9: the data side
def data_side(label, S, gates, pre_all, pre_B1, b2, pullroot, jobs, D, W):
    import dr4_wb4_data as X
    keep = X.WB1_JOBS, X.WB4_JOBS
    X.WB1_JOBS = os.path.join(pullroot, 'data', 'no_wb1_jobs_here.jsonl')
    X.WB4_JOBS = jobs
    stand = dict(rows=S['rows'], i1=S['i1'], i2=S['i2'], list_name='rehearsal-synthetic', list_sha=S['lsha'],
                 cat=S['cat'])
    cwd = os.getcwd()
    kw = dict(rehearse=True, gates=gates, prefix=pre_all, letter=LETTER, standin=stand)
    try:
        os.chdir(pullroot)       # the job record names the pull directory relative to the pull's working directory
        os.environ['WB1_DATA_KILL_AT'] = 'publish'
        killed = 'not interrupted'
        try:
            X.run(S['adir'], S['bd']['B1'], b2, **kw)
        except D.Killed as ex:
            killed = f'Killed({ex})'
        finally:
            os.environ.pop('WB1_DATA_KILL_AT', None)
        left = sorted(os.path.basename(x) for x in (pre_all + s for s in ('.attempt', '_pairs.csv', '_test4.csv',
                                                                         '.npz', '_status.txt')) if os.path.exists(x))
        try:
            X.run(S['adir'], S['bd']['B1'], b2, **kw)
            again = 'ran'
        except SystemExit as ex:
            again = f'refused: {ex}'
        t0 = time.time()
        X.run(S['adir'], S['bd']['B1'], b2, resume=True, **kw)
        TIMES['data_side'] = time.time() - t0
    finally:
        os.chdir(cwd)
        X.WB1_JOBS, X.WB4_JOBS = keep
    c, pr, mt = D.load_data(pre_all + '.npz', 'rehearsal', pre_all + '_pairs.csv', pre_all + '_test4.csv')
    stl = io.open(pre_all + '_status.txt', encoding='utf-8').read().splitlines()
    with np.load(pre_B1 + '.npz') as z:
        same_close = np.array_equal(z['counts'][:, 0], c[:, 0])
    gh = {k: mt.get(f'gate_{k}_sha256') == sha(gates[k]) for k in ('A', 'mark2', 'B1', 'mark3')}
    jb = mt.get('jobs', {}).get(os.path.basename(b2), [])
    step(f'9 [{label}] data side B2 through calcs/dr4_wb4_data.py, interrupted and resumed',
         killed.startswith('Killed') and again.startswith('refused') and stl[0] == 'status: DONE'
         and 'resumes: 1' in stl and same_close and all(gh.values()) and len(jb) > 0,
         f"interruption at 'publish': {killed}, files left {left}; a second call without --resume: "
         f"{scrub(again)[:110]}; --resume: {stl[0]}, {[x for x in stl if x.startswith('resumes')]}; "
         f"{len(pr)} pairs; close bin equal to the B1 file's: {same_close}; meta gate hashes equal to the gate files "
         f"the read and Test 4 check: {gh}; the stand-in pull B2's job records in the meta: {len(jb)} "
         f"(joined from the WB4 record); {TIMES['data_side']:.0f} s for the resumed run")
    return mt


# ---------------------------------------------------------------- 10: the read
def read_steps(label, sdir, T, S, fill, gates, M3p, res, pre_all, mt, W):
    GA = ['--gate-a', gates['A'], '--gate-mark2', gates['mark2']]
    rd = (['read', '--mark3', M3p] + res + ['--data', pre_all + '.npz', '--pairs', pre_all + '_pairs.csv',
                                            '--test4csv', pre_all + '_test4.csv', '--gate-mark3', fill['gate_mark3'],
                                            '--gate-b1', fill['gate_B1'], '--gate-rates', fill['gate_rates']]
          + GA + BASE + [x if x != '20' or i == 0 or SIZES[i - 1] != '--nboot' else str(NBOOT_READ)
                         for i, x in enumerate(SIZES)])
    att0 = att_of(pre_all + '.npz')
    pre_existing = os.path.exists(att0)
    if pre_existing:
        step(f'10 [{label}] read', False, 'a rehearsal read-attempt file of this data file exists before the run')
        return None
    # 10a without the gate of the error rates: refused before the attempt file
    Tn = os.path.join(sdir, 'decide_probe_norates')
    os.makedirs(Tn)
    PROBE_DIRS.append(Tn)
    i_ = rd.index('--gate-rates')
    rcn, txtn, _ = dstep(Tn, rd[:i_] + rd[i_ + 2:])
    att_n = os.path.exists(att0)
    step(f'10a [{label}] read without the gate of the error rates', rcn not in (0, None) and not att_n
         and 'gate-rates' in txtn, f"exit {rcn}; attempt file written: {att_n}; {last_msg(txtn)}")
    if att_n:
        CREATED_ATT.append(att0)
        return None
    # (i) a hard kill once the real sky's T is printed (rehearsal class prints live)
    cmd = [sys.executable, '-X', 'utf8', DECIDE] + rd + ['--rehearsal', '--tmp', T]
    t0 = time.time()
    p = subprocess.Popen(cmd, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                         encoding='utf-8', errors='replace', env=sub_env())
    seen = []
    killed_at = None
    for ln in p.stdout:
        seen.append(ln.rstrip('\n'))
        if ln.startswith('  WORD OF THE TEST'):
            killed_at = time.time() - t0
            p.kill()
            break
    p.wait()
    CREATED_ATT.append(att0)
    before = [x for x in seen if x.startswith('  H0 ') and ' T ' in x][:4]
    al1 = io.open(att0, encoding='utf-8').read().splitlines() if os.path.exists(att0) else []
    step(f'10-i [{label}] read killed (hard) after THE REAL SKY was printed', killed_at is not None
         and os.path.exists(att0) and not os.path.exists(rp(T, 'read.pkl')) and not any(
             x.startswith('failed') for x in al1),
         f"killed at {killed_at if killed_at is None else round(killed_at)} s; lines the console had shown before "
         f"the kill (class rehearsal prints live; class real prints nothing until the end): {len(seen)}, of them "
         f"the real sky's T per unit and direction: {[scrub(x.strip())[:90] for x in before]}; attempt file "
         f"present: {os.path.exists(att0)}, its lines {[x.split(' ')[0] for x in al1]} (a hard kill appends "
         f"nothing); no result file")
    # (ii) again without --resume: refused
    rc2, t2, _ = dstep(T, rd, quiet=True)
    step(f'10-ii [{label}] the same call without --resume', rc2 not in (0, None) and 'resumed only by --resume' in t2,
         f"exit {rc2}; {last_msg(t2)[:160]}")
    # (iii) --resume with a crash injected right after the attempt file
    rc3, t3, _ = dstep(T, rd + ['--resume'], extra_env={'WB1_DECIDE_REHEARSE_CRASH': '1'}, quiet=True)
    al3 = io.open(att0, encoding='utf-8').read().splitlines()
    dumped = [x for x in t3.split('\n') if x.startswith('  H0 ') and ' T ' in x]
    step(f'10-iii [{label}] --resume with a crash injected after the attempt file', rc3 == 1
         and any(x.startswith('resumed') for x in al3) and any(x.startswith('failed') for x in al3)
         and not dumped and not os.path.exists(rp(T, 'read.pkl')),
         f"exit {rc3}; attempt file lines {[x.split(' ')[0] for x in al3]}; failure line "
         f"{[scrub(x)[:120] for x in al3 if x.startswith('failed')]}; T lines in the console dump: {len(dumped)}")
    # (iv) --resume to the end
    rc, txt, dt = dstep(T, rd + ['--resume'])
    TIMES['read'] = dt
    m = re.search(r'BOOTSTRAP: (\d+) stratified resamples \(seed \d+; (\d+) s\)', txt)
    TIMES['read_boot'] = (int(m.group(1)), int(m.group(2))) if m else None
    Rp = rp(T, 'read.pkl')
    R = rl(Rp)
    rtxt = io.open(rp(T, 'read.txt'), encoding='utf-8').read() if os.path.isfile(rp(T, 'read.txt')) else ''
    cl = [x for x in rtxt.split('\n') if 'read-close-as-b1' in x]
    gl = [x for x in rtxt.split('\n') if re.match(r'read-gate-(mark2|B1|mark3)-as-data PASS', x)]
    step(f'10 [{label}] read --resume to the end (consumer of the meta and the gates)', R.get('status') == 'OK'
         and R.get('resumes') == 2 and R.get('pairs_csv_sha256') == mt['pairs_csv_sha256']
         and R.get('test4_csv_sha256') == mt['test4_csv_sha256'] and bool(cl) and 'PASS' in cl[0] and len(gl) == 3,
         f"exit {rc} in {dt:.0f} s; status {R.get('status')}; resumes recorded {R.get('resumes')} "
         f"(lines {[scrub(x)[:40] for x in R.get('resume_lines', [])]}), failure lines {len(R.get('failure_lines', []))}; "
         f"candidate {R.get('candidate')}, letter {R.get('letter')}, outcome {R.get('outcome')}; gate hashes as the "
         f"data side recorded (mark2, B1, mark3): {len(gl)} PASS; close bin as b1: {(cl or ['(none)'])[0].strip()[:60]}")
    boot = R.get('boot') or {}
    t4f = '"t4_clause": false' in rtxt
    anyc = any(R.get(k) for k in ('candidate', 'signed_candidate')) and not R.get('stops')
    # the read runs its bootstrap only when the sky has a candidate letter (and no posterior STOP): then form C, the
    # BOOTSTRAP lines and the resamples' record must be there; without a candidate they must be absent
    bootok = (R.get('boot_form') == 'C' and 'BOOTSTRAP FORM' in rtxt and boot.get('n') == NBOOT_READ) if anyc \
        else ('BOOTSTRAP:' not in rtxt and not boot)
    step(f'10b [{label}] the read under the fast route, t4_clause false', R.get('status') == 'OK' and bootok
         and 'SIDE READING' in rtxt and t4f,
         f"candidate {R.get('candidate')} (with DETECTION and LIMIT alone {R.get('signed_candidate')}): the bootstrap "
         + (f"ran, form {R.get('boot_form')}, {boot.get('need')} of {boot.get('n')} needed, letters held "
            f"{boot.get('ok')}" if anyc else "is not run without a candidate (the program's rule) and is absent")
         + f"; side word {R.get('side_word')}; letter unbound {R.get('letter_unbound')}; the configuration line "
         f"names t4_clause false: {t4f}")
    return Rp, R


# ---------------------------------------------------------------- 11: Test 4
def run_t4(args, extra=None):
    t0 = time.time()
    r = subprocess.run([sys.executable, '-X', 'utf8', T4PROG] + args, cwd=ROOT, capture_output=True, text=True,
                       encoding='utf-8', errors='replace', timeout=STEP_LIMIT, env=sub_env(extra, keep_wb1=True))
    return r, time.time() - t0


def test4_step(label, sdir, fill, mt, W):
    cmd = ['rehearse', '{t4dir}', LETTER, '{data_all}', '{gate_A}', '{gate_mark2}', '{gate_B1}', '{gate_mark3}']
    c = []
    vdir = os.path.join(sdir, 't4_refuse_real')
    os.makedirs(vdir)
    PROBE_DIRS.append(vdir)
    vnpz = os.path.join(vdir, 'variant_real_data_all.npz')
    with np.load(fill['data_all']) as z:
        m2 = json.loads(str(z['meta']))
        m2.update({'class': 'real', 'list': 'q', 'jobs': {'A': [{'job_id': 'stand-in'}]}})
        m2.pop('marker')
        np.savez(vnpz, counts=z['counts'], pairs=z['pairs'], meta=np.array(json.dumps(m2, sort_keys=True)))
    shutil.copyfile(fill['test4_csv'], vnpz[:-4] + '_test4.csv')
    NL = chr(10)
    io.open(vnpz[:-4] + '_status.txt', 'w', encoding='utf-8', newline=NL).write(NL.join([
        'status: DONE', 'class: real', 'list: q', f"list_sha256: {m2['list_sha256']}", 'mode: unblind-B2',
        f'npz_sha256: {W.sha_file(vnpz)}', f"pairs_csv_sha256: {m2['pairs_csv_sha256']}",
        f"test4_csv_sha256: {m2['test4_csv_sha256']}"]) + NL)
    r, _ = run_t4([a.format(**dict(fill, t4dir=vdir, data_all=vnpz)) for a in cmd])
    left = sorted(os.listdir(vdir))
    c.append((f'a real-class data file: exit {r.returncode}, files written besides the inputs: {len(left) - 3}',
              r.returncode == 3 and len(left) == 3))
    gdir = os.path.join(sdir, 't4_refuse_gate')
    os.makedirs(gdir)
    g_nm = os.path.join(gdir, 'rehearsal_gate_B1_nomarker.txt')
    twin(fill['gate_B1'], g_nm, W)
    r, _ = run_t4([a.format(**dict(fill, t4dir=gdir, gate_B1=g_nm)) for a in cmd])
    left = sorted(os.listdir(gdir))
    c.append((f'gate B1 without the rehearsal marker: exit {r.returncode}, files written: {len(left) - 1}',
              r.returncode == 3 and len(left) == 1))
    r, dt = run_t4([a.format(**fill) for a in cmd])
    TIMES['test4'] = dt
    outp = fill['test4_out']
    lines = io.open(outp, encoding='utf-8').read().splitlines() if os.path.exists(outp) else []
    oc = [x for x in lines if x.startswith('outcome:')]
    hs = [x.split(':', 1)[1].strip() for x in lines if x.startswith('test4_csv_sha256:')]
    bx = [x for x in lines if 'box' in x.lower()][:2]
    c.append((f'the rehearsal read: exit {r.returncode} in {dt:.0f} s; outcome {oc}; test4_csv_sha256 equal to the '
              f'meta: {hs == [mt["test4_csv_sha256"]]}; box lines {[scrub(x)[:90] for x in bx]}',
              r.returncode == 0 and len(oc) == 1 and oc[0][len('outcome:'):].strip() in
              ('supporting', 'silent', 'contradicting') and hs == [mt['test4_csv_sha256']]))
    step(f'11 [{label}] Test 4 (calcs/dr4_wb4_test4.py rehearse)', all(ok for _, ok in c),
         '; '.join(t for t, _ in c) + ('' if all(ok for _, ok in c) else f'; {scrub(r.stdout[-300:])} '
                                                                        f'{scrub(r.stderr[-300:])}'))


def cells_step(label, T, Rp, R, fill):
    up = (R.get('candidate') in ('DETECTION', 'SUPPORT') or R.get('signed_candidate') == 'DETECTION') \
        and R.get('outcome') != 'STOP'
    extra, ok_neg = [], True
    if up:
        T1 = os.path.join(T, '..', 'cells_probe_none')
        os.makedirs(T1)
        PROBE_DIRS.append(os.path.abspath(T1))
        rc1, t1, _ = dstep(T1, ['cells', '--read', Rp] + BASE + SIZES, quiet=True)
        extra = [f"without the Test 4 file: exit {rc1} ({last_msg(t1)[:90]})"]
        ok_neg = rc1 not in (0, None)
    rc, txt, _ = dstep(T, ['cells', '--read', Rp, '--test4', fill['test4_out']] + BASE + SIZES)
    Fr = rl(rp(T, 'final.pkl'))
    step(f'12 [{label}] cells', rc == 0 and Fr.get('status') == 'OK' and ok_neg,
         f"candidate {R.get('candidate')}, letter {Fr.get('letter')}, Test 4 beside {Fr.get('test4_beside')}, cell "
         f"{Fr.get('cell')}; upward by cells' own rule: {up}" + ('; ' + '; '.join(extra) if extra else ''))


# ---------------------------------------------------------------- the chain of one sky
def chain(label, sdir, S, fill, gates, pre_B1, pre_all, D, W):
    import dr4_wb4_pull as W2P
    PULL = W2P.P
    T = os.path.join(sdir, 'decide')
    os.makedirs(T)
    cand_id = os.path.join(sdir, 'rehearsal_candidates.csv')
    with io.open(cand_id, 'w', encoding='utf-8', newline='\n') as f:
        f.write(f"# rehearsal candidate list (synthetic); sha256 of sorted 'id1,id2' lines: {S['lsha']}\n"
                "catalogue_row,source_id1,source_id2\n")
        for k, (a, b) in enumerate(zip(S['i1'], S['i2'])):
            f.write(f"{k},{a},{b}\n")
    manA, _ = PULL.verify_manifest(S['adir'])
    man1, _ = PULL.verify_manifest(S['bd']['B1'])
    S['manA'], S['man1'] = manA, man1
    # 5 the stand-in mark-2 gate (WB1's form; WB2 runs no mark 2) and the data side of the close pairs
    io.open(gates['mark2'], 'x', encoding='utf-8', newline='\n').write('\n'.join([
        'kind: mark2', W.MARK, f'list: {LETTER}', f'list_sha256: {S["lsha"]}', f'manifest_sha256: {manA}',
        'result_sha256: ' + hashlib.sha256(b'stand-in mark 2 (WB2 runs none)').hexdigest(),
        'stand-in of the WB2 chain rehearsal: WB2 runs no mark 2; the close pairs record the mark-2 gate of WB1',
        'PASS']) + '\n')
    D.unblind('unblind-B1', S['adir'], S['bd']['B1'], None, S['rows'], S['i1'], S['i2'], 'rehearsal-synthetic',
              S['lsha'], S['cat'], gates, pre_B1, rehearse=True, letter=LETTER)
    c, pr, mtB = D.load_data(pre_B1 + '.npz', 'rehearsal', pre_B1 + '_pairs.csv')
    st = io.open(pre_B1 + '_status.txt', encoding='utf-8').readline().strip()
    step(f'5 [{label}] stand-in mark-2 gate and the data side of the close pairs', c[:, 1:].sum() == 0
         and st == 'status: DONE' and mtB['gate_mark2_sha256'] == sha(gates['mark2']),
         f"{len(pr)} close pairs; {st}; the meta records the mark-2 gate: True")
    GA = ['--gate-a', gates['A'], '--gate-mark2', gates['mark2']]
    # 7 the close-pair step
    rc, txt, dt = dstep(T, ['b1', '--data', pre_B1 + '.npz', '--pairs', pre_B1 + '_pairs.csv', '--units', 'all',
                            '--gate-b1', fill['gate_B1']] + GA + BASE + SIZES)
    TIMES['b1'] = dt
    B1all = rp(T, 'b1_all.pkl')
    B1y = rl(B1all)
    gl = io.open(fill['gate_B1'], encoding='utf-8').read().splitlines() if os.path.isfile(fill['gate_B1']) else []
    g_ok = bool(gl) and PULL.gate_ok(fill['gate_B1'], S['lsha'], man1, kind='B1', rehearsal=True)[0]
    step(f'7 [{label}] b1 and gate B1 (consumer: the pull module gate_ok, as redirected)', B1y.get('verdict') == 'PASS'
         and g_ok and W.MARK in gl and 'test: WB4' in gl and f'list: {LETTER}' in gl,
         f"exit {rc}; b1 {B1y.get('verdict')}; gate B1 by gate_ok (kind B1, list hash, pull B1's manifest): {g_ok}; "
         f"marker {W.MARK in gl}; test: WB4 {'test: WB4' in gl}; box line {[x[:60] for x in gl if 'box' in x][:1]}"
         + ('' if B1y.get('verdict') == 'PASS' else f"; {last_msg(txt)}"))
    if B1y.get('verdict') != 'PASS' or not g_ok:
        return None
    # 8b the error rates: one sky per truth, then the combine
    rr = dsteps(T, [['rates', w, '0', '1', '--b1', B1all] + BASE + SIZES for w in TRUTHS15])
    TIMES['rates_parts'] = [x[2] for x in rr]
    wk = [x for x in os.listdir(T) if x.startswith('dr4_wb4_decide_rehearsal_rates_work_')]
    parts = sorted(os.listdir(os.path.join(T, wk[0]))) if len(wk) == 1 else []
    psha = {rl(os.path.join(T, wk[0], p_)).get('b1_sha256') for p_ in parts} if parts else set()
    rcc, txtc, _ = dstep(T, ['rates', 'combine', '--candidates', cand_id, '--gate-rates', fill['gate_rates'], '--b1',
                             B1all] + GA + BASE + SIZES)
    said = [x.strip() for x in txtc.split('\n') if 'GATE OF THE ERROR RATES' in x]
    blocks = [k for k in ('REPORTED ONLY (A2', 'REPORTED ONLY (A3', 'VERDICT OF THE WIDTH TRUTHS') if k in txtc]
    # WB4: no eccentricity truth runs; the blocks the copy must print are A3 and the width verdict (A2 reported)
    need_blocks = ('REPORTED ONLY (A3', 'VERDICT OF THE WIDTH TRUTHS')
    no_gate = not os.path.exists(fill['gate_rates'])
    step(f'8b [{label}] error rates: one sky of each of the {len(TRUTHS15)} truths of WB4 mode, then the combine',
         all(x[0] == 0 for x in rr) and len(parts) == len(TRUTHS15) and psha == {sha(B1all)} and no_gate
         and bool(said) and all(k in blocks for k in need_blocks),
         f"truths {TRUTHS15}; parts exit 0: {sum(x[0] == 0 for x in rr)} of {len(TRUTHS15)} ({min(TIMES['rates_parts']):.0f}-"
         f"{max(TIMES['rates_parts']):.0f} s each, {NPAR} side by side); part files {len(parts)}, each naming the b1 "
         f"result: {psha == {sha(B1all)}}; combine exit {rcc}: {(said or ['(no gate line)'])[0][:130]}; blocks "
         f"printed {blocks}; no gate written on incomplete truths: {no_gate}")
    if not no_gate:
        return None
    lines = gate_lines_wb2('rates', W, S['lsha'], manA, hashlib.sha256(b'synthetic input 4b').hexdigest(),
                           'synthetic input 4b (the WB4 chain rehearsal): the combine writes this gate only on '
                           'complete truths')
    io.open(fill['gate_rates'], 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')
    # 8 power mark 3
    rs = ('n', '0', '1')           # the units the stand-in sets declare (f aliased, h real)

    def m3(extra):
        a = [['mark3', 'ref', '674', r_, d_, '--b1', B1all] + extra + BASE + SIZES for r_ in rs for d_ in '01']
        r1 = dsteps(T, a)
        b = [['mark3', 'reach', '674', r_, d_, '--b1', B1all] + extra + BASE + SIZES for r_ in rs for d_ in '01']
        r2 = dsteps(T, b)
        r3 = dstep(T, ['mark3', 'combine', '--b1', B1all, '--gate-mark3', fill['gate_mark3']] + extra + BASE + SIZES)
        return r1, r2, r3
    t0 = time.time()
    r1, r2, r3 = m3([])
    TIMES['mark3'] = time.time() - t0
    TIMES['m3_refrate'] = [float(m.group(1))/float(m.group(2)) for x in r1 for m in
                           re.finditer(r'(\d+) reference skies in (\d+) s', x[1]) if float(m.group(2)) > 0]
    M3p = rp(T, 'mark3.pkl')
    M3 = rl(M3p)
    res = []
    rep = ''
    if M3.get('verdict') == 'NEAR':
        m3(['--repeat'])
        dstep(T, ['resolve', 'mark3', '--gate-mark3', fill['gate_mark3']] + BASE + SIZES)
        Rv = rl(rp(T, 'mark3_resolved.pkl'))
        rep = f"; NEAR: repeat and resolve run, resolved {Rv.get('verdict')}"
        if os.path.isfile(fill['gate_mark3']):
            res = ['--resolved', rp(T, 'mark3_resolved.pkl')]
    synth3 = ''
    if M3.get('status') != 'OK':
        step(f'8 [{label}] mark 3', False, f"no mark-3 result with status OK ({M3.get('status')})")
        return None
    if not os.path.isfile(fill['gate_mark3']):
        M3p = rp(T, 'mark3_synthetic_pass.pkl')
        with open(M3p, 'wb') as f:
            pickle.dump(dict(M3, verdict='PASS', synthetic='verdict set to PASS by the rehearsal (synthetic input 3)'), f)
        io.open(fill['gate_mark3'], 'w', encoding='utf-8', newline='\n').write('\n'.join(gate_lines_wb2(
            'mark3', W, M3.get('list_sha256'), M3['meta'].get('manifest_B1'), sha(M3p), 'synthetic input 3')) + '\n')
        res = []
        synth3 = f"; at the rehearsal sizes mark 3 {M3.get('verdict')}: SYNTHETIC INPUT 3 (a PASS copy and its gate)"
    glm = io.open(fill['gate_mark3'], encoding='utf-8').read().splitlines()
    g3 = PULL.gate_ok(fill['gate_mark3'], S['lsha'], man1, kind='mark3', rehearsal=True)[0]
    step(f'8 [{label}] power mark 3 and its gate', all(x[0] == 0 for x in r1 + r2) and g3 and W.MARK in glm
         and 'test: WB4' in glm and M3.get('b1_close_sha256') == B1y.get('b1_close_sha256'),
         f"ref/reach {len(r1) + len(r2)} processes exit 0: {all(x[0] == 0 for x in r1 + r2)}; combine exit {r3[0]}; "
         f"mark 3 {M3.get('verdict')}{rep}{synth3}; gate by gate_ok (kind mark3, pull B1's manifest): {g3}; mark 3 "
         f"names b1's close bin: {M3.get('b1_close_sha256') == B1y.get('b1_close_sha256')}; {TIMES['mark3']:.0f} s")
    if not g3:
        return None
    # 8c the pull hand-over, 9 the data side
    b2, pullroot, jobs = pull_handover(label, sdir, S, gates, fill, cand_id, W)
    if not b2:
        return None
    mt = data_side(label, S, gates, pre_all, pre_B1, b2, pullroot, jobs, D, W)
    # 10 the read
    out = read_steps(label, sdir, T, S, fill, gates, M3p, res, pre_all, mt, W)
    if out is None:
        return None
    Rp, R = out
    test4_step(label, sdir, fill, mt, W)
    cells_step(label, T, Rp, R, fill)
    return R


def times_block():
    P('')
    P(f'TIMES MEASURED IN THIS REHEARSAL (stand-in tables {LETTER}, 1 weight, H0 67.4 only, units rho n, 0, 1; '
      f'20 reference skies a side; {NBOOT_READ} bootstrap resamples in the read):')
    for k, v in TIMES.items():
        P(f'  {k}: {v if not isinstance(v, float) else round(v, 1)}')


def _main_body(tmp):
    import dr4_wb1_chain_rehearsal as W1C            # its helpers, unchanged
    rel_tmp, tmp = tmp, os.path.abspath(tmp)       # absolute: steps 8c and 9 change the working directory
    os.makedirs(tmp, exist_ok=False)
    for x in (tmp, rel_tmp, os.path.relpath(os.path.abspath(tmp), ROOT)):
        SCRUB.extend([x, x.replace(os.sep, '/'), x.replace('/', os.sep), x.replace(os.sep, '\\\\')])
    SCRUB.sort(key=len, reverse=True)
    W1C.SCRUB[:] = SCRUB
    for k in [k for k in os.environ if k.startswith(('WB1R_', 'WB2', 'WB3', 'WB4', 'T3', 'S4QG'))]:
        os.environ.pop(k)
    os.environ.update(WB1_SAMPLE='cand', WB1_LIST='v4')
    cfgp = os.path.join(tmp, 'rehearsal_cfg.json')
    io.open(cfgp, 'w', encoding='utf-8', newline='\n').write(json.dumps(TEST_CFG) + '\n')
    ENV['WB4_CFG'] = cfgp
    P(f"dr4_wb4_chain_rehearsal, {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}; rehearsal class, letter "
      f"{LETTER}, mock pairs; no network; test configuration (WB4_CFG, SHA-256 {sha(cfgp)}): {json.dumps(TEST_CFG)}")
    TRUTHS15[:] = truths_of_decide()
    P(f"error-rate truths of the gate of the decision program in WB4 mode (RATES_GATE + RATES_ECC2): {TRUTHS15}")
    P('programs at the start (SHA-256): ' + '; '.join(
        f"{p_} {sha(os.path.join(ROOT, p_))}" for p_ in (
            'calcs/dr4_wb4_chain_rehearsal.py', DECIDE, T4PROG, 'calcs/dr4_wb4_data.py', 'calcs/dr4_wb4_pull.py',
            'calcs/dr4_wb1_data.py', 'calcs/dr4_wb1_pull.py', 'calcs/dr4_wb1_real.py',
            'calcs/dr4_wb1_chain_rehearsal.py', 'calcs/dr4_wb4_cfg.json')))
    guards_step()
    import dr4_wb4_pull                               # noqa: F401  (redirects the pull module in this process)
    import dr4_wb1_data as D
    import dr4_wb1_real as W
    import dr4_wb4_data as X
    X.install_jobs()
    rng = np.random.default_rng(W1C.MOCK_SEED)
    skies = {'law': ((1, 'law', 'asdr4'),), 'both': ((1, 'law', 'asdr4'), (0, 'Newton', 'asdr4')),
             'Newton': ((0, 'Newton', 'asdr4'),)}[os.environ.get('CHAIN_SKIES', 'both')]
    for ai, label, kind in skies:
        P(f'--- sky {label}')
        sdir = os.path.join(tmp, f'sky_{label}')
        os.makedirs(sdir)
        dd, cq, node = draw_sky(ai, rng, sdir)
        S = W1C.synth_pulls(sdir, dd, rng)
        S['s_kau'] = np.asarray(dd['s_kau'], dtype=np.float64)*1e3/1e3     # as synth_pulls computes it
        gate_A = os.path.join(sdir, 'rehearsal_gate_A.txt')
        LA = D.gate_A_lines(S['adir'], S['rows'], S['i1'], S['i2'], 'rehearsal-synthetic', S['lsha'], S['cat'],
                            rehearse=True, letter=LETTER)
        D.write_gate(gate_A, LA)
        okA, whyA = W.gate_status(S['adir'], gate_A, rehearse=True, list_sha=S['lsha'])
        step(f'4 [{label}] synthetic sky, pulls A / B1, gate A', LA[-1] == 'PASS' and okA,
             f"{len(dd['q'])} pairs, per stratum and bin the stored counts of the {LETTER} tables; truth: {scrub(node)[:200]}; "
             f"gate A {LA[-1]}; consumer gate_status: {okA or whyA}")
        pre_B1 = os.path.join(sdir, 'rehearsal_data_B1')
        pre_all = os.path.join(sdir, 'rehearsal_data_all')
        fill = dict(data_all=pre_all + '.npz', pairs_all=pre_all + '_pairs.csv', test4_csv=pre_all + '_test4.csv',
                    gate_B1=os.path.join(sdir, 'rehearsal_gate_B1.txt'),
                    gate_mark3=os.path.join(sdir, 'rehearsal_gate_mark3.txt'),
                    gate_rates=os.path.join(sdir, 'rehearsal_gate_rates.txt'), gate_A=gate_A,
                    gate_mark2=os.path.join(sdir, 'rehearsal_gate_mark2.txt'), t4dir=os.path.join(sdir, 't4'),
                    test4_out=os.path.join(sdir, 't4', f'dr4_wb1_test4_rehearsal_read_{LETTER}.txt'))
        os.makedirs(fill['t4dir'])
        gates = dict(A=gate_A, mark2=fill['gate_mark2'], B1=fill['gate_B1'], mark3=fill['gate_mark3'])
        try:
            chain(label, sdir, S, fill, gates, pre_B1, pre_all, D, W)
        except (Exception, SystemExit) as ex:
            import traceback
            step(f'[{label}] stopped', False, f'{type(ex).__name__}: {scrub(ex)[:300]} '
                 f'{scrub(traceback.format_exc().splitlines()[-3:])[:300]}')
    times_block()


def main(tmp, out=OUT):
    os.chdir(ROOT)
    assert not os.path.exists(out), f'{out} exists'
    import dr4_wb1_chain_rehearsal as W1C
    real_names = ('data/dr4_wb4_gate_B1.txt', 'data/dr4_wb4_gate_mark3.txt', 'data/dr4_wb4_gate_rates.txt',
                  'data/dr4_wb4_jobs.jsonl', 'data/dr4_wb4_data_all.npz', 'data/dr4_wb3_gate_rates.txt',
                  'data/dr4_wb3_jobs.jsonl', 'data/dr4_wb3_data_all.npz', 'data/dr4_wb2_gate_mark3.txt',
                  'data/dr4_wb2_gate_rates.txt', 'data/dr4_wb2_jobs.jsonl', 'data/dr4_wb2_data_all.npz')
    before_real = {p_: os.path.exists(p_) for p_ in real_names}
    before = set(os.listdir('data'))
    listing0 = watched()
    git0 = subprocess.run(['git', 'status', '--short', '--untracked-files=no'], capture_output=True, text=True).stdout
    t_all = time.time()
    progs = ('calcs/dr4_wb4_chain_rehearsal.py', DECIDE, T4PROG, 'calcs/dr4_wb4_data.py', 'calcs/dr4_wb4_pull.py',
             'calcs/dr4_wb1_data.py', 'calcs/dr4_wb1_pull.py', 'calcs/dr4_wb1_real.py', 'calcs/dr4_wb1_power_full.py')
    h0 = {p_: sha(p_) for p_ in progs}
    try:
        _main_body(tmp)
    except BaseException as ex:
        step('the run', False, f'stopped half-way: {type(ex).__name__}: {scrub(ex)}')
    finally:
        os.chdir(ROOT)
        for d_ in PROBE_DIRS:
            if os.path.isdir(d_):
                shutil.rmtree(d_)
        real_left = W1C.real_class_files(tmp) if os.path.isdir(tmp) else []
        step('last: no real-class file of this run is left in the scratch directory', not real_left,
             f"probe directories removed: {len(PROBE_DIRS)}; real-class files found: {real_left or 'none'}")
        gone = []
        for f in sorted(set(CREATED_ATT)):
            if os.path.isfile(f):
                os.remove(f)
                gone.append(os.path.basename(f)[:60])
        new = sorted(x for x in set(os.listdir('data')) - before if 'rehearsal' in x
                     and not x.startswith(('dr4_wb2_decide_rehearsal_rehearse_', 'dr4_wb3_decide_rehearsal_rehearse_',
                                           'dr4_wb4_decide_rehearsal_rehearse_', 'dr4_wb3id_', 'dr4_wb4id_')))
        listing1 = watched()
        changed = sorted(x for x in set(listing0) | set(listing1) if listing0.get(x) != listing1.get(x))
        after_real = {p_: os.path.exists(p_) for p_ in real_names}
        git1 = subprocess.run(['git', 'status', '--short', '--untracked-files=no'], capture_output=True,
                              text=True).stdout
        step('last: data/ and the tracked files after the run', not new and not changed and before_real == after_real
             and not any(after_real.values()) and git0 == git1,
             f"rehearsal read-attempt files created and removed: {len(gone)}; new rehearsal names in data/: {new or 'none'}; data/dr4_wb1_*, data/dr4_wb2_*, data/dr4_wb3_* and WB4's real-class names added, removed or changed: "
             f"{changed or 'none'}; the real WB4 gates, job record and data file (and WB3's, WB2's) absent before and after: "
             f"{not any(before_real.values()) and not any(after_real.values())}; git status of tracked files "
             f"unchanged: {git0 == git1}")
        h1 = {p_: sha(p_) for p_ in progs}
        step('last: every program unchanged during the run', h0 == h1,
             f"changed: {[p_ for p_ in progs if h0[p_] != h1[p_]] or 'none'}")
        nf = sum(1 for _, ok in RES if ok is False)
        no = sum(1 for _, ok in RES if ok is None)
        P(f"\n{len(RES)} steps: {len(RES) - nf - no} PASS, {nf} FAIL, {no} OPEN; wall clock {time.time() - t_all:.0f} s")
        io.open(out, 'x', encoding='utf-8', newline='\n').write('\n'.join(L_) + '\n')
        print(f"written {out}")


if __name__ == '__main__':
    a = sys.argv[1:]
    if len(a) in (1, 2):
        main(*a)
    else:
        raise SystemExit(__doc__)
