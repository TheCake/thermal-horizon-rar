"""WB1: the checks of the builder on real errors and of the real data side
(PREREG-DR4-WB1.md, Sections 2, 4 and 9; pass marks written in this script before its
first run). No fit, no graphics card, no network; no
velocity of a candidate pair is read (the stand-ins of pull A hold errors and
EDR3 ruwe only; the development set's DR4 rows are Test 3's). Every gate and
pull directory a check writes is a REHEARSAL: it lies in the scratch
directory, carries the rehearsal marker (dr4_wb1_real.MARK) and a `match:`
line that no real mode accepts, and nothing is written to data/ except this
file's output.

Usage (repository root):
  py -X utf8 calcs/dr4_wb1_real_checks.py all <scratch dir> [<output>]
      -> data/dr4_wb1_real_checks.txt or <output> (refuses to overwrite)
  py -X utf8 calcs/dr4_wb1_real_checks.py dump <wrapper module> <out.json>
      one dump of the h configuration (environment of H_ENV under the
      caller's WB1_*/WB1R_* variables); writes <out.json> and <out.json>.src
      (the transformed source); with env WB1_OLDDIR the dr4_wb1_run.py /
      dr4_wb1_model.py of that directory are used
  py -X utf8 calcs/dr4_wb1_real_checks.py cmp <a.json> <b.json>
      prints every key that differs (the source hash included)
  py -X utf8 calcs/dr4_wb1_real_checks.py c16 <scratch dir>
      check C16 alone (the queue on stand-in trees); refuses while a fit of
      calcs/dr4_wb1_real_run.py lives on the machine (in `all`, C16 is then
      reported NOT RUN, a failure)
  py -X utf8 calcs/dr4_wb1_real_checks.py standin-k
      the stand-in pull A of the rehearsal set k (rulings Q) and its
      rehearsal gate: data/dr4_wb1_k_pullA, data/dr4_wb1_k_gate_A.txt (the one
      command of this file that writes to data/ besides the output; forecast
      errors and EDR3 ruwe only, no motion); refuses if either exists
"""
import csv
import hashlib
import importlib
import io
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
if os.environ.get('WB1_OLDDIR'):
    sys.path.insert(0, os.environ['WB1_OLDDIR'])
OUT = 'data/dr4_wb1_real_checks.txt'
S9I = 'calcs/stage9i_finealpha.py'
H_ENV = dict(T3MODE='two', T3_PHASE='1', T3_TOBS='5.28', T3_DT='1.43',
             T3_RHO='nested', T3_FPMSEL='3.0', T3_SIGO='table',
             T3_ETAWR='1.05,0.15', T3_CELLS='31:BE', T3_TAG='wb1chk',
             WB1_NODES='0,0.8,1', WB1_SAMPLE='cand', WB1_STANDIN='a',
             WB1_DEPTH='dev', WB1_FCOMP='fine', WB1_FPMX='4.2,6.0,8.4',
             WB1_FPMLOW='0.9', WB1_TABLE='data/efe_boost_be_h674.npy',
             WB1_LIST='v4')
INTEGRATOR = ("exec(src.split('# ---------- validation')[0], ns)\n"
              "run = ns['run']\n")
STOP_AT = "def lse_cells(T, axes, ncells):\n"
L_, RES = [], []
SCRUB = []          # local paths replaced in every printed line


def scrub(s):
    s = str(s)
    for x in SCRUB:
        s = s.replace(x, '<scratch>')
    home = os.path.expanduser('~')
    for x in (home, home.replace(os.sep, '/')):
        s = s.replace(x, '<home>')
    return s


def P(s=''):
    s = scrub(s)
    print(s, flush=True)
    L_.append(s)


def chk(name, ok, detail=''):
    RES.append((name, bool(ok)))
    P(f"{name} {'PASS' if ok else 'FAIL'}: {detail}")


def _sha(a):
    a = np.ascontiguousarray(a)
    return hashlib.sha256(a.dtype.str.encode() + str(a.shape).encode()
                          + a.tobytes()).hexdigest()


def dump(wrapper, out):
    """in its own process: the transformed 9I up to the first model
    function (integrator not loaded; the fit script writes nothing before
    that point), then the kernel inputs of population 31 at every node"""
    os.chdir(ROOT)
    R = importlib.import_module(wrapper)
    src, fpmx = R.build(S9I, False)
    io.open(out + '.src', 'w', encoding='utf-8', newline='\n').write(src)
    assert src.count(INTEGRATOR) == 1 and src.count(STOP_AT) == 1
    src = src.replace(INTEGRATOR, "run = None  # dry: no integrator\n")
    src = src.replace(STOP_AT, "raise SystemExit('dry stop')\n" + STOP_AT)
    os.environ['T3_FPMX'] = fpmx
    g = {'__name__': '__wb1dry__', '__file__': S9I}
    try:
        exec(compile(src, S9I, 'exec'), g)
    except SystemExit as ex:
        assert str(ex) == 'dry stop', ex
    H = {'source': _sha(np.frombuffer(io.open(out + '.src', encoding='utf-8')
                                      .read().encode('utf-8'), dtype=np.uint8)),
         'T3_FPMX': fpmx}
    for nm in ('ok', 's_d', 'Mtot_d', 'sig_ok', 'vt_d', 'gam_d', 'ruwe',
               'LNY_U', 'TAB_B', 'A_FINE', 'LNPI', 'FPM_G9', 'FCOMP_GRID'):
        H[nm] = _sha(np.asarray(g[nm]))
    for q in range(4):
        H[f'QMASKS[{q}]'] = _sha(g['QMASKS'][q])
        for b in range(4):
            for k, nm in ((1, 'PLs'), (2, 'UB'), (3, 'FB')):
                H[f'STRATA[{q}].{nm}[{b}]'] = _sha(g['STRATA'][q][k][b])
            H[f'STRATA_O[{q}][{b}]'] = _sha(g['STRATA_O'][q][b])
    dq = sys.modules['stage4qg_depth']
    for nm in ('q', 'cpsi', 'spsi', 's_d', 'sig_ok'):
        H[f'depth.{nm}'] = _sha(dq.STATE[nm])
    pf = g['build_pop'](31)
    for k, v in pf.items():
        if k == 'comp':
            for c in (1, 2):
                for kk, vv in v[c].items():
                    H[f'pop.comp{c}.{kk}'] = _sha(vv)
        elif k == 'pick':
            for b, vv in enumerate(v):
                H[f'pop.pick[{b}]'] = _sha(vv)
        else:
            H[f'pop.{k}'] = _sha(v)
    e_f = g['e_of_x'](pf, 1.05, 0.15)
    H['kernel e'] = _sha(e_f)
    for al in g['A_FINE']:
        tab_a = 1.0 + al*(g['TAB_B'] - 1.0)
        vp = g['vp_c'](pf, e_f, tab_a)
        H[f'kernel tab a={al}'] = _sha(tab_a)
        H[f'kernel vp a={al}'] = _sha(vp)
        H[f'kernel uph a={al}'] = _sha(g['_s4qk_uph'](pf, e_f, tab_a, al, vp,
                                                       'BE', 31))
    H['n_kept'] = int(np.asarray(g['ok']).sum())
    H['grid FPM_G9'] = [float(x) for x in g['FPM_G9']]
    H['grid WS2_GRID'] = [float(x) for x in g['WS2_GRID']]
    H['grid KW_GRID'] = [float(x) for x in g['KW_GRID']]
    if os.environ.get('WB1CHK_BLOCK') == '1':
        block_small(g, pf, out)
    json.dump(H, io.open(out, 'w', encoding='utf-8'), indent=0)


def block_small(g, pf, out):
    """the fit script's own model function eval_block_two (as built, with its
    grids FPM_G9 and KW_GRID) at a small size: stratum 0, two separation bins
    of 600 members each, the first two nodes of f_c, of the flyby share, of
    SQ and of the second width, on a synthetic projection drawn from a fixed
    seed (not the integrator's: the restriction property of the grids does not
    depend on the orbits). Writes the cells and the per-bin log-probabilities."""
    rng = np.random.default_rng(20261218)
    n = len(pf['M_s'])
    smag = np.full(n, 1e9)                      # outside every separation bin
    for b, k in ((0, 0), (2, 1)):
        lo, hi = g['SBINS'][b]
        sl = slice(600*k, 600*(k + 1))
        smag[sl] = 1e3*np.exp(rng.uniform(np.log(lo), np.log(hi), 600))
    vc = 2*np.pi*np.sqrt(pf['M_s']/smag)
    vpar = rng.normal(0.0, 0.6, n)*vc
    vper = rng.normal(0.0, 0.6, n)*vc
    zlos = rng.normal(0.0, 1.0, n)*smag         # the depth term's line-of-sight separation
    for nm in ('FCOMP_GRID', 'FFLY_GRID', 'WS2_GRID'):
        g[nm] = g[nm][:2]
    sq = g['SQ_GRID'][:2]
    S, SO = g['STRATA'][0], g['STRATA_O'][0]
    lpp = np.full((2, len(g['FFLY_GRID']), len(g['FPM_G9']), len(g['KW_GRID']), 2, 2,
                   len(g['SBINS']), g['NV'], g['NG']), np.nan)
    o = g['eval_block_two'](pf, (smag, vpar, vper, zlos), S[0], S[1], SO, S[2], S[3],
                            g['FPM_G9'], sq, g['_t3_fs'](0), lpp=lpp)
    np.save(out + '.blk_out.npy', o)
    np.save(out + '.blk_lpp.npy', lpp)


def run_dump(wrapper, out, extra, label=''):
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(('T3', 'WB1_', 'WB1R_', 'S4QG'))}
    env.update(H_ENV)
    env.update(extra)
    t0 = time.time()
    r = subprocess.run([sys.executable, '-X', 'utf8', __file__, 'dump',
                        wrapper, out], env=env, capture_output=True,
                       text=True, cwd=ROOT)
    assert r.returncode == 0, r.stderr[-2000:]
    P(f"  dump through {wrapper} ({label or 'the committed configuration'}): "
      f"{time.time() - t0:.0f} s")
    return json.load(io.open(out, encoding='utf-8'))


def compare(A, B, skip=('source',)):
    keys = sorted(set(A) | set(B))
    diff = [k for k in keys if k not in skip and A.get(k) != B.get(k)]
    return diff, len([k for k in keys if k not in skip])


def lost_plan(s_kau):
    """per separation bin, the first three pairs of the list in the bin:
    no counterpart for star 1, a missing ruwe of star 2, the 1e20 fill as
    pmra_error of star 1"""
    import dr4_wb1_real as W
    sb = W.sbin_of(s_kau)
    plan = {}
    for k in range(4):
        idx = np.nonzero(sb == k)[0][:3]
        plan[int(idx[0])] = 'nocp'
        plan[int(idx[1])] = 'ruwe'
        plan[int(idx[2])] = 'err'
    return plan


def make_standin(tmp, name, d, lost=False, f32=False, letter=None, gate=None):
    """a REHEARSAL stand-in pull A of the v4 candidates (errors = forecast
    errors, float64 or float32 as the pull writes them; ruwe = the
    catalogue's EDR3 ruwe, float32), kept_pairs.csv by the pull script's own
    kept_pairs(), MANIFEST.sha256, and a rehearsal gate in tmp (or at `gate`)
    whose line `list:` names the stand-in table set `letter` (default f).
    No motion."""
    os.environ.update(WB1_SAMPLE='cand', WB1_LIST='v4')
    import dr4_wb1_model as M
    import dr4_wb1_pull as PULL
    import dr4_wb1_data as D
    from astropy.table import Table
    rows, i1, i2 = M.read_candidates()
    fac = M.forecast_factors(d)
    n = len(rows)
    adir = os.path.join(tmp, name)
    os.makedirs(adir)
    star = np.arange(2*n)
    sid = np.empty(2*n, dtype=np.int64)
    sid[0::2], sid[1::2] = i1, i2
    cols = {'pair': star//2, 'star': star, 'edr3_source_id': sid,
            'source_id': sid}
    for nm in ('pmra_error', 'pmdec_error'):
        a = np.empty(2*n)
        a[0::2] = d[nm + '1'][rows]*fac[nm + '1'][rows]
        a[1::2] = d[nm + '2'][rows]*fac[nm + '2'][rows]
        cols[nm] = a.astype(np.float32) if f32 else a
    ru = np.empty(2*n, dtype=np.asarray(d['ruwe1']).dtype)
    ru[0::2], ru[1::2] = d['ruwe1'][rows], d['ruwe2'][rows]
    cols['ruwe'] = ru
    cols['astrometric_gof_al'] = np.zeros(2*n)
    s_kau = np.asarray(d['sep_AU'], dtype=np.float64)[rows]/1e3
    cp = np.arange(2*n, dtype=np.int64)
    plan = lost_plan(s_kau) if lost else {}
    for p_, how in plan.items():
        if how == 'nocp':
            cp[2*p_] = -1
        elif how == 'ruwe':
            cols['ruwe'][2*p_ + 1] = np.nan
        else:
            cols['pmra_error'][2*p_] = 1e20
    t = Table(cols)
    t.write(os.path.join(adir, 'pullA.vot'), format='votable')
    with io.open(os.path.join(adir, 'counterparts.csv'), 'w',
                 encoding='utf-8', newline='\n') as f:
        f.write('pair,star,edr3_source_id,source_id,reason\n')
        for k in range(2*n):
            f.write(f"{k//2},{k},{sid[k]},{sid[k] if cp[k] >= 0 else -1},\n")
    io.open(os.path.join(adir, 'list.txt'), 'w', encoding='utf-8',
            newline='\n').write(f"list: v4\nlist_sha256: {M.CAND_SHA}\n"
                                f"match: STAND-IN (checks only)\n")
    D.write_kept(adir, t, cp, PULL.ids_upload(i1, i2), s_kau)
    PULL.write_manifest(adir)
    LA = D.gate_A_lines(adir, rows, i1, i2, 'v4', M.CAND_SHA, d,
                        rehearse=True, letter=letter)
    gate = gate or os.path.join(tmp, f'gate_A_{name}.txt')
    D.write_gate(gate, LA)
    return adir, gate, LA, plan, cols, rows


def fits_alive_count():
    """processes whose command line holds dr4_wb1_real_run.py (as the queue's
    process test looks); -1 if the list cannot be read"""
    r_ = subprocess.run(['powershell.exe', '-NoProfile', '-NonInteractive', '-Command',
                         "$p = 'dr4_wb1_real' + '_run.py'; $o = [StringComparison]::OrdinalIgnoreCase; "
                         "@(Get-CimInstance Win32_Process | Where-Object { $_.CommandLine -and "
                         "$_.CommandLine.IndexOf($p, $o) -ge 0 }).Count"],
                        capture_output=True, text=True)
    try:
        return int(r_.stdout.strip())
    except ValueError:
        return -1


def check_c16(tmp, W):
    # C16: the real queue's recovery and its lock, on stand-in trees in tmp
    # (the queue script and its state helper as they are; stand-ins of the
    # wrapper, of the builder module and of data/; no fit; never the
    # repository's data/)
    import re
    qsrc = io.open(os.path.join(ROOT, 'calcs', 'dr4_wb1_real_queue.py'), encoding='utf-8').read()
    o_ = '    return std, std + (4, 20, 6)'
    assert qsrc.count(o_) == 1
    STUB = r"""import os, sys, time
import numpy as np
sys.path.insert(0, 'calcs')
import dr4_wb1_real_queue as Q
tag, pop = os.environ['T3_TAG'], os.environ['T3_CELLS'].split(':')[0]
mode = open('stub_mode.txt').read().strip()
std, lpp = Q.shapes_from_env()
txt, tab, lp = Q.files_of(tag, pop, 'data')
open('stub_pid.txt', 'w').write(str(os.getpid()))
np.savez(tab, STD=np.zeros(std))
if mode == 'sleep':
    time.sleep(300)
if mode == 'fail':
    sys.exit(1)
if mode == 'gatesdie':
    print('GATES FAILED (G9I-0 FAIL, G9I-1 PASS, G9I-2 PASS, G9I-3 PASS) - STOP; DO NOT QUOTE; verdict WITHHELD', flush=True)
    sys.exit(1)
np.save(lp, np.zeros(lpp))
if mode == 'crash':
    print('Traceback (most recent call last):', flush=True)
    print('    P("GATES FAILED (G9I-0 " + (PASS if g0_ok else FAIL)', flush=True)
    print('MemoryError', flush=True)
    sys.exit(1)
open(txt, 'w').write('stand-in fit' + ('\nGATES FAILED (G9I-0 FAIL, G9I-1 PASS, G9I-2 PASS, G9I-3 PASS) - STOP; DO NOT QUOTE; verdict WITHHELD' if mode == 'gates' else '') + '\n')
"""

    def make_tree(name):
        t_ = os.path.join(tmp, name)
        for sub in ('calcs', 'data'):
            os.makedirs(os.path.join(t_, sub))
        shutil.copyfile(os.path.join(ROOT, 'calcs', 'dr4_wb1_real.sh'),
                        os.path.join(t_, 'calcs', 'dr4_wb1_real.sh'))
        # the state helper as it is but for its shapes, made tiny so that the
        # stand-in fits write kilobytes, not 0.85 GB (the shape test itself is C9)
        io.open(os.path.join(t_, 'calcs', 'dr4_wb1_real_queue.py'), 'w', encoding='utf-8',
                newline='').write(qsrc.replace(o_, '    return (2, 3), (2, 3, 4)'))
        io.open(os.path.join(t_, 'calcs', 'dr4_wb1_real.py'), 'w', encoding='utf-8',
                newline='\n').write(
            "import os\nGRID_Q = " + repr(W.GRID_Q) + "\nGRID_H = " + repr(W.GRID_H)
            + "\nADIR = os.environ.get('WB1R_ADIR', '')\n"
            "GATE = os.environ.get('WB1R_GATE', '') or 'data/dr4_wb1_gate_A.txt'\n"
            "def gate_status(adir):\n    return True, ''\n")
        io.open(os.path.join(t_, 'data', 'dr4_wb1_k_gate_A.txt'), 'w', encoding='utf-8',
                newline='\n').write('stand-in gate of set k (the tree)\nlist: k\n')
        io.open(os.path.join(t_, 'calcs', 'dr4_wb1_real_run.py'), 'w', encoding='utf-8',
                newline='\n').write(STUB)
        return t_
    qt = make_tree('queue_tree')
    qenv = {k: v for k, v in os.environ.items() if not k.startswith(('WB1', 'T3'))}
    qenv.update(WB1R_ADIR='stand-in')

    def qsh(*args, tree=None, extra=None):
        r_ = subprocess.run([shutil.which('bash'), 'calcs/dr4_wb1_real.sh'] + list(args),
                            capture_output=True, text=True, cwd=tree or qt,
                            env=dict(qenv, **(extra or {})))
        return r_.returncode, (r_.stdout + r_.stderr).strip()

    def qstate(qid, tree=None):
        rc_, o_ = qsh('list', tree=tree)
        return [x.split(': ')[-1] for x in o_.splitlines() if x.startswith(qid + ' ')][0]

    def qlog(tree=None):
        f_ = os.path.join(tree or qt, 'data', 'dr4_wb1_real.log')
        return io.open(f_, encoding='utf-8').read() if os.path.exists(f_) else ''

    def gate_rule(qid, tag, tree=None):
        """the consumers' queue gate, restated from PREREG-DR4-WB1.md, Section 9,
        step 3 and Section 12: only the lines after the id's last recover line
        count; complete only if an end line of the id with exit 0 follows it;
        a failed-gates line of the id anywhere in the log refuses"""
        L = qlog(tree).splitlines()
        if any(f'GATES FAILED in {qid};' in x for x in L):
            return False
        rec = [i for i, x in enumerate(L) if re.search(rf'^\S+ recover {re.escape(qid)} tag ', x)]
        after = L[rec[-1] + 1:] if rec else L
        ends = [x for x in after if f' end {qid} tag {tag} exit ' in x]
        return bool(ends) and ' exit 0;' in ends[-1]

    def mode(m, tree=None):
        io.open(os.path.join(tree or qt, 'stub_mode.txt'), 'w').write(m)

    def fits_alive_py():
        """processes whose command line holds dr4_wb1_real_run.py (as the
        queue looks) or dr4_wb1_real.sh with start or run (more than the queue
        looks for: the test also waits for orphan queue shells to end)"""
        r_ = subprocess.run(['powershell.exe', '-NoProfile', '-NonInteractive', '-Command',
                             "$p = 'dr4_wb1_real' + '_run.py'; $q = 'dr4_wb1_real' + '.sh'; "
                             "$o = [StringComparison]::OrdinalIgnoreCase; @(Get-CimInstance "
                             "Win32_Process | Where-Object { $_.CommandLine -and "
                             "($_.CommandLine.IndexOf($p, $o) -ge 0 -or ($_.CommandLine.IndexOf($q, $o) "
                             "-ge 0 -and $_.CommandLine -match ' (start|run)( |$)')) }).Count"],
                            capture_output=True, text=True)
        return int(r_.stdout.strip() or -1)
    dfiles = lambda t_: sorted(x for x in os.listdir(os.path.join(t_, 'data')) if t_ and x)  # noqa: E731
    c16 = []
    # (i) a run killed half-way: a start line and partial files, no end line
    k1, t1 = 'q674w10rnp31', 'wb1q674w10rnp31'
    io.open(os.path.join(qt, 'data', 'dr4_wb1_real.log'), 'a', encoding='utf-8').write(
        f'2026-12-18T05:00:00Z start {k1} tag {t1} (stand-in)\n')
    np.savez(os.path.join(qt, 'data', f'stage9i_tables_t3{t1}_31_BE.npz'), STD=np.zeros(2))
    io.open(os.path.join(qt, 'data', f'dr4_wb1_real_console_{t1}_20261218T050000Z.txt'),
            'w').write('stand-in console\n')
    mode('ok')
    rA, oA = qsh('run', k1)
    stA, failA = qstate(k1), os.path.isfile(os.path.join(qt, 'data', 'dr4_wb1_real.failed'))
    rB, oB = qsh('recover', k1)
    stB = qstate(k1)
    leftB = [x for x in dfiles(qt) if t1 in x]
    rC, oC = qsh('run', k1)
    c16.append(('a run killed half-way: stops, recover (its console moved aside, not deleted), '
                'runs again, the gate rule opens', rA != 0 and stA == 'partial' and failA
                and rB == 0 and stB == 'todo' and len(leftB) == 1
                and '.recovered-' in leftB[0] and rC == 0 and qstate(k1) == 'done'
                and gate_rule(k1, t1) and not os.path.isfile(
                    os.path.join(qt, 'data', 'dr4_wb1_real.failed'))))
    # (ii) a run that ended with a non-zero exit; recover leaves the other ids' files
    k2, t2 = 'q674w10rnp101', 'wb1q674w10rnp101'
    mode('fail')
    rD, oD = qsh('run', k2)
    stD = qstate(k2)
    mode('ok')
    rE, oE = qsh('run', k2)
    before_k1 = [x for x in dfiles(qt) if t1 in x]
    rF, oF = qsh('recover', k2)
    after_k1 = [x for x in dfiles(qt) if t1 in x]
    rG, oG = qsh('run', k2)
    c16.append(('a run that ended with exit 1: stops, recover, runs again, the gate rule opens; '
                'the other id\'s files untouched', rD != 0 and stD == 'failed' and rE != 0
                and rF == 0 and rG == 0 and qstate(k2) == 'done' and gate_rule(k2, t2)
                and before_k1 == after_k1 and len(after_k1) == 5))
    # (iii) failed gates: exit 0 with the text; and printed, then exit 1 (no text)
    k3, t3 = 'q674w10rnp202', 'wb1q674w10rnp202'
    mode('gates')
    qsh('run', k3)
    rI, oI = qsh('recover', k3)
    k4, t4_ = 'q674w10rnp303', 'wb1q674w10rnp303'
    for x in [x for x in os.listdir(os.path.join(qt, 'data')) if x == 'dr4_wb1_real.failed']:
        os.remove(os.path.join(qt, 'data', x))
    mode('gatesdie')
    qsh('run', k4)
    gl4 = f'GATES FAILED in {k4};' in qlog()
    rJ, oJ = qsh('recover', k4)
    # a moved-aside console holding the text, no log line: recover refuses and writes it
    k5, t5 = 'q674w10rnp404', 'wb1q674w10rnp404'
    np.savez(os.path.join(qt, 'data', f'stage9i_tables_t3{t5}_404_BE.npz'), STD=np.zeros(2))
    io.open(os.path.join(qt, 'data', f'dr4_wb1_real_console_{t5}_20261218T050000Z.txt'
                         '.recovered-20261218T051000Z'), 'w').write('GATES FAILED (G9I-0 FAIL, G9I-1 PASS, G9I-2 PASS, G9I-3 PASS) - STOP; DO NOT QUOTE; verdict WITHHELD\n')
    rK, oK = qsh('recover', k5)
    c16.append((f'failed gates: exit 0 with the text, and printed then exit 1, and only in a '
                f'moved-aside console: recover refused each time ({oJ[-45:]}); the log line '
                f'written whatever the exit code and when it was missing', rI != 0
                and 'stops the test' in oI and qstate(k3) == 'failed' and gl4 and rJ != 0
                and 'stops the test' in oJ and rK != 0 and 'stops the test' in oK
                and f'GATES FAILED in {k5};' in qlog()))
    # (iii-b) a crash whose traceback quotes the source line of the failed-gates
    # print: an ordinary failed id, recoverable
    k7 = 'q674w10rnp505'
    for x in [x for x in os.listdir(os.path.join(qt, 'data')) if x == 'dr4_wb1_real.failed']:
        os.remove(os.path.join(qt, 'data', x))
    mode('crash')
    qsh('run', k7)
    st7, gl7 = qstate(k7), f'GATES FAILED in {k7};' in qlog()
    rR, oR = qsh('recover', k7)
    c16.append((f'a crash whose traceback quotes the failed-gates source line: state {st7}, no '
                f'failed-gates line, recover done ({oR[-40:]})', st7 == 'failed' and not gl7
                and rR == 0))
    # (iv-a) a lock directory without its process id (being taken): held
    os.makedirs(os.path.join(qt, 'data', 'dr4_wb1_real.lock.d'))
    rS, oS = qsh('recover', k2)
    held_ = os.path.isdir(os.path.join(qt, 'data', 'dr4_wb1_real.lock.d'))
    os.rmdir(os.path.join(qt, 'data', 'dr4_wb1_real.lock.d'))
    c16.append((f'a lock directory without a process id: held, not removed ({oS[-50:]})',
                rS == 4 and held_ and 'being taken' in oS))
    # (iv) a lock held by a live process, then a stale lock
    sl = subprocess.Popen([shutil.which('bash'), '-c',
                           'mkdir -p data/dr4_wb1_real.lock.d; echo $$ > data/dr4_wb1_real.lock.d/pid; sleep 60'],
                          cwd=qt)
    time.sleep(3)
    rL, oL = qsh('recover', k2)
    sl.kill()
    time.sleep(2)
    os.makedirs(os.path.join(qt, 'data', 'dr4_wb1_real.lock.d'), exist_ok=True)
    io.open(os.path.join(qt, 'data', 'dr4_wb1_real.lock.d', 'pid'), 'w').write('999999\n')
    rM, oM = qsh('recover', 'q674w15rnp31')
    c16.append((f'a lock held by a live process: recover refused ({oL[-40:]}); a stale lock: '
                f'removed with its log line', rL == 4 and 'stale lock removed (process 999999)'
                in qlog() and not os.path.isdir(os.path.join(qt, 'data', 'dr4_wb1_real.lock.d'))))
    c16.append(('recover of an id that is to do: refused', rM == 3))
    # (iv-b) a lock whose process id belongs to a live process with another
    # start time (an id reused after a restart): stale, removed by the program
    sl2 = subprocess.Popen([shutil.which('bash'), '-c',
                            'mkdir -p data/dr4_wb1_real.lock.d; '
                            'echo "$$ $(cat /proc/$$/winpid) 2000-01-01T00:00:00.0000000Z" '
                            '> data/dr4_wb1_real.lock.d/pid; sleep 60'], cwd=qt)
    time.sleep(3)
    rU, oU = qsh('recover', 'q674w15rnp31')
    sl2.kill()
    c16.append((f'a lock of a live process with another start time (a reused id): stale, removed '
                f'with its log line ({oU[-40:]})', rU == 3 and qlog().count('stale lock removed') == 2
                and not os.path.isdir(os.path.join(qt, 'data', 'dr4_wb1_real.lock.d'))))
    recl = [x for x in qlog().splitlines() if ' recover ' in x]
    c16.append((f'recover lines in the log: {recl[:1]}', len(recl) == 3 and all(
        re.fullmatch(r'\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ recover q\S+ tag wb1q\S+; removed \d+ files', x)
        for x in recl)))
    # (v) the process test: start a dummy queue, kill its master with a signal
    qt2 = make_tree('queue_tree_process')
    mode('sleep', qt2)
    alive0 = fits_alive_py()
    pm = subprocess.Popen([shutil.which('bash'), 'calcs/dr4_wb1_real.sh', 'start', '1'], cwd=qt2,
                          env=dict(qenv, WB1R_QUEUE_GO='1'),
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    pidf = os.path.join(qt2, 'stub_pid.txt')
    for _ in range(120):
        if os.path.isfile(pidf) and os.path.isfile(os.path.join(qt2, 'data', 'dr4_wb1_real.lock.d', 'pid')):
            break
        time.sleep(1)
    mpid = io.open(os.path.join(qt2, 'data', 'dr4_wb1_real.lock.d', 'pid')).read().strip()
    subprocess.run([shutil.which('bash'), '-c', f'kill -TERM {mpid}'])
    for _ in range(60):
        if pm.poll() is not None:
            break
        time.sleep(1)
    master_gone = pm.poll() is not None
    child_alive = fits_alive_py() > alive0
    rN, oN = qsh('recover', k1, tree=qt2)
    rO, oO = qsh('start', '1', tree=qt2, extra=dict(WB1R_QUEUE_GO='1'))
    spid = io.open(pidf).read().strip()
    subprocess.run(['powershell.exe', '-NoProfile', '-NonInteractive', '-Command',
                    f'Stop-Process -Id {spid} -Force -ErrorAction SilentlyContinue'])
    for _ in range(60):
        if fits_alive_py() <= alive0 and f' end {k1} tag ' in qlog(qt2):
            break
        time.sleep(1)
    rP, oP = qsh('recover', k1, tree=qt2)
    c16.append((f'the process test: start, the master killed with TERM ({master_gone}) while its '
                f'fit lives ({child_alive}); recover refused ({oN[-45:]}); a second start refused '
                f'({oO[-45:]}); after the fit ended, recover done ({oP[-45:]})',
                master_gone and child_alive and rN == 4 and rO in (4, 6) and rP == 0
                and 'MATCH ' in oN and 'dr4_wb1_real_run.py' in oN))
    # (vi) an id interrupted before any of its files existed: `run` says so
    k6 = 'q674w15rnp101'
    io.open(os.path.join(qt, 'data', 'dr4_wb1_real.log'), 'a', encoding='utf-8').write(
        f'2026-12-18T05:30:00Z start {k6} tag wb1{k6} (stand-in)\n')
    for x in [x for x in os.listdir(os.path.join(qt, 'data')) if x == 'dr4_wb1_real.failed']:
        os.remove(os.path.join(qt, 'data', x))
    mode('ok')
    rQ, oQ = qsh('run', k6)
    c16.append((f'an id with a start line and no file: run says so and builds it ({oQ[:80]})',
                rQ == 0 and 'start line without an end line' in oQ and qstate(k6) == 'done'))
    # (vii) the rehearsal set k (rulings Q): the same queue code with the word k, in a
    # tree of its own; its own log, lock, failed and console files; the real ones untouched
    qt3 = make_tree('queue_tree_k')
    ke = dict(WB1R_ADIR='')
    kd = lambda x: os.path.join(qt3, 'data', x)  # noqa: E731
    mode('ok', qt3)
    ka, ta = 'k674w10rnp31', 'wb1k674w10rnp31'
    rKa, oKa = qsh('k', 'run', ka, tree=qt3, extra=ke)
    klog = lambda: io.open(kd('dr4_wb1_k.log'), encoding='utf-8').read() \
        if os.path.exists(kd('dr4_wb1_k.log')) else ''  # noqa: E731
    st_line = [x for x in klog().splitlines() if f' start {ka} tag {ta} ' in x]
    kst = lambda qid: [x.split(': ')[-1] for x in qsh('k', 'list', tree=qt3, extra=ke)[1]
                       .splitlines() if x.startswith(qid + ' ')][0]  # noqa: E731
    c16.append((f'set k: run builds an id of k ({oKa[-40:]}) with the configuration of q, '
                f'WB1R_REHEARSE=1 and the gate of k; its log, console files and tag are its own; '
                f'no file of class real', rKa == 0 and kst(ka) == 'done' and len(st_line) == 1
                and 'WB1R_REHEARSE=1' in st_line[0]
                and 'WB1R_GATE=data/dr4_wb1_k_gate_A.txt' in st_line[0]
                and 'WB1R_ADIR=data/dr4_wb1_k_pullA' in st_line[0]
                and 'WB1_FPMX=4.2,6.0,8.4,11.8,16.5' in st_line[0]
                and any(x.startswith(f'dr4_wb1_k_console_{ta}_') for x in dfiles(qt3))
                and not any(x.startswith('dr4_wb1_real') for x in dfiles(qt3))
                and f' end {ka} tag {ta} exit 0;' in klog()))
    kb, tb = 'k674w10rnp101', 'wb1k674w10rnp101'
    mode('fail', qt3)
    rKb, _ = qsh('k', 'run', kb, tree=qt3, extra=ke)
    stKb, fKb = kst(kb), os.path.isfile(kd('dr4_wb1_k.failed'))
    rKc, oKc = qsh('k', 'recover', kb, tree=qt3, extra=ke)
    mode('ok', qt3)
    rKd, _ = qsh('k', 'run', kb, tree=qt3, extra=ke)
    c16.append((f'set k: a failed id stops with the failed file of k, recover ({oKc[-40:]}), '
                f'runs again; the recover line in the log of k', rKb != 0 and stKb == 'failed'
                and fKb and rKc == 0 and rKd == 0 and kst(kb) == 'done'
                and not os.path.isfile(kd('dr4_wb1_k.failed'))
                and re.search(rf'(?m)^\S+ recover {kb} tag {tb}; removed \d+ files$', klog())
                is not None and not os.path.exists(kd('dr4_wb1_real.log'))))
    # the locks: the lock of class real held by a live process does not hold k; the
    # lock of k held by a live process does
    sl3 = subprocess.Popen([shutil.which('bash'), '-c',
                            'mkdir -p data/dr4_wb1_real.lock.d; echo $$ > data/dr4_wb1_real.lock.d/pid; sleep 60'],
                           cwd=qt3)
    time.sleep(3)
    rKe, oKe = qsh('k', 'run', 'k674w15rnp31', tree=qt3, extra=ke)
    rKr, oKr = qsh('recover', 'q674w10rnp31', tree=qt3)
    sl3.kill()
    time.sleep(2)
    shutil.rmtree(kd('dr4_wb1_real.lock.d'))
    sl4 = subprocess.Popen([shutil.which('bash'), '-c',
                            'mkdir -p data/dr4_wb1_k.lock.d; echo $$ > data/dr4_wb1_k.lock.d/pid; sleep 60'],
                           cwd=qt3)
    time.sleep(3)
    rKf, oKf = qsh('k', 'run', 'k674w15rnp101', tree=qt3, extra=ke)
    sl4.kill()
    time.sleep(2)
    shutil.rmtree(kd('dr4_wb1_k.lock.d'))
    c16.append((f'set k has its own lock: the lock of class real held does not stop k '
                f'({oKe[-30:]}) and stops class real ({oKr[-30:]}); the lock of k held stops k '
                f'({oKf[-40:]})', rKe == 0 and kst('k674w15rnp31') == 'done' and rKr == 4
                and rKf == 4 and 'dr4_wb1_k.lock.d' in oKf))
    # the gate of k must name set k
    io.open(kd('dr4_wb1_k_gate_A.txt'), 'w', encoding='utf-8', newline='\n').write(
        'stand-in gate (the tree)\nlist: f\n')
    rKg, oKg = qsh('k', 'run', 'k674w15rnp202', tree=qt3, extra=ke)
    c16.append((f'set k: a gate without the line "list: k" stops run ({oKg[-45:]})',
                rKg == 5 and 'list: k' in oKg and kst('k674w15rnp202') == 'todo'))
    chk('C16', all(ok for _, ok in c16), '; '.join(
        f"{lab}{'' if ok else ' WRONG'}" for lab, ok in c16))


def main_all(tmp, out=OUT):
    os.chdir(ROOT)
    assert not os.path.exists(out), f'{out} exists'
    os.makedirs(tmp, exist_ok=False)
    for x in (os.path.abspath(tmp), tmp):
        SCRUB.extend([x, x.replace(os.sep, '/'), x.replace('/', os.sep)])
    SCRUB.sort(key=len, reverse=True)
    real_gates = ('data/dr4_wb1_gate_A.txt', 'data/dr4_wb1_gate_mark2.txt',
                  'data/dr4_wb1_gate_B1.txt', 'data/dr4_wb1_gate_mark3.txt')
    before = {g: os.path.exists(g) for g in real_gates}
    P(f"dr4_wb1_real_checks, {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}; "
      "pass marks written in this script before its first run; "
      "no fit, no DR4 file of a candidate, no velocity of a candidate")
    for k_ in [k for k in os.environ if k.startswith('WB1R_')]:
        os.environ.pop(k_)
    os.environ.update(WB1_SAMPLE='cand', WB1_LIST='v4')
    import dr4_wb1_real_run as RR
    # ---------------------------------------------------- (a) identity
    P("(a) identity point")
    refp = os.path.join(tmp, 'ref.json')
    idpp = os.path.join(tmp, 'id.json')
    ref = run_dump('dr4_wb1_run', refp, {})
    idp = run_dump('dr4_wb1_real_run', idpp,
                   dict(WB1R_ERR='forecast', WB1R_QUAL='edr3',
                        WB1R_KEEP='all'), 'the identity point')
    diff, n = compare(ref, idp)
    s_ref = io.open(refp + '.src', encoding='utf-8').read()
    s_id = io.open(idpp + '.src', encoding='utf-8').read()
    r_ok = (s_id.count(RR.R1_NEW) == 1 and s_id.count(RR.R2_NEW) == 1
            and s_id.replace(RR.R2_NEW, RR.R2_OLD)
            .replace(RR.R1_NEW, RR.R1_OLD) == s_ref)
    chk('A1', not diff and r_ok,
        f"{n} entries of the dump of id h674w15rnp31 (kernel inputs of "
        f"population 31 at nodes 0, 0.8, 1; pools; templates; strata; depth "
        f"stand-in; grids) equal between the committed wrapper and the "
        f"identity point; the transformed sources differ by R1 and R2 only "
        f"(undoing both gives the committed source exactly): {r_ok}"
        + (f"; differ: {diff}" if diff else ''))
    # ---------------------------------- (a2) stand-in, every pair kept
    from astropy.io import fits
    d = fits.open('data/edr3_binaries.fits.gz', memmap=False)[1].data
    P("(a2) the real path (rehearsal) on a stand-in pull A, every pair kept")
    adir, gate, LA, _, _, _ = make_standin(tmp, 'A_standin', d)
    real = run_dump('dr4_wb1_real_run', os.path.join(tmp, 'real.json'),
                    dict(WB1R_ERR='real', WB1R_QUAL='dr4', WB1R_KEEP='pull',
                         WB1R_REHEARSE='1', WB1R_ADIR=adir, WB1R_GATE=gate),
                    'the real path as a rehearsal on the stand-in')
    diff, n = compare(ref, real)
    chk('A2', not diff and LA[-1] == 'PASS' and real['n_kept'] == 38772,
        f"{n} entries through the real path (errors float64 from the stand-in "
        f"pull A; kept pairs, strata and bins from its kept_pairs.csv) equal "
        f"to the committed wrapper's; gate {LA[-1]}; kept {real['n_kept']}"
        + (f"; differ: {diff}" if diff else ''))
    # ---------------------- (a3) stand-in with lost pairs, float32 errors
    P("(a3) the real path (rehearsal) with lost pairs in every bin and "
      "float32 errors")
    import dr4_wb1_model as M
    import dr4_wb1_real as W
    import dr4_t3_loader as LDR
    adir3, gate3, LA3, plan, cols3, rows = make_standin(tmp, 'A_lost', d,
                                                        lost=True, f32=True)
    r3 = run_dump('dr4_wb1_real_run', os.path.join(tmp, 'lost.json'),
                  dict(WB1R_ERR='real', WB1R_QUAL='dr4', WB1R_KEEP='pull',
                       WB1R_REHEARSE='1', WB1R_ADIR=adir3, WB1R_GATE=gate3),
                  'the real path on the stand-in with lost pairs')
    n_list = len(rows)
    keep_p = np.ones(n_list, dtype=bool)
    keep_p[list(plan)] = False
    ok_exp = np.zeros(len(d), dtype=bool)
    ok_exp[rows[keep_p]] = True
    sep = np.asarray(d['sep_AU'])
    s_d = sep[ok_exp]/1e3
    order = np.argsort(rows[keep_p])
    kp = np.nonzero(keep_p)[0][order]
    f64 = lambda a: np.asarray(a, dtype=np.float64)          # noqa: E731
    q_exp = np.fmax(f64(cols3['ruwe'][2*kp]), f64(cols3['ruwe'][2*kp + 1]))
    e = np.percentile(q_exp, [25, 50, 75])
    QM = [q_exp <= e[0], (q_exp > e[0]) & (q_exp <= e[1]),
          (q_exp > e[1]) & (q_exp <= e[2]), q_exp > e[2]]
    plx = 0.5*(d['parallax1'] + d['parallax2'])
    sig_ok = LDR._sig_c(plx, d)[ok_exp]
    err = {}
    for nm in ('pmra_error', 'pmdec_error'):
        for c, off in (('1', 0), ('2', 1)):
            a = np.full(len(d), np.nan, dtype=np.float32)
            a[rows[kp]] = cols3[nm][2*kp + off]
            err[nm + c] = a
    sig_O = np.asarray(LDR._sig_c(plx, err), dtype=np.float64)[ok_exp]
    good = (r3['ok'] == _sha(ok_exp) and r3['ruwe'] == _sha(q_exp)
            and r3['sig_ok'] == _sha(sig_ok) and r3['n_kept'] == int(keep_p.sum()))
    cnt = []
    for qi in range(4):
        good &= r3[f'QMASKS[{qi}]'] == _sha(QM[qi])
        for bi, b in enumerate(LDR.SBINS):
            m = (s_d >= b[0]) & (s_d < b[1]) & QM[qi]
            good &= r3[f'STRATA[{qi}].PLs[{bi}]'] == _sha(sig_ok[m])
            good &= r3[f'STRATA_O[{qi}][{bi}]'] == _sha(sig_O[m])
            cnt.append(int(m.sum()))
    gl = [ln for ln in LA3 if ln.startswith('pairs ')]
    chk('A3', good and LA3[-1] == 'PASS' and f'lost {len(plan)} ' in gl[0],
        f"{len(plan)} lost pairs (3 per bin: no counterpart, missing ruwe, "
        f"1e20 error) dropped; the kept subset ({int(keep_p.sum())}), the "
        f"strata from its ruwe, sigma_S and the float32 sigma_O pools per "
        f"stratum and bin (counts {cnt}) equal to an independent recomputation; "
        f"gate: {gl[0]}")
    # A4 (PREREG-DR4-WB1.md, Section 4; rulings Q1): the grids of the real tables (q:
    # twelve noise factors, six companion-scale nodes); set k has the same build
    P("(a4) the real configuration q (twelve noise factors, six companion-scale "
      "nodes) against h")
    import dr4_wb1_real as W
    import dr4_wb1_real_queue as Q
    qx = dict(WB1_FPMX=W.GRID_Q['FPMX'], WB1_FPMLOW=W.GRID_Q['FPMLOW'])
    rh = dict(WB1R_ERR='real', WB1R_QUAL='dr4', WB1R_KEEP='pull', WB1R_REHEARSE='1',
              WB1R_ADIR=adir, WB1R_GATE=gate, WB1CHK_BLOCK='1')
    refq = run_dump('dr4_wb1_run', os.path.join(tmp, 'refq.json'), qx,
                    'the committed wrapper with the noise grid of q')
    realq = run_dump('dr4_wb1_real_run', os.path.join(tmp, 'realq.json'),
                     dict(qx, T3_TAG='wb1q674w15rnp31', **rh),
                     'the real path (rehearsal) with the grids of q, tag wb1q...')
    realh = run_dump('dr4_wb1_real_run', os.path.join(tmp, 'realh.json'),
                     dict(T3_TAG='wb1rr674w15rnp31', **rh),
                     'the real path (rehearsal) at the grids of h, tag wb1rr...')
    dq, nq = compare(refq, realq)
    dh, _ = compare(ref, refq)
    new = {'T3_FPMX', 'FPM_G9', 'grid FPM_G9'}
    s_refq = io.open(os.path.join(tmp, 'refq.json.src'), encoding='utf-8').read()
    s_realq = io.open(os.path.join(tmp, 'realq.json.src'), encoding='utf-8').read()
    src_ok = (s_realq.count(RR.R3_NEW) == 1 and s_refq.count(RR.R3_OLD) == 1
              and s_realq.replace(RR.R3_NEW, RR.R3_OLD).replace(RR.R2_NEW, RR.R2_OLD)
              .replace(RR.R1_NEW, RR.R1_OLD) == s_refq)
    kw6 = [float(x) for x in Q.KW6.split(',')]
    kw4 = [float(x) for x in Q.KW4.split(',')]
    grids_ok = (dq == ['grid KW_GRID'] and realq['grid KW_GRID'] == kw6
                and refq['grid KW_GRID'] == kw4 == ref['grid KW_GRID'] == realh['grid KW_GRID']
                and kw6[:4] == kw4 and W.GRID_Q['KW'] == Q.KW6 and W.GRID_H['KW'] == Q.KW4)
    # the restriction property at small size: the cells of q's grids restricted to
    # the first 10 noise factors and 4 scale nodes are those of h's grids, bit for bit
    bo = {nm: np.load(os.path.join(tmp, f'{nm}.json.blk_out.npy')) for nm in ('realq', 'realh')}
    bl = {nm: np.load(os.path.join(tmp, f'{nm}.json.blk_lpp.npy')) for nm in ('realq', 'realh')}
    nf, nk = len(ref['grid FPM_G9']), len(kw4)
    so = [_sha(bo['realq'][:, :, :nf, :nk]), _sha(bo['realh'])]
    sl = [_sha(bl['realq'][:, :, :nf, :nk]), _sha(bl['realh'])]
    fin = int(np.isfinite(bl['realh']).sum())
    blk_ok = (so[0] == so[1] and sl[0] == sl[1] and bo['realh'].shape[2:4] == (nf, nk)
              and bo['realq'].shape[2:4] == (nf + 2, nk + 2) and fin > 0
              and np.isfinite(bo['realq']).all() and bool((bo['realq'] != 0).all()))
    chk('A4', not set(dq) - {'grid KW_GRID'} and set(dh) == new and src_ok and grids_ok
        and blk_ok
        and refq['grid FPM_G9'] == ref['grid FPM_G9'] + [11.8, 16.5]
        and [float(x) for x in refq['T3_FPMX'].split(',')][-2:] == [11.8, 16.5],
        f"q through the real path (tag wb1q) equals the committed wrapper with q's noise "
        f"grid ({nq} entries) but for the companion-scale grid ({refq['grid KW_GRID']} -> "
        f"{realq['grid KW_GRID']}); the transformed sources differ by R1, R2 and R3 only "
        f"(undoing them gives the committed source exactly): {src_ok}; the noise grid of q "
        f"against h (forecast configuration): differ exactly in {sorted(dh)} "
        f"({ref['grid FPM_G9']} -> {refq['grid FPM_G9']}); every other entry of the dump "
        f"identical (kernel inputs of population 31 at nodes 0, 0.8, 1, pools, templates, "
        f"strata, depth stand-in, the second-width grid); the tag wb1rr keeps the four "
        f"nodes; the fit script's own model function at small size (stratum 0, two "
        f"separation bins of 600, a synthetic projection, cells {bo['realq'].shape} against "
        f"{bo['realh'].shape}): restricted to the first {nf} noise factors and {nk} scale "
        f"nodes, cells {so[0][:16]} = {so[1][:16]} and log-probabilities {sl[0][:16]} = "
        f"{sl[1][:16]} ({fin} finite): {blk_ok}")
    # ------------------------------------------------ (b) development set
    P("(b) development set (Test 3's pulls played into the WB1 formats)")
    import dr4_wb1_data as D
    play = os.path.join(tmp, 'devplay')
    LAd = D.devplay(play, d)
    for ln in LAd:
        P('    ' + ln)
    rows_d, i1, i2, _ = D.dev_list(d)
    sha = D.sha_ids(i1, i2)
    bd = {'B1': os.path.join(play, 'B1'), 'B2': os.path.join(play, 'B2')}
    pa = os.path.join(play, 'A')
    r0 = D.data_side(d, rows_d, i1, i2, pa, bd, False, 'catalogue', 'all')
    zref = np.load('data/stage9i_tables_t3dwn_31_BE.npz')
    chk('B1', np.array_equal(r0['D2'], zref['D2']),
        f"axis turn off, catalogue radial velocities: D2 of {r0['n_used']} "
        f"pairs equal bit for bit to D2 of data/stage9i_tables_t3dwn_31_BE.npz")
    r1 = D.data_side(d, rows_d, i1, i2, pa, bd, True, 'catalogue', 'all')
    env0 = {k: os.environ.get(k) for k in ('T3_PULLDIR', 'T3_MATCH',
                                           'T3_ROT', 'T3_VEL')}
    os.environ.update(T3_PULLDIR='data/dr4_t3_pull', T3_MATCH='src',
                      T3_ROT='1', T3_VEL='pull')
    Lr = LDR.t3_load('dr4', 'table', d=d)
    Qr = LDR.t3_strata(Lr)
    for k, v in env0.items():
        if v is None:
            os.environ.pop(k, None)
        else:
            os.environ[k] = v
    chk('B2', np.array_equal(r1['vt'], Lr['vt_d'])
        and np.array_equal(r1['gam'], Lr['gam_d'])
        and np.array_equal(r1['s_d'], Lr['s_d'])
        and np.array_equal(r1['D2'], np.array(Qr['D2'])),
        "axis turn on, catalogue radial velocities: vt, gam, s_d and the "
        "strata histograms equal bit for bit to dr4_t3_loader.t3_load('dr4') "
        "and t3_strata() (T3_PULLDIR=data/dr4_t3_pull, T3_MATCH=src, T3_ROT=1)")
    # B3: the registered radial-velocity rule against an independent
    # recomputation, pair for pair
    r2 = D.data_side(d, rows_d, i1, i2, pa, bd, True, 'dr4', 'all')
    K = W.read_kept(pa)
    pos = {int(p_): j for j, p_ in enumerate(K['pair'])}
    Bv = {}
    for k_ in ('B1', 'B2'):
        t_ = W.read_vot(os.path.join(bd[k_], 'pullB.vot'))
        for s_, i_, v_, e_ in zip(t_['star'], t_['source_id'],
                                  t_['radial_velocity'],
                                  t_['radial_velocity_error']):
            Bv[(int(s_), int(i_))] = (float(v_), float(e_))
    fill_err = 0
    exp = np.empty(len(r2['pair']))
    for j, (p_, row) in enumerate(zip(r2['pair'], r2['row'])):
        rr, ww = [], []
        for c, off in (('1', 0), ('2', 1)):
            v4, e4 = Bv[(2*int(p_) + off,
                         int(K['source_id' + c][pos[int(p_)]]))]
            cv = float(d['dr2_radial_velocity' + c][row])
            ce = float(d['dr2_radial_velocity_error' + c][row])
            if np.isfinite(v4) and np.isfinite(e4):
                v, er = v4, e4
            elif (np.isfinite(cv) and np.isfinite(ce) and abs(cv) < 1e19
                  and abs(ce) < 1e19):
                v, er = cv, ce
            else:
                v = er = None
                if np.isfinite(cv) and abs(cv) < 1e19 and not (
                        np.isfinite(ce) and abs(ce) < 1e19):
                    fill_err += 1
            if v is None:
                rr.append(0.0)
                ww.append(0.0)
            else:
                rr.append(v)
                ww.append(1.0/max(er, 0.5)**2)
        exp[j] = (rr[0]*ww[0] + rr[1]*ww[1])/max(ww[0] + ww[1], 1e-12)
    dmax = float(np.max(np.abs(exp - r2['rvs'])))
    moved = int(np.sum((r2['iv'] != r1['iv']) | (r2['ig'] != r1['ig'])))
    chk('B3', dmax == 0.0,
        f"the registered rule (DR4 where value and error are finite, else the "
        f"catalogue's with value and error finite and not the 1e20 fill, else "
        f"none): the pair radial velocity of the data side equals an "
        f"independent recomputation for all {len(exp)} pairs (largest "
        f"difference {dmax:.3g} km/s); catalogue values with a missing or "
        f"filled error counted as none: {fill_err}; sources {r2['rv_counts']}; "
        f"pairs whose cell differs from the older loader's rule: {moved}")
    # ------------------------------------------------------- (c) plumbing
    P("(c) plumbing")
    gl = [ln for ln in LAd if ln.startswith('pairs ')]
    chk('C1', LAd[-1] == 'PASS' and ' kept 14070;' in gl[0]
        and LAd[0] == 'kind: A' and W.MARK in LAd,
        f"devplay gate A (rehearsal): {gl[0]}; first line {LAd[0]!r}; "
        f"rehearsal marker present; last line {LAd[-1]}")
    rb1 = D.data_side(d, rows_d, i1, i2, pa, {'B1': bd['B1']}, True, 'dr4',
                      'B1')
    chk('C2', np.array_equal(rb1['D2'][:, 0], r2['D2'][:, 0])
        and rb1['D2'][:, 1:].sum() == 0,
        f"B1-only counts ({rb1['n_used']} close pairs) equal the close bin of "
        f"the full counts; no wide pair in them")
    # C3: the refusals of both unblinding modes
    env_nu = {k: v for k, v in os.environ.items() if k != 'WB1_UNBLIND'}
    c3 = []
    for mode, args in (('unblind-B1', ['x', 'y']),
                       ('unblind-B2', ['x', 'y', 'z'])):
        r_ = subprocess.run([sys.executable, '-X', 'utf8',
                             'calcs/dr4_wb1_data.py', mode] + args,
                            capture_output=True, env=env_nu, cwd=ROOT)
        c3.append((f'{mode} without WB1_UNBLIND: refused',
                   r_.returncode != 0
                   and b'need WB1_UNBLIND=1' in r_.stderr))
    g = {k: os.path.join(play, f'gate_{k}.txt') for k in ('A', 'mark2', 'B1', 'mark3')}
    m2_onB1 = os.path.join(tmp, 'gate_mark2_naming_B1.txt')
    io.open(m2_onB1, 'w', encoding='utf-8', newline='\n').write(
        io.open(g['mark2'], encoding='utf-8').read().replace(
            [x for x in io.open(g['mark2'], encoding='utf-8').read().splitlines()
             if x.startswith('manifest_sha256: ')][0],
            [x for x in io.open(g['B1'], encoding='utf-8').read().splitlines()
             if x.startswith('manifest_sha256: ')][0]))
    copyB1m2 = os.path.join(tmp, 'gate_mark2_is_B1.txt')
    shutil.copyfile(g['B1'], copyB1m2)
    nog = os.path.join(tmp, 'no_such_gate.txt')
    copyB1 = os.path.join(tmp, 'gate_mark3_is_B1.txt')
    shutil.copyfile(g['B1'], copyB1)

    def try_unblind(mode, gates, b2=bd['B2'], tag='x', b1=bd['B1']):
        pre = os.path.join(tmp, f'rehearsal_ub_{tag}')
        try:
            D.unblind(mode, pa, b1, b2 if mode == 'unblind-B2' else None,
                      rows_d, i1, i2, 'dev', sha, d, gates, pre,
                      rehearse=True)
            return 'ran'
        except SystemExit as ex:
            return scrub(f'refused: {ex}')
    cases = [('gate A missing', 'unblind-B2', dict(g, A=nog)),
             ('gate B1 missing', 'unblind-B2', dict(g, B1=nog)),
             ('the third gate missing', 'unblind-B2', dict(g, mark3=nog)),
             ('a copy of gate B1 as the third gate', 'unblind-B2',
              dict(g, mark3=copyB1)),
             ('gate A missing (B1 mode)', 'unblind-B1', dict(g, A=nog)),
             ('gate mark2 missing (B1 mode)', 'unblind-B1', dict(g, mark2=nog)),
             ('gate mark2 missing (B2 mode)', 'unblind-B2', dict(g, mark2=nog)),
             ('gate B1 copied as the mark-2 gate (B1 mode)', 'unblind-B1',
              dict(g, mark2=copyB1m2)),
             ('a mark-2 gate naming pull B1\'s manifest, not pull A\'s (B1 mode)',
              'unblind-B1', dict(g, mark2=m2_onB1))]
    for i_, (lab, mode, gates) in enumerate(cases):
        res = try_unblind(mode, gates, tag=f'c{i_}')
        c3.append((f'{lab}: {res[:90]}', res.startswith('refused')))
    res = try_unblind('unblind-B2', g, tag='good')
    c3.append((f'all gates present: {res}', res == 'ran'))
    resb = try_unblind('unblind-B1', g, tag='goodB1')
    c3.append((f'unblind-B1 with gate A present: {resb}', resb == 'ran'))
    chk('C3', all(ok for _, ok in c3), '; '.join(lab for lab, _ in c3))
    # C5: a pull B lacking one star stops the data side
    from astropy.table import Table
    cut = os.path.join(tmp, 'B1_cut')
    os.makedirs(cut)
    tb = Table.read(os.path.join(bd['B1'], 'pullB.vot'))
    tb[1:].write(os.path.join(cut, 'pullB.vot'), format='votable')
    try:
        D.data_side(d, rows_d, i1, i2, pa, {'B1': cut}, True, 'dr4', 'B1')
        stopped, msg = False, ''
    except SystemExit as ex:
        stopped, msg = True, str(ex)
    chk('C5', stopped and msg.startswith('STOP'),
        f"a pull B without one star of a kept pair stops the data side: {msg}")
    # C6, C7: the interfaces, on the outputs of the rehearsal unblinding
    okk = True
    good = {'all': os.path.join(tmp, 'rehearsal_ub_good'),
            'B1': os.path.join(tmp, 'rehearsal_ub_goodB1')}
    for which, R in (('all', r2), ('B1', rb1)):
        pre = good[which]
        c, pr, mt = D.load_data(pre + '.npz', 'rehearsal', pre + '_pairs.csv',
                                pre + '_test4.csv' if which == 'all' else None)
        okk &= (c.dtype == np.int64 and c.shape == (4, 4, 20, 6)
                and pr.dtype == np.int64 and pr.shape == (len(R['q']), 4)
                and np.array_equal(c, R['D2'].astype(np.int64))
                and (which == 'all' or c[:, 1:].sum() == 0)
                and '205 of 14,070' in mt['rv_rule'] and mt['which'] == which
                and sorted(mt) == sorted(D.need_keys(mt)))
    t4 = good['all'] + '_test4.csv'
    with io.open(t4, encoding='utf-8') as f:
        rr = list(csv.DictReader(f))
    q4 = np.array([int(x['q']) for x in rr]) - 1
    sb4 = np.array([int(x['sbin']) for x in rr])
    iv4 = np.array([int(x['iv']) for x in rr])
    ig4 = np.array([int(x['ig']) for x in rr])
    vt4 = np.array([float(x['vt']) for x in rr])
    gm4 = np.array([float(x['gam_deg']) for x in rr])
    sk4 = np.array([float(x['s_kau']) for x in rr])
    re4 = np.zeros((4, 4, 20, 6), dtype=np.int64)
    np.add.at(re4, (q4, sb4, iv4, ig4), 1)
    civ, cig = D.cells(vt4, gm4)
    za = np.load(good['all'] + '.npz')
    m4 = json.loads(str(za['meta']))
    chk('C6', okk, "the npz of the rehearsal unblinding (B1 and all), read "
        "by the reference consumer load_data: exactly counts int64 (4, 4, 20, "
        "6), pairs int64 (n, 4) rebuilding counts, meta with exactly the keys "
        "of the data side's form for its kind (none missing, none extra), the per-pair "
        "files re-hashed against meta, class column rehearsal; B1 bin 0 only")
    chk('C7', np.array_equal(re4, za['counts']) and np.array_equal(civ, iv4)
        and np.array_equal(cig, ig4) and np.array_equal(W.sbin_of(sk4), sb4)
        and set(x['in_edr3'] for x in rr) == {'0'}
        and set(x['class'] for x in rr) == {'rehearsal'}
        and q4.min() >= 0 and q4.max() <= 3
        and m4.get('test4_csv_sha256') == W.sha_file(t4)
        and m4.get('pairs_csv_sha256') == W.sha_file(good['all'] + '_pairs.csv')
        and m4['test4_csv_sha256'] != m4['pairs_csv_sha256'],
        f"the Test 4 csv ({len(rr)} rows) rebuilds the counts; its cells from "
        f"vt and gam_deg and its bins from s_kau agree; meta names both per-pair "
        f"files with their own SHA-256 (test4_csv_sha256, pairs_csv_sha256)")
    # C12: the class of a data file and the completeness of its meta
    c12 = []

    def refused(f_, *a_):
        try:
            f_(*a_)
            return False
        except (SystemExit, AssertionError):
            return True
    npz_g = good['all'] + '.npz'
    c12.append(('a rehearsal file read by a real consumer: refused',
                refused(D.load_data, npz_g, 'real')))

    def variant(name, change):
        mt = json.loads(str(za['meta']))
        change(mt)
        pth = os.path.join(tmp, f'variant_{name}.npz')
        np.savez(pth, counts=za['counts'], pairs=za['pairs'],
                 meta=np.array(json.dumps(mt, sort_keys=True)))
        return pth

    def to_real(mt):
        mt.update({'class': 'real', 'list': 'q',
                   'jobs': {'A': [{'job_id': 'stand-in'}]}})
        mt.pop('marker')
    pr_ = variant('real', to_real)
    c12.append(('a real-class file read by a rehearsal consumer: refused',
                refused(D.load_data, pr_, 'rehearsal')))
    c12.append(('the same file read by a real consumer: accepted',
                not refused(D.load_data, pr_, 'real')))
    c12.append(('a real-class file whose per-pair file says rehearsal: refused',
                refused(D.load_data, pr_, 'real', good['all'] + '_pairs.csv')))
    for nm, ch in (('no list_sha256', lambda m: m.pop('list_sha256')),
                   ('manifest_B1 None', lambda m: m.update(manifest_B1=None)),
                   ('test4_csv_sha256 empty', lambda m: m.update(test4_csv_sha256='')),
                   ('no class', lambda m: m.pop('class')),
                   ('list h on a rehearsal file without marker',
                    lambda m: m.pop('marker'))):
        c12.append((f'meta with {nm}: refused',
                    refused(D.load_data, variant(nm.replace(' ', '_'), ch),
                            'rehearsal')))
    c12.append(('write_data with class real outside the real names: refused',
                refused(D.write_data, os.path.join(tmp, 'rehearsal_x'), r2,
                        dict(m4), 'all', 'real')))
    c12.append(('write_data with class rehearsal under a real name: refused',
                refused(D.write_data, os.path.join(tmp, 'dr4_wb1_data_all'), r2,
                        dict(m4), 'all', 'rehearsal')))
    mt_ = {k: v for k, v in m4.items() if k != 'list_sha256'}
    c12.append(('write_data with list_sha256 missing: refused before writing',
                refused(D.write_data, os.path.join(tmp, 'rehearsal_y'), r2, mt_,
                        'all', 'rehearsal')
                and not os.path.exists(os.path.join(tmp, 'rehearsal_y_pairs.csv'))))
    chk('C12', all(ok for _, ok in c12), '; '.join(
        f"{lab}{'' if ok else ' WRONG'}" for lab, ok in c12))
    # C13: the attempt file and the status on every exit path
    st_good = io.open(good['all'] + '_status.txt', encoding='utf-8').read().splitlines()
    rep_ = try_unblind('unblind-B2', g, tag='good')
    import dr4_wb1_pull as PULL
    D.write_new(os.path.join(cut, 'reconcile.txt'), ['stand-in (checks)', 'COMPLETE'])
    PULL.write_manifest(cut)
    resf = try_unblind('unblind-B1', g, tag='fail', b1=cut)
    pf = os.path.join(tmp, 'rehearsal_ub_fail')
    st_f = io.open(pf + '_status_FAILED_0.txt', encoding='utf-8').read().splitlines() \
        if os.path.exists(pf + '_status_FAILED_0.txt') else ['(none)']
    resl = try_unblind('unblind-B2', dict(g, A=nog), tag='lock')
    pl = os.path.join(tmp, 'rehearsal_ub_lock')
    c13 = [(f'a finished run: attempt file present, status first line '
            f'{st_good[0]!r}', os.path.exists(good['all'] + '.attempt')
            and st_good[0] == 'status: DONE' and 'class: rehearsal' in st_good),
           (f'a repeat of it: {rep_[:70]}', rep_.startswith('refused')
            and 'the step is complete' in rep_),
           (f'a run that stops inside the data side ({resf[:50]}): attempt '
            f'present, FAILED under its own name {st_f[0][:60]!r}, no status file',
            resf.startswith('refused') and os.path.exists(pf + '.attempt')
            and st_f[0].startswith('status: FAILED (SystemExit: STOP')
            and not os.path.exists(pf + '_status.txt')),
           ('a refusal in the lock writes neither attempt nor status',
            resl.startswith('refused') and not os.path.exists(pl + '.attempt')
            and not os.path.exists(pl + '_status.txt'))]
    chk('C13', all(ok for _, ok in c13), '; '.join(
        f"{lab}{'' if ok else ' WRONG'}" for lab, ok in c13))
    # C19: the data side interrupted after the attempt file, in the middle of
    # publishing, and after the last output before DONE: a plain call
    # refuses, --resume completes, the outputs equal those of the
    # uninterrupted run (rehearsal_ub_good) byte for byte; a damaged attempt
    # record refuses for good
    c19 = []
    ref_out = {x: io.open(good['all'] + x, 'rb').read()
               for x in ('.npz', '_pairs.csv', '_test4.csv')}

    def ub2(tag_, resume=False, kill=None):
        if kill:
            os.environ['WB1_DATA_KILL_AT'] = kill
        try:
            D.unblind('unblind-B2', pa, bd['B1'], bd['B2'], rows_d, i1, i2, 'dev', sha, d, g,
                      os.path.join(tmp, f'rehearsal_c19_{tag_}'), rehearse=True, resume=resume,
                      catalogue_path=LDR.CATALOGUE)
            return 'ran'
        except D.Killed as ex:
            return f'killed at {ex}'
        except SystemExit as ex:
            return scrub(f'refused: {ex}')
        finally:
            os.environ.pop('WB1_DATA_KILL_AT', None)
    for kp in ('attempt', 'publish', 'beforedone'):
        r1_ = ub2(kp, kill=kp)
        pre_ = os.path.join(tmp, f'rehearsal_c19_{kp}')
        nothing_written = not any(os.path.exists(pre_ + x) for x in
                                  ('_status.txt', '_status_FAILED_0.txt'))
        r2_ = ub2(kp)
        if kp == 'publish':
            # this resume in a NEW process, with the pull directories spelled
            # otherwise (trailing separator, the other slash)
            code = (
                "import sys, json, os; sys.path.insert(0, 'calcs'); "
                "os.environ.update(WB1_SAMPLE='cand', WB1_LIST='v4'); "
                "a = json.load(open(sys.argv[1])); import dr4_wb1_data as D; "
                "import dr4_t3_loader as LDR; d = D.catalogue(); rows, i1, i2, _ = D.dev_list(d); "
                "D.unblind('unblind-B2', a['pa'], a['b1'], a['b2'], rows, i1, i2, 'dev', a['sha'], d, "
                "a['g'], a['pre'], rehearse=True, resume=True, catalogue_path=LDR.CATALOGUE)")
            spell = lambda x: x.replace('\\', '/') + '/' if '\\' in x else x.replace('/', '\\') + '\\'  # noqa: E731
            argf = os.path.join(tmp, 'c19_resume_args.json')
            json.dump(dict(pa=spell(pa), b1=spell(bd['B1']), b2=spell(bd['B2']), sha=sha, g=g,
                           pre=pre_), open(argf, 'w'))
            rp_ = subprocess.run([sys.executable, '-X', 'utf8', '-c', code, argf], cwd=ROOT,
                                 capture_output=True, text=True,
                                 env={k: v for k, v in os.environ.items()
                                      if not k.startswith(('WB1R_', 'T3'))})
            r3_ = 'ran' if rp_.returncode == 0 else scrub(f'refused: {rp_.stderr[-200:]}')
        else:
            r3_ = ub2(kp, resume=True)
        st_ = io.open(pre_ + '_status.txt', encoding='utf-8').read().splitlines() \
            if os.path.exists(pre_ + '_status.txt') else ['(none)']
        same = all(os.path.exists(pre_ + x) and io.open(pre_ + x, 'rb').read() == v
                   for x, v in ref_out.items())
        rec_ = D.read_attempt(pre_ + '.attempt')
        parts_left = [x for x in os.listdir(tmp) if x.startswith(f'rehearsal_c19_{kp}')
                      and '.part-' in x]
        c19.append((f'killed {kp}: {r1_}; nothing of a result written: {nothing_written}; a plain '
                    f'call: {r2_[:50]}; --resume: {r3_}; status {st_[0]!r}, resumes 1: '
                    f'{"resumes: 1" in st_}; outputs byte-identical: {same}; the attempt record '
                    f'whole with one resumed line: {rec_[1] == 1}',
                    r1_ == f'killed at {kp}' and nothing_written and r2_.startswith('refused')
                    and '--resume' in r2_ and r3_ == 'ran' and st_[0] == 'status: DONE'
                    and 'resumes: 1' in st_ and same and rec_[0] is not None and rec_[1] == 1))
    # the record holds every input file; a torn `resumed:` line is not damage
    recA = D.read_attempt(os.path.join(tmp, 'rehearsal_c19_attempt.attempt'))[0] or {}
    want_keys = {f'module_{m_}' for m_ in D.INPUT_MODULES} | {
        'program_sha256', 'catalogue_sha256', 'job_records_sha256', 'kept_pairs_sha256',
        'manifest_A', 'manifest_B1', 'manifest_B2', 'list_sha256', 'gate_A_sha256',
        'gate_mark2_sha256', 'gate_B1_sha256', 'gate_mark3_sha256'}
    c19.append((f'the attempt record names {len(want_keys)} input hashes (the program, its ten '
                f'modules from calcs/, the catalogue, the job records, the manifests, the list, '
                f'the gates)', want_keys <= set(recA) and recA.get('catalogue_sha256') != 'none'))
    ub2('torn', kill='attempt')
    att_t = os.path.join(tmp, 'rehearsal_c19_torn.attempt')
    with open(att_t, 'ab') as f_:
        f_.write(b'resum')                          # a torn append (no newline)
    r6_ = ub2('torn', resume=True)
    st6 = io.open(os.path.join(tmp, 'rehearsal_c19_torn_status.txt'), encoding='utf-8').read() \
        if os.path.exists(os.path.join(tmp, 'rehearsal_c19_torn_status.txt')) else ''
    rec6 = D.read_attempt(att_t)
    c19.append((f'a torn last line of the record: --resume {r6_}; counted resumes 1, record whole: '
                f'{rec6[0] is not None and rec6[1] == 1}', r6_ == 'ran' and 'resumes: 1' in st6
                and rec6[0] is not None and rec6[1] == 1))
    # one call of a step at a time: a lock held by a live process refuses and
    # writes nothing; a lock of a dead process is stale and taken
    lk = os.path.join(tmp, 'rehearsal_c19_lockheld.lock.d')
    os.makedirs(lk)
    io.open(os.path.join(lk, 'pid'), 'w').write(f'{os.getpid()} {D.proc_start(os.getpid())}')
    r7_ = ub2('lockheld')
    none7 = not any(x.startswith('rehearsal_c19_lockheld') and not x.endswith('.lock.d')
                    for x in os.listdir(tmp))
    io.open(os.path.join(lk, 'pid'), 'w').write('999999 1')
    r8_ = ub2('lockheld')
    # a reused process id: a live process (this one) with another start time
    lk2 = os.path.join(tmp, 'rehearsal_c19_lockreused.lock.d')
    os.makedirs(lk2)
    io.open(os.path.join(lk2, 'pid'), 'w').write(f'{os.getpid()} 12345')
    r9_ = ub2('lockreused')
    c19.append((f"a second call while the step's lock is held: {r7_[:60]}; nothing written: "
                f'{none7}; a lock of a dead process: {r8_}', r7_.startswith('refused')
                and 'another call of this step is running' in r7_ and none7 and r8_ == 'ran'
                and not os.path.isdir(lk)))
    c19.append((f'a lock whose process id now belongs to another live process (another start '
                f'time): stale, taken: {r9_}', r9_ == 'ran' and not os.path.isdir(lk2)))
    # every `resumed:` line of the torn case follows a newline, no blank line
    raw_t = io.open(att_t, encoding='utf-8').read()
    c19.append(('the attempt records hold no blank line (the torn test reads the last byte)',
                '\n\n' not in raw_t and '\n\n' not in io.open(
                    os.path.join(tmp, 'rehearsal_c19_attempt.attempt'), encoding='utf-8').read()))
    # a damaged (truncated) attempt record: --resume refuses for good
    ub2('damaged', kill='attempt')
    att_d = os.path.join(tmp, 'rehearsal_c19_damaged.attempt')
    raw_ = io.open(att_d, encoding='utf-8').read()
    io.open(att_d, 'w', encoding='utf-8', newline='\n').write(raw_[:len(raw_) // 2])
    r4_ = ub2('damaged', resume=True)
    c19.append((f'a truncated attempt record: --resume {r4_[:70]}', r4_.startswith('refused')
                and 'damaged attempt record' in r4_
                and not os.path.exists(os.path.join(tmp, 'rehearsal_c19_damaged_status.txt'))))
    # --resume with an input that differs from the record (another gate B1 hash)
    ub2('changed', kill='attempt')
    g_b1x = os.path.join(tmp, 'gate_B1_other_bytes.txt')
    io.open(g_b1x, 'w', encoding='utf-8', newline='\n').write(
        io.open(g['B1'], encoding='utf-8').read().replace('PASS', 'note: other bytes\nPASS'))
    gsave = dict(g)
    g['B1'] = g_b1x
    r5_ = ub2('changed', resume=True)
    g.clear()
    g.update(gsave)
    c19.append((f'--resume with a gate whose hash differs from the record: {r5_[:70]}',
                r5_.startswith('refused') and 'differ from the attempt record' in r5_))
    # the readers: the decision program and Test 4 read only <prefix>_status.txt
    src_d = io.open(os.path.join(ROOT, 'calcs', 'dr4_wb1_decide.py'), encoding='utf-8').read()
    src_t = io.open(os.path.join(ROOT, 'calcs', 'dr4_wb1_test4.py'), encoding='utf-8').read()
    rd_ok = ("stat = npz[:-4] + '_status.txt'" in src_d and "sl[0] != 'status: DONE'" in src_d
             and "statp = npz[:-4] + '_status.txt'" in src_t
             and "st_lines[0] != 'status: DONE'" in src_t and '_status_FAILED' not in src_d + src_t)
    c19.append(('the readers (static, in their code): the decision program and Test 4 read the '
                'status from <npz stem>_status.txt only and require its first line '
                "'status: DONE'; neither reads the FAILED names", rd_ok))
    chk('C19', all(ok for _, ok in c19), '; '.join(
        f"{lab}{'' if ok else ' WRONG'}" for lab, ok in c19))
    # C8: what the real gate A requires (match line, job records, kept file)
    jobs_none = os.path.join(tmp, 'jobs_none.jsonl')
    io.open(jobs_none, 'w', encoding='utf-8').write('')
    am = os.path.join(tmp, 'A_matchlocal')
    shutil.copytree(pa, am)
    os.remove(os.path.join(am, 'MANIFEST.sha256'))
    lt = io.open(os.path.join(am, 'list.txt'), encoding='utf-8').read()
    io.open(os.path.join(am, 'list.txt'), 'w', encoding='utf-8',
            newline='\n').write(lt.replace('match: STAND-IN devplay (Test 3 src)',
                                           'match: matchlocal'))
    import dr4_wb1_pull as PULL
    PULL.write_manifest(am)
    jobs_am = os.path.join(tmp, 'jobs_am.jsonl')
    io.open(jobs_am, 'w', encoding='utf-8', newline='\n').write(
        json.dumps({'dir': os.path.relpath(am, ROOT).replace(os.sep, '/'),
                    'end_time': 'x',
                    'job_id': 'stand-in', 'phase': 'COMPLETED'}) + '\n')
    ab = os.path.join(tmp, 'A_badkept')
    shutil.copytree(am, ab)
    os.remove(os.path.join(ab, 'MANIFEST.sha256'))
    kl = io.open(os.path.join(ab, W.KEPT), encoding='utf-8').read().splitlines()
    io.open(os.path.join(ab, W.KEPT), 'w', encoding='utf-8',
            newline='\n').write('\n'.join(kl[:-1]) + '\n')
    PULL.write_manifest(ab)
    jobs_ab = os.path.join(tmp, 'jobs_ab.jsonl')
    io.open(jobs_ab, 'w', encoding='utf-8', newline='\n').write(
        json.dumps({'dir': os.path.abspath(ab), 'end_time': 'x',
                    'job_id': 'stand-in', 'phase': 'COMPLETED'}) + '\n')
    gA = lambda a_, j_: D.gate_A_lines(a_, rows_d, i1, i2, 'dev', sha, d,  # noqa: E731
                                       rehearse=False, jobs=j_)
    c8 = [('the devplay directory (match STAND-IN), real mode',
           gA(pa, jobs_am)[-1] == 'FAIL'),
          ('match matchlocal without job records', gA(am, jobs_none)[-1] == 'FAIL'),
          ('match matchlocal with job records (relative spelling)',
           gA(am, jobs_am)[-1] == 'PASS'),
          ('kept_pairs.csv not what kept_pairs() gives (absolute spelling of '
           'the job directory)', gA(ab, jobs_ab)[-1] == 'FAIL')]
    chk('C8', all(ok for _, ok in c8),
        '; '.join(f"{lab}: {'as required' if ok else 'WRONG'}" for lab, ok in c8))
    # C9: the queue's state of an id
    import dr4_wb1_real_queue as Q
    qd = os.path.join(tmp, 'qdata')
    os.makedirs(qd)
    std, lpp = (1, 2), (1, 2, 3)
    txt, tab, lp = Q.files_of('wb1qt', 31, qd)
    log = os.path.join(tmp, 'q.log')

    def setlog(lines):
        io.open(log, 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
    st = {}
    setlog([])
    st['todo'] = Q.state('qt', 'wb1qt', 31, log, std, lpp, qd)
    io.open(txt, 'w').write('x')
    np.savez(tab, STD=np.zeros(std))
    np.save(lp, np.zeros(lpp))
    setlog(['t end qt tag wb1qt exit 0; duration 1 min 0 s'])
    st['done'] = Q.state('qt', 'wb1qt', 31, log, std, lpp, qd)
    setlog(['t end qt tag wb1qt exit 1; duration 1 min 0 s'])
    st['failed (exit 1)'] = Q.state('qt', 'wb1qt', 31, log, std, lpp, qd)
    setlog(['t end qt tag wb1qt exit 0; duration 1 min 0 s',
            't GATES FAILED in qt; stops'])
    st['failed (gates)'] = Q.state('qt', 'wb1qt', 31, log, std, lpp, qd)
    np.save(lp, np.zeros((1, 2, 2)))
    setlog(['t end qt tag wb1qt exit 0; duration 1 min 0 s'])
    st['partial (lpp shape)'] = Q.state('qt', 'wb1qt', 31, log, std, lpp, qd)
    np.save(lp, np.zeros(lpp))
    os.remove(txt)
    st['partial (no text)'] = Q.state('qt', 'wb1qt', 31, log, std, lpp, qd)
    want = {'todo': 'todo', 'done': 'done', 'failed (exit 1)': 'failed',
            'failed (gates)': 'failed', 'partial (lpp shape)': 'partial',
            'partial (no text)': 'partial'}
    chk('C9', st == want, f"queue states of constructed cases: {st}")
    # C10: the real modes refuse rehearsal gates and other gate files
    r_ = subprocess.run([sys.executable, '-X', 'utf8', '-c',
                         "import sys; sys.path.insert(0, 'calcs'); "
                         "import dr4_wb1_real"], capture_output=True, cwd=ROOT,
                        env=dict(env_nu, WB1_SAMPLE='cand', WB1_LIST='v4',
                                 WB1R_GATE=gate))
    ok_a, why_a = W.gate_status(adir, gate, rehearse=False)
    why_a = scrub(why_a)
    try:
        D.write_gate('data/dr4_wb1_gate_A.txt', LA)
        wrote = True
    except AssertionError:
        wrote = False
    try:
        D.unblind('unblind-B1', pa, bd['B1'], None, rows_d, i1, i2, 'dev', sha,
                  d, g, os.path.join(tmp, 'ub_real'), rehearse=False)
        ub = 'ran'
    except (AssertionError, SystemExit) as ex:
        ub = f'refused ({str(ex)[:60]})'
    c10 = [(f'WB1R_GATE without the rehearsal switch refused at import',
            r_.returncode != 0),
           (f'the real gate check on a rehearsal gate: {why_a[:70]}', not ok_a),
           ('a rehearsal gate cannot be written to data/dr4_wb1_gate_A.txt',
            not wrote),
           (f'the real unblinding with the rehearsal gates: {ub}',
            ub.startswith('refused'))]
    chk('C10', all(ok for _, ok in c10), '; '.join(lab for lab, _ in c10))
    # C14 (PREREG-DR4-WB1.md, Section 4): fixed grids of q; no rebuild, no other table set
    import re
    import dr4_wb1_real_queue as Q
    env_q = {k: v for k, v in os.environ.items() if not k.startswith(('WB1', 'T3'))}
    env_q.update(WB1_SAMPLE='cand', WB1_LIST='v4')

    def qcli(*args):
        r_ = subprocess.run([sys.executable, '-X', 'utf8', 'calcs/dr4_wb1_real_queue.py']
                            + list(args), capture_output=True, text=True, cwd=ROOT,
                            env=env_q)
        return r_.returncode, r_.stdout
    rc_q, out_q = qcli('grids', 'q')
    rc_k, out_k = qcli('grids', 'k')
    rc_r, _ = qcli('grids', 'r', 'x')

    def sh(*args, **env_):
        r_ = subprocess.run([shutil.which('bash'), 'calcs/dr4_wb1_real.sh'] + list(args),
                            capture_output=True, text=True, cwd=ROOT,
                            env=dict(env_q, **env_))
        return r_.returncode, r_.stdout + r_.stderr

    rs0, o0 = sh('list')
    rs1, _ = sh('list', WB1R_FPMX='4.2,6.0')
    rs2, _ = sh('list', WB1R_RECORD='x')
    rk0, ok0 = sh('k', 'list')
    # refusals that end before any lock, gate or fit (the id test comes first)
    rk1, ok1 = sh('run', 'k674w10rnp31')
    rk2, ok2 = sh('k', 'run', 'q674w10rnp31')
    rk3, ok3 = sh('k', 'recover', 'k674w10r0p31')
    rk4, ok4 = sh('k', 'list', WB1R_ADIR=adir)

    def wrap(tag, **env_):
        e = dict(env_q, T3_TAG=tag, WB1R_ERR='real', WB1R_QUAL='dr4',
                 WB1R_KEEP='pull', WB1R_ADIR=adir)
        e.update(RR.real_env('wb1q674w15rnp31', W.GRID_Q))
        e.update(env_)
        e = {k: v for k, v in e.items() if v is not None}
        r_ = subprocess.run([sys.executable, '-X', 'utf8', 'calcs/dr4_wb1_real_run.py',
                             S9I], capture_output=True, text=True, cwd=ROOT, env=e)
        return r_.returncode, (r_.stderr.strip().split('\n') or [''])[-1]
    w1 = wrap('wb1q674w15rnp31', WB1_FPMX=W.GRID_H['FPMX'], WB1_FPMLOW='0.9')
    w2 = wrap('wb1q674w15rnp31', WB1_FPMX=W.GRID_Q['FPMX'], WB1_FPMLOW='0.9')
    w3 = wrap('wb1r674w15rnp31', WB1_FPMX=W.GRID_Q['FPMX'], WB1_FPMLOW='0.9')
    w4 = wrap('wb1q674w15rnp31', WB1_FPMX=W.GRID_Q['FPMX'], WB1_FPMLOW='0.9',
              T3_ETAWR='1.05,0.25')
    # set k through the wrapper: refused in class real, refused with a rehearsal gate
    # other than that of k (the stand-in gate of the checks, list f), refused for a
    # tag of k that is not nested
    w5 = wrap('wb1k674w15rnp31', WB1_FPMX=W.GRID_Q['FPMX'], WB1_FPMLOW='0.9')
    w6 = wrap('wb1k674w15rnp31', WB1_FPMX=W.GRID_Q['FPMX'], WB1_FPMLOW='0.9',
              WB1R_REHEARSE='1', WB1R_GATE=gate)
    w7 = wrap('wb1k674w15r0p31', WB1_FPMX=W.GRID_Q['FPMX'], WB1_FPMLOW='0.9',
              WB1R_REHEARSE='1', WB1R_GATE=gate, T3_RHO='0')
    w8 = wrap('wb1q674w15rnp31', WB1_FPMX=W.GRID_Q['FPMX'], WB1_FPMLOW='0.9',
              WB1R_REHEARSE='1', WB1R_GATE=gate)
    wcfg = [(nm, wrap('wb1q674w15rnp31', **ov)) for nm, ov in (
        ('rho 0 under a nested tag', dict(T3_RHO='0')),
        ("the boost table H730 under an H674 tag", dict(WB1_TABLE='data/efe_boost_be_h730.npy')),
        ('another depth setting', dict(WB1_DEPTH='off')),
        ('the coarse companion grid', dict(WB1_FCOMP='')),
        ('amplitude nodes 0,1', dict(WB1_NODES='0,1')),
        ('a stray loader switch (T3_PULLDIR)', dict(T3_PULLDIR='data/dr4_t3_pull')),
        ('the EDR3 sample', dict(WB1_SAMPLE='edr3')),
        ('another phase', dict(T3_PHASE='0')))]
    try:
        D.unblind('unblind-B1', pa, bd['B1'], None, rows_d, i1, i2, 'v4', sha, d,
                  dict(A=D.GATE_A, mark2=D.GATE_MARK2, B1=D.GATE_B1,
                       mark3=D.GATE_MARK3), 'data/dr4_wb1_data_B1',
                  rehearse=False, letter='r')
        ub_r = 'ran'
    except (SystemExit, AssertionError) as ex:
        ub_r = f'refused: {ex}'
    c14 = [('grids q = the twelve noise factors and the six companion-scale nodes', rc_q == 0
            and out_q.split() == ['FPMX=4.2,6.0,8.4,11.8,16.5', 'FPMLOW=0.9', 'WSX=',
                                  "WTS='10", "15", "20'", 'KW=0.25,0.35,0.5,0.7,1.0,1.4']),
           ('grids k = grids q', rc_k == 0 and out_k == out_q),
           ('the queue helper knows no other table set (grids r refused)', rc_r != 0),
           ('the queue lists the 108 ids of q', rs0 == 0
            and o0.count(' tag wb1q') == 108 and 'wb1r' not in o0 and 'wb1k' not in o0),
           ('the queue in its k mode lists the 36 nested ids of k and no id of q', rk0 == 0
            and ok0.count(' tag wb1k') == 36 and 'wb1q' not in ok0
            and all(re.fullmatch(r'k(674|730)w(10|15|20)rnp\d+', x.split()[0])
                    for x in ok0.splitlines() if ' tag wb1k' in x)),
           (f'class real refuses an id of k ({ok1[-35:]}), the k mode an id of q ({ok2[-35:]}) '
            f'and a tag of k that is not nested; the k mode refuses another pull A directory',
            rk1 == 2 and 'not an id of set q' in ok1 and rk2 == 2 and 'not an id of set k' in ok2
            and rk3 == 2 and rk4 == 2 and 'must be data/dr4_wb1_k_pullA' in ok4),
           (f'the wrapper refuses a wb1k tag in class real ({w5[1][-45:]}), with a gate other '
            f'than that of k ({w6[1][-45:]}), not nested ({w7[1][-45:]}); a wb1q tag in the '
            f'rehearsal class ({w8[1][-45:]})',
            w5[0] != 0 and 'wb1q' in w5[1] and w6[0] != 0 and 'set k: the gate' in w6[1]
            and w7[0] != 0 and 'nested ids of k' in w7[1] and w8[0] != 0 and 'wb1rr' in w8[1]),
           ('the queue refuses a grid variable (WB1R_FPMX)', rs1 == 2),
           ('the queue refuses WB1R_RECORD (no rebuild)', rs2 == 2),
           (f'the wrapper refuses tag wb1q with the forecast grids ({w1[1][-60:]})',
            w1[0] != 0 and 'configuration' in w1[1]),
           ('the wrapper refuses, each alone: ' + ', '.join(nm for nm, _ in wcfg),
            all(r_[0] != 0 and ('configuration' in r_[1] or 'WB1_SAMPLE' in r_[1]
                                 or 'the EDR3 sample' in r_[1])
                for _, r_ in wcfg)),
           (f"the wrapper passes the grid lock with q's grids and stops at the gate "
            f"({w2[1][-60:]})", w2[0] != 0 and 'gate of pull A not PASS' in w2[1]),
           (f'the wrapper refuses a weight outside q ({w4[1][-50:]})',
            w4[0] != 0 and 'configuration' in w4[1]),
           (f'the wrapper refuses a tag of another table set ({w3[1][-50:]})',
            w3[0] != 0 and 'wb1q' in w3[1]),
           (f'the real unblinding with a letter other than q: {ub_r[:70]}',
            ub_r.startswith('refused'))]
    chk('C14', all(ok for _, ok in c14), '; '.join(
        f"{lab}{'' if ok else ' WRONG'}" for lab, ok in c14))
    fq, fh = Q.figures(W.GRID_Q), Q.figures(W.GRID_H)
    fk = Q.figures(W.GRID_Q, nested_only=True)
    chk('C15', fq['nfpm'] == 12 and fh['nfpm'] == 10 and fq['runs'] == 108
        and fq['nkw'] == 6 and fh['nkw'] == 4 and fk['runs'] == 36
        and abs(fh['gb_run'] - 0.708) < 0.01 and abs(fq['gb_run']/fh['gb_run'] - 1.8) < 0.01,
        f"the queue's own figures from the shapes: q {fq['gb_run']:.2f} GB per run, "
        f"{fq['gb_all']:.0f} GB in all, at most about {fq['min_run']:.0f} min per run, "
        f"{fq['h_all']:.1f} h in all ({fq['h_nested']:.1f} h nested); k (36 nested ids) "
        f"{fk['gb_all']:.0f} GB, {fk['h_all']:.1f} h; h for "
        f"comparison {fh['gb_run']:.2f} GB per run, {fh['gb_all']:.0f} GB")
    # C16 needs a machine on which no fit of calcs/dr4_wb1_real_run.py lives: the
    # queue's process test is machine-wide by design, so every run of the stand-in
    # trees would be refused while a table set is being built
    n_fit = fits_alive_count()
    if n_fit:
        chk('C16', False, f"NOT RUN: {n_fit} process(es) of calcs/dr4_wb1_real_run.py alive "
            f"on the machine (the queue's process test refuses every tree while a fit "
            f"lives); run it alone when none is: py -X utf8 calcs/dr4_wb1_real_checks.py "
            f"c16 <scratch dir>")
    else:
        check_c16(tmp, W)
    # C17 (points 3, 4, 5): locks of the data side before the attempt
    c17 = []

    def ub(tag_, **kw):
        a_ = dict(mode='unblind-B1', b1=bd['B1'], rows=rows_d, i1=i1, i2=i2, sha=sha,
                  gates=g, pre=os.path.join(tmp, f'rehearsal_c17_{tag_}'))
        a_.update(kw)
        try:
            D.unblind(a_['mode'], pa, a_['b1'], None, a_['rows'], a_['i1'], a_['i2'],
                      'dev', a_['sha'], d, a_['gates'], a_['pre'], rehearse=True)
            res_ = 'ran'
        except SystemExit as ex:
            res_ = scrub(f'refused: {ex}')
        nothing = not any(os.path.exists(a_['pre'] + x) for x in ('.attempt', '_status.txt'))
        return res_, nothing
    rows_sw = rows_d.copy()
    rows_sw[[0, 1]] = rows_sw[[1, 0]]
    for lab, kw in (('two catalogue rows swapped', dict(rows=rows_sw)),
                    ('a list hash that is not the identifiers\'', dict(sha='0' * 64))):
        r_, n_ = ub(lab.split()[0], **kw)
        c17.append((f'{lab}: {r_[:60]}', r_.startswith('refused: the candidate list') and n_))
    try:
        D.gate_A_lines(pa, rows_sw, i1, i2, 'dev', sha, d, rehearse=True)
        gA_sw = 'ran'
    except SystemExit:
        gA_sw = 'refused'
    c17.append(('gate A with two catalogue rows swapped: ' + gA_sw, gA_sw == 'refused'))
    for lab, how in (('pullB.vot missing', 'vot'), ('reconcile.txt INCOMPLETE', 'inc'),
                     ('reconcile.txt missing', 'none')):
        bx = os.path.join(tmp, f'B1_{how}')
        shutil.copytree(bd['B1'], bx)
        os.remove(os.path.join(bx, 'MANIFEST.sha256'))
        if how == 'vot':
            os.remove(os.path.join(bx, 'pullB.vot'))
        elif how == 'inc':
            io.open(os.path.join(bx, 'reconcile.txt'), 'w').write('x\nINCOMPLETE\n')
        else:
            os.remove(os.path.join(bx, 'reconcile.txt'))
        PULL.write_manifest(bx)
        man_x, _ = PULL.verify_manifest(bx)
        r_, n_ = ub(how, b1=bx)
        c17.append((f'{lab}: {r_[:70]}', r_.startswith('refused') and n_))
    nolist = os.path.join(tmp, 'gate_mark2_without_list.txt')
    io.open(nolist, 'w', encoding='utf-8', newline='\n').write(''.join(
        x + '\n' for x in io.open(g['mark2'], encoding='utf-8').read().splitlines()
        if not x.startswith('list: ')))
    r_, n_ = ub('nolist', gates=dict(g, mark2=nolist))
    c17.append((f'a mark-2 gate without its list line: {r_[:60]}', r_.startswith('refused')
                and 'list: f' in r_ and n_))
    # devdata's guard, probed with names that are never real and cannot land
    # on a real file: a basename of the data side's form in tmp, and a plain
    # name in data/ (its output is opened exclusively in any case)
    for probe in (os.path.join(tmp, 'dr4_wb1_data_c17_probe.npz'),
                  os.path.join(ROOT, 'data', 'c17_probe_never_written.npz')):
        rd_ = subprocess.run([sys.executable, '-X', 'utf8', 'calcs/dr4_wb1_data.py', 'devdata',
                              tmp, '1', 'dr4', probe], capture_output=True, text=True, cwd=ROOT)
        c17.append((f'devdata to {scrub(probe)[-40:]}: refused', rd_.returncode != 0
                    and 'refused' in rd_.stderr and not os.path.exists(probe)))
    # the table-set letter k (rulings Q): a rehearsal letter, never a real one
    try:
        D.gate_A_lines(pa, rows_d, i1, i2, 'dev', sha, d, rehearse=False, letter='k')
        gk_real = 'ran'
    except (SystemExit, AssertionError):
        gk_real = 'refused'
    c17.append((f"the letter k: a rehearsal letter ({D.REH_LETTERS}); a real gate with it "
                f"{gk_real}", 'k' in D.REH_LETTERS and gk_real == 'refused'))
    chk('C17', all(ok for _, ok in c17), '; '.join(
        f"{lab}{'' if ok else ' WRONG'}" for lab, ok in c17))
    # C18 (point 7): the fill-value branch of the radial-velocity rule
    class Cat:
        def __init__(self, cols):
            import types
            self._c = cols
            self.columns = types.SimpleNamespace(names=list(cols))

        def __getitem__(self, k):
            return self._c[k]

        def __len__(self):
            return 4
    nan = np.nan
    cat = Cat(dict(dr2_radial_velocity1=np.array([5.0, 5.0, 5.0, nan]),
                   dr2_radial_velocity_error1=np.array([1.0, 1e20, nan, 1.0]),
                   dr2_radial_velocity2=np.array([7.0, 7.0, 1e20, 7.0]),
                   dr2_radial_velocity_error2=np.array([1.0, 1.0, 1.0, 1.0])))
    Bc = dict(radial_velocity=np.array([nan] * 8), radial_velocity_error=np.array([nan] * 8))
    st_rows = {'1': np.array([0, 1, 2, 3]), '2': np.array([4, 5, 6, 7])}
    view, cnt = D.rv_view(cat, np.arange(4), st_rows, Bc, 'dr4')
    v1 = np.asarray(view['dr2_radial_velocity1'])
    v2 = np.asarray(view['dr2_radial_velocity2'])
    chk('C18', np.isfinite(v1[0]) and np.isnan(v1[1]) and np.isnan(v1[2]) and np.isnan(v1[3])
        and np.isfinite(v2[0]) and np.isfinite(v2[1]) and np.isnan(v2[2]) and np.isfinite(v2[3])
        and cnt['star 1: none'] == 3 and cnt['star 1: catalogue only'] == 1,
        f"constructed rows, no DR4 value: catalogue value with a finite error kept; with "
        f"the 1e20 fill as error, a missing error, or a missing value: none; a 1e20 "
        f"value: none; counts {cnt}")
    # C4: the builder files name nothing of the motions
    bad = []
    for f in ('calcs/dr4_wb1_real.py', 'calcs/dr4_wb1_real_run.py',
              'calcs/dr4_wb1_real.sh', 'calcs/dr4_wb1_real_queue.py'):
        s = io.open(f, encoding='utf-8').read()
        for w in ('pullB', 'dr4_wb1_data', "'pmra'", "'pmdec'", '"pmra"',
                  'radial_velocity', 'dr4_wb1_data_'):
            if w in s:
                bad.append((f, w))
    chk('C4', not bad, "the builder files name no pull B, no dr4_wb1_data, no "
        "proper-motion or radial-velocity column" + (f": {bad}" if bad else ''))
    after = {g_: os.path.exists(g_) for g_ in real_gates}
    chk('C11', after == before and not any(after.values()),
        f"no real gate file exists before or after the checks: {after}")
    nf = sum(1 for _, c in RES if not c)
    P(f"\n{len(RES)} checks, {len(RES) - nf} PASS, {nf} FAIL")
    io.open(out, 'x', encoding='utf-8', newline='\n').write('\n'.join(L_) + '\n')
    print(f"written {out}")


def standin_k():
    """the stand-in pull A of the rehearsal set k (rulings Q) and its
    rehearsal gate naming set k: data/dr4_wb1_k_pullA and
    data/dr4_wb1_k_gate_A.txt (make_standin: the forecast errors and the
    catalogue's EDR3 ruwe of the v4 candidates; no motion); refuses if either
    exists"""
    os.chdir(ROOT)
    os.environ.update(WB1_SAMPLE='cand', WB1_LIST='v4')
    for k_ in [k for k in os.environ if k.startswith('WB1R_')]:
        os.environ.pop(k_)
    import dr4_wb1_real as W
    adir = 'data/dr4_wb1_k_pullA'
    for x in (adir, W.K_GATE):
        if os.path.exists(x):
            raise SystemExit(f'{x} exists; nothing is overwritten')
    from astropy.io import fits
    d = fits.open('data/edr3_binaries.fits.gz', memmap=False)[1].data
    adir_, gate, LA, _, _, _ = make_standin('data', 'dr4_wb1_k_pullA', d, letter='k',
                                            gate=W.K_GATE)
    ok, why = W.gate_status(adir_, gate=gate, rehearse=True)
    glines = io.open(gate, encoding='utf-8').read().splitlines()
    print(f"set k: stand-in pull A {adir}, gate {W.K_GATE}: {LA[-1]}; gate_status "
          f"(rehearsal) {'PASS' if ok else 'NOT PASS ' + why}; line 'list: k' "
          f"{'present' if 'list: k' in glines else 'MISSING'}; marker "
          f"{'present' if W.MARK in glines else 'MISSING'}")
    sys.exit(0 if ok and LA[-1] == 'PASS' and 'list: k' in glines else 1)


if __name__ == '__main__':
    a = sys.argv[1:]
    if len(a) == 3 and a[0] == 'dump':
        for k_, v_ in H_ENV.items():
            os.environ.setdefault(k_, v_)
        dump(a[1], a[2])
    elif len(a) in (2, 3) and a[0] == 'all':
        main_all(*a[1:])
    elif len(a) == 2 and a[0] == 'c16':
        os.chdir(ROOT)
        os.makedirs(a[1], exist_ok=False)
        os.environ.update(WB1_SAMPLE='cand', WB1_LIST='v4')
        for k_ in [k for k in os.environ if k.startswith('WB1R_')]:
            os.environ.pop(k_)
        import dr4_wb1_real as W_
        n_ = fits_alive_count()
        if n_:
            raise SystemExit(f'c16: {n_} fit(s) alive on the machine; not run')
        check_c16(a[1], W_)
        for ln in L_:
            print(ln)
        sys.exit(0 if all(ok for _, ok in RES) else 1)
    elif a == ['standin-k']:
        standin_k()
    elif len(a) == 3 and a[0] == 'cmp':
        A_ = json.load(io.open(a[1], encoding='utf-8'))
        B_ = json.load(io.open(a[2], encoding='utf-8'))
        dif = [k for k in sorted(set(A_) | set(B_)) if A_.get(k) != B_.get(k)]
        print(f"{len(dif)} of {len(set(A_) | set(B_))} keys differ: {dif}")
    else:
        raise SystemExit(__doc__)
