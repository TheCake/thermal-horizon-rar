# -*- coding: utf-8 -*-
"""
WB2: the check files of the decision program calcs/dr4_wb2_decide.py, built from outputs already on disk
(no fit, no table, no random number here).

  py -X utf8 calcs/dr4_wb2_checks.py identity   -> data/dr4_wb2_identity.txt
      I1  the identity-mode b1 (data/dr4_wb2id_decide_b1_all.txt) against WB1's stopped b1
          (data/dr4_wb1_decide_b1_all.txt): the edge-rule lines (WB1 L120-145) to every printed digit, and every
          other line of the record except the clock, the run time, the program hash, the result name and the
          configuration line
      I2  the identity gates in identity mode: data/dr4_wb2id_decide_trial_gatefull.txt (139 of 139, as
          data/dr4_wb1_decide_trial_gatefull.txt) and its G1 / G2 lines equal to WB1's record
      I3  one error-rate sky (truth N, sky 0) read by both programs with the same seeds: T, word, word with the wider
          box, goodness-of-fit p, letters equal bit for bit (WB1: the work part of its real rates run; WB2 identity:
          its own work part)
  py -X utf8 calcs/dr4_wb2_checks.py newmode    -> data/dr4_wb2_newmode.txt
      the WB2 close-pair posterior (step `setting`, weights 0.10-0.20, clean strata Q1-Q2, box (0, 0.35);
      data/dr4_wb2_decide_trial_setting.txt) against the independent computation of data/dr4_wb1_look_fit.txt,
      variant (b), box (0.0, 0.35): every printed share to three decimals, the strata outside the clean fit included.
  py -X utf8 calcs/dr4_wb2_checks.py prior      -> data/dr4_wb2_prior.txt
      the companion prior of Test 4 (calcs/dr4_wb2_test4.py sector_pairs) against the read's
      (calcs/dr4_wb2_decide.py box_pairs) on both f_c grids and the boxes (0, 0.35), (0, 0.45), (0.10, 0.35):
      the same pairs in the same order and the same log prior to 1e-12 (both modules imported in identity mode,
      WB2_AS_WB1=1: the two functions take the box and the grid as arguments, the mode does not enter them).
Never overwrites a file. A work directory under private/ is shown as <T>.
"""
import glob
import hashlib
import io
import os
import pickle
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, 'data')
LINES, CHK = [], []


def p(s=''):
    LINES.append(str(s))
    print(s, flush=True)


def chk(name, ok, txt):
    CHK.append((name, bool(ok)))
    p(f'{name} {"PASS" if ok else "FAIL"}: {txt}')


def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def rd(name):
    return io.open(os.path.join(D, name), encoding='utf-8').read().split('\n')


def shown(path):
    """a path relative to the repository; one inside a private work directory is shown as <T>/name"""
    r = os.path.relpath(path, ROOT).replace(os.sep, '/')
    return '<T>/' + os.path.basename(path) if r.startswith('private/') else r


def finish(outname):
    n = sum(ok for _, ok in CHK)
    p(f'checks: {n} of {len(CHK)} PASS')
    out = os.path.join(D, outname)
    if os.path.exists(out):
        sys.exit(f'{out} exists; nothing overwritten')
    io.open(out, 'w', encoding='utf-8', newline='\n').write('\n'.join(LINES) + '\n')
    print(f'written {out} SHA-256 {sha(out)}')


def identity():
    p('WB2 IDENTITY CHECKS (calcs/dr4_wb2_checks.py identity): calcs/dr4_wb2_decide.py with WB2_AS_WB1=1 against WB1.')
    for f in ('calcs/dr4_wb1_decide.py', 'calcs/dr4_wb2_decide.py', 'calcs/dr4_wb2_cfg.json'):
        p(f'  {f} SHA-256 {sha(os.path.join(ROOT, f))}')
    # I1
    a, b = rd('dr4_wb1_decide_b1_all.txt'), rd('dr4_wb2id_decide_b1_all.txt')
    p(f'  inputs: data/dr4_wb1_decide_b1_all.txt {sha(os.path.join(D, "dr4_wb1_decide_b1_all.txt"))}; '
      f'data/dr4_wb2id_decide_b1_all.txt {sha(os.path.join(D, "dr4_wb2id_decide_b1_all.txt"))}')
    edge = a[119:144]                                   # WB1 L120-144 (L145 is the run time with the program hash)
    p(f'  WB1 L145, left out of I1-edge-lines (it differs by construction): {a[144][:60]}...')
    i = next((k for k in range(len(b)) if b[k:k + len(edge)] == edge), None)
    chk('I1-edge-lines', i is not None, f'WB1 L120-144 ({len(edge)} lines: the counts check, the edge rule, its clauses, the growth, '
        f'the verdict B1: STOP, the audit, the check count) found as one identical block in the identity record'
        + (f' at L{i + 1}' if i is not None else ''))
    skip = re.compile(r'^(configuration calcs/dr4_wb2_cfg\.json|run time |result data/|gate to be written)')
    clock = re.compile(r'Machine clock \d{4}-\d\d-\d\d \d\d:\d\d:\d\d UTC')
    na = [clock.sub('<clock>', x) for x in a if not skip.match(x)]
    nb = [clock.sub('<clock>', x) for x in b if not skip.match(x)]
    diff = [k for k in range(max(len(na), len(nb))) if k >= len(na) or k >= len(nb) or na[k] != nb[k]]
    chk('I1-whole-record', not diff, f'every other line of the two records ({len(na)} / {len(nb)} lines, without the '
        'clock, the run time with the program hash, the result name and the configuration line) identical'
        + (f'; first difference {na[diff[0]] if diff[0] < len(na) else None!r} / {nb[diff[0]] if diff[0] < len(nb) else None!r}'
           if diff else ''))
    pa, pb = (pickle.load(open(os.path.join(D, n), 'rb')) for n in ('dr4_wb1_decide_b1_all.pkl', 'dr4_wb2id_decide_b1_all.pkl'))
    same = all(pa[k] == pb[k] for k in ('box', 'grown', 'stops', 'stopped_by', 'verdict', 'b1_close_sha256', 'units'))
    same = same and pa['inputs']['tables'] == pb['inputs']['tables'] and pa['inputs']['mark2'] == pb['inputs']['mark2']
    chk('I1-result', same, f'the two b1 results: verdict {pa["verdict"]} / {pb["verdict"]}; box, growth, stops, '
        'close-bin hash, tables hash and mark-2 input equal')
    # I2
    for nm, want in (('gatefull', 139), ('gate4ql', 26)):
        fa, fb = f'dr4_wb1_decide_trial_{nm}.txt', f'dr4_wb2id_decide_trial_{nm}.txt'
        if not os.path.exists(os.path.join(D, fb)):
            p(f'  I2-{nm}: data/{fb} absent (not run)')
            continue
        a, b = rd(fa), rd(fb)
        ca = [x for x in a if x.startswith('checks: ')]
        cb = [x for x in b if x.startswith('checks: ')]
        chk(f'I2-{nm}-count', cb == [f'checks: {want} of {want} PASS'] and ca == cb,
            f'WB1 {ca}; identity mode {cb}')
        keep = re.compile(r'^(  as DR4 |  G1 |  G2 |  L1 |gatefull|gate4ql)')
        ka = [x for x in a if keep.match(x)]
        kb = [x for x in b if keep.match(x)]
        chk(f'I2-{nm}-lines', ka == kb and len(ka) > 0, f'{len(ka)} result lines of WB1\'s record, {len(kb)} of the '
            'identity record: ' + ('identical' if ka == kb else 'DIFFER'))
    # I3
    wa = glob.glob(os.path.join(D, 'dr4_wb1_decide_rates_work_*', 'rates_N_0_25.pkl'))
    wb = glob.glob(os.path.join(D, 'dr4_wb2id_decide_rates_work_*', 'rates_N_0_1.pkl'))
    if len(wa) != 1 or len(wb) != 1:
        chk('I3-inputs', False, f'work parts WB1 {wa}, identity {wb}')
    else:
        xa, xb = pickle.load(open(wa[0], 'rb')), pickle.load(open(wb[0], 'rb'))
        ra = [r for r in xa['res'] if r['k'] == 0][0]
        rb = xb['res'][0]
        keys = ('k', 'delta', 'd', 'status', 'stopped_by', 'word', 'side_word', 'gof', 'gof_stop', 'DETECTION',
                'SUPPORT', 'LIMIT')
        ta, tb = [float(t) for t in ra['T']], [float(t) for t in rb['T']]
        okk = all(ra[k] == rb[k] for k in keys) and ta == tb
        chk('I3-rates-sky', okk and xa['tables'] == xb['tables'],
            f'error-rate truth N sky 0 (seed {20261223 + 40_000_000}): T {ta!r} / {tb!r} (equal as floats: '
            f'{ta == tb}); word {ra["word"]} / {rb["word"]}; wider box {ra["side_word"]} / {rb["side_word"]}; '
            f'goodness of fit {ra["gof"]} / {rb["gof"]}; letters D/S/L {ra["DETECTION"]}/{ra["SUPPORT"]}/{ra["LIMIT"]} / '
            f'{rb["DETECTION"]}/{rb["SUPPORT"]}/{rb["LIMIT"]}; tables hash equal {xa["tables"] == xb["tables"]}')
    finish('dr4_wb2_identity.txt')


def blocks_look():
    """data/dr4_wb1_look_fit.txt, variant (b), box (0.0, 0.35): {unit: {label: shares}}"""
    t = rd('dr4_wb1_look_fit.txt')
    i0 = next(k for k, x in enumerate(t) if x.startswith('VARIANT (b)'))
    i1 = next(k for k in range(i0, len(t)) if t[k].startswith('  box f_c (0.0, 0.35)'))
    res, unit = {}, None
    for x in t[i1 + 1:]:
        m = re.match(r'^    (H0 \d+ half [AB]):', x)
        if m:
            unit = m.group(1)
            res[unit] = {}
            continue
        m = re.match(r'^      (\(passenger\) )?([^:]+): (.*?)(  <- .*)?$', x)
        if m and unit:
            lab = m.group(2).strip()
            if lab.startswith('f_c Q'):
                continue
            res[unit][(bool(m.group(1)), lab)] = m.group(3).strip()
            continue
        if not x.startswith('      '):
            break
    return res


def blocks_setting(name):
    t = rd(name)
    res, unit = {}, None
    for x in t:
        m = re.match(r'^  edge rule  (H0 \d+) r n (half [AB]):', x)
        if m:
            unit = f'{m.group(1)} {m.group(2)}'
            if unit in res:
                break                                   # only the first box
            res[unit] = {}
            continue
        m = re.match(r'^    (\(given the clean fit\) )?([^:]+): (.*)$', x)
        if m and unit:
            res[unit][(bool(m.group(1)), m.group(2).strip())] = m.group(3).strip()
    return res


def newmode(setting_name='dr4_wb2_decide_trial_setting_final.txt', b1pkl=None):
    p('WB2 NEW-MODE CHECK (calcs/dr4_wb2_checks.py newmode): the close-pair posterior of calcs/dr4_wb2_decide.py in '
      'WB2 settings (clean strata Q1-Q2, box (0, 0.35) from the start, weights 0.10-0.20: the tables that exist), '
      'step `setting` (data/dr4_wb2_decide_trial_setting.txt), against data/dr4_wb1_look_fit.txt variant (b), '
      'box (0.0, 0.35), by calcs/dr4_wb1_look_fit.py (an independent posterior; its step 1 checks it against the '
      'program\'s amp_posteriors).')
    for f in ('calcs/dr4_wb2_decide.py', 'calcs/dr4_wb2_cfg.json', 'data/' + setting_name,
              'data/dr4_wb1_look_fit.txt', 'calcs/dr4_wb1_look_fit.py'):
        p(f'  {f} SHA-256 {sha(os.path.join(ROOT, f))}')
    prog = [x for x in rd(setting_name) if x.startswith('run time ')]
    chk('newmode-program', bool(prog) and sha(os.path.join(ROOT, 'calcs', 'dr4_wb2_decide.py')) in prog[-1],
        f'the setting record was written by the current program ({prog[-1] if prog else None})')
    L, S = blocks_look(), blocks_setting(setting_name)
    chk('newmode-units', sorted(L) == sorted(S) and len(L) == 4, f'units look {sorted(L)}, setting {sorted(S)}')
    for u in sorted(L):
        bad = [(k, L[u][k], S[u].get(k)) for k in L[u] if S[u].get(k) != L[u][k]]
        extra = [k for k in S.get(u, {}) if k not in L[u]]
        chk(f'newmode-{u.replace(" ", "")}', not bad and not extra and len(L[u]) >= 9,
            f'{len(L[u])} marginal lines (eccentricity weight, far-star fraction, companion motion scale, second '
            f'width, f_c, noise factor and spread of Q1, Q2, and of Q3, Q4 given the clean fit) equal to three '
            f'decimals; eccentricity weight {S.get(u, {}).get((False, "eccentricity weight"))}'
            + (f'; DIFFER {bad[:3]}' if bad else '') + (f'; extra {extra}' if extra else ''))
    top = [S[u].get((False, 'eccentricity weight'), '').split()[-1] for u in sorted(S)]
    chk('newmode-weight-top', all(x == '0.2:1.000' for x in top) and len(top) == 4,
        f'the eccentricity weight on its top node 0.20 in all four (table set, half): {top}')
    if b1pkl:
        # M1 (PREREG-DR4-WB2.md, section 3, item 5): a WB2-mode close-pair result holds the full joint (no slice): no held factor, and the
        # conditional of each stratum's noise factor spread over more than one node
        B = pickle.load(open(b1pkl, 'rb'))
        p(f'  WB2-mode b1 result {shown(b1pkl)} SHA-256 {sha(b1pkl)} (a stand-in of class {B.get("cls")})')
        import numpy as np
        held, spread = [], {}
        for key, cp in B['posterior'].items():
            for k2, nd in cp['nodes'].items():
                held.append(nd.get('fpm_fix'))
                for q, c in nd['cond'].items():
                    m = np.exp(c).sum(axis=(0, 2, 3, 4)) if np.isfinite(c).any() else None
                    if m is not None:
                        spread[q] = max(spread.get(q, 0), int((m > 1e-6).sum()))
        chk('newmode-M1-not-held', B['posterior'] and all(h is None for h in held) and all(v > 1 for v in spread.values()),
            f'{len(held)} (f_c, weight) cells of {len(B["posterior"])} posteriors, every slice marker None; the largest '
            f'number of noise-factor nodes with conditional mass above 1e-6 per stratum {spread}')
    finish('dr4_wb2_newmode.txt')


def prior():
    """G1: Test 4's companion prior = the read's (flat over the kept (f_c, f_w) pairs)"""
    os.environ['WB2_AS_WB1'] = '1'          # the import of calcs/dr4_wb2_test4.py refuses while the configuration holds NOT FIXED
    sys.path.insert(0, os.path.join(ROOT, 'calcs'))
    import numpy as np
    import dr4_wb2_decide as Dd
    _keep = sys.stdout                       # the test4 module rewraps stdout: the old wrapper must not close the buffer
    import dr4_wb2_test4 as T4
    T4._KEEP_STDOUT = _keep
    p('WB2 CHECK prior (calcs/dr4_wb2_checks.py prior): Test 4\'s companion prior (calcs/dr4_wb2_test4.py sector_pairs) '
      'against the read\'s (calcs/dr4_wb2_decide.py box_pairs): the same (f_c, f_w) pairs in the same order, the same '
      'log prior to 1e-12. Both modules imported in identity mode (the functions take box and grid as arguments).')
    for f in ('calcs/dr4_wb2_decide.py', 'calcs/dr4_wb2_test4.py', 'calcs/dr4_wb2_cfg.json'):
        p(f'  {f} SHA-256 {sha(os.path.join(ROOT, f))}')
    for gname, grid in (('coarse', T4.FC_COARSE), ('fine', T4.FC_FINE)):
        for box in ((0.0, 0.35), (0.0, 0.45), (0.10, 0.35)):
            pa, la = Dd.box_pairs(box, dict(fcgrid=grid))
            pb, lb = T4.sector_pairs(grid, box)
            ok = pa == pb and len(la) == len(lb) and len(pa) > 0 and float(np.max(np.abs(np.asarray(la) - lb))) <= 1e-12
            per = {}
            for i, _ in pb:
                per[grid[i]] = per.get(grid[i], 0) + 1
            chk(f'prior-{gname}-{box[0]:g}-{box[1]:g}', ok,
                f'{len(pa)} / {len(pb)} pairs, same order {pa == pb}; log prior {la[0]:.12f} / {lb[0]:.12f} (= -log '
                f'{len(pb)}); kept f_w per f_c {dict(sorted(per.items()))}')
    finish('dr4_wb2_prior.txt')


RATES1_SIZES = ['--nref', '20', '--ngof', '20']
RATES1_TRUTHS = ('N', 'CT1', 'CT08', 'N-ecc', 'CT1-ecc2', 'N-wq', 'CT1-wl')


def _run(argv, env, log):
    import subprocess
    e = dict(os.environ, **env)
    r = subprocess.run([sys.executable, '-X', 'utf8'] + argv, cwd=ROOT, env=e, capture_output=True, text=True,
                       encoding='utf-8', errors='replace')
    io.open(log, 'a', encoding='utf-8').write(f'$ {" ".join(argv)}\n{r.stdout}\n{r.stderr}\n')
    return r


def standin(T):
    """(own process) the stand-in close pairs of class rehearsal: one sky drawn from the wb1k tables (weights
    0.10-0.20, H0 67.4, half the pairs from each half) at central nodes, the close bin only, with a stand-in gate A and mark-2 gate"""
    sys.path.insert(0, os.path.join(ROOT, 'calcs'))
    import dr4_wb2_decide as Dd
    import numpy as np
    cfg = Dd.cfg_of('k')
    halves, cq = Dd.unit_tables(cfg, 674, 'n')
    fc = list(cfg['fcgrid'])
    ic = [i for i, x in enumerate(fc) if abs(x - 0.20) < 1e-9][0]
    g = list(cfg['fpmgrid'])
    tr = dict(a=cfg['amps'].index(0.0), ic=ic, iw=ic, ff=0, kw=list(cfg['kwgrid']).index(0.5),
              ws=list(cfg['wsgrid']).index(0.0), node={0: (g.index(1.2), 1), 1: (g.index(1.8), 1),
                                                         2: (g.index(3.0), 1), 3: (g.index(3.0), 1)})
    c, pl = Dd.mock_sky(halves['A'][0.15], tr, cq, 20261299, mix=(halves['B'][0.15], tr))   # both halves
    lsha = Dd.sha256_text('rates1 stand-in list')
    g2 = os.path.join(T, 'standin_gate_mark2.txt')
    io.open(g2, 'w', encoding='utf-8', newline='\n').write('kind: mark2\n' + Dd.MARK + '\nstand-in\nPASS\n')
    ga = os.path.join(T, 'standin_gate_A.txt')
    io.open(ga, 'w', encoding='utf-8', newline='\n').write('\n'.join(
        ['kind: A', Dd.MARK, 'gate A (stand-in)', 'list: k', 'candidate_list: v4-rehearsal', f'list_sha256: {lsha}',
         f'manifest_sha256: {Dd.sha256_text("rehearsal manifest A")}', 'PASS']) + '\n')
    Dd.write_rehearsal_data(T, c, pl, lsha, 'k', 'B1', gates={'mark2': g2})
    print(f'stand-in sky: close pairs per stratum {[int(c[q, 0].sum()) for q in range(4)]}; truth f_c 0.20, weight 0.15, '
          'far-star 0.05, scale 0.5, second width 0, half the pairs from each half, noise 1.2/1.8/3.0/3.0, spread 0.1')


def t4_probe():
    """(own process, WB2_CFG set) A1 at the level of the clause functions: one constructed sky whose only failing
    clause is the sign of T_4"""
    sys.path.insert(0, os.path.join(ROOT, 'calcs'))
    import dr4_wb2_decide as Dd
    import numpy as np
    up = dict(word='LIKE THE LAW', T=30.0, Tq=np.array([5.0, 4.0]), T4=-1.0)
    dn = dict(word='LIKE NEWTON', T=-30.0, Tq=np.array([-5.0, -4.0]), T4=+1.0)
    cu, cd = Dd.conjunctions([up]), Dd.conjunctions([dn])
    ok_c = Dd.conjunctions([dict(up, T4=+1.0)])
    print(f'T4PROBE t4_clause={Dd.T4_CLAUSE} identity={Dd.WB2_ID}: upward sky (T +30, T_q +5/+4, T_4 -1) DETECTION '
          f'{cu["DETECTION"]} SUPPORT {cu["SUPPORT"]} candidate {Dd.candidate([up], "DETECTION")}; downward sky (T -30, '
          f'T_q -5/-4, T_4 +1) LIMIT {cd["LIMIT"]} candidate {Dd.candidate([dn], "DETECTION")}; the same upward sky with '
          f'T_4 +1: DETECTION {ok_c["DETECTION"]}')


def rates1(T):
    """M7: one WB2 error-rate sky per truth, end to end, at small reference size, from a stand-in close-pair result of
    the program's own b1 step in class rehearsal (stand-in close pairs drawn from the k tables, weights 0.10-0.20);
    everything is written in T (class rehearsal writes no real name: out_path, work and gates go to --tmp); only
    data/dr4_wb2_rates1.txt is written in data/. Also A1 (the T_4 clause, both values) at the level of the clause functions"""
    if os.path.exists(T):
        sys.exit(f'{T} exists; rates1 makes its own directory')
    os.makedirs(T)
    log = os.path.join(T, 'steps.log')
    p('WB2 CHECK rates1 (calcs/dr4_wb2_checks.py rates1): the WB2 error-rate path end to end, one sky per truth, '
      f'reference skies {RATES1_SIZES[1]} a side, goodness of fit {RATES1_SIZES[3]} skies; class rehearsal, work directory '
      f'<T> (a new directory of its caller, deleted by it); stand-in close pairs (NOT the real ones).')
    for f in ('calcs/dr4_wb2_decide.py', 'calcs/dr4_wb2_cfg.json', 'calcs/dr4_wb2_checks.py'):
        p(f'  {f} SHA-256 {sha(os.path.join(ROOT, f))}')
    cfgs = {}
    for v in (True, False):
        cp = os.path.join(T, f'cfg_t4_{str(v).lower()}.json')
        io.open(cp, 'w', encoding='utf-8', newline='\n').write(
            '{"clean": [0, 1], "weights": [0.10, 0.15, 0.20], "box": [0.0, 0.35], "t4_clause": %s}\n' % str(v).lower())
        cfgs[v] = cp
    # A1
    probes = {}
    for nm, env in (('true', dict(WB2_CFG=cfgs[True])), ('false', dict(WB2_CFG=cfgs[False])),
                    ('identity', dict(WB2_CFG=cfgs[False], WB2_AS_WB1='1'))):
        r = _run([os.path.abspath(__file__), '_t4'], env, log)
        line = [x for x in r.stdout.split('\n') if x.startswith('T4PROBE')]
        probes[nm] = line[0] if line else f'NO OUTPUT (exit {r.returncode}): {r.stderr[-300:]}'
        p(f'  {nm}: {probes[nm]}')
    chk('A1-t4-false', 'DETECTION True SUPPORT True candidate DETECTION' in probes['false']
        and 'LIMIT True candidate LIMIT' in probes['false'],
        'with t4_clause false a sky whose only failing clause is the sign of T_4 gets its letter (upward and downward)')
    chk('A1-t4-true', 'DETECTION False SUPPORT False candidate None' in probes['true'] and 'LIMIT False candidate None'
        in probes['true'] and 'with T_4 +1: DETECTION True' in probes['true'],
        'with t4_clause true it does not (and with T_4 of the right sign it does)')
    chk('A1-identity', 'DETECTION False SUPPORT False candidate None' in probes['identity'] and 'identity=True' in probes['identity'],
        'identity mode ignores the key (configuration false, behaviour WB1\'s)')
    env = dict(WB2_CFG=cfgs[True])
    r = _run([os.path.abspath(__file__), '_standin', T], env, log)
    p('  ' + (r.stdout.strip().split('\n')[-1] if r.returncode == 0 else f'stand-in FAILED: {r.stderr[-400:]}'))
    cls = ['--rehearsal', '--tmp', T, '--list', 'k']
    dec = os.path.join(ROOT, 'calcs', 'dr4_wb2_decide.py')
    t0 = __import__('time').time()
    r = _run([dec, 'b1'] + cls + ['--hs', '674', '--units', 'all', '--data', os.path.join(T, 'rehearsal_data_B1.npz'),
                                  '--pairs', os.path.join(T, 'rehearsal_data_B1_pairs.csv'),
                                  '--gate-a', os.path.join(T, 'standin_gate_A.txt'),
                                  '--gate-mark2', os.path.join(T, 'standin_gate_mark2.txt'), '--ngof', '20'], env, log)
    b1p = glob.glob(os.path.join(T, 'dr4_wb2_decide_rehearsal_b1_all.pkl'))
    v1 = [x for x in r.stdout.split('\n') if x.startswith('B1:')]
    p(f'  b1 (class rehearsal, H0 67.4): exit {r.returncode}; {v1[-1] if v1 else "no verdict line"}; '
      f'{__import__("time").time() - t0:.0f} s')
    chk('rates1-b1', r.returncode == 0 and len(b1p) == 1 and v1 and v1[-1].startswith('B1: PASS'),
        f'the stand-in close-pair result exists and is PASS ({shown(b1p[0]) if b1p else None})')
    if not b1p:
        return finish('dr4_wb2_rates1.txt')
    b1sha = sha(b1p[0])
    p(f'  b1 result SHA-256 {b1sha}')
    for w in RATES1_TRUTHS:
        t0 = __import__('time').time()
        r = _run([dec, 'rates', w, '0', '1'] + cls + RATES1_SIZES + ['--b1', b1p[0]], env, log)
        lines = [x for x in r.stdout.split('\n') if x.startswith(f'  rates {w} sky 0')]
        for x in lines:
            p('  ' + x.strip())
        drawn = any('truth drawn' in x for x in lines)
        read = any(' T ' in x and ('LIKE' in x or 'UNDECIDED' in x) for x in lines) or any('stopped' in x for x in lines)
        chk(f'rates1-{w}', r.returncode == 0 and drawn and read,
            f'exit {r.returncode}; a truth drawn from the b1 posterior and the sky read to its word (or stopped by its own '
            f'close-pair step); {__import__("time").time() - t0:.0f} s' + ('' if r.returncode == 0 else f'; {r.stderr[-300:]}'))
    wk = glob.glob(os.path.join(T, 'dr4_wb2_decide_rehearsal_rates_work_*', 'rates_N_0_1.pkl'))
    if wk:
        x = pickle.load(open(wk[0], 'rb'))
        chk('rates1-part-file', x.get('b1_sha256') == b1sha and 'truth' in x['res'][0],
            f'the part file stores the b1 SHA-256 ({x.get("b1_sha256")}) and the drawn truth nodes {x["res"][0].get("truth")}')
    r = _run([dec, 'rates', 'combine'] + cls + RATES1_SIZES + ['--b1', b1p[0]], env, log)
    keep = [x for x in r.stdout.split('\n') if 'VERDICT' in x or 'REPORTED ONLY' in x or 'ABSENT' in x
            or 'noise factor' in x or 'second width' in x or 'CLAMPED' in x or 'ECCENTRICITY' in x
            or 'WIDTH' in x or 'wide bins' in x or 'GATE' in x]
    for x in keep:
        p('  combine: ' + x.strip())
    chk('rates1-combine', any('VERDICT OF RATES' in x for x in keep) and any('REPORTED ONLY (A2' in x for x in keep)
        and any('REPORTED ONLY (A3' in x for x in keep) and any('VERDICT OF THE WIDTH TRUTHS' in x for x in keep),
        f'exit {r.returncode}: the combine runs to its verdict with parts missing (a stand-in, INCOMPLETE expected) and '
        'prints the two reported-only blocks')
    finish('dr4_wb2_rates1.txt')


if __name__ == '__main__':
    if sys.argv[1] == '_standin':
        standin(sys.argv[2])
    elif sys.argv[1] == '_t4':
        t4_probe()
    elif sys.argv[1] == 'prior':
        prior()
    elif sys.argv[1] == 'rates1':
        rates1(os.path.abspath(sys.argv[2]))
    else:
        if sys.argv[1] == 'newmode':
            newmode(*sys.argv[2:4]) if len(sys.argv) > 2 else newmode()
        else:
            identity()
