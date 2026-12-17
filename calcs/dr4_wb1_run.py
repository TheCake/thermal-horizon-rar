"""WB1 (design note private/t3_prep/wb1_build_design_1217.md): the model
tables of the DR4 wide-binary test in preparation, built by the fit pair
calcs/stage9i_finealpha.py / calcs/stage9j_stdext.py through the wrapper
chain of stage 4QK (calcs/stage4qk_run.py -> stage4qg_runk.py ->
stage4qg_run.py), in the same manner: the fit scripts are NOT edited; their
source is read, exact pieces are replaced (each asserted to occur the
expected number of times, every replacement printed) and the result is run.

With every WB1 switch at its default the source is exactly that of
calcs/stage4qk_run.py build() (asserted by --check and by
calcs/dr4_wb1_checks.py). Switches (environment):

  T3_PHASE     as in stage 4QK: 1 (default) = read time uniform over each
               orbit's own radial period; 0 = the old read time
  T3_ETAWR     'eta,weight' as before (the eccentricity weight)
  WB1_NODES    '' (default: 9I's 0..0.6 and 9J's 0.7..1.2) | a list, e.g.
               '0,1': 9I alone runs these amplitude nodes; the index of
               the script's own synthetic sky (AI_TRUE, truth 0.3) becomes
               that of 0.3 if it is a node, else 0
  WB1_TABLE    '' (default data/efe_boost_be_g1p2.npy) | a BE table file;
               asserted on the stored tables' ln y grid; cells must be BE
  WB1_DEPTH    'off' (default) | 'own' | 'dev' (calcs/dr4_wb1_model.py)
  WB1_FPMX     '' (default: the joint grid's '4.2,6.0') | further noise
               factor nodes, e.g. '4.2,6.0,8.4,11.8'
  WB1_FCOMP    '' (default: 0, .1, .2, .35, .5, .7) | 'fine' (appends .05,
               .15, .25, .30, .40, .45; old indices kept)
  WB1_SAMPLE   'edr3' (default) | 'cand' (dr4_wb1_model: the candidate list,
               forecast sigma_O, blinded catalogue, stand-in data side)
  WB1_STANDIN  'a' (default) | 'b'
Any non-default WB1 switch: 9I only, with WB1_NODES set. Tags must start
with 'wb1'. No output is overwritten (stage4qg_run.outputs_of).

Usage (repository root, the T3 environment set by the caller, e.g.
calcs/dr4_wb1.sh):
  py -X utf8 calcs/dr4_wb1_run.py calcs/stage9i_finealpha.py
  py -X utf8 calcs/dr4_wb1_run.py --check     (sources only; no GPU)
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import stage4qk_run as Q                                        # noqa: E402
from stage4qg_run import SCRIPTS, apply_reps, outputs_of        # noqa: E402

S9I, S9J = SCRIPTS
TAB_DEFAULT = 'data/efe_boost_be_g1p2.npy'
FPMX_DEFAULT = '4.2,6.0'
TAG_PREFIX = 'wb1'
WB1_KEYS = ('WB1_NODES', 'WB1_TABLE', 'WB1_DEPTH', 'WB1_FPMX', 'WB1_FCOMP',
            'WB1_SAMPLE', 'WB1_STANDIN', 'WB1_FPMLOW')
DEFAULTS = {'WB1_NODES': '', 'WB1_TABLE': '', 'WB1_DEPTH': 'off',
            'WB1_FPMX': '', 'WB1_FCOMP': '', 'WB1_SAMPLE': 'edr3',
            'WB1_STANDIN': 'a', 'WB1_FPMLOW': ''}
# WB1_FPMLOW: '' (default) or one noise-factor node below the first node of
# the fit scripts' FPM_GRID (1.2), put FIRST in that grid (the grid stays
# ascending; the extra nodes of T3_FPMX follow it as before). In the
# two-epoch mode FPM_GRID enters only through FPM_G9 (9I L544, L562); its
# other uses (L892, L928, L931, L957) are the legacy and identity-point
# paths, which a WB1 run does not take (T3_LG is False off the identity
# point).
A_FPM = "FPM_GRID = np.array([1.2, 1.5, 1.8, 2.1, 2.4, 3.0])\n"

# ---------------------------------------------------------------- anchors
A_IMPORT = "T3MODE = os.environ.get('T3MODE', '')\n"
A_OPEN = "d = fits.open('data/edr3_binaries.fits.gz', memmap=False)[1].data\n"
A_OK = ("   & (MG1 > 2.6) & (MG1 < 14.2) & (MG2 > 2.6) & (MG2 < 14.2) "
        "& (sigv < 0.03)\n")
A_GAM = "gam_d = np.degrees(np.arccos(np.clip(cosg, 0, 1)))[ok]\n"
A_LOAD = ("    _L = _LD if T3_SRC == 'dr4' else t3_load('edr3', T3['sigo'], "
          "d=d)\n")
A_NODES = "A_FINE = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])\n"
A_TRUE = "AI_TRUE = 3\n"
A_TAB = "_,     TAB_B = load_tab('data/efe_boost_be_g1p2.npy')\n"
A_FC = "FCOMP_GRID = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70])\n"
FC_FINE = ("FCOMP_GRID = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70, "
           "0.05, 0.15, 0.25, 0.30, 0.40, 0.45])\n")
A_NOTE = "def a_hat_g(prof, grid):\n"
DEPTH_SETUP_OLD = "_dq.setup(d, ok, s_d, Mtot_d, sig_ok, SBINS)\n"
DEPTH_SETUP_NEW = "_WB1.depth_setup(_dq, d, ok, s_d, Mtot_d, sig_ok, SBINS)\n"


def env():
    e = {k: os.environ.get(k, DEFAULTS[k]) for k in WB1_KEYS}
    if e['WB1_DEPTH'] == '':
        e['WB1_DEPTH'] = 'off'
    if e['WB1_SAMPLE'] == '':
        e['WB1_SAMPLE'] = 'edr3'
    if e['WB1_STANDIN'] == '':
        e['WB1_STANDIN'] = 'a'
    assert e['WB1_DEPTH'] in ('off', 'own', 'dev'), e['WB1_DEPTH']
    assert e['WB1_FCOMP'] in ('', 'fine'), e['WB1_FCOMP']
    assert e['WB1_SAMPLE'] in ('edr3', 'cand'), e['WB1_SAMPLE']
    assert e['WB1_STANDIN'] in ('a', 'b'), e['WB1_STANDIN']
    return e


def is_default(e):
    return all(e[k] == DEFAULTS[k] for k in WB1_KEYS)


def nodes_of(e):
    if not e['WB1_NODES']:
        return None
    v = [float(x) for x in e['WB1_NODES'].split(',')]
    assert len(v) >= 1 and len(set(v)) == len(v) and v == sorted(v) \
        and all(0.0 <= x <= 2.0 for x in v), \
        f'WB1_NODES={e["WB1_NODES"]!r}: sorted and distinct'
    # a single node: the tables are saved, then the script's own summary
    # (which needs two nodes) stops with an error and writes no text; used
    # only for the timed identity runs of one node
    return v


def wb1_reps(path, e):
    """the WB1 replacements for 9I (none at the defaults)"""
    if is_default(e):
        return []
    assert path == S9I, 'WB1 switches run 9I only (with WB1_NODES)'
    nodes = nodes_of(e)
    assert nodes is not None, 'a non-default WB1 switch needs WB1_NODES'
    ai_true = nodes.index(0.3) if 0.3 in nodes else 0
    table = e['WB1_TABLE'] or TAB_DEFAULT
    reps = [
        (A_IMPORT, "import dr4_wb1_model as _WB1\n" + A_IMPORT, 1,
         'WB1: helpers'),
        (A_NODES, f"A_FINE = np.array({nodes!r})\n", 1,
         'WB1: amplitude nodes'),
        (A_TRUE, f"AI_TRUE = {ai_true}\n", 1,
         'WB1: index of the synthetic sky (0.3 if a node, else 0)'),
        (A_NOTE, f"for _ln in _WB1.notes({nodes!r}, {ai_true}, {table!r}):"
                 f"\n    P(_ln)\n" + A_NOTE, 1, 'WB1: statement in the text'),
    ]
    if e['WB1_TABLE']:
        reps.append((A_TAB,
                     f"_wb1_lny, TAB_B = load_tab({table!r})\n"
                     "assert np.array_equal(_wb1_lny, LNY_U), "
                     "'WB1: the BE table is not on the ln y grid of the "
                     "stored tables'\n", 1, 'WB1: BE boost table'))
    if e['WB1_FPMLOW']:
        lo = float(e['WB1_FPMLOW'])
        assert 0.0 < lo < 1.2, f'WB1_FPMLOW={lo}: one node between 0 and 1.2'
        reps.append((A_FPM, f"FPM_GRID = np.array([{lo!r}, 1.2, 1.5, 1.8, "
                     f"2.1, 2.4, 3.0])\n", 1,
                     'WB1: one noise-factor node below the grid'))
    if e['WB1_FCOMP'] == 'fine':
        reps += [
            (A_FC, FC_FINE, 1, 'WB1: companion fraction nodes appended'),
            (", 6, len(FFLY_GRID), ", ", len(FCOMP_GRID), len(FFLY_GRID), ",
             2, 'WB1: table shapes follow the companion grid'),
            ("LNPI.reshape(6, 1, 1, 1, 1, 1)",
             "LNPI.reshape(len(FCOMP_GRID), 1, 1, 1, 1, 1)", 1,
             'WB1: prior shape (single-quartile reads)'),
            ("LNPI.reshape(6, 1, 1, 1)))",
             "LNPI.reshape(len(FCOMP_GRID), 1, 1, 1)))", 1,
             'WB1: prior shape (profile)'),
        ]
    if e['WB1_SAMPLE'] == 'cand':
        reps += [
            (A_OPEN, A_OPEN + "d = _WB1.blind(d)\n", 1,
             'WB1: proper motions and radial velocities blinded'),
            (A_OK, A_OK + "ok = _WB1.sample_ok(d, ok)\n", 1,
             'WB1: the candidate list'),
            (A_GAM, A_GAM + "vt_d, gam_d = _WB1.standin(len(s_d))\n", 1,
             'WB1: the stand-in data side'),
            (A_LOAD,
             "    _L = (_WB1.cand_load(d, ok, s_d, Mtot_d, vt_d, gam_d, "
             "sig_ok, ruwe, data_2d, noise_pool) if _WB1.CAND else\n"
             "          (_LD if T3_SRC == 'dr4' else t3_load('edr3', "
             "T3['sigo'], d=d)))\n", 1,
             'WB1: the loader dict of the candidates (forecast sigma_O)'),
        ]
    return reps


def depth_reps_wb1(path, e):
    if e['WB1_DEPTH'] == 'off':
        return []
    import stage4qg_depth as dm
    reps = []
    for old, new, n, note in dm.depth_reps(path):
        if DEPTH_SETUP_OLD in new:
            new = new.replace(DEPTH_SETUP_OLD, DEPTH_SETUP_NEW)
            note = note + ' (WB1: setup through dr4_wb1_model.depth_setup)'
        reps.append((old, new, n, note))
    return reps


def build(path, verbose=True, e=None, on=None):
    """-> (transformed source, T3_FPMX string)"""
    e = env() if e is None else e
    src, fpmx = Q.build(path, verbose, on=on)
    if is_default(e):
        return src, fpmx
    reps = depth_reps_wb1(path, e) + wb1_reps(path, e)
    src = apply_reps(src, reps, path, 'WB1', verbose)
    if e['WB1_FPMX']:
        fpmx = e['WB1_FPMX']
    return src, fpmx


def check():
    """sources only: defaults == stage4qk_run.build; each switch compiles"""
    base = dict(DEFAULTS)
    for on in (True, False):
        for path in SCRIPTS:
            a = Q.build(path, False, on=on)
            b = build(path, False, e=base, on=on)
            assert a == b, (path, on)
    print("dr4_wb1_run --check: every WB1 switch at its default: the source "
          "and T3_FPMX equal calcs/stage4qk_run.py build() for both scripts, "
          "read-time fix on and off", flush=True)
    trials = [
        dict(WB1_NODES='0,1'),
        dict(WB1_NODES='0,0.3,1'),
        dict(WB1_NODES='0,1', WB1_TABLE='data/efe_boost_be_h674.npy'),
        dict(WB1_NODES='0,1', WB1_FCOMP='fine'),
        dict(WB1_NODES='0,1', WB1_FPMX='4.2,6.0,8.4,11.8'),
        dict(WB1_NODES='0,0.8,1', WB1_SAMPLE='cand', WB1_DEPTH='dev',
             WB1_TABLE='data/efe_boost_be_h674.npy', WB1_FCOMP='fine',
             WB1_FPMX='4.2,6.0,8.4', WB1_FPMLOW='0.9'),
        dict(WB1_NODES='0,1', WB1_DEPTH='own'),
        dict(WB1_NODES='0,1', WB1_SAMPLE='cand'),
        dict(WB1_NODES='0,1', WB1_SAMPLE='cand', WB1_STANDIN='b'),
        dict(WB1_NODES='0,1', WB1_SAMPLE='cand', WB1_DEPTH='dev',
             WB1_TABLE='data/efe_boost_be_h730.npy', WB1_FCOMP='fine',
             WB1_FPMX='4.2,6.0,8.4'),
    ]
    ref = Q.build(S9I, False, on=True)[0]
    for t in trials:
        e = dict(base)
        e.update(t)
        s, fx = build(S9I, False, e=e, on=True)
        compile(s, S9I, 'exec')
        # undo the WB1 replacements in reverse order: back to stage 4QK
        back = s
        for old, new, n, _ in reversed(depth_reps_wb1(S9I, e)
                                       + wb1_reps(S9I, e)):
            assert back.count(new) == n, (t, new[:60])
            back = back.replace(new, old)
        assert back == ref, t
        print(f"dr4_wb1_run --check {t}: compiles; differs from the 4QK "
              f"source only by its own replacements (undone: equal); "
              f"T3_FPMX={fx!r}", flush=True)
    for bad in (dict(WB1_SAMPLE='cand'), dict(WB1_NODES='1,0')):
        e = dict(base)
        e.update(bad)
        try:
            build(S9I, False, e=e, on=True)
        except AssertionError:
            print(f"dr4_wb1_run --check {bad}: refused, as it must be",
                  flush=True)
        else:
            raise AssertionError(f'not refused: {bad}')
    e = dict(base)
    e.update(WB1_NODES='0,1')
    try:
        build(S9J, False, e=e, on=True)
    except AssertionError:
        print("dr4_wb1_run --check: 9J with a WB1 switch refused, as it "
              "must be", flush=True)
    else:
        raise AssertionError('9J with WB1_NODES not refused')


def main():
    args = sys.argv[1:]
    if args == ['--check']:
        check()
        return
    assert len(args) >= 1 and args[0] in SCRIPTS, \
        'usage: dr4_wb1_run.py SCRIPT  |  --check'
    path = args[0]
    e = env()
    assert os.environ.get('T3MODE') == 'two', 'T3MODE=two is required'
    for k in ('S4QG_DEPTH', 'S4QG_REDUCED'):
        assert os.environ.get(k, '') in ('', '0'), \
            f'{k} is set; under WB1 the depth term is WB1_DEPTH'
    tag = os.environ.get('T3_TAG', '')
    assert tag.startswith(TAG_PREFIX), \
        f'T3_TAG must start with {TAG_PREFIX} under this wrapper ({tag!r})'
    if e['WB1_TABLE']:
        assert os.path.exists(e['WB1_TABLE']), e['WB1_TABLE']
        cells = os.environ.get('T3_CELLS', '')
        assert cells and all(c.split(':')[1] == 'BE'
                             for c in cells.split(',')), \
            'WB1_TABLE replaces the BE table only: T3_CELLS must be BE cells'
    if e['WB1_SAMPLE'] == 'cand':
        assert os.environ.get('T3_SIGO') == 'table', \
            'WB1_SAMPLE=cand: T3_SIGO=table (sigma_O = forecast DR4 errors)'
        assert os.environ.get('T3_SRC', 'edr3') == 'edr3', 'T3_SRC'
    exist = [f for f in outputs_of(path, tag) if os.path.exists(f)]
    if exist:
        raise SystemExit(f'dr4_wb1_run: outputs of tag {tag} exist '
                         f'({exist[0]} ...); nothing is overwritten. '
                         f'Stopped before any work.')
    src, fpmx = build(path, True, e=e)
    if os.environ.get('T3_FPMX', '') not in ('', fpmx):
        raise SystemExit(f"dr4_wb1_run: T3_FPMX={os.environ['T3_FPMX']!r} "
                         f"but this grid needs {fpmx!r}")
    os.environ['T3_FPMX'] = fpmx
    print(f"dr4_wb1_run: {path}, tag {tag}, read-time fix "
          f"{'ON' if Q.phase_on() else 'OFF'}, T3_FPMX={fpmx!r}, "
          + ', '.join(f'{k}={e[k]!r}' for k in WB1_KEYS), flush=True)
    sys.argv = [path] + args[1:]
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    exec(compile(src, path, 'exec'), {'__name__': '__main__',
                                      '__file__': path})


if __name__ == '__main__':
    main()
