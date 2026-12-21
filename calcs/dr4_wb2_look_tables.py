"""The look after the stop of WB2 (DR4-WB2-RATES-LOOK.md, question 3 as changed
by its dated addition 1): model tables of the companion scale on the nodes
1.4, 2.0, 2.8, 4.0 for the six populations of WB1's set q at eccentricity
weight 0.20 and H0 = 67.4, under NEW names.

A thin layer over the frozen wrappers, which are imported and not changed:
  - the source of calcs/stage9i_finealpha.py is WB1's RR.build() for the
    stored twin table wb1q674w20rnp<P> (R1, R2, R3: six companion-scale
    nodes), then ONE more piece of text is replaced, asserted to occur once:
      R3X "KW_GRID = np.array([0.25, 0.35, 0.5, 0.7, 1.0, 1.4])"
          -> "KW_GRID = np.array([1.4, 2.0, 2.8, 4.0])"
    The unified diff of the twin's source and this one is printed and must be
    that one line (else FAIL, nothing is run);
  - the configuration is RR.real_env() of the twin (every T3*, WB1_* variable)
    plus WB1R_ERR=real, WB1R_QUAL=dr4, WB1R_KEEP=pull and WB1R_ADIR = WB1's
    pull A directory, set by this program itself (every T3*, WB1_*, WB1R_*,
    S4QG*, SEL_LEGACY, ADAPT variable of the caller is cleared first);
  - tag wb2xq674w20rnp<P> (x = the look). The build refuses if any output of
    the tag exists, or if an output path equals one of a stored table.
  - Nothing is declared to the queue-grid check of the registered programs:
    no queue program, log or console of WB1 / WB2 is written or read for the
    grid; the look reads these tables with its own loader
    (calcs/dr4_wb2_look_fit.py).
The node loop of the fit script (calcs/stage9i_finealpha.py, eval_block_two)
draws no random numbers, so the slice at 1.4 should equal the stored twin's;
calcs/dr4_wb2_look_fit.py checks it (check (a), mark 1e-9).

Usage (repository root):
  py -X utf8 calcs/dr4_wb2_look_tables.py --plan <P>    every check, the
      configuration line, the diff and the source's SHA-256; runs nothing
  py -X utf8 calcs/dr4_wb2_look_tables.py --build <P>   the build of one table
P in 31 101 202 303 404 505.
"""
import difflib
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

POPS = ('31', '101', '202', '303', '404', '505')
KW_LOOK = '1.4,2.0,2.8,4.0'
PREFIX = 'wb2xq674w20rnp'
ADIR = 'data/dr4_wb1_pull_A_20261219T112642Z'      # = dr4_wb2_tables_queue.ADIR (asserted)
ENV_PREFIXES = ('T3', 'WB1_', 'WB1R_', 'S4QG', 'SEL_LEGACY', 'ADAPT')


def tags(p):
    assert p in POPS, f'population {p!r} not in {POPS}'
    return PREFIX + p, 'wb1q674w20rnp' + p


def set_env(p):
    """clear the caller's run variables and set the twin's configuration"""
    tag, twin = tags(p)
    for k in [k for k in os.environ if k.startswith(ENV_PREFIXES)]:
        del os.environ[k]
    # dr4_wb1_real needs these at import (real mode)
    os.environ.update(WB1_SAMPLE='cand', WB1_LIST='v4', WB1R_ERR='real',
                      WB1R_QUAL='dr4', WB1R_KEEP='pull', WB1R_ADIR=ADIR)
    import dr4_wb1_real_run as RR
    import dr4_wb1_real as W
    e = RR.real_env(twin, W.GRID_Q)
    os.environ.update(e)
    os.environ['T3_TAG'] = tag
    # the modules of calcs/ read their switches at import (e.g. dr4_wb1_model's
    # WB1_DEPTH): forget every one imported above, so that each is imported
    # again under the configuration just set
    here = os.path.normcase(HERE)
    for nm in [nm for nm, m in list(sys.modules.items())
               if os.path.normcase(os.path.dirname(os.path.abspath(
                   getattr(m, '__file__', None) or os.devnull))) == here]:
        del sys.modules[nm]
    return tag, twin, e


def main():
    a = sys.argv[1:]
    assert len(a) == 2 and a[0] in ('--plan', '--build') and a[1] in POPS, __doc__
    plan = a[0] == '--plan'
    tag, twin, e_set = set_env(a[1])
    import dr4_wb1_real_run as RR
    import dr4_wb1_real as W
    import dr4_wb2_tables_queue as Q2
    import dr4_wb1_real_queue as Q
    from stage4qg_run import outputs_of
    R = RR.R
    path = R.S9I
    fails = []

    def chk(ok, what):
        print(f'check: {what} -> {"PASS" if ok else "FAIL"}', flush=True)
        if not ok:
            fails.append(what)

    import dr4_wb1_model as MD
    chk(MD.DEPTH == e_set['WB1_DEPTH'] == 'dev' and MD.CAND,
        f'the model module was imported under the configuration (depth {MD.DEPTH!r})')
    chk(ADIR == Q2.ADIR,f'pull A directory {ADIR} = the WB2 tables queue\'s')
    chk(not W.IDENTITY and not W.REHEARSE, 'real mode (not identity, not rehearsal)')
    chk(W.GATE == W.REAL_GATE, f'gate file {W.GATE}')
    ok, why = W.gate_status(W.ADIR)
    chk(ok, f'gate of pull A reads PASS ({why or "ok"})')
    e = R.env()
    chk(os.path.exists(e['WB1_TABLE']), f'boost table {e["WB1_TABLE"]} exists')
    chk(not tag.startswith(Q.KW6_CLASSES + Q2.KW6_CLASSES),
        f'tag {tag} is outside the classes of the registered queues '
        f'{Q.KW6_CLASSES + Q2.KW6_CLASSES}')
    exist = [f for f in outputs_of(path, tag) if os.path.exists(f)]
    chk(not exist, f'no output of tag {tag} exists ({exist[:1]})')
    mine = {os.path.normcase(os.path.abspath(f)) for f in Q.files_of(tag, a[1])}
    stored = set()
    for t_ in [twin] + [f'wb{x}q{h}w{w}rnp{p}' for x in '12' for h in ('674', '730')
                        for w in ('10', '15', '20', '25', '30') for p in POPS]:
        stored |= {os.path.normcase(os.path.abspath(f)) for f in Q.files_of(t_, a[1])}
        stored |= {os.path.normcase(os.path.abspath(f)) for f in outputs_of(path, t_)}
    chk(not (mine & stored), 'output paths differ from every stored table\'s')
    # the sources
    src_twin, fpmx_t = RR.build(path, False, e=e, tag=twin)
    old = f"KW_GRID = np.array([{Q.KW6.replace(',', ', ')}])\n"
    new = f"KW_GRID = np.array([{KW_LOOK.replace(',', ', ')}])\n"
    chk(old == RR.R3_NEW and src_twin.count(old) == 1,
        'the twin\'s source holds its six-node KW_GRID line once')
    src = src_twin.replace(old, new)
    compile(src, path, 'exec')
    chk(RR.kw_in(src) == KW_LOOK and RR.kw_in(src_twin) == Q.KW6,
        f'grids: twin {RR.kw_in(src_twin)}, look {RR.kw_in(src)}')
    diff = list(difflib.unified_diff(src_twin.splitlines(True), src.splitlines(True),
                                     'twin ' + twin, 'look ' + tag, n=0))
    print('diff (twin -> look):', flush=True)
    sys.stdout.write(''.join(diff))
    body = [x for x in diff if not x.startswith(('---', '+++', '@@'))]
    chk(body == ['-' + old, '+' + new], 'the diff is the node list only')
    os.environ['T3_FPMX'] = fpmx_t
    have = {k: v for k, v in os.environ.items()
            if k.startswith(('T3', 'WB1_', 'S4QG', 'SEL_LEGACY', 'ADAPT')) and k != 'T3_TAG'}
    want = dict(e_set, T3_FPMX=fpmx_t)
    chk(have == want, 'configuration = the twin\'s (RR.real_env) + T3_FPMX')
    sha = hashlib.sha256(src.encode('utf-8')).hexdigest()
    sha_t = hashlib.sha256(src_twin.encode('utf-8')).hexdigest()
    print(f"dr4_wb2_look_tables: {path}, tag {tag}, twin {twin}, WB1R_ERR={W.ERR}, "
          f"WB1R_QUAL={W.QUAL}, WB1R_KEEP={W.KEEP}, WB1R_ADIR={W.ADIR!r}, "
          f"T3_FPMX={fpmx_t!r}, KW_GRID={RR.kw_in(src)!r}, "
          + ', '.join(f'{k}={e[k]!r}' for k in R.WB1_KEYS)
          + f", T3_ETAWR={os.environ['T3_ETAWR']}, T3_CELLS={os.environ['T3_CELLS']}, "
          f"T3_SEEDX={os.environ.get('T3_SEEDX', '(unset)')}", flush=True)
    print(f'source SHA-256: look {sha}; twin {sha_t}', flush=True)
    if fails:
        raise SystemExit(f'dr4_wb2_look_tables: {len(fails)} check(s) FAILED: '
                         + '; '.join(fails) + '. Nothing is run.')
    if plan:
        print(f'PLAN {tag}: all checks PASS; nothing run', flush=True)
        return
    sys.argv = [path]
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    exec(compile(src, path, 'exec'), {'__name__': '__main__', '__file__': path})


if __name__ == '__main__':
    main()
