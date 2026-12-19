"""WB1: the fit script for the tables on the REAL DR4 errors
(PREREG-DR4-WB1.md, Section 4 and Section 9, step 3).

The source of calcs/stage9i_finealpha.py is built exactly as the committed
wrapper calcs/dr4_wb1_run.py builds it for the full configuration (its
build(), with every WB1_* switch as the caller sets it; WB1_SAMPLE=cand is
required), and then two more pieces of text are replaced, each asserted to
occur once:
  R1 "import dr4_wb1_model as _WB1"  ->  "import dr4_wb1_real as _WB1"
  R2 after the script's EDR3 ruwe of the kept pairs
     (9I: "ruwe = np.maximum(_pick('ruwe1', ...))[okv]") the line
     "ruwe = _WB1.quality(ruwe)" (the DR4 statistic in the real mode; the
     same object at the identity point).
and, for the tags of the real tables (wb1q...) and of the rehearsal set k
(wb1k...) only (rulings Q1):
  R3 "KW_GRID = np.array([0.25, 0.35, 0.5, 0.7])" (the line the committed
     build writes, calcs/stage4qg_runk.py KW_NEW) -> the six nodes
     0.25, 0.35, 0.5, 0.7, 1.0, 1.4 (the companion motion scale; the two top
     nodes appended, so the cells of the first four are those of the
     forecast configuration). Every other tag keeps the four nodes.
Nothing on disk is changed; neither the fit scripts nor the committed
wrappers are edited.

Switches: those of calcs/dr4_wb1_run.py and calcs/dr4_wb1_real.py
(WB1R_ADIR, WB1R_ERR, WB1R_QUAL, WB1R_KEEP, WB1R_REHEARSE, WB1R_GATE); the
companion-scale grid is no switch: it follows the tag. Tags start with
'wb1q' (real errors, class real), 'wb1rid' (identity point), 'wb1rr'
(rehearsal at the forecast grids of the scale) or 'wb1k' (the rehearsal set
k: the whole configuration of q for one of the 36 nested ids, asserted as in
class real, with WB1R_REHEARSE=1 and the stand-in gate
data/dr4_wb1_k_gate_A.txt naming set k). The real mode refuses
unless the gate file of pull A reads PASS for the list and the manifest of
WB1R_ADIR.

Usage (repository root, environment of calcs/dr4_wb1_real.sh):
  py -X utf8 calcs/dr4_wb1_real_run.py calcs/stage9i_finealpha.py
  py -X utf8 calcs/dr4_wb1_real_run.py --check     (sources only)
"""
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import dr4_wb1_run as R                                         # noqa: E402
from stage4qg_run import apply_reps, outputs_of                 # noqa: E402

R1_OLD = "import dr4_wb1_model as _WB1\n"
R1_NEW = "import dr4_wb1_real as _WB1\n"
R2_OLD = ("ruwe = np.maximum(_pick('ruwe1', 'RUWE1'),\n"
          "                  _pick('ruwe2', 'RUWE2'))[okv]\n")
R2_NEW = R2_OLD + "ruwe = _WB1.quality(ruwe)\n"
REPS = [(R1_OLD, R1_NEW, 1, 'WB1R: the module of the real tables'),
        (R2_OLD, R2_NEW, 1, 'WB1R: the strata statistic (DR4 in the real '
                            'mode)')]
# R3 (rulings Q1): the grid of the companion motion scale on six nodes, the
# two top nodes appended to the four of calcs/stage4qg_runk.py (KW_NEW, whose
# line the committed build writes); for the tags of the real tables (wb1q...)
# and of the rehearsal set k (wb1k...) only; every other tag keeps the four
# nodes of the forecast configuration (the identity point).
import dr4_wb1_real_queue as Q                                  # noqa: E402
R3_OLD = f"KW_GRID = np.array([{Q.KW4.replace(',', ', ')}])\n"
R3_NEW = f"KW_GRID = np.array([{Q.KW6.replace(',', ', ')}])\n"
assert R3_OLD == "KW_GRID = np.array([0.25, 0.35, 0.5, 0.7])\n", R3_OLD
REP3 = (R3_OLD, R3_NEW, 1, 'WB1R: the companion-scale grid on six nodes '
                           '(rulings Q1)')


def build(path, verbose=True, e=None, on=None, tag=None):
    """-> (source, T3_FPMX): the committed build, then R1 and R2, and R3 if
    the tag (default: T3_TAG of the environment) is of a six-node class"""
    e = R.env() if e is None else e
    tag = os.environ.get('T3_TAG', '') if tag is None else tag
    assert path == R.S9I, 'WB1R runs 9I only'
    assert e['WB1_SAMPLE'] == 'cand', 'WB1R needs WB1_SAMPLE=cand'
    src, fpmx = R.build(path, verbose, e=e, on=on)
    reps = REPS + ([REP3] if Q.kw_of_tag(tag) == Q.KW6 else [])
    src = apply_reps(src, reps, path, 'WB1R', verbose)
    return src, fpmx


def kw_in(src):
    """the companion-scale grid a built source defines (string), from its one
    KW_GRID line"""
    import re
    m = re.findall(r'^KW_GRID = np\.array\(\[([^\]]*)\]\)$', src, re.M)
    assert len(m) == 1, f'KW_GRID lines: {len(m)}'
    return ','.join(x.strip() for x in m[0].split(','))


def check():
    e = dict(R.DEFAULTS)
    e.update(WB1_NODES='0,0.8,1', WB1_SAMPLE='cand', WB1_DEPTH='dev',
             WB1_TABLE='data/efe_boost_be_h674.npy', WB1_FCOMP='fine',
             WB1_FPMX='4.2,6.0,8.4', WB1_FPMLOW='0.9')
    ref, fr = R.build(R.S9I, False, e=e, on=True)
    s, fx = build(R.S9I, False, e=e, on=True, tag='wb1rr674w15rnp31')
    compile(s, R.S9I, 'exec')
    back = s.replace(R2_NEW, R2_OLD).replace(R1_NEW, R1_OLD)
    assert back == ref and fx == fr and kw_in(s) == Q.KW4
    s6, f6 = build(R.S9I, False, e=e, on=True, tag='wb1k674w15rnp31')
    compile(s6, R.S9I, 'exec')
    assert s6.count(R3_NEW) == 1 and s6.replace(R3_NEW, R3_OLD) == s and f6 == fx
    assert kw_in(s6) == Q.KW6
    for t_ in ('wb1q674w15rnp31', 'wb1k1', 'wb1q'):
        assert kw_in(build(R.S9I, False, e=e, on=True, tag=t_)[0]) == Q.KW6, t_
    for t_ in ('wb1rid1', 'wb1rr1', 'wb1h674w15rnp31', 'wb1chk', ''):
        assert kw_in(build(R.S9I, False, e=e, on=True, tag=t_)[0]) == Q.KW4, t_
    print("dr4_wb1_real_run --check: the source of the h configuration with "
          "R1 and R2 compiles and differs from the committed wrapper's only "
          f"by them (companion-scale grid {Q.KW4}); with R3 (tags wb1q, wb1k) it "
          f"differs from that only by the grid line ({Q.KW6}); "
          f"T3_FPMX={fx!r}", flush=True)


def real_env(tag, g):
    """the whole configuration of a real table (class real), as
    calcs/dr4_wb1_real.sh set_env exports it for the id of `tag`: every T3*,
    WB1_*, S4QG*, SEL_LEGACY and ADAPT variable (T3_TAG aside); nothing
    else may be set"""
    import re
    m = re.fullmatch(r'wb1q(674|730)w(10|15|20)r([n01])p(31|101|202|303|404|505)', tag)
    mk = re.fullmatch(r'wb1k(674|730)w(10|15|20)r(n)p(31|101|202|303|404|505)', tag)
    assert m or mk, (f'real tables: {tag!r} is not a tag of the 108 ids of q nor of '
                     f'the 36 nested ids of k')
    h, w, r, p = (m or mk).groups()
    e = dict(T3MODE='two', T3_PHASE='1', T3_TOBS='5.28', T3_DT='1.43',
             T3_RHO={'n': 'nested', '0': '0', '1': '1'}[r], T3_FPMSEL='3.0',
             T3_SIGO='table', T3_ETAWR=f'1.05,0.{w}', T3_CELLS=f'{p}:BE',
             WB1_NODES='0,0.8,1', WB1_SAMPLE='cand', WB1_STANDIN='a',
             WB1_DEPTH='dev', WB1_FCOMP='fine', WB1_FPMX=g['FPMX'],
             WB1_FPMLOW=g['FPMLOW'], WB1_TABLE=f'data/efe_boost_be_h{h}.npy',
             WB1_LIST='v4')
    if p not in ('31', '101'):
        e['T3_SEEDX'] = p
    return e


def main():
    a = sys.argv[1:]
    if a == ['--check']:
        check()
        return
    assert len(a) >= 1 and a[0] == R.S9I, \
        'usage: dr4_wb1_real_run.py calcs/stage9i_finealpha.py | --check'
    path = a[0]
    e = R.env()
    assert os.environ.get('T3MODE') == 'two', 'T3MODE=two is required'
    assert os.environ.get('T3_SIGO') == 'table', 'T3_SIGO=table is required'
    for k in ('S4QG_DEPTH', 'S4QG_REDUCED'):
        assert os.environ.get(k, '') in ('', '0'), k
    import dr4_wb1_real as W                                    # env checks
    tag = os.environ.get('T3_TAG', '')
    if W.IDENTITY:
        assert tag.startswith('wb1rid'), f'identity point: tag wb1rid... ({tag!r})'
    elif W.REHEARSE and tag.startswith('wb1k'):
        # the rehearsal set k (rulings Q): the configuration of q for a nested
        # id, checked as in class real; the stand-in gate of k, a rehearsal
        # gate naming set k, and nothing else
        want = real_env(tag, W.GRID_Q)
        have = {k: v for k, v in os.environ.items()
                if k.startswith(('T3', 'WB1_', 'S4QG', 'SEL_LEGACY', 'ADAPT'))
                and k != 'T3_TAG'}
        bad = sorted(k for k in set(want) | set(have) if want.get(k) != have.get(k))
        assert not bad, ('set k: the configuration is not the one of tag '
                         f'{tag}: ' + '; '.join(f'{k} {have.get(k)!r} (needs '
                                                f'{want.get(k)!r})' for k in bad))
        assert W.canon(W.GATE) == W.canon(W.K_GATE), \
            f'set k: the gate is {W.K_GATE} ({W.GATE!r})'
        ok, why = W.gate_status(W.ADIR)
        if ok and 'list: k' not in io.open(W.GATE, encoding='utf-8').read().splitlines():
            ok, why = False, f'{W.GATE}: no line "list: k"'
        if not ok:
            raise SystemExit(f'dr4_wb1_real_run: gate of set k not PASS '
                             f'({why}); stopped before any work')
    elif W.REHEARSE:
        assert tag.startswith('wb1rr'), f'rehearsal: tag wb1rr... ({tag!r})'
        ok, why = W.gate_status(W.ADIR)
        if not ok:
            raise SystemExit(f'dr4_wb1_real_run: rehearsal gate not PASS '
                             f'({why}); stopped before any work')
    else:
        # the real tables: the gate is data/dr4_wb1_gate_A.txt and nothing
        # else (dr4_wb1_real refuses WB1R_GATE without WB1R_REHEARSE=1)
        # PREREG-DR4-WB1.md, Section 4: letter q with the fixed grids; no other grid
        # in class real, and no rebuild
        assert tag.startswith('wb1q'), f'real tables: tag wb1q... ({tag!r})'
        want = real_env(tag, W.GRID_Q)
        have = {k: v for k, v in os.environ.items()
                if k.startswith(('T3', 'WB1_', 'S4QG', 'SEL_LEGACY', 'ADAPT'))
                and k != 'T3_TAG'}
        bad = sorted(k for k in set(want) | set(have) if want.get(k) != have.get(k))
        assert not bad, ('real tables: the configuration is not the one of tag '
                         f'{tag}: ' + '; '.join(f'{k} {have.get(k)!r} (needs '
                                                f'{want.get(k)!r})' for k in bad))
        assert W.GATE == W.REAL_GATE, W.GATE
        ok, why = W.gate_status(W.ADIR)
        if not ok:
            raise SystemExit(f'dr4_wb1_real_run: gate of pull A not PASS '
                             f'({why}); stopped before any work')
    if e['WB1_TABLE']:
        assert os.path.exists(e['WB1_TABLE']), e['WB1_TABLE']
        cells = os.environ.get('T3_CELLS', '')
        assert cells and all(c.split(':')[1] == 'BE' for c in cells.split(',')), \
            'T3_CELLS must be BE cells'
    exist = [f for f in outputs_of(path, tag) if os.path.exists(f)]
    if exist:
        raise SystemExit(f'dr4_wb1_real_run: outputs of tag {tag} exist '
                         f'({exist[0]} ...); nothing is overwritten.')
    src, fpmx = build(path, True, e=e, tag=tag)
    kw = kw_in(src)
    if tag.startswith(('wb1q', 'wb1k')):
        assert kw == W.GRID_Q['KW'], f'{tag}: companion-scale grid {kw} (needs {W.GRID_Q["KW"]})'
    else:
        assert kw == W.GRID_H['KW'], f'{tag}: companion-scale grid {kw} (needs {W.GRID_H["KW"]})'
    if os.environ.get('T3_FPMX', '') not in ('', fpmx):
        raise SystemExit(f"T3_FPMX={os.environ['T3_FPMX']!r} but the grid "
                         f"needs {fpmx!r}")
    os.environ['T3_FPMX'] = fpmx
    print(f"dr4_wb1_real_run: {path}, tag {tag}, WB1R_ERR={W.ERR}, "
          f"WB1R_QUAL={W.QUAL}, WB1R_KEEP={W.KEEP}, WB1R_ADIR={W.ADIR!r}, "
          f"T3_FPMX={fpmx!r}, KW_GRID={kw!r}, "
          + ', '.join(f'{k}={e[k]!r}' for k in R.WB1_KEYS), flush=True)
    sys.argv = [path] + a[1:]
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    exec(compile(src, path, 'exec'), {'__name__': '__main__',
                                      '__file__': path})


if __name__ == '__main__':
    main()
