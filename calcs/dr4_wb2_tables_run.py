"""WB2 (PREREG-DR4-WB2.md, section 3, item 3, and section 4): the fit wrapper of the 24
new model tables, eccentricity weights 0.25 and 0.30, on the real DR4 errors
of WB1's pull A. A thin layer over WB1's committed wrapper
calcs/dr4_wb1_real_run.py, which is imported and not changed:

  - the source of calcs/stage9i_finealpha.py is RR.build() of WB1's wrapper,
    called with the tag of the WB1 twin (dr4_wb2_tables_queue.twin: the WB1
    table of the same H and population at weight 0.20), so R1, R2 and R3 (six
    companion-scale nodes) are applied exactly as for WB1's set q. The source
    does not depend on the weight (the weight enters through T3_ETAWR only);
  - the configuration a run must have is RR.real_env() of that twin with one
    field replaced: T3_ETAWR = 1.05,0.<W>. Every other variable (T3*, WB1_*,
    S4QG*, SEL_LEGACY, ADAPT) must equal WB1's; nothing else may be set;
  - the real gate of pull A (data/dr4_wb1_gate_A.txt) must read PASS for
    WB1R_ADIR, and WB1R_ADIR must be WB1's pull A directory
    (dr4_wb2_tables_queue.ADIR); rehearsal and identity modes are refused;
  - the outputs of the tag must not exist (nothing is overwritten).

No motion of any pair is read: the module put into the fit script is WB1's
dr4_wb1_real (errors pmra_error / pmdec_error of pullA.vot and the manifest
kept_pairs.csv only; L1-L40 and sample_ok/cand_load), over dr4_wb1_model's
blind catalogue (class Blind: proper motions set to 0, radial velocities to
NaN, PM_COLS / RV_COLS) and the stand-in data side WB1_STANDIN=a.

Usage (repository root, environment of calcs/dr4_wb2_tables.sh):
  py -X utf8 calcs/dr4_wb2_tables_run.py calcs/stage9i_finealpha.py   (the build; T3_TAG=wb2q...w25|w30...)
  py -X utf8 calcs/dr4_wb2_tables_run.py --plan    (every check and the source,
      then the configuration line and the source's SHA-256; no fit is run;
      also accepts the dry-only weights 10, 15, 20 for the identity proof)
"""
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import dr4_wb1_real_run as RR                                   # noqa: E402
import dr4_wb2_tables_queue as Q2                               # noqa: E402
from stage4qg_run import outputs_of                             # noqa: E402

R = RR.R                         # calcs/dr4_wb1_run.py


def wb2_env(tag, g):
    """the whole configuration of a WB2 table: WB1's for the twin, the weight
    replaced"""
    h, w, p = Q2.parse(tag)
    e = RR.real_env(Q2.twin(tag), g)
    assert e['T3_ETAWR'] == '1.05,0.' + Q2.twin(tag).split('w')[2].split('r')[0], e['T3_ETAWR']
    e['T3_ETAWR'] = f'1.05,0.{w}'
    return e


def build(path, tag, e, verbose=True):
    """WB1's build with the twin's tag (R1, R2, R3)"""
    return RR.build(path, verbose, e=e, tag=Q2.twin(tag))


def main():
    a = sys.argv[1:]
    plan = a == ['--plan']
    assert plan or (len(a) >= 1 and a[0] == R.S9I), \
        'usage: dr4_wb2_tables_run.py calcs/stage9i_finealpha.py | --plan'
    path = R.S9I
    e = R.env()
    assert os.environ.get('T3MODE') == 'two', 'T3MODE=two is required'
    assert os.environ.get('T3_SIGO') == 'table', 'T3_SIGO=table is required'
    for k in ('S4QG_DEPTH', 'S4QG_REDUCED'):
        assert os.environ.get(k, '') in ('', '0'), k
    import dr4_wb1_real as W                                    # env checks
    assert not W.IDENTITY and not W.REHEARSE, 'WB2 tables: real mode only'
    tag = os.environ.get('T3_TAG', '')
    h, w, p = Q2.parse(tag)
    if not plan:
        assert w in Q2.RUN_WTS, f'{tag}: the queue builds weights {Q2.RUN_WTS} only'
    want = wb2_env(tag, W.GRID_Q)
    have = {k: v for k, v in os.environ.items()
            if k.startswith(('T3', 'WB1_', 'S4QG', 'SEL_LEGACY', 'ADAPT'))
            and k != 'T3_TAG'}
    bad = sorted(k for k in set(want) | set(have) if want.get(k) != have.get(k))
    assert not bad, ('WB2 tables: the configuration is not the one of tag '
                     f'{tag}: ' + '; '.join(f'{k} {have.get(k)!r} (needs '
                                            f'{want.get(k)!r})' for k in bad))
    assert W.canon(W.ADIR) == W.canon(Q2.ADIR), f'WB1R_ADIR must be {Q2.ADIR} ({W.ADIR!r})'
    assert W.GATE == W.REAL_GATE, W.GATE
    ok, why = W.gate_status(W.ADIR)
    if not ok:
        raise SystemExit(f'dr4_wb2_tables_run: gate of pull A not PASS ({why}); '
                         f'stopped before any work')
    assert os.path.exists(e['WB1_TABLE']), e['WB1_TABLE']
    cells = os.environ.get('T3_CELLS', '')
    assert cells and all(c.split(':')[1] == 'BE' for c in cells.split(',')), \
        'T3_CELLS must be BE cells'
    exist = [f for f in outputs_of(path, tag) if os.path.exists(f)]
    if exist and not plan:
        raise SystemExit(f'dr4_wb2_tables_run: outputs of tag {tag} exist '
                         f'({exist[0]} ...); nothing is overwritten.')
    src, fpmx = build(path, tag, e, verbose=not plan)
    kw = RR.kw_in(src)
    assert kw == W.GRID_Q['KW'] == Q2.KW6, f'{tag}: companion-scale grid {kw}'
    if os.environ.get('T3_FPMX', '') not in ('', fpmx):
        raise SystemExit(f"T3_FPMX={os.environ['T3_FPMX']!r} but the grid "
                         f"needs {fpmx!r}")
    os.environ['T3_FPMX'] = fpmx
    line = (f"dr4_wb2_tables_run: {path}, tag {tag}, WB1R_ERR={W.ERR}, "
            f"WB1R_QUAL={W.QUAL}, WB1R_KEEP={W.KEEP}, WB1R_ADIR={W.ADIR!r}, "
            f"T3_FPMX={fpmx!r}, KW_GRID={kw!r}, "
            + ', '.join(f'{k}={e[k]!r}' for k in R.WB1_KEYS))
    print(line, flush=True)
    if plan:
        print(f'PLAN {tag}: twin {Q2.twin(tag)}; T3_ETAWR={os.environ["T3_ETAWR"]}; '
              f'T3_SEEDX={os.environ.get("T3_SEEDX", "(unset)")}; outputs exist: '
              f'{bool(exist)}; source SHA-256 '
              f'{hashlib.sha256(src.encode("utf-8")).hexdigest()}', flush=True)
        return
    sys.argv = [path] + a[1:]
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    exec(compile(src, path, 'exec'), {'__name__': '__main__',
                                      '__file__': path})


if __name__ == '__main__':
    main()
