"""WB1: the state of one id of the queue of the real tables
(calcs/dr4_wb1_real.sh), from its log and its files.

  done     the last end line of the id in the log has exit 0, no line
           'GATES FAILED in <id>', and the text, the table and the lpp file
           of the tag exist with the expected shapes (the table's STD and
           the lpp array; the lpp file's size is its header plus the array)
  failed   the last end line has a non-zero exit, or a failed-gates line
  partial  any of the three files exists but the id is neither done nor
           failed
  todo     none of these
Only the log lines after the id's last `recover` line count (written by
`bash calcs/dr4_wb1_real.sh recover <id>`, form `<UTC> recover <id> tag
<tag>; removed <n> files`): a recovered id with no end line since is todo.
A failed-gates line of the id anywhere in the log makes it failed (also
before a recover line), and such an id cannot be recovered; `recoverable`
also searches the id's text file and console files (moved-aside ones
included) and writes the missing log line (PREREG-DR4-WB1.md, Section 9,
step 3, and Section 12).

Usage (repository root, the id's environment set as the queue sets it):
  py -X utf8 calcs/dr4_wb1_real_queue.py state <id> <tag> <population> <log>
      prints the state; exit 0
  py -X utf8 calcs/dr4_wb1_real_queue.py recoverable <id> <tag> <population> <log>
      exit 0 if the id may be recovered (failed or partial, no failed-gates
      line), else exit 3 with the reason
  py -X utf8 calcs/dr4_wb1_real_queue.py grids q | k
      the grids of the real tables (and of the rehearsal set k, the same) as
      shell lines
  py -X utf8 calcs/dr4_wb1_real_queue.py figures q | k | h
      disk and time from the shapes the grids give (k: the 36 nested ids)
The expected shapes follow the tag's class (kw_of_tag): six companion-scale
nodes for wb1q... and wb1k..., four for every other tag.
Importing dr4_wb1_real needs WB1_SAMPLE=cand (the queue sets it).
"""
import io
import os
import re
import sys

import numpy as np


# The grid of the companion motion scale (axis 5 of STD and lpp; the fit
# script's KW_GRID). Four nodes (calcs/stage4qg_runk.py KW_NEW) in the forecast
# configuration and at the identity point of the real wrapper; six nodes in
# the real tables (set q) and in the rehearsal set k (rulings, Q1): the two
# top nodes are appended, so a table of six restricted to the first four
# nodes is one of four. The class of a table is its tag: wb1q... and wb1k...
# are built on six nodes, every other tag on four (calcs/dr4_wb1_real_run.py
# applies the same rule).
KW4 = '0.25,0.35,0.5,0.7'
KW6 = '0.25,0.35,0.5,0.7,1.0,1.4'
KW6_CLASSES = ('wb1q', 'wb1k')


def kw_of_tag(tag):
    """the companion-scale grid (string) of a table by its tag"""
    return KW6 if tag.startswith(KW6_CLASSES) else KW4


def shapes_from_env(env=os.environ, kw=None):
    """the expected STD and lpp shapes of a 9I table of the h configuration
    with the grids of the environment; kw = the companion-scale grid (string;
    default: that of the tag T3_TAG of the environment)"""
    kw = kw_of_tag(env.get('T3_TAG', '')) if kw is None else kw
    nodes = len(env['WB1_NODES'].split(','))
    lows = [x for x in env.get('WB1_FPMLOW', '').split(',') if x]
    fpmx = [x for x in env.get('WB1_FPMX', '').split(',') if x] or ['4.2', '6.0']
    wsx = [x for x in env.get('WB1_WSX', '').split(',') if x]
    nfc = 12 if env.get('WB1_FCOMP') == 'fine' else 6
    std = (nodes, 4, nfc, 2, 6 + len(lows) + len(fpmx), len(kw.split(',')), 4,
           4 + len(wsx))
    return std, std + (4, 20, 6)


def files_of(tag, pop, datadir='data'):
    return (os.path.join(datadir, f'stage9i_finealpha_t3{tag}.txt'),
            os.path.join(datadir, f'stage9i_tables_t3{tag}_{pop}_BE.npz'),
            os.path.join(datadir, f'stage9i_lpp_t3{tag}_{pop}_BE.npy'))


def console_prefix(tag):
    """the queue's console files of a tag: set k (wb1k...) has its own"""
    return 'dr4_wb1_k_console_' if tag.startswith('wb1k') else 'dr4_wb1_real_console_'


def npy_ok(path, shape):
    try:
        a = np.load(path, mmap_mode='r')
    except Exception:
        return False
    return (tuple(a.shape) == tuple(shape) and a.dtype == np.float64
            and os.path.getsize(path) == a.offset + a.nbytes)


def table_ok(path, shape):
    try:
        z = np.load(path)
        return tuple(z['STD'].shape) == tuple(shape)
    except Exception:
        return False


RECOVER = r'^\S+ recover {} tag '


def gates_failed(qid, log):
    return os.path.exists(log) and any(
        f'GATES FAILED in {qid};' in ln
        for ln in io.open(log, encoding='utf-8').read().splitlines())


def gates_in_files(tag, datadir='data'):
    """the id's text file or one of its console files (moved-aside ones
    included) holds the failed-gates text -> that file, else None"""
    names = [f'stage9i_finealpha_t3{tag}.txt'] + sorted(
        x for x in os.listdir(datadir) if x.startswith(f'{console_prefix(tag)}{tag}_'))
    for x in names:
        f = os.path.join(datadir, x)
        # the fit's own line (calcs/stage9i_finealpha.py: P("GATES FAILED (G9I-0 ...")),
        # at the start of a line: a traceback quoting the source line does not count
        if os.path.isfile(f) and re.search(r'(?m)^GATES FAILED \(G9I-0 ', io.open(
                f, encoding='utf-8', errors='replace').read()):
            return f
    return None


def state(qid, tag, pop, log, std, lpp, datadir='data'):
    lines = io.open(log, encoding='utf-8').read().splitlines() \
        if os.path.exists(log) else []
    rec = [i for i, ln in enumerate(lines)
           if re.search(RECOVER.format(re.escape(qid)), ln)]
    if rec:
        lines = lines[rec[-1] + 1:]
    ends = [ln for ln in lines
            if re.search(rf' end {re.escape(qid)} tag {re.escape(tag)} exit ', ln)]
    gates = gates_failed(qid, log)        # anywhere in the log (PREREG-DR4-WB1.md, Section 12)
    txt, tab, lp = files_of(tag, pop, datadir)
    last = None
    if ends:
        m = re.search(r' exit (-?\d+);', ends[-1])
        last = int(m.group(1)) if m else None
    if gates or (last is not None and last != 0):
        return 'failed'
    if last == 0 and os.path.exists(txt) and table_ok(tab, std) \
            and npy_ok(lp, lpp):
        return 'done'
    if any(os.path.exists(f) for f in (txt, tab, lp)) or last == 0:
        return 'partial'
    return 'todo'


H_MIN_PER_RUN = 130.0      # the forecast queue's own figure for 10 noise factors at 12 side by side
H_NFPM = 10
H_NKW = 4


def figures(g, nruns_side=12, nested_only=False):
    """disk and time of a table set from the shapes its grids give (the lpp
    array is float64; the npz holds STD of the same leading shape, small);
    time scaled from the forecast queue's 130 min per run at 10 noise factors
    and 4 companion-scale nodes, linear in the cells of those two axes (an
    upper figure: the orbit integration per amplitude does not grow)"""
    env = dict(WB1_NODES='0,0.8,1', WB1_FPMLOW=g['FPMLOW'], WB1_FPMX=g['FPMX'],
               WB1_WSX=g['WSX'], WB1_FCOMP='fine')
    std, lpp = shapes_from_env(env, kw=g['KW'])
    nfpm, nkw = std[4], std[5]
    nw = len(g['WTS'].split())
    nruns = 2*nw*6*(1 if nested_only else 3)
    b_lpp = 8*int(np.prod(lpp))
    b_std = 8*int(np.prod(std))
    per = H_MIN_PER_RUN*(nfpm/H_NFPM)*(nkw/H_NKW)*(std[7]/4)
    waves = -(-nruns//nruns_side)
    return dict(runs=nruns, nfpm=nfpm, nkw=nkw, std=std, lpp=lpp,
                gb_run=(b_lpp + b_std)/1e9, gb_all=nruns*(b_lpp + b_std)/1e9,
                min_run=per, h_all=waves*per/60,
                h_nested=(-(-(2*nw*6)//nruns_side))*per/60)


def main_cli(a):
    if a[:1] in (['grids'], ['figures']):
        import dr4_wb1_real as W
    if len(a) == 5 and a[0] == 'state':
        std, lpp = shapes_from_env(kw=kw_of_tag(a[2]))
        print(state(a[1], a[2], a[3], a[4], std, lpp))
    elif len(a) == 5 and a[0] == 'recoverable':
        std, lpp = shapes_from_env(kw=kw_of_tag(a[2]))
        gf = gates_in_files(a[2])
        if gf and not gates_failed(a[1], a[4]):
            import time
            with io.open(a[4], 'a', encoding='utf-8', newline='\n') as f_:
                f_.write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} GATES FAILED "
                         f"in {a[1]}; found in {gf}\n")
        if gf or gates_failed(a[1], a[4]):
            print(f'{a[1]}: its fit printed a failed-gates line; it cannot be recovered '
                  f'and this stops the test')
            sys.exit(3)
        st = state(a[1], a[2], a[3], a[4], std, lpp)
        if st not in ('failed', 'partial'):
            print(f'{a[1]}: state {st}; only a failed or partial id is recovered')
            sys.exit(3)
        print(f'{a[1]}: {st}, recoverable')
    elif a[:1] == ['grids'] and len(a) in (2, 3):
        # set k (the rehearsal set of rulings Q) has the grids of q
        if a[1] in ('q', 'k') and len(a) == 2:
            g = W.GRID_Q
        else:
            raise SystemExit(__doc__)
        print(f"FPMX={g['FPMX']}\nFPMLOW={g['FPMLOW']}\nWSX={g['WSX']}\nWTS='{g['WTS']}'\n"
              f"KW={g['KW']}")
    elif a[:1] == ['figures'] and len(a) in (2, 3):
        if a[1] in ('q', 'k'):
            g = W.GRID_Q
        elif a[1] == 'h':
            g = W.GRID_H
        else:
            raise SystemExit(__doc__)
        f = figures(g, nested_only=(a[1] == 'k'))
        print(f"{f['runs']} runs; noise factors {f['nfpm']}, companion-scale nodes "
              f"{f['nkw']}; table STD {f['std']}, lpp "
              f"{f['lpp']} float64: {f['gb_run']:.2f} GB per run, {f['gb_all']:.0f} GB in "
              f"all; at most about {f['min_run']:.0f} min per run at 12 side by side (scaled "
              f"from the forecast queue's {H_MIN_PER_RUN:.0f} min at {H_NFPM} noise factors "
              f"and {H_NKW} scale nodes), about {f['h_all']:.1f} h in all"
              + ('' if a[1] == 'k' else f", {f['h_nested']:.1f} h for the nested third"))
    else:
        raise SystemExit(__doc__)


if __name__ == '__main__':
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    main_cli(sys.argv[1:])
