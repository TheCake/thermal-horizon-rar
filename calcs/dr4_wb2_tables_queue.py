"""WB2 (successor test, PREREG-DR4-WB2.md, section 3, item 3, and section 4): the state
of one id of the queue of the 24 new model tables (calcs/dr4_wb2_tables.sh),
the declaration of the set's grids, and the check of the finished tables.

The 24 tables are the 36 nested tables of WB1's set q (calcs/dr4_wb1_real.sh,
ids q<H>w<W>rnp<P>) at two new eccentricity weights, 0.25 and 0.30, and
nothing else changed. Tag = id = wb2q<H>w<W>rnp<P>, H in 674 730, W in 25 30,
P in 31 101 202 303 404 505. Files (the fit script's names for the tag):
  data/stage9i_finealpha_t3<tag>.txt
  data/stage9i_tables_t3<tag>_<P>_BE.npz
  data/stage9i_lpp_t3<tag>_<P>_BE.npy
Nothing of WB1 carries the prefix wb2q: no file of WB1 can be overwritten.
Queue files: data/dr4_wb2_tables.{log,lock.d,stop,failed},
data/dr4_wb2_tables_console_<tag>_<UTC>.txt.

The rules of state and recovery are WB1's (calcs/dr4_wb1_real_queue.py, whose
functions are imported and not changed), with two differences forced by the
new prefix: the companion-scale grid is the six-node grid KW6 for every wb2q
tag (WB1's kw_of_tag would give four nodes for a tag outside wb1q/wb1k), and
the console prefix is this queue's own.

Usage (repository root):
  py -X utf8 calcs/dr4_wb2_tables_queue.py state <id> <tag> <pop> <log>
  py -X utf8 calcs/dr4_wb2_tables_queue.py recoverable <id> <tag> <pop> <log>
  py -X utf8 calcs/dr4_wb2_tables_queue.py grids        (shell lines; needs WB1_SAMPLE=cand)
  py -X utf8 calcs/dr4_wb2_tables_queue.py figures      (disk and time from the shapes)
  py -X utf8 calcs/dr4_wb2_tables_queue.py verify 25|30|all
      every id of the weight(s): state done, the fit's own gate lines, the
      stored eta and weight, the six scale nodes, the noise factors, the lpp
      shape; then the SHA-256 of every file into data/dr4_wb2_tables_sha256_<sel>.txt
      (refuses to overwrite it). Exit 0 only if every check passes.
"""
import hashlib
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import dr4_wb1_real_queue as Q                                  # noqa: E402

# ---- the declaration of the set (read by value by a decision program; the
# lines keep the textual form of calcs/dr4_wb1_real_queue.py)
KW4 = '0.25,0.35,0.5,0.7'
KW6 = '0.25,0.35,0.5,0.7,1.0,1.4'
KW6_CLASSES = ('wb2q',)
WTS = '25 30'                    # the weights of this set, in queue order
HS = '674 730'
POPS = '31 101 202 303 404 505'
ADIR = 'data/dr4_wb1_pull_A_20261219T112642Z'   # pull A of WB1, the only input of errors
LOG = 'data/dr4_wb2_tables.log'
CONP = 'dr4_wb2_tables_console_'
assert KW4 == Q.KW4 and KW6 == Q.KW6, 'the scale grids differ from WB1\'s queue'
TAG_RE = r'wb2q(674|730)w(10|15|20|25|30)rnp(31|101|202|303|404|505)'
RUN_WTS = ('25', '30')           # the weights the queue builds (10-20: dry only)


def ids(sel='all'):
    """the queue's ids in order: weight 0.25 first, then 0.30; H; P"""
    ws = {'25': ['25'], '30': ['30'], 'all': WTS.split()}[sel]
    return [f'wb2q{h}w{w}rnp{p}' for w in ws for h in HS.split() for p in POPS.split()]


def parse(tag):
    m = re.fullmatch(TAG_RE, tag)
    assert m, f'not a WB2 table tag: {tag!r}'
    return m.groups()            # h, w, p


def twin(tag):
    """the WB1 table whose configuration this tag's equals but for the weight
    (w10/15/20: the very WB1 id; w25/30: WB1's w20 of the same H and P)"""
    h, w, p = parse(tag)
    return f'wb1q{h}w{w if w in ("10", "15", "20") else "20"}rnp{p}'


def kw_of_tag(tag):
    return KW6 if tag.startswith(KW6_CLASSES) else Q.kw_of_tag(tag)


def shapes(tag, env=os.environ):
    return Q.shapes_from_env(env, kw=kw_of_tag(tag))


def gates_in_files(tag, datadir='data'):
    """WB1's rule (the fit's own failed-gates line at the start of a line in
    the text or a console file, moved-aside ones included), with this queue's
    console prefix"""
    names = [f'stage9i_finealpha_t3{tag}.txt'] + sorted(
        x for x in os.listdir(datadir) if x.startswith(f'{CONP}{tag}_'))
    for x in names:
        f = os.path.join(datadir, x)
        if os.path.isfile(f) and re.search(r'(?m)^GATES FAILED \(G9I-0 ', io.open(
                f, encoding='utf-8', errors='replace').read()):
            return f
    return None


def sha_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


FPM_WANT = [0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0, 8.4, 11.8, 16.5]


def grid_env():
    import dr4_wb1_real as W
    return dict(WB1_NODES='0,0.8,1', WB1_FPMLOW=W.GRID_Q['FPMLOW'], WB1_FPMX=W.GRID_Q['FPMX'],
                WB1_WSX=W.GRID_Q['WSX'], WB1_FCOMP='fine')


def check_files(tag, w, p, consoles, datadir='data'):
    """the content checks of one finished table (no state, no log): the fit's
    own gate lines in its text, the weight named in its console's two-epoch
    line, the stored eta and weight, the noise factors, the six scale nodes,
    the lpp shape. -> list of defects (empty = good). Also run on a WB1 table
    by calcs/dr4_wb2_tables_dry.py, to show the checks pass on a known-good one."""
    import numpy as np
    std, lpp = Q.shapes_from_env(grid_env(), kw=KW6)
    txt, tab, lp = Q.files_of(tag, p, datadir)
    wr = float('0.' + w)
    why = []
    for f in (txt, tab, lp):
        if not os.path.exists(f):
            why.append(f'{f} missing')
    if why:
        return why
    t = io.open(txt, encoding='utf-8').read()
    if not re.search(r'(?m)^GATES: .* - ALL PASS$', t):
        why.append('no "GATES: ... ALL PASS" line')
    if not re.search(r'(?m)G9I-2 synthetic census .* -> PASS', t):
        why.append('no G9I-2 PASS line')
    named = [c for c in consoles if f'eta,wr=(1.05, {wr})' in io.open(
        c, encoding='utf-8', errors='replace').read()]
    if not named:
        why.append(f'no console names eta,wr=(1.05, {wr})')
    with np.load(tab, allow_pickle=True) as z:
        if abs(float(z['eta']) - 1.05) > 1e-12 or abs(float(z['wr']) - wr) > 1e-12:
            why.append(f"stored (eta, wr) = ({float(z['eta'])}, {float(z['wr'])})")
        if [float(x) for x in z['FPM']] != FPM_WANT:
            why.append(f"noise factors {list(z['FPM'])}")
        if 'KW' in z.files and [float(x) for x in z['KW']] != [float(x) for x in KW6.split(',')]:
            why.append(f"scale nodes {list(z['KW'])}")
        if tuple(z['STD'].shape) != tuple(std):
            why.append(f"STD shape {z['STD'].shape} (needs {std})")
    a = np.load(lp, mmap_mode='r')
    if tuple(a.shape) != tuple(lpp):
        why.append(f'lpp shape {a.shape} (needs {lpp})')
    return why


def verify(sel):
    out = f'data/dr4_wb2_tables_sha256_{sel}.txt'
    if os.path.exists(out):
        raise SystemExit(f'{out} exists; nothing is overwritten (move it aside first)')
    bad, rows = 0, []
    for tag in ids(sel):
        h, w, p = parse(tag)
        std, lpp = Q.shapes_from_env(grid_env(), kw=KW6)
        st = Q.state(tag, tag, p, LOG, std, lpp)
        txt, tab, lp = Q.files_of(tag, p)
        why = []
        if st != 'done':
            why.append(f'state {st}')
        if gates_in_files(tag) or Q.gates_failed(tag, LOG):
            why.append('failed-gates line')
        if st == 'done':
            cons = sorted(os.path.join('data', x) for x in os.listdir('data')
                          if x.startswith(f'{CONP}{tag}_') and x.endswith('Z.txt'))
            why += check_files(tag, w, p, cons)
        line = f'{tag}: ' + ('OK' if not why else 'BAD: ' + '; '.join(why))
        print(line, flush=True)
        if why:
            bad += 1
        else:
            for f in (txt, tab, lp):
                rows.append(f'{sha_file(f)}  {f}  {os.path.getsize(f)}')
    print(f'{len(ids(sel)) - bad} of {len(ids(sel))} tables pass every check')
    if bad:
        print('NOT COMPLETE: no hash list written')
        sys.exit(1)
    with io.open(out, 'w', encoding='utf-8', newline='\n') as f:
        f.write(f'# WB2 tables, weights {sel}: SHA-256, path, bytes '
                f'(calcs/dr4_wb2_tables_queue.py verify {sel})\n')
        f.write('\n'.join(rows) + '\n')
    print(f'hash list: {out} ({len(rows)} files, '
          f'{sum(int(r.split()[-1]) for r in rows)/1e9:.2f} GB)')


def main_cli(a):
    if len(a) == 5 and a[0] == 'state':
        std, lpp = shapes(a[2])
        print(Q.state(a[1], a[2], a[3], a[4], std, lpp))
    elif len(a) == 5 and a[0] == 'recoverable':
        std, lpp = shapes(a[2])
        gf = gates_in_files(a[2])
        if gf and not Q.gates_failed(a[1], a[4]):
            import time
            with io.open(a[4], 'a', encoding='utf-8', newline='\n') as f_:
                f_.write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} GATES FAILED "
                         f"in {a[1]}; found in {gf}\n")
        if gf or Q.gates_failed(a[1], a[4]):
            print(f'{a[1]}: its fit printed a failed-gates line; it cannot be recovered')
            sys.exit(3)
        st = Q.state(a[1], a[2], a[3], a[4], std, lpp)
        if st not in ('failed', 'partial'):
            print(f'{a[1]}: state {st}; only a failed or partial id is recovered')
            sys.exit(3)
        print(f'{a[1]}: {st}, recoverable')
    elif a == ['grids']:
        import dr4_wb1_real as W
        g = W.GRID_Q
        assert g['KW'] == KW6
        # the grids of WB1's set q, the weights of this set
        print(f"FPMX={g['FPMX']}\nFPMLOW={g['FPMLOW']}\nWSX={g['WSX']}\nWTS='{WTS}'\n"
              f"KW={g['KW']}")
    elif a == ['figures']:
        import dr4_wb1_real as W
        g = dict(W.GRID_Q, WTS=WTS)
        f = Q.figures(g, nested_only=True)
        print(f"{f['runs']} runs (nested only); noise factors {f['nfpm']}, scale nodes "
              f"{f['nkw']}; lpp {f['lpp']} float64: {f['gb_run']:.2f} GB per run, "
              f"{f['gb_all']:.0f} GB in all. Measured on WB1's 36 (data/dr4_wb1_real.log): "
              f"170-200 min per id at 12 side by side.")
    elif len(a) == 2 and a[0] == 'verify' and a[1] in ('25', '30', 'all'):
        verify(a[1])
    else:
        raise SystemExit(__doc__)


if __name__ == '__main__':
    main_cli(sys.argv[1:])
