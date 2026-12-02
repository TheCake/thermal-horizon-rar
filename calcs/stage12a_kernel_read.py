# -*- coding: utf-8 -*-
"""stage12a_kernel_read.py -- 12A: Paper 1's full-sample reads under the
newer transfer rule (pre-registration PREREG-P1-TRANSFER.md).

Paper 1's full-sample fits were built with the older rule for how much of
a hidden companion's orbital motion survives in a Gaia proper motion,
S = min(1, P/17.8 yr); its stratified fits use the derived leakage curve
L(u) = 3(sin u - u cos u)/u^3, u = pi*2.83 yr/P.  This script reads the
full-sample cubes rebuilt under the leakage curve (tag _lker90: the same
grid and the same eccentricity sector as the operative photow3 cubes, so
the rule is the only difference) with the SAME reader code that produced
the numbers Paper 1 prints, and applies the bars fixed in the
pre-registration.

The four readers are loaded as source text and executed with exact-count
string substitutions (the cube loads and the output files only):

  A  calcs/stage7jz_read.py        five-node read (Table 4 row 2, the
                                   classification)
  B  calcs/stage7jz5_eread.py      extended noise grid (Table 4 row 3)
  C  calcs/paper1_figures.py       the pinned-fraction block (rows 4, 5)
  D  calcs/stage11e_paperreads.py  the physical-envelope row (row 1)

C and D run the relevant block under a short header (imports, grids and
the prior line copied from the script by name).  Three things are computed
here, in the scripts' own form:

  - the envelope read per cell, which script D prints without storing
    (asserted against D's printed line wherever it is computed);
  - the kinematics cost of pinning the companion fraction at each of its
    nodes, on the six-node noise grid and on its five-node part.  Script C
    stores the cost of the 0.35 pin on the six-node grid only (asserted to
    1e-9 against the value computed here); no script prints a cost for
    the 0.10 pin;
  - the yes/no statements of bar B5, read from the namespaces of scripts
    A and B.

Three passes:
  R0  identity: no cube substitution.  The text each reader produces must
      equal its committed output file.
  R1  slice identity: the cube loads are replaced by loaders that return
      the photow3 cube, its fpm <= 2.4 slice, and that slice at sq = 0.
      The text must again equal the committed output.
  K   the measurement: the same loaders on the _lker90 cubes.
R0 and R1 stop the read.  So does the self-check of bar B5: each of its
statements must be TRUE on the older rule, where it encodes what Paper 1
says today.  Shifts are computed from the unrounded values in the
readers' namespaces (after R1 and after K).

Usage:  py calcs/stage12a_kernel_read.py identity   -> data/stage12a_identity.txt
        py calcs/stage12a_kernel_read.py            -> data/stage12a_kernel_read.txt
"""
import contextlib, io, os, re, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
MODE = sys.argv[1] if len(sys.argv) > 1 else 'measure'
assert MODE in ('identity', 'measure')
OUTP = ('data/stage12a_identity.txt' if MODE == 'identity'
        else 'data/stage12a_kernel_read.txt')
LINES = []
def P(s=''):
    print(s, flush=True); LINES.append(str(s))
def save():
    io.open(OUTP, 'w', encoding='utf-8', newline='\n').write(
        "\n".join(LINES) + "\n")

CELLS = [('simple', 31), ('simple', 101), ('BE', 31), ('BE', 101)]
FAMS = ('simple', 'BE')
BAND = 0.11         # the amplitude band (pre-registration, Section 5)
DN_HALF = 12.5      # half the registered detection threshold of +25
THR_A, THR_DN = 0.5, 25.0   # the registered detection threshold (bar B4)
PIN_LO, PIN_HI = 0.5, 2.0   # pin costs: factor-of-two window (bar B5, T7)
MIN_BUILD_MIN = 60.0        # a realization logged faster than this is flagged
G8LB2_AUG = ("G8Lb-2 kernel magnitude (slot-1 draws): L q25/50/75/90 = "
             "[0.895, 1.0, 1.0, 1.0] vs S_legacy [0.478, 1.0, 1.0, 1.0]; "
             "mean L/S at P 3-18 yr = 1.66")
NAMES = {'A': 'calcs/stage7jz_read.py', 'B': 'calcs/stage7jz5_eread.py',
         'C': 'calcs/paper1_figures.py, the pinned-fraction block',
         'D': 'calcs/stage11e_paperreads.py, block E1'}

def src_of(name):
    return io.open(os.path.join('calcs', name), encoding='utf-8').read()

def sub(s, old, new, n=1):
    assert s.count(old) == n, f'expected {n} x {old!r}, found {s.count(old)}'
    return s.replace(old, new)

def cut(s, a, b):
    """the text from marker a (kept) to marker b (dropped), each unique"""
    assert s.count(a) == 1 and s.count(b) == 1, (a, s.count(a), b, s.count(b))
    i, j = s.index(a), s.index(b)
    assert i < j
    return s[i:j]

def line_of(s, a):
    """the single source line that starts with a"""
    hits = [l for l in s.split('\n') if l.startswith(a)]
    assert len(hits) == 1, (a, len(hits))
    return hits[0]

def loaders(tag):
    def KC6(seed, law):
        return np.load(f'data/stage7j_cube_full_{tag}_{seed}_{law}.npy')
    def KC5(seed, law):         # the five-node noise grid, fpm <= 2.4
        return KC6(seed, law)[:, :, :, :, :, :, :5]
    def KC5P(seed, law):        # ... at sq = 0 (the 8-dim cube)
        return KC5(seed, law)[..., 0]
    return dict(KC6=KC6, KC5=KC5, KC5P=KC5P)

def run(code, ns, fname):
    ns.setdefault('__file__', os.path.join(HERE, fname))
    ns.setdefault('__name__', 'stage12a_exec')
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(compile(code, fname, 'exec'), ns)
    return ns

L6 = "np.load(f'data/stage7j_cube_full_photow3_{seed}_{law}.npy')"

def reader_A(ld):
    s = src_of('stage7jz_read.py')
    s = s.split("with open('data/stage7jz_read.txt', 'w') as f:")
    assert len(s) == 2
    s = s[0]
    if ld:
        s = sub(s, "np.load(f'data/stage7j_cube_full_photow_{seed}_{law}.npy')",
                'KC5(seed, law)')
        s = sub(s, "np.load(f'data/stage7j_cube_full_photo_{seed}_{law}.npy')",
                'KC5P(seed, law)')
        s = sub(s, "np.load(f'data/stage7j_cube_full_photow_{s}_{law}.npy')",
                'KC5(s, law)')
    ns = run(s, dict(ld or {}), 'stage7jz_read.py')
    return ns, "\n".join(ns['L']) + "\n"

def reader_B(ld):
    s = src_of('stage7jz5_eread.py')
    s = s.split("with open('data/stage7jz5_eread.txt', 'w') as f:")
    assert len(s) == 2
    s = s[0]
    if ld:
        s = sub(s, L6, 'KC6(seed, law)')
    ns = run(s, dict(ld or {}), 'stage7jz5_eread.py')
    return ns, "\n".join(ns['OUT']) + "\n"

def reader_C(ld):
    s = src_of('paper1_figures.py')
    head = "\n".join([
        'import numpy as np',
        'LC = []',
        'def P(s):',
        '    LC.append(s)',
        line_of(s, 'A5 = np.array('),
        line_of(s, 'E_GRID = np.array('),
        line_of(s, 'prior_eta = '),
        line_of(s, 'ORDER4 = '),
    ])
    blk = cut(s, '# ---------------- Fig 3b recompute',
              '# comparator: round54_gb.txt GB-3')
    prt = cut(s, 'P("operative fcomp-pinned table (CS = 2.0 cubes): "',
              'P(f"G-F4 fcomp-pinned')
    if ld:
        blk = sub(blk, L6, 'KC6(seed, law)')
    else:
        assert blk.count(L6) == 1
    ns = run(head + "\n" + blk + "\n" + prt, dict(ld or {}),
             'paper1_figures.py')
    assert len(ns['LC']) == 1
    return ns, ns['LC'][0] + "\n"

def reader_D(ld):
    s = src_of('stage11e_paperreads.py')
    s = s.split('# ---- E2:')
    assert len(s) == 2
    s = sub(s[0], "io.open('data/stage11e_paperreads.txt', 'w', "
            "encoding='utf-8')", 'io.StringIO()')
    if ld:
        s = sub(s, L6, 'KC6(seed, law)')
    else:
        assert s.count(L6) == 1
    ns = run(s, dict(ld or {}), 'stage11e_paperreads.py')
    os.chdir(ROOT)
    t = [l for l in ns['OUT'].getvalue().split('\n') if '] PHYS: ' in l]
    assert len(t) == 4
    return ns, "\n".join(t) + "\n"

def committed(path, pick=None):
    t = io.open(path, encoding='utf-8', newline='').read().replace('\r\n', '\n')
    if pick:
        t = "\n".join(l for l in t.split('\n') if pick(l)) + "\n"
    return t

REF = {
    'A': lambda: committed('data/stage7jz_read.txt'),
    'B': lambda: committed('data/stage7jz5_eread.txt'),
    'C': lambda: committed('data/paper1_figs.txt', lambda l: l.startswith(
        'operative fcomp-pinned table (CS = 2.0 cubes): ')),
    'D': lambda: committed('data/stage11e_paperreads.txt',
                           lambda l: '] PHYS: ' in l),
}
READ = {'A': reader_A, 'B': reader_B, 'C': reader_C, 'D': reader_D}

def metrics(ns, tx):
    """the unrounded numbers behind the printed ones, per reader"""
    a, b, c, d = ns['A'], ns['B'], ns['C'], ns['D']
    m = {}
    op = a['OPER']
    m['A_cell'] = {(l, s): a['res'][(l, s, op)][:2] for l, s in CELLS}
    m['A_mean'] = {v[0]: (float(v[1]), float(v[2]))
                   for v in a['verdict_lines']}
    m['A_psq'] = {v[0]: float(v[3]) for v in a['verdict_lines']}
    m['A_ext'] = bool(a['ext_needed'])
    m['A_class'] = ('NOT GIVEN (deferral rule fired)' if a['ext_needed']
                    else a['v'])
    m['A_oper'] = op
    # what the statements of bar B5 read from script A: the posteriors at
    # the operative anchor on the script's own grids, its scan over the
    # centre of the companion prior (sigma 0.03, centres up to 0.30; one
    # span and one largest mean lnL per family) and its width-channel label
    m['A_post'] = {(l, s): {k: np.asarray(v, float)
                            for k, v in a['res'][(l, s, op)][2].items()}
                   for l, s in CELLS}
    m['A_grid'] = {'fcomp': a['FCOMP'], 'wr': a['WR_GRID'], 'sq': a['SQ'],
                   'kw': a['KW']}
    assert len(a['spans']) == 2 and len(a['dmaxs']) == 2
    m['A_span'] = {l: float(v) for l, v in zip(FAMS, a['spans'])}
    m['A_dmax'] = {l: float(v) for l, v in zip(FAMS, a['dmaxs'])}
    m['A_curve'] = a['cv']
    m['A_d1'] = (None if a['ext_needed'] else
                 a['d1'] + (' +SQ-EDGE-FLAG' if a['ef'] else ''))
    m['B_cell'] = {(r[0], r[1]): (float(r[2]), float(r[3]))
                   for r in b['rows']}
    m['B_p30'] = {(r[0], r[1]): float(r[4][-1]) for r in b['rows']}
    for fv in (0.10, 0.20, 0.35):
        m[f'C{fv:.2f}'] = {(l, s): tuple(map(float, c['pin'][(l, s, fv)]))
                           for l, s in CELLS}
    m['C_D2'] = {(l, s): float(c['D2cur'][(l, s)]) for l, s in CELLS}
    # the envelope row prints without storing: the reader's own read6 on
    # the reader's own slice expression (stage11e_paperreads.py, block E1)
    m['D_cell'], m['PROF6'], m['PROF5'] = {}, {}, {}
    for l, s in CELLS:
        c6 = d['KC6'](s, l) if 'KC6' in d else np.load(
            f'data/stage7j_cube_full_photow3_{s}_{l}.npy')
        cb = c6 + d['prior_eta'].reshape((1, 2, 1, 1, 1, 1, 1, 1, 1))
        am, dn, _ = d['read6'](cb[:, :, :, :, :, :, :3])
        m['D_cell'][(l, s)] = (float(am), float(dn))
        # ... and must reproduce reader D's printed line for the cell
        want = f"[{l} {s}] PHYS: a_marg={am:.2f} dN={dn:+.1f} "
        assert tx['D'].count(want) == 1, f'envelope re-read differs: {want}'
        # kinematics cost of pinning the companion fraction at each node:
        # the form of paper1_figures.py's D2cur (the cube with the eta
        # prior; its largest value minus the largest value inside the
        # pinned slice), on the six-node noise grid and on its five-node
        # part (fpm <= 2.4).  At the 0.35 node the six-node value must
        # reproduce the script's stored D2cur.
        for key, cc in (('PROF6', cb), ('PROF5', cb[:, :, :, :, :, :, :5])):
            g = float(np.nanmax(cc))
            m[key][(l, s)] = [g - float(np.nanmax(cc[:, :, :, k:k+1]))
                              for k in range(cc.shape[3])]
        assert abs(m['PROF6'][(l, s)][3] - m['C_D2'][(l, s)]) <= 1e-9, \
            f'pin-cost form differs at 0.35: {l} {s}'
    return m

def node(m, c, ax):
    """(grid value, posterior) of the node with the largest posterior"""
    p = m['A_post'][c][ax]
    i = int(np.argmax(p))
    return float(m['A_grid'][ax][i]), float(p[i])

def percell(f):
    return "; ".join(f"{l} {s} {f((l, s))}" for l, s in CELLS)

def statements(m, ref):
    """bar B5: Paper 1's worded statements about the full-sample fit, each
    as a yes/no read from the scripts' namespaces.  ref = the older-rule
    metrics (T7 compares the pin costs with them).  Returns a list of
    (key, statement, truth, the values it was read from)."""
    out = []
    nf = {c: node(m, c, 'fcomp') for c in CELLS}
    out.append((
        'T1', 'read A: the companion-fraction node with the largest '
        'posterior is 0.20 in all four cells',
        all(abs(nf[c][0]-0.20) < 1e-9 for c in CELLS),
        percell(lambda c: f"{nf[c][0]:.2f} (P {nf[c][1]:.3f})")))
    out.append((
        'T2', 'read A: the scan over the centre of the companion prior '
        f'moves the mean amplitude by at most {BAND} in each family, and '
        'the script does not read KNEE-REAPPEARS',
        max(m['A_span'].values()) <= BAND
        and m['A_curve'] != 'KNEE-REAPPEARS',
        "; ".join(f"{l} span {m['A_span'][l]:.3f}, largest mean lnL "
                  f"{m['A_dmax'][l]:+.2f}" for l in FAMS)
        + f"; script reading {m['A_curve']}"))
    nq = {c: node(m, c, 'sq') for c in CELLS}
    out.append((
        'T3', 'read A: the script labels the width channel CHANNEL-USED '
        'with no edge flag, and the width node with the largest posterior '
        'is 0.1 in all four cells',
        m['A_d1'] == 'CHANNEL-USED'
        and all(abs(nq[c][0]-0.1) < 1e-9 for c in CELLS),
        f"script label {m['A_d1'] or 'not given (deferral rule fired)'}; "
        + "; ".join(f"{l} mean P(width > 0) {m['A_psq'][l]:.3f}"
                    for l in FAMS) + "; "
        + percell(lambda c: f"{nq[c][0]:.1f} (P {nq[c][1]:.3f})")))
    p30 = m['B_p30']
    out.append((
        'T4', 'read B: the top node of the noise grid (3.0) holds more '
        'than half of the posterior in exactly three of the four cells',
        sum(p30[c] > 0.5 for c in CELLS) == 3,
        percell(lambda c: f"{p30[c]:.4f}")
        + f"; above 0.5: {sum(p30[c] > 0.5 for c in CELLS)}; at 0.985 or "
        f"more (prints as 99%): {sum(p30[c] >= 0.985 for c in CELLS)}"))
    nw = {c: node(m, c, 'wr') for c in CELLS}
    out.append((
        'T5', 'read A: the near-parabolic weight with the largest '
        'posterior is 0.20 in all four cells',
        all(abs(nw[c][0]-0.20) < 1e-9 for c in CELLS),
        percell(lambda c: f"{nw[c][0]:.2f} (P {nw[c][1]:.3f})")))
    zero = [c for c in CELLS if m['B_cell'][c][0] == 0.0]
    out.append((
        'T6', 'read B: exactly one cell has an amplitude of exactly zero, '
        'and it is a cell of the simple family',
        len(zero) == 1 and zero[0][0] == 'simple',
        "cells at exactly zero: "
        + (", ".join(f"{l} {s}" for l, s in zero) if zero else "none")))
    rat = {(key, k, c): m[key][c][k] / ref[key][c][k]
           for key in ('PROF6', 'PROF5') for k in (1, 3) for c in CELLS}
    out.append((
        'T7', 'the kinematics cost of each pin (0.10 and 0.35), in each '
        'cell and on either noise grid, lies between half and twice its '
        'older-rule value',
        all(PIN_LO <= v <= PIN_HI for v in rat.values()),
        "ratio to the older-rule value, cells in the order simple 31, "
        "simple 101, BE 31, BE 101: " + "; ".join(
            f"{'six' if key == 'PROF6' else 'five'}-node grid at "
            f"{'0.10' if k == 1 else '0.35'} "
            + "/".join(f"{rat[(key, k, c)]:.2f}" for c in CELLS)
            for key in ('PROF6', 'PROF5') for k in (1, 3))))
    return out

def do_pass(name, ld):
    ns, tx, ok = {}, {}, True
    for k in 'ABCD':
        ns[k], tx[k] = READ[k](ld)
        if name in ('R0', 'R1'):
            same = (tx[k] == REF[k]())
            ok &= same
            P(f"  {name} reader {k}: text {'IDENTICAL to' if same else 'DIFFERS from'}"
              f" the committed output ({len(tx[k].splitlines())} lines)")
            if not same:
                ref = REF[k]().split('\n')
                for i, (x, y) in enumerate(zip(tx[k].split('\n'), ref)):
                    if x != y:
                        P(f"    first difference, line {i+1}:")
                        P(f"      got  {x[:200]}")
                        P(f"      want {y[:200]}")
                        break
    return ns, ok, tx

def rng(d, j):
    v = [d[c][j] for c in CELLS]
    return min(v), max(v)

# the identity output carries no date: a re-run reproduces it byte for byte
P(f"stage12a_kernel_read.py [{MODE}]" + (
    '' if MODE == 'identity' else f" -- {time.strftime('%Y-%m-%d %H:%M:%S')}"))
P("identity passes (they stop the read): the four scripts, loaded as "
  "source, on the committed cubes with the tag photow3")
ns0, ok0, _ = do_pass('R0', None)
ns1, ok1, tx1 = do_pass('R1', loaders('photow3'))
P(f"R0 {'PASS' if ok0 else 'FAIL'}; R1 {'PASS' if ok1 else 'FAIL'}")
if not (ok0 and ok1):
    P("ABORT: an identity pass failed; nothing is measured")
    save()
    sys.exit(1)
m0 = metrics(ns1, tx1)

def show(tag, m):
    P(f"[{tag}] A five-node read @ {m['A_oper']}: " + "; ".join(
        f"{l} {s} {m['A_cell'][(l, s)][0]:.3f}/{m['A_cell'][(l, s)][1]:+.2f}"
        for l, s in CELLS))
    P(f"[{tag}] A means over the two realizations: " + "; ".join(
        f"{l} a = {m['A_mean'][l][0]:.3f}, dN = {m['A_mean'][l][1]:+.2f}, "
        f"P(sq>0) = {m['A_psq'][l]:.2f}" for l in FAMS)
      + f"; deferral rule {'FIRES' if m['A_ext'] else 'silent'}; "
      f"class {m['A_class']}")
    # no bar reads this line: Paper 1 makes no statement about it
    P(f"[{tag}] A scale factor on the companions' wobble (grid "
      + " / ".join(f"{v:g}" for v in m['A_grid']['kw'])
      + "), node with the largest posterior: " + percell(
          lambda c: "{:g} (P {:.3f})".format(*node(m, c, 'kw'))))
    P(f"[{tag}] B extended noise grid: " + "; ".join(
        f"{l} {s} {m['B_cell'][(l, s)][0]:.3f}/{m['B_cell'][(l, s)][1]:+.2f}"
        f" P(fpm=3.0) {m['B_p30'][(l, s)]:.3f}" for l, s in CELLS))
    # no bar reads this line: Paper 1 prints the difference in Section 4.2
    bm = {l: [float(np.mean([m['B_cell'][c][j] for c in CELLS if c[0] == l]))
              for j in (0, 1)] for l in FAMS}
    P(f"[{tag}] A minus B, means over the two realizations: " + "; ".join(
        f"{l} a {m['A_mean'][l][0]-bm[l][0]:+.3f}, "
        f"dN {m['A_mean'][l][1]-bm[l][1]:+.2f}" for l in FAMS))
    for fv in ('0.10', '0.20', '0.35'):
        P(f"[{tag}] C pinned at {fv}: " + "; ".join(
            f"{l} {s} {m['C'+fv][(l, s)][0]:.3f}/{m['C'+fv][(l, s)][1]:+.2f}"
            for l, s in CELLS))
    P(f"[{tag}] D physical envelope (fpm <= 1.8): " + "; ".join(
        f"{l} {s} {m['D_cell'][(l, s)][0]:.3f}/{m['D_cell'][(l, s)][1]:+.2f}"
        for l, s in CELLS))
    for key, lab in (('PROF6', 'six-node noise grid'),
                     ('PROF5', 'five-node noise grid (fpm <= 2.4)')):
        P(f"[{tag}] kinematics cost of pinning the companion fraction at "
          f"0 / 0.10 / 0.20 / 0.35 / 0.50 / 0.70, {lab}: " + "; ".join(
              f"{l} {s} " + " / ".join(f"{v:.2f}" for v in m[key][(l, s)])
              for l, s in CELLS))

def show_statements(tag, st):
    for key, lab, ok, det in st:
        P(f"[{tag}] {key} {'TRUE ' if ok else 'FALSE'} {lab}")
        P(f"        read from: {det}")

P("")
P("older rule, S = min(1, P/17.8 yr) (the cubes Paper 1 prints from; "
  "amplitude / lnL over Newton):")
show('older', m0)
P("")
P("the statements of bar B5 on the older rule (each must be TRUE here: "
  "they encode what Paper 1 says today):")
st0 = statements(m0, m0)
show_statements('older', st0)
if not all(x[2] for x in st0):
    P("ABORT: a statement of bar B5 is FALSE on the older rule; the "
      "statements do not encode Paper 1; nothing is measured")
    save()
    sys.exit(1)
P("B5 self-check PASS")

if MODE == 'identity':
    P("")
    P("identity mode: no _lker90 cube is opened; nothing is measured")
    save()
    print(f"saved: {OUTP}")
    sys.exit(0)

# ---- K: the measurement -------------------------------------------------
def measurement():
    # every new cube present, of the photow3 shape, and finite everywhere
    for l, s in CELLS:
        shp = np.load(f'data/stage7j_cube_full_photow3_{s}_{l}.npy').shape
        for kind in ('cube', 'cubevt'):
            pth = f'data/stage7j_{kind}_full_lker90_{s}_{l}.npy'
            assert os.path.exists(pth), f'missing {pth}'
            arr = np.load(pth)
            assert arr.shape == shp, f'shape {arr.shape} != {shp}: {pth}'
            assert np.isfinite(arr).all(), f'non-finite value in {pth}'
    log = io.open('data/stage7j_full_lker90.txt', encoding='utf-8',
                  errors='replace').read().split('\n')
    # one run, started from nothing: one header line, for both realizations
    hd = [x for x in log if x.startswith('STAGE 7J-B ')]
    P("")
    P("the build log (data/stage7j_full_lker90.txt):")
    for l in hd:
        P("  " + l)
    assert len(hd) == 1, (f'{len(hd)} header lines in the build log, '
                          f'expected 1 (a restart or a second run)')
    assert hd[0].startswith('STAGE 7J-B full seeds [31, 101]:'), \
        'the header line is not that of the registered command'
    g1 = [l for l in log if l.startswith('G12A-1 ')]
    for l in g1:
        P("  " + l)
    # exactly one G12A-1 line per cell, with both of its clauses passed
    assert len(g1) == 4, f'{len(g1)} G12A-1 lines, expected 4'
    for l, s in CELLS:
        hit = [x for x in g1 if x.startswith(f'G12A-1 full seed {s} {l}:')]
        assert len(hit) == 1, f'G12A-1 line for {l} {s}: {len(hit)}'
        assert hit[0].count('-> PASS') == 2 and 'FAIL' not in hit[0], \
            f'G12A-1 not clean: {l} {s}'
    assert not any('FAIL' in x for x in log), 'a FAIL line in the build log'
    g2a = [x for x in log if x.startswith('G8Lb-2 ')]
    g2 = sorted(set(g2a))
    for l in g2:
        P("  " + l)
    P(f"  G8Lb-2: printed {len(g2a)} times; "
      f"{'identical to' if g2 == [G8LB2_AUG] else 'DIFFERS from'} "
      f"the August line")
    tm = [(int(a), float(b)) for x in log
          for a, b in re.findall(r'seed (\d+) done \(([0-9.]+) min\)', x)]
    P("  build times: " + ", ".join(f"seed {a} {b:.1f} min" for a, b in tm)
      + ("" if tm and all(b >= MIN_BUILD_MIN for _, b in tm) else
         f"  ** FLAG: a realization under {MIN_BUILD_MIN:.0f} min, or no time "
         f"line; the run is void and is repeated (pre-registration, "
         f"Section 2) **"))
    # each realization built once, in the order of the command
    assert [a for a, _ in tm] == [31, 101], \
        f'"seed N done" lines for {[a for a, _ in tm]}, expected [31, 101]'
    P("")
    P("newer rule, L(u) = 3(sin u - u cos u)/u^3, u = pi*2.83 yr/P "
      "(the _lker90 cubes):")
    nsK, _, txK = do_pass('K', loaders('lker90'))
    mK = metrics(nsK, txK)
    show('newer', mK)

    P("")
    P("the four scripts' own text under the newer rule, in full:")
    for k in 'ABCD':
        P(f"--- reader {k} ({NAMES[k]})")
        for l in txK[k].rstrip('\n').split('\n'):
            P("  " + l)
    ge0 = [x for x in txK['B'].split('\n') if 'GE0(lineage-BREAK)' in x]
    P(f"--- script B's own October check GE0 on the new cubes (not a check "
      f"of this stage; where the new cubes come from is established by "
      f"G12A-1): "
      f"{sum(x.split(' | ')[0].endswith('PASS') for x in ge0)} PASS, "
      f"{sum(x.split(' | ')[0].endswith('FAIL') for x in ge0)} FAIL of {len(ge0)}")

    P("")
    P("shifts, newer minus older (unrounded values; amplitude, lnL):")
    for l in FAMS:
        P(f"  A mean over the two realizations, {l}: d_alpha = "
          f"{mK['A_mean'][l][0]-m0['A_mean'][l][0]:+.3f}, "
          f"d_dN = {mK['A_mean'][l][1]-m0['A_mean'][l][1]:+.2f}")
    READS = (('A_cell', 'A'), ('B_cell', 'B'), ('C0.10', 'C0.10'),
             ('C0.20', 'C0.20'), ('C0.35', 'C0.35'), ('D_cell', 'D'))
    big = []
    for c in CELLS:
        P(f"  {c[0]} {c[1]}: " + "  ".join(
            f"{lab} {mK[key][c][0]-m0[key][c][0]:+.3f}/"
            f"{mK[key][c][1]-m0[key][c][1]:+.2f}" for key, lab in READS))
        P(f"  {c[0]} {c[1]}: pin cost, six-node grid: at 0.10 "
          f"{mK['PROF6'][c][1]-m0['PROF6'][c][1]:+.2f}, at 0.35 "
          f"{mK['PROF6'][c][3]-m0['PROF6'][c][3]:+.2f}; five-node grid: "
          f"at 0.10 {mK['PROF5'][c][1]-m0['PROF5'][c][1]:+.2f}, at 0.35 "
          f"{mK['PROF5'][c][3]-m0['PROF5'][c][3]:+.2f}")
        for key, lab in READS:
            if abs(mK[key][c][0]-m0[key][c][0]) > BAND:
                big.append(f"{lab} {c[0]} {c[1]}")
    P("  reads whose amplitude moved by more than "
      f"{BAND} in a cell: {', '.join(big) if big else 'none'}")
    P("  B, P(fpm=3.0): " + percell(
        lambda c: f"{m0['B_p30'][c]:.4f} -> {mK['B_p30'][c]:.4f}"))
    P("  A, scan over the centre of the companion prior: " + "; ".join(
        f"{l} span {m0['A_span'][l]:.3f} -> {mK['A_span'][l]:.3f}, largest "
        f"mean lnL {m0['A_dmax'][l]:+.2f} -> {mK['A_dmax'][l]:+.2f}"
        for l in FAMS)
      + f"; script reading {m0['A_curve']} -> {mK['A_curve']}")

    P("")
    P("the bars (PREREG-P1-TRANSFER.md, Section 5):")
    b1 = {l: abs(mK['A_mean'][l][0]-m0['A_mean'][l][0]) for l in FAMS}
    B1 = all(v <= BAND for v in b1.values())
    P(f"  B1 |d_alpha| <= {BAND} on read A's means over the two "
      f"realizations: " + ", ".join(f"{l} {b1[l]:.3f}" for l in b1)
      + f" -> {'PASS' if B1 else 'FAIL'}")
    cls = mK['A_class'].startswith('AMBIGUOUS-CARRIED')
    dnh = all(mK['A_mean'][l][1] <= DN_HALF for l in FAMS)
    B2 = cls and (not mK['A_ext']) and dnh
    P(f"  B2 classification unchanged (AMBIGUOUS-CARRIED: "
      f"{'yes' if cls else 'NO'}), deferral rule silent "
      f"({'yes' if not mK['A_ext'] else 'NO'}), mean lnL over Newton "
      f"<= {DN_HALF:+.1f} in both families ({'yes' if dnh else 'NO'}) "
      f"-> {'PASS' if B2 else 'FAIL'}")
    ROWS3 = (('B_cell', 'extended noise grid'), ('C0.10', 'pinned at 0.10'),
             ('C0.20', 'pinned at 0.20'), ('D_cell', 'physical envelope'))
    B3 = True
    for key, lab in ROWS3:
        lo0, hi0 = rng(m0[key], 0); loK, hiK = rng(mK[key], 0)
        ok = abs(loK-lo0) <= BAND and abs(hiK-hi0) <= BAND
        B3 &= ok
        P(f"  B3 {lab}: amplitude range {lo0:.3f}-{hi0:.3f} -> {loK:.3f}-{hiK:.3f} "
          f"(ends move {loK-lo0:+.3f}, {hiK-hi0:+.3f}); lnL range "
          f"{rng(m0[key], 1)[0]:+.2f}..{rng(m0[key], 1)[1]:+.2f} -> "
          f"{rng(mK[key], 1)[0]:+.2f}..{rng(mK[key], 1)[1]:+.2f} -> "
          f"{'PASS' if ok else 'FAIL'}")
    z35 = rng(mK['C0.35'], 0)[1]
    ok = z35 <= BAND
    B3 &= ok
    P(f"  B3 pinned at 0.35: largest amplitude over the four cells {z35:.3f} "
      f"(older {rng(m0['C0.35'], 0)[1]:.3f}) <= {BAND} -> {'PASS' if ok else 'FAIL'}")
    def over(v):
        return bool(v[0] >= THR_A and v[1] >= THR_DN)
    B4 = True
    for key, lab in (('A_cell', 'five-node read'),) + ROWS3:
        s0 = [over(m0[key][c]) for c in CELLS]
        sK = [over(mK[key][c]) for c in CELLS]
        ok = (s0 == sK)
        B4 &= ok
        P(f"  B4 {lab}: cells at amplitude >= {THR_A} with lnL >= +{THR_DN:.0f}, "
          f"older {sum(s0)}/4 -> newer {sum(sK)}/4"
          + ("" if ok else "; changed: " + ", ".join(
              f"{c[0]} {c[1]}" for c, x, y in zip(CELLS, s0, sK) if x != y))
          + f" -> {'PASS' if ok else 'FAIL'}")
    stK = statements(mK, m0)
    B5 = all(x[2] for x in stK)
    P("  B5 the worded statements, under the newer rule:")
    show_statements('newer', stK)
    P(f"  B5: {sum(x[2] for x in stK)} of {len(stK)} TRUE"
      + ("" if B5 else "; FALSE: " + ", ".join(x[0] for x in stK if not x[2]))
      + f" -> {'PASS' if B5 else 'FAIL'}")
    P("")
    bars = (('B1', B1), ('B2', B2), ('B3', B3), ('B4', B4), ('B5', B5))
    P(f"==> 12A VERDICT: {'WITHIN' if all(v for _, v in bars) else 'OUTSIDE'}"
      "  [" + "; ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in bars)
      + "]")

try:
    measurement()
except Exception as e:      # the lines so far are kept, with the failure
    P("")
    P(f"ABORT in the measurement: {type(e).__name__}: {e}")
    P("no verdict; nothing is quoted from this file")
    save()
    raise
save()
print(f"saved: {OUTP}")
