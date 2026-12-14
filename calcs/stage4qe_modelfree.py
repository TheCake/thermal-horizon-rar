"""
STAGE 4QE, part E1: the model-free statistics of Paper 1 on pair velocities
with the turn of the east/north axes between the two stars removed
(stage 4QB; the switch T3_ROT=1 of calcs/dr4_t3_loader.py). No GPU, no
network, EDR3 catalogue only.

How it works. Every statistic below was printed by an older script that
carries its own copy of the loader lines (the plain difference of the
proper-motion components). This driver retypes none of them. For each one it
  1. reads the script's source and executes it as it stands, with its output
     paths pointed at a temporary directory, and compares what it prints with
     the stored output line for line (the switch-off point; it comes first);
  2. executes the same source again with ONE change: on the line(s) that
     form the proper-motion difference, the term returned by
     dr4_t3_loader._triad_turn (the function behind the loader's switch) is
     subtracted. Where the script builds the pipeline velocity of the 14,071
     pairs, the result is compared with dr4_t3_loader.t3_load() under
     T3_ROT=1 (mark: largest difference <= 1e-12).
The correction is not written a second time, the loader is not modified, no
older script is edited and no stored output is overwritten (checked by hash
at the end). Bootstrap intervals use each script's own seed and draw order,
because the script's own lines are what runs.

Scripts executed (whole, or the block named):
  stage7i_ablations.py      up to its strict-mask part: the pair list, the
                            counts of the two conventions
  stage11g_censusmatched.py its data-side block: band and overshoot counts
                            per separation bin
  paper1_figures.py         its loader, anchor and census blocks
  stage9e_mlquality.py      whole: Table 3, model-free column, D, bootstrap
  stage4q_perspective.py    whole: slope, prediction, component ratios
  stage2c_vtilde_data.py    whole: the ratio without the radial-velocity term
  stage4j_gamma82.py        whole: the formal-noise leakage reference
  stage7l_cookmask.py       whole: the Cookson proxy selection
  stage7l_step.py           its data block: the step on that selection
  stage7i_material.py       whole: the ratios under the multiplicity cuts
  stage8kb_nss.py           whole (cached pulls only): the non-single-star
                            and radial-velocity flags of the band pairs
Model expectations (the 4.2-4.3 band pairs and the like) are NOT recomputed
here: they need the GPU. Probabilities that set a new count against them are
given at the stored expectations, which are printed to two decimals, with
the range that rounding allows.

usage (from the repository root; under a minute):
    py -X utf8 calcs/stage4qe_modelfree.py
writes data/stage4qe_modelfree.txt   the checks, the table, the membership
       data/ceiling_pairs_rot.csv    the pair list recounted, same columns
                                     as data/ceiling_pairs.csv
"""
import contextlib
import csv
import hashlib
import io
import os
import re
import shutil
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))
sys.path.insert(0, HERE)
for _k in ('T3_SRC', 'T3_VEL', 'T3_PULLDIR', 'T3_PLX', 'STAGE4Q_PATH',
           'SEL_LEGACY'):
    if _k in os.environ:
        sys.exit(f"stage 4QE E1 is EDR3 only: unset {_k} and run again")
if os.environ.get('T3_ROT', '') != '':
    sys.exit("stage 4QE E1 starts with the switch off: unset T3_ROT")

from astropy.io import fits  # noqa: E402
from scipy.stats import binom, poisson  # noqa: E402
import dr4_t3_loader as LDR  # noqa: E402

OUT = 'data/stage4qe_modelfree.txt'
CSV_OLD = 'data/ceiling_pairs.csv'
CSV_NEW = 'data/ceiling_pairs_rot.csv'
TMP = tempfile.mkdtemp(prefix='stage4qe_')
T0 = time.time()

CHK, TAB, MEM, NOT, INFO = [], [], [], [], []
NFAIL = [0]


def check(name, good, a, b):
    """one line per identity check, with both values"""
    if not good:
        NFAIL[0] += 1
    s = f"{'PASS' if good else 'FAIL'}  {name}: {a} | {b}"
    CHK.append(s)
    print(s, flush=True)


def row(pid, line, what, printed, off, on, iv=''):
    TAB.append((pid, str(line), what, str(printed), str(off), str(on), iv))


# ---- stored outputs that must stay as they are ---------------------------
STORED = ['data/ceiling_pairs.csv', 'data/stage7i_precheck.txt',
          'data/stage7i_strictmask.npy', 'data/stage7i_material.txt',
          'data/stage11g_censusmatched.txt', 'data/paper1_figs.txt',
          'data/stage9e_mlquality.txt', 'data/stage4q_perspective.txt',
          'data/stage4j_gamma82.txt', 'data/stage7l_cookmask.npy',
          'data/stage7l_step.txt', 'data/stage8kb_nss.txt',
          'data/stage8kb_src.csv', 'data/stage8kb_orb.csv',
          'data/stage8kb_acc.csv', 'data/stage8kb_trend.csv',
          'data/stage8o_extrv.txt', 'data/stage4qb_rotation.txt']


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for blk in iter(lambda: f.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


HASH0 = {p: sha(p) for p in STORED}


# ---- helpers ---------------------------------------------------------------
def read_src(path):
    return io.open(path, encoding='utf-8-sig').read()


def stored_lines(path):
    return io.open(path, encoding='utf-8-sig').read().splitlines()


def sub(src, old, new, n=1):
    assert src.count(old) == n, (old, src.count(old))
    return src.replace(old, new)


def execute(tag, src, extra=None):
    """run a script's source; returns its namespace and its printed lines"""
    g = {'__name__': '__main__'}
    if extra:
        g.update(extra)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(compile(src, f'<{tag}>', 'exec'), g)
    return g, buf.getvalue().splitlines()


def same(a, b, skip=None):
    """line-for-line comparison; lines matching `skip` are left out of both.
    Returns (equal, number of equal lines, number compared, first difference)"""
    if skip is not None:
        a = [x for x in a if not re.search(skip, x)]
        b = [x for x in b if not re.search(skip, x)]
    n = max(len(a), len(b))
    eq = sum(1 for x, y in zip(a, b) if x == y)
    first = ''
    for i in range(n):
        x = a[i] if i < len(a) else '<none>'
        y = b[i] if i < len(b) else '<none>'
        if x != y:
            first = f" first difference at line {i + 1}: {x!r} | {y!r}"
            break
    return (eq == n and len(a) == len(b)), eq, n, first


def filecheck(name, stored, new, skip=None):
    good, eq, n, first = same(stored, new, skip)
    check(name, good, f"stored {len(stored)} lines",
          f"equal {eq} of {n} compared{first}")
    return good


def grab(pattern, lines, cast=float, flags=0):
    """first regex match over the lines, groups cast"""
    m = re.search(pattern, '\n'.join(lines), flags | re.M)
    assert m, pattern
    g = m.groups()
    return cast(g[0]) if len(g) == 1 else tuple(cast(x) for x in g)


# the three forms of the proper-motion difference in the older scripts and
# their corrected forms (operation order of the loader: difference, minus
# the turn, plus the radial-velocity term)
VEL_A = ("vx_ = d['pmra2']-d['pmra1'] + pmcor_*sux_\n"
         "vy_ = d['pmdec2']-d['pmdec1'] + pmcor_*suy_")
VEL_A_ON = ("vx_ = d['pmra2']-d['pmra1'] - _SPX + pmcor_*sux_\n"
            "vy_ = d['pmdec2']-d['pmdec1'] - _SPY + pmcor_*suy_")
VEL_B = "vx = d['pmra2']-d['pmra1']; vy = d['pmdec2']-d['pmdec1']"
VEL_B_ON = ("vx = d['pmra2']-d['pmra1'] - _SPX; "
            "vy = d['pmdec2']-d['pmdec1'] - _SPY")
VEL_C = ("vx = d['pmra2']-d['pmra1'] + pmcor*sx_/sn_\n"
         "vy = d['pmdec2']-d['pmdec1'] + pmcor*sy_/sn_")
VEL_C_ON = ("vx = d['pmra2']-d['pmra1'] - _SPX + pmcor*sx_/sn_\n"
            "vy = d['pmdec2']-d['pmdec1'] - _SPY + pmcor*sy_/sn_")

# ---- the catalogue, read once and handed to every script -----------------
_real_open = fits.open


class _Cached:
    def __init__(self, hdul):
        self._h = hdul

    def __getitem__(self, i):
        return self._h[i]

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


_HD = _Cached(_real_open(LDR.CATALOGUE, memmap=False))


def _open(path, *a, **k):
    if os.path.normpath(str(path)) == os.path.normpath(LDR.CATALOGUE):
        return _HD
    return _real_open(path, *a, **k)


fits.open = _open
d = _HD[1].data

# ---- the one loader --------------------------------------------------------
L0 = LDR.t3_load('edr3', 'scale:1', d=d)
os.environ['T3_ROT'] = '1'
try:
    L1 = LDR.t3_load('edr3', 'scale:1', d=d)
finally:
    os.environ.pop('T3_ROT', None)
assert L0['rot'] is False and L1['rot'] is True
assert np.array_equal(L0['ok'], L1['ok'])
OK = L0['ok']
S_D = L0['s_d']
SPX, SPY = LDR._triad_turn(d, d)
NS = dict(_SPX=SPX, _SPY=SPY)
LOAD = {'off': L0, 'on': L1}
print(f"catalogue and loader ready ({time.time() - T0:.0f} s); kept pairs "
      f"{int(OK.sum())}", flush=True)


def loadercheck(name, mode, vt, gam=None):
    """a script's pipeline velocity of the kept pairs against the loader"""
    L = LOAD[mode]
    dv = float(np.max(np.abs(np.asarray(vt, float) - L['vt_d'])))
    txt = f"largest |velocity difference| {dv:.1e}"
    good = dv <= 1e-12
    if gam is not None:
        dg = float(np.max(np.abs(np.asarray(gam, float) - L['gam_d'])))
        txt += f", largest |angle difference| {dg:.1e} deg"
        good = good and dg <= 1e-6
    check(f"{name}, switch {mode}: velocities equal the loader's "
          f"(T3_ROT {'unset' if mode == 'off' else '= 1'})", good, txt,
          "marks 1e-12 and 1e-6 deg")


# ===========================================================================
# 0. the use of the loader: the two ratios and the counts of stage 4QB
# ===========================================================================
t4qb = stored_lines('data/stage4qb_rotation.txt')
ref_b, ref_a = grab(r"^  vt\s+([\d.]+ \([\d.]+-[\d.]+\))\s+"
                    r"([\d.]+ \([\d.]+-[\d.]+\))", t4qb, cast=str)
ANCH = (S_D >= 0.2) & (S_D < 2)
WIDE30 = (S_D >= 6) & (S_D < 30)
rng11 = np.random.default_rng(11)     # stage 4Q's seed, stage 4QB's order


def boots_ratio(a, b, n=400):
    ra_ = [np.median(rng11.choice(a, len(a)))/np.median(rng11.choice(b, len(b)))
           for _ in range(n)]
    return np.percentile(ra_, [16, 84])


got = []
for L in (L0, L1):
    v = L['vt_d']
    lo_, hi_ = boots_ratio(v[WIDE30], v[ANCH])
    got.append(f"{np.median(v[WIDE30])/np.median(v[ANCH]):.4f} "
               f"({lo_:.4f}-{hi_:.4f})")
check("stage 4QB ratio 6-30 over 0.2-2 kAU, switch off (seed 11, 400 "
      "resamples, 68%)", got[0] == ref_b, f"stage 4QB {ref_b}",
      f"here {got[0]}")
check("stage 4QB ratio 6-30 over 0.2-2 kAU, switch on", got[1] == ref_a,
      f"stage 4QB {ref_a}", f"here {got[1]}")
RATIO_ON = got[1]
E15 = LDR.VE[15]
for lo, hi in LDR.SBINS:
    m = (S_D >= lo) & (S_D < hi)
    a0, a1 = L0['vt_d'][m] > E15, L1['vt_d'][m] > E15
    mine = (int(a0.sum()), int(a1.sum()), int((a0 & ~a1).sum()),
            int((~a0 & a1).sum()))
    ref = grab(rf"^\s+{lo}-{hi}\s+\d+ \|.*\| (\d+) -> (\d+) \((\d+), (\d+)\)",
               t4qb, cast=int)
    check(f"stage 4QB pairs above {E15:.4f} at {lo}-{hi} kAU (before, after, "
          f"left, entered)", mine == ref, f"stage 4QB {ref}", f"here {mine}")

# ===========================================================================
# 1. stage 7I, the pair list and the counts of the two conventions
# ===========================================================================
src7i = read_src('calcs/stage7i_ablations.py')
head7i = src7i.split('\n# ---------- Part S-pre')[0]
head7i = sub(head7i, "open('data/ceiling_pairs.csv', 'w')",
             "open(_CSVOUT, 'w')")
G7I, ROWS = {}, {}
for mode in ('off', 'on'):
    s = head7i if mode == 'off' else sub(head7i, VEL_B, VEL_B_ON)
    path = os.path.join(TMP, f'ceiling_{mode}.csv')
    g, out = execute(f'stage7i {mode}', s, dict(NS, _CSVOUT=path))
    G7I[mode] = g
    ROWS[mode] = io.open(path, encoding='utf-8').read().splitlines()
    if mode == 'off':
        filecheck("stage7i_ablations.py (census part), switch off: printed "
                  "lines against data/stage7i_precheck.txt lines 1-4",
                  stored_lines('data/stage7i_precheck.txt')[:4], out)
        filecheck("the pair list written with the switch off against "
                  "data/ceiling_pairs.csv", stored_lines(CSV_OLD),
                  ROWS['off'])
    assert np.array_equal(g['ok'], OK)
    loadercheck("stage7i_ablations.py", mode, g['vtc'][OK], g['gamc'][OK])
with io.open(CSV_NEW, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(ROWS['on']) + '\n')
g0, g1 = G7I['off'], G7I['on']
N7I = {m: (G7I[m]['n_nocut'], G7I[m]['n_sn3'], G7I[m]['n_corr'])
       for m in ('off', 'on')}
check("P78 eleven pairs without the radial-velocity term (no cut, S/N > 3) "
      "and nine with it, switch off", N7I['off'] == (11, 11, 9),
      "printed (11, 11, 9)", f"reproduced {N7I['off']}")

# ===========================================================================
# 2. stage 11G, data side: band and overshoot counts per separation bin
# ===========================================================================
src11g = read_src('calcs/stage11g_censusmatched.py')
blk = src11g[src11g.index('# ---- data side (S4)'):
             src11g.index('# ---- the G24-1 identity reference')]
pre = ("import io, csv\nimport numpy as np\n"
       + re.search(r"^def totals\(perbin, bins\):\n    return .*$", src11g,
                   re.M).group(0) + "\n"
       + re.search(r"^MATCHED = \[2, 3\]", src11g, re.M).group(0) + "\n"
       + re.search(r"^SBINS = .*$", read_src('calcs/stage7kb_census.py'),
                   re.M).group(0) + "\n"
       + "def P(s=''):\n    print(s)\n")
G11, t11g = {}, stored_lines('data/stage11g_censusmatched.txt')
for mode in ('off', 'on'):
    s = pre + blk
    if mode == 'on':
        s = sub(sub(s, VEL_A, VEL_A_ON), "'data/ceiling_pairs.csv'", "_CSVIN")
    g, out = execute(f'stage11g data side {mode}', s, dict(NS, _CSVIN=CSV_NEW))
    G11[mode] = g
    if mode == 'off':
        filecheck("stage11g_censusmatched.py (data side), switch off: "
                  "printed lines against data/stage11g_censusmatched.txt "
                  "lines 4-12", t11g[3:12], out)
    else:
        OUT11_ON = out
    loadercheck("stage11g_censusmatched.py", mode, g['vt_d'], g['gam_d'])
DB = {m: G11[m]['data_bins'] for m in ('off', 'on')}
CEN = {m: (G11[m]['nb_m'], G11[m]['nh_m'], G11[m]['nb_all'], G11[m]['nh_all'])
       for m in ('off', 'on')}
check("P73 band and overshoot pairs at s >= 6 kAU, angle >= 75 deg, switch "
      "off", CEN['off'][:2] == (9, 2), "printed (9, 2)",
      f"reproduced {CEN['off'][:2]}")
check("P76 band and overshoot pairs at all separations, switch off",
      CEN['off'][2:] == (39, 23), "printed (39, 23)",
      f"reproduced {CEN['off'][2:]}")
check("P75 band pairs per bin (0.2-2, 2-6, 6-20, 20-50 kAU), switch off",
      [x[0] for x in DB['off']] == [19, 11, 6, 3], "stored [19, 11, 6, 3]",
      f"reproduced {[x[0] for x in DB['off']]}")
for mode in ('off', 'on'):
    # the same four counts from the loader's own arrays, nothing else
    v_, g_ = LOAD[mode]['vt_d'], LOAD[mode]['gam_d']
    t_ = g_ >= 75
    w_ = S_D >= 6
    mine = (int((t_ & w_ & (v_ >= 1.414) & (v_ < 1.67)).sum()),
            int((t_ & w_ & (v_ >= 1.67) & (v_ < 2.2)).sum()),
            int((t_ & (v_ >= 1.414) & (v_ < 1.67)).sum()),
            int((t_ & (v_ >= 1.67) & (v_ < 2.2)).sum()))
    check(f"census counted from the loader's arrays alone, switch {mode} "
          f"(band and overshoot at s >= 6 kAU, then at all separations)",
          mine == CEN[mode], f"loader arrays {mine}",
          f"stage 11G data side {CEN[mode]}")

# ===========================================================================
# 3. the figure script: its loader, anchor ratio and census blocks
# ===========================================================================
srcfig = read_src('calcs/paper1_figures.py')
blkf = srcfig[srcfig.index('# ---------------- catalog loader'):
              srcfig.index('# ---------------- parse committed stage outputs')]
pref = "import io, csv\nimport numpy as np\ndef P(s=''):\n    print(s)\n"
GF = {}
for mode in ('off', 'on'):
    s = pref + blkf
    if mode == 'on':
        s = sub(sub(s, VEL_A, VEL_A_ON), "'data/ceiling_pairs.csv'", "_CSVIN")
    g, out = execute(f'paper1_figures blocks {mode}', s,
                     dict(NS, _CSVIN=CSV_NEW))
    GF[mode] = g
    if mode == 'off':
        filecheck("paper1_figures.py (loader, anchor, census blocks), switch "
                  "off: printed lines against data/paper1_figs.txt lines "
                  "2-13", stored_lines('data/paper1_figs.txt')[1:13], out)
    loadercheck("paper1_figures.py", mode, g['vt_d'], g['gam_d'])
FIG = {m: (f"{GF[m]['B_all']:.4f}", f"[{GF[m]['ci'][0]:.3f}, "
           f"{GF[m]['ci'][1]:.3f}]", GF[m]['n_band'], GF[m]['n_over'],
           int((GF[m]['vtp'] >= 2.2).sum())) for m in ('off', 'on')}
check("P84 figure 6, anchor ratio and its own bootstrap (seed 11, 2000 "
      "resamples), switch off", FIG['off'][:2] == ('1.0784',
                                                   '[1.051, 1.102]'),
      "stored 1.0784 [1.051, 1.102]",
      f"reproduced {FIG['off'][0]} {FIG['off'][1]}")
check("P79 figure 5, observed (band, overshoot), and P73 pairs beyond 2.2, "
      "switch off", FIG['off'][2:] == (9, 2, 0), "printed (9, 2), none beyond",
      f"reproduced {FIG['off'][2:4]}, beyond {FIG['off'][4]}")

# ===========================================================================
# 4. stage 9E: Table 3, model-free column
# ===========================================================================
src9e = sub(read_src('calcs/stage9e_mlquality.py'),
            "'data/stage9e_mlquality.txt'", "_OUT", n=2)
G9E, T9E = {}, {}
for mode in ('off', 'on'):
    s = src9e if mode == 'off' else sub(src9e, VEL_A, VEL_A_ON)
    path = os.path.join(TMP, f'stage9e_{mode}.txt')
    g, out = execute(f'stage9e {mode}', s, dict(NS, _OUT=path))
    G9E[mode] = g
    T9E[mode] = stored_lines(path)
    if mode == 'off':
        filecheck("stage9e_mlquality.py, switch off: output against "
                  "data/stage9e_mlquality.txt (the line of the run time "
                  "left out)", stored_lines('data/stage9e_mlquality.txt'),
                  T9E['off'], skip=r"^done \(")
    loadercheck("stage9e_mlquality.py", mode, g['vt_d'])


def nine_e(mode):
    g = G9E[mode]
    med = [g['B_of'](g['QI'] == q) for q in range(4)]
    return dict(B=[f"{m[0]:.4f}" for m in med],
                fw=f"{med[3][1]/med[0][1]:.3f}", fn=f"{med[3][2]/med[0][2]:.3f}",
                D=f"{g['D0']:+.4f}", p=f"{g['p_le0']:.4f}",
                pct=f"{g['qd'][0]:+.4f}/{g['qd'][1]:+.4f}/{g['qd'][2]:+.4f}",
                ball=f"{g['ball']:.4f}", b123=f"{g['b123']:.4f}",
                verdict=grab(r"VERDICT \(locked grammar\): ([A-Z-]+)",
                             T9E[mode], cast=str))


E9 = {m: nine_e(m) for m in ('off', 'on')}
check("P49 Table 3, column 4 (ratio 6-50 over 0.2-2 kAU per quartile), "
      "switch off", E9['off']['B'] == ['1.1216', '1.0355', '1.0700', '1.1498'],
      "printed 1.1216, 1.0355, 1.0700, 1.1498",
      "reproduced " + ', '.join(E9['off']['B']))
check("P50 the factors 1.155 and 1.126, D and its bootstrap probability "
      "(seed 71, 2000 resamples), switch off",
      (E9['off']['fw'], E9['off']['fn'], E9['off']['D'], E9['off']['p'])
      == ('1.155', '1.126', '+0.0770', '0.1530'),
      "printed 1.155, 1.126, +0.077, 0.15",
      f"reproduced {E9['off']['fw']}, {E9['off']['fn']}, {E9['off']['D']}, "
      f"{E9['off']['p']}")

# ===========================================================================
# 5. stage 4Q: slope, prediction, component ratios; stage 2C: the ratio
#    without the radial-velocity term
# ===========================================================================
src4q = read_src('calcs/stage4q_perspective.py')
src4q_on = sub(sub(src4q, "K*(pmra2[ok]-pmra1[ok])",
                   "K*(pmra2[ok]-pmra1[ok] - _SPX[ok])"),
               "K*(pmde2[ok]-pmde1[ok])", "K*(pmde2[ok]-pmde1[ok] - _SPY[ok])")
G4Q, T4Q = {}, {}
for mode in ('off', 'on'):
    g, out = execute(f'stage4q {mode}', src4q if mode == 'off' else src4q_on,
                     dict(NS))
    G4Q[mode], T4Q[mode] = g, out
    if mode == 'off':
        filecheck("stage4q_perspective.py, switch off: printed lines "
                  "against data/stage4q_perspective.txt lines 1-40",
                  stored_lines('data/stage4q_perspective.txt')[:40], out)
    assert np.array_equal(g['ok'], OK)
    loadercheck("stage4q_perspective.py (its corrected velocity)", mode,
                g['vt_c'])


def four_q(mode):
    t = T4Q[mode]
    o = dict(pred=grab(r"predicted Newton\+perspective boost ratio .*: "
                       r"([\d.]+)", t, cast=str),
             slope=grab(r"slope of observed widening vs -RV\*theta: "
                        r"([\d.]+) \(CI ([\d.]+)-([\d.]+);", t, cast=str),
             raw=grab(r"RV-subsample boost ratio  raw:\s+([\d.]+)", t,
                      cast=str),
             cor=grab(r"RV-subsample boost ratio  corrected:\s+([\d.]+)", t,
                      cast=str),
             corci=grab(r"corrected CI: ([\d.]+)-([\d.]+)", t, cast=str))
    for nm in ('vt', 'vt_perp', 'vt_rad'):
        o[nm] = grab(rf"^\s+{nm}\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+"
                     rf"([\d.]+)-([\d.]+)", t, cast=str)
    return o


Q4 = {m: four_q(m) for m in ('off', 'on')}
check("P81 slope 0.92 and prediction 1.016, switch off",
      (Q4['off']['slope'][0], Q4['off']['pred']) == ('0.923', '1.0162'),
      "stored 0.923, 1.0162", f"reproduced {Q4['off']['slope'][0]}, "
      f"{Q4['off']['pred']}")
check("P68 ratio without the radial-velocity term, switch off",
      (Q4['off']['vt'][2], Q4['off']['raw']) == ('1.086', '1.0863'),
      "printed 1.086 (stored 1.0863)", f"reproduced {Q4['off']['vt'][2]} "
      f"({Q4['off']['raw']})")
check("P69 perpendicular component, ratio and interval of stage 4Q, switch "
      "off", Q4['off']['vt_perp'][2:] == ('1.151', '1.115', '1.197'),
      "printed 1.151 (1.115-1.197)",
      "reproduced {} ({}-{})".format(*Q4['off']['vt_perp'][2:]))
check("stage 4Q ratio with the radial-velocity term and its interval, "
      "switch off (the paper's 1.078, 1.052-1.103)",
      (Q4['off']['cor'],) + Q4['off']['corci'] == ('1.0784', '1.052', '1.103'),
      "stored 1.0784 (1.052-1.103)", "reproduced {} ({}-{})".format(
          Q4['off']['cor'], *Q4['off']['corci']))
check("stage 4Q ratio with the radial-velocity term, switch on, against "
      "stage 4QB", Q4['on']['cor'] == RATIO_ON.split()[0],
      f"stage 4QB {RATIO_ON.split()[0]}", f"here {Q4['on']['cor']}")

src2c = read_src('calcs/stage2c_vtilde_data.py')
src2c_on = sub(src2c, "np.hypot(pmra1[ok]-pmra2[ok], pmde1[ok]-pmde2[ok])",
               "np.hypot(pmra1[ok]-pmra2[ok] + _SPX[ok], "
               "pmde1[ok]-pmde2[ok] + _SPY[ok])")
C2 = {}
for mode in ('off', 'on'):
    g, out = execute(f'stage2c {mode}', src2c if mode == 'off' else src2c_on,
                     dict(NS))
    C2[mode] = grab(r"DATA:\s+([\d.]+)\s+\(68% CI ([\d.]+)-([\d.]+)\)", out,
                    cast=str)
ref2c = grab(r"observed ratio \(stage2c\): ([\d.]+) \(CI ([\d.]+)-([\d.]+)\)",
             T4Q['off'], cast=str)
check("stage2c_vtilde_data.py ratio without the radial-velocity term (seed "
      "3), switch off, against the value stage 4Q quotes", C2['off'] == ref2c,
      "quoted {} ({}-{})".format(*ref2c),
      "reproduced {} ({}-{})".format(*C2['off']))
check("ratio without the radial-velocity term, switch on: stage 2C against "
      "stage 4Q (two scripts, each with its own corrected line)",
      C2['on'][0] == f"{float(Q4['on']['raw']):.3f}",
      f"stage 2C {C2['on'][0]}", f"stage 4Q {Q4['on']['raw']}")

# ===========================================================================
# 6. stage 4J: the formal-noise leakage reference
# ===========================================================================
src4j = sub(read_src('calcs/stage4j_gamma82.py'),
            "open('data/stage4j_gamma82.txt', 'w')", "open(_OUT, 'w')")
G4J, T4J = {}, {}


def four_j(tag, s, extra):
    path = os.path.join(TMP, f'stage4j_{tag}.txt')
    g, out = execute(f'stage4j {tag}', s, dict(NS, _OUT=path, **extra))
    t = stored_lines(path)
    # the two blocks (no cut, S/N > 3) must agree on the edge lines, so that
    # the last block's density and noise are those of the first
    t2 = [x for x in t if x.startswith('  [1.2-1.414)')]
    t2b = [x for x in t if x.startswith('  T2b')]
    low = [x for x in t if 'gamma<30 comparison' in x]
    lpe = [x for x in t if 'same-vt lowg peri' in x]
    assert len(t2) == 2 and len(t2b) == 4 and len(low) == 2
    o = dict(lines=t, same_blocks=(t2[0] == t2[1] and t2b[0] == t2b[2]
                                   and t2b[1] == t2b[3]))
    o['cnt'] = tuple(int(x) for x in re.findall(r"\): (\d+) \(", t2[0]))
    o['p_own'] = re.search(r"\(P\(>=obs\)=([\de.+-]+)\)", t2b[0]).group(1)
    o['low'] = tuple(int(x) for x in re.findall(r"\): (\d+)", low[0]))
    o['lowruwe'] = lpe[0].split()[6] if 'too few' not in lpe[0] else 'n/a'
    o['lown'] = lpe[0].split()[3]
    leak, pois_p = g['leak'], g['pois_p']
    rho, sbar = g['rho'], g['sbar']
    o['sbar'] = sbar
    o['muN'] = leak(1.414, 1.414, 1.67, rho, sbar)
    o['muN2'] = leak(1.414, 1.67, 2.2, rho, sbar)
    o['muB'] = leak(1.65, 1.414, 1.67, rho, sbar)
    o['muB2'] = leak(1.65, 1.67, 2.2, rho, sbar)
    o['p_ge'] = lambda n, mu: 1 - pois_p(n - 1, mu)
    o['p_le'] = pois_p
    return o


J4 = {'off': four_j('off', src4j, {}),
      'on': four_j('on', sub(src4j, VEL_B, VEL_B_ON), {})}
filecheck("stage4j_gamma82.py, switch off: output against "
          "data/stage4j_gamma82.txt", stored_lines('data/stage4j_gamma82.txt'),
          J4['off']['lines'])
for mode in ('off', 'on'):
    check(f"stage 4J, switch {mode}: the edge lines of its two blocks (no "
          f"cut, S/N > 3) agree", J4[mode]['same_blocks'], "block 1",
          "block 2")
    check(f"band pairs without the radial-velocity term, switch {mode}: "
          f"stage 4J against stage 7I", J4[mode]['cnt'][1] == N7I[mode][0],
          f"stage 4J {J4[mode]['cnt'][1]}", f"stage 7I {N7I[mode][0]}")


def formal(mode, nband, nover):
    """the formal-noise reference of Section 8 at the counts given. The
    expectations are stage 4J's (velocities without the radial-velocity
    term). The paper's three probabilities are Poisson tails at those
    expectations ROUNDED to one decimal as stage 4J prints them (0.9, 11.6,
    0.5): that recipe is the main value here, the tails at the unrounded
    expectations are returned beside it ('u')."""
    j = J4[mode]
    r = {k: round(j[k], 1) for k in ('muN', 'muB', 'muB2')}
    return dict(muN=f"{j['muN']:.1f}", muB=f"{j['muB']:.1f}",
                muB2=f"{j['muB2']:.1f}",
                pN=f"{j['p_ge'](nband, r['muN']):.0e}",
                pB=f"{j['p_le'](nband, r['muB']):.2f}",
                pB2=f"{j['p_ge'](nover, r['muB2']):.3f}",
                pNu=f"{j['p_ge'](nband, j['muN']):.1e}",
                pBu=f"{j['p_le'](nband, j['muB']):.3f}",
                pB2u=f"{j['p_ge'](nover, j['muB2']):.3f}",
                pNraw=j['p_own'],
                full=(j['muN'], j['muB'], j['muB2']))


F_OFF = formal('off', CEN['off'][0], CEN['off'][1])
F_ON = formal('on', CEN['on'][0], CEN['on'][1])
check("P74 formal-noise reference, switch off: expectations 0.9, 11.6, 0.5; "
      "eleven pairs at 3.75e-09 (stage 4J's own print; the paper rounds it "
      "to 3.8e-9); at the expectations as printed: nine or more 5e-7, nine "
      "or fewer 0.28, two or more 0.090",
      (F_OFF['muN'], F_OFF['muB'], F_OFF['muB2'], J4['off']['cnt'][1],
       F_OFF['pNraw'], F_OFF['pN'], F_OFF['pB'], F_OFF['pB2'])
      == ('0.9', '11.6', '0.5', 11, '3.75e-09', '5e-07', '0.28', '0.090'),
      "printed 0.9, 11.6, 0.5, 11 pairs, 3.8e-9, 5e-7, 0.28, 0.090",
      f"reproduced {F_OFF['muN']}, {F_OFF['muB']}, {F_OFF['muB2']}, "
      f"{J4['off']['cnt'][1]} pairs, {F_OFF['pNraw']}, {F_OFF['pN']}, "
      f"{F_OFF['pB']}, {F_OFF['pB2']} (at the unrounded expectations: "
      f"{F_OFF['pNu']}, {F_OFF['pBu']}, {F_OFF['pB2u']})")
check("P77 median RUWE of the low-angle continuum at the same velocities "
      "(stage 4J), switch off", J4['off']['lowruwe'] == '1.28',
      "printed 1.28", f"reproduced {J4['off']['lowruwe']}")
# information: stage 4J run on the pipeline velocity itself (radial-velocity
# term in, turn removed), so that density, noise and counts share one
# convention
J4F = four_j('full', sub(src4j, VEL_B, "vx = _VXF; vy = _VYF"),
             dict(_VXF=g1['vxc'], _VYF=g1['vyc']))

# ===========================================================================
# 7. stage 7L: the Cookson proxy selection and the step on it
# ===========================================================================
srcck = sub(read_src('calcs/stage7l_cookmask.py'),
            "np.save('data/stage7l_cookmask.npy', cook)",
            "np.save(_MASKOUT, cook)")
GCK, TCK = {}, {}
for mode in ('off', 'on'):
    path = os.path.join(TMP, f'cookmask_{mode}.npy')
    g, out = execute(f'stage7l_cookmask {mode}',
                     srcck if mode == 'off' else sub(srcck, VEL_C, VEL_C_ON),
                     dict(NS, _MASKOUT=path))
    GCK[mode], TCK[mode] = g, out
    loadercheck("stage7l_cookmask.py", mode, g['vt'][OK])
mask_old = np.load('data/stage7l_cookmask.npy')
check("stage7l_cookmask.py, switch off: the selection against "
      "data/stage7l_cookmask.npy (P82, N = 1194)",
      np.array_equal(GCK['off']['cook'], mask_old)
      and int(mask_old.sum()) == 1194,
      f"stored {int(mask_old.sum())} pairs",
      f"reproduced {int(GCK['off']['cook'].sum())} pairs, same rows "
      f"{bool(np.array_equal(GCK['off']['cook'], mask_old))}")
srcst = read_src('calcs/stage7l_step.py')
blks = srcst[srcst.index('# --- data under the cook mask'):
             srcst.index('# model noise pools')]
pres = ("import numpy as np\nfrom astropy.io import fits\n"
        + re.search(r"^RM_AU = 7030\.0", srcst, re.M).group(0) + "\n"
        + "def P(s=''):\n    print(s)\n")
GST, TST = {}, {}
for mode in ('off', 'on'):
    s = pres + blks
    if mode == 'on':
        s = sub(sub(s, VEL_C, VEL_C_ON),
                "np.load('data/stage7l_cookmask.npy')", "np.load(_MASKIN)")
    g, out = execute(f'stage7l_step data block {mode}', s,
                     dict(NS, _MASKIN=os.path.join(TMP, 'cookmask_on.npy')))
    GST[mode], TST[mode] = g, out
    if mode == 'off':
        filecheck("stage7l_step.py (data block), switch off: printed line "
                  "against data/stage7l_step.txt line 1",
                  stored_lines('data/stage7l_step.txt')[:1], out)
    loadercheck("stage7l_step.py", mode, g['vt_d'][OK])
STEP = {m: (f"{GST[m]['step_d']:.3f}", f"{GST[m]['lo']:.3f}",
            f"{GST[m]['hi']:.3f}", int(GST[m]['mA'].sum()),
            int(GST[m]['mB'].sum()), int(GCK[m]['cook'].sum()))
        for m in ('off', 'on')}
check("P82 step on the Cookson selection (seed 7, 400 resamples), switch "
      "off", STEP['off'] == ('0.985', '0.909', '1.060', 795, 148, 1194),
      "printed 0.985 (0.909-1.060), N 795/148 of 1194",
      "reproduced {} ({}-{}), N {}/{} of {}".format(*STEP['off']))
# information: how many of the selected pairs have no catalogue radial
# velocity for either star (fill value 1e20 in both columns passes the
# selection's two radial-velocity cuts)
_r1 = np.asarray(d['dr2_radial_velocity1'], np.float64)
_r2 = np.asarray(d['dr2_radial_velocity2'], np.float64)
_both = (np.abs(_r1) < 1e19) & (np.abs(_r2) < 1e19)
COOK_NORV = {m: (int((GCK[m]['cook'] & (np.abs(_r1) >= 1e19)
                      & (np.abs(_r2) >= 1e19)).sum()),
                 int((GCK[m]['cook'] & _both).sum()))
             for m in ('off', 'on')}
# the same step on the selected pairs that do have two radial velocities
# (point value only; the script's own masks and velocities)
COOK_BOTH = {}
for m in ('off', 'on'):
    a_, b_ = GST[m]['mA'] & _both, GST[m]['mB'] & _both
    COOK_BOTH[m] = (float(np.median(GST[m]['vt_d'][b_])
                          / np.median(GST[m]['vt_d'][a_])),
                    int(a_.sum()), int(b_.sum()))

# ===========================================================================
# 8. stage 7I-MATERIAL: the ratios under the multiplicity cuts
# ===========================================================================
srcmt = sub(read_src('calcs/stage7i_material.py'),
            "open('data/stage7i_material.txt', 'w')", "open(_OUT, 'w')")
TMT = {}
for mode in ('off', 'on'):
    path = os.path.join(TMP, f'stage7i_material_{mode}.txt')
    g, out = execute(f'stage7i_material {mode}',
                     srcmt if mode == 'off' else sub(srcmt, VEL_B, VEL_B_ON),
                     dict(NS, _OUT=path))
    TMT[mode] = stored_lines(path)
    loadercheck("stage7i_material.py", mode, g['vt_cor'][OK])
filecheck("stage7i_material.py, switch off: output against "
          "data/stage7i_material.txt",
          stored_lines('data/stage7i_material.txt'), TMT['off'])


def material(mode):
    t, o, sec = TMT[mode], {}, None
    for x in t:
        m = re.match(r"^--- (.*): (\d+) pairs ---", x)
        if m:
            sec = m.group(1)
        m = re.match(r"^\s+(raw|corr|perp): .* = ([\d.]+)  boot \[([\d.]+), "
                     r"([\d.]+), ([\d.]+)\]  \(N (\d+)/(\d+)\)", x)
        if m and sec:
            o[(sec, m.group(1))] = m.groups()[1:]
    return o


MT = {m: material(m) for m in ('off', 'on')}
BASE, STRICT = 'baseline (14071)', 'strict (RUWE+overlum)'
check("P69 perpendicular ratio under the strictest multiplicity cut (1.151 "
      "to 1.185; seed 20260725, 1000 resamples), switch off",
      (MT['off'][(BASE, 'perp')][0], MT['off'][(STRICT, 'perp')][0])
      == ('1.1512', '1.1852'), "stored 1.1512 and 1.1852",
      f"reproduced {MT['off'][(BASE, 'perp')][0]} and "
      f"{MT['off'][(STRICT, 'perp')][0]}")

# ===========================================================================
# 9. the band pairs one by one: the cached Gaia DR3 flags (stage 8K-b), the
#    columns of the pair list, the stored archive search (stage 8O)
# ===========================================================================
for p in ('data/stage8kb_src.csv', 'data/stage8kb_orb.csv',
          'data/stage8kb_acc.csv', 'data/stage8kb_trend.csv'):
    assert os.path.exists(p), p          # cached pulls: no archive is asked
src8k = sub(read_src('calcs/stage8kb_nss.py'),
            "TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'",
            "TAP = 'disabled://no-network'")
s_off = sub(src8k, "open('data/stage8kb_nss.txt', 'w')", "open(_OUT, 'w')")
path = os.path.join(TMP, 'stage8kb_off.txt')
G8 = {}
G8['off'], _ = execute('stage8kb off', s_off, dict(_OUT=path))
T8 = {'off': stored_lines(path)}
filecheck("stage8kb_nss.py, switch off (cached pulls): output against "
          "data/stage8kb_nss.txt (the four lines that report the fetch left "
          "out: the stored run fetched, this one reads the cache)",
          stored_lines('data/stage8kb_nss.txt'), T8['off'], skip=r"^\[fetch\]")
NB_ON = CEN['on'][0]
s_on = src8k.split('\n# ---------- verdict per the pre-registered bars')[0]
s_on = sub(s_on, "open('data/ceiling_pairs.csv')", "open(_CSVIN)")
s_on = sub(s_on, "assert len(cidx) == 9", "assert len(cidx) == _NB")
s_on = sub(s_on, "census 9 pairs", "census {len(cidx)} pairs")
s_on = sub(s_on, "THE NINE (per pair;", "THE BAND PAIRS (per pair;")
s_on = sub(s_on, "COVERED {n_cov}/9, ACTIVE {n_act}/9",
           "COVERED {n_cov}/{len(cidx)}, ACTIVE {n_act}/{len(cidx)}")
if NB_ON > 0:
    G8['on'], T8['on'] = execute('stage8kb on', s_on,
                                 dict(_CSVIN=CSV_NEW, _NB=NB_ON))
else:
    G8['on'], T8['on'] = None, []


def eight_k(mode):
    t = T8[mode]
    pl = [x for x in t if x.startswith('  s = ')]
    o = dict(pairs=pl, n=len(pl))
    o['cov'], o['act'] = grab(r"census totals: COVERED (\d+)/\d+, ACTIVE "
                              r"(\d+)/\d+", t, cast=int)
    o['flag_s'] = [x.split()[2] for x in pl if 'ACTIVE' in x]
    o['clean'] = all('nss = (0, 0), orb/acc/trend = (0,0,0)' in x for x in pl)
    nv, nw = grab(r"\[WIDE\] pair rates:.*RV-variable (\d+)/(\d+)", t,
                  cast=int)
    o['rate'] = nv/nw
    o['rate_txt'] = f"{nv}/{nw}"
    # probability of at least that many flagged pairs among the covered ones
    # at the rate of the wide pairs (the paper's 0.09; no script printed it:
    # the lab notebook gives it by hand)
    o['p_binom'] = float(binom.sf(o['act'] - 1, o['cov'], o['rate'])) \
        if o['act'] > 0 else 1.0
    o['p_pois'] = float(poisson.sf(o['act'] - 1, o['cov']*o['rate'])) \
        if o['act'] > 0 else 1.0
    return o


K8 = {'off': eight_k('off')}
K8['on'] = eight_k('on') if NB_ON > 0 else None
check("P77 the nine in the Gaia DR3 tables, switch off: no non-single-star "
      "solution, covered 7 of 9, flagged 2 at 34.22 and 44.40 kAU, "
      "probability 0.09",
      (K8['off']['clean'], K8['off']['cov'], K8['off']['act'],
       K8['off']['flag_s'], f"{K8['off']['p_binom']:.2f}")
      == (True, 7, 2, ['34.22', '44.40'], '0.09'),
      "printed clean, 7 of 9, 2 at 34.2 and 44.4 kAU, 0.09",
      f"reproduced clean {K8['off']['clean']}, {K8['off']['cov']} of "
      f"{K8['off']['n']}, {K8['off']['act']} at "
      f"{' and '.join(K8['off']['flag_s'])} kAU, binomial "
      f"{K8['off']['p_binom']:.3f} (Poisson {K8['off']['p_pois']:.3f})")


def list_stats(lines):
    """statements read from the columns of a pair list"""
    rows = list(csv.DictReader(lines))
    f = lambda r, k: float(r[k])  # noqa: E731
    cor = [r for r in rows if r['census_corr'] == 'True']
    raw = [r for r in rows if r['census_raw_sn3'] == 'True']
    o = dict(rows=rows, n=len(rows), ncor=len(cor), nraw=len(raw))
    o['nband'] = sum(1 for r in rows if r['band_corr'] == 'band')
    o['nabove'] = sum(1 for r in rows if r['band_corr'] == 'above')
    for tag, sel in (('cor', cor), ('raw', raw)):
        rm = [max(f(r, 'ruwe1'), f(r, 'ruwe2')) for r in sel]
        o['ruwe_' + tag] = f"{np.median(rm):.2f}" if rm else 'n/a'
    rc = [f(r, 'Rchance_x1e3')*1e-3 for r in cor]
    if rc:
        o['rch'] = (f"{np.median(rc):.0e}", f"{min(rc):.0e}",
                    f"{max(rc):.0e}", f"{sum(rc):.3f}")
    else:
        o['rch'] = ('n/a', 'n/a', 'n/a', '0.000')
    o['norv'] = sum(1 for r in cor if abs(f(r, 'rv_sys_kms')) < 5e-3)
    o['ids'] = {(r['source_id1'], r['source_id2']): r for r in rows}
    # the overshoot pairs of the census, and the pairs the older scripts
    # take as band / overshoot from the label column alone (no angle cut)
    o['over'] = [r for r in rows if f(r, 'gamma_corr_deg') >= 75
                 and 1.67 <= f(r, 'vt_corr') < 2.2]
    o['prim'] = cor + o['over']
    o['lab_lowangle'] = [r for r in rows if r['band_corr'] in ('band', 'above')
                         and f(r, 'gamma_corr_deg') < 75]
    return o


LS = {m: list_stats(ROWS[m]) for m in ('off', 'on')}
for mode in ('off', 'on'):
    check(f"the pair list against the direct count, switch {mode} (band = "
          f"rows with census_corr True; overshoot = rows with angle >= 75 "
          f"and v in [1.67, 2.2))",
          (LS[mode]['ncor'], len(LS[mode]['over'])) == CEN[mode][:2],
          f"list ({LS[mode]['ncor']}, {len(LS[mode]['over'])})",
          f"direct count {CEN[mode][:2]}")
check("P77 columns of the pair list, switch off: median of the larger RUWE "
      "1.12 (nine) and 1.06 (eleven); chance alignment median 7e-4, span "
      "7e-6 to 6e-3, sum 0.018",
      (LS['off']['ruwe_cor'], LS['off']['ruwe_raw']) + LS['off']['rch']
      == ('1.12', '1.06', '7e-04', '7e-06', '6e-03', '0.018'),
      "printed 1.12, 1.06, 7e-4, 7e-6, 6e-3, 0.018",
      "reproduced {}, {}, {}, {}, {}, {}".format(
          LS['off']['ruwe_cor'], LS['off']['ruwe_raw'], *LS['off']['rch']))

# stage 8O (archive search, a network stage): read from its stored output
t8o = stored_lines('data/stage8o_extrv.txt')
EXT = {}
for x in t8o:
    m = re.match(r"^\s+pair\d+\[\s*\w+\] comp\d sid=(\d+) s=[\d.]+kAU: "
                 r"(\S+)", x)
    if m:
        EXT[m.group(1)] = m.group(2)
SEARCHED = set()
for r in LS['off']['rows']:
    SEARCHED.update((r['source_id1'], r['source_id2']))


def ext_cov(mode):
    """of the stars of the band and overshoot pairs: how many were among
    the 46 searched in 2026, how many of those had an archive row"""
    prim = LS[mode]['prim']
    stars =[r[k] for r in prim for k in ('source_id1', 'source_id2')]
    srch = [s for s in stars if s in SEARCHED]
    cov = [s for s in srch if EXT.get(s, 'UNCOVERED') != 'UNCOVERED']
    quiet = [s for s in srch if EXT.get(s) == 'QUIET']
    return len(stars), len(srch), len(cov), len(quiet)


X8 = {m: ext_cov(m) for m in ('off', 'on')}
check("P77 archive search (stage 8O, stored output), switch off: stars of "
      "the band and overshoot pairs with an archive row",
      X8['off'][:3] == (22, 22, 3), "printed 3 of 22",
      f"reproduced {X8['off'][2]} of {X8['off'][0]} "
      f"({X8['off'][1]} searched)")

# ===========================================================================
# 10. probabilities at the stored model expectations (two decimals)
# ===========================================================================
EXP = []
for m in re.finditer(r"MATCHED s>=6 \(PRIMARY\) landed\s+mu_band\s+([\d.]+) "
                     r"mu_hi\s+([\d.]+) \| P_excess=P\(>=9\) ([\dEe.+-]+) "
                     r"P_deficit=P\(<=9\) [\dEe.+-]+ P_cliff=P\(<=2\) "
                     r"([\dEe.+-]+)", '\n'.join(t11g)):
    EXP.append(dict(mb=float(m.group(1)), mh=float(m.group(2)),
                    pe=float(m.group(3)), pc=float(m.group(4))))
assert len(EXP) == 2
for e, m in zip(EXP, re.finditer(
        r"S1 landed cell, per bin.*\[6-20: ([\d.]+), [\d.]+\]\s+"
        r"\[20-50: ([\d.]+), ([\d.]+)\]", '\n'.join(t11g))):
    e['mb3'], e['mb4'] = float(m.group(1)), float(m.group(2))
for e, m in zip(EXP, re.finditer(
        r"all-bin \(legacy convention\) landed\s+mu_band\s+([\d.]+) mu_hi\s+"
        r"([\d.]+) .*\[data at all s: 39, 23; P\(>= 39\) ([\dEe.+-]+), "
        r"P\(>= 23\) ([\dEe.+-]+)\]", '\n'.join(t11g))):
    e['ab'], e['ah'] = float(m.group(1)), float(m.group(2))
    e['pab'], e['pah'] = float(m.group(3)), float(m.group(4))
LAD = {}
for fv, a, pe in re.findall(
        r"fcomp (0\.\d\d) landed fpm[\d.]+ sq[\d.]+ kw[\d.]+\s*\*\s+mu_band\s+"
        r"([\d.]+) mu_hi\s+[\d.]+ \| P_excess=P\(>=9\) ([\dEe.+-]+)",
        '\n'.join(t11g)):
    LAD.setdefault(fv, []).append((float(a), float(pe)))
assert all(k in e for e in EXP for k in ('mb4', 'ab')) and len(LAD['0.10']) == 2


def p_ge(n, mu):
    return float(poisson.sf(n - 1, mu))


def p_le(n, mu):
    return float(poisson.cdf(n, mu))


def bracket(fn, n, mu):
    """value at the stored expectation and the range that its rounding to
    two decimals allows"""
    a, b = fn(n, mu - 0.005), fn(n, mu + 0.005)
    return fn(n, mu), min(a, b), max(a, b)


def inside(stored, br):
    return br[1]*(1 - 1e-3) <= stored <= br[2]*(1 + 1e-3)


for i, e in enumerate(EXP):
    sd = (31, 101)[i]
    for nm, fn, n, mu, st in (
            ('nine or more', p_ge, 9, e['mb'], e['pe']),
            ('two or fewer', p_le, 2, e['mh'], e['pc']),
            ('39 or more, all separations', p_ge, 39, e['ab'], e['pab']),
            ('23 or more, all separations', p_ge, 23, e['ah'], e['pah']),
            ('nine or more, companion fraction 0.10', p_ge, 9,
             LAD['0.10'][i][0], LAD['0.10'][i][1]),
            ('nine or more, companion fraction 0.35', p_ge, 9,
             LAD['0.35'][i][0], LAD['0.35'][i][1])):
        br = bracket(fn, n, mu)
        check(f"probability of {nm} at the stored expectation {mu:.2f} "
              f"(realization {sd}), switch off: the stored value lies in the "
              f"range allowed by the two decimals", inside(st, br),
              f"stored {st:.3e}", f"range {br[1]:.3e} to {br[2]:.3e} "
              f"(at {mu:.2f}: {br[0]:.3e})")


def prange(fn, n, key=None, mus=None):
    """the probability in the two realizations, low-high, with the outer
    range that the rounding of the expectations allows"""
    mus = mus if mus is not None else [e[key] for e in EXP]
    br = [bracket(fn, n, mu) for mu in mus]
    v = sorted(b[0] for b in br)
    return (f"{v[0]:.2g} to {v[1]:.2g}",
            f"{min(b[1] for b in br):.2g} to {max(b[2] for b in br):.2g}")


# ===========================================================================
# membership of the census, pair by pair
# ===========================================================================
sid1 = np.asarray(d['source_id1']).astype(np.int64)
sid2 = np.asarray(d['source_id2']).astype(np.int64)
PLX = np.asarray(g0['plx'], float)
KAP = 4.74047/PLX*np.hypot(SPX, SPY)/g0['vc']     # the turn over the scale
W6 = g0['WIDE']


def klass(v, g):
    if g < 75:
        return 'angle<75'
    return ('below' if v < 1.414 else 'band' if v < 1.67
            else 'overshoot' if v < 2.2 else 'beyond')


def sets(g, vkey, gkey):
    v, gm = g[vkey], g[gkey]
    top = W6 & (gm >= 75)
    return (top & (v >= 1.414) & (v < 1.67), top & (v >= 1.67) & (v < 2.2),
            top & (v >= 2.2))


B0, O0, Y0 = sets(g0, 'vtc', 'gamc')
B1, O1, Y1 = sets(g1, 'vtc', 'gamc')
R0, RO0, _ = sets(g0, 'vt', 'gam')
R1, RO1, _ = sets(g1, 'vt', 'gam')
assert (int(B0.sum()), int(O0.sum())) == CEN['off'][:2]
assert (int(B1.sum()), int(O1.sum())) == CEN['on'][:2]


def pairline(i, vk='vtc', gk='gamc'):
    c0 = klass(g0[vk][i], g0[gk][i]); c1 = klass(g1[vk][i], g1[gk][i])
    return (f"  {sid1[i]} {sid2[i]}  s {g0['s_kau'][i]:6.2f} kAU  "
            f"v {g0[vk][i]:.4f} -> {g1[vk][i]:.4f}  angle "
            f"{g0[gk][i]:5.2f} -> {g1[gk][i]:5.2f} deg  {c0} -> {c1}  "
            f"turn/scale {KAP[i]:.3f}")


def listing(title, m, vk='vtc', gk='gamc'):
    idx = np.where(m)[0]
    idx = idx[np.argsort(-g0[vk][idx])]
    MEM.append(f"{title}: {len(idx)}")
    for i in idx:
        MEM.append(pairline(i, vk, gk))


MEM.append("Velocity v = normalized relative velocity, angle = between "
           "velocity and separation; before -> after the turn is removed. "
           "Classes at s >= 6 kAU: angle<75; below [.., 1.414); band "
           "[1.414, 1.67); overshoot [1.67, 2.2); beyond. turn/scale = size "
           "of the removed term over the pair's velocity scale.")
MEM.append("")
MEM.append("A. Convention of the paper (radial-velocity term removed), "
           "s >= 6 kAU, angle >= 75 deg")
MEM.append(f"   band {int(B0.sum())} -> {int(B1.sum())}; overshoot "
           f"{int(O0.sum())} -> {int(O1.sum())}; beyond 2.2: "
           f"{int(Y0.sum())} -> {int(Y1.sum())}")
listing("   stay in the band", B0 & B1)
listing("   leave the band", B0 & ~B1)
listing("   enter the band", ~B0 & B1)
listing("   stay in the overshoot region", O0 & O1)
listing("   leave the overshoot region", O0 & ~O1)
listing("   enter the overshoot region", ~O0 & O1)
MEM.append("")
MEM.append("B. Convention without the radial-velocity term, s >= 6 kAU, "
           "angle >= 75 deg (the paper's eleven)")
MEM.append(f"   band {int(R0.sum())} -> {int(R1.sum())}; overshoot "
           f"{int(RO0.sum())} -> {int(RO1.sum())}")
listing("   leave the band", R0 & ~R1, 'vt', 'gam')
listing("   enter the band", ~R0 & R1, 'vt', 'gam')
MEM.append("")
MEM.append("C. Per separation bin, convention of the paper, angle >= 75 deg "
           "(band, overshoot) before -> after, with pairs leaving and "
           "entering either region")
okv = np.zeros(len(OK), bool); okv[OK] = True
for (lo, hi), a, b in zip(LDR.SBINS, DB['off'], DB['on']):
    mb = okv & (g0['s_kau'] >= lo) & (g0['s_kau'] < hi)
    in0 = mb & (g0['gamc'] >= 75) & (g0['vtc'] >= 1.414) & (g0['vtc'] < 2.2)
    in1 = mb & (g1['gamc'] >= 75) & (g1['vtc'] >= 1.414) & (g1['vtc'] < 2.2)
    MEM.append(f"   {lo:>4}-{hi:<3} kAU: {a} -> {b}; left "
               f"{int((in0 & ~in1).sum())}, entered {int((~in0 & in1).sum())}")
MEM.append("")
ids0, ids1 = LS['off']['ids'], LS['on']['ids']
MEM.append(f"D. The released list (rule of stage 7I: s >= 6 kAU and either "
           f"angle >= 75 with v in [1.20, 2.6) without the radial-velocity "
           f"term, or angle >= 75 with v in [1.414, 2.6) with it): "
           f"{len(ids0)} rows in {CSV_OLD} -> {len(ids1)} rows in {CSV_NEW}")
row_of = {(int(a), int(b)): i for i, (a, b) in
          enumerate(zip(sid1[W6], sid2[W6]))}
w6idx = np.where(W6)[0]
for title, keys in (("   rows that leave the list",
                     [k for k in ids0 if k not in ids1]),
                    ("   rows that enter the list",
                     [k for k in ids1 if k not in ids0])):
    MEM.append(f"{title}: {len(keys)}")
    for k in keys:
        i = w6idx[row_of[(int(k[0]), int(k[1]))]]
        MEM.append(pairline(i) + f"  | without the radial-velocity term: v "
                   f"{g0['vt'][i]:.4f} -> {g1['vt'][i]:.4f}, angle "
                   f"{g0['gam'][i]:.2f} -> {g1['gam'][i]:.2f}")
chg = [k for k in ids0 if k in ids1 and
       (ids0[k]['band_corr'], ids0[k]['census_corr'], ids0[k]['band_raw'],
        ids0[k]['census_raw_sn3'])
       != (ids1[k]['band_corr'], ids1[k]['census_corr'], ids1[k]['band_raw'],
           ids1[k]['census_raw_sn3'])]
MEM.append(f"   rows that stay with a changed label (band_raw, band_corr, "
           f"census_raw_sn3, census_corr): {len(chg)}")
for k in chg:
    a, b = ids0[k], ids1[k]
    MEM.append(f"  {k[0]} {k[1]}  s {a['s_kAU']} kAU  "
               f"({a['band_raw']}, {a['band_corr']}, {a['census_raw_sn3']}, "
               f"{a['census_corr']}) -> ({b['band_raw']}, {b['band_corr']}, "
               f"{b['census_raw_sn3']}, {b['census_corr']})")
if K8['on'] is not None:
    MEM.append("")
    MEM.append("E. The band pairs after the correction in the cached Gaia "
               "DR3 pulls of stage 8K-b (per pair)")
    MEM.extend(K8['on']['pairs'])

# ===========================================================================
# the table
# ===========================================================================
nb0, nh0, na0, nha0 = CEN['off']
nb1, nh1, na1, nha1 = CEN['on']
PE = {n: prange(p_ge, n, 'mb') for n in {nb0, nb1}}
PC = {n: prange(p_le, n, 'mh') for n in {nh0, nh1}}
P4 = {n: prange(p_ge, n, 'mb4') for n in {DB['off'][3][0], DB['on'][3][0]}}
P3 = {n: prange(p_ge, n, 'mb3') for n in {DB['off'][2][0], DB['on'][2][0]}}
P4L = {n: prange(p_le, n, 'mb4') for n in {DB['off'][3][0], DB['on'][3][0]}}
PL10 = {n: prange(p_ge, n, mus=[x[0] for x in LAD['0.10']])
        for n in {nb0, nb1}}
PL35 = {n: prange(p_ge, n, mus=[x[0] for x in LAD['0.35']])
        for n in {nb0, nb1}}
PA = {n: prange(p_ge, n, 'ab') for n in {na0, na1}}
PAH = {n: prange(p_ge, n, 'ah') for n in {nha0, nha1}}
NOTE_MU = "expectation as stored (model side, not recomputed here)"

row('P08', 11, "band pairs, s >= 6 kAU, angle >= 75 deg", 9, nb0, nb1)
row('P08', 11, "probability of that many or more at 4.2-4.3 expected",
    "about 0.03", PE[nb0][0], PE[nb1][0],
    f"rounding of the expectation allows {PE[nb1][1]}; {NOTE_MU}")
for q in range(4):
    row('P49', 153 + q, f"Table 3 column 4, quartile {q + 1} (ratio of "
        f"medians 6-50 over 0.2-2 kAU)",
        ('1.1216', '1.0355', '1.0700', '1.1498')[q], E9['off']['B'][q],
        E9['on']['B'][q])
row('P50', 158, "worst over cleanest quartile, wide medians", '1.155',
    E9['off']['fw'], E9['on']['fw'])
row('P50', 158, "worst over cleanest quartile, narrow medians", '1.126',
    E9['off']['fn'], E9['on']['fn'])
row('P50', 158, "B(Q1)", '1.122', E9['off']['B'][0], E9['on']['B'][0])
row('P50', 158, "D = B(Q4) - B(Q1 to Q3)", '+0.077', E9['off']['D'],
    E9['on']['D'], f"bootstrap 5/50/95%: {E9['off']['pct']} -> "
    f"{E9['on']['pct']}")
row('P50', 158, "bootstrap probability of D <= 0 (seed 71, 2000)", '0.15',
    E9['off']['p'], E9['on']['p'],
    f"stage 9E class: {E9['off']['verdict']} -> {E9['on']['verdict']}")
row('P50', 158, "ratio 6-50 over 0.2-2 kAU, all quartiles (stage 9E)",
    '(1.0779, not in the paper)', E9['off']['ball'], E9['on']['ball'])
row('P68', 192, "ratio 6-30 over 0.2-2 kAU without the radial-velocity "
    "term (stage 4Q)", '1.086', Q4['off']['raw'], Q4['on']['raw'],
    "interval of stage 4Q's draw: {}-{} -> {}-{}".format(
        *Q4['off']['vt'][3:], *Q4['on']['vt'][3:]))
row('P68', 192, "the same, stage 2C (seed 3)", '1.086', C2['off'][0],
    C2['on'][0], "{}-{} -> {}-{}".format(*C2['off'][1:], *C2['on'][1:]))
row('P69', 192, "perpendicular component, ratio 6-30 over 0.2-2 kAU "
    "(stage 4Q)", '1.151', Q4['off']['vt_perp'][2], Q4['on']['vt_perp'][2],
    "{}-{} -> {}-{} (stage 4Q's draw; stage 4QB printed 1.0836-1.1808 with "
    "its own)".format(*Q4['off']['vt_perp'][3:], *Q4['on']['vt_perp'][3:]))
row('P69', 192, "perpendicular ratio, strictest multiplicity cut (stage "
    "7I-MATERIAL)", '1.185', MT['off'][(STRICT, 'perp')][0],
    MT['on'][(STRICT, 'perp')][0], "16/50/84%: {}, {}, {} -> {}, {}, {}; "
    "all pairs in the same script {} -> {}".format(
        *MT['off'][(STRICT, 'perp')][1:4], *MT['on'][(STRICT, 'perp')][1:4],
        MT['off'][(BASE, 'perp')][0], MT['on'][(BASE, 'perp')][0]))
row('P69', 192, "ratio with the radial-velocity term, strictest cut "
    "(same script)", '(1.0992, not in the paper)',
    MT['off'][(STRICT, 'corr')][0], MT['on'][(STRICT, 'corr')][0],
    "16/50/84%: {}, {}, {} -> {}, {}, {}".format(
        *MT['off'][(STRICT, 'corr')][1:4], *MT['on'][(STRICT, 'corr')][1:4]))
row('P73', 214, "band pairs [1.414, 1.67)", 'nine', nb0, nb1)
row('P73', 214, "overshoot pairs [1.67, 2.2)", 'two', nh0, nh1)
row('P73', 214, "pairs beyond 2.2", 'none', FIG['off'][4], FIG['on'][4])
row('P74', 216, "formal noise, Newtonian edge: pairs leaked into the band",
    'about 0.9', F_OFF['muN'], F_ON['muN'],
    f"unrounded {F_OFF['full'][0]:.3f} -> {F_ON['full'][0]:.3f}; median "
    f"noise {J4['off']['sbar']:.4f} -> {J4['on']['sbar']:.4f}")
row('P74', 216, "probability of the band count or more at that expectation "
    "(as printed, one decimal)", '5e-7 (nine)', f"{F_OFF['pN']} ({nb0})",
    f"{F_ON['pN']} ({nb1})", f"at the unrounded expectation: "
    f"{F_OFF['pNu']} -> {F_ON['pNu']}")
row('P74', 216, "band pairs without the radial-velocity term (stage 4J)",
    'eleven', J4['off']['cnt'][1], J4['on']['cnt'][1],
    f"counts in [1.2,1.414) [1.414,1.67) [1.67,2.2) [2.2,3) [3,6): "
    f"{J4['off']['cnt']} -> {J4['on']['cnt']}")
row('P74', 216, "probability of that count or more (stage 4J's own print, "
    "unrounded expectation)", '3.8e-9', F_OFF['pNraw'], F_ON['pNraw'],
    "the paper's 3.8e-9 is 3.75e-09 rounded once more")
row('P74', 216, "formal noise, boosted edge 1.65: expected in the band",
    '11.6', F_OFF['muB'], F_ON['muB'],
    f"unrounded {F_OFF['full'][1]:.3f} -> {F_ON['full'][1]:.3f}")
row('P74', 216, "the same, expected beyond the band", '0.5', F_OFF['muB2'],
    F_ON['muB2'], f"unrounded {F_OFF['full'][2]:.3f} -> "
    f"{F_ON['full'][2]:.3f}")
row('P74', 216, "probability of the band count or fewer at the boosted "
    "expectation (as printed, one decimal)", '0.28 (nine)',
    f"{F_OFF['pB']} ({nb0})", f"{F_ON['pB']} ({nb1})",
    f"at the unrounded expectation: {F_OFF['pBu']} -> {F_ON['pBu']}")
row('P74', 216, "probability of the overshoot count or more at the boosted "
    "expectation (as printed, one decimal)", '0.090 (two)',
    f"{F_OFF['pB2']} ({nh0})", f"{F_ON['pB2']} ({nh1})",
    f"at the unrounded expectation: {F_OFF['pB2u']} -> {F_ON['pB2u']}")
row('P75', 218, "band pairs against 4.2-4.3 expected", 'nine', nb0, nb1)
row('P75', 218, "probability of that many or more", '0.027-0.033',
    PE[nb0][0], PE[nb1][0], f"rounding allows {PE[nb1][1]}; {NOTE_MU}")
row('P75', 218, "overshoot pairs against 3.4-3.5 expected", 'two', nh0, nh1)
row('P75', 218, "probability of that many or fewer", '0.320-0.350',
    PC[nh0][0], PC[nh1][0], f"rounding allows {PC[nh1][1]}; {NOTE_MU}")
row('P75', 218, "band pairs at 20-50 kAU against about 0.7 expected",
    'three', DB['off'][3][0], DB['on'][3][0],
    f"per bin (band, overshoot): {DB['off']} -> {DB['on']}")
row('P75', 218, "probability of that many or more at 20-50 kAU",
    '(not printed)', P4[DB['off'][3][0]][0], P4[DB['on'][3][0]][0],
    f"rounding allows {P4[DB['on'][3][0]][1]}; {NOTE_MU}")
row('P75', 218, "probability of that many or fewer at 20-50 kAU",
    '(not printed)', P4L[DB['off'][3][0]][0], P4L[DB['on'][3][0]][0],
    f"rounding allows {P4L[DB['on'][3][0]][1]}; {NOTE_MU}")
row('P75', 218, "band pairs at 6-20 kAU against 3.5-3.6 expected (stored)",
    '(six, not printed)', DB['off'][2][0], DB['on'][2][0])
row('P75', 218, "probability of that many or more at 6-20 kAU",
    '(not printed)', P3[DB['off'][2][0]][0], P3[DB['on'][2][0]][0],
    f"rounding allows {P3[DB['on'][2][0]][1]}; {NOTE_MU}")
row('P75', 218, "probability of the band count or more, companion "
    "fraction 0.10 (2.7-3.0 expected)", '2e-3 to 4e-3', PL10[nb0][0],
    PL10[nb1][0], f"rounding allows {PL10[nb1][1]}; {NOTE_MU}")
row('P75', 218, "the same, companion fraction 0.35 (6.6-6.7 expected)",
    '0.220-0.227', PL35[nb0][0], PL35[nb1][0],
    f"rounding allows {PL35[nb1][1]}; {NOTE_MU}")
row('P76', 220, "band pairs at all separations", 39, na0, na1)
row('P76', 220, "overshoot pairs at all separations", 23, nha0, nha1)
row('P76', 220, "probability of the band count or more at 29.3-30.6 "
    "expected", '(0.050-0.081, stored)', PA[na0][0], PA[na1][0],
    f"rounding allows {PA[na1][1]}; {NOTE_MU}")
row('P76', 220, "probability of the overshoot count or more at 19.3-20.1 "
    "expected", '(0.23-0.29, stored)', PAH[nha0][0], PAH[nha1][0],
    f"rounding allows {PAH[nha1][1]}; {NOTE_MU}")
k0, k1 = K8['off'], K8['on']
row('P77', 222, "band pairs with no orbital, acceleration or trend "
    "solution in Gaia DR3", 'all nine', f"{k0['n']} of {k0['n']}"
    if k0['clean'] else 'not all',
    (f"{k1['n']} of {k1['n']}" if k1['clean'] else 'not all')
    if k1 else 'n/a')
row('P77', 222, "band pairs with radial-velocity or astrometric coverage",
    'seven of nine', f"{k0['cov']} of {k0['n']}",
    f"{k1['cov']} of {k1['n']}" if k1 else 'n/a')
row('P77', 222, "covered pairs with a radial-velocity variability flag "
    "(separations, kAU)", 'two (34.2, 44.4)',
    f"{k0['act']} ({', '.join(k0['flag_s'])})",
    f"{k1['act']} ({', '.join(k1['flag_s'])})" if k1 else 'n/a')
row('P77', 222, "probability of that many flagged among the covered at "
    f"the wide-pair rate {k0['rate_txt']}", 'about 0.09',
    f"{k0['p_binom']:.3f}",
    (f"{k1['p_binom']:.3f}" if k1['act'] > 0 else 'no pair flagged')
    if k1 else 'n/a', f"binomial tail; as a Poisson tail {k0['p_pois']:.3f} "
    f"with the switch off; no script printed the paper's value")
row('P77', 222, "stars of the band and overshoot pairs with an archive "
    "row (stage 8O)", 'three of twenty-two',
    f"{X8['off'][2]} of {X8['off'][0]}",
    f"{X8['on'][2]} of {X8['on'][1]} searched; {X8['on'][0]} stars in all",
    f"stars never searched: {X8['on'][0] - X8['on'][1]}; band pairs with "
    f"the quiet decade-baseline read: {X8['off'][3]} -> {X8['on'][3]} "
    f"star(s)")
row('P77', 222, "median of the larger RUWE, band pairs", '1.12',
    LS['off']['ruwe_cor'], LS['on']['ruwe_cor'])
row('P77', 222, "the same, band pairs without the radial-velocity term",
    '1.06', LS['off']['ruwe_raw'], LS['on']['ruwe_raw'],
    f"pairs: {LS['off']['nraw']} -> {LS['on']['nraw']}")
row('P77', 222, "the same, low-angle pairs at v 1.35-2.05 (stage 4J)",
    '1.28', J4['off']['lowruwe'], J4['on']['lowruwe'],
    f"pairs: {J4['off']['lown']} -> {J4['on']['lown']}")
row('P77', 222, "chance alignment of the band pairs: median", '7e-4',
    LS['off']['rch'][0], LS['on']['rch'][0])
row('P77', 222, "chance alignment: smallest to largest", '7e-6 to 6e-3',
    f"{LS['off']['rch'][1]} to {LS['off']['rch'][2]}",
    f"{LS['on']['rch'][1]} to {LS['on']['rch'][2]}")
row('P77', 222, "chance alignment: sum over the band pairs", '0.018',
    LS['off']['rch'][3], LS['on']['rch'][3])
row('P77', 222, "low-angle pairs (angle < 30 deg) in [1.2,1.414) "
    "[1.414,1.67) [1.67,2.2) [2.2,3) [3,6)", 'runs past 3',
    J4['off']['low'], J4['on']['low'])
row('P78', 224, "rows of the released list", '(23)', LS['off']['n'],
    LS['on']['n'], f"{CSV_OLD} -> {CSV_NEW}")
row('P78', 224, "band pairs without the radial-velocity term (no cut, "
    "S/N > 3)", 'eleven', f"{N7I['off'][0]}, {N7I['off'][1]}",
    f"{N7I['on'][0]}, {N7I['on'][1]}")
row('P78', 224, "band pairs with it (stage 7I)", 'nine', N7I['off'][2],
    N7I['on'][2])
row('P78', 224, "formal-noise leakage probability across the conventions",
    '3.8e-9 (eleven) to 5e-7 (nine)',
    f"{F_OFF['pNraw']} ({J4['off']['cnt'][1]}) to {F_OFF['pN']} ({nb0})",
    f"{F_ON['pNraw']} ({J4['on']['cnt'][1]}) to {F_ON['pN']} ({nb1})",
    "first value: stage 4J's own print (unrounded expectation); second: at "
    "the expectation as printed, one decimal")
row('P79', '226-230', "Figure 5, observed (band, overshoot) of the figure "
    "script", '(9, 2)', FIG['off'][2:4], FIG['on'][2:4],
    "its gate G-F2 asks for 9 and 2 and fails after the correction by "
    "construction")
row('P81', 240, "slope of the widening rate on the predicted "
    "radial-velocity term, s > 6 kAU", '0.92', Q4['off']['slope'][0],
    Q4['on']['slope'][0], "{}-{} -> {}-{}".format(
        *Q4['off']['slope'][1:], *Q4['on']['slope'][1:]))
row('P81', 240, "Newton plus perspective, predicted ratio", '1.016',
    Q4['off']['pred'], Q4['on']['pred'])
row('P81', 240, "observed ratio without the radial-velocity term", '1.086',
    Q4['off']['raw'], Q4['on']['raw'])
row('P81', 240, "ratio with the radial-velocity term (on record, stage "
    "4QB)", '1.078', Q4['off']['cor'], Q4['on']['cor'],
    "stage 4Q's draw: {}-{} -> {}-{}; stage 4QB's draw: {}".format(
        *Q4['off']['corci'], *Q4['on']['corci'], RATIO_ON))
row('P82', 244, "pairs of the Cookson proxy selection", '1194',
    STEP['off'][5], STEP['on'][5])
row('P82', 244, "step of the median velocity on that selection", '0.985',
    STEP['off'][0], STEP['on'][0], "{}-{} -> {}-{}".format(
        *STEP['off'][1:3], *STEP['on'][1:3]))
row('P82', 244, "pairs in the two ranges of the step (inner/outer)",
    '(795/148)', f"{STEP['off'][3]}/{STEP['off'][4]}",
    f"{STEP['on'][3]}/{STEP['on'][4]}")
row('P84', '254-258', "Figure 6, anchor ratio of the figure script",
    '1.078', FIG['off'][0], FIG['on'][0],
    f"its own draw (seed 11, 2000): {FIG['off'][1]} -> {FIG['on'][1]}; its "
    f"gate G-F1 (within 0.002 of 1.0779) fails after the correction by "
    f"construction")
row('P84', '254-258', "Figure 6, the Cookson step it draws", '0.985',
    STEP['off'][0], STEP['on'][0], "{}-{} -> {}-{}".format(
        *STEP['off'][1:3], *STEP['on'][1:3]))

# ---- information lines -----------------------------------------------------
jf = J4F
INFO.append("Stage 4J run on the pipeline velocity itself (radial-velocity "
            "term removed, turn removed), so that the density below the "
            "edge, the noise and the counts share one convention "
            "(information; the paper's reference takes the expectation from "
            "the convention without the radial-velocity term):")
INFO.append(f"  counts [1.2,1.414) [1.414,1.67) [1.67,2.2) [2.2,3) [3,6): "
            f"{jf['cnt']}; Newtonian edge expects {jf['muN']:.3f} in the "
            f"band, probability of {jf['cnt'][1]} or more "
            f"{jf['p_ge'](jf['cnt'][1], jf['muN']):.1e}; boosted edge "
            f"expects {jf['muB']:.3f} and {jf['muB2']:.3f} beyond, "
            f"probability of {jf['cnt'][1]} or fewer "
            f"{jf['p_le'](jf['cnt'][1], jf['muB']):.2f}, of {jf['cnt'][2]} "
            f"or more beyond {jf['p_ge'](jf['cnt'][2], jf['muB2']):.3f}")
INFO.append(f"Band pairs of the list with no catalogue radial velocity "
            f"(systemic value 0.00): {LS['off']['norv']} of "
            f"{LS['off']['ncor']} -> {LS['on']['norv']} of "
            f"{LS['on']['ncor']}. The column n_rv of the list reads 2 for "
            f"every row in both files: missing values are stored as 1e20 "
            f"and pass the script's test (known since stage 4QB).")
INFO.append("Overshoot pairs after the correction (ids, s, v, angle, RUWE of "
            "the two stars): " + '; '.join(
                f"{r['source_id1']} {r['source_id2']} s {r['s_kAU']} kAU v "
                f"{r['vt_corr']} angle {r['gamma_corr_deg']} RUWE "
                f"{r['ruwe1']}, {r['ruwe2']}" for r in LS['on']['over']))
INFO.append(f"Label columns of the list: band_corr is set by the velocity "
            f"alone, with no cut on the angle. Rows labelled band or above "
            f"whose angle is below 75 deg: {len(LS['off']['lab_lowangle'])} "
            f"-> {len(LS['on']['lab_lowangle'])}. The older scripts that "
            f"count by the label (the gates of stage 11G and of the figure "
            f"script, the targets of stage 8O) read (band, overshoot) = "
            f"({G11['off']['csv_band']}, {G11['off']['csv_over']}) -> "
            f"({G11['on']['csv_band']}, {G11['on']['csv_over']}) from the "
            f"list; the census itself is the column census_corr.")
INFO.append("Cookson proxy selection after the correction: the same rows "
            "as data/stage7l_cookmask.npy: "
            f"{bool(np.array_equal(GCK['on']['cook'], mask_old))} (its only "
            "cut on the velocity, v < 2.5, removes no pair before or "
            "after).")
INFO.append(f"Cookson proxy selection: of its {STEP['off'][5]} -> "
            f"{STEP['on'][5]} pairs, {COOK_NORV['off'][0]} -> "
            f"{COOK_NORV['on'][0]} have the fill value 1e20 in BOTH "
            f"radial-velocity columns (they pass 'both finite' and "
            f"'difference < 10 km/s' for that reason) and "
            f"{COOK_NORV['off'][1]} -> {COOK_NORV['on'][1]} have two "
            f"catalogue radial velocities. On the pairs with two radial "
            f"velocities alone the step is {COOK_BOTH['off'][0]:.3f} (N "
            f"{COOK_BOTH['off'][1]}/{COOK_BOTH['off'][2]}) -> "
            f"{COOK_BOTH['on'][0]:.3f} (N {COOK_BOTH['on'][1]}/"
            f"{COOK_BOTH['on'][2]}), point values, no interval drawn. The "
            f"selection itself is not changed here.")
ck = [x.strip() for x in TCK['off'] if x.strip().startswith('+')]
ck1 = [x.strip() for x in TCK['on'] if x.strip().startswith('+')]
INFO.append("Cookson proxy selection, cut by cut (before | after): "
            + '; '.join(f"{a} | {b.split('->')[1].strip()}"
                        for a, b in zip(ck, ck1)))
INFO.append("Stage 4Q component table (anchor median, wide median, ratio, "
            "interval), before -> after: "
            + '; '.join(f"{nm} {' '.join(Q4['off'][nm])} -> "
                        f"{' '.join(Q4['on'][nm])}"
                        for nm in ('vt', 'vt_perp', 'vt_rad')))
INFO.append("Stage 7I-MATERIAL, all rows (ratio, 16/50/84%), before -> "
            "after: " + '; '.join(
                f"{k[0]} {k[1]} {MT['off'][k][0]} [{', '.join(MT['off'][k][1:4])}]"
                f" -> {MT['on'][k][0]} [{', '.join(MT['on'][k][1:4])}]"
                for k in MT['off']))
INFO.append("Stage 9E after the correction, its own lines: "
            + ' / '.join(x for x in T9E['on'] if x.startswith('[')
                         or x.startswith('bootstrap')))
INFO.append("Stage 11G data side after the correction, its own lines (its "
            "gate G24-2 asks for 9 and 2; the list it read here is "
            f"{CSV_NEW}, whatever its line says): "
            + ' / '.join(x.strip() for x in OUT11_ON if x.strip()))

# ---- what could not be reproduced or done ------------------------------------
NOT.append("Model expectations of Section 8 (4.2-4.3 band and 3.4-3.5 "
           "overshoot pairs, about 0.7 at 20-50 kAU, 2.7-3.0 and 6.6-6.7 on "
           "the companion ladder, 29.3-30.6 and 19.3-20.1 at all "
           "separations, the boosted cells): model side, GPU "
           "(calcs/stage11g_censusmatched.py, 28 min). Not recomputed. The "
           "probabilities in the table set the new counts against the "
           "STORED expectations, which are printed to two decimals; with "
           "the switch off the stored probabilities are reproduced only "
           "within the range that this rounding allows (checks above), not "
           "to every printed digit. Final values belong to the stage that "
           "re-evaluates the model side.")
NOT.append("P77, archive search of the component stars (stage 8O): a "
           "network stage. Read here from its stored output for the stars "
           "searched in 2026; stars of pairs that enter the band or the "
           "overshoot region were never searched (count in the table).")
NOT.append("P77, the probability 'about 0.09' of two flagged pairs among "
           "seven covered: no script printed it (lab notebook, by hand, "
           "'P ~ 0.09'). Reproduced here as a binomial tail at the "
           f"wide-pair rate ({K8['off']['p_binom']:.3f}) and as a Poisson "
           f"tail ({K8['off']['p_pois']:.3f}).")
NOT.append("P74, the probabilities 5e-7, 0.28 and 0.090: no stored output "
           "prints them. They are reproduced as Poisson tails, at the counts "
           "of the paper's convention, of stage 4J's expectations (convention "
           "without the radial-velocity term) ROUNDED to one decimal as "
           "stage 4J prints them (0.9, 11.6, 0.5), computed with stage 4J's "
           "own functions. At the unrounded expectations "
           f"({F_OFF['full'][0]:.3f}, {F_OFF['full'][1]:.3f}, "
           f"{F_OFF['full'][2]:.3f}) the same tails are {F_OFF['pNu']}, "
           f"{F_OFF['pBu']} and {F_OFF['pB2u']}, so 0.28 and 0.090 are not "
           "reproduced to their printed digits that way. The paper's 3.8e-9 "
           f"is stage 4J's printed {F_OFF['pNraw']} rounded once more (to "
           "one decimal the unrounded value prints as "
           f"{J4['off']['p_ge'](J4['off']['cnt'][1], J4['off']['muN']):.1e}"
           "). The table gives both recipes.")
NOT.append("P81, 'the fitted amplitudes by less than 0.03' "
           "(calcs/stage4r_corrected_refit.py) and P82, the fit of the "
           "removed pairs and the model steps (1.08, 1.01): GPU, not done "
           "here.")
NOT.append("P79 and P84: the figures themselves are not rebuilt here; the "
           "table gives the numbers their data side would draw.")
NOT.append("The sky values of the withdrawn narrow-bin meter (P21, P26): "
           "their route is a GPU refit; not R3, not done here.")

# ---- stored outputs untouched -------------------------------------------------
HASH1 = {p: sha(p) for p in STORED}
changed = [p for p in STORED if HASH0[p] != HASH1[p]]
check("stored outputs untouched (SHA-256 before and after, "
      f"{len(STORED)} files)", not changed, "changed: none" if not changed
      else f"changed: {changed}", "expected none")
shutil.rmtree(TMP, ignore_errors=True)

# ---- write -----------------------------------------------------------------------
W = []
W.append("STAGE 4QE, part E1: model-free statistics of Paper 1 on pair "
         "velocities with the turn of the east/north axes removed")
W.append("(EDR3 catalogue only; no GPU; no archive asked; script "
         "calcs/stage4qe_modelfree.py; corrected velocities from "
         "calcs/dr4_t3_loader.py, T3_ROT=1)")
W.append(f"kept pairs: {int(OK.sum())}; identity checks: {len(CHK)}, failed: "
         f"{NFAIL[0]}")
W.append("")
W.append("1. IDENTITY CHECKS (switch off first; one line each, both values). "
         "Stored outputs are compared line for line; line endings and a "
         "leading byte-order mark are not compared.")
W.extend(CHK)
W.append("")
W.append("2. TABLE (one line per printed number; 'printed' in brackets = "
         "stored but not in the paper)")
W.append("ID | line | quantity | as printed | reproduced, switch off | "
         "corrected | interval or note")
for r in TAB:
    W.append(' | '.join(r))
W.append("")
W.append("3. MEMBERSHIP OF THE CENSUS")
W.extend(MEM)
W.append("")
W.append("4. INFORMATION")
W.extend(INFO)
W.append("")
W.append("5. NOT REPRODUCED EXACTLY, OR NOT DONE HERE")
W.extend('- ' + x for x in NOT)
W.append("")
W.append(f"checks {'PASS' if NFAIL[0] == 0 else 'FAIL'} "
         f"({len(CHK) - NFAIL[0]} of {len(CHK)})")
with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(W) + '\n')
print('\n'.join(W[W.index("2. TABLE (one line per printed number; 'printed' "
                          "in brackets = stored but not in the paper)"):]))
print(f"\nwrote {OUT} and {CSV_NEW} ({time.time() - T0:.0f} s)")
sys.exit(0 if NFAIL[0] == 0 else 1)
