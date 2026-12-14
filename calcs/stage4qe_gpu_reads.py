# -*- coding: utf-8 -*-
"""
STAGE 4QE, the reads of the GPU refits: the numbers of Paper 1 that hang on
the full-sample fits under the older transfer rule, on the fit of the pairs
removed by the Cookson selection, on the narrow-bin meter and on the model
side of the median and census statistics, on pair velocities with the turn
of the east/north axes between the two stars removed. (EDR3 catalogue only;
no DR4 table is read; this script uses no GPU.)

What was run before this script, on the GPU:
  calcs/stage4qe_queue.sh     the refits (tag rot4qe): the four older-rule
                              cubes of the full sample, the four cubes of
                              the removed pairs, the meter. Each fit also
                              summed its cube on the uncorrected histograms
                              (files "cubeoff", "cubevtoff").
  calcs/stage4qe_gpu_runs.sh  the forward median (stage 7K-a), the step on
                              the Cookson selection (stage 7L) and the
                              matched census (stage 11G), each once as it
                              was (tag off4qe) and once at the cells of the
                              corrected cubes (tag rot4qe); the meter once
                              more with the switch unset (tag off4qe).

What this script does. No reader is retyped: each is the source text of its
script, executed with exact-count substitutions of the cube loads and of the
output file only, or named functions taken from a script's source (the
method and the helpers of calcs/stage4qe_reads.py).
  1 Identity checks, one line each (the switch-off point comes first): the
    switch-off cubes are the stored cubes in every bit; the readers on them
    give their committed outputs; the reruns with the switch unset give the
    stored outputs (the forward median through one documented step of the
    model, its selection ceiling); the cells of the model side are found
    again.
  2 One line per site of the paper: the value as printed, the value
    reproduced with the correction off, the corrected value. A site whose
    printed value is not reproduced gets no corrected value.
  3 Whether the cells at which the model side is evaluated moved.
  4 What is not done, and why.
  5 The detail per cell and the readers' own text on the corrected cubes.
The script exits non-zero if an identity check fails.

run from the repo root:  py -X utf8 calcs/stage4qe_gpu_reads.py
writes data/stage4qe_gpu_reads.txt (nothing else; no stored output is
touched)
"""
import datetime
import decimal
import hashlib
import io
import os
import re
import sys
import tempfile
import textwrap
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUTP = 'data/stage4qe_gpu_reads.txt'
QTAG = 'rot4qe'                       # tag of the corrected runs
OTAG = 'off4qe'                       # tag of the reruns with the switch unset
CTAG = f'photow3_t3{QTAG}'            # tag of the refit queue's cubes
TOL = 1e-9
RUNS = [('simple', 31), ('simple', 101), ('BE', 31), ('BE', 101)]
FAMS = ('simple', 'BE')
SEEDS = (31, 101)
FAMNAME = {'simple': 'simple', 'BE': 'occupation'}
F12 = 'data/stage12a_kernel_read.txt'
F7JG = 'data/stage7jg_read.txt'
F7KA = 'data/stage7ka_median.txt'
F7L = 'data/stage7l_step.txt'
F11G = 'data/stage11g_censusmatched.txt'
F9L = 'data/stage9l_fpmmeter.txt'
F9LB = 'data/stage9lb_contrast.txt'
FQLOG = 'data/stage4qe_queue.log'
FRLOG = 'data/stage4qe_gpu_runs.log'
FMF = 'data/stage4qe_modelfree.txt'
FRD = 'data/stage4qe_reads.txt'
FITTXT = 'data/stage7j_{sample}_photow3{sfx}.txt'

lines = []
CHECKS = []
T0 = time.time()


def out(s=''):
    print(s, flush=True)
    lines.append(str(s))


def save():
    with open(OUTP, 'w', encoding='ascii', errors='backslashreplace',
              newline='\n') as f:
        f.write('\n'.join(lines) + '\n')


def check(name, ok, numbers):
    CHECKS.append((name, bool(ok)))
    out(f"{name}: {numbers} -> {'PASS' if ok else 'FAIL'}")
    return bool(ok)


def text_any(path):
    """a text file as lines, whatever its code page (two stored outputs of
    August and September were written in the Windows code page)"""
    raw = io.open(path, 'rb').read()
    try:
        t = raw.decode('utf-8')
    except UnicodeDecodeError:
        t = raw.decode('cp1252')
    t = t.replace('\r\n', '\n').split('\n')
    while t and t[-1] == '':
        t.pop()
    return t


TIME_RX = (r"\(\d+(\.\d+)? min\)", r"kernel \d+ s\)", r"done at \d+ s\)",
           r"\d{4}-\d\d-\d\d \d\d:\d\d")


def notime(ls):
    """lines with the printed run times and dates blanked"""
    o = []
    for l in ls:
        for rx in TIME_RX:
            l = re.sub(rx, '<time>', l)
        o.append(l.rstrip())
    return o


def qcube(kind, sample, seed, law):
    return f'data/stage7j_{kind}_{sample}_{CTAG}_{seed}_{law}.npy'


def stcube(kind, sample, seed, law):
    return f'data/stage7j_{kind}_{sample}_photow3_{seed}_{law}.npy'


def same_bytes(a, b):
    return a.shape == b.shape and a.dtype == b.dtype \
        and a.tobytes() == b.tobytes()


def secs(lines_, a, b):
    """a text with one block per realization -> {31: [...], 101: [...]}"""
    i = next(k for k, l in enumerate(lines_) if l.startswith(a))
    j = next(k for k, l in enumerate(lines_) if l.startswith(b))
    return {31: lines_[i:j], 101: lines_[j:]}


# ----------------------------------------------------------- the parsers
def parse7ka(ls):
    """the numbers of a text of calcs/stage7ka_median.py"""
    d = {'data': float(re.search(r"2C ratio = ([\d.]+) \(anchor",
                                 ls[0]).group(1)), 'rot': None}
    m = re.search(r"Data ratio on corrected velocities = ([\d.]+) ",
                  '\n'.join(ls))
    if m:
        d['rot'] = float(m.group(1))
    for s, x in secs(ls, '== seed 31 ==', '== seed 101 ==').items():
        x = '\n'.join(x)
        g = re.search(r"G0-iii scale-free control: R = ([\d.]+) nat / "
                      r"([\d.]+) rw", x)
        n = re.search(r"^newton       alpha=0\.0 (.*?): R = ([\d.]+) nat / "
                      r"([\d.]+) reweighted", x, re.M)
        pr = re.findall(r"^prof-(simple|BE)\s+alpha=([\d.]+) (.*?): R = "
                        r"([\d.]+) nat / ([\d.]+) reweighted", x, re.M)
        ex = re.search(r"unabsorbed excess = ([+\-\d.]+)", x)
        q = re.search(
            r"^  4QE seed \d+: data ratio ([\d.]+); model at the Newton-best "
            r"cell ([\d.]+) nat / ([\d.]+) reweighted; scale-free control "
            r"([\d.]+) nat; excess at reweighted face value \(data - model "
            r"reweighted\) = ([+\-\d.]+); excess after the scale-free "
            r"allowance \(data - model nat / control nat\) = ([+\-\d.]+); "
            r"share of the gap covered \(\(model reweighted - 1\)/\(data - "
            r"1\)\) = ([\d.]+)%", x, re.M)
        d[s] = dict(ctl=float(g.group(1)), cell=n.group(1),
                    nat=float(n.group(2)), rw=float(n.group(3)),
                    prof=[(l, float(a), c, float(u), float(v))
                          for l, a, c, u, v in pr],
                    ex=float(ex.group(1)),
                    q=[float(v) for v in q.groups()] if q else None)
    return d


def f_p70(d, data):
    """model ratio, share and excess of the forward median, in the forms of
    calcs/stage4qe_extra.py: excess at face value = data - model
    reweighted; after the allowance = data - model nat / control nat; share
    = (model reweighted - 1)/(data - 1)"""
    nat = [d[s]['nat'] for s in SEEDS]
    rw = [d[s]['rw'] for s in SEEDS]
    ctl = [d[s]['ctl'] for s in SEEDS]
    face = [data - x for x in rw]
    allow = [data - n / c for n, c in zip(nat, ctl)]
    share = [100 * (x - 1) / (data - 1) for x in rw]
    bo = [(a, v) for s in SEEDS for (_, a, _, _, v) in d[s]['prof'] if a > 0]
    amps = "/".join(f"{a:g}" for a in sorted({a for a, _ in bo}))
    return (f"model {prange(nat, 3, 3)} before the reweighting and "
            f"{prange(rw, 3, 3)} after it; scale-free control "
            f"{prange(ctl, 3, 3)}; share covered {prange(share, 1, 0)}%; "
            f"excess after the allowance "
            f"{prange(allow, 4, 3, sep=' to ', sign=True)}; at face value "
            f"{prange(face, 4, 3, sep=' to ', sign=True)}; best cells with "
            f"an amplitude above zero: {len(bo)} of 4, model "
            f"{prange([v for _, v in bo], 3, 3)} at amplitude {amps}")


def f_boost(d, data):
    """the best cells with an amplitude above zero, beside the data ratio"""
    bo = [(s, l, a, v) for s in SEEDS for (l, a, _, _, v) in d[s]['prof']
          if a > 0]
    return (f"{len(bo)} of 4 best cells have an amplitude above zero: "
            + "; ".join(f"{FAMNAME[l]} {s} at amplitude {a:g}: {v:.3f}"
                        for s, l, a, v in bo) + f"; data ratio {data}")


def f_p91(d, data):
    s = f_p70(d, data)
    return s[s.index('excess after'):s.index('; best cells')]


def f_face(d, data):
    s = f_p70(d, data)
    return s[s.index('at face value ') + 14:s.index('; best cells')]


def parse7l(ls):
    d = {'head': ls[0], 'q': None}
    m = re.search(r"^4QE data step on corrected velocities .*? = ([\d.]+) "
                  r"\(68% CI ([\d.]+)-([\d.]+); N = (\d+)/(\d+)\)",
                  '\n'.join(ls), re.M)
    if m:
        d['q'] = m.groups()
    for s, x in secs(ls, '== seed 31 ==', '== seed 101 ==').items():
        x = '\n'.join(x)
        d[s] = dict(
            base=float(re.search(r"e-run Newton baseline .*?: step = "
                                 r"([\d.]+)", x).group(1)),
            nb=float(re.search(r"^newton-best  alpha=[\d.]+: step = "
                               r"([\d.]+)", x, re.M).group(1)),
            boost=[(l, float(a), float(v), c) for l, a, v, c in re.findall(
                r"^boost-(simple|BE)\s+alpha=([\d.]+): step = ([\d.]+) "
                r"\((.*?)\)", x, re.M)])
    return d


def f_p82m(d):
    bo = [(a, v) for s in SEEDS for (_, a, v, _) in d[s]['boost'] if a > 0]
    amps = "/".join(f"{a:g}" for a in sorted({a for a, _ in bo}))
    return (f"best cells with an amplitude above zero ({len(bo)} of 4, "
            f"amplitude {amps}): step {prange([v for _, v in bo], 3, 2)}; "
            f"Newtonian cell {prange([d[s]['nb'] for s in SEEDS], 3, 2)}; "
            f"zero point {prange([d[s]['base'] for s in SEEDS], 3, 2)}")


def parse11g(ls):
    d = {'q0': None}
    m = re.search(r"^4QE data side on corrected velocities .*?; s >= 6 kAU "
                  r"band (\d+), overshoot (\d+); all separations band "
                  r"(\d+), overshoot (\d+); .*? -> (.*)$", '\n'.join(ls),
                  re.M)
    if m:
        d['q0'] = m.groups()
    fnum = r"([\dEe.+-]+)"
    for s, x in secs(ls, '================= seed 31',
                     '================= seed 101').items():
        x = '\n'.join(x)
        la = re.search(
            r"MATCHED s>=6 \(PRIMARY\) landed\s+mu_band\s+([\d.]+) mu_hi\s+"
            r"([\d.]+) \| P_excess=P\(>=9\) " + fnum + r" P_deficit=P\(<=9\) "
            + fnum + r" P_cliff=P\(<=2\) " + fnum, x)
        al = re.search(r"all-bin \(legacy convention\) landed\s+mu_band\s+"
                       r"([\d.]+) mu_hi\s+([\d.]+)", x)
        s1 = re.search(r"\[20-50: ([\d.]+), ([\d.]+)\]", x)
        lad = {float(f): (float(a), float(b), float(p)) for f, a, b, p in
               re.findall(r"fcomp (0\.\d\d) landed fpm[\d.]+ sq[\d.]+ "
                          r"kw[\d.]+\s*\*\s+mu_band\s+([\d.]+) mu_hi\s+"
                          r"([\d.]+) \| P_excess=P\(>=9\) " + fnum, x)}
        bo = {(l, t): (c, float(a), float(b)) for l, t, c, a, b in
              re.findall(r"^  (simple|BE)\s+(PROF|pinned a=[\d.]+ "
                         r"fc=[\d.]+)\s+\((.*?)\) mu_band\s+([\d.]+) "
                         r"mu_hi\s+([\d.]+)", x, re.M)}
        q = re.search(
            r"^  4QE seed \d+: landed matched expectation ([\d.]+) / "
            r"([\d.]+); counts on corrected velocities \((\d+), (\d+)\): "
            r"P\(>= \d+\) " + fnum + r", P\(<= \d+\) " + fnum
            + r"; all separations ([\d.]+) / ([\d.]+) against \((\d+), "
            r"(\d+)\): P\(>= \d+\) " + fnum + r", P\(>= \d+\) " + fnum, x,
            re.M)
        d[s] = dict(mu=(float(la.group(1)), float(la.group(2))),
                    pe=float(la.group(3)), pc=float(la.group(5)),
                    all=(float(al.group(1)), float(al.group(2))),
                    b2050=float(s1.group(1)), lad=lad, bo=bo,
                    cell=re.search(r"^landed Newton-best cell: (.*)$", x,
                                   re.M).group(1),
                    q=q.groups() if q else None)
    return d


def f_p75(d):
    v = lambda fn: [fn(d[s]) for s in SEEDS]                # noqa: E731
    u = lambda i: ([float(d[s]['q'][i]) for s in SEEDS]      # noqa: E731
                   if all(d[s]['q'] for s in SEEDS) else None)
    b10 = [d[s]['bo'][(l, f'pinned a={a} fc=0.1')][1] for s in SEEDS
           for l in FAMS for a in ('0.5', '1.0')]
    return (f"band {drg_u(v(lambda x: x['mu'][0]), u(0))} and overshoot "
            f"{drg_u(v(lambda x: x['mu'][1]), u(1))} expected; 20-50 kAU "
            f"bin {drg(v(lambda x: x['b2050']))}; at companion "
            f"fraction 0.10 {drg(v(lambda x: x['lad'][0.1][0]))}; "
            f"at 0.35 {drg(v(lambda x: x['lad'][0.35][0]))}; "
            f"amplitudes 0.5 and 1 at 0.10 {drg(b10)}")


def f_p76(d):
    u = lambda i: ([float(d[s]['q'][i]) for s in SEEDS]      # noqa: E731
                   if all(d[s]['q'] for s in SEEDS) else None)
    return (f"{drg_u([d[s]['all'][0] for s in SEEDS], u(6))} band and "
            f"{drg_u([d[s]['all'][1] for s in SEEDS], u(7))} overshoot")


def meter(ls):
    """the numbers of a text of calcs/stage9lb_contrast.py"""
    t = '\n'.join(ls)
    z, cal, sky = {}, {}, {}
    for s in SEEDS:
        m = re.search(rf"^\[seed {s}\] PRIMARY Q1 z\(truth\) = (.*)$", t,
                      re.M)
        z[s] = {float(a): float(b) for a, b in
                re.findall(r"([\d.]+):([+\-\d.]+)", m.group(1))}
        cal[s] = {float(a): (float(b), float(c)) for a, b, c in re.findall(
            rf"^\[seed {s}\] calib truth ([\d.]+): S = ([+\-\d.]+) \+- "
            r"([\d.]+)", t, re.M)}
        sky[s] = float(re.search(rf"^\[seed {s}\] SKY S\(Q1\.\.Q4\) = "
                                 r"([+\-\d.]+),", t, re.M).group(1))
    return dict(z=z, cal=cal, sky=sky)


def f_p21(mt):
    f0 = sorted(mt['z'][s][1.0] for s in SEEDS)
    allz = [v for s in SEEDS for v in mt['z'][s].values()]
    return (f"{hup(f0[0], 2, 1)} and {hup(f0[1], 2, 1)} sigma at the "
            f"formal-errors truth; {prange(allz, 2, 1)} sigma across the "
            f"ladder")


def efpm(ls):
    t = '\n'.join(ls)
    return {s: [float(v) for v in re.findall(
        rf"^\[seed {s}\] Q[1-4] narrow: .*E\[fpm\] = ([\d.]+)", t, re.M)]
        for s in SEEDS}


def f_p26(e):
    return "; ".join(f"realization {s}: " + ", ".join(f"{v:.2f}"
                                                        for v in e[s])
                     for s in SEEDS)


def jg_rows(ls):
    """the rows of a text of calcs/stage7jg_read.py that the paper uses"""
    t = '\n'.join(ls)
    cell = {(l, int(s), ch): float(a) for l, s, ch, a in re.findall(
        r"^\[(simple|BE) (\d+) (2D|vt) sq0\] a_marg=([\d.]+)", t, re.M)}
    mean = {l: (float(a), float(b), float(c)) for l, a, b, c in re.findall(
        r"^\[sq0\] (simple|BE) seed-mean: a_marg 2D ([\d.]+) vs vt ([\d.]+) "
        r"\(shift ([\d.]+)\)", t, re.M)}
    ver = re.search(r"^==> 7J-g co-read \(sq pinned 0, the four-absorber "
                    r"configuration\): (.*)$", t, re.M).group(1)
    return dict(cell=cell, mean=mean, ver=ver)


def f_p71(j):
    vt = sorted(j['mean'][l][1] for l in FAMS)
    jo = sorted(j['mean'][l][0] for l in FAMS)
    return (f"velocity-only {vt[0]:.2f}-{vt[1]:.2f} against joint "
            f"{jo[0]:.2f}-{jo[1]:.2f}")


def f_p72(j):
    return ("joint " + ", ".join(f"{j['cell'][(l, s, '2D')]:.2f}"
                                 for l, s in RUNS) + "; velocity-only "
            + ", ".join(f"{j['cell'][(l, s, 'vt')]:.2f}" for l, s in RUNS))


def f_p89(j):
    return ("family means of the two channels differ by "
            + " and ".join(f"{j['mean'][l][2]:.2f}" for l in FAMS)
            + f"; the reader's own label: {j['ver']}")


E_HUP = None              # hup of calcs/stage4qe_reads.py, set in main()
CUR = [None]              # the row being formed: (ID, 'off' or 'corrected')
ROUND_FLAGS = []


def once(x, nd, sign=False):
    """the unrounded value x rounded once, half up, to nd decimals"""
    d = decimal.Decimal(repr(float(x))).quantize(
        decimal.Decimal(1).scaleb(-nd), rounding=decimal.ROUND_HALF_UP)
    if d == 0:
        d = abs(d)
    return f"{d:+.{nd}f}" if sign else f"{d:.{nd}f}"


def hup(x, nd_src, nd, sign=False):
    """A number in the paper's digits. Correction off: hup of
    calcs/stage4qe_reads.py (the stored output's digits, then rounded half
    up: the route by which the paper's numbers follow from the stored
    outputs), so that it can be set against the print. Corrected: the
    unrounded value rounded once; where the route would give another last
    digit, both are noted for the section ROUNDING."""
    two = E_HUP(x, nd_src, nd, sign)
    if CUR[0] is None or CUR[0][1] != 'corrected':
        return two
    direct = once(x, nd, sign)
    if direct != two:
        ROUND_FLAGS.append((CUR[0][0], float(x), two, direct))
    return direct


def prange(v, nd_src, nlo, nhi=None, sep='-', sign=False):
    """the range of v as the paper prints one (one value if both ends print
    alike): prange of calcs/stage4qe_reads.py on the hup above"""
    nhi = nlo if nhi is None else nhi
    a = hup(min(v), nd_src, nlo, sign)
    b = hup(max(v), nd_src, nhi, sign)
    return a if a == b else f"{a}{sep}{b}"


DR_FLAGS = []


def drg(v, nd=1, sep='-'):
    """a range with each end formatted directly from the stored value
    (the route of the census expectations of the paper: the stored
    two-decimal value printed to one decimal, so that 4.05 reads 4.0 and
    20.15 reads 20.1). An end that the half-up route would print otherwise
    is noted for the section ROUNDING."""
    a, b = f"{min(v):.{nd}f}", f"{max(v):.{nd}f}"
    for x, got in ((min(v), a), (max(v), b)):
        alt = E_HUP(x, 2, nd)
        if alt != got and CUR[0] is not None:
            DR_FLAGS.append((CUR[0], float(x), got, alt))
    return a if a == b else f"{a}{sep}{b}"


def drg_u(stored, unrounded, nd=1, sep='-'):
    """as drg; in a corrected row whose run prints the expectations with
    four decimals, those are rounded once instead (the stored two
    decimals are themselves rounded values)"""
    if CUR[0] is None or CUR[0][1] != 'corrected' or unrounded is None:
        return drg(stored, nd, sep)
    got = []
    for xs, xu in zip(stored, unrounded):
        r, d = f"{xs:.{nd}f}", once(xu, nd)
        if r != d:
            ROUND_FLAGS.append((CUR[0][0], float(xu), r, d))
        got.append(d)
    a, b = min(got, key=float), max(got, key=float)
    return a if a == b else f"{a}{sep}{b}"


# ------------------------------------------------------------------ main
def main():
    global E_HUP
    for k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_ROT'):
        if k in os.environ:
            sys.exit(f"stage 4QE GPU reads: unset {k} and run again")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    sys.path.insert(0, HERE)
    import dr4_t3_read as R           # no pairs are loaded in this process
    import stage4qd_edr3_refit as Q   # the legs, the shelf
    import stage4qe_reads as E        # its functions; its main() is not run
    import stage4qe_figures as S4F    # the cells of stage 11G, its counter
    os.chdir(ROOT)
    E_HUP = E.hup
    cn = E.cn
    tape = E.Tape()
    S12, _ = E.take12(R, tape)
    real_loaders = S12['loaders']
    C4 = S4F.Corrected(lambda s: None, QTAG)
    os.chdir(ROOT)
    sha = lambda n: hashlib.sha256(                         # noqa: E731
        S12['src_of'](n).encode('utf-8')).hexdigest()[:16]

    out("STAGE 4QE, the reads of the GPU refits: the numbers of Paper 1 on "
        "the older-rule full-sample fits, the fit of the")
    out("pairs removed by the Cookson selection, the narrow-bin meter and "
        "the model side of the median and census")
    out(f"statistics, on velocities with the axis turn removed. Run {stamp}."
        " EDR3 catalogue only, no DR4 table, no GPU in")
    out("this script. \"Switch off\" = the correction off (T3_ROT unset); "
        "\"corrected\" = T3_ROT=1 of calcs/dr4_t3_loader.py.")
    out("Scripts executed or read from source (sha256 of the file): "
        + ", ".join(f"{n} {sha(n)}" for n in (
            'stage12a_kernel_read.py', 'stage7jz_read.py',
            'stage7jz5_eread.py', 'paper1_figures.py',
            'stage11e_paperreads.py', 'stage7jg_read.py',
            'stage7j_marginal.py', 'stage7ka_median.py', 'stage7l_step.py',
            'stage11g_censusmatched.py', 'stage9l_fpmmeter.py',
            'stage9lb_contrast.py', 'stage4qe_reads.py',
            'stage4qe_figures.py', 'stage4qd_edr3_refit.py',
            'dr4_t3_read.py', 'dr4_t3_loader.py')))
    out("Cells: simple 31, simple 101, BE 31, BE 101 (the paper's simple "
        "and occupation families; two population")
    out("realizations each).")

    # =================================================== identity checks
    out("\nIDENTITY CHECKS (the switch-off point; one line each)")
    ql = text_any(FQLOG)
    n_g = sum('G4QE-0 PASS; switch-off row is a row of' in l for l in ql)
    check(f"J01 the refit queue ({FQLOG}): all steps finished, each fit "
          "equal to the stored fit at its switch-off point",
          any('QUEUE end: all steps finished' in l for l in ql) and n_g == 8
          and not any('FAIL' in l for l in ql)
          and sum(' end exit 0 ' in l for l in ql) == 6,
          f"{sum(' end exit 0 ' in l for l in ql)} of 6 steps ended with "
          f"exit 0; {n_g} of 8 lines 'G4QE-0 PASS; switch-off row is a row "
          f"of' the stored text")
    for k, sample in ((2, 'full'), (3, 'anticook')):
        n = sum(same_bytes(np.load(qcube(a, sample, s, l)),
                           np.load(stcube(b, sample, s, l)))
                for l, s in RUNS for a, b in (('cubeoff', 'cube'),
                                              ('cubevtoff', 'cubevt')))
        check(f"J0{k} the switch-off cubes of the refits and their "
              f"velocity-only twins against the stored cubes, sample "
              f"{sample}", n == 8, f"{n} of 8 files equal in every byte of "
              f"the array")
    nfit = 0
    for sample in ('full', 'anticook'):
        t = text_any(FITTXT.format(sample=sample, sfx=f'_t3{QTAG}'))
        nfit += sum(bool(re.match(rf"T3ROT {sample} seed \d+ \w+: max\|cube "
                                  r"rebuilt from the table - cube\| = "
                                  r"\S+ \(corrected histograms\), \S+ "
                                  r"\(histograms of the inline block\) -> "
                                  r"PASS", l)) for l in t)
        nfit += sum(bool(re.match(rf"G4QE-0 {sample} seed \d+ \w+: .* equal "
                                  r"in every bit = True -> PASS", l))
                    for l in t)
    check("J04 the fit texts of the refits: each cube is the stored cell "
          "log-probabilities times the histogram of the pairs (1e-9), and "
          "gate G4QE-0", nfit == 16, f"{nfit} of 16 lines PASS")

    # ---- the readers of stage 12A on the switch-off cubes
    off_c = {c: np.load(qcube('cubeoff', 'full', c[1], c[0])) for c in RUNS}
    on_c = {c: np.load(qcube('cube', 'full', c[1], c[0])) for c in RUNS}
    offv = {c: np.load(qcube('cubevtoff', 'full', c[1], c[0])) for c in RUNS}
    onv = {c: np.load(qcube('cubevt', 'full', c[1], c[0])) for c in RUNS}
    ld_off, ld_on = Q.shelf_loaders(R, off_c), Q.shelf_loaders(R, on_c)
    tape.buf = []
    ns1, ok1, tx1 = S12['do_pass']('R1', ld_off)
    os.chdir(ROOT)
    check("J05 the four full-sample readers of stage 12A (five-node read, "
          "extended noise grid, pinned companion fraction, physical "
          "envelope) on the switch-off cubes, text against their committed "
          "outputs", ok1, "; ".join(l.strip() for l in tape.buf))
    if not ok1:
        out("\nstopped: a reader does not reproduce its committed output")
        save()
        sys.exit(1)
    m_off = S12['metrics'](ns1, tx1)
    ref12 = E.rtext(F12).split('\n')
    if ref12[-1] == '':
        ref12.pop()
    ia = next(i for i, l in enumerate(ref12) if l.startswith(
        'older rule, S = min(1, P/17.8 yr)'))
    ib = ref12.index('B5 self-check PASS')
    want_old = [l for l in ref12[ia + 1:ib] if l.startswith('[older]')
                or l.startswith('        read from:')]
    tape.buf = []
    S12['show']('older', m_off)
    st_off = S12['statements'](m_off, m_off)
    S12['show_statements']('older', st_off)
    got_old = list(tape.buf)
    check(f"J06 the older-rule block of {F12} (reads, pin costs, the seven "
          "statements) from the switch-off cubes", got_old == want_old,
          f"{len(got_old)} lines identical to the file's" if got_old
          == want_old else E.first_diff(got_old, want_old))
    i0 = ref12.index('the build log (data/stage7j_full_lker90.txt):') - 1
    want12 = ref12[i0:]
    S12['m0'] = m_off
    tx_f, mk_file, _ = E.measure(S12, tape, real_loaders('lker90'))
    check(f"J07 the registered comparison of the two rules (measurement() "
          f"of stage 12A: shifts, bars, statements) with the switch-off "
          f"cubes as the older side and the stored leakage-rule cubes as "
          f"the newer, against {F12}", tx_f == want12,
          f"{len(tx_f)} lines identical to lines {i0 + 1} to {len(ref12)} "
          f"of the file" if tx_f == want12 else E.first_diff(tx_f, want12))

    # ---- the leakage-rule cube (a2c), rebuilt as in calcs/stage4qe_reads.py
    with tempfile.TemporaryDirectory(prefix='stage4qe_g_') as tmp:
        out('leg with the switch unset (run_leg of '
            'calcs/stage4qd_edr3_refit.py, cube a2c)')
        B = Q.run_leg('off', tmp, 'a2c')
        off_k = {c: B[f'CUBE_{c[0]}_{c[1]}'] for c in RUNS}
        tx_b, mk_off, _ = E.measure(S12, tape, Q.shelf_loaders(R, off_k))
        check("J08 the leakage-rule cube a2c rebuilt with the switch unset "
              "(stored cell log-probabilities times the histogram of the "
              "pairs): against the stored cube, and the same registered "
              f"comparison on it against {F12}",
              float(B['dfull']) <= TOL and tx_b == want12,
              f"largest |difference| in lnL {float(B['dfull']):.3e} (mark "
              f"{TOL:g}); " + (f"{len(tx_b)} lines identical" if tx_b
                               == want12 else E.first_diff(tx_b, want12)))
        if not all(v for _, v in CHECKS):
            out("\nstopped: an identity check failed; the corrected cubes "
                "are not read")
            save()
            sys.exit(1)
        out('leg with the switch set (T3_ROT=1, cube a2c)')
        A = Q.run_leg('on', tmp, 'a2c')
    on_k = {c: A[f'CUBE_{c[0]}_{c[1]}'] for c in RUNS}
    g3 = int(A['n']) == Q.NPAIRS and np.array_equal(B['rows'], A['rows']) \
        and np.array_equal(B['sepbin'], A['sepbin'])
    moved = B['cell'] != A['cell']
    check(f"J09 the two legs hold the same {Q.NPAIRS} pairs, each in the "
          "same separation bin", g3, "pairs in another (velocity, angle) "
          f"cell after the correction: {int(moved.sum())}; by separation "
          "bin " + ", ".join(str(int(moved[B['sepbin'] == b].sum()))
                             for b in range(int(B['sepbin'].max()) + 1)))

    # corrected: older side, newer side, and the comparison of the two
    tape.buf = []
    nsk, _, tx_on = S12['do_pass']('K', ld_on)
    os.chdir(ROOT)
    m_on = S12['metrics'](nsk, tx_on)
    tape.buf = []
    S12['show']('older', m_on)
    st_on = S12['statements'](m_on, m_on)
    S12['show_statements']('older', st_on)
    show_on = list(tape.buf)
    S12['m0'] = m_on
    tx_a, mk_on, _ = E.measure(S12, tape, Q.shelf_loaders(R, on_k))
    S12['m0'] = m_off
    trd = E.rtext(FRD).split('\n')
    newer = [l for l in tx_a if re.match(r"\[newer\] (A|B|C|D|kinematics) ",
                                         l)]
    n9 = sum(("  " + l) in trd for l in newer)
    check(f"J10 the corrected leakage-rule reads of this run are those on "
          f"record in {FRD}", n9 == len(newer) and len(newer) == 11,
          f"{n9} of {len(newer)} lines '[newer] ...' found there")

    # ---- Section 7: calcs/stage7jg_read.py
    want7 = E.rtext(F7JG).split('\n')
    if want7[-1] == '':
        want7.pop()

    def jg(c2d, cvt):
        got = C4._jg(c2d, cvt)
        os.chdir(ROOT)
        return "\n".join(got).split('\n')

    st_c = {c: np.load(stcube('cube', 'full', c[1], c[0])) for c in RUNS}
    st_v = {c: np.load(stcube('cubevt', 'full', c[1], c[0])) for c in RUNS}
    g7s, g7o = jg(st_c, st_v), jg(off_c, offv)
    check(f"J11 calcs/stage7jg_read.py (velocity-only against joint fit) "
          f"on the noise nodes up to 2.4 of the stored older-rule cubes, "
          f"and of the switch-off cubes, against {F7JG}",
          g7s == want7 and g7o == want7,
          f"{len(want7)} lines identical, twice" if g7s == want7 and g7o
          == want7 else E.first_diff(g7o if g7s == want7 else g7s, want7))
    g7n = jg(on_c, onv)

    # ---- the profiled rows of the fitter (full sample and removed pairs)
    src7ka = S12['src_of']('stage7ka_median.py')
    G = dict(np=np)
    exec(compile(S12['cut'](
        src7ka, '# --- grids + landed anchor (photow3 convention)',
        'def build_pop(seed):'), 'stage7ka_median.py', 'exec'), G)
    os.chdir(ROOT)
    F7, _, _ = R.ast_take('calcs/stage7j_marginal.py',
                          funcs=('profile_of',), consts=('A_GRID',))
    assert np.array_equal(F7['A_GRID'], G['A_GRID'])

    def prof(tag, sample, seed, law, cube):
        cb = cube + G['prior_eta'].reshape((1, 2) + (1,) * (cube.ndim - 2))
        pf, ahat, imax = F7['profile_of'](cb)
        best = np.unravel_index(np.nanargmax(cb), cb.shape)
        dn = float(np.nanmax(pf) - pf[0])
        return (f"{tag} {sample} seed {seed} {law}: a_hat={ahat:.2f} "
                f"(interior={0 < imax < len(F7['A_GRID']) - 1}), "
                f"dN={dn:+.1f}, wr={G['WR_GRID'][best[2]]}, "
                f"fcomp={G['FCOMP_GRID'][best[3]]}, "
                f"fpm={G['FPM_GRID'][best[6]]}, "
                f"sq={G['SQ_GRID'][best[8]]}"), float(ahat), dn

    PR = {}
    n_st = n_off = n_on = 0
    for sample in ('full', 'anticook'):
        t_st = text_any(FITTXT.format(sample=sample, sfx=''))
        t_q = text_any(FITTXT.format(sample=sample, sfx=f'_t3{QTAG}'))
        for l, s in RUNS:
            lo = prof('PROF', sample, s, l,
                      np.load(qcube('cubeoff', sample, s, l)))
            ln = prof('PROF', sample, s, l,
                      np.load(qcube('cube', sample, s, l)))
            PR[(sample, l, s)] = (lo, ln)
            n_st += lo[0] in t_st
            n_off += lo[0].replace('PROF ', 'PROFOFF ', 1) in t_q
            n_on += ln[0] in t_q
    check("J12 the profiled row of the fitter (its function profile_of, "
          "from source) on the eight switch-off cubes against the stored "
          "fit texts and against the rows PROFOFF of the refits, and on the "
          "eight corrected cubes against the rows PROF of the refits",
          (n_st, n_off, n_on) == (8, 8, 8),
          f"{n_st} of 8, {n_off} of 8 and {n_on} of 8 rows found, "
          f"character for character")

    # ---- the meter
    t9s, t9q = text_any(F9L), text_any(F9L.replace('.txt', f'_{QTAG}.txt'))
    tbs, tbq = text_any(F9LB), text_any(F9LB.replace('.txt', f'_{QTAG}.txt'))
    p9o = F9L.replace('.txt', f'_{OTAG}.txt')
    pbo = F9LB.replace('.txt', f'_{OTAG}.txt')
    have_m = os.path.exists(p9o) and os.path.exists(pbo) \
        and any(l.startswith('done (') for l in text_any(pbo))
    if have_m:
        t9o, tbo = text_any(p9o), text_any(pbo)
        nz = lambda p: np.load(p)                           # noqa: E731
        tabs = all(np.array_equal(nz(f'data/stage9l_tables_{s}.npz')[k],
                                  nz(f'data/stage9l_tables_{OTAG}_{s}.npz')[k])
                   for s in SEEDS for k in ('T', 'LNPI'))
        ca, cb_ = nz('data/stage9lb_calib.npz'), \
            nz(f'data/stage9lb_calib_{OTAG}.npz')
        cal = sorted(ca.files) == sorted(cb_.files) and all(
            np.array_equal(ca[k], cb_[k]) for k in ca.files)
        ok_m = notime(t9o) == notime(t9s) and notime(tbo) == notime(tbs) \
            and tabs and cal
        check(f"J13 the meter run again with the switch unset (tag {OTAG}, "
              f"integrator of its time, ADAPT=0): its two texts against "
              f"{F9L} and {F9LB} apart from the printed run times, its "
              f"tables and its calibration arrays against the stored ones",
              ok_m, f"texts {len(t9o)} and {len(tbo)} lines "
              f"{'identical' if notime(t9o) == notime(t9s) and notime(tbo) == notime(tbs) else 'DIFFER'}"
              f"; tables equal in every bit: {tabs}; {len(ca.files)} "
              f"calibration arrays equal in every bit: {cal}")
    else:
        check(f"J13 the meter run again with the switch unset (tag {OTAG})",
              False, f"{p9o} or {pbo} is missing or unfinished")
    ms, mq = meter(tbs), meter(tbq)

    def zre(mt):
        return max(abs((mt['sky'][s] - mt['cal'][s][tr][0])
                       / mt['cal'][s][tr][1] - mt['z'][s][tr])
                   for s in SEEDS for tr in mt['z'][s])
    modl = lambda ls: [l for l in notime(ls) if re.match(     # noqa: E731
        r"\[seed \d+\] (GB9LB-[0-3] |calib truth )", l)]
    check("J14 the contrast statistic of the corrected run: the lines that "
          "do not read the sky (reader gate on the stored tables, cache, "
          "the 12 calibrations, monotonicity, power) against the stored "
          "text; the printed z of the sky against (S_sky - S_calib)/sd "
          "from the printed lines, in the stored and in the corrected text",
          modl(tbq) == modl(tbs) and len(modl(tbs)) == 28
          and zre(ms) <= 0.01 and zre(mq) <= 0.01,
          f"{len(modl(tbs))} model-side lines "
          f"{'identical' if modl(tbq) == modl(tbs) else 'DIFFER'}; largest "
          f"|z printed - z recomputed| {zre(ms):.3f} (stored) and "
          f"{zre(mq):.3f} (corrected), mark 0.01")

    # ---- the cells of the model side
    t7s, tls, tgs = text_any(F7KA), text_any(F7L), text_any(F11G)
    c7 = dict(st=E.cells7ka(S12), off=E.cells7ka(S12, ld_off['KC6']),
              on=E.cells7ka(S12, ld_on['KC6']))
    c11 = dict(st=C4._cells11g(), off=C4._cells11g(ld_off['KC6']),
               on=C4._cells11g(ld_on['KC6']))
    os.chdir(ROOT)
    swap = lambda kc: (lambda seed, law: kc(                 # noqa: E731
        seed, 'BE' if law == 'simple' else 'simple'))
    cz = dict(off=E.cells7ka(S12, swap(ld_off['KC6'])),
              on=E.cells7ka(S12, swap(ld_on['KC6'])))
    os.chdir(ROOT)
    nf = C4._found(c7['st'], c11['st'], "\n".join(t7s), "\n".join(tls),
                   "\n".join(tgs))
    same_off = all(c7['off'][k]['idx'] == c7['st'][k]['idx']
                   and c7['off'][k]['al'] == c7['st'][k]['al']
                   for k in c7['st']) \
        and all(c11['off'][k]['idx'] == c11['st'][k]['idx']
                for k in c11['st'])
    check("J15 the cells at which the model side is evaluated, by the "
          f"scripts' own lines on the stored older-rule cubes, against "
          f"{F7KA}, {F7L} and {F11G}; and the same lines on the switch-off "
          f"cubes", nf == (6, 6, 2, len(c11['st'])) and same_off,
          f"{nf[0]} of 6, {nf[1]} of 6, {nf[2]} of 2 and {nf[3]} of "
          f"{len(c11['st'])} cell lines found in the stored texts; "
          f"switch-off cubes give the same {len(c7['st'])} and "
          f"{len(c11['st'])} cells: {same_off}")

    # ---- the reruns of the model side
    def rerun(stored, kind):
        p = stored.replace('.txt', f'_{kind}.txt')
        if not os.path.exists(p):
            return None
        t = text_any(p)
        return t if any(l.startswith('done (') for l in t) else None

    t7o, t7q = rerun(F7KA, OTAG), rerun(F7KA, QTAG)
    tlo, tlq = rerun(F7L, OTAG), rerun(F7L, QTAG)
    tgo, tgq = rerun(F11G, OTAG), rerun(F11G, QTAG)
    k = 16
    OFFOK = {}
    # the forward median: its stored output is one step of the model behind
    # (section THE FORWARD MEDIAN below); the identity is a chain of two
    # asserted steps
    pcs = F7KA.replace('.txt', '_cs14142.txt')
    tcs = [l for l in text_any(pcs) if not l.startswith('DIAGNOSIS')] \
        if os.path.exists(pcs) else None
    if tcs is not None and not any(l.startswith('done (') for l in tcs):
        tcs = None
    CHAIN, DIF7 = None, []
    if t7o is None or tcs is None:
        out(f"J{k}, J{k + 1} the forward median (calcs/stage7ka_median.py): "
            f"a run is missing (tag {OTAG} or cs14142); no check, its rows "
            f"below wait")
        k += 2
    else:
        ok_i = notime(tcs) == notime(t7s)
        check(f"J{k} the forward median, step (i): calcs/stage7ka_median.py "
              f"with the noise term of the model's selection ceiling at "
              f"1.4142 sigma, its value when the stored output was written, "
              f"in place of 2.0 (calcs/stage4qe_7ka_ceiling.py; correction "
              f"off), against its stored output apart from the printed run "
              f"time", ok_i, f"{len(tcs)} lines identical" if ok_i
              else E.first_diff(notime(tcs), notime(t7s)))
        k += 1
        a_, b_ = notime(t7s), notime(t7o)
        i101 = a_.index('== seed 101 ==')
        num = lambda l: [float(x) for x in re.findall(      # noqa: E731
            r"[+-]?\d+\.\d+", l)]
        skel = lambda l: re.sub(r"[+-]?\d+\.\d+", "#", l)   # noqa: E731
        DIF7 = [(31 if i < i101 else 101, x.split()[0], x, y)
                for i, (x, y) in enumerate(zip(a_, b_)) if x != y]
        want = [(31, 'newton'), (31, '==>'), (31, 'prof-simple'),
                (31, 'prof-BE'), (101, 'newton'), (101, '==>'),
                (101, 'prof-simple')]
        dls = [[v - u for u, v in zip(num(x), num(y))]
               for _, _, x, y in DIF7]
        ok_ii = (len(a_) == len(b_)
                 and [(s_, w) for s_, w, _, _ in DIF7] == want
                 and all(skel(x) == skel(y) for _, _, x, y in DIF7)
                 and all(abs(v) <= 0.001 + 1e-9 for dl in dls for v in dl)
                 and all((abs(dl[0] - 0.001) <= 1e-9
                          and abs(dl[-1] + 0.001) <= 1e-9
                          and all(abs(v) <= 1e-9 for v in dl[1:-1]))
                         if w == '==>' else
                         (all(v >= -1e-9 for v in dl)
                          and any(v > 1e-9 for v in dl))
                         for (_, w, _, _), dl in zip(DIF7, dls)))
        check(f"J{k} the forward median, step (ii): the script as it stands "
              f"(noise term 2.0 sigma), correction off (tag {OTAG}), "
              f"against its stored output: equal in every line but seven, "
              f"the lines at a fitted cell (Newton-best cell, its summary "
              f"line and the best cell of the simple family in both "
              f"realizations; the best cell of the occupation family in "
              f"realization 31); in these each ratio is equal or higher by "
              f"0.001 and the summary's excess lower by 0.001", ok_ii,
              f"{len(a_) - len(DIF7)} of {len(a_)} lines identical; the "
              f"other {len(DIF7)}: " + "; ".join(
                  f"realization {s_} {w} "
                  + "/".join(f"{v:+.3f}" for v in dl if abs(v) > 1e-9)
                  for (s_, w, _, _), dl in zip(DIF7, dls)))
        k += 1
        CHAIN = ok_i and ok_ii
        OFFOK['calcs/stage7ka_median.py'] = 'chain' if CHAIN else False
    for nm, st_, of_ in (('calcs/stage7l_step.py', tls, tlo),
                         ('calcs/stage11g_censusmatched.py', tgs, tgo)):
        if of_ is None:
            out(f"J{k} {nm} run again with the switch unset (tag {OTAG}): "
                f"NOT RUN OR NOT FINISHED; no check, its rows below wait")
        else:
            same = notime(of_) == notime(st_)
            OFFOK[nm] = same
            check(f"J{k} {nm} run again with the switch unset (tag {OTAG}, "
                  f"GPU), against its stored output apart from the printed "
                  f"dates and run times", same, f"{len(of_)} lines identical"
                  if same else E.first_diff(notime(of_), notime(st_)))
        k += 1

    def kept(st_, new, moved_rx):
        """lines of the run with the switch unset found again in the text of
        the corrected run of the same script on the same day; the lines not
        found must all be rows of cells that moved"""
        a = [l for l in notime(st_) if l and not l.startswith('done (')]
        b = set(notime(new))
        miss = [l for l in a if l not in b]
        return len(a), miss, all(re.match(moved_rx, l) for l in miss)

    mv7 = [(s, tag) for (s, tag) in c7['st']
           if (c7['on'][(s, tag)]['idx'], c7['on'][(s, tag)]['al'])
           != (c7['st'][(s, tag)]['idx'], c7['st'][(s, tag)]['al'])]
    mv11 = [k_ for k_ in c11['st']
            if c11['on'][k_]['idx'] != c11['st'][k_]['idx']]
    if t7q is not None and t7o is not None:
        n, miss, okm = kept(t7o, t7q, r"prof-(simple|BE) ")
        check(f"J{k} the corrected run of stage 7K-a (tag {QTAG}): every "
              f"line of the run with the switch unset is printed again "
              f"except the rows of the cells "
              f"that moved (the model side reads no pair velocity)",
              okm and len(miss) == len(mv7),
              f"{n - len(miss)} of {n} of its lines found again; not "
              f"found: {len(miss)} rows of the {len(mv7)} cells that moved")
    else:
        out(f"J{k} the corrected run of stage 7K-a: NOT RUN OR NOT "
            f"FINISHED; no check, its rows below wait")
    k += 1
    if tlq is not None and tlo is not None:
        n, miss, okm = kept(tlo, tlq, r"boost-(simple|BE) ")
        d7l = parse7l(tlq)
        rec = re.search(
            r"^P82 \| 244 \| step of the median velocity on that selection "
            r"\| [^|]+ \| ([\d.]+) \| ([\d.]+) \| ([\d.]+)-([\d.]+) -> "
            r"([\d.]+)-([\d.]+)", "\n".join(text_any(FMF)), re.M)
        okr = rec is not None and d7l['q'] is not None and d7l['q'] == (
            rec.group(2), rec.group(5), rec.group(6), '795', '148')
        check(f"J{k} the corrected run of stage 7L (tag {QTAG}): every "
              f"line of the run with the switch unset is printed again "
              f"except the rows of the cells "
              f"that moved; its data step on corrected velocities against "
              f"row P82 of {FMF}", okm and len(miss) == len(mv7) and okr,
              f"{n - len(miss)} of {n} of its lines found again; not "
              f"found: {len(miss)} rows of the {len(mv7)} cells that moved; "
              f"data step {d7l['q']} against the record "
              f"{rec.groups()[1:] if rec else None}")
    else:
        out(f"J{k} the corrected run of stage 7L: NOT RUN OR NOT FINISHED; "
            f"no check, its rows below wait")
    k += 1
    if tgq is not None and tgo is not None:
        n, miss, okm = kept(tgo, tgq, r"  (simple|BE)\s+(PROF|pinned) ")
        dg = parse11g(tgq)
        okq = dg['q0'] is not None and dg['q0'][:4] == ('8', '2', '37',
                                                        '23') \
            and dg['q0'][4] == 'the list agrees'
        check(f"J{k} the corrected run of stage 11G (tag {QTAG}): every "
              f"line of the run with the switch unset is printed again "
              f"except the rows of the cells "
              f"that moved; its counts on corrected velocities against the "
              f"model-free record (8 and 2 at 6 kAU and beyond, 37 and 23 "
              f"at all separations) and against data/ceiling_pairs_rot.csv",
              okm and len(miss) == len(mv11) and okq,
              f"{n - len(miss)} of {n} of its lines found again; not "
              f"found: {len(miss)} rows of the {len(mv11)} cells that "
              f"moved; counts {dg['q0']}")
    else:
        out(f"J{k} the corrected run of stage 11G: NOT RUN OR NOT "
            f"FINISHED; no check, its rows below wait")
    k += 1
    # the texts handed to the figure run carry the cells of the corrected
    # cubes (the figure script's own counter)
    used = [k_ for k_ in c11['st'] if k_[2] in ('pinned a=0.5 fc=0.1',
                                                'pinned a=0.5 fc=0.35')]
    hand = None
    if t7q is not None and tlq is not None:
        hand = C4._found(c7['on'], {k_: c11['on'][k_] for k_ in used},
                         "\n".join(t7q), "\n".join(tlq),
                         "\n".join(tgq if tgq is not None else tgs))
        check(f"J{k} the texts of the corrected runs carry the cells of the "
              f"corrected cubes (the counter of calcs/stage4qe_figures.py: "
              f"7K-a, 7L, 11G Newton-best, 11G rows at amplitude 0.5)",
              hand[:2] == (6, 6) and hand[2] == 2
              and (tgq is None or hand[3] == 8),
              f"{hand[0]} of 6, {hand[1]} of 6, {hand[2]} of 2, {hand[3]} "
              f"of 8" + ('' if tgq is not None else ' (11G: the stored '
                         'text, its corrected run is not there)'))
        k += 1

    # ============================================================ rows
    FA = lambda m, l, j: float(m['A_mean'][l][j])            # noqa: E731

    def amb(m, j):
        return {c: float(m['A_cell'][c][j]) - float(m['B_cell'][c][j])
                for c in RUNS}

    def f_top(m):
        return f"{sum(float(m['B_p30'][c]) > 0.5 for c in RUNS)} of 4"

    def f_share(m):
        p = [100 * float(m['B_p30'][c]) for c in RUNS]
        hi = [x for x in p if x > 50]
        lo = [x for x in p if x <= 50]
        s = (f"{prange(hi, 2, 1)}% in {len(hi)} of 4" if hi
             else "no cell above 50%")
        if lo:
            s += "; " + ", ".join(f"{hup(x, 2, 0)}%" for x in lo) + \
                 (" in the fourth" if len(lo) == 1 else " in the others")
        return s

    def f_cede(m):
        da, dd = amb(m, 0), amb(m, 1)
        fa = [np.mean([da[c] for c in RUNS if c[0] == l]) for l in FAMS]
        fd = [np.mean([dd[c] for c in RUNS if c[0] == l]) for l in FAMS]
        return (f"{prange(fd, 2, 0)} units and {prange(fa, 3, 1)} of the "
                f"amplitude (two-realization means)")

    def f_means(m):
        return (f"{FA(m, 'simple', 0):.2f} and {FA(m, 'BE', 0):.2f} at "
                f"{FA(m, 'simple', 1):.1f} and {FA(m, 'BE', 1):.1f}")

    def f_p29(m):
        cl = lambda l: (                                     # noqa: E731
            f"{m['A_cell'][(l, 31)][0]:.2f} and "
            f"{m['A_cell'][(l, 101)][0]:.2f} at "
            f"{m['A_cell'][(l, 31)][1]:+.1f} and "
            f"{m['A_cell'][(l, 101)][1]:+.1f}")
        return (f"{f_means(m)}; simple {cl('simple')}; occupation "
                f"{cl('BE')}")

    def f_pin(m):
        a = [float(m['C0.10'][c][0]) for c in RUNS]
        z = sum(m['C0.35'][c][0] == 0.0 for c in RUNS)
        return (f"{prange(a, 3, 2)}, to one decimal {prange(a, 3, 1)}; "
                f"zero at the face-value rate in {z} of 4")

    def f_p31(m):
        nk = [S12['node'](m, c, 'kw')[0] for c in RUNS]
        nfc = sum(abs(S12['node'](m, c, 'fcomp')[0] - 0.20) < 1e-9
                  for c in RUNS)
        nw = sum(abs(S12['node'](m, c, 'wr')[0] - 0.20) < 1e-9
                 for c in RUNS)
        return (f"value 1 in {sum(v == 1.0 for v in nk)} of 4 cells (per "
                f"cell " + ", ".join(f"{v:g}" for v in nk) + f"); companion "
                f"fraction 0.20 in {nfc} of 4; near-parabolic weight 0.20 "
                f"in {nw} of 4")

    def f_span(m):
        return hup(max(m['A_span'].values()), 3, 3)

    def f_p33(m):
        z = sum(m['C0.35'][c][0] == 0.0 for c in RUNS)
        return (prange([float(m['C0.10'][c][0]) for c in RUNS], 3, 2)
                + " at " + prange([float(m['C0.10'][c][1]) for c in RUNS],
                                  2, 0)
                + f"; exactly zero at 0.35 in {z} of 4")

    def f_cost(m):
        return (prange([m['PROF6'][c][1] for c in RUNS], 2, 0)
                + " at 0.10; "
                + prange([m['PROF6'][c][3] for c in RUNS], 2, 0)
                + " at 0.35")

    def f_p35(m):
        nq = sum(abs(S12['node'](m, c, 'sq')[0] - 0.1) < 1e-9 for c in RUNS)
        return (prange([float(m['A_psq'][l]) for l in FAMS], 3, 2)
                + f"; width node 0.1 in {nq} of 4")

    def f_class(m):
        cls = ('ambiguous' if m['A_class'].startswith('AMBIGUOUS-CARRIED')
               else m['A_class'])
        amp = all(FA(m, l, 0) >= S12['THR_A'] for l in FAMS)
        lik = all(FA(m, l, 1) < S12['THR_DN'] for l in FAMS)
        return (f"{cls} (amplitude condition "
                f"{'met' if amp else 'NOT met'}, likelihood condition "
                f"{'not met' if lik else 'MET'})")

    def f_ext(m):
        a = [float(m['B_cell'][c][0]) for c in RUNS]
        d = [float(m['B_cell'][c][1]) for c in RUNS]
        z = [cn(c) for c in RUNS if m['B_cell'][c][0] == 0.0]
        return (f"{prange(a, 3, 2)} at "
                f"{prange(d, 2, 1, sep=' to ', sign=True)}; exactly zero: "
                f"{', '.join(z) if z else 'no cell'}")

    def f_ext57(m):
        return (prange([float(m['B_cell'][c][0]) for c in RUNS], 3, 2)
                + "; " + prange([float(m['B_cell'][c][1]) for c in RUNS],
                                2, 1, sep=' to ', sign=True))

    def crossing(m):
        return [c for c in RUNS if m['D_cell'][c][0] >= S12['THR_A']
                and m['D_cell'][c][1] >= S12['THR_DN']]

    def f_env55(m, sep='; '):
        return (prange([float(m['D_cell'][c][0]) for c in RUNS], 3, 2)
                + sep + prange([float(m['D_cell'][c][1]) for c in RUNS],
                               2, 0, sep=' to ', sign=True))

    def f_p38(m):
        cr = crossing(m)
        return (f_env55(m, ' at ') + "; cells meeting both conditions: "
                + (', '.join(cn(c) for c in cr) if cr else 'none'))

    def f_p56(m):
        return (f"{FA(m, 'simple', 0):.2f} / {FA(m, 'BE', 0):.2f}; "
                f"{FA(m, 'simple', 1):+.1f} / {FA(m, 'BE', 1):+.1f}")

    def f_p58(m):
        return (f"0.00 in {sum(m['C0.35'][c][0] == 0.0 for c in RUNS)} of "
                f"4 cells")

    def f_p59(m):
        return (prange([float(m['C0.10'][c][0]) for c in RUNS], 3, 2)
                + "; " + prange([float(m['C0.10'][c][1]) for c in RUNS],
                                2, 0, sep=' to ', sign=True))

    def f_p65(m):
        return (f"pinned at 0.10: "
                + prange([float(m['C0.10'][c][0]) for c in RUNS], 3, 2)
                + " at " + prange([float(m['C0.10'][c][1]) for c in RUNS],
                                  2, 0, sep=' to ', sign=True)
                + "; at the fitted 0.20: "
                + prange([float(m['C0.20'][c][0]) for c in RUNS], 3, 2)
                + f"; at 0.35: zero in "
                f"{sum(m['C0.35'][c][0] == 0.0 for c in RUNS)} of 4")

    def f_p90(m):
        return (f"{FA(m, 'simple', 0):.2f} and {FA(m, 'BE', 0):.2f}; "
                + prange([float(m['B_cell'][c][0]) for c in RUNS], 3, 1)
                + " on the extended grid; classification "
                + ('ambiguous' if m['A_class'].startswith(
                    'AMBIGUOUS-CARRIED') else m['A_class']))

    def scat(m):
        return [abs(float(m['A_cell'][(l, 31)][0])
                    - float(m['A_cell'][(l, 101)][0])) for l in FAMS]

    def f_p30(p):
        mo, mn = p
        sh = {c: float(mn['A_cell'][c][0]) - float(mo['A_cell'][c][0])
              for c in RUNS}
        shb = {c: float(mn['B_cell'][c][0]) - float(mo['B_cell'][c][0])
               for c in RUNS}
        so, sn = scat(mo), scat(mn)
        return (
            f"mean shifts {FA(mn, 'simple', 0) - FA(mo, 'simple', 0):+.3f} "
            f"(simple), {FA(mn, 'BE', 0) - FA(mo, 'BE', 0):+.3f} "
            f"(occupation); top of the extended-grid range "
            f"{hup(max(float(mo['B_cell'][c][0]) for c in RUNS), 3, 2)} to "
            f"{hup(max(float(mn['B_cell'][c][0]) for c in RUNS), 3, 2)}; "
            f"five-node cells " + ", ".join(f"{sh[c]:+.3f}" for c in RUNS)
            + f"; extended-grid cells simple 101 "
            f"{shb[('simple', 101)]:+.3f}, occupation 31 "
            f"{shb[('BE', 31)]:+.3f}; scatter between realizations "
            f"{hup(so[0], 3, 2)} and {hup(so[1], 3, 2)} (older rule), "
            f"{hup(sn[0], 3, 2)} and {hup(sn[1], 3, 2)} (leakage curve); "
            f"occupation mean margin {FA(mo, 'BE', 1):+.1f} to "
            f"{FA(mn, 'BE', 1):+.1f}; top of the extended-grid margin "
            f"{hup(max(float(mo['B_cell'][c][1]) for c in RUNS), 2, 1, True)}"
            f" to "
            f"{hup(max(float(mn['B_cell'][c][1]) for c in RUNS), 2, 1, True)}")

    def f_ratio(p):
        mo, mn = p
        v = [mn[key][c][j] / mo[key][c][j] for key in ('PROF6', 'PROF5')
             for j in (1, 3) for c in RUNS]
        return prange(v, 2, 2, sep=' to ')

    def f_p95(p):
        mo, mn = p
        cr = crossing(mn)
        fm = [float(np.mean([mn['D_cell'][c][1] for c in RUNS
                             if c[0] == l])) for l in FAMS]
        dlo = min(float(mn['D_cell'][c][0]) for c in RUNS) \
            - min(float(mo['D_cell'][c][0]) for c in RUNS)
        return "; ".join([
            f"amplitudes {FA(mo, 'simple', 0):.2f} and "
            f"{FA(mo, 'BE', 0):.2f} to {FA(mn, 'simple', 0):.2f} and "
            f"{FA(mn, 'BE', 0):.2f} (margins {FA(mo, 'simple', 1):+.1f} and "
            f"{FA(mo, 'BE', 1):+.1f} to {FA(mn, 'simple', 1):+.1f} and "
            f"{FA(mn, 'BE', 1):+.1f})",
            "extended grid " + f_ext57(mo).split(';')[0] + " to "
            + f_ext57(mn).split(';')[0],
            "envelope " + f_env55(mo).split(';')[0] + " to "
            + f_env55(mn).split(';')[0] + f", lower end moved by "
            f"{dlo:+.3f}",
            "pinned at 0.10 " + f_p59(mo).split(';')[0] + " to "
            + f_p59(mn).split(';')[0],
            "envelope cells meeting both conditions under the leakage "
            "curve: " + (", ".join(
                f"{cn(c)} {hup(mn['D_cell'][c][0], 3, 2)} at "
                f"{hup(mn['D_cell'][c][1], 2, 1, True)}" for c in cr)
                if cr else "none"),
            f"envelope means under the leakage curve "
            f"{hup(fm[0], 6, 1, True)} and {hup(fm[1], 6, 1, True)}",
            f"pin costs over their older-rule values {f_ratio(p)}",
            "pin costs " + f_cost(mo).replace(' at 0.10; ', ' and ').replace(
                ' at 0.35', '') + " (older), " + f_cost(mn).replace(
                ' at 0.10; ', ' and ').replace(' at 0.35', '')
            + " (leakage)",
            f"anchor scan {f_span(mo)} (older), {f_span(mn)} (leakage)",
            "edge share " + f_share(mn).split(' in ')[0] + " against "
            + f_share(mo).split(' in ')[0]])

    ROWS = []

    def row(pid, line, printed, fn, pair, note=''):
        CUR[0] = (pid, 'off')
        rep = fn(pair[0])
        CUR[0] = (pid, 'corrected')
        cor = fn(pair[1])
        CUR[0] = None
        ROWS.append(dict(id=pid, line=line, printed=printed, rep=rep,
                         cor=cor, note=note, ok=(rep == printed)))

    def wait(pid, line, printed, why):
        ROWS.append(dict(id=pid, line=line, printed=printed, rep=None,
                         cor=None, note=why, ok=None))

    MX = (m_off, m_on)
    PX = ((m_off, mk_off), (m_on, mk_on))
    sky_note = ("the sky side of the comparison with the injections (0-31% "
                "at the edge in the mock skies, which are model runs under "
                "the older rule and are not rerun)")
    row('P05', 'L11', '0.52-0.59', lambda m: (
        f"{FA(m, 'simple', 0):.2f}-{FA(m, 'BE', 0):.2f}"), MX,
        'abstract: the two family means of the five-node read, older rule')
    row('P06', 'L11', '0.70-0.91, to one decimal 0.7-0.9; zero at the '
        'face-value rate in 4 of 4', f_pin, MX,
        'abstract; the older-rule side of "0.7-0.9" and of the zero')
    row('P09', 'L11', '3 of 4', f_top, MX, 'abstract: ' + sky_note
        + '; shares as P23')
    row('P11', 'L21', '0.70-0.91, to one decimal 0.7-0.9; zero at the '
        'face-value rate in 4 of 4', f_pin, MX, 'as P06')
    row('P16', 'L65', '3 of 4', f_top, MX, 'Table 2, older-rule side: '
        'cells with more than half of the posterior on the top noise node')
    row('P23', 'L93', '98.6-99.8% in 3 of 4; 5% in the fourth', f_share, MX,
        sky_note)
    row('P24', 'L99', '5-7 units and 0.2-0.3 of the amplitude '
        '(two-realization means); 98.6-99.8% in 3 of 4',
        lambda m: f"{f_cede(m)}; {f_share(m).split(';')[0]}", MX,
        'what the extension of the noise grid gives up, and the edge share')
    row('X02', 'L99', '3 of 4', f_top, MX, '"a contrast the sky saturates '
        'and no injection matches": ' + sky_note)
    row('P29', 'L131', '0.52 and 0.59 at 8.0 and 8.8; simple 0.44 and 0.60 '
        'at +3.6 and +12.5; occupation 0.49 and 0.70 at +6.4 and +11.2',
        f_p29, MX, 'the five-node read under the older rule: family means, '
        'then realizations 31 and 101')
    row('P30', 'L135', 'mean shifts +0.121 (simple), +0.087 (occupation); '
        'top of the extended-grid range 0.51 to 0.64; five-node cells '
        '+0.154, +0.089, +0.238, -0.065; extended-grid cells simple 101 '
        '+0.200, occupation 31 +0.288; scatter between realizations 0.16 '
        'and 0.21 (older rule), 0.10 and 0.10 (leakage curve); occupation '
        'mean margin +8.8 to +8.7; top of the extended-grid margin +7.7 to '
        '+6.7', f_p30, PX, 'leakage curve minus older rule, both sides on '
        'the same velocities; the paper describes the registered run of '
        '2026-12-02 (five-node cells in the order simple 31, simple 101, '
        'occupation 31, occupation 101)')
    row('P31', 'L137', 'value 1 in 4 of 4 cells (per cell 1, 1, 1, 1); '
        'companion fraction 0.20 in 4 of 4; near-parabolic weight 0.20 in '
        '4 of 4', f_p31, MX, 'older rule: the node with the largest '
        'posterior of the wobble scale factor, of the companion fraction '
        'and of the near-parabolic weight')
    row('P32', 'L139', '0.013', f_span, MX, 'older rule: largest change of '
        'a two-realization mean over the scan of the prior anchor')
    row('P33', 'L139', '0.70-0.91 at 27-32; exactly zero at 0.35 in 4 of 4',
        f_p33, MX, 'older rule: pinned at 0.10; pinned at 0.35')
    row('P34', 'L139', '16-24 at 0.10; 31-37 at 0.35', f_cost, MX,
        'older rule: kinematics cost of the pins, extended noise grid')
    row('P35', 'L139', '0.90-0.98; width node 0.1 in 4 of 4', f_p35, MX,
        'older rule: posterior probability of a width above zero (family '
        'means); node with the largest posterior')
    row('P36', 'L139', 'ambiguous (amplitude condition met, likelihood '
        'condition not met)', f_class, MX, "older rule: the reader's own "
        "classification on the two-realization means; it gives none when "
        "the two realizations of a family differ by more than 0.25")
    row('P37', 'L139', '0.00-0.51 at +0.0 to +7.7; exactly zero: simple 31',
        f_ext, MX, 'older rule: extended noise grid')
    row('P38', 'L139', '0.54-0.80 at +12 to +21; cells meeting both '
        'conditions: none', f_p38, MX, 'older rule: physical envelope; '
        'conditions = amplitude at least 0.5 and lnL at least +25')
    row('P55', 'L170', '0.54-0.80; +12 to +21', f_env55, MX,
        'Table 4, row 1, bracket')
    row('P56', 'L171', '0.52 / 0.59; +8.0 / +8.8', f_p56, MX,
        'Table 4, row 2, bracket')
    row('P57', 'L172', '0.00-0.51; +0.0 to +7.7', f_ext57, MX,
        'Table 4, row 3, bracket')
    row('P58', 'L173', '0.00 in 4 of 4 cells', f_p58, MX,
        'Table 4, row 4: "both rules", the older-rule side')
    row('P59', 'L174', '0.70-0.91; +27 to +32', f_p59, MX,
        'Table 4, row 5, bracket')
    row('P65b', 'L182-186', 'pinned at 0.10: 0.70-0.91 at +27 to +32; at '
        'the fitted 0.20: 0.00-0.51; at 0.35: zero in 4 of 4', f_p65, MX,
        'Figure 3, panel (b), drawn from the older-rule fits (the label '
        'inside prints the lnL range at 0.10; the figure is not redrawn '
        'here)')
    row('P83', 'L250', '98.6-99.8% in 3 of 4',
        lambda m: f_share(m).split(';')[0], MX, sky_note)
    row('P87', 'L280', '3 of 4', f_top, MX, 'conclusion 1: ' + sky_note)
    row('P90', 'L284', '0.52 and 0.59; 0.0-0.5 on the extended grid; '
        'classification ambiguous', f_p90, MX, 'conclusion 5, the '
        'older-rule numbers')
    row('P95', 'L310', 'amplitudes 0.52 and 0.59 to 0.64 and 0.68 (margins '
        '+8.0 and +8.8 to +10.0 and +8.7); extended grid 0.00-0.51 to '
        '0.00-0.64; envelope 0.54-0.80 to 0.65-0.78, lower end moved by '
        '+0.109; pinned at 0.10 0.70-0.91 to 0.71-0.92; envelope cells '
        'meeting both conditions under the leakage curve: simple 101 0.66 '
        'at +25.7; envelope means under the leakage curve +21.3 and +20.7; '
        'pin costs over their older-rule values 0.77 to 1.07; pin costs '
        '16-24 and 31-37 (older), 17-24 and 28-35 (leakage); anchor scan '
        '0.013 (older), 0.003 (leakage); edge share 98.6-99.7% against '
        '98.6-99.8%', f_p95, PX, 'Appendix A, correction 25: the entry '
        'describes the registered run of 2026-12-02; here both rules on '
        'the same velocities')

    # Section 7
    j_off, j_on = jg_rows(g7o), jg_rows(g7n)
    JX = (j_off, j_on)
    row('P71', 'L196', 'velocity-only 0.60-0.66 against joint 0.64-0.71',
        f_p71, JX, 'width-free configuration, family means, older rule; '
        'the pair under the window of before correction 22 is an archived '
        'fit and is not repeated')
    row('P72', 'L200-204', 'joint 0.50, 0.78, 0.63, 0.78; velocity-only '
        '0.57, 0.64, 0.64, 0.67', f_p72, JX, 'Figure 4, right pair, per '
        'cell (simple 31, simple 101, occupation 31, occupation 101); the '
        'figure is not redrawn here')
    row('P89', 'L283', 'family means of the two channels differ by 0.03 and '
        '0.05; the reader\'s own label: ABSORBER-LEVEL SEPARATION (M4 only)',
        f_p89, JX, 'conclusion 4, "the two channels agree"')

    # the meter
    row('P21', 'L91', '1.4 and 1.7 sigma at the formal-errors truth; '
        '0.9-1.8 sigma across the ladder', f_p21, (ms, mq),
        'the withdrawn narrow-bin meter of August 2026, with the integrator '
        'of that time; contrast statistic of the cleanest quartile')
    row('P26b', 'L101-105', 'realization 31: 2.21, 2.17, 2.26, 2.12; '
        'realization 101: 2.13, 2.27, 2.25, 2.30', f_p26,
        (efpm(t9s), efpm(t9q)), 'Figure 2, panel (b): E[f_pm] per quartile '
        'Q1 to Q4; the caption\'s "about 1-2 sigma" is the range of P21; '
        'the figure is not redrawn here')

    # the removed pairs
    def f_c(i):
        a = [PR[('anticook', l, s)][i][1] for l, s in RUNS]
        d = [PR[('anticook', l, s)][i][2] for l, s in RUNS]
        return f"{prange(a, 2, 1)} at {prange(d, 1, 0)}"
    row('P82c', 'L244', '0.4-0.8 at 3-14', f_c, (0, 1), 'profiled '
        'amplitudes of the pairs removed by the Cookson selection, older '
        'rule (the same 12,877 pairs before and after)')

    # the model side
    if t7o is not None and t7q is not None and tcs is not None:
        d7c, d7o, d7q = parse7ka(tcs), parse7ka(t7o), parse7ka(t7q)
        d3 = float(f"{d7q['rot']:.3f}")

        def row3(pid, line, printed, fn, note, args=None):
            """a row of the forward median: as printed | the script at the
            earlier ceiling (must give the print) | the present model,
            correction off | the present model, corrected"""
            ac, ao, aq = args or (d7c['data'], d7o['data'], d3)
            CUR[0] = (pid, 'off')
            rep, mid = fn(d7c, ac), fn(d7o, ao)
            CUR[0] = (pid, 'corrected')
            cor = fn(d7q, aq)
            CUR[0] = None
            ROWS.append(dict(id=pid, line=line, printed=printed, rep=rep,
                             mid=mid, cor=cor, note=note,
                             ok=(rep == printed) and bool(CHAIN)))

        unr = ("unrounded values of the corrected run (data ratio "
               f"{d7q['rot']:.4f}): model "
               + " and ".join(f"{d7q[s]['q'][1]:.6f} / {d7q[s]['q'][2]:.6f}"
                              for s in SEEDS) + ", control "
               + " and ".join(f"{d7q[s]['q'][3]:.6f}" for s in SEEDS)
               + ", share " + " and ".join(f"{d7q[s]['q'][6]:.1f}"
                                           for s in SEEDS)
               + "%, excess after the allowance "
               + " and ".join(f"{d7q[s]['q'][5]:+.4f}" for s in SEEDS)
               + ", at face value "
               + " and ".join(f"{d7q[s]['q'][4]:+.4f}" for s in SEEDS))
        row3('P70', 'L192', 'model 1.006-1.015 before the reweighting and '
             '1.009-1.019 after it; scale-free control 0.975-0.980; share '
             'covered 12-24%; excess after the allowance +0.042 to +0.046; '
             'at face value +0.059 to +0.069; best cells with an amplitude '
             'above zero: 3 of 4, model 1.077-1.084 at amplitude 0.5',
             f_p70, f"calcs/stage7ka_median.py; data ratio "
             f"{d7o['data']:.3f} and {d3:.3f} (three decimals, as the "
             f"stage's own line prints it); {unr}")
        row3('P70b', 'L192', '3 of 4 best cells have an amplitude above '
             'zero: occupation 31 at amplitude 0.5: 1.077; simple 101 at '
             'amplitude 0.5: 1.084; occupation 101 at amplitude 0.5: 1.081; '
             'data ratio 1.078', f_boost, '"the boosted configurations '
             'reproduce the statistic": the model ratio (reweighted) at the '
             'best cell of each fit that has an amplitude above zero, '
             'beside the data ratio',
             args=(f"{d7c['data']:.3f}", f"{d7o['data']:.3f}",
                   f"{d7q['rot']:.4f}"))
        row3('P91', 'L285', 'excess after the allowance +0.042 to +0.046; '
             'at face value +0.059 to +0.069', f_p91, 'conclusion 6; as P70')
        row3('P07', 'L11', '+0.059 to +0.069', f_face,
             'abstract, "a model-light median excess": the sentence prints '
             'no number; the excess at reweighted face value behind it')
        row3('P12', 'L21', '+0.059 to +0.069', f_face, 'as P07')
    else:
        for pid, ln in (('P70', 'L192'), ('P91', 'L285'), ('P07', 'L11'),
                        ('P12', 'L21')):
            wait(pid, ln, '(model side of the median ratio)', 'the runs of '
                 'calcs/stage7ka_median.py are not there')
    if tlo is not None and tlq is not None:
        row('P82m', 'L244', 'best cells with an amplitude above zero (3 of '
            '4, amplitude 0.5): step 1.08; Newtonian cell 1.01; zero point '
            '1.00', f_p82m, (parse7l(tlo), parse7l(tlq)),
            f'the predicted steps on the Cookson selection; '
            f'calcs/stage7l_step.py, tag {OTAG} against tag {QTAG}')
    else:
        wait('P82m', 'L244', 'step 1.08; 1.01; 1.00', 'the runs of '
             'calcs/stage7l_step.py are not there')
    if tgo is not None and tgq is not None:
        g_o, g_q = parse11g(tgo), parse11g(tgq)
        GX = (g_o, g_q)
        nt = (f"calcs/stage11g_censusmatched.py, tag {OTAG} against tag "
              f"{QTAG}: the model expectations")
        row('P75', 'L218', 'band 4.2-4.3 and overshoot 3.4-3.5 expected; '
            '20-50 kAU bin 0.7; at companion fraction 0.10 2.7-3.0; at 0.35 '
            '6.6-6.7; amplitudes 0.5 and 1 at 0.10 4.0-5.9', f_p75, GX,
            nt + '. They are the same before and after (the cells did not '
            'move); where the corrected column differs from the print it is '
            'by rounding alone (section ROUNDING)')
        row('P76', 'L220', '29.3-30.6 band and 19.3-20.1 overshoot', f_p76,
            GX, 'expectation at all separations; ' + nt + '. The same '
            'before and after; a different last digit is rounding alone '
            '(section ROUNDING)')
        ROWS.append(dict(
            id='P75p', line='L218', printed='0.027-0.033',
            rep=prange([g_o[s]['pe'] for s in SEEDS], 4, 3),
            cor=prange([float(g_q[s]['q'][4]) for s in SEEDS], 4, 3),
            note='probability of the observed band count or more at the '
            'landed expectation: nine before, eight after (the corrected '
            'value is printed by the run itself, lines 4QE); sites P08, '
            'P13, P78, P91, P94', ok=None))
        ROWS[-1]['ok'] = ROWS[-1]['rep'] == ROWS[-1]['printed']
    else:
        wait('P75', 'L218', 'band 4.2-4.3 and overshoot 3.4-3.5 expected '
             '(and the other expectations of the paragraph)', 'the runs of '
             'calcs/stage11g_censusmatched.py are not there; the '
             'Newton-best cell did not move (section CELLS), so the stored '
             'expectations at that cell stand')
        wait('P76', 'L220', '29.3-30.6 band and 19.3-20.1 overshoot',
             'as P75')

    nrep = sum(r['ok'] is True for r in ROWS)
    nrow = sum(r['ok'] is not None for r in ROWS)
    check(f"J{k} rows whose printed value is reproduced with the "
          f"correction off, in the paper's rounding (the five rows of the "
          f"forward median, P70, P70b, P91, P07, P12, through the chain of "
          f"the checks J16 and J17: the script at the earlier ceiling gives "
          f"the print, and the present model differs from it as J17 says)",
          nrep == nrow,
          f"{nrep} of {nrow}" + ('' if nrep == nrow else
                                 '; not reproduced: ' + ', '.join(
                                     r['id'] for r in ROWS
                                     if r['ok'] is False)))
    k += 1

    out("\nROWS (ID | line in the paper | as printed, in plain characters | "
        "reproduced with the correction off | corrected |")
    out("does a printed digit or count change | what the row is)")
    for r in ROWS:
        if r['ok'] is None:
            out(f"{r['id']} | {r['line']} | printed: {r['printed']} | NOT "
                f"DONE: {r['note']}")
            continue
        if 'mid' in r:
            out(f"{r['id']} | {r['line']} | printed: {r['printed']} | at "
                f"the earlier ceiling (1.4142 sigma), correction off: "
                f"{r['rep']} "
                f"[{'reproduced' if r['rep'] == r['printed'] else 'NOT REPRODUCED'}]"
                f" | present model (2.0 sigma), correction off: {r['mid']} "
                f"| corrected (present model): "
                f"{r['cor'] if r['ok'] else 'WITHHELD (the chain of checks J16 and J17 does not hold)'}"
                f" | {'CHANGES' if r['ok'] and r['cor'] != r['printed'] else 'same' if r['ok'] else '-'}"
                + (f" | {r['note']}" if r['note'] else ''))
            continue
        out(f"{r['id']} | {r['line']} | printed: {r['printed']} | switch "
            f"off: {r['rep']} "
            f"[{'reproduced' if r['ok'] else 'NOT REPRODUCED'}] | "
            f"corrected: "
            f"{r['cor'] if r['ok'] else 'WITHHELD (the printed value is not reproduced)'}"
            f" | {'CHANGES' if r['ok'] and r['cor'] != r['rep'] else 'same' if r['ok'] else '-'}"
            + (f" | {r['note']}" if r['note'] else ''))

    out("\nROUNDING. Values with the correction off are given by the route "
        "of the paper (the stored output's digits rounded half up), so")
    out("that they can be set against the print. Corrected values are the "
        "unrounded value rounded once. Where the two differ:")
    fl = sorted(set(ROUND_FLAGS))
    for pid, x, two, direct in fl:
        out(f"  {pid}: {x:.6f} is given as {direct}; by the route of the "
            f"paper it would read {two}")
    if not fl:
        out("  none")
    out("Rows P75 and P76 follow the paper's other route: the stored "
        "two-decimal expectation printed to one decimal as the machine "
        "rounds it (4.05 reads 4.0, 20.15 reads 20.1), except where the "
        "corrected run prints an expectation with four decimals (the two "
        "expectations of the landed cell, at 6 kAU and beyond and at all "
        "separations): those are rounded once and are listed above when "
        "the digit differs from the print. The expectations themselves are "
        "unchanged. Ends that the half-up route would print otherwise:")
    for (pid, st), x, got, alt in sorted(set(DR_FLAGS)):
        out(f"  {pid} ({st}): {x:.2f} is printed {got} here; half up it "
            f"would be {alt}")
    if not DR_FLAGS:
        out("  none")

    # ========================================================== the cells
    out("\nCELLS OF THE MODEL SIDE (grid cell with the largest value of the "
        "cube plus the priors, by the lines of")
    out("calcs/stage7ka_median.py and calcs/stage11g_censusmatched.py; "
        "stored cubes -> cubes on corrected velocities)")
    for s in SEEDS:
        for lab, src in (('simple', c7), ('BE', cz)):
            o = (c7['st'] if lab == 'simple' else cz['off'])[(s, 'newton')]
            n = src['on'][(s, 'newton')]
            out(f"  best cell at zero amplitude, realization {s}, family "
                f"{FAMNAME[lab]}: {E.cell7ka_line('', o).strip()} -> "
                f"{E.cell7ka_line('', n).strip()} | "
                f"{'not moved' if o['idx'] == n['idx'] else 'MOVED'}")
    newton_same = all(
        c7['on'][(s, 'newton')]['idx'] == c7['st'][(s, 'newton')]['idx']
        and cz['on'][(s, 'newton')]['idx'] == cz['off'][(s, 'newton')]['idx']
        for s in SEEDS)
    for s in SEEDS:
        for tag in ('prof-simple', 'prof-BE'):
            o, n = c7['st'][(s, tag)], c7['on'][(s, tag)]
            out(f"  best cell at any amplitude, realization {s}, family "
                f"{FAMNAME[tag[5:]]}: {E.cell7ka_line('', o).strip()} -> "
                f"{E.cell7ka_line('', n).strip()} | "
                f"{'not moved' if (s, tag) not in mv7 else 'MOVED'}")
    for k_ in c11['st']:
        if k_[2] == 'PROF':
            continue
        o, n = c11['st'][k_], c11['on'][k_]
        out(f"  stage 11G, realization {k_[0]}: {' '.join(o['line'].split())}"
            f" -> {' '.join(n['line'].split())} | "
            f"{'not moved' if k_ not in mv11 else 'MOVED'}")
    n35 = sum(1 for k_ in mv11 if k_[2].endswith('fc=0.35'))
    n10 = sum(1 for k_ in mv11 if k_[2].endswith('fc=0.1'))
    out(f"VERDICT ON THE CELLS: the best cell at zero amplitude (the "
        f"Newton-best cell) "
        f"{'DID NOT MOVE' if newton_same else 'MOVED'} in any realization "
        f"or family. Of the four best cells at any amplitude "
        f"{sum(1 for x in mv7 if x[1] != 'newton')} moved. Of the 16 cells "
        f"of stage 11G with the amplitude and the companion fraction "
        f"pinned, {n10} of 8 moved at the fraction 0.10 and {n35} of 8 at "
        f"0.35.")
    def offword(nm):
        return {True: 'reproduced', False: 'NOT REPRODUCED',
                None: 'not run', 'chain': 'reproduced through the two '
                'steps of the checks J16 and J17 (next section)'}[
                    OFFOK.get(nm)]
    out("What follows for the model side. The model side reads no pair "
        "velocity: the corrected run of each script prints every line of "
        "its run with the switch unset again, except the rows of cells "
        "that moved (checks above). So the correction changes no value "
        "that is evaluated at the Newton-best cell: the model ratio of "
        "medians and its controls, the expected band and overshoot pairs, "
        "the companion ladder at the landed noise, the Newtonian step. Of "
        "the values the paper prints at boosted cells, the census "
        "expectations at amplitudes 0.5 and 1 with the companion fraction "
        "0.10 sit at cells that did not move; the median ratio and the "
        "step 'at the boosted configurations' were taken at the best cells "
        "of three of the four fits, of which one now lies at zero "
        "amplitude and the other two moved, so those are evaluated again "
        "(rows P70 and P82m).")
    out("Whether today's code gives the stored outputs again with the "
        "switch unset is a separate matter: calcs/stage7ka_median.py "
        f"{offword('calcs/stage7ka_median.py')}, calcs/stage7l_step.py "
        f"{offword('calcs/stage7l_step.py')}, "
        "calcs/stage11g_censusmatched.py "
        f"{offword('calcs/stage11g_censusmatched.py')}.")
    if CHAIN is not None:
        out("\nTHE FORWARD MEDIAN: THE STORED OUTPUT AND THE PRESENT MODEL "
            "(rows P70, P70b, P91, P07, P12)")
        out("The cause in one sentence: " + F7KA + " was written on "
            "2026-10-11 when the noise term of the model's selection "
            "ceiling was 1.4142 sigma, the term has been 2.0 sigma since "
            "that evening, and the output was not made again.")
        out("That the fits of the paper belong to 2.0: the refits of this "
            "stage, made with the fitter as it stands (2.0), give the "
            "stored older-rule cubes again in every bit (checks J01 to "
            "J03). The stored text of stage 11G (" + F11G + ", line "
            "'co-read') records the same change for a sibling output of "
            "that afternoon.")
        out("The chain: (i) with 1.4142 put back, correction off, the "
            "script gives the stored output in every line (check J16), so "
            "the numbers of the paper are reproduced; (ii) the script as it "
            "stands, correction off, differs from it in seven lines by "
            "0.001 (check J17); (iii) the script as it stands at the cells "
            "of the corrected fits, set against the corrected data ratio, "
            "is the result. The rows give all three.")
        out("the seven lines, stored -> present model with the correction "
            "off:")
        for _, _, x, y in DIF7:
            out(f"  {x.strip()}  ->  {y.strip()}")

    # ============================================================ not done
    out("\nNOT DONE HERE, AND WHY")
    out("  P20, X05 (Figure 1): the model curves are drawn by the figure "
        "run (calcs/stage4qe_figures.py --gpu). The cell at which they are "
        "drawn is the Newton-best cell of realization 31, simple family: "
        + E.cell7ka_line('', c7['on'][(31, 'newton')]).strip()
        + (" (not moved), so the curves read no changed input."
           if newton_same else " (MOVED)."))
    out("  P77 (search of archives for the stars of the band pairs): needs "
        "the network; not part of this stage.")
    out("  P08, P13, P78, P79, P84, P94: no number of their own on the "
        "model side; they inherit the expectations of P75 (which stand, "
        "the cell did not move), the probabilities of row P75p, and the "
        "model points of P70 and P82m. Their observed counts are in "
        f"{FMF}.")
    out("  P25, P27, P15, P18, P39, P80, P81 (the fits of July and August "
        "2026 under earlier model generations) and the left pair of Figure "
        "4 (window of before correction 22): no fitter was prepared for "
        "them; not repeated.")
    out("  The mock skies (0-31% at the noise edge; the injection and "
        "recovery tests): model runs under the older rule; they read no "
        "pair velocity of the real sky and were not rerun.")
    if tgq is None:
        out("  Stage 11G on the cells of the corrected cubes: its run is "
            "not finished (see the checks). Figure 5 draws its rows at "
            f"amplitude 0.5; {sum(1 for k_ in mv11 if k_ in used)} of "
            f"those 8 cells moved.")
    out("  The figures are not redrawn here. Texts for the figure run: "
        f"P1F_7KA={F7KA.replace('.txt', f'_{QTAG}.txt')} "
        f"P1F_7L={F7L.replace('.txt', f'_{QTAG}.txt')} "
        f"P1F_11G={F11G.replace('.txt', f'_{QTAG}.txt')}"
        + ('' if hand is None else
           f" (cells of the corrected cubes found in them: {hand[0]} of 6, "
           f"{hand[1]} of 6, {hand[2]} of 2, {hand[3]} of 8)"))

    # ============================================================== detail
    def cellmap(m, key, j):
        return {c: float(m[key][c][j]) for c in RUNS}

    def D(key, title, kk, j, nd, sign=False):
        E.detail(key, title, cellmap(m_off, kk, j), cellmap(m_on, kk, j),
                 nd, sign)

    D('G01', 'five-node read, amplitude', 'A_cell', 0, 3)
    D('G02', 'five-node read, lnL over Newton', 'A_cell', 1, 2, True)
    D('G03', 'extended noise grid, amplitude', 'B_cell', 0, 3)
    D('G04', 'extended noise grid, lnL over Newton', 'B_cell', 1, 2, True)
    E.detail('G05', 'extended noise grid, posterior share of the top noise '
             'node 3.0', {c: float(m_off['B_p30'][c]) for c in RUNS},
             {c: float(m_on['B_p30'][c]) for c in RUNS}, 4)
    D('G06', 'physical envelope, amplitude', 'D_cell', 0, 3)
    D('G07', 'physical envelope, lnL over Newton', 'D_cell', 1, 2, True)
    D('G08', 'pinned at 0.10, amplitude', 'C0.10', 0, 3)
    D('G09', 'pinned at 0.10, lnL over Newton', 'C0.10', 1, 2, True)
    D('G10', 'kinematics cost of the pin at 0.10, six-node noise grid',
      'PROF6', 1, 2)
    D('G11', 'kinematics cost of the pin at 0.35, six-node noise grid',
      'PROF6', 3, 2)
    D('G12', 'kinematics cost of the pin at 0.10, five-node noise grid',
      'PROF5', 1, 2)
    D('G13', 'kinematics cost of the pin at 0.35, five-node noise grid',
      'PROF5', 3, 2)
    E.detail('G14', 'wobble scale factor, posterior on the value 1',
             {c: float(m_off['A_post'][c]['kw'][1]) for c in RUNS},
             {c: float(m_on['A_post'][c]['kw'][1]) for c in RUNS}, 3)
    for i, (sample, lab) in enumerate((('full', 'full sample'),
                                       ('anticook', 'removed pairs'))):
        E.detail(f'G{15 + 2*i}', f'profiled amplitude, {lab}',
                 {c: PR[(sample,) + c][0][1] for c in RUNS},
                 {c: PR[(sample,) + c][1][1] for c in RUNS}, 3)
        E.detail(f'G{16 + 2*i}', f'profiled lnL over Newton, {lab}',
                 {c: PR[(sample,) + c][0][2] for c in RUNS},
                 {c: PR[(sample,) + c][1][2] for c in RUNS}, 2, True)
    out("\nDETAIL, OLDER RULE (per cell: correction off -> corrected "
        "(shift); the difference between the realizations 31 and 101")
    out("of each family, off -> corrected; the cells whose shift is larger "
        "than that difference with the correction off)")
    for key in E.DKEYS:
        out(E.DET[key]['line'])
    nfl = sum(len(E.DET[k_]['ex']) for k_ in E.DKEYS)
    out(f"cell values that move by more than the difference between the two "
        f"realizations of their family: {nfl} of {4*len(E.DKEYS)} in "
        f"{len(E.DKEYS)} quantities")
    out("two-realization means of the five-node read: " + "; ".join(
        f"{FAMNAME[l]} {FA(m_off, l, 0):.3f} / {FA(m_off, l, 1):+.2f} -> "
        f"{FA(m_on, l, 0):.3f} / {FA(m_on, l, 1):+.2f}" for l in FAMS)
        + f"; difference between the realizations: "
        + ", ".join(f"{FAMNAME[l]} {a:.3f} -> {b:.3f}" for l, a, b in zip(
            FAMS, scat(m_off), scat(m_on)))
        + f" (the reader withholds its classification above 0.25); class "
        f"{m_off['A_class']} -> {m_on['A_class']}")
    out("the seven statements of the registration of 2026-12-02 on the "
        "older-rule fit alone, correction off -> corrected: " + "; ".join(
            f"{a[0]} {'TRUE' if a[2] else 'FALSE'} -> "
            f"{'TRUE' if b[2] else 'FALSE'}" for a, b in zip(st_off, st_on))
        + " (T7 compares a fit with itself here)")
    out("the comparison of the two rules, leakage curve minus older rule, "
        "five-node means: " + "; ".join(
            f"{FAMNAME[l]} {FA(mk_off, l, 0) - FA(m_off, l, 0):+.3f} -> "
            f"{FA(mk_on, l, 0) - FA(m_on, l, 0):+.3f}" for l in FAMS)
        + " (correction off -> corrected; the tolerance of the registration "
        "was 0.11)")
    out("meter, z of the sky per injected truth (cleanest quartile): "
        + "; ".join(f"realization {s}: " + ", ".join(
            f"{tr:g}: {ms['z'][s][tr]:+.2f} -> {mq['z'][s][tr]:+.2f}"
            for tr in sorted(ms['z'][s])) for s in SEEDS))
    out("removed pairs, profiled rows: " + "; ".join(
        f"{cn(c)} {PR[('anticook',) + c][0][1]:.3f} / "
        f"{PR[('anticook',) + c][0][2]:+.2f} -> "
        f"{PR[('anticook',) + c][1][1]:.3f} / "
        f"{PR[('anticook',) + c][1][2]:+.2f}" for c in RUNS))
    if t7q is not None and t7o is not None and tcs is not None:
        out("forward median, corrected run, as its own lines print it "
            "(unrounded inputs): " + "; ".join(
                f"realization {s}: data {d7q[s]['q'][0]:.4f}, model "
                f"{d7q[s]['q'][1]:.6f} / {d7q[s]['q'][2]:.6f}, control "
                f"{d7q[s]['q'][3]:.6f}, excess at face value "
                f"{d7q[s]['q'][4]:+.4f}, after the allowance "
                f"{d7q[s]['q'][5]:+.4f}, share {d7q[s]['q'][6]:.1f}%"
                for s in SEEDS))
        out("forward median, best cells at any amplitude: " + "; ".join(
            f"realization {s} {FAMNAME[l]}: amplitude {a:g}, {u:.3f} / "
            f"{v:.3f}" for s in SEEDS for l, a, _, u, v in d7o[s]['prof'])
            + " -> " + "; ".join(
                f"realization {s} {FAMNAME[l]}: amplitude {a:g}, {u:.3f} / "
                f"{v:.3f}" for s in SEEDS for l, a, _, u, v in d7q[s]['prof']))
    if tlq is not None:
        d_o, d_q = parse7l(tlo), parse7l(tlq)
        out("step on the Cookson selection, best cells at any amplitude: "
            + "; ".join(f"realization {s} {FAMNAME[l]}: amplitude {a:g}, "
                        f"step {v:.3f}" for s in SEEDS
                        for l, a, v, _ in d_o[s]['boost']) + " -> "
            + "; ".join(f"realization {s} {FAMNAME[l]}: amplitude {a:g}, "
                        f"step {v:.3f}" for s in SEEDS
                        for l, a, v, _ in d_q[s]['boost']))
    if tgq is not None:
        out("stage 11G, rows whose cell moved (band, overshoot expected at "
            "6 kAU and beyond): " + "; ".join(
                f"realization {k_[0]} {FAMNAME[k_[1]]} {k_[2]}: "
                f"{g_o[k_[0]]['bo'][(k_[1], k_[2])][1]:.2f}, "
                f"{g_o[k_[0]]['bo'][(k_[1], k_[2])][2]:.2f} -> "
                f"{g_q[k_[0]]['bo'][(k_[1], k_[2])][1]:.2f}, "
                f"{g_q[k_[0]]['bo'][(k_[1], k_[2])][2]:.2f}"
                for k_ in mv11))
        out("stage 11G, corrected run, lines 4QE: " + "; ".join(
            f"realization {s}: " + ", ".join(g_q[s]['q']) for s in SEEDS))

    # ============================================================ the texts
    out("\nTHE READERS' OWN TEXT ON THE CORRECTED OLDER-RULE CUBES")
    for kk in 'ABCD':
        out(f"--- reader {kk} ({S12['NAMES'][kk]})")
        for l in tx_on[kk].rstrip('\n').split('\n'):
            out("  " + l)
    out("--- the older-rule block of calcs/stage12a_kernel_read.py (reads, "
        "pin costs, statements) on the corrected cubes")
    for l in show_on:
        out("  " + l)
    out("--- calcs/stage12a_kernel_read.py, measurement(): leakage rule "
        "against older rule, BOTH on corrected velocities (a description; "
        "the bars are those of the registration of 2026-12-02 and this is "
        "not a registered run)")
    for l in tx_a:
        out("  " + l)
    out("--- calcs/stage7jg_read.py on the corrected cubes (noise nodes up "
        "to 2.4)")
    for l in g7n:
        out("  " + l)
    out("--- the profiled rows of the fitter, corrected")
    for sample in ('full', 'anticook'):
        for l, s in RUNS:
            out("  " + PR[(sample, l, s)][1][0])
    out("--- the run log of the model side (" + FRLOG + ")")
    if os.path.exists(FRLOG):
        for l in text_any(FRLOG):
            out("  " + l)

    bad = [n for n, v in CHECKS if not v]
    out(f"\nruntime {time.time() - T0:.0f} s")
    out(f"identity checks: {sum(v for _, v in CHECKS)} of {len(CHECKS)} "
        f"PASS" + ('' if not bad else '; FAIL: '
                   + '; '.join(n.split(' ')[0] for n in bad)))
    save()
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
