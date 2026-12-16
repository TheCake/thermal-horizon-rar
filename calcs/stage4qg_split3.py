# -*- coding: utf-8 -*-
"""
Stage 4QG, parts H, V and K: the read with the second width free per
separation bin for R4, R5, R6, R7, R8 (calcs/stage4qg_spec.md, the dated
additions of 2026-12-16; "### Part S" defines the read and its checks S0 and
S0b, "### Part V" line V2, "### Part K" line K1; no GPU, EDR3 only, no DR4
table, moves no credence).

Runs (every one whose four files exist and whose check is on record):
  R4  simple, realization 101, open noise grid    (tag c20j0s101; check H1)
  R5  BE, realization 101, open noise grid        (tag c20j0b101; check H1)
  R6  simple, 31, near-parabolic weight 0.10      (tag c20j0se10; V0, (ii))
  R7  BE, 31, near-parabolic weight 0.10          (tag c20j0be10; V0, (ii))
  R8  simple, 31, KW 0.25, 0.35, 0.5, 0.7         (tag c20j0sk; K0, (iii))
The gates of R6-R8 are those of calcs/stage4qg_read2.py (imported: checks
(ii), (iii), (iv), the same matching of the queue log); R4 and R5 need the
last line of data/stage4qg.log naming H1 and the tag to be a PASS line (the
rule of calcs/stage4qg_read.py). A run that fails its gate is not read.

The read is that of calcs/stage4qg_split.py (imported, not edited): its leg
(T3_ROT=1, one histogram-matrix product per separation bin), its combiner
(WS own value per separation bin, shared over Q1-Q3, flat prior over its four
nodes in each bin; FPM and SQ per stratum shared over the bins; FC FF KW
shared; measured companion prior; flat over the amplitude nodes and every
nuisance node) and its summary. KW enters only as an axis summed with a flat
prior; its node values (for the KW posterior printed here) are those of
calcs/stage4qg_read2.py (constants per tag; the tables store none).

CHECKS per run, before its split read is printed:
  S0b  the sum over the four separation bins equals the table the reader
       uses (realization 31: ER.run_leg('on') of calcs/stage4qf_edges_read.py,
       as calcs/stage4qg_read.py and calcs/stage4qg_read2.py call it;
       realization 101: the full product in the same leg, as
       calcs/stage4qg_split.py does), to 1e-9 in lnL;
  S0   with the second width forced equal in the four bins, E, A, the
       amplitude posterior and the WS posterior equal, to every printed
       digit, those of the shared-fit read: for R6-R8 the output of
       calcs/stage4qg_read2.py (env S4QG_READ2_OUT, default
       data/stage4qg_read2.txt), for R4 and R5 the output of
       calcs/stage4qg_read.py (env S4QG_R45_READ, default
       data/stage4qg_read_r45.txt); extra: E10 and the companion fraction.
A run that fails S0 or S0b is not read further.

LINES (applied word for word):
  V2 (R6): FOLLOWS THE ECCENTRICITY COMPONENT if the largest share of the
     second width is on 0.10 km/s or below in the bin of 0.2 to 2 kAU (now
     0.20) and on 0.045 or below in the bin of 2 to 6 kAU (now 0.10); DOES
     NOT FOLLOW if both bins keep their node (0.20 and 0.10); PARTLY in every
     other case.
  K1 (R8): REPLACES THE FLOOR, DOES NOT REPLACE, PARTLY, by the same two
     conditions.
  R4, R5, R7 are printed without a line.
Beside them R0 (tag c20j0s) is read in the same way, as the "now" of the two
lines and as the reference of the identity of items (b) and (c).

Also printed for each run (from calcs/stage4qg_split2.py, Part S2: its leg is
imported and its item (b) is re-implemented here in summary form, the code
copied from its main): per separation bin the preferred width, the total gain
in lnL of the preferred width over 0 at the best node given the preferred
tuple, and the observed minus expected count in the slowest seven of the
twenty velocity bins at width 0 (all angle groups) with sqrt(expected); item
(c): the median circular speed of the pairs of the clean strata per bin and
the preferred width over it. Checks: B-<run> (the gains summed over velocity
bins, angle groups and strata equal the split reader's per-bin difference,
1e-9, as in calcs/stage4qg_split2.py) and BC-R0 (this code returns for R0 the
numbers printed in data/stage4qg_split2.txt to every printed digit).

TEST SWITCHES: those of calcs/stage4qg_read2.py (S4QG_STANDIN, S4QG_TEST_WR,
S4QG_TEST_KW, S4QG_QLOG); in a stand-in read the read2 output named must
itself be a stand-in read, and a real read refuses a stand-in read2 output.

run from the repository root (after calcs/stage4qg_read2.py and, for R4 and
R5, calcs/stage4qg_read.py with S4QG_OUT=data/stage4qg_read_r45.txt):
  py -X utf8 calcs/stage4qg_split3.py
writes data/stage4qg_split3.txt; an existing output is never overwritten
(env S4QG_SPLIT3_OUT=<path> for another name)
"""
import datetime
import io
import os
import re
import sys
import tempfile
import time

import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import stage4qg_read2 as G2           # noqa: E402  (definitions only)

SPLIT2 = 'data/stage4qg_split2.txt'
TOL = 1e-9
FPM_J, WS_J, FCN, SBN, CLEAN, NB = (G2.FPM_J, G2.WS_J, G2.FCN, G2.SBN,
                                    G2.CLEAN, G2.NB)
# (name, family, tag, realization, check of the queue log, line)
RUNS3 = [('R4', 'simple', 'c20j0s101', 101, 'H1', None),
         ('R5', 'BE', 'c20j0b101', 101, 'H1', None),
         ('R6', 'simple', 'c20j0se10', 31, 'V0', 'V2'),
         ('R7', 'BE', 'c20j0be10', 31, 'V0', None),
         ('R8', 'simple', 'c20j0sk', 31, 'K0', 'K1')]
WORDS = {'V2': ('FOLLOWS THE ECCENTRICITY COMPONENT', 'DOES NOT FOLLOW',
                'PARTLY'),
         'K1': ('REPLACES THE FLOOR', 'DOES NOT REPLACE', 'PARTLY')}
STATEMENTS = {'V2': "V2 FOLLOWS 0.30, PARTLY 0.40, DOES NOT FOLLOW 0.30",
              'K1': "K1 REPLACES 0.25, PARTLY 0.40, DOES NOT REPLACE 0.35"}
lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(s)


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


def show(p):
    """a path as printed: relative to the repository, or only its name with
    a note when it lies outside (no absolute path in the output)"""
    a = os.path.abspath(p if os.path.isabs(p) else os.path.join(ROOT, p))
    if a.lower().startswith(ROOT.lower() + os.sep):
        return os.path.relpath(a, ROOT).replace(os.sep, '/')
    return os.path.basename(a) + ' (outside the repository)'


def parse_split2_r0():
    """R0's printed numbers of items (b) and (c) in data/stage4qg_split2.txt"""
    txt = io.open(os.path.join(ROOT, SPLIT2), encoding='utf-8').read()
    got = {'vc': {}, 'tg': {}, 'ratio': {}, 'slow': {}}
    inr0, b = False, None
    for l in txt.split('\n'):
        m = re.match(r'^  (\S+) kAU: \d+ pairs \[\d+\]; v_c median (\S+) km/s', l)
        if m and m.group(1) in SBN and not got['vc'].get(m.group(1)):
            got['vc'][m.group(1)] = m.group(2)
        if l.startswith('=== '):
            inr0 = l.startswith('=== R0 ')
            continue
        if not inr0:
            continue
        m = re.match(r'^  separation (\S+) kAU, preferred WS (\S+); .*?total '
                     r'gain (\S+) \(', l)
        if m:
            b = m.group(1)
            got['tg'][b] = (m.group(2), m.group(3))
            continue
        m = re.match(r'^      slowest third of the velocity bins .*?observed '
                     r'minus expected at WS=0 (\S+) \(observed (\S+), expected '
                     r'(\S+), sqrt\(expected\) (\S+)\)', l)
        if m and b is not None and b not in got['slow']:
            got['slow'][b] = m.groups()
        m = re.match(r'^    ratio preferred WS / median v_c of the bin: (\S+)$', l)
        if m and b is not None:
            got['ratio'][b] = m.group(1)
    return got


def bc_summary(SP, S2, ALLb, LNPI, ag, f, H, cstat, pref):
    """item (b) of calcs/stage4qg_split2.py in summary form (its code, from
    the best node given the preferred tuple to the gains), and item (c)"""
    ALL = ALLb.sum(axis=-1)
    tp = np.array([pref])
    bestp = None
    for ai in range(ALL.shape[0]):
        Mx = LNPI[:, None, None, None].copy()
        for q in CLEAN:
            X = 0.0
            for j in range(NB):
                X = X + ALLb[ai, q][:, :, :, :, :, tp[:, j], j]
            Mx = Mx + X.max(axis=(2, 4))
        k = np.unravel_index(int(np.argmax(Mx)), Mx.shape)
        if bestp is None or Mx[k] > bestp[0]:
            bestp = (float(Mx[k]), ai, k)
    _, ab, (fc, ff, kw, _t) = bestp
    node = {}
    for q in CLEAN:
        X = 0.0
        for j in range(NB):
            X = X + ALLb[ab, q, fc, ff, :, kw, :, pref[j], j]
        pi, si = np.unravel_index(int(np.argmax(X)), X.shape)
        node[q] = (int(pi), int(si))
    lp = (np.load(f['l9i'], mmap_mode='r'), np.load(f['l9j'], mmap_mode='r'))
    res, maxdiff = [], 0.0
    for b in range(NB):
        nv = H.shape[2]
        obs = np.zeros(nv)
        e0 = np.zeros(nv)
        gain = 0.0
        ref = 0.0
        for q in CLEAN:
            pi, si = node[q]
            l0 = S2.lpp_at(lp, ab, q, fc, ff, pi, kw, si, 0, b)
            lpr = S2.lpp_at(lp, ab, q, fc, ff, pi, kw, si, pref[b], b)
            assert np.isfinite(l0).all() and np.isfinite(lpr).all()
            h = H[q, b]
            n = h.sum()
            obs += h.sum(axis=1)
            e0 += (n*np.exp(l0)).sum(axis=1)
            gain += float((h*(lpr - l0)).sum())
            ref += (ALLb[ab, q, fc, ff, pi, kw, si, pref[b], b]
                    - ALLb[ab, q, fc, ff, pi, kw, si, 0, b])
        maxdiff = max(maxdiff, abs(gain - ref))
        lo = np.arange(-(-nv//3))                 # the slowest 7 of 20 bins
        res.append(dict(pref=WS_J[pref[b]], tg=gain, ref=float(ref),
                        om=float(obs[lo].sum() - e0[lo].sum()),
                        ob=float(obs[lo].sum()), ex=float(e0[lo].sum()),
                        sq=float(np.sqrt(e0[lo].sum())),
                        ratio=WS_J[pref[b]]/cstat[b]))
    del lp
    node_txt = (f"amplitude {ag[ab]:g}, FC {FCN[fc]:g}, FF index {ff}, KW "
                f"index {kw}; " + ', '.join(
                    f"Q{q + 1} FPM {FPM_J[node[q][0]]:g} SQ index {node[q][1]}"
                    for q in CLEAN))
    return res, maxdiff, node_txt


def line_of(pws, words):
    """V2 / K1: the two conditions on the largest share of the second width
    in the bins 0.2-2 and 2-6 kAU"""
    m0 = WS_J[int(np.argmax(pws[0]))]
    m1 = WS_J[int(np.argmax(pws[1]))]
    if m0 <= 0.10 and m1 <= 0.045:
        return words[0], m0, m1
    if m0 == 0.20 and m1 == 0.10:
        return words[1], m0, m1
    return words[2], m0, m1


def main():
    for k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_ROT',
              'S4QE_STRATA', 'S4QE_STRATA_DIR', 'S4QE_OUT', 'S4QF_OUT',
              'S4QF_EDGES_STANDIN'):
        if k in os.environ:
            sys.exit(f"stage 4QG split3: unset {k} and run again")
    outp = (os.environ.get('S4QG_SPLIT3_OUT', '') or 'data/stage4qg_split3.txt'
            ).replace('\\', '/')
    outabs = outp if os.path.isabs(outp) else os.path.join(ROOT, outp)
    if os.path.exists(outabs):
        sys.exit(f"stage 4QG split3: {outp} exists and is not overwritten; "
                 f"name a new output with env S4QG_SPLIT3_OUT")
    sdir = os.environ.get('S4QG_STANDIN', '')
    tests = G2.test_switches()
    if tests and not sdir:
        sys.exit("stage 4QG split3: a test switch is set without S4QG_STANDIN")
    if sdir:
        assert not os.path.abspath(outabs).lower().startswith(
            os.path.join(ROOT, 'data').lower()), outp
        sdir = os.path.abspath(sdir).replace('\\', '/')
        assert not sdir.lower().startswith(ROOT.replace('\\', '/').lower())
    ref2 = (os.environ.get('S4QG_READ2_OUT', '') or 'data/stage4qg_read2.txt'
            ).replace('\\', '/')
    ref45 = (os.environ.get('S4QG_R45_READ', '') or
             'data/stage4qg_read_r45.txt').replace('\\', '/')
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    t0 = time.time()
    os.chdir(ROOT)
    import stage4qf_edges_read as ER  # the reader's leg
    import stage4qg_split as SP       # the per-bin leg, combiner, summary
    import stage4qg_split2 as S2      # the leg of Part S2, lpp_at
    qlog = tests.get('qlog', G2.QLOG)

    out(f"STAGE 4QG, the read with the second width free per separation bin "
        f"for R4, R5, R6, R7, R8 (plan calcs/stage4qg_spec.md, additions of "
        f"2026-12-16: Part S for the read, Part V line V2, Part K line K1). "
        f"Script calcs/stage4qg_split3.py. Run {stamp}. Stored tables only; "
        f"EDR3 only; no DR4 table; no GPU; moves no credence."
        + (" STAND-IN READ (a test of the reader; not a result; test "
           f"switches: {', '.join(sorted(tests)) or 'none'})." if sdir else ""))
    out("The leg and combiner of calcs/stage4qg_split.py: per-quartile tables "
        "rebuilt on pair velocities with the axis turn removed (T3_ROT=1), one "
        "histogram-matrix product per separation bin (0.2-2, 2-6, 6-20, 20-50 "
        "kAU); Q1-Q3 jointly, FPM and SQ per stratum, FC FF KW shared, WS own "
        "value per separation bin (flat over its nodes "
        + ', '.join(f'{w:g}' for w in WS_J) + " km/s in each bin), measured "
        "companion prior, flat over the amplitude nodes. E = -(lnZ(0.5) - "
        "lnZ(0)); E10 = the same at companion node 0.10; A = marginal "
        "amplitude.")
    out(f"S0 references: R6-R8 {show(ref2)} (calcs/stage4qg_read2.py); R4, "
        f"R5 {show(ref45)} (calcs/stage4qg_read.py).")

    # ------------------------------------------------ runs and gates
    present, held, absent = [], [], []
    for name, law, tag, seed, ck, ln in RUNS3:
        f = G2.files31(tag, law, sdir or 'data', seed=seed)
        if not all(os.path.exists(p) for p in f.values()):
            absent.append(name)
            continue
        if ck == 'H1':
            st, l = G2.log_status(qlog, 'H1', tag)
            check(f"iv-{name}", st == 'PASS',
                  f"{name}: check H1 of tag {tag} in the queue log"
                  + (" (TEST SWITCH S4QG_QLOG)" if 'qlog' in tests else
                     f" {G2.QLOG}") + f": {st}"
                  + (f" (last matching line: {l.strip()[:160]})" if l else
                     " (no line names both)"))
            ok = st == 'PASS'
        else:
            ok = G2.gate_run(name, law, tag, f, ck, tests, check)
        if ok:
            present.append(dict(key=name, name=name, law=law, tag=tag,
                                seed=seed, f=f, line=ln,
                                kw=G2.kw_nodes(tag, tests)))
        else:
            held.append(name)
    r0 = dict(key='R0', name='R0', law='simple', tag='c20j0s', seed=31,
              f=G2.files31('c20j0s', 'simple'), line=None,
              kw=list(G2.KW_DEFAULT))
    out("runs read: " + (', '.join(f"{c['name']} ({c['law']} {c['seed']}, tag "
                                   f"{c['tag']})" for c in present) or 'none')
        + "; files absent: " + (', '.join(absent) or 'none')
        + "; held by a failed gate: " + (', '.join(held) or 'none')
        + "; R0 (simple 31, tag c20j0s) read beside them as the reference.")
    out('')
    if not present:
        out("no run to read")
        finish(outabs, outp, t0)
        return

    # ------------------------------------------------ references for S0
    refs = {}
    for path, names, want_si in ((ref2, ('R6', 'R7', 'R8'), bool(sdir)),
                                 (ref45, ('R4', 'R5'), None)):
        pa = path if os.path.isabs(path) else os.path.join(ROOT, path)
        if not os.path.exists(pa):
            continue
        got, si = G2.parse_read(path)
        if want_si is not None and si != want_si:
            out(f"reference {show(path)} is {'a STAND-IN' if si else 'a real'} read "
                f"and this read is {'a stand-in' if sdir else 'real'}: not used")
            continue
        if want_si is None and si and not sdir:
            out(f"reference {show(path)} is a STAND-IN read: not used")
            continue
        for n in names:
            if n in got:
                refs[n] = (got[n], show(path))

    res = {}
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        assert not os.path.abspath(tmp).lower().startswith(ROOT.lower()), tmp
        cells31 = [c for c in present if c['seed'] == ER.SEED] + [r0]
        Ron = ER.run_leg('on', tmp, [dict(key=c['key'], law=c['law'], f=c['f'])
                                     for c in cells31])
        G = S2.run_leg(tmp)
        VE = G['VE']
        H = G['H'].reshape(4, NB, len(VE) - 1, len(G['GE']) - 1)
        vc, sb, st = G['vc'], G['sb'], G['strat']
        cl = np.isin(st, CLEAN)
        cstat = {b: float(np.percentile(vc[(sb == b) & cl], 50))
                 for b in range(NB)}
        for c in present + [r0]:
            d = SP.run_leg(tmp, dict(key=c['key'], law=c['law'],
                                     seed=c['seed'], f=c['f']))
            ALLb = d['ALLb']
            sbt = ALLb.sum(axis=-1)
            dself = float(np.max(np.abs(sbt - d['full'])))
            if c['seed'] == ER.SEED:
                dref = float(np.max(np.abs(sbt - Ron['ALL_' + c['key']])))
                assert np.array_equal(Ron['LNPI_' + c['key']], d['LNPI'])
                what = "the table of the reader's leg (ER.run_leg('on'))"
            else:
                dref = dself
                what = ("the full product in the same leg (the reader's leg "
                        "reads realization 31 only)")
            check(f"S0b-{c['name']}", max(dref, dself) <= TOL,
                  f"{c['name']}: sum over the four separation bins against "
                  f"{what}: largest |difference| {dref:.2e}; against the full "
                  f"product in the same leg {dself:.2e} (bar {TOL:g})")
            assert [float(x) for x in d['FPM']] == FPM_J, d['FPM']
            assert ALLb.shape[7] == len(WS_J)
            assert ALLb.shape[5] == len(c['kw']), (c['name'], ALLb.shape)
            ag = np.asarray(d['gS'], float)
            r = dict(c=c, ALLb=ALLb, LNPI=d['LNPI'], agrid=ag,
                     ok=max(dref, dself) <= TOL)
            # S0
            s = SP.summarize(SP.combine(ALLb, d['LNPI'], SP.TUP_EQ, False), ag,
                             SP.TUP_EQ)
            r['eq'] = s
            if c['name'] != 'R0':
                mine = dict(E=f"{s['E']:.5f}", A=f"{s['A']:.6f}",
                            pa=G2.fmt(s['pa'], ag), pws=G2.fmt(s['pws'][0], WS_J))
                if c['name'] not in refs:
                    check(f"S0-{c['name']}", False,
                          f"{c['name']}: no shared-fit read of it found (looked "
                          f"in {show(ref45 if c['seed'] != 31 else ref2)})")
                    r['ok'] = False
                else:
                    cm, pth = refs[c['name']]
                    bad = [k for k in ('E', 'A', 'pa', 'pws')
                           if mine[k] != cm.get(k)]
                    same_bins = all(np.array_equal(s['pws'][0], s['pws'][j])
                                    for j in range(NB))
                    ok = not bad and same_bins
                    check(f"S0-{c['name']}", ok,
                          f"{c['name']}, WS forced equal in the four bins: E "
                          f"{mine['E']} ({pth}: {cm.get('E')}), A {mine['A']} "
                          f"({cm.get('A')}), amplitude posterior "
                          f"{'same' if mine['pa'] == cm.get('pa') else 'DIFFERS'}"
                          f" in every printed digit, WS posterior {mine['pws']} "
                          f"({cm.get('pws')})"
                          + (f"; differing: {bad}" if bad else ''))
                    e10, pfc = f"{s['E10']:.5f}", G2.fmt(s['pfc'], FCN)
                    check(f"S0x-{c['name']}", e10 == cm.get('E10') and
                          pfc == cm.get('pfc'),
                          f"(extra) {c['name']}: E10 {e10} ({cm.get('E10')}), "
                          f"companion-fraction posterior "
                          f"{'same' if pfc == cm.get('pfc') else 'DIFFERS: ' + pfc}")
                    r['ok'] = r['ok'] and ok
            if r['ok']:
                J = SP.combine(ALLb, d['LNPI'], SP.TUP_ALL, False)
                r['ws'] = SP.summarize(J, ag, SP.TUP_ALL)
                lk = logsumexp(J, axis=(0, 1, 2, 4))
                r['pkw'] = np.exp(lk - logsumexp(lk))
                pref = [int(np.argmax(r['ws']['pws'][j])) for j in range(NB)]
                r['bc'], r['bmax'], r['node'] = bc_summary(
                    SP, S2, ALLb, d['LNPI'], ag, c['f'], H, cstat, pref)
            del d
            r.pop('ALLb')
            res[c['name']] = r
    out('')

    # ------------------------------------------------ identity of (b), (c)
    if res['R0'].get('bc'):
        p2 = parse_split2_r0()
        mine, theirs = [], []
        for b in range(NB):
            x = res['R0']['bc'][b]
            mine += [f"{cstat[b]:.4f}", f"{x['pref']:g}", f"{x['tg']:+.4f}",
                     f"{x['om']:+.2f}", f"{x['ob']:.0f}", f"{x['ex']:.2f}",
                     f"{x['sq']:.2f}", f"{x['ratio']:.4f}"]
            tg = p2['tg'].get(SBN[b], (None, None))
            sl = p2['slow'].get(SBN[b], (None,)*4)
            theirs += [p2['vc'].get(SBN[b]), tg[0], tg[1], *sl,
                       p2['ratio'].get(SBN[b])]
        bad = [i for i, (a, b_) in enumerate(zip(mine, theirs)) if a != b_]
        check('BC-R0', not bad,
              f"R0: median circular speed, preferred width, total gain, "
              f"observed minus expected in the slowest seven velocity bins "
              f"(observed, expected, sqrt) and the ratio, four separation bins "
              f"({len(mine)} numbers), against {SPLIT2}: "
              + ('every printed digit the same' if not bad else
                 'DIFFER at ' + '; '.join(f"{mine[i]} vs {theirs[i]}"
                                          for i in bad[:6])))
    for n, r in res.items():
        if r.get('bc') is not None:
            check(f"B-{n}", r['bmax'] <= 1e-9,
                  f"{n}: gains summed over velocity bins, angle groups and "
                  f"strata equal the split reader's per-bin lnL difference: "
                  f"largest |difference| {r['bmax']:.2e} (bar 1e-9)")
    out('')

    # ------------------------------------------------ the split read
    out("THE SPLIT READ: WS own value per separation bin (shared over Q1-Q3), "
        "FPM per stratum shared over the bins, all else as in the reader")
    for n in ['R0'] + [c['name'] for c in present]:
        r = res[n]
        c = r['c']
        if not r.get('ws'):
            out(f"  {n}: not read (S0 or S0b failed)")
            continue
        s = r['ws']
        out(f"  {n} ({c['law']} {c['seed']}, tag {c['tag']})"
            + ({None: ' [no line; reference]' if n == 'R0' else ' [no line]',
                'V2': ' [line V2]', 'K1': ' [line K1]'}[c['line']])
            + f": E {s['E']:.5f}; E10 {s['E10']:.5f}; A {s['A']:.6f}; share on "
            f"amplitude 0 {s['p0']:.4f}")
        out(f"    amplitude posterior: {G2.fmt(s['pa'], r['agrid'])}")
        out(f"    companion-fraction posterior: {G2.fmt(s['pfc'], FCN)}")
        out(f"    KW: {G2.fmt(r['pkw'], c['kw'])}")
        for j in range(NB):
            out(f"    WS in bin {SBN[j]} kAU: {G2.fmt(s['pws'][j], WS_J)}; on "
                f"0.10 or more {float(s['pws'][j, 2:].sum()):.4f}; largest on "
                f"{WS_J[int(np.argmax(s['pws'][j]))]:g}")
        top = np.argsort(s['pt'])[::-1][:5]
        out("    largest WS tuples (bins 0.2-2/2-6/6-20/20-50): " + '; '.join(
            '/'.join(f"{WS_J[w]:g}" for w in SP.TUP_ALL[t]) + f" {s['pt'][t]:.4f}"
            for t in top))
        out(f"    (forced equal, = the shared fit: E {r['eq']['E']:.5f}, A "
            f"{r['eq']['A']:.6f}, share on 0 {r['eq']['p0']:.4f})")
        out(f"    Part S2 (b), (c) in summary, at the best node given the "
            f"preferred tuple ({r['node']}):")
        for b in range(NB):
            x = r['bc'][b]
            out(f"      {SBN[b]} kAU: preferred WS {x['pref']:g}; total gain "
                f"{x['tg']:+.4f} (split reader {x['ref']:+.4f}); slowest seven "
                f"velocity bins at WS=0: observed minus expected {x['om']:+.2f} "
                f"(observed {x['ob']:.0f}, expected {x['ex']:.2f}, "
                f"sqrt(expected) {x['sq']:.2f}); median v_c {cstat[b]:.4f} km/s"
                f", preferred WS / median v_c {x['ratio']:.4f}")
    out('')

    # ------------------------------------------------ lines
    out("LINES V2 and K1 (applied mechanically, as written in the plan; the "
        "largest share of the second width in the bins 0.2-2 and 2-6 kAU)")
    if res['R0'].get('ws'):
        pw = res['R0']['ws']['pws']
        out(f"  R0 (the 'now' of the lines): largest share on "
            f"{WS_J[int(np.argmax(pw[0]))]:g} (0.2-2 kAU) and "
            f"{WS_J[int(np.argmax(pw[1]))]:g} (2-6 kAU); the plan writes 0.20 "
            f"and 0.10")
    for n, ln in (('R6', 'V2'), ('R8', 'K1')):
        r = res.get(n)
        if r is None or not r.get('ws'):
            out(f"  {ln} ({n}): not decided ({n} not read)")
            continue
        word, m0, m1 = line_of(r['ws']['pws'], WORDS[ln])
        out(f"  {ln} ({n}): {word} (largest share on {m0:g} in 0.2-2 kAU, on "
            f"{m1:g} in 2-6 kAU; {WORDS[ln][0]} needs 0.10 or below and 0.045 "
            f"or below; {WORDS[ln][1]} needs 0.20 and 0.10)")
        out(f"    my statements (plan): {STATEMENTS[ln]} -> {word}")
    out("  R4, R5, R7: printed without a line (above).")
    out('')
    finish(outabs, outp, t0)


def finish(outabs, outp, t0):
    nbad = [n for n, ok in CHECKS if not ok]
    out(f"done ({(time.time() - t0) / 60:.1f} min)")
    out(f"checks: {len(CHECKS) - len(nbad)} of {len(CHECKS)} PASS"
        + (f"; FAILED: {', '.join(nbad)}" if nbad else ''))
    with io.open(outabs, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(lines) + '\n')
    print(f"saved: {outp}")
    sys.exit(1 if nbad else 0)


if __name__ == '__main__':
    main()
