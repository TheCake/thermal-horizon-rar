# -*- coding: utf-8 -*-
"""
Stage 4QG, Part S2: further prints from the stored tables (calcs/stage4qg_spec.md,
addition "2026-12-16 07:37 UTC", section "### Part S2"; no lines, no GPU, EDR3
only, no DR4 table, moves no credence).

Built on calcs/stage4qg_split.py (imported, not edited): its per-bin tables
ALLb (the reader's tables rebuilt on pair velocities with the axis turn
removed, one product per separation bin; checks S0 and S0b of that script,
data/stage4qg_split.txt) and its combiner.

(a) per clean stratum, the joint posterior of (FPM of that stratum, WS) in the
    SHARED fit (the reader's model), with beside each cell the total width
    sqrt((FPM * median formal error of the stratum)^2 + WS^2) in km/s, and the
    share of the posterior in cells of total width 0.08 to 0.12 km/s.
    Identity: the margins equal the FPM and WS posteriors printed in
    data/stage4qg_read_all.txt (to the printed digits).
(b) per separation bin, at the best node of the split read (WS per bin at its
    posterior mode; every other axis at the best node given that tuple; FPM
    and SQ per stratum at their best): observed counts per velocity bin
    (summed over Q1-Q3 and the angle groups), the model's expected counts
    (pairs of the stratum and bin times exp of the stored log-probability)
    with WS = 0 and with WS at the bin's preferred value, and the gain in lnL
    per velocity bin. Identity: the gains summed over velocity bins and strata
    equal the difference of the per-bin lnL of the split reader (to 1e-9).
(c) per separation bin, the circular speed 0.9417*sqrt(Mtot/s) (km/s; s in
    kAU; calcs/dr4_t3_loader.py L150-151 and L187) of the pairs, median and
    16th/84th percentiles, the ratio preferred WS / median circular speed,
    the median angular separation (arcsec) and distance (pc).

run from the repository root:  py -X utf8 calcs/stage4qg_split2.py
writes data/stage4qg_split2.txt (never overwritten; env S4QG_SPLIT2_OUT)
"""
import datetime
import io
import json
import os
import re
import subprocess
import sys
import tempfile
import time

import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import stage4qg_split as SP          # noqa: E402  (definitions only)

COMMITTED = 'data/stage4qg_read_all.txt'
RUNS = [r for r in SP.RUNS if r[0] in ('R0', 'R1', 'R2', 'R3')]
FPM_J, WS_J, FCN, SBN, CLEAN, NB = (SP.FPM_J, SP.WS_J, SP.FCN, SP.SBN,
                                    SP.CLEAN, SP.NB)
NA_I = 7                              # amplitude nodes of the 9I part
lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(s)


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


# ------------------------------------------------------------ child
def leg(store):
    """T3_ROT=1: the reader's per-quartile data histograms, the noise pools,
    and the pair quantities of (c), from the loader's own arrays"""
    os.environ['T3_ROT'] = '1'
    os.chdir(ROOT)
    import dr4_t3_read as R
    from dr4_t3_loader import t3_strata, VE, GE, SBINS
    assert R.rot_on()
    pp = R.pairs({'source': 'edr3'})
    assert pp['same'] and bool(pp['L']['rot'])
    _, H0q = R.boot_hists(pp, 1, list(range(4)), identity=True)
    L = pp['L']
    Q = t3_strata(L)
    medq = np.array([float(np.median(np.concatenate(Q['PLOs'][q])))
                     for q in range(4)])
    s_d, M = L['s_d'], L['Mtot_d']
    vc = 0.9417*np.sqrt(M/s_d)                  # loader L187, km/s
    # the pair parallax as the loader forms it (calcs/dr4_t3_loader.py L134,
    # L138: plx = 0.5*(parallax1 + parallax2)); t3_load() does not return it
    from astropy.io import fits
    from dr4_t3_loader import CATALOGUE
    dcat = fits.open(CATALOGUE, memmap=False)[1].data
    plx = (0.5*(np.asarray(dcat['parallax1'], float)
                + np.asarray(dcat['parallax2'], float)))[L['ok']]
    sepc = np.asarray(dcat['sep_AU'], float)[L['ok']]
    assert np.array_equal(sepc/1e3, s_d)
    del dcat
    theta = s_d*plx                             # arcsec: sep_AU*plx_mas/1000
    dist = 1000.0/plx                           # pc
    sb = np.full(len(s_d), -1)
    for bi, b in enumerate(SBINS):
        sb[(s_d >= b[0]) & (s_d < b[1])] = bi
    np.savez(store, H=np.array([H0q[q][0] for q in range(4)]), medq=medq,
             vc=vc, theta=theta, dist=dist, sb=sb, strat=pp['strat'],
             VE=VE, GE=GE)


def run_leg(tmp):
    store = os.path.join(tmp, 'split2_leg.npz')
    env = dict(os.environ)
    env.pop('T3_ROT', None)
    r = subprocess.run([sys.executable, '-X', 'utf8', os.path.abspath(__file__),
                        '--leg', store], env=env, cwd=ROOT)
    if r.returncode != 0:
        sys.exit("stage 4QG split2: the leg did not finish")
    with np.load(store) as z:
        return {k: z[k] for k in z.files}


def parse_committed():
    txt = io.open(os.path.join(ROOT, COMMITTED), encoding='utf-8').read()
    got, cur = {}, None
    for l in txt.split('\n'):
        m = re.match(r'^  (R\d) \(', l)
        if m:
            cur = m.group(1)
            got[cur] = {}
            continue
        if cur is None:
            continue
        m = re.match(r'^    FPM of Q(\d) in the joint fit: (.*?); mean', l)
        if m:
            got[cur][f'fpm{int(m.group(1)) - 1}'] = m.group(2)
        m = re.match(r'^    WS: (.*?); added nodes', l)
        if m and 'pws' not in got[cur]:
            got[cur]['pws'] = m.group(1)
    return got


def vtable(label, obs, e0, ep, gain, VE, vcm):
    """per-velocity-bin table and the two summary numbers"""
    nth = len(VE) - 1
    out(f"    [{label}]  v-bin [v/v_c] | km/s at median v_c | observed | "
        f"expected WS=0 | expected WS=pref | gain lnL")
    for v in range(nth):
        out(f"      {VE[v]:.4f}-{VE[v + 1]:.4f} | {VE[v]*vcm:.4f}-"
            f"{VE[v + 1]*vcm:.4f} | {obs[v]:5.0f} | {e0[v]:9.2f} | "
            f"{ep[v]:9.2f} | {gain[v]:+8.3f}")
    tg = gain.sum()
    sh = lambda x: (x/tg if tg != 0 else float('nan'))
    lo = np.arange(-(-nth//3))                 # the slowest 7 of 20 bins
    out(f"      slowest third of the velocity bins (bins 1-{len(lo)} of "
        f"{nth}, v/v_c < {VE[len(lo)]:.4f}): share of the gain "
        f"{sh(gain[lo].sum()):.4f} ({gain[lo].sum():+.4f} of {tg:+.4f}); "
        f"observed minus expected at WS=0 {obs[lo].sum() - e0[lo].sum():+.2f}"
        f" (observed {obs[lo].sum():.0f}, expected {e0[lo].sum():.2f}, "
        f"sqrt(expected) {np.sqrt(e0[lo].sum()):.2f}): the model at WS=0 "
        f"predicts {'MORE' if e0[lo].sum() > obs[lo].sum() else 'FEWER'} "
        f"pairs than observed there")
    occ = np.nonzero(obs > 0)[0]
    if len(occ):
        ol = np.arange(occ[0], occ[0] + max(1, -(-(occ[-1] - occ[0] + 1)//3)))
        out(f"      (description: slowest third of the span of OBSERVED "
            f"velocity bins, bins {ol[0] + 1}-{ol[-1] + 1}, v/v_c "
            f"{VE[ol[0]]:.4f}-{VE[ol[-1] + 1]:.4f}: share of the gain "
            f"{sh(gain[ol].sum()):.4f}; observed minus expected at WS=0 "
            f"{obs[ol].sum() - e0[ol].sum():+.2f} (sqrt(expected) "
            f"{np.sqrt(e0[ol].sum()):.2f}))")


def lpp_at(lp, a, q, fc, ff, fpm, kw, sq, ws, b):
    li, lj = lp
    src, aa = (li, a) if a < NA_I else (lj, a - NA_I)
    return np.array(src[aa, q, fc, ff, fpm, kw, sq, ws, b], dtype=float)


def main():
    for k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_ROT',
              'S4QE_STRATA', 'S4QE_STRATA_DIR', 'S4QE_OUT', 'S4QF_OUT',
              'S4QF_EDGES_STANDIN', 'S4QG_STANDIN'):
        if k in os.environ:
            sys.exit(f"stage 4QG split2: unset {k} and run again")
    outp = (os.environ.get('S4QG_SPLIT2_OUT', '') or
            'data/stage4qg_split2.txt').replace('\\', '/')
    outabs = outp if os.path.isabs(outp) else os.path.join(ROOT, outp)
    if os.path.exists(outabs):
        sys.exit(f"stage 4QG split2: {outp} exists and is not overwritten; "
                 f"name a new output with env S4QG_SPLIT2_OUT")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    t0 = time.time()
    os.chdir(ROOT)

    out(f"STAGE 4QG, PART S2: further prints from the stored tables (plan "
        f"calcs/stage4qg_spec.md, addition 2026-12-16 07:37 UTC, Part S2; "
        f"no lines). Run {stamp}. Stored tables only; EDR3 only; no DR4 "
        f"table; no GPU; moves no credence.")
    out("Script calcs/stage4qg_split2.py, on the per-bin tables and combiner "
        "of calcs/stage4qg_split.py (checks S0, S0b in data/stage4qg_split.txt)"
        "; velocities with the axis turn removed (T3_ROT=1). R0, R2 (and R1, "
        "R3 for comparison).")
    out('')
    com = parse_committed()

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        assert not os.path.abspath(tmp).lower().startswith(ROOT.lower()), tmp
        G = run_leg(tmp)
        VE, GE = G['VE'], G['GE']
        H = G['H'].reshape(4, NB, len(VE) - 1, len(GE) - 1)
        medq = G['medq']
        out("Velocity histogram variable: the SCALED speed v/v_c (data: "
            "calcs/dr4_t3_loader.py L187, vt_d = 4.74047/plx*|dmu| / (0.9417*"
            "sqrt(Mtot/s)); model: calcs/stage9i_finealpha.py L675 vtn = "
            "vmagO/vc and L684-690, histogram of vts = vtn*exp(sq*gamma) over "
            "VE); edges VE (calcs/stage9i_finealpha.py L201, loader L45), "
            "values clipped to [0.021, 5.9]:")
        out("  VE = " + ', '.join(f"{x:.4f}" for x in VE))
        out("Angle of the histogram: the angle between the projected "
            "separation vector and the relative velocity on the sky, folded "
            "to 0-90 deg (data: calcs/dr4_t3_loader.py L188-190, gam_d = "
            "arccos(|s.v|/(|s||v|)); model: calcs/stage9i_finealpha.py "
            "L676-678, gmn = arccos(|v_par|/|v|), v_par along the separation); "
            "0 deg = velocity along the separation, 90 deg = across it. Group "
            "edges GE (calcs/stage9i_finealpha.py L202): "
            + ', '.join(f"{x:g}" for x in GE) + " deg.")
        # (c) first: the circular speeds also give the edges in km/s
        vc, sb, st = G['vc'], G['sb'], G['strat']
        cl = np.isin(st, CLEAN)
        cstat = {}
        out('')
        out("(c) PER SEPARATION BIN: circular speed v_c = 0.9417*sqrt(Mtot/s) "
            "km/s (Mtot from the mass-magnitude table, s projected separation "
            "in kAU: calcs/dr4_t3_loader.py L150-151, L187), angular "
            "separation (arcsec = s[AU]*plx[mas]/1000) and distance "
            "(1000/plx pc), clean strata Q1-Q3 pooled [all four strata in "
            "brackets]")
        for b in range(NB):
            m = (sb == b) & cl
            ma = sb == b
            p16, p50, p84 = np.percentile(vc[m], [16, 50, 84])
            a50 = float(np.median(vc[ma]))
            cstat[b] = p50
            out(f"  {SBN[b]} kAU: {int(m.sum())} pairs [{int(ma.sum())}]; v_c "
                f"median {p50:.4f} km/s (16th {p16:.4f}, 84th {p84:.4f}) "
                f"[{a50:.4f}]; angular separation median "
                f"{np.median(G['theta'][m]):.2f} arcsec "
                f"[{np.median(G['theta'][ma]):.2f}]; distance median "
                f"{np.median(G['dist'][m]):.1f} pc "
                f"[{np.median(G['dist'][ma]):.1f}]")
            out(f"    velocity edges in km/s at the median v_c of the bin: "
                + ', '.join(f"{x*p50:.4f}" for x in VE))
        out('')

        for name, law, depth, tag, seed, _ in RUNS:
            f = SP.files(tag, law, seed)
            if not all(os.path.exists(p) for p in f.values()):
                out(f"{name}: files not present; skipped")
                continue
            d = SP.run_leg(tmp, dict(key=name, law=law, seed=seed, f=f))
            ALLb, LNPI = d['ALLb'], d['LNPI']
            ag = np.asarray(d['gS'], float)
            ALL = ALLb.sum(axis=-1)
            out(f"=== {name} ({law} {seed}, depth term "
                f"{'ON' if depth else 'off'}, tag {tag})")

            # ---------------------------------------------- (a)
            out("(a) joint posterior of (FPM of the stratum, WS) in the shared "
                "fit; each cell 'posterior [total width km/s]'")
            for q in CLEAN:
                acc = []
                for ai in range(ALL.shape[0]):
                    oth = 0.0
                    for qj in CLEAN:
                        if qj != q:
                            oth = oth + logsumexp(ALL[ai, qj], axis=(2, 4))
                    Mq = logsumexp(ALL[ai, q], axis=4)   # FC,FF,FPM,KW,WS
                    Jq = (LNPI[:, None, None, None, None]
                          + oth[:, :, None, :, :] + Mq)
                    acc.append(logsumexp(Jq, axis=(0, 1, 3)))   # FPM, WS
                lz = logsumexp(np.array(acc), axis=0)
                P = np.exp(lz - logsumexp(lz))
                sig = medq[q]
                W = np.sqrt((np.asarray(FPM_J)[:, None]*sig)**2
                            + np.asarray(WS_J)[None, :]**2)
                out(f"  Q{q + 1} (median formal error of the stratum's pool, "
                    f"all bins: {sig:.5f} km/s); rows FPM, columns WS "
                    + ' / '.join(f'{w:g}' for w in WS_J))
                for i, fp in enumerate(FPM_J):
                    out(f"    FPM {fp:g}: " + '  '.join(
                        f"{P[i, j]:.4f} [{W[i, j]:.4f}]"
                        for j in range(len(WS_J))))
                band = (W >= 0.08) & (W <= 0.12)
                out(f"    share of the posterior in cells of total width 0.08 "
                    f"to 0.12 km/s: {P[band].sum():.4f} (cells: " + ', '.join(
                        f"{FPM_J[i]:g}/{WS_J[j]:g}"
                        for i, j in zip(*np.nonzero(band))) + ")")
                mf = SP.fmt(P.sum(axis=1), FPM_J)
                mw = SP.fmt(P.sum(axis=0), WS_J)
                check(f"A-{name}-Q{q + 1}",
                      mf == com[name][f'fpm{q}'] and mw == com[name]['pws'],
                      f"{name} Q{q + 1}: margins against {COMMITTED}: FPM "
                      f"{'same' if mf == com[name][f'fpm{q}'] else 'DIFFERS: ' + mf}"
                      f"; WS {'same' if mw == com[name]['pws'] else 'DIFFERS: ' + mw}")

            # ---------------------------------------------- (b)
            Jt = SP.combine(ALLb, LNPI, SP.TUP_ALL, False)
            s = SP.summarize(Jt, ag, SP.TUP_ALL)
            pref = [int(np.argmax(s['pws'][j])) for j in range(NB)]
            # unconditional best node of the split read
            best = None
            for ai in range(ALL.shape[0]):
                Mx = LNPI[:, None, None, None].copy()
                for q in CLEAN:
                    X = 0.0
                    for j in range(NB):
                        X = X + ALLb[ai, q][:, :, :, :, :, SP.TUP_ALL[:, j], j]
                    Mx = Mx + X.max(axis=(2, 4))
                k = np.unravel_index(int(np.argmax(Mx)), Mx.shape)
                if best is None or Mx[k] > best[0]:
                    best = (float(Mx[k]), ai, k)
            ub_t = [int(x) for x in SP.TUP_ALL[best[2][3]]]
            # best node given the preferred tuple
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
            out("(b) the best node of the split read: WS per bin at its "
                "posterior mode " + '/'.join(f"{WS_J[w]:g}" for w in pref)
                + f" km/s; given it: amplitude {ag[ab]:g}, FC {FCN[fc]:g}, FF "
                f"index {ff}, KW index {kw}; " + ', '.join(
                    f"Q{q + 1} FPM {FPM_J[node[q][0]]:g} SQ index {node[q][1]}"
                    for q in CLEAN)
                + ". Unconditional best node: tuple " + '/'.join(
                    f"{WS_J[w]:g}" for w in ub_t)
                + f", amplitude {ag[best[1]]:g}, FC {FCN[best[2][0]]:g}, FF "
                f"index {best[2][1]}, KW index {best[2][2]} ("
                + ('the same node' if (ub_t == pref and best[1] == ab and
                                       tuple(best[2][:3]) == (fc, ff, kw))
                   else 'DIFFERS from the node used') + ")")
            lp = (np.load(f['l9i'], mmap_mode='r'),
                  np.load(f['l9j'], mmap_mode='r'))
            maxdiff = 0.0
            for b in range(NB):
                NVb, NGb = len(VE) - 1, len(GE) - 1
                obs2 = np.zeros((NVb, NGb))
                e02 = np.zeros((NVb, NGb))
                ep2 = np.zeros((NVb, NGb))
                gain2 = np.zeros((NVb, NGb))
                ref = 0.0
                norms = []
                for q in CLEAN:
                    pi, si = node[q]
                    l0 = lpp_at(lp, ab, q, fc, ff, pi, kw, si, 0, b)
                    lpr = lpp_at(lp, ab, q, fc, ff, pi, kw, si, pref[b], b)
                    assert np.isfinite(l0).all() and np.isfinite(lpr).all()
                    norms += [float(np.exp(l0).sum()), float(np.exp(lpr).sum())]
                    h = H[q, b]
                    n = h.sum()
                    obs2 += h
                    e02 += n*np.exp(l0)
                    ep2 += n*np.exp(lpr)
                    gain2 += h*(lpr - l0)
                    ref += (ALLb[ab, q, fc, ff, pi, kw, si, pref[b], b]
                            - ALLb[ab, q, fc, ff, pi, kw, si, 0, b])
                dd = abs(gain2.sum() - ref)
                maxdiff = max(maxdiff, dd)
                tg = gain2.sum()
                out(f"  separation {SBN[b]} kAU, preferred WS {WS_J[pref[b]]:g}"
                    f"; model probabilities sum to {min(norms):.12f}-"
                    f"{max(norms):.12f}; total gain {tg:+.4f} "
                    f"(split reader {ref:+.4f})")
                out("    share of the total gain by angle group: " + ', '.join(
                    f"{GE[g]:g}-{GE[g + 1]:g} deg {gain2[:, g].sum()/tg:.4f} "
                    f"({gain2[:, g].sum():+.3f})" for g in range(NGb)))
                vtable(f"all angle groups", obs2.sum(axis=1), e02.sum(axis=1),
                       ep2.sum(axis=1), gain2.sum(axis=1), VE, cstat[b])
                for g in range(NGb):
                    vtable(f"angle group {GE[g]:g}-{GE[g + 1]:g} deg",
                           obs2[:, g], e02[:, g], ep2[:, g], gain2[:, g], VE,
                           cstat[b])
                out(f"    ratio preferred WS / median v_c of the bin: "
                    f"{WS_J[pref[b]]/cstat[b]:.4f}")
            del lp
            check(f"B-{name}", maxdiff <= 1e-9,
                  f"{name}: gains summed over velocity bins, angle groups and "
                  f"strata equal the difference of the split reader's per-bin "
                  f"lnL: largest |difference| {maxdiff:.2e} (bar 1e-9)")
            out('')

    nbad = [n for n, ok in CHECKS if not ok]
    out(f"done ({(time.time() - t0) / 60:.1f} min)")
    out(f"checks: {len(CHECKS) - len(nbad)} of {len(CHECKS)} PASS"
        + (f"; FAILED: {', '.join(nbad)}" if nbad else ''))
    with io.open(outabs, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(lines) + '\n')
    print(f"saved: {outp}")
    sys.exit(1 if nbad else 0)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--leg':
        leg(sys.argv[2])
    else:
        main()
