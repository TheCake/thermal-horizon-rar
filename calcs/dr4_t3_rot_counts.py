"""DR4 Test 3, descriptive read: the scaled velocities with and without
the turn of the coordinate axes between the two stars (env T3_ROT of
calcs/dr4_t3_loader.py), no model, no fit.

    py -X utf8 calcs/dr4_t3_rot_counts.py <edr3|dr4> <output path>

For `dr4` the environment of the pull is needed (T3_MATCH=src T3_VEL=pull
T3_PULLDIR=...), as for the reader. The script loads the same pairs twice,
with T3_ROT unset and with T3_ROT=1, and prints, by quality quartile and
separation bin: pairs, the median scaled velocity before and after, and
the pairs in the two upper velocity bands (D: VE[14] to VE[15], which
holds the bound limit 1.4142; E: above VE[15]) before and after, with the
number that left and entered band E.

Checks (exit 1 if one fails, after writing the output):
  1 the two loads keep the same pairs, separations, masses and quality
    statistic (exact);
  2 for `dr4`: the histograms of the load with T3_ROT unset equal the D2
    histograms stored with the fitted tables of the round ending at 16.5
    (data/stage9i_tables_t3dyn_31_simple.npz), exact.
"""
import datetime
import io
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
from astropy.io import fits  # noqa: E402
import dr4_t3_loader as LDR  # noqa: E402

REF = 'data/stage9i_tables_t3dyn_31_simple.npz'
L_ = []


def P(s=''):
    L_.append(s)
    print(s, flush=True)


def load(source, d, rot):
    old = os.environ.get('T3_ROT')
    if rot:
        os.environ['T3_ROT'] = '1'
    else:
        os.environ.pop('T3_ROT', None)
    try:
        return LDR.t3_load(source, 'table' if source == 'dr4' else 'scale:1',
                           d=d)
    finally:
        if old is None:
            os.environ.pop('T3_ROT', None)
        else:
            os.environ['T3_ROT'] = old


def main():
    if len(sys.argv) != 3 or sys.argv[1] not in ('edr3', 'dr4'):
        print(__doc__)
        return 2
    source, opath = sys.argv[1], sys.argv[2]
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
    L0, L1 = load(source, d, False), load(source, d, True)
    ok = True
    same = (np.array_equal(L0['ok'], L1['ok'])
            and np.array_equal(L0['s_d'], L1['s_d'])
            and np.array_equal(L0['Mtot_d'], L1['Mtot_d'])
            and np.array_equal(L0['qual'], L1['qual']))
    ok &= same
    S0 = LDR.t3_strata(L0)
    Q, SB, VE = S0['qmasks'], LDR.SBINS, LDR.VE
    s_d, v0, v1 = L0['s_d'], L0['vt_d'], L1['vt_d']
    P(f"DR4 Test 3, descriptive read: scaled velocities without and with "
      f"T3_ROT=1 (no model), source {source}, {stamp}")
    if source == 'dr4':
        P("DESCRIPTIVE READ (dated addition of 2026-12-08 to "
          "PREREG-DR4-T3T4.md): Test 3 has stopped under its lost-pair rule "
          "and contributes 0; no letter fires and no credence moves.")
    P("env: " + ', '.join(f"{k}={os.environ.get(k, '(unset)')}" for k in (
        'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_QMEM', 'T3_PLX')))
    P(f"kept pairs: {int(np.sum(L0['ok']))}; band D = {VE[14]:.4f} to "
      f"{VE[15]:.4f}; band E = above {VE[15]:.4f}")
    P(f"check 1 (same pairs, separations, masses, quality statistic in both "
      f"loads): {'PASS' if same else 'FAIL'}")
    if source == 'dr4':
        ref = np.asarray(np.load(os.path.join(os.path.dirname(_HERE), REF),
                                 allow_pickle=True)['D2'], float)
        c2 = all(np.array_equal(np.asarray(S0['D2'][q][b], float), ref[q, b])
                 for q in range(4) for b in range(len(SB)))
        ok &= c2
        P(f"check 2 (histograms of the load with T3_ROT unset equal the D2 "
          f"of {REF}): {'PASS' if c2 else 'FAIL'}")
    dv = np.abs(v1 - v0)
    P(f"change of the scaled velocity, all kept pairs: median "
      f"{np.median(dv):.5f}, 84% {np.percentile(dv, 84):.5f}, 97.5% "
      f"{np.percentile(dv, 97.5):.5f}, largest {dv.max():.4f}")
    P()
    P("group, separation bin [kAU]: pairs | median before -> after | band D "
      "before -> after | band E before -> after (left, entered)")
    groups = [(f"quartile {q + 1}", Q[q]) for q in range(4)] + \
        [("all kept pairs", np.ones(s_d.size, bool))]
    for name, mq in groups:
        for lo, hi in SB:
            m = mq & (s_d >= lo) & (s_d < hi)
            if not m.sum():
                P(f"  {name:15s} {lo:>4}-{hi:<4}: no pairs")
                continue
            e0, e1 = v0[m] > VE[15], v1[m] > VE[15]
            d0 = (v0[m] > VE[14]) & ~e0
            d1 = (v1[m] > VE[14]) & ~e1
            P(f"  {name:15s} {lo:>4}-{hi:<4}: {int(m.sum()):5d} | "
              f"{np.median(v0[m]):.4f} -> {np.median(v1[m]):.4f} | "
              f"{int(d0.sum())} -> {int(d1.sum())} | {int(e0.sum())} -> "
              f"{int(e1.sum())} ({int((e0 & ~e1).sum())}, "
              f"{int((~e0 & e1).sum())})")
    # --- the size of the geometric terms that scale as (systemic tangential
    # velocity) x (angular separation): the depth term (the two stars are at
    # different distances, unknown per pair) has this size times the ratio
    # of line-of-sight to projected separation. kappa_geo = v_t*theta over
    # the velocity scale; catalogue (EDR3) parallaxes and proper motions.
    f8 = lambda k_: np.asarray(d[k_], dtype=np.float64)[L0['ok']]  # noqa: E731
    plx = 0.5*(f8('parallax1') + f8('parallax2'))
    pms = 0.5*np.hypot(f8('pmra1') + f8('pmra2'), f8('pmdec1') + f8('pmdec2'))
    kgeo = (4.74047/plx*pms)*(f8('sep_AU')*plx/2.06265e8) \
        / (0.9417*np.sqrt(L0['Mtot_d']/s_d))
    P()
    P("kappa_geo = (systemic tangential velocity) x (angular separation) / "
      "velocity scale, 16% / 50% / 84% by separation bin:")
    for lo, hi in SB:
        m = (s_d >= lo) & (s_d < hi)
        P(f"  {lo:>4}-{hi:<4}: " + ' / '.join(
            f"{v:.4f}" for v in np.percentile(kgeo[m], [16, 50, 84])))
    wide = s_d >= 6
    kmed = float(np.median(kgeo[wide]))
    P(f"pairs beyond 6 kAU, split at their median kappa_geo ({kmed:.4f}); "
      f"velocities with T3_ROT=1:")
    P("group: pairs lower | upper half ; above the band-E edge lower | upper "
      "; median scaled velocity lower | upper")
    groups2 = groups[:4] + [("quartiles 1 to 3", Q[0] | Q[1] | Q[2])] \
        + groups[4:]
    for name, mq in groups2:
        lo_ = mq & wide & (kgeo <= kmed)
        hi_ = mq & wide & (kgeo > kmed)
        P(f"  {name:16s}: {int(lo_.sum()):4d} | {int(hi_.sum()):4d} ; "
          f"{int((v1[lo_] > VE[15]).sum())} | "
          f"{int((v1[hi_] > VE[15]).sum())} ; "
          f"{np.median(v1[lo_]):.4f} | {np.median(v1[hi_]):.4f}")
    P()
    P(f"checks of this script: {'PASS' if ok else 'FAIL'}")
    os.makedirs(os.path.dirname(os.path.abspath(opath)), exist_ok=True)
    io.open(opath, 'w', encoding='utf-8', newline='\n').write(
        '\n'.join(L_) + '\n')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
