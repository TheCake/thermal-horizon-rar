"""DR4 Test 3, descriptive read: what each quality quartile of the fits is
made of. A plain table, no model in it.

The sample, the quartiles and the velocities come from the project's own
functions: t3_load('dr4', 'table') and t3_strata (calcs/dr4_t3_loader.py),
which run the builder calcs/dr4_t3_build.py. The env decides which pull
directory is read (T3_MATCH, T3_VEL, T3_PULLDIR, as for the fits); the
script refuses to run when T3_QMEM or T3_PLX is set, because the table
describes the quartiles of the main fits.

Per quality quartile 1 to 4 (the masks of t3_strata) and for all kept
pairs: number of pairs; G magnitude of the fainter component (EDR3
catalogue); the observation-side velocity error sigma_O of the fits (per
axis, km/s) and the same in the unit of the scaled velocity vt_d; medians
of separation, distance (EDR3 pair parallax) and total mass; shares of vt_d
above 1.4142, 2.0 and 3.0, also split at the median scaled error of all
kept pairs; counts per separation bin of the loader; the quartile against
the quartile under the EDR3-ruwe membership (the rule of the builder's
_qmem_edr3, env switch not set); the share of pairs with a counterpart
whose astrometry_origin is not the most common one.

Test 3 has stopped: no letter fires and no credence moves.

    py -X utf8 calcs/dr4_t3_quart_comp.py <output path>
"""
import io
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dr4_t3_build as BLD  # noqa: E402
import dr4_t3_loader as LDR  # noqa: E402

ENV = ('T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_QMEM', 'T3_PLX')
THR = (1.4142, 2.0, 3.0)
L = []


def P(s=''):
    print(s)
    L.append(s)


def pct(a, q=(16, 50, 84)):
    return np.percentile(a, q) if len(a) else np.full(len(q), np.nan)


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    outpath = sys.argv[1]
    if os.environ.get('T3_QMEM') or os.environ.get('T3_PLX'):
        print('refused: T3_QMEM or T3_PLX is set; this table describes the '
              'quartiles of the main fits (both unset)')
        return 2
    from astropy.io import fits
    d = fits.open(LDR.CATALOGUE, memmap=False)[1].data

    # the builder's match result, recorded as it runs inside t3_load (the
    # loader returns no counterpart index; item 8 needs it)
    rec = {}
    match0 = BLD.match

    def match_rec(up, A, *a, **k):
        M = match0(up, A, *a, **k)
        rec['M'], rec['A'] = M, A
        return M
    BLD.match = match_rec
    real_out = sys.stdout
    sys.stdout = io.StringIO()            # the build's lines: kept apart
    try:
        Ld = LDR.t3_load('dr4', 'table', d=d)
    finally:
        said, sys.stdout = sys.stdout.getvalue(), real_out
        BLD.match = match0
    Q = LDR.t3_strata(Ld)

    P("DR4 Test 3, descriptive read: what each quality quartile is made of, "
      + time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()))
    P("DESCRIPTIVE READ (dated addition of 2026-12-08 to PREREG-DR4-T3T4.md): "
      "Test 3 has stopped under its lost-pair rule and contributes 0; no "
      "letter fires and no credence moves.")
    P("archive jobs of the pulls: data/dr4_t3_jobs.json")
    P("env: " + ', '.join(f"{k}={os.environ.get(k, '(unset)')}" for k in ENV))
    P(f"pull directory read: {os.environ.get('T3_PULLDIR', LDR.PULLDIR)}; "
      f"velocity source: {Ld.get('vel_source')}; quality statistic: "
      f"{Ld.get('stat')}")
    P("lines printed by the builder:")
    for s in said.split('\n'):
        if s.strip():
            P("    " + s)
    if not Ld.get('has_vel'):
        P("no velocities (pull B absent): nothing to describe")
        P("checks of this script: FAIL")
        io.open(outpath, 'w', encoding='utf-8', newline='\n').write(
            '\n'.join(L) + '\n')
        return 1

    ok = Ld['ok']
    n = int(ok.sum())
    rows_k = np.nonzero(ok)[0]
    s_d, Mtot_d, vt_d = Ld['s_d'], Ld['Mtot_d'], Ld['vt_d']
    sig_O = Ld['sig_O']
    # velocity scale of vt_d [km/s]: the denominator of vt_d in
    # LDR._arrays (L144), copied
    vscale = (0.9417*np.sqrt(Mtot_d/s_d))
    sig_Os = sig_O/vscale
    # EDR3 pair parallax as in LDR._arrays (L100); without T3_PLX it is
    # the parallax of the velocity scale
    plx = (0.5*(d['parallax1']+d['parallax2']))[ok]
    dist = 1000.0/plx
    Gf = np.maximum(d['phot_g_mean_mag1'], d['phot_g_mean_mag2'])[ok]
    QM = Q['qmasks']
    groups = [(f"quartile {i+1}", QM[i]) for i in range(4)] + \
             [("all kept pairs", np.ones(n, dtype=bool))]
    checks = []

    P()
    P(f"kept pairs: {n}")
    P()
    P("1-4. PAIRS, FAINTER G, sigma_O, SEPARATION, DISTANCE, MASS "
      "(16% / median / 84%; medians only for the last three)")
    P("  group            pairs | G fainter (EDR3)      | sigma_O per axis "
      "[km/s]   | sigma_O / velocity scale | sep [kAU] dist [pc] mass [Msun]")
    for name, m in groups:
        g, e, es = pct(Gf[m]), pct(sig_O[m]), pct(sig_Os[m])
        P(f"  {name:<15} {int(m.sum()):6d} | {g[0]:6.2f} {g[1]:6.2f} "
          f"{g[2]:6.2f} | {e[0]:7.4f} {e[1]:7.4f} {e[2]:7.4f} | "
          f"{es[0]:7.4f} {es[1]:7.4f} {es[2]:7.4f} | {np.median(s_d[m]):8.3f} "
          f"{np.median(dist[m]):8.2f} {np.median(Mtot_d[m]):8.3f}")
    P("  velocity scale = 0.9417*sqrt(total mass / separation in kAU) km/s, "
      "the denominator of the scaled velocity vt_d in the loader")

    med = float(np.median(sig_Os))
    lo, hi = sig_Os <= med, sig_Os > med
    P()
    P(f"5. SCALED VELOCITY vt_d: share above {THR[0]}, {THR[1]}, {THR[2]}; "
      f"then split at the median scaled error of all kept pairs "
      f"({med:.5f}): at or below it, above it")
    for name, m in groups:
        parts = []
        for tag, c in (('all', m), ('error at or below median', m & lo),
                       ('error above median', m & hi)):
            k = int(c.sum())
            sh = [float(np.mean(vt_d[c] > t)) if k else float('nan')
                  for t in THR]
            parts.append(f"{tag} ({k}): " + ' '.join(f"{x:.4f}" for x in sh))
        P(f"  {name:<15} " + ' | '.join(parts))

    P()
    P(f"6. PAIRS PER SEPARATION BIN (kAU) {[list(b) for b in LDR.SBINS]}")
    for name, m in groups:
        cnt = [int(np.sum(m & (s_d >= b[0]) & (s_d < b[1]))) for b in LDR.SBINS]
        P(f"  {name:<15} {cnt}  (sum {sum(cnt)})")

    # 7. EDR3-ruwe membership: the builder's _qmem_edr3 (edges over the
    # kept pairs, quartile by _quart); its lines are printed below
    idx = np.nonzero(BLD.frozen(d))[0]
    qe_f = np.maximum(np.asarray(d['ruwe1'][idx], dtype=np.float64),
                      np.asarray(d['ruwe2'][idx], dtype=np.float64))
    qs_f = np.percentile(qe_f, [25, 50, 75])        # as in build (L481-483)
    Ar = dict(ok=ok, pick=lambda *names: np.asarray(
        d[[x for x in names if x in d.columns.names][0]], dtype=np.float64))
    qlines = []
    qe = BLD._qmem_edr3(Ar, Ld['qual'], qs_f, qlines.append)
    qE = BLD._quart(qe, np.percentile(qe, [25, 50, 75]))
    qD = np.full(n, -1)
    for i, m in enumerate(QM):
        qD[m] = i
    T = np.zeros((4, 4), dtype=int)
    for i in range(4):
        for j in range(4):
            T[i, j] = int(np.sum((qD == i) & (qE == j)))
    P()
    P("7. QUARTILE OF THE FITS (rows) AGAINST THE QUARTILE UNDER THE EDR3-RUWE "
      "MEMBERSHIP (columns); the rule of the builder's _qmem_edr3, env switch "
      "not set; its lines:")
    for s in qlines:
        P("    " + s)
    P("  " + ' ' * 15 + ''.join(f"{'EDR3 q' + str(j+1):>10}" for j in range(4))
      + f"{'row sum':>10}")
    for i in range(4):
        P(f"  {'quartile ' + str(i+1):<15}"
          + ''.join(f"{T[i, j]:10d}" for j in range(4)) + f"{T[i].sum():10d}")
    P(f"  pairs on the diagonal: {int(np.trace(T))} of {n}")

    # 8. astrometry_origin of the counterparts of the kept pairs
    P()
    M, A = rec.get('M'), rec.get('A')
    pos = np.searchsorted(idx, rows_k)
    if M is None or not np.array_equal(idx[pos], rows_k):
        P("8. counterpart indices not recorded: FAIL")
        checks.append(('counterparts of the kept pairs found', False))
    else:
        cp1, cp2 = M['cp'][2*pos], M['cp'][2*pos + 1]
        c8 = all(np.array_equal(Ld['rows'][nm + c][rows_k],
                                np.asarray(A[nm])[cc], equal_nan=True)
                 for nm in ('pmra_error', 'pmdec_error')
                 for c, cc in (('1', cp1), ('2', cp2)))
        checks.append(('counterparts recorded here give the error columns the '
                       'build used', c8))
        if 'astrometry_origin' not in A:
            P("8. astrometry_origin: column absent in pull A")
        else:
            vm = np.ma.asarray(A['astrometry_origin'])
            lab = np.where(np.ma.getmaskarray(vm), 'null',
                           np.asarray(vm.data).astype(str))
            l1, l2 = lab[cp1], lab[cp2]
            vals, cts = np.unique(np.concatenate([l1, l2]), return_counts=True)
            mode = vals[np.argmax(cts)]
            P(f"8. COUNTERPART astrometry_origin, labels over the {2*n} "
              f"components: { {str(v): int(c) for v, c in zip(vals, cts)} }; "
              f"most common: {mode}")
            others = [v for v in vals if v != mode]
            P("  share of pairs with at least one component whose label is "
              "not the most common one (any other; then by label)")
            for name, m in groups:
                anyo = m & ((l1 != mode) | (l2 != mode))
                k = int(m.sum())
                parts = [f"any other {int(anyo.sum())} "
                         f"({anyo.sum()/k if k else float('nan'):.4f})"]
                for v in others:
                    c = m & ((l1 == v) | (l2 == v))
                    parts.append(f"{v}: {int(c.sum())} "
                                 f"({c.sum()/k if k else float('nan'):.4f})")
                P(f"  {name:<15} " + '; '.join(parts))
            if not others:
                P("  (one label only: every share is 0)")

    # checks
    cnts = [int(m.sum()) for m in QM]
    checks += [
        ('quartile counts sum to the number of kept pairs', sum(cnts) == n),
        ('quartile masks are disjoint',
         all(not np.any(QM[i] & QM[j]) for i in range(4)
             for j in range(i+1, 4))),
        ('row sums of the 4 x 4 table equal the quartile counts',
         list(T.sum(axis=1)) == cnts and int(T.sum()) == n),
        ('no NaN in the scaled velocity or the scaled error',
         not (np.any(np.isnan(vt_d)) or np.any(np.isnan(sig_Os)))),
    ]
    P()
    P("CHECKS")
    for name, c in checks:
        P(f"  {name}: {'PASS' if c else 'FAIL'}")
    allok = all(c for _, c in checks)
    P(f"checks of this script: {'PASS' if allok else 'FAIL'}")
    io.open(outpath, 'w', encoding='utf-8', newline='\n').write(
        '\n'.join(L) + '\n')
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main())
