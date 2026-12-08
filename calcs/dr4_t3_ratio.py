# DR4 Test 3, descriptive read (dated addition of 2026-12-08 to
# PREREG-DR4-T3T4.md): the model-free velocity ratios of Section 9, printed
# by calcs/stage4q_perspective.py, on the DR4 proper motions of pull B:
#   sample 1: the pairs matched through gaia_source (A3 (a));
#   sample 2: those of them that the rule of Section 1 as written keeps as
#             well (A3 (d)).
# A description: the selection on EDR3 velocities is not modelled, no
# letter fires and no credence moves. The parallax column of pull B is not
# read here (stage4q takes the catalogue's parallaxes).
#
# Usage (repo root):
#   py -X utf8 calcs/dr4_t3_ratio.py   -> data/dr4_t3_ratio.txt
#   T3_PULLDIR=<EDR3 in pull format> py -X utf8 calcs/dr4_t3_ratio.py <out>
#       identity run: sample 1 is then the frozen sample with its EDR3
#       proper motions and must reproduce data/stage4q_perspective.txt
import io, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ['T3_MATCH'] = 'src'
os.environ['T3_VEL'] = 'pull'
import dr4_t3_build as B
import dr4_t3_loader as LDR

OUT = 'data/dr4_t3_ratio.txt'
PASS_N = (14070, 13329)       # on pull A of DR4 (check M5h)
PASS_ID = (14071, 14071)     # identity run: nothing is lost
L = []


def P(s=''):
    print(s)
    L.append(s)


def main():
    from astropy.io import fits
    pulldir = os.environ.get('T3_PULLDIR', LDR.PULLDIR)
    d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
    pulls = B.read_pulls(pulldir)
    P("DR4 Test 3, descriptive read: model-free velocity ratios on the DR4 "
      "proper motions, " + time.strftime('%Y-%m-%d %H:%M:%S UTC',
                                         time.gmtime()))
    P("DESCRIPTIVE READ (dated addition of 2026-12-08 to PREREG-DR4-T3T4.md): "
      "Test 3 has stopped under its lost-pair rule and contributes 0; no "
      "letter fires and no credence moves.")
    Lb = B.build(d, pulls, out=P)
    if not Lb['has_vel']:
        raise SystemExit("pull B is absent")
    idx = np.nonzero(B.frozen(d))[0]
    k1 = Lb['ok'][idx]
    # pairs kept under the rule of Section 1 as written (as check M5h of
    # calcs/dr4_t3_match_src_gate.py)
    r0 = B.match(B.upload_table(d, B.frozen(d)), pulls['A'],
                 out=lambda *a: None, rule='reg')['reason']
    k0 = (r0[0::2] == '') & (r0[1::2] == '')
    P(f"pairs kept under src {int(k1.sum())}, under the rule of Section 1 "
      f"{int(k0.sum())}, under both {int((k0 & k1).sum())}")
    ident = os.path.normpath(pulldir) != os.path.normpath(LDR.PULLDIR)
    pass_n = PASS_ID if ident else PASS_N
    ref = B._stage4q() if ident else None
    ok = True
    for i, (name, keep, n_pass) in enumerate((
            ('sample 1: pairs matched through gaia_source', k1, pass_n[0]),
            ('sample 2: pairs kept under both matching rules', k0 & k1,
             pass_n[1]))):
        path = os.path.join(pulldir, f'view_s{i + 1}.fits')
        rows = dict(Lb['rows'])
        for nm in ('pmra', 'pmdec', 'pmra_error', 'pmdec_error'):
            for c in ('1', '2'):
                a = np.array(rows[nm + c], dtype=float)
                a[idx[~keep]] = np.nan
                rows[nm + c] = a
        B.view(d, dict(Lb, rows=rows), path)
        txt = B._stage4q(path)
        P()
        P(f"=== {name} ({int(keep.sum())}); output of "
          "calcs/stage4q_perspective.py on its view")
        for s in txt.rstrip('\n').split('\n'):
            P(s)
        n = sum(int(s.split('N=')[1].split()[0]) for s in txt.split('\n')
                if 'median kappa' in s and 'N=' in s)
        good = n == n_pass
        ok &= good
        P(f"check: pairs in the four separation bins {n} (pass: {n_pass}) "
          f"-> {'PASS' if good else 'FAIL'}")
        # the script's own cut on the velocity error, with the view's errors
        # (expression of calcs/stage4q_perspective.py)
        plx = 0.5*(np.asarray(d['parallax1'], dtype=float)
                   + np.asarray(d['parallax2'], dtype=float))
        sig_vp = 4.74047/plx*np.sqrt(
            rows['pmra_error1']**2 + rows['pmdec_error1']**2
            + rows['pmra_error2']**2 + rows['pmdec_error2']**2)
        sv = sig_vp[idx[keep]]
        nf = int((~(sv < 0.03)).sum())
        P(f"  of the {int(keep.sum())} pairs of the view, {nf} do not pass "
          f"the script's own cut sig_vp < 0.03 km/s with the view's "
          f"proper-motion errors (largest sig_vp {np.nanmax(sv):.4f} km/s; "
          f"not finite {int((~np.isfinite(sv)).sum())}); "
          f"{int(keep.sum())} - {nf} = {int(keep.sum()) - nf}")
        if ident:
            a = ref.rstrip('\n').split('\n')
            b = txt.rstrip('\n').split('\n')
            nd = sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))
            ok &= nd == 0
            P(f"identity: lines differing from a fresh run on the catalogue "
              f"{nd} of {len(a)} (pass: 0) -> {'PASS' if nd == 0 else 'FAIL'}")
    out = sys.argv[1] if len(sys.argv) > 1 else OUT
    io.open(out, 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
