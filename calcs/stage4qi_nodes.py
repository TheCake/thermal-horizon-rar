"""Stage 4QI, the amplitude nodes of the stored model tables (helper 17, 2026-12-16).
DESCRIPTION ADDED AFTER THE LOOK of calcs/stage4qi_look.py (data/stage4qi_look.txt); not in a
plan; no line, no verdict word. Describes the forward model's tables, not the sky; moves no
credence. Stored EDR3 tables only; no fit; no GPU; no DR4 file.

  0. identity: S(0, 0.3) and S(0, 0.5) (mean over the ten splits) against data/stage4qi_look.txt
     to 5e-4; stops on a failure.
  i. C2(a) = sum N d2X d2Y / pbar, d2 = p(a) - (p(a-0.1) + p(a+0.1))/2, a = 0.1 ... 1.1, mean and
     spread over the ten splits; beside it the six-population table squared with itself (own).
 ii. the nodes on each side of the 9I/9J boundary (0.6 and 0.7); S(0.5,0.6), S(0.6,0.7),
     S(0.7,0.8).
iii. r(a) = cross product of d2 between two single populations / geometric mean of their own
     products, averaged over the fifteen pairs. (iii') the same for the first differences
     d1 = p(a+0.1) - p(a) (not asked, marked).
 iv. NOT ASKED, marked: the time at which each orbit is read, in units of its own radial period.
     The GPU kernel (calcs/stage2b_population.py:28-29, :51) integrates for n_orbits*spo +
     uph*spo steps of P/spo with P = sqrt(a^3/M), the NEWTONIAN period, from pericenter, for
     every amplitude. Here, for orbits of population 31 drawn as in build_pop
     (stage9i_finealpha.py:286-303, the first draws only) with the eccentricity law e_of_x
     (:367-374) at (1.05, 0.15), the radial period under the force (1 + a(B-1)) g_N is computed
     by quadrature (the boost read as in vp_c, :384), and the read phase
     phi = frac((8 + uph) P_N / P_rad) is summarised per amplitude. At amplitude 0 phi is uniform.

Cross products as in calcs/stage4qi_look.py: X = three populations containing 31, Y = the other
three; pbar = six-population table at the reference node, amplitude 0; N = real pairs of the
stratum and separation bin; nuisances held at the reference node.

Run from the repository root:  py -X utf8 calcs/stage4qi_nodes.py
Output data/stage4qi_nodes.txt (refuses to overwrite)."""
import datetime
import gc
import io
import itertools
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
OUTP = os.path.join(ROOT, 'data', 'stage4qi_nodes.txt')
LOOK = os.path.join(ROOT, 'data', 'stage4qi_look.txt')
T0 = time.time()

SHAPE = (13, 6, 2, 8, 4, 4, 4)          # (A, FC, FF, FPM, KW, SQ, WS), as calcs/stage4qi_look.py
AG = np.round(np.arange(13)*0.1, 1)
FC, FF, KW, WS = 1, 0, 2, 1
FPM = {0: 5, 1: 2, 2: 2}
SQ = {0: 0, 1: 1, 2: 2}
NQB = {0: [2203, 835, 399, 81], 1: [2372, 736, 356, 54], 2: [2635, 602, 242, 38]}
NSB, NV, NG = 4, 20, 6
NC = NSB*NV*NG
TOL_ID = 5e-4
LINES = []


def out(s=''):
    print(s, flush=True)
    LINES.append(s)


def row(a, fc, ff, fpm, kw, sq, ws):
    return int(np.ravel_multi_index((a, fc, ff, fpm, kw, sq, ws), SHAPE))


def ms(v):
    v = np.asarray(v, float)
    return float(v.mean()), float(v.std(ddof=1))


# ------------------------------------------------------------ part iv helpers
def load_tab(path):
    # verbatim from calcs/stage9i_finealpha.py:137-140
    t = np.load(path); y, b = t[0][::-1], t[1][::-1]
    lny = np.log(y); lny_u = np.linspace(lny[0], lny[-1], 512)
    return lny_u, np.interp(lny_u, lny, b)


def phase_part():
    GM = 4*np.pi**2; A0_CAN = 7.99e-7       # stage9i_finealpha.py:135
    LNY_U, TAB_S = load_tab(os.path.join(ROOT, 'data', 'efe_boost_simple_g1p2.npy'))
    _, TAB_B = load_tab(os.path.join(ROOT, 'data', 'efe_boost_be_g1p2.npy'))
    N = 500_000
    rng = np.random.default_rng(31)          # the first draws of build_pop(31), in order
    u = rng.random(N); lo, hi, g = 0.15, 60.0, -0.6
    a_s = ((lo**g + u*(hi**g - lo**g))**(1/g))*1e3
    u_e = rng.random(N)
    rng.random(N)                            # psi0
    rng.normal(size=(N, 3))                  # nrm
    M_s = 0.6 + 1.8*rng.random(N)
    uph = rng.random(N)
    rng.normal(size=(N, 3))                  # los
    u_mix = rng.random(N)
    eta, wr = 1.05, 0.15
    al = np.interp(np.log10(a_s), np.log10([100, 500, 1000, 50000]), [0.6, 1.0, eta, eta])
    e_pow = 0.95*u_e**(1/(1+al))
    erf = 0.95
    e_rad = erf + (0.995-erf)*u_e
    e_s = np.where(u_mix < wr, e_rad, e_pow)
    sel = np.where((a_s >= 2e3) & (a_s < 20e3))[0]
    sub = sel[np.random.default_rng(17).choice(len(sel), 8000, replace=False)]
    a, e, M, up = a_s[sub], e_s[sub], M_s[sub], uph[sub]
    rp, ra = a*(1-e), a*(1+e)
    PN = np.sqrt(a**3/M)
    # theta nodes (midpoints); r = c - h cos(theta)
    K = 128
    th = (np.arange(K) + 0.5)*np.pi/K
    c, h = 0.5*(ra+rp), 0.5*(ra-rp)
    R = c[:, None] - h[:, None]*np.cos(th)[None, :]
    xg, wg = np.polynomial.legendre.leggauss(32)

    def dphi(rlo, rhi, tab):
        # integral of bst gN dr from rlo to rhi in ln r (as vp_c, :379-385), arrays (n, k)
        lo_, hi_ = np.log(rlo), np.log(rhi)
        lr = 0.5*(hi_-lo_)[..., None]*xg + 0.5*(hi_+lo_)[..., None]
        r = np.exp(lr)
        gN = GM*M.reshape(M.shape + (1,)*(r.ndim-1))/r**2
        bst = np.interp(np.log(gN/A0_CAN), LNY_U, tab, right=1.0)
        return np.sum(wg*bst*gN*r, axis=-1)*0.5*(hi_-lo_)

    RP = np.broadcast_to(rp[:, None], R.shape)
    one = np.ones_like(TAB_S)
    PhN_r = dphi(RP, R, one); PhN_a = dphi(rp, ra, one)
    res = {}
    for law, TAB in (('simple', TAB_S), ('BE', TAB_B)):
        Ph1_r = dphi(RP, R, TAB); Ph1_a = dphi(rp, ra, TAB)
        rows = []
        for ai, am in enumerate(AG):
            dr_ = PhN_r + am*(Ph1_r - PhN_r)       # bst_a = 1 + a(B - 1) is linear in a
            da_ = PhN_a + am*(Ph1_a - PhN_a)
            vp2 = 2*da_/(1 - (rp/ra)**2)
            vr2 = vp2[:, None]*(1 - (rp[:, None]/R)**2) - 2*dr_
            gq = vr2/((R - rp[:, None])*(ra[:, None] - R))
            Prad = 2*np.sum(1/np.sqrt(np.maximum(gq, 1e-300)), axis=1)*np.pi/K
            rr = PN/Prad
            phi = np.mod((8 + up)*rr, 1.0)
            near = np.mean((phi < 0.1) | (phi >= 0.9))
            cs = np.mean(np.cos(2*np.pi*phi))
            rows.append((am, np.percentile(8*(rr-1), [10, 50, 90]), near, cs,
                         np.mean(np.mod(8*(rr-1), 1.0) < 0.25)))
        res[law] = rows
    return res, len(sel)


def main():
    if os.path.exists(OUTP):
        raise SystemExit('output exists: ' + OUTP)
    out('STAGE 4QI, the amplitude nodes of the stored model tables (calcs/stage4qi_nodes.py; run '
        + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC') + ').')
    out('DESCRIPTION ADDED AFTER THE LOOK (data/stage4qi_look.txt); not in a plan. Describes the '
        'forward model\'s tables, not the sky; moves no credence. Stored EDR3 tables only; no fit; '
        'no GPU; no DR4 file.')
    out('Notation as data/stage4qi_look.txt: cross products over the ten splits (X contains 31), '
        'weight N/pbar with pbar the six-population table at the reference node, amplitude 0; '
        'own = six-population table with itself. Nodes 0-0.6 from the 9I tables, 0.7-1.2 from 9J.')
    import stage4qi_read as QI
    G2 = QI.G2
    look = io.open(LOOK, encoding='utf-8').read()
    Nw = np.concatenate([np.repeat(np.asarray(NQB[q], float), NV*NG) for q in QI.CLEAN])
    splits = [(x, tuple(p for p in QI.POPS if p not in x))
              for x in itertools.combinations(QI.POPS, 3) if QI.POPS[0] in x]
    assert len(splits) == 10
    pairs = list(itertools.combinations(QI.POPS, 2))
    assert len(pairs) == 15
    nfail = 0
    for law in QI.FAMS:
        P = {}
        for p in QI.POPS:
            tag = QI.tag_of(law, p)
            f = G2.files31(tag, law, 'data', seed=p)
            T = QI.load_single(dict(law=law, pop=p, tag=tag, f=f, w=QI.W_I, id='x', lab=tag))
            assert tuple(T['shp']) == (13, 4) + SHAPE[1:], T['shp']
            M = np.zeros((13, 3*NC))
            for k, q in enumerate(QI.CLEAN):
                m = T['mats'][q]
                assert m.shape == (int(np.prod(SHAPE)), NC), m.shape
                for a in range(13):
                    r = row(a, FC, FF, FPM[q], KW, SQ[q], WS)
                    assert not T['skip'][q][r].any()
                    M[a, k*NC:(k + 1)*NC] = np.exp(m[r])
            del T
            gc.collect()
            P[p] = M
        P6 = sum(P[p] for p in QI.POPS)/6.0
        pbar = P6[0]
        assert np.all(pbar > 0)
        w = Nw/pbar
        PX = [sum(P[p] for p in xs)/3.0 for xs, ys in splits]
        PY = [sum(P[p] for p in ys)/3.0 for xs, ys in splits]
        out('')
        out('==================== [%s] (tables loaded, %.0f s)' % (law, time.time() - T0))

        def S(i, j):
            v = [float(np.sum(w*(X[j]-X[i])*(Y[j]-Y[i]))) for X, Y in zip(PX, PY)]
            own = float(np.sum(w*(P6[j]-P6[i])**2))
            return ms(v) + (own,)

        # 0. identity
        for a in (3, 5):
            mm = re.search(r'\[' + law + r'\] a 0\.%d: S ([\d.]+)' % a, look)
            ref = float(mm.group(1))
            mine = S(0, a)[0]
            ok = abs(mine - ref) <= TOL_ID
            nfail += (not ok)
            out('  %s identity S(0, 0.%d): %.5f, data/stage4qi_look.txt %s, |difference| %.1e (bar %.0e)'
                % ('PASS' if ok else 'FAIL', a, mine, mm.group(1), abs(mine - ref), TOL_ID))
        if nfail:
            out('identity FAILED: stopped')
            break

        # i. second differences
        def d2(M_, a):
            return M_[a] - 0.5*(M_[a-1] + M_[a+1])

        out('  (i) C2(a) = sum N d2X d2Y / pbar, d2 = p(a) - (p(a-0.1)+p(a+0.1))/2; mean +- sd over the '
            'ten splits; own; beside: the neighbour steps S(a-0.1,a), S(a,a+0.1) (cross, mean)')
        C2 = {}
        for a in range(1, 12):
            v = [float(np.sum(w*d2(X, a)*d2(Y, a))) for X, Y in zip(PX, PY)]
            mu, sd = ms(v)
            own = float(np.sum(w*d2(P6, a)**2))
            C2[a] = (mu, sd, own)
            sl, sr = S(a-1, a)[0], S(a, a+1)[0]
            out('    a %.1f%s  C2 %8.3f +- %6.3f   own %8.3f   steps %7.3f | %7.3f   C2/mean step %.2f'
                % (AG[a], ' *' if a in (6, 7) else '  ', mu, sd, own, sl, sr, mu/(0.5*(sl+sr))))
        out('    (* = a node whose stencil crosses the 9I/9J boundary between 0.6 and 0.7)')

        # ii. the boundary
        out('  (ii) at the 9I/9J boundary')
        for a in (6, 7):
            mu, sd, own = C2[a]
            out('    C2(%.1f) = %.3f +- %.3f (own %.3f); stencil %.1f, %.1f, %.1f'
                % (AG[a], mu, sd, own, AG[a-1], AG[a], AG[a+1]))
        for i, j in ((4, 5), (5, 6), (6, 7), (7, 8), (8, 9)):
            mu, sd, own = S(i, j)
            out('    S(%.1f, %.1f) = %8.3f +- %6.3f   own %8.3f%s' % (AG[i], AG[j], mu, sd, own,
                '   <- crosses the boundary' if (i, j) == (6, 7) else ''))

        # iii. correlation between single populations
        out('  (iii) r(a) of d2 between single populations: cross / sqrt(own_p own_q), mean over the '
            'fifteen pairs [min, max]; own_p = sum N d2_p^2 / pbar (median over the six)')
        for a in range(1, 12):
            D = {p: d2(P[p], a) for p in QI.POPS}
            sq = {p: float(np.sum(w*D[p]**2)) for p in QI.POPS}
            rs = [float(np.sum(w*D[p]*D[q]))/np.sqrt(sq[p]*sq[q]) for p, q in pairs]
            out('    a %.1f  r %.3f [%.3f, %.3f]   own single median %.3f'
                % (AG[a], np.mean(rs), np.min(rs), np.max(rs), np.median(list(sq.values()))))
        out('  (iii\') NOT ASKED, marked: the same for the first differences d1 = p(a+0.1) - p(a)')
        for a in range(0, 12):
            D = {p: P[p][a+1] - P[p][a] for p in QI.POPS}
            sq = {p: float(np.sum(w*D[p]**2)) for p in QI.POPS}
            rs = [float(np.sum(w*D[p]*D[q]))/np.sqrt(sq[p]*sq[q]) for p, q in pairs]
            out('    %.1f->%.1f  r %.3f [%.3f, %.3f]' % (AG[a], AG[a+1], np.mean(rs), np.min(rs),
                                                         np.max(rs)))
        del P, PX, PY, P6
        gc.collect()

    if not nfail:
        out('')
        out('==================== (iv) NOT ASKED, marked: the read phase of the orbits')
        out('  8000 orbits of population 31 with semimajor axis 2-20 kAU (of %s in that range); '
            'phi = frac((8 + uph) P_N / P_rad); at amplitude 0 phi is uniform: share within 0.1 of '
            'pericenter 0.200, mean cos(2 pi phi) 0. 8(r-1) with r = P_N / P_rad: the number of '
            'extra radial periods completed by the read time. "frac<0.25" = share of orbits with '
            'frac(8(r-1)) < 0.25 (the read window sits just after pericenter).')
        res, nsel = phase_part()
        LINES[-1] = LINES[-1] % nsel
        for law in ('simple', 'BE'):
            out('  [%s]' % law)
            for am, pc, near, cs, fr in res[law]:
                out('    a %.1f  8(r-1) p10 %.3f p50 %.3f p90 %.3f   share near pericenter %.4f   '
                    'mean cos %+.4f   frac<0.25 %.3f' % (am, pc[0], pc[1], pc[2], near, cs, fr))
    out('')
    out('identity: %s; run time %.0f s' % ('PASS' if not nfail else 'FAIL', time.time() - T0))
    io.open(OUTP, 'w', encoding='utf-8', newline='\n').write('\n'.join(LINES) + '\n')


if __name__ == '__main__':
    main()
