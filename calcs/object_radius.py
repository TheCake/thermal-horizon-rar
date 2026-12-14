"""object_radius.py: where along the curve does the law fall short?
(OBJECT-TABLE.md, addition of 2026-12-14, section R)

For each first-half disk of the band 66.2 < V <= 163 km/s: the residual of every point, log10 of the observed
acceleration minus log10 of the predicted one; predicted = g_N nu(g_N/a0) with the standard function, a0 = 1.2e-10
m/s2, the catalogue's weights (stellar disk 0.5 and bulge 0.7 at 3.6 micron as the engine holds them, the galaxy's
own factor 1, the set's factor 1) and no offset. The points of a curve are those of the August engine, the ones the
fits use. Each curve is split at the median radius of its points (a point at or below the median radius is inner, so
the middle point of an odd number goes to the inner half); I and O are the medians of the residuals of the two
halves. The comparison group is matched in speed: for each of the nine gas-dominated disks that ask (own disk factor
10**own0 above 2), the three band disks that do not ask nearest to it in log10 V (ties by name; a disk may serve
more than once). The line is read on I' and O': the median over the nine of I, and of O, minus the median of the
same over the 27 matched entries.

Before anything is read, the residuals of this script must reproduce the fit of calcs/object_own.py: for each of the
41 band disks, with the standard function and with ours, -2 ln L of the galaxy at each grid value of its own factor
is rebuilt point by point from the residuals and set against the table of calcs/object_own.py, and the own factor
found from the rebuilt table is set against data/object_own.csv.

first half of the object table only; no measure of a locked disk is computed, printed or written. The scatter of
each kind is a parameter of the set (both halves in aggregate); it is refitted with the function of
calcs/object_own.py, as calcs/object_thin.py does, for the identity check alone, and must equal the values on record.

usage, from the repository root:
    py -I -X utf8 calcs/object_radius.py data/object_table.csv data/object_own.csv data/object_radius.txt
"""
import csv
import importlib.util
import math
import os
import statistics
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


OO = module('object_own')
OT, S2, SB = OO.OT, OO.S2, OO.SB
DGRID, A0H, SIGMA = OO.DGRID, OO.A0H, OO.SIGMA

VLO, VHI = 66.2, 163.0                      # the band, km/s
A0 = 10**A0H                                # the form of calcs/object_own.py (a0 = 10**la0, la0 = log10(1.2e-10))
INNER, FLAT, WHOLE = 0.05, 0.04, 0.05       # the line's three numbers, dex
NMATCH, SEED, NDRAW = 3, 1217, 20000
RSPLIT = 2.2                                # the second split, in disk scale lengths
# the scatter of each kind on record (data/object_own.txt, lines 12, 16, 21, 25): (gas-dominated?, dial) -> dex
RECORD = {(1, 0.0): '0.0298', (1, 1.0): '0.0314', (0, 0.0): '0.0425', (0, 1.0): '0.0411'}
WORDS = {'inner': 'THE INNER HALF ONLY (A SHAPE)', 'whole': 'THE WHOLE CURVE', 'undecided': 'UNDECIDED'}


def points(E, g):
    """the points of one galaxy as the instance of seed_bands holds them, with their radii and the width of its offset"""
    cat, _, svec, _ = E['make_instance']([g])
    return dict(gg=E['g_gas'][cat], gd=E['g_dsk'][cat], gb=E['g_bul'][cat], s2=E['sig2'][cat], lg=E['LGOBS0'][cat],
                r=E['rkpc'][cat], sv=float(svec[0]))


def residuals(E, P, factor, lam):
    """log10(observed) - log10(predicted) at every point of one galaxy; predicted = g_N nu(g_N/a0) with
    g_N = gas + factor*disk + bulge; lam 0 is the standard function, lam 1 ours; None where a point has g_N <= 0 or
    nu <= 0.05 (the fit does not allow such a factor)"""
    gN = P['gg'] + factor*P['gd'] + P['gb']
    if np.any(gN <= 0):
        return None
    nv = E['nu_lam'](gN/A0, lam)
    if np.any(nv <= 0.05):
        return None
    return P['lg'] - np.log10(gN*nv)


def statistic(a, P, s_int, delta):
    """-2 ln L of one galaxy from its residuals a: the vertical offset marginalised over its width, the penalty on
    delta added (written from the likelihood of calcs/seed_bands2.py; the sums run point by point)"""
    v = P['s2'] + s_int*s_int
    iv = 1.0/v
    z = np.zeros(len(a), dtype=np.int64)
    Siv, Sa = np.bincount(z, weights=iv)[0], np.bincount(z, weights=a*iv)[0]
    Saa, Slv = np.bincount(z, weights=a*a*iv)[0], np.bincount(z, weights=np.log(v))[0]
    s2 = P['sv']*P['sv']
    if P['sv'] > 1e-4:
        res = Saa - Sa*Sa/(Siv + 1.0/max(s2, 1e-30)) + (Slv + np.log(1.0 + s2*Siv))
    else:
        res = Saa + Slv
    return res + (delta/SIGMA)**2


def split(P, res, cut=None):
    """the medians of the residuals inside and outside and the two numbers of points; cut None = the median radius
    of the points; with a cut given, None unless two points stay on each side"""
    inner = P['r'] <= (np.median(P['r']) if cut is None else cut)
    ni, no = int(inner.sum()), int((~inner).sum())
    if min(ni, no) < (1 if cut is None else 2):
        return None
    return float(np.median(res[inner])), float(np.median(res[~inner])), ni, no


def sets(OWN, band, tag):
    asks = {n: 10**float(OWN[n][tag]) > 2 for n in band}
    nine = [n for n in band if asks[n] and OWN[n]['gas_dominated'] == '1']
    three = [n for n in band if asks[n] and OWN[n]['gas_dominated'] != '1']
    rest = [n for n in band if not asks[n]]
    return nine, three, rest


def matched(n, pool, V):
    """the three disks of the pool nearest to n in log10 V, ties by name"""
    return sorted(pool, key=lambda k: (abs(math.log10(V[k]) - math.log10(V[n])), k))[:NMATCH]


def primes(group, match, I, O):
    """I' and O': the median over the group minus the median over its matched disks counted with their repetitions"""
    mi = [I[k] for n in group for k in match[n]]
    mo = [O[k] for n in group for k in match[n]]
    return (statistics.median(I[n] for n in group) - statistics.median(mi),
            statistics.median(O[n] for n in group) - statistics.median(mo))


def line(ip, op):
    if ip >= INNER and abs(op) <= FLAT:
        return 'inner'
    if ip >= INNER and op >= WHOLE:
        return 'whole'
    return 'undecided'


def load(table_path, own_path):
    """the first-half rows of the two tables, the band and the halves of every name (the split itself)"""
    with open(table_path, encoding='utf-8', newline='') as f:
        rows = [x for x in csv.DictReader(f) if x['kind'] == 'disk']
    ref = {x['name']: x['half'] for x in rows}
    TAB = {x['name']: x for x in rows if x['half'] == 'first'}
    with open(own_path, encoding='utf-8', newline='') as f:
        OWN = {x['name']: x for x in csv.DictReader(f)}
    band = sorted(n for n, x in OWN.items() if x['half'] == 'first' and VLO < float(x['V']) <= VHI)
    assert all(n in TAB for n in band) and len(band) == 41
    return TAB, OWN, band, ref


def engine_rows(E):
    """every disk of the engine with its half, in the order of the split (the order calcs/object_own.py sums in);
    name, engine index and kind only"""
    gd = set(E['GD_LIST'])
    return OT.split('disk', [dict(name=os.path.basename(E['gals'][g]).replace('_rotmod.dat', ''), _g=g, gd=int(g in gd))
                             for g in E['GD_LIST'] + E['DD_LIST']])


def main():
    L = []
    TAB, OWN, band, ref = load(sys.argv[1], sys.argv[2])
    nine, three, rest = sets(OWN, band, 'own0')
    assert (len(nine), len(three), len(rest)) == (9, 3, 29)
    V = {n: float(OWN[n]['V']) for n in band}

    E = SB.engine()
    rows = engine_rows(E)
    same = sum(ref.get(r['name']) == r['half'] for r in rows)
    ok_half = len(rows) == 149 and len(ref) == 149 and same == 149
    G = {r['name']: r['_g'] for r in rows if r['half'] == 'first'}
    kind = {r['name']: r['gd'] for r in rows if r['half'] == 'first'}
    PTS = {n: points(E, G[n]) for n in band}
    ok_rows = all(kind[n] == int(OWN[n]['gas_dominated']) and len(PTS[n]['r']) == int(float(TAB[n]['n_points']))
                  and abs(E['VMET'][G[n]] - V[n]) < 0.006 for n in band)

    # ---- the identity check, before anything is read
    K, k0 = len(DGRID), int(np.argmin(np.abs(DGRID)))
    facs = 1.0*10.0**DGRID                    # the set's factor 1 times 10^delta, as calcs/object_own.py forms it
    ok_weights = E['UD'] == 0.5 and E['UB'] == 0.7 and DGRID[k0] == 0.0 and facs[k0] == 1.0 and abs(A0/1.2e-10 - 1.0) < 1e-14
    S = {}
    for flag in (1, 0):
        iall = S2.inst(E, [r['_g'] for r in rows if r['gd'] == flag])
        for lam in (0.0, 1.0):
            S[(flag, lam)] = OO.scatter(E, iall, lam)[0]
    ok_scatter = all(f"{S[q]:.4f}" == RECORD[q] for q in RECORD)
    worst_t = worst_p = 0.0
    nval = nref = 0
    pattern = flags = True
    for lam, tag in ((0.0, '0'), (1.0, '1')):
        for n in band:
            P, s = PTS[n], S[(kind[n], lam)]
            mine = np.full(K, np.inf)
            for k in range(K):
                a = residuals(E, P, facs[k], lam)
                if a is not None:
                    mine[k] = statistic(a, P, s, DGRID[k])
            theirs = OO.table(E, S2.inst(E, [G[n]]), [A0H, 1.0, s], lam, SIGMA)[:, 0]
            fin = np.isfinite(theirs)
            pattern = pattern and bool(np.array_equal(fin, np.isfinite(mine)))
            worst_t = max(worst_t, float(np.max(np.abs(mine[fin] - theirs[fin]))))
            nval, nref = nval + int(fin.sum()), nref + int((~fin).sum())
            kk, _, _, place = OO.lowest(mine[:, None])
            kq = int(kk[0])
            worst_p = max(worst_p, abs(float(place[0]) - float(OWN[n]['own' + tag])))
            end = int(kq in (0, K - 1) or not np.isfinite(mine[max(kq - 1, 0)]) or not np.isfinite(mine[min(kq + 1, K - 1)]))
            flags = flags and end == int(OWN[n]['end' + tag])
    ok_id = pattern and worst_t <= 1e-9 and worst_p < 6e-5 and flags

    L += ['object_radius.py: where along the curve does the law fall short? (OBJECT-TABLE.md, addition of 2026-12-14, section R)',
          'first half only. Residual of a point = log10(observed acceleration) - log10(g_N nu(g_N/a0)): standard function, a0 = 1.2e-10 m/s2,',
          'the catalogue\'s weights (disk 0.5, bulge 0.7, own factor 1), no offset. Each curve is split at the median radius of its points',
          '(the middle point of an odd number goes inside); I and O are the medians of the residuals inside and outside.',
          '',
          'IDENTITY CHECK (before anything is read)',
          f'    the halves are those of the object table ({same} of {len(rows)} names); the 41 band disks have the kind, the speed and the number of points '
          f'of the tables: {"yes" if ok_half and ok_rows else "NO"}',
          f'    the engine holds the disk at 0.5 and the bulge at 0.7, grid value 0 of the own factor is the factor 1 exactly, a0 is 1.2e-10: '
          f'{"yes" if ok_weights else "NO"}',
          f'    the scatter of each kind, refitted as calcs/object_own.py does (both halves in aggregate, a parameter of the set): gas-dominated '
          f'{S[(1, 0.0)]:.4f} (standard function) and {S[(1, 1.0)]:.4f} (ours), star-dominated {S[(0, 0.0)]:.4f} and {S[(0, 1.0)]:.4f}: '
          f'{"those on record" if ok_scatter else "NOT those on record"}',
          f'    compared, for each of the 41 band disks, with the standard function and with ours: -2 ln L of the galaxy at each of the {K} grid values of its',
          f'    own factor (offset marginalised, penalty included), rebuilt point by point from this script\'s residuals, against the table of',
          f'    calcs/object_own.py: largest difference {worst_t:.1e} over {nval} values ({nref} not allowed, the same ones: {"yes" if pattern else "NO"}); '
          f'the own factor',
          f'    found from the rebuilt table against data/object_own.csv (own0 and own1, four decimals there): largest difference {worst_p:.1e} dex; '
          f'the end flags agree: {"yes" if flags else "NO"}']
    if not (ok_half and ok_rows and ok_weights and ok_scatter and ok_id):
        L += ['', 'THE IDENTITY CHECK FAILED: nothing is read']
        return L, 1
    L.append('    the check passes')

    # ---- the residuals, the two halves, the matched group
    R0 = {n: residuals(E, PTS[n], 1.0, 0.0) for n in band}
    assert all(R0[n] is not None for n in band)
    H0 = {n: split(PTS[n], R0[n]) for n in band}
    assert all(H0[n] is not None for n in band)
    I, O = {n: H0[n][0] for n in band}, {n: H0[n][1] for n in band}
    ties = [n for n in band if H0[n][2] != (len(PTS[n]['r']) + 1)//2]
    match = {n: matched(n, rest, V) for n in nine}
    served = sorted({k for n in nine for k in match[n]})
    HV = {}
    for n in nine:
        rh = residuals(E, PTS[n], 10**float(OWN[n]['own0']), 0.0)
        assert rh is not None, n
        HV[n] = split(PTS[n], rh)
    ip, op = primes(nine, match, I, O)

    L += ['',
          f'THE SETS: {len(band)} band disks of the first half: {len(nine)} gas-dominated that ask, {len(three)} star-dominated that ask, {len(rest)} that do not ask '
          f'({sum(1 for n in rest if OWN[n]["gas_dominated"] == "1")} of them gas-dominated)',
          '',
          'THE NINE, by name: I and O at the catalogue\'s weights, and with the galaxy\'s own disk factor 10**own0 (dex)',
          f'    {"name":10s} {"V":>6s}   {"n  (in + out)":13s}   {"own factor":>10s}      {"I_cat":>6s}  {"O_cat":>6s}    {"I_own":>6s}  {"O_own":>6s}']
    for n in nine:
        end = '*' if OWN[n]['end0'] == '1' else ' '
        L.append(f'    {n:10s} {V[n]:6.1f}   {len(PTS[n]["r"]):3d} ({H0[n][2]:2d} + {H0[n][3]:2d})   {10**float(OWN[n]["own0"]):9.2f}{end}      '
                 f'{I[n]:+.3f}  {O[n]:+.3f}    {HV[n][0]:+.3f}  {HV[n][1]:+.3f}')
    L.append(f'    {"medians of the nine":52s}{statistics.median(I[n] for n in nine):+.3f}  '
             f'{statistics.median(O[n] for n in nine):+.3f}    {statistics.median(HV[n][0] for n in nine):+.3f}  '
             f'{statistics.median(HV[n][1] for n in nine):+.3f}')
    L.append('    (* = the own factor is at the upper end of its grid: the factor is a lower bound and the I and O beside it are those of that bound)')
    if ties:
        L.append(f'    (points sharing the median radius: the inner half holds more than half of the points in {len(ties)} of the 41 disks)')
    L += ['',
          'THE MATCHED GROUP: for each of the nine, the three band disks that do not ask nearest in log10 V (name, V)']
    for n in nine:
        L.append(f'    {n:10s} {V[n]:6.1f}:  ' + ',  '.join(f'{k} {V[k]:.1f}' for k in match[n]))
    mi, mo = [I[k] for n in nine for k in match[n]], [O[k] for n in nine for k in match[n]]
    L.append(f'    {len(mi)} entries, {len(served)} different disks ({sum(1 for k in served if OWN[k]["gas_dominated"] == "1")} of them gas-dominated); '
             f'median speed of the nine {statistics.median(V[n] for n in nine):.1f} km/s, of the entries '
             f'{statistics.median(V[k] for n in nine for k in match[n]):.1f} km/s')
    L.append(f'    the medians of the matched group itself: I {statistics.median(mi):+.3f}, O {statistics.median(mo):+.3f}')
    L += ['',
          f'THE LINE (I\' >= {INNER:+.2f} and |O\'| <= {FLAT:.2f}: the inner half only (a shape); I\' >= {INNER:+.2f} and O\' >= {WHOLE:+.2f}: '
          f'the whole curve; otherwise undecided):',
          f'    I\' = {ip:+.3f}, O\' = {op:+.3f}: {WORDS[line(ip, op)]}',
          '    (forecast of the plan: the inner half only 0.50, the whole curve 0.15, undecided 0.35)']

    # ---- beside, without a line
    rng = np.random.default_rng(SEED)
    In, On = np.array([I[n] for n in nine]), np.array([O[n] for n in nine])
    Im, Om = np.array([[I[k] for k in match[n]] for n in nine]), np.array([[O[k] for k in match[n]] for n in nine])
    draw = rng.integers(0, len(nine), size=(NDRAW, len(nine)))
    bi = np.median(In[draw], axis=1) - np.median(Im[draw].reshape(NDRAW, -1), axis=1)
    bo = np.median(On[draw], axis=1) - np.median(Om[draw].reshape(NDRAW, -1), axis=1)
    b_in = (bi >= INNER) & (np.abs(bo) <= FLAT)
    b_wh = (bi >= INNER) & (bo >= WHOLE)
    L += ['',
          'BESIDE, WITHOUT A LINE',
          f'    the nine drawn again with replacement, each with its three matched disks ({NDRAW} draws, seed {SEED}): the line reads the inner half only in '
          f'{np.mean(b_in):.3f}, the whole curve in {np.mean(b_wh):.3f}, undecided in {np.mean(~(b_in | b_wh)):.3f}']

    # our function
    R1 = {n: residuals(E, PTS[n], 1.0, 1.0) for n in band}
    assert all(R1[n] is not None for n in band)
    H1 = {n: split(PTS[n], R1[n]) for n in band}
    I1, O1 = {n: H1[n][0] for n in band}, {n: H1[n][1] for n in band}
    ip1, op1 = primes(nine, match, I1, O1)
    HV1 = {}
    for n in nine:
        rh = residuals(E, PTS[n], 10**float(OWN[n]['own1']), 1.0)
        HV1[n] = None if rh is None else split(PTS[n], rh)
    okh = [n for n in nine if HV1[n] is not None]
    L += [f'    with our function, nu = 1/(1 - exp(-sqrt(y))), the same nine and the same matched disks: medians of the nine I '
          f'{statistics.median(I1[n] for n in nine):+.3f}, O {statistics.median(O1[n] for n in nine):+.3f}; of the matched group I '
          f'{statistics.median(I1[k] for n in nine for k in match[n]):+.3f}, O {statistics.median(O1[k] for n in nine for k in match[n]):+.3f};',
          f'        I\' = {ip1:+.3f}, O\' = {op1:+.3f}; by the line\'s marks: {line(ip1, op1)}. With the own factor 10**own1 (median '
          f'{statistics.median(10**float(OWN[n]["own1"]) for n in nine):.2f}, {sum(1 for n in nine if OWN[n]["end1"] == "1")} at the end of the grid, '
          f'{len(okh)} of {len(nine)} allowed): medians I {statistics.median(HV1[n][0] for n in okh):+.3f}, O {statistics.median(HV1[n][1] for n in okh):+.3f}']
    nine1, three1, rest1 = sets(OWN, band, 'own1')
    match1 = {n: matched(n, rest1, V) for n in nine1}
    ipb, opb = primes(nine1, match1, I1, O1)
    L.append(f'    with our function and the sets taken by own1 ({len(nine1)} gas-dominated that ask, {len(three1)} star-dominated that ask, {len(rest1)} that do not; '
             f'{len(nine1)*NMATCH} matched entries): I\' = {ipb:+.3f}, O\' = {opb:+.3f}; by the line\'s marks: {line(ipb, opb)}')

    # the split at 2.2 disk scale lengths
    C = {}
    for n in set(nine) | set(served):
        rd = float(TAB[n]['Rdisk'])
        C[n] = split(PTS[n], R0[n], RSPLIT*rd) if rd > 0 else None
    keep = [n for n in nine if C[n] is not None]
    ent_ok = [(n, k) for n in nine for k in match[n] if C[k] is not None]
    ent = [(n, k) for n, k in ent_ok if n in keep]
    text = (f'    with the split at {RSPLIT} disk scale lengths (inner = at or inside it), for the galaxies that keep at least two points on each side: '
            f'{len(keep)} of the nine, {len(ent_ok)} of the {len(mi)} matched entries ({sum(1 for k in served if C[k] is not None)} of the {len(served)} disks)')
    if keep and ent:
        Ic, Oc = {n: C[n][0] for n in C if C[n] is not None}, {n: C[n][1] for n in C if C[n] is not None}
        mci, mco = statistics.median(Ic[k] for _, k in ent), statistics.median(Oc[k] for _, k in ent)
        ipc, opc = statistics.median(Ic[n] for n in keep) - mci, statistics.median(Oc[n] for n in keep) - mco
        L += [text + ';',
              f'        those of the nine against their own matched disks that keep two points ({len(ent)} entries): medians of the nine I '
              f'{statistics.median(Ic[n] for n in keep):+.3f}, O {statistics.median(Oc[n] for n in keep):+.3f}; of the matched I {mci:+.3f}, O {mco:+.3f}; '
              f'I\' = {ipc:+.3f}, O\' = {opc:+.3f}; by the line\'s marks: {line(ipc, opc)}']
    else:
        L.append(text + '; too few to read')
    return L, 0


if __name__ == '__main__':
    lines, code = main()
    with open(sys.argv[3], 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    sys.exit(code)
