# DR4 Test 3, descriptive read (dated addition of 2026-12-08 to
# PREREG-DR4-T3T4.md): checks of the second matching rule of
# calcs/dr4_t3_build.py, T3_MATCH=src (candidates only among the rows
# whose identifier is in gaia_source), against the registered rule
# T3_MATCH=reg. Pass marks are the ones written below, fixed before the
# run. Reads pull A and the EDR3 stand-in pulls only: no DR4 proper
# motion or parallax.
#
# Usage (repo root): py -X utf8 calcs/dr4_t3_match_src_gate.py
#   -> data/dr4_t3_match_src_gate.txt
import io, os, sys, time
import numpy as np
from astropy.io import fits
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dr4_t3_build as B
import dr4_t3_loader as LDR

OUT = 'data/dr4_t3_match_src_gate.txt'
NADD = 50
L, FAILS, NG = [], [], [0]


def P(s):
    print(s)
    L.append(s)


def gate(name, ok, text):
    NG[0] += 1
    P(f"{name}: {text} -> {'PASS' if ok else 'FAIL'}")
    if not ok:
        FAILS.append(name)


def quiet(s):
    pass


def with_rows(A, src_rows, ddec_mas, null_src):
    """pull A plus copies of src_rows moved by ddec_mas in declination;
    null_src: the copies have no G and no label"""
    out = {}
    for k, v in A.items():
        add = v[src_rows]
        if isinstance(v, np.ma.MaskedArray) or isinstance(add,
                                                           np.ma.MaskedArray):
            out[k] = np.ma.concatenate([v, add])
        else:
            out[k] = np.concatenate([np.asarray(v), np.asarray(add)])
    n0 = len(A['star'])
    dec = np.array(B._f64(out['dec']), dtype=np.float64)
    dec[n0:] += ddec_mas/3.6e6
    out['dec'] = dec
    if null_src:
        g = np.array(B._f64(out['phot_g_mean_mag']), dtype=np.float64)
        g[n0:] = np.nan
        out['phot_g_mean_mag'] = g
        o = np.ma.MaskedArray(np.ma.getdata(out['astrometry_origin']),
                              mask=np.ma.getmaskarray(
                                  out['astrometry_origin']).copy())
        o.mask[n0:] = True
        out['astrometry_origin'] = o
    return out


d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
okf = B.frozen(d)
up = B.upload_table(d, okf)
P(f"DR4 Test 3, checks of the matching rule T3_MATCH=src, "
  f"{time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC "
  f"(pull A and EDR3 stand-in pulls only; no DR4 proper motion or "
  f"parallax read)")

# M1: identity point. EDR3 stand-in pull (every row in gaia_source):
# the two rules must give the same counterparts and reasons.
S = B.read_pulls(B.STANDIN)['A']
R0 = B.match(up, S, out=quiet, rule='reg')
R1 = B.match(up, S, out=quiet, rule='src')
gate('M1', bool(np.array_equal(R0['cp'], R1['cp'])
                and np.array_equal(R0['reason'], R1['reason'])
                and R1['n_notsrc'] == 0),
     f"stand-in pull, {len(S['star'])} rows, rows not in gaia_source "
     f"{R1['n_notsrc']}: counterparts and reasons of src equal reg "
     f"(pass: identical, 0 rows outside)")

# M2: NADD stars get a second row 20 mas away without G and label.
# reg must call exactly these stars 'several candidates'; src must give
# the counterparts of the untouched pull.
rng = np.random.default_rng(B.DROP_SEED)
hit0 = np.nonzero(R0['cp'] >= 0)[0]
stars = np.sort(rng.choice(hit0, NADD, replace=False))
S2 = with_rows(S, R0['cp'][stars], 20.0, True)
A0 = B.match(up, S2, out=quiet, rule='reg')
A1 = B.match(up, S2, out=quiet, rule='src')
changed = np.nonzero(A0['reason'] != R0['reason'])[0]
gate('M2', bool(np.array_equal(changed, stars)
                and np.all(A0['reason'][stars] == B.REASONS[1])
                and np.array_equal(A1['cp'], R0['cp'])
                and np.array_equal(A1['reason'], R0['reason'])
                and A1['n_notsrc'] == NADD),
     f"{NADD} stars with a second row absent from gaia_source: reg "
     f"changes {len(changed)} stars, all to "
     f"'{B.REASONS[1]}': {bool(np.all(A0['reason'][stars] == B.REASONS[1]))}; "
     f"src equals the untouched pull: "
     f"{bool(np.array_equal(A1['cp'], R0['cp']))} (pass: exactly these "
     f"{NADD} under reg, no change under src)")

# M3: the same second rows WITH G and label (in gaia_source, inside the
# G window): both rules must call these stars 'several candidates'.
S3 = with_rows(S, R0['cp'][stars], 20.0, False)
C0 = B.match(up, S3, out=quiet, rule='reg')
C1 = B.match(up, S3, out=quiet, rule='src')
gate('M3', bool(np.all(C0['reason'][stars] == B.REASONS[1])
                and np.array_equal(C0['reason'], C1['reason'])
                and np.array_equal(C0['cp'], C1['cp'])),
     f"{NADD} stars with a second row that is in gaia_source: both rules "
     f"give '{B.REASONS[1]}' for them and agree everywhere (pass: yes)")

# M4: a star whose only row has no G and no label: reg matches it by
# position alone, src has no candidate.
S4 = {k: (v.copy() if isinstance(v, np.ma.MaskedArray) else np.array(v))
      for k, v in S.items()}
r4 = R0['cp'][stars]
g = np.array(B._f64(S4['phot_g_mean_mag']), dtype=np.float64)
g[r4] = np.nan
S4['phot_g_mean_mag'] = g
o = np.ma.MaskedArray(np.ma.getdata(S4['astrometry_origin']),
                      mask=np.ma.getmaskarray(S4['astrometry_origin']).copy())
o.mask[r4] = True
S4['astrometry_origin'] = o
D0 = B.match(up, S4, out=quiet, rule='reg')
D1 = B.match(up, S4, out=quiet, rule='src')
ch = np.nonzero(D1['reason'] != R0['reason'])[0]
gate('M4', bool(np.array_equal(D0['cp'], R0['cp'])
                and np.array_equal(ch, stars)
                and np.all(D1['reason'][stars] == B.REASONS[0])),
     f"{NADD} stars whose only row is absent from gaia_source: reg keeps "
     f"the counterpart by position alone "
     f"{bool(np.array_equal(D0['cp'], R0['cp']))}; src changes "
     f"{len(ch)} stars, all to '{B.REASONS[0]}' (pass: yes, exactly "
     f"these {NADD})")

# M5: pull A. reg reproduces the stop record; src loses the 1 pair of
# the diagnostic of data/dr4_t3_lost_diag.txt; the rows with G are the
# rows with a label.
A = B.read_pulls(os.environ.get('T3_PULLDIR', LDR.PULLDIR))['A']
G = np.isfinite(B._f64(A['phot_g_mean_mag']))
ins = B._in_src(A)
E0 = B.match(up, A, out=quiet, rule='reg')
E1 = B.match(up, A, out=quiet, rule='src')


def lostp(M):
    r = M['reason']
    return int(np.sum((r[0::2] != '') | (r[1::2] != '')))


c0 = {k: int((E0['reason'] == k).sum()) for k in B.REASONS}
c1 = {k: int((E1['reason'] == k).sum()) for k in B.REASONS}
gate('M5a', c0 == {B.REASONS[0]: 0, B.REASONS[1]: 784, B.REASONS[2]: 0}
     and lostp(E0) == 741,
     f"pull A under reg: unmatched stars {c0}, pairs lost {lostp(E0)} "
     f"(pass: 784 stars with several candidates, 741 pairs, as in "
     f"data/dr4_t3_pullA_report.txt)")
gate('M5b', c1 == {B.REASONS[0]: 1, B.REASONS[1]: 0, B.REASONS[2]: 0}
     and lostp(E1) == 1,
     f"pull A under src: unmatched stars {c1}, pairs lost {lostp(E1)} "
     f"(pass: 1 star without candidate, 1 pair, as in the diagnostic of "
     f"data/dr4_t3_lost_diag.txt)")
gate('M5c', bool(np.array_equal(G, ins)) and int(ins.sum()) == 28142
     and int((~ins).sum()) == 1083,
     f"pull A: rows with G {int(G.sum())}, rows with G or a label "
     f"{int(ins.sum())}, rows with neither {int((~ins).sum())} (pass: "
     f"the same 28,142 rows, 1,083 outside)")
hit = E1['cp'] >= 0
gate('M5d', bool(np.all(ins[E1['cp'][hit]])) and E1['n_cp_nullG'] == 0,
     f"pull A under src: {int(hit.sum())} counterparts, all in "
     f"gaia_source {bool(np.all(ins[E1['cp'][hit]]))}, with null G "
     f"{E1['n_cp_nullG']}, largest distance {E1['max_cp_dist']:.2f} mas "
     f"(pass: all in gaia_source, none with null G)")
both = (E0['cp'] >= 0) & hit
gate('M5e', bool(np.array_equal(E0['cp'][both & ins[np.where(
    E0['cp'] >= 0, E0['cp'], 0)]], E1['cp'][both & ins[np.where(
        E0['cp'] >= 0, E0['cp'], 0)]])),
     f"pull A: where reg has a counterpart that is in gaia_source, src "
     f"has the same row (stars matched under both: {int(both.sum())}; "
     f"reg counterparts absent from gaia_source: "
     f"{int(np.sum((E0['cp'] >= 0) & ~ins[np.where(E0['cp'] >= 0, E0['cp'], 0)]))}"
     f") (pass: the same rows)")
# M5f: every star has exactly one row in gaia_source within the radius
star = np.asarray(A['star'], dtype=np.int64)
dist = B._dist_mas(B._f64(A['ra']), B._f64(A['dec']), up['ra_t'][star],
                   up['dec_t'][star])
n_in = np.bincount(star[ins & (dist <= B.R_MATCH_MAS + 0.01)],
                   minlength=len(up['star']))
gate('M5f', bool(np.all(n_in == 1)),
     f"pull A: stars with exactly one row in gaia_source within "
     f"{B.R_MATCH_MAS:g} mas: {int(np.sum(n_in == 1))} of {len(n_in)} "
     f"(pass: all)")
# M5g: the star without a candidate under src: G of its gaia_source row
s0 = np.nonzero(E1['reason'] == B.REASONS[0])[0]
r0 = np.nonzero(ins & np.isin(star, s0))[0]
Gv = B._f64(A['phot_g_mean_mag'])
dg = Gv[r0] - up['g_edr3'][star[r0]]
gate('M5g', bool(len(r0) == len(s0) == 1
                 and np.all((dg < B.DG_LO) | (dg > B.DG_HI))),
     f"pull A under src: the {len(s0)} star without a candidate has "
     f"{len(r0)} row in gaia_source, at {dist[r0][0]:.2f} mas, with G "
     f"minus EDR3 G = {dg[0]:+.3f} mag (EDR3 G {up['g_edr3'][s0][0]:.2f}; "
     f"window {B.DG_LO:+.2f} to {B.DG_HI:+.2f}) (pass: one row, outside "
     f"the window)")
# M5h: pairs kept under each rule and under both
k0 = (E0['reason'][0::2] == '') & (E0['reason'][1::2] == '')
k1 = (E1['reason'][0::2] == '') & (E1['reason'][1::2] == '')
gate('M5h', (int(k0.sum()), int(k1.sum()), int((k0 & k1).sum()))
     == (13330, 14070, 13329),
     f"pull A: pairs kept under reg {int(k0.sum())}, under src "
     f"{int(k1.sum())}, under both {int((k0 & k1).sum())} (pass: 13330, "
     f"14070, 13329)")
P(f"checks: {NG[0] - len(FAILS)} PASS, {len(FAILS)} FAIL"
  + (f" ({', '.join(FAILS)})" if FAILS else ''))
with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(L) + '\n')
