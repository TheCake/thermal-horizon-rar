"""
DR4 Test 3, block C: from pulled DR4 rows to the arrays of the shared
loader (calcs/dr4_t3_spec_C.md; registration draft Sections 1-3).

The frozen sample is the 14,071 EDR3 pairs of data/dr4_t0_ids.csv
(28,142 stars). Star k of the upload table is component k % 2 of pair
k // 2 (pair order = catalogue row order of the frozen mask). Each
star's EDR3 position is moved from J2016.0 to J2017.5 with its EDR3
proper motion; pull A returns the rows of the DR4 astrometry table with
astro_pipeline = 3 within 60 mas of that position; the match below picks
the counterpart; pull B returns the proper motions and parallax of the
counterparts. build() turns the catalogue and the pulls into the dict of
dr4_t3_loader.t3_load() through the loader's own _arrays() (one code
path for both sources).

No query is run here: ADQL_A and ADQL_B are texts only.

Commands (py -X utf8 calcs/dr4_t3_build.py ...):
  upload <file>              the upload table of pull A (CSV)
  cpupload <pulldir> <file>  the upload table of pull B (counterparts)
  edr3pull <dir> [--no-b] [--drop N]
                             the EDR3 catalogue written as pulls A (and B);
                             --drop N leaves out one star in N pairs
  report <pulldir>           build from a pull directory, print the report
  gates                      gates C0-C7 -> data/dr4_t3_gates_C.txt
Env T3_VEL = pull (default) | edr3: see build().
Env T3_MATCH = reg (default) | src: see match().
Env T3_QMEM = (unset) | edr3, T3_PLX = (unset) | dr4: co-reads of
calcs/dr4_t3_spec_D.md Section 2, see build().
"""
import glob
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dr4_t3_loader as LDR                                   # noqa: E402
from dr4_t3_loader import SBINS                               # noqa: E402

T_EPOCH_SHIFT = 1.5            # yr, J2016.0 (EDR3) to J2017.5 (DR4)
R_MATCH_MAS = 60.0             # mas, the release's probable-match distance
DG_LO, DG_HI = -0.25, 0.35     # G(DR4) - G(EDR3) window, limits included
SIXPAR = 95                    # astrometric_params code of six parameters
LOST_STOP = 0.05               # lost pairs above this fraction: STOP
NULLQ_SWITCH = 0.01            # null ruwe above this fraction: use gof
REF_EPOCH = 2017.5
# Table names as expected; they are confirmed on the archive's table list
# on the day of the pull and not before.
T_AGIS = 'gaiadr4.all_source_astrometry'
T_SRC = 'gaiadr4.gaia_source'

IDS = 'data/dr4_t0_ids.csv'
NPAIR = 14071
C0_BEFORE = 'data/dr4_t3_gates_C0_before.json'
GATES = 'data/dr4_t3_gates_C.txt'
STANDIN = 'data/dr4_t3_pull_edr3'        # pulls A and B from EDR3
STANDIN_A = 'data/dr4_t3_pull_edr3a'     # pull A only
STANDIN_D7 = 'data/dr4_t3_pull_edr3d7'   # A+B, one star dropped in 7 pairs
REASONS = ('no candidate', 'several candidates', 'not six-parameter')
MATCH_RULES = ('reg', 'src')
# first line of the build report under T3_MATCH=src
SRC_LINE = ("MATCH RULE src: candidates only among the rows whose "
            "identifier is in gaia_source (dated addition of 2026-12-08 "
            "to PREREG-DR4-T3T4.md: descriptive read, Test 3 has stopped, "
            "no letter fires)")
DROP_SEED = 20261208
# first line of every output made with T3_VEL=edr3 (see build)
EV_LINE = ("DATA VELOCITIES: EDR3 (stand-in for the mock gates; no DR4 "
           "velocity read)")
# co-reads of calcs/dr4_t3_spec_D.md Section 2 (printed by the build)
QMEM_LINE = ("QUALITY QUARTILES: EDR3 membership (T3_QMEM=edr3; qual = pair "
             "max of the catalogue ruwe in place of the DR4 statistic; "
             "nothing else changes)")
QMEM_EDGES = (1.0506, 1.1179, 1.2312)    # spec D: the frozen sample's
PLX_LINE = ("PAIR PARALLAX: DR4 (T3_PLX=dr4; pull B parallax of the two "
            "counterparts in the velocity scale of vt_d and sigma_O and in "
            "the perspective factor; cuts, MG, masses, s_d, sigma_S EDR3)")

# Pull A: columns of Section 2 of the registration plus `star`. The
# upload table is t3up (star, ra_t, dec_t, g_edr3). The circle is drawn
# around the catalogue position and the uploaded position is the point:
# the same 60 mas cone as the other way round, in the form for which
# the archive uses its positional index on the catalogue.
# 2026-12-08: as one statement the archive does not finish this within
# its anonymous limit of 60 s per job, in either form and also for 500
# stars (three cancelled jobs, kept in data/dr4_t3_jobs.json), while the
# positional join on the astrometry table alone takes seconds. Pull A is
# therefore asked as ADQL_A1 then ADQL_A2 below: the same rows and the
# same columns, and a row whose identifier is not in gaia_source keeps G
# and astrometry_origin null, as the LEFT OUTER JOIN here leaves them.
ADQL_A = f"""SELECT u.star, a.source_id, a.ra, a.dec, a.ref_epoch,
  a.astro_pipeline, a.astrometric_params, a.quality_flag,
  a.pmra_error, a.pmdec_error, a.pmra_pmdec_corr, a.ruwe,
  a.astrometric_gof_al, a.visibility_periods_used,
  a.unreliable_astrometry, a.blended,
  s.phot_g_mean_mag, s.astrometry_origin
FROM TAP_UPLOAD.t3up AS u
JOIN {T_AGIS} AS a
  ON 1 = CONTAINS(POINT('ICRS', u.ra_t, u.dec_t),
                  CIRCLE('ICRS', a.ra, a.dec, {R_MATCH_MAS}/3600000.0))
LEFT OUTER JOIN {T_SRC} AS s ON s.source_id = a.source_id
WHERE a.astro_pipeline = 3"""

ADQL_A1 = f"""SELECT u.star, a.source_id, a.ra, a.dec, a.ref_epoch,
  a.astro_pipeline, a.astrometric_params, a.quality_flag,
  a.pmra_error, a.pmdec_error, a.pmra_pmdec_corr, a.ruwe,
  a.astrometric_gof_al, a.visibility_periods_used,
  a.unreliable_astrometry, a.blended
FROM TAP_UPLOAD.t3up AS u
JOIN {T_AGIS} AS a
  ON 1 = CONTAINS(POINT('ICRS', u.ra_t, u.dec_t),
                  CIRCLE('ICRS', a.ra, a.dec, {R_MATCH_MAS}/3600000.0))"""
# (no WHERE a.astro_pipeline = 3 in ADQL_A1: with it the job is cancelled
# at 60 s too; calcs/dr4_t3_tap.py keeps the rows with astro_pipeline = 3
# and records how many others came back)

# upload table t3id (source_id): the identifiers of the rows of ADQL_A1
ADQL_A2 = f"""SELECT s.source_id, s.phot_g_mean_mag, s.astrometry_origin
FROM TAP_UPLOAD.t3id AS u
JOIN {T_SRC} AS s ON s.source_id = u.source_id"""

# Pull B: proper motions and parallax of the counterparts. The upload
# table is t3cp (star, source_id), written by `cpupload`.
ADQL_B = f"""SELECT u.star, a.source_id, a.pmra, a.pmdec, a.parallax
FROM TAP_UPLOAD.t3cp AS u
JOIN {T_AGIS} AS a ON a.source_id = u.source_id
WHERE a.astro_pipeline = 3"""

COLS_A = ('star', 'source_id', 'ra', 'dec', 'ref_epoch', 'astro_pipeline',
          'astrometric_params', 'quality_flag', 'pmra_error', 'pmdec_error',
          'pmra_pmdec_corr', 'ruwe', 'astrometric_gof_al',
          'visibility_periods_used', 'unreliable_astrometry', 'blended',
          'phot_g_mean_mag', 'astrometry_origin')
COLS_B = ('star', 'source_id', 'pmra', 'pmdec', 'parallax')


# ------------------------------------------------------------ sample
def frozen(d):
    """the frozen mask: the loader's cut expression on the catalogue; the
    source ids at its rows must equal data/dr4_t0_ids.csv (14,071 pairs,
    same order), else ValueError"""
    ok = LDR._arrays(d, vel=False)['ok']
    ids = np.loadtxt(IDS, delimiter=',', skiprows=1, usecols=(1, 2),
                     dtype=np.int64)
    s1 = np.asarray(d['source_id1'][ok], dtype=np.int64)
    s2 = np.asarray(d['source_id2'][ok], dtype=np.int64)
    if not (len(ids) == NPAIR and len(s1) == NPAIR
            and np.array_equal(s1, ids[:, 0])
            and np.array_equal(s2, ids[:, 1])):
        raise ValueError(f"frozen mask: {len(s1)} pairs, list {len(ids)}; "
                         f"ids differ from {IDS}")
    return ok


def _per_star(d, idx, name, dtype=None):
    """catalogue column name+'1'/'2' at rows idx, interleaved per star
    (star 2p = component 1 of pair p, 2p+1 = component 2); the
    catalogue's dtype unless dtype is given"""
    a1, a2 = d[name + '1'][idx], d[name + '2'][idx]
    out = np.empty(2*len(idx), dtype=dtype or a1.dtype)
    out[0::2] = a1
    out[1::2] = a2
    return out


def upload_table(d, ok):
    """one row per star: star, ra_t, dec_t (EDR3 position moved by
    T_EPOCH_SHIFT yr with the EDR3 proper motion, degrees, float64),
    g_edr3 (EDR3 G as float64)"""
    idx = np.nonzero(ok)[0]
    ra = _per_star(d, idx, 'ra', np.float64)
    dec = _per_star(d, idx, 'dec', np.float64)
    pmra = _per_star(d, idx, 'pmra', np.float64)
    pmdec = _per_star(d, idx, 'pmdec', np.float64)
    ra_t = ra + pmra*T_EPOCH_SHIFT/(3.6e6*np.cos(np.deg2rad(dec)))
    dec_t = dec + pmdec*T_EPOCH_SHIFT/3.6e6
    return dict(star=np.arange(2*len(idx), dtype=np.int64), ra_t=ra_t,
                dec_t=dec_t,
                g_edr3=_per_star(d, idx, 'phot_g_mean_mag', np.float64))


def write_csv(path, cols, names):
    """CSV with repr-exact floats"""
    with io.open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(','.join(names) + '\n')
        for row in zip(*(cols[n] for n in names)):
            f.write(','.join(repr(float(v)) if isinstance(v, np.floating)
                             else str(int(v)) for v in row) + '\n')


# ------------------------------------------------------------- pulls
def _read_one(path):
    """one pull file -> {column: array}; nulls become NaN in float
    columns, other columns keep their mask; dtypes as delivered; column
    names in lower case (the archive returns SOURCE_ID)"""
    from astropy.table import Table
    t = Table.read(path)
    out = {}
    for n in t.colnames:
        c = t[n]
        if hasattr(c, 'mask') and np.any(c.mask):
            if c.dtype.kind == 'f':
                out[n.lower()] = np.asarray(c.filled(np.nan))
            else:
                out[n.lower()] = np.ma.MaskedArray(np.asarray(c.data.data),
                                                   mask=np.asarray(c.mask))
        else:
            out[n.lower()] = np.asarray(c)
    return out


def read_pulls(dirname):
    """{'A': columns of pullA.*, 'B': columns of pullB.* or None}"""
    got = {}
    for k in ('A', 'B'):
        fs = sorted(glob.glob(os.path.join(dirname, f'pull{k}.*')))
        if len(fs) > 1:
            raise ValueError(f"several pull{k} files in {dirname}: {fs}")
        if not fs and k == 'A':
            raise FileNotFoundError(f"no pullA.* in {dirname}")
        got[k] = _read_one(fs[0]) if fs else None
    return got


def _f64(a):
    """float64 values with NaN for null"""
    if isinstance(a, np.ma.MaskedArray):
        return np.ma.filled(a.astype(np.float64), np.nan)
    return np.asarray(a, dtype=np.float64)


def _eq(a, v):
    """a == v with null -> False"""
    r = (a == v)
    return np.ma.filled(r, False) if isinstance(r, np.ma.MaskedArray) \
        else np.asarray(r)


def _dist_mas(ra, dec, ra0, dec0):
    """tangent-plane (gnomonic) distance of (ra, dec) from (ra0, dec0),
    degrees in, mas out"""
    r = np.deg2rad
    dra = r((ra - ra0 + 180.0) % 360.0 - 180.0)
    de, de0 = r(dec), r(dec0)
    cosc = np.sin(de0)*np.sin(de) + np.cos(de0)*np.cos(de)*np.cos(dra)
    xi = np.cos(de)*np.sin(dra)/cosc
    eta = (np.sin(de - de0)
           + np.sin(de0)*np.cos(de)*2.0*np.sin(0.5*dra)**2)/cosc
    return np.hypot(xi, eta)*(180.0/np.pi)*3.6e6


def _in_src(A):
    """rows of pull A whose identifier is in gaia_source: G or
    astrometry_origin present (the client leaves both null where the
    lookup by identifier found nothing)"""
    o = A['astrometry_origin']
    if isinstance(o, np.ma.MaskedArray):
        m, o = ~np.ma.getmaskarray(o), np.asarray(o.data)
    else:
        o = np.asarray(o)
        m = np.ones(len(o), dtype=bool)
    if o.dtype.kind in 'USO':
        m &= np.char.strip(o.astype(str)) != ''
    elif o.dtype.kind == 'f':
        m &= ~np.isnan(o)
    return m | ~np.isnan(_f64(A['phot_g_mean_mag']))


def match(up, A, out=print, rule=None):
    """per star: counterpart row of pull A or a reason. Candidate = row
    with astro_pipeline == 3 within R_MATCH_MAS (+0.01 mas; distance
    recomputed here) whose G - g_edr3 lies in [DG_LO, DG_HI] or whose G
    is null. Exactly one candidate -> counterpart; then six-parameter
    test (astrometric_params == SIXPAR, or, if no row of the pull has
    that value, pmra_error and pmdec_error not null).
    rule (default env T3_MATCH, else 'reg'): 'reg' -> the rule of the
    registration, Section 1, as above; 'src' -> the same with the
    candidates taken only among the rows whose identifier is in
    gaia_source (dated addition of 2026-12-08, the descriptive read)."""
    rule = rule or os.environ.get('T3_MATCH', 'reg')
    if rule not in MATCH_RULES:
        raise ValueError(f"T3_MATCH: unknown {rule!r}")
    ep = _f64(A['ref_epoch'])
    if not np.all(ep == REF_EPOCH):
        raise ValueError(f"ref_epoch: {int(np.sum(ep != REF_EPOCH))} rows "
                         f"differ from {REF_EPOCH}")
    nstar = len(up['star'])
    star = np.asarray(A['star'], dtype=np.int64)
    dist = _dist_mas(_f64(A['ra']), _f64(A['dec']), up['ra_t'][star],
                     up['dec_t'][star])
    within = dist <= R_MATCH_MAS + 0.01
    pipe = _eq(A['astro_pipeline'], 3)
    G = _f64(A['phot_g_mean_mag'])
    gnull = np.isnan(G)
    dg = G - up['g_edr3'][star]
    gok = gnull | ((dg >= DG_LO) & (dg <= DG_HI))
    cand = pipe & within & gok
    insrc = _in_src(A)
    if rule == 'src':
        cand &= insrc
    ncand = np.bincount(star[cand], minlength=nstar)
    rows = np.nonzero(cand)[0]
    cp = np.full(nstar, -1, dtype=np.int64)
    one = ncand[star[rows]] == 1
    cp[star[rows[one]]] = rows[one]
    has95 = bool(np.any(_eq(A['astrometric_params'], SIXPAR)))
    if has95:
        six = _eq(A['astrometric_params'], SIXPAR)
    else:
        six = ~np.isnan(_f64(A['pmra_error'])) \
            & ~np.isnan(_f64(A['pmdec_error']))
        out(f"six-parameter FALLBACK: no row of pull A has "
            f"astrometric_params == {SIXPAR}; a row is six-parameter when "
            f"pmra_error and pmdec_error are not null")
    reason = np.full(nstar, '', dtype=object)
    reason[ncand == 0] = REASONS[0]
    reason[ncand > 1] = REASONS[1]
    hit = cp >= 0
    bad6 = np.zeros(nstar, dtype=bool)
    bad6[hit] = ~six[cp[hit]]
    reason[bad6] = REASONS[2]
    return dict(cp=cp, reason=reason, has95=has95, rule=rule,
                n_notsrc=int(np.count_nonzero(~insrc)),
                n_beyond=int(np.count_nonzero(~within)),
                n_cand_nullG=int(np.count_nonzero(cand & gnull)),
                n_cp_nullG=int(np.count_nonzero(gnull[cp[hit]])),
                max_cp_dist=float(dist[cp[hit]].max()) if hit.any()
                else float('nan'))


# ----------------------------------------------------------- co-reads
def _quart(q, e):
    """quartile index 0..3 of q for edges e (the rule of t3_strata:
    Q1 q <= e0, Q2 e0 < q <= e1, Q3 e1 < q <= e2, Q4 q > e2)"""
    return np.searchsorted(e, q, side='left')


def _qmem_edr3(Ar, qd, qs_f, out):
    """T3_QMEM=edr3: the quality statistic of the kept pairs = pair max
    of the catalogue ruwe (as t3_load('edr3')) in place of qd (the DR4
    statistic); prints the kept-pair edges and the membership changes
    (qs_f = the edges over all frozen pairs, EDR3 ruwe)"""
    qe = np.maximum(Ar['pick']('ruwe1', 'RUWE1'),
                    Ar['pick']('ruwe2', 'RUWE2'))[Ar['ok']]
    ek = np.percentile(qe, [25, 50, 75])
    ed = np.percentile(qd, [25, 50, 75])
    ek4 = [round(float(x), 4) for x in ek]
    out(QMEM_LINE)
    out(f"  edges over the {len(qe)} kept pairs {ek4}; spec D "
        f"{list(QMEM_EDGES)}: {'match' if tuple(ek4) == QMEM_EDGES else 'DIFFER'}")
    out(f"  kept pairs whose quartile differs, DR4 statistic (edges "
        f"{[round(float(x), 4) for x in ed]}) against EDR3 ruwe: "
        f"{int(np.sum(_quart(qd, ed) != _quart(qe, ek)))}")
    out(f"  kept pairs whose EDR3 quartile would differ with the edges of "
        f"all frozen pairs {[round(float(x), 4) for x in qs_f]}: "
        f"{int(np.sum(_quart(qe, ek) != _quart(qe, qs_f)))}")
    return qe


def _plx_report(d, rows_k, px, out):
    """T3_PLX=dr4: the kept pairs that would fail a cut of the loader if
    the DR4 parallaxes stood in its parallax terms (every other column,
    errors included, the catalogue's; the sep_AU and R_chance_align terms
    are not evaluated). The terms are a copy of the cut expression of
    _arrays; with the catalogue parallaxes every kept pair passes them
    (asserted)."""
    def terms(p1, p2):
        e1 = d['parallax_error1'][rows_k]; e2 = d['parallax_error2'][rows_k]
        G1m, G2m = d['phot_g_mean_mag1'][rows_k], d['phot_g_mean_mag2'][rows_k]
        plx = 0.5*(p1+p2)
        MG1 = G1m+5*np.log10(np.maximum(p1,1e-6))-10
        MG2 = G2m+5*np.log10(np.maximum(p2,1e-6))-10
        sigv = 4.74047/plx*np.sqrt(
            d['pmra_error1'][rows_k]**2+d['pmdec_error1'][rows_k]**2
            +d['pmra_error2'][rows_k]**2+d['pmdec_error2'][rows_k]**2)
        return {'plx>5': (p1>5)&(p2>5),
                'plx/err>20': (p1/np.maximum(e1,1e-6)>20)
                              &(p2/np.maximum(e2,1e-6)>20),
                '|dplx|<3err': np.abs(p1-p2)<3*np.hypot(e1,e2),
                'MG window': (MG1>2.6)&(MG1<14.2)&(MG2>2.6)&(MG2<14.2),
                'sigv<0.03': sigv<0.03}
    te = terms(d['parallax1'][rows_k], d['parallax2'][rows_k])
    assert all(np.all(v) for v in te.values()), 'cut terms: copy differs'
    p1, p2 = px['parallax1'][rows_k], px['parallax2'][rows_k]
    tx = terms(p1, p2)
    fail = ~np.logical_and.reduce(list(tx.values()))
    out(f"  kept pairs that would fail a cut on the DR4 parallax: "
        f"{int(fail.sum())} of {len(rows_k)} (by term "
        f"{ {k: int(np.sum(~v)) for k, v in tx.items()} }; null DR4 "
        f"parallax: {int(np.sum(np.isnan(p1) | np.isnan(p2)))}; sep_AU and "
        f"R_chance_align terms not evaluated)")
    # the separation stays the catalogue's (spec D, addition of 2026-12-08
    # on the two switches): what a rescaling with the pair parallax would move
    r = 0.5*(d['parallax1'][rows_k]+d['parallax2'][rows_k])/(0.5*(p1+p2))
    s = np.asarray(d['sep_AU'][rows_k], dtype=np.float64)/1e3
    e = np.array(sorted({x for b in SBINS for x in b}))
    b0, b1 = np.digitize(s, e), np.digitize(s*r, e)
    q = np.nanpercentile(r, [16, 50, 84])
    out(f"  pair parallax EDR3 / DR4: median {q[1]:.4f} (16% {q[0]:.4f}, 84% "
        f"{q[2]:.4f}); the separation is not rescaled; rescaled by this "
        f"ratio, {int(np.sum(b0 != b1))} pairs would change separation bin "
        f"and {int(np.sum((b1 == 0) | (b1 == len(e))))} would leave the range")


# ------------------------------------------------------------- build
def build(d, pulls, out=print, vel=None):
    """the dict of t3_load('edr3') plus `lost` (report), `has_vel`,
    `vel_source`, `stat` (quality column used) and `rows` (the pulled
    proper motions and errors over all catalogue rows, NaN outside the
    kept pairs). vel (default env T3_VEL, else 'pull'): 'pull' -> the
    velocities come from pull B (vel_source 'pull'), or are None without
    it (has_vel False, vel_source None); 'edr3' -> pull B must be absent
    (ValueError otherwise) and the velocities, angles and data histograms
    come from the catalogue's own EDR3 proper motions (vel_source 'edr3',
    a marked stand-in for the mock gates). STOP (SystemExit(3)) when more
    than LOST_STOP of the frozen pairs are lost.
    Co-reads (calcs/dr4_t3_spec_D.md Section 2; unset = the main fits):
    env T3_QMEM=edr3 -> `qual` = pair max of the catalogue ruwe (kept
    sample, errors, velocities, pools unchanged; see _qmem_edr3); env
    T3_PLX=dr4 (pull B needed) -> the pair parallax of pull B at the kept
    rows in the velocity scale of vt_d and sigma_O and in the perspective
    factor (see LDR._arrays, px); cuts unchanged, the count of kept pairs
    failing them on the DR4 parallax is printed (_plx_report)."""
    A, B = pulls['A'], pulls.get('B')
    vel = vel or os.environ.get('T3_VEL', 'pull')
    if vel not in ('pull', 'edr3'):
        raise ValueError(f"T3_VEL: unknown {vel!r}")
    if vel == 'edr3' and B is not None:
        raise ValueError("T3_VEL=edr3 with a pull B present: EDR3 and DR4 "
                         "velocities are never mixed")
    if vel == 'edr3':
        out(EV_LINE)
    # co-reads (spec D Section 2); unset = the main fits
    qmem = os.environ.get('T3_QMEM', '')
    if qmem not in ('', 'edr3'):
        raise ValueError(f"T3_QMEM: unknown {qmem!r}")
    plxsw = os.environ.get('T3_PLX', '')
    if plxsw not in ('', 'dr4'):
        raise ValueError(f"T3_PLX: unknown {plxsw!r}")
    if plxsw == 'dr4' and B is None:
        raise ValueError("T3_PLX=dr4 needs pull B")
    okf = frozen(d)
    idx = np.nonzero(okf)[0]
    npair = len(idx)
    up = upload_table(d, okf)
    M = match(up, A, out=out)
    cp, rs = M['cp'], M['reason']
    smatch = rs == ''
    pmatch = smatch[0::2] & smatch[1::2]
    n_matched = int(pmatch.sum())
    c1 = np.where(pmatch, cp[0::2], 0)
    c2 = np.where(pmatch, cp[1::2], 0)
    stat = 'ruwe'
    q1, q2 = _f64(A['ruwe'])[c1], _f64(A['ruwe'])[c2]
    qnull = pmatch & (np.isnan(q1) | np.isnan(q2))
    if qnull.sum() > NULLQ_SWITCH*n_matched:
        stat = 'astrometric_gof_al'
        q1 = _f64(A['astrometric_gof_al'])[c1]
        q2 = _f64(A['astrometric_gof_al'])[c2]
        qnull = pmatch & (np.isnan(q1) | np.isnan(q2))
    kept = pmatch & ~qnull
    # one reason per lost pair: the first of REASONS met by either star,
    # then the null quality statistic
    preason = np.full(npair, '', dtype=object)
    for r in REASONS[::-1]:
        preason[(rs[0::2] == r) | (rs[1::2] == r)] = r
    preason[qnull] = 'null ruwe' if stat == 'ruwe' else 'null gof'
    lost = ~kept
    nlost = int(lost.sum())
    # ---- lost report
    cnt = {r: int(np.sum(preason == r))
           for r in REASONS + ('null ruwe', 'null gof')}
    sep_k = np.asarray(d['sep_AU'][idx], dtype=np.float64)/1e3
    qe = np.maximum(np.asarray(d['ruwe1'][idx], dtype=np.float64),
                    np.asarray(d['ruwe2'][idx], dtype=np.float64))
    qs_ = np.percentile(qe, [25, 50, 75])
    qm = [qe <= qs_[0], (qe > qs_[0]) & (qe <= qs_[1]),
          (qe > qs_[1]) & (qe <= qs_[2]), qe > qs_[2]]
    by_sep = [int(np.sum(lost & (sep_k >= b[0]) & (sep_k < b[1])))
              for b in SBINS]
    by_q = [int(np.sum(lost & m)) for m in qm]
    hit = cp >= 0
    labels = {}
    for n, f in (('astrometry_origin', None), ('quality_flag', 'gt0'),
                 ('unreliable_astrometry', None), ('blended', None)):
        if n not in A:
            labels[n] = 'column absent'
            continue
        v = A[n][cp[hit]]
        if f == 'gt0':
            v = np.ma.filled(np.ma.asarray(v) > 0, False)
            labels['quality_flag > 0'] = {str(k): int(c) for k, c in zip(
                *np.unique(v, return_counts=True))}
            continue
        vm = np.ma.asarray(v)
        vv = np.where(np.ma.getmaskarray(vm), 'null',
                      np.asarray(vm.data).astype(str))
        labels[n] = {str(k): int(c) for k, c in zip(
            *np.unique(vv, return_counts=True))}
    rep = dict(n_pairs=npair, n_matched=n_matched, n_lost=nlost,
               by_reason=cnt, by_sep=by_sep, by_edr3_quartile=by_q,
               stat=stat, n_beyond=M['n_beyond'],
               n_cand_nullG=M['n_cand_nullG'], n_cp_nullG=M['n_cp_nullG'],
               fallback6=not M['has95'], max_cp_dist=M['max_cp_dist'],
               labels=labels)
    if M['rule'] == 'src':
        out(SRC_LINE)
    out(f"DR4 build: {npair} frozen pairs, {n_matched} matched, {nlost} "
        f"lost; quality statistic used: {stat}")
    out(f"  lost by reason {cnt}")
    out(f"  lost by separation bin {list(map(list, SBINS))}: {by_sep}")
    out(f"  lost by EDR3 quality quartile (pair max ruwe, edges "
        f"{[round(float(x), 4) for x in qs_]}): {by_q}")
    out(f"  rows beyond {R_MATCH_MAS} mas: {M['n_beyond']}; candidates "
        f"with null G (position alone): {M['n_cand_nullG']}; counterparts "
        f"with null G: {M['n_cp_nullG']}; largest counterpart distance "
        f"{M['max_cp_dist']:.3e} mas")
    out(f"  rows of pull A whose identifier is not in gaia_source: "
        f"{M['n_notsrc']}")
    out(f"  counterpart labels: {labels}")
    if nlost > LOST_STOP*npair:
        out(f"STOP: {nlost} of {npair} pairs lost (more than "
            f"{LOST_STOP:.0%}); "
            + ("Test 3 stops (registration Section 12)"
               if M['rule'] == 'reg' else
               "the descriptive read stops (dated addition of 2026-12-08)"))
        raise SystemExit(3)
    # ---- arrays
    n = len(d)
    rows_k = idx[kept]
    st1, st2 = 2*np.nonzero(kept)[0], 2*np.nonzero(kept)[0] + 1
    rows = {}
    for nm in ('pmra_error', 'pmdec_error'):
        col = A[nm]
        for c, st in (('1', st1), ('2', st2)):
            a = np.full(n, np.nan, dtype=col.dtype)
            a[rows_k] = col[cp[st]]
            rows[nm + c] = a
    keep = np.zeros(n, dtype=bool)
    keep[rows_k] = True
    pm = px = None
    if B is not None:
        key = {(int(s), int(i)): j for j, (s, i) in
               enumerate(zip(B['star'], B['source_id']))}
        if len(key) != len(B['star']):
            raise ValueError("pull B: repeated (star, source_id)")
        sid = np.asarray(A['source_id'], dtype=np.int64)

        def _jj(st):
            # rows of pull B of the counterparts of stars st
            try:
                return np.array([key[(int(s), int(sid[cp[s]]))]
                                 for s in st], dtype=np.int64)
            except KeyError as e:
                raise ValueError(f"pull B lacks counterpart {e}")
        pm = {}
        for nm in ('pmra', 'pmdec'):
            col = B[nm]
            for c, st in (('1', st1), ('2', st2)):
                jj = _jj(st)
                a = np.full(n, np.nan, dtype=col.dtype)
                a[rows_k] = col[jj]
                pm[nm + c] = a
        rows.update(pm)
        # T3_PLX=dr4 only: the parallax column of pull B (untouched else)
        if plxsw == 'dr4':
            col = B['parallax']
            px = {}
            for c, st in (('1', st1), ('2', st2)):
                a = np.full(n, np.nan, dtype=col.dtype)
                a[rows_k] = col[_jj(st)]
                px['parallax' + c] = a
    # T3_VEL=edr3: pm stays None, so _arrays takes the catalogue's own
    # proper motions for the velocities
    src = 'pull' if B is not None else ('edr3' if vel == 'edr3' else None)
    Ar = LDR._arrays(d, keep=keep, pm=pm, vel=src is not None, px=px)
    assert np.array_equal(Ar['ok'], keep)
    # plxv = plx unless T3_PLX=dr4 (then the DR4 pair parallax)
    sig_O = LDR._sig_c(Ar['plxv'], rows)[Ar['ok']]
    qual = np.maximum(q1, q2)[kept]
    if plxsw == 'dr4':
        out(PLX_LINE)
        _plx_report(d, rows_k, px, out)
    if qmem == 'edr3':
        qual = _qmem_edr3(Ar, qual, qs_, out)
    L = LDR._assemble(Ar, sig_O, qual)
    L.update(lost=rep, has_vel=src is not None, vel_source=src, stat=stat,
             rows=rows)
    return L


# ---------------------------------------------------- EDR3 stand-in
def edr3_as_pull(d, dirname, with_b=True, drop=0):
    """the frozen EDR3 stars in the format of pulls A and B (FITS):
    position = the moved position, ref_epoch 2017.5, astro_pipeline 3,
    astrometric_params 95, quality_flag 0, G = EDR3 G, proper motions,
    errors, ruwe = the catalogue values with the catalogue's dtypes,
    astrometric_gof_al = ruwe (stand-in), flags False,
    astrometry_origin 0 (stand-in). drop = N > 0 leaves out the rows (A
    and B) of one star in each of N pairs drawn without replacement with
    seed DROP_SEED (component drawn from the same generator). Returns the
    dropped pair indices (sorted)."""
    from astropy.table import Table
    os.makedirs(dirname, exist_ok=True)
    for f in glob.glob(os.path.join(dirname, 'pull[AB].*')):
        os.remove(f)
    ok = frozen(d)
    idx = np.nonzero(ok)[0]
    up = upload_table(d, ok)
    ns = len(up['star'])
    tA = Table()
    tA['star'] = up['star']
    tA['source_id'] = _per_star(d, idx, 'source_id', np.int64)
    tA['ra'] = up['ra_t']
    tA['dec'] = up['dec_t']
    tA['ref_epoch'] = np.full(ns, REF_EPOCH)
    tA['astro_pipeline'] = np.full(ns, 3, dtype=np.int16)
    tA['astrometric_params'] = np.full(ns, SIXPAR, dtype=np.int16)
    tA['quality_flag'] = np.zeros(ns, dtype=np.int16)
    for nm in ('pmra_error', 'pmdec_error', 'pmra_pmdec_corr', 'ruwe'):
        tA[nm] = _per_star(d, idx, nm)
    tA['astrometric_gof_al'] = _per_star(d, idx, 'ruwe')
    tA['visibility_periods_used'] = _per_star(d, idx,
                                              'visibility_periods_used')
    tA['unreliable_astrometry'] = np.zeros(ns, dtype=bool)
    tA['blended'] = np.zeros(ns, dtype=bool)
    tA['phot_g_mean_mag'] = _per_star(d, idx, 'phot_g_mean_mag')
    tA['astrometry_origin'] = np.zeros(ns, dtype=np.int16)
    assert tuple(tA.colnames) == COLS_A
    keep = np.ones(ns, dtype=bool)
    pr = np.array([], dtype=np.int64)
    if drop:
        rng = np.random.default_rng(DROP_SEED)
        pr = rng.choice(ns // 2, size=drop, replace=False)
        keep[2*pr + rng.integers(0, 2, size=drop)] = False
    tA[keep].write(os.path.join(dirname, 'pullA.fits'), overwrite=True)
    if with_b:
        tB = Table()
        tB['star'] = up['star']
        tB['source_id'] = tA['source_id']
        for nm in ('pmra', 'pmdec', 'parallax'):
            tB[nm] = _per_star(d, idx, nm)
        tB[keep].write(os.path.join(dirname, 'pullB.fits'), overwrite=True)
    return np.sort(pr)


def view(d, L, path):
    """a FITS table with the columns calcs/stage4q_perspective.py reads,
    every catalogue row; proper motions and their errors = the pulled
    values at the kept pairs and NaN elsewhere (L = a build() result
    with pull B)"""
    from astropy.table import Table
    if not L['has_vel']:
        raise ValueError("view needs pull B (proper motions)")
    t = Table()
    for nm in ('parallax1', 'parallax2', 'parallax_error1',
               'parallax_error2', 'phot_g_mean_mag1', 'phot_g_mean_mag2',
               'sep_AU', 'R_chance_align', 'ra1', 'ra2', 'dec1', 'dec2',
               'dr2_radial_velocity1', 'dr2_radial_velocity2',
               'dr2_radial_velocity_error1', 'dr2_radial_velocity_error2'):
        t[nm] = np.asarray(d[nm])
    for nm in ('pmra', 'pmdec', 'pmra_error', 'pmdec_error'):
        for c in ('1', '2'):
            t[nm + c] = L['rows'][nm + c]
    t.write(path, overwrite=True)


# ------------------------------------------------------------- gates
def _h(a):
    """SHA-256 of an array's values (byte order normalized to native,
    dtype included), or 'None' for None."""
    if a is None:
        return 'None'
    a = np.asarray(a)
    a = np.ascontiguousarray(a.astype(a.dtype.newbyteorder('=')))
    return hashlib.sha256(a.dtype.str.encode() + a.tobytes()).hexdigest()


def array_hashes(L, Q):
    """{name: sha256} for every array of a t3_load result L and of its
    t3_strata Q (gate C0's list)."""
    out = {}
    for k in ('ok', 's_d', 'Mtot_d', 'vt_d', 'gam_d', 'sig_c', 'sig_S',
              'sig_O', 'qual'):
        out[k] = _h(L[k])
    for k in ('data_2d', 'noise_pool', 'noise_pool_O'):
        if L[k] is None:
            out[k] = 'None'
            continue
        for i, a in enumerate(L[k]):
            out[f'{k}[{i}]'] = _h(a)
    for i, a in enumerate(Q['qmasks']):
        out[f'qmasks[{i}]'] = _h(a)
    for k in ('D2', 'PLs', 'PLOs'):
        if Q[k] is None:
            out[k] = 'None'
            continue
        for i, lst in enumerate(Q[k]):
            for j, a in enumerate(lst):
                out[f'{k}[{i}][{j}]'] = _h(a)
    return out


def _head_loader_hashes(d):
    """C0 'before' recomputed from the loader as committed at HEAD (git
    show), so the gate file regenerates after the edit"""
    import types
    src = subprocess.run(['git', 'show', 'HEAD:calcs/dr4_t3_loader.py'],
                         capture_output=True, check=True).stdout.decode()
    mod = types.ModuleType('dr4_t3_loader_head')
    exec(compile(src, 'HEAD:calcs/dr4_t3_loader.py', 'exec'), mod.__dict__)
    L = mod.t3_load('edr3', 'scale:1', d=d)
    return array_hashes(L, mod.t3_strata(L))


def _quiet(*a, **k):
    pass


def _gate_c4(d, base):
    """matcher gates on edited in-memory copies of the stand-in pulls"""
    rng = np.random.default_rng(20261208)
    A0 = base['A']
    lines = []
    ns = len(A0['star'])
    np_ = ns // 2

    def pick_pairs(k):
        return rng.choice(np_, size=k, replace=False)

    def run(A):
        logs = []
        try:
            L = build(d, dict(A=A, B=None), out=logs.append, vel='pull')
        except SystemExit as e:
            return dict(stop=e.code, logs=logs)
        return dict(stop=None, rep=L['lost'], logs=logs, L=L)

    def copyA():
        return {k: v.copy() for k, v in A0.items()}

    def drop(A, rows):
        m = np.ones(len(A['star']), dtype=bool)
        m[rows] = False
        return {k: v[m] for k, v in A.items()}

    def add_rows(A, rows, edit):
        B = {k: v[rows].copy() for k, v in A.items()}
        edit(B)
        return {k: np.concatenate([A[k], B[k]]) for k in A}

    def line(tag, ok, txt):
        lines.append(f"C4{tag} {txt} -> {'PASS' if ok else 'FAIL'}")

    # a. 7 stars in 7 pairs removed
    pr = pick_pairs(7)
    st = 2*pr + rng.integers(0, 2, size=7)
    r = run(drop(copyA(), st))
    rp = r['rep']
    line('a', rp['n_lost'] == 7 and rp['by_reason']['no candidate'] == 7,
         f"rows of 7 stars in 7 pairs removed: lost {rp['n_lost']}, "
         f"'no candidate' {rp['by_reason']['no candidate']} (expect 7, 7)")
    # b. second row 30 mas away, same G (5 stars)
    pr = pick_pairs(5)
    st5 = 2*pr + rng.integers(0, 2, size=5)

    def shifted(dg, dmas):
        def ed(B):
            B['dec'] = B['dec'] + dmas/3.6e6
            B['source_id'] = B['source_id'] + 7
            if dg:
                B['phot_g_mean_mag'] = (B['phot_g_mean_mag']
                                        + B['phot_g_mean_mag'].dtype.type(dg))
        return ed
    r = run(add_rows(copyA(), st5, shifted(0.0, 30.0)))
    rp = r['rep']
    line('b', rp['n_lost'] == 5
         and rp['by_reason']['several candidates'] == 5,
         f"5 stars with a second row 30 mas away, same G: lost "
         f"{rp['n_lost']}, 'several candidates' "
         f"{rp['by_reason']['several candidates']} (expect 5, 5)")
    # c. second rows with G offsets
    res = []
    for dg, want in ((0.349, 5), (-0.249, 5), (0.351, 0), (-0.251, 0)):
        r = run(add_rows(copyA(), st5, shifted(dg, 30.0)))
        res.append((dg, r['rep']['n_lost'], want))
    line('c', all(n == w for _, n, w in res),
         "second rows with G +0.349 / -0.249 / +0.351 / -0.251: lost "
         + ' / '.join(str(n) for _, n, _ in res) + " (expect 5 / 5 / 0 / 0)")
    # d. 4 stars' rows moved by 61 mas, then 59 mas
    pr = pick_pairs(4)
    st4 = 2*pr + rng.integers(0, 2, size=4)
    rr = {}
    for dm in (61.0, 59.0):
        A = copyA()
        A['dec'] = A['dec'].copy()
        A['dec'][st4] = A['dec'][st4] + dm/3.6e6
        rr[dm] = run(A)['rep']
    line('d', rr[61.0]['n_lost'] == 4
         and rr[61.0]['by_reason']['no candidate'] == 4
         and rr[61.0]['n_beyond'] == 4 and rr[59.0]['n_lost'] == 0,
         f"4 stars' rows moved 61 mas: lost {rr[61.0]['n_lost']}, 'no "
         f"candidate' {rr[61.0]['by_reason']['no candidate']}, rows beyond "
         f"{rr[61.0]['n_beyond']} (expect 4, 4, 4); moved 59 mas: lost "
         f"{rr[59.0]['n_lost']} (expect 0)")
    # e. astrometric_params 31 on 6 counterparts; code 7 everywhere
    pr = pick_pairs(6)
    st6 = 2*pr + rng.integers(0, 2, size=6)
    A = copyA()
    A['astrometric_params'] = A['astrometric_params'].copy()
    A['astrometric_params'][st6] = 31
    rp6 = run(A)['rep']
    A = copyA()
    A['astrometric_params'] = np.full_like(A['astrometric_params'], 7)
    r7 = run(A)
    fb = any(s.startswith('six-parameter FALLBACK') for s in r7['logs'])
    line('e', rp6['n_lost'] == 6
         and rp6['by_reason']['not six-parameter'] == 6
         and fb and r7['rep']['n_lost'] == 0,
         f"6 counterparts with astrometric_params 31: lost {rp6['n_lost']}, "
         f"'not six-parameter' {rp6['by_reason']['not six-parameter']} "
         f"(expect 6, 6); every row code 7: fallback line printed {fb}, "
         f"lost {r7['rep']['n_lost']} (expect True, 0)")
    # f. null ruwe in one star of 5 / 140 / 141 pairs; null gof in 3
    out_f = []
    for k in (5, 140, 141):
        pr = pick_pairs(k)
        stk = 2*pr + rng.integers(0, 2, size=k)
        A = copyA()
        A['ruwe'] = A['ruwe'].copy()
        A['ruwe'][stk] = np.nan
        rp = run(A)['rep']
        out_f.append((k, rp['n_lost'], rp['by_reason']['null ruwe'],
                      rp['stat']))
        if k == 141:
            A['astrometric_gof_al'] = A['astrometric_gof_al'].copy()
            A['astrometric_gof_al'][stk[:3]] = np.nan
            rp = run(A)['rep']
            g3 = (rp['n_lost'], rp['by_reason']['null gof'], rp['stat'])
    okf = (out_f[0][1:] == (5, 5, 'ruwe')
           and out_f[1][1:] == (140, 140, 'ruwe')
           and out_f[2][1:] == (0, 0, 'astrometric_gof_al')
           and g3 == (3, 3, 'astrometric_gof_al'))
    line('f', okf,
         "null ruwe in one star of 5 / 140 / 141 pairs: (lost, 'null ruwe',"
         " statistic) " + ' / '.join(str(x[1:]) for x in out_f)
         + f"; 141 plus null gof in 3 of them: (lost, 'null gof', "
         f"statistic) {g3} (expect (5, 5, ruwe) / (140, 140, ruwe) / (0, 0,"
         f" gof) ; (3, 3, gof))")
    # g. null G in 9 counterpart rows
    pr = pick_pairs(9)
    st9 = 2*pr + rng.integers(0, 2, size=9)
    A = copyA()
    A['phot_g_mean_mag'] = A['phot_g_mean_mag'].copy()
    A['phot_g_mean_mag'][st9] = np.nan
    rp = run(A)['rep']
    line('g', rp['n_lost'] == 0 and rp['n_cp_nullG'] == 9,
         f"null G in 9 counterpart rows: lost {rp['n_lost']}, matched by "
         f"position alone {rp['n_cp_nullG']} (expect 0, 9)")
    # h. rows of one star removed in 703 / 704 pairs
    rh = {}
    for k in (703, 704):
        pr = pick_pairs(k)
        stk = 2*pr + rng.integers(0, 2, size=k)
        rh[k] = run(drop(copyA(), stk))
    a703, a704 = rh[703], rh[704]
    st703 = a703['stop'] is None and a703['rep']['n_lost'] == 703
    st704 = a704['stop'] == 3 and any(s.startswith('STOP:')
                                      for s in a704['logs'])
    line('h', st703 and st704,
         f"one star removed in 703 pairs: lost "
         f"{a703['rep']['n_lost'] if a703['stop'] is None else 'STOP'}, "
         f"no STOP {a703['stop'] is None}; in 704 pairs: STOP line "
         f"{any(s.startswith('STOP:') for s in a704['logs'])}, exit code "
         f"{a704['stop']} (expect 703, True; True, 3)")
    # i. one row with ref_epoch 2016.0
    A = copyA()
    A['ref_epoch'] = A['ref_epoch'].copy()
    A['ref_epoch'][int(rng.integers(0, ns))] = 2016.0
    try:
        run(A)
        raised = False
    except ValueError:
        raised = True
    line('i', raised, f"one row with ref_epoch 2016.0 raises: {raised}")
    return lines


def _stage4q(path=None):
    """stdout of calcs/stage4q_perspective.py (catalogue or a view)"""
    env = dict(os.environ)
    env.pop('STAGE4Q_PATH', None)
    if path:
        env['STAGE4Q_PATH'] = path
    r = subprocess.run([sys.executable, '-X', 'utf8',
                        'calcs/stage4q_perspective.py'], env=env,
                       capture_output=True, check=True)
    return r.stdout.decode('utf-8').replace('\r\n', '\n')


def _reader_tail(cfg_path, mode='letters', start='[simple', extra=()):
    """one reader run; lines of its output file after the first line that
    starts with `start` ('[simple': from that line on; 'pairs from': the
    lines after it, since that line names the source)"""
    r = subprocess.run([sys.executable, '-X', 'utf8', 'calcs/dr4_t3_read.py',
                        mode, '--config', cfg_path, *extra],
                       capture_output=True, check=True,
                       env=dict(os.environ, T3_PULLDIR=STANDIN))
    tag = json.load(io.open(cfg_path, encoding='utf-8'))['tag']
    with io.open(f'data/dr4_t3_read_{tag}_{mode}.txt',
                 encoding='utf-8') as f:
        txt = f.read().splitlines()
    i0 = next(i for i, s in enumerate(txt) if s.lstrip().startswith(start))
    return txt[i0 + (start == 'pairs from'):], r


def gates():
    from astropy.io import fits
    t0 = time.time()
    G = []

    def rep(s):
        print(s, flush=True)
        G.append(s)
    rep(f"DR4 Test 3, code block C gates (calcs/dr4_t3_spec_C.md s. C.2), "
        f"written {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC "
        f"by calcs/dr4_t3_build.py gates; EDR3 data only, no DR4 table read")
    d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
    # C0
    before = json.load(io.open(C0_BEFORE, encoding='utf-8'))
    head = _head_loader_hashes(d)
    L = LDR.t3_load('edr3', 'scale:1', d=d)
    after = array_hashes(L, LDR.t3_strata(L))
    same = sum(after.get(k) == v for k, v in before.items())
    c0 = (same == len(before) and head == before
          and set(after) == set(before))
    rep(f"C0 loader after the edit vs before (stored {C0_BEFORE}, made with "
        f"the unedited loader; recomputed now from git HEAD: identical "
        f"{head == before}): {same}/{len(before)} array SHA-256 identical "
        f"(mask {int(L['ok'].sum())} pairs) -> {'PASS' if c0 else 'FAIL'}")
    # C1
    try:
        okf = frozen(d)
        c1 = int(okf.sum()) == NPAIR
        txt = f"{int(okf.sum())} pairs, ids equal {IDS} in order"
    except ValueError as e:
        c1, txt = False, str(e)
    rep(f"C1 frozen(d): {txt} -> {'PASS' if c1 else 'FAIL'}")
    # C2
    edr3_as_pull(d, STANDIN, with_b=True)
    edr3_as_pull(d, STANDIN_A, with_b=False)
    logs = []
    LD = build(d, read_pulls(STANDIN), out=logs.append, vel='pull')
    hD = array_hashes(LD, LDR.t3_strata(LD))
    same2 = sum(hD.get(k) == v for k, v in before.items())
    so = _h(LD['sig_O']) == _h(LD['sig_S'])
    c2 = (same2 == len(before) and so and LD['lost']['n_lost'] == 0
          and LD['lost']['max_cp_dist'] < 1e-6 and LD['has_vel'])
    rep(f"C2 stand-in pulls A+B ({STANDIN}) through build: {same2}/"
        f"{len(before)} SHA-256 equal to C0; sig_O == sig_S bit for bit "
        f"{so}; lost {LD['lost']['n_lost']}; largest counterpart distance "
        f"{LD['lost']['max_cp_dist']:.2e} mas (bar < 1e-6); statistic "
        f"{LD['stat']} -> {'PASS' if c2 else 'FAIL'}")
    # the same through t3_load('dr4', 'table') (env T3_PULLDIR)
    os.environ['T3_PULLDIR'] = STANDIN
    os.environ['T3_VEL'] = 'pull'
    LT = LDR.t3_load('dr4', 'table', d=d)
    c2b = array_hashes(LT, LDR.t3_strata(LT)) == hD
    rep(f"C2b t3_load('dr4', 'table') with T3_PULLDIR={STANDIN}: hashes "
        f"equal to C2 {c2b} -> {'PASS' if c2b else 'FAIL'}")
    # C3
    LA = build(d, read_pulls(STANDIN_A), out=_quiet, vel='pull')
    hA = array_hashes(LA, LDR.t3_strata(LA))
    keys3 = [k for k in before if not (k.startswith(('vt_d', 'gam_d',
                                                     'data_2d', 'D2')))]
    same3 = sum(hA.get(k) == before[k] for k in keys3)
    none3 = (LA['vt_d'] is None and LA['gam_d'] is None
             and LA['data_2d'] is None and LDR.t3_strata(LA)['D2'] is None)
    c3 = same3 == len(keys3) and none3 and not LA['has_vel']
    rep(f"C3 stand-in pull A only ({STANDIN_A}): {same3}/{len(keys3)} "
        f"SHA-256 equal to C0 (ok, s_d, Mtot_d, sig_c, sig_S, sig_O, qual, "
        f"pools, qmasks, PLs, PLOs); vt_d, gam_d, data_2d, D2 None {none3} "
        f"-> {'PASS' if c3 else 'FAIL'}")
    # C3b: pull A only, velocities from the EDR3 catalogue (T3_VEL=edr3)
    logs = []
    LE = build(d, read_pulls(STANDIN_A), out=logs.append, vel='edr3')
    hE = array_hashes(LE, LDR.t3_strata(LE))
    sameE = sum(hE.get(k) == v for k, v in before.items())
    c3b = (sameE == len(before) and LE['vel_source'] == 'edr3'
           and logs[0] == EV_LINE)
    rep(f"C3b stand-in pull A only with T3_VEL=edr3: {sameE}/{len(before)} "
        f"SHA-256 equal to C0; vel_source {LE['vel_source']!r}; first "
        f"output line is the stand-in line {logs[0] == EV_LINE} -> "
        f"{'PASS' if c3b else 'FAIL'}")
    # C3c: pulls A+B with T3_VEL=edr3 must raise
    try:
        build(d, read_pulls(STANDIN), out=_quiet, vel='edr3')
        c3c = False
    except ValueError:
        c3c = True
    rep(f"C3c stand-in pulls A+B with T3_VEL=edr3 raises: {c3c} -> "
        f"{'PASS' if c3c else 'FAIL'}")
    # C3d: one star dropped in 7 pairs (A+B)
    edr3_as_pull(d, STANDIN_D7, with_b=True, drop=7)
    L7 = build(d, read_pulls(STANDIN_D7), out=_quiet, vel='pull')
    Q7 = LDR.t3_strata(L7)
    k = L7['ok'][L['ok']]                 # kept, over the 14,071 pairs
    nk = int(L7['ok'].sum())
    per = ('s_d', 'Mtot_d', 'vt_d', 'gam_d', 'sig_S', 'sig_O', 'qual')
    lens = all(len(L7[x]) == nk for x in per)
    nq = int(sum(int(m.sum()) for m in Q7['qmasks']))
    ok_exp = L['ok'].copy()
    ok_exp[np.nonzero(L['ok'])[0][~k]] = False
    eq = [np.array_equal(L7['ok'], ok_exp),
          np.array_equal(L7['sig_c'], L['sig_c'])]
    eq += [np.array_equal(L7[x], L[x][k]) for x in per]
    s0, v0, g0 = L['s_d'][k], L['vt_d'][k], L['gam_d'][k]
    for bi, b in enumerate(SBINS):
        m = (s0 >= b[0]) & (s0 < b[1])
        h, _, _ = np.histogram2d(np.clip(v0[m], 0.021, 5.9), g0[m],
                                 bins=[LDR.VE, LDR.GE])
        eq.append(np.array_equal(L7['data_2d'][bi], h.astype(float)))
        eq.append(np.array_equal(L7['noise_pool'][bi], L['sig_S'][k][m]))
        eq.append(np.array_equal(L7['noise_pool_O'][bi], L['sig_O'][k][m]))
    nc = L7['lost']['by_reason']['no candidate']
    c3d = (nk == 14064 and lens and nq == 14064 and all(eq) and nc == 7
           and L7['lost']['n_lost'] == 7)
    rep(f"C3d stand-in A+B with --drop 7 ({STANDIN_D7}): {nk} kept pairs; "
        f"every per-pair array of length {nk} {lens}; quartile masks sum "
        f"to {nq}; {sum(eq)}/{len(eq)} arrays (mask, sig_c, 7 per-pair "
        f"arrays, 4 data histograms, 4+4 pools) equal to the C0 arrays "
        f"restricted to the kept pairs; lost {L7['lost']['n_lost']}, 'no "
        f"candidate' {nc} (expect 14064, True, 14064, all, 7, 7) -> "
        f"{'PASS' if c3d else 'FAIL'}")
    # C4
    for s in _gate_c4(d, read_pulls(STANDIN_A)):
        rep(s)
    # C5
    vpath = os.path.join(STANDIN, 'view.fits')
    view(d, LD, vpath)
    stored = io.open('data/stage4q_perspective.txt',
                     encoding='utf-8-sig').read().replace('\r\n', '\n')
    fresh = _stage4q()
    viewed = _stage4q(vpath)
    sl, fl, vl = (s.splitlines() for s in (stored, fresh, viewed))
    nd_f = sum(a != b for a, b in zip(sl, fl)) + abs(len(sl) - len(fl))
    nd_v = sum(a != b for a, b in zip(sl, vl)) + abs(len(sl) - len(vl))
    anchors = all(any(a in s for s in vl) for a in (
        'pairs after stage2c cuts: 14071',
        'RV-subsample boost ratio  corrected: 1.0784',
        'corrected CI: 1.052-1.103'))
    c5 = nd_v == 0 and anchors
    rep(f"C5 anchor: stored data/stage4q_perspective.txt vs a fresh run on "
        f"the catalogue: {nd_f} differing lines of {len(sl)}"
        f"{' (REPORTED FIRST: the stored text differs)' if nd_f else ''}; "
        f"vs the run on the view of the stand-in pulls (STAGE4Q_PATH): "
        f"{nd_v} differing lines; anchor lines (14071 pairs, corrected "
        f"1.0784, CI 1.052-1.103) present {anchors} -> "
        f"{'PASS' if c5 else 'FAIL'}")
    # C5b (added, not a pass mark of the spec): where the differing lines
    # come from. The view run against the fresh catalogue run, and the
    # stored file against the two scripts that wrote it in sequence.
    cc = subprocess.run([sys.executable, '-X', 'utf8',
                         'calcs/stage4q_ceilingcheck.py'], capture_output=True,
                        check=True).stdout.decode('utf-8')
    cl = cc.replace('\r\n', '\n').splitlines()
    nfv = sum(a != b for a, b in zip(fl, vl)) + abs(len(fl) - len(vl))
    both = fl + cl
    nsb = sum(a != b for a, b in zip(sl, both)) + abs(len(sl) - len(both))
    rep(f"C5b view run vs fresh catalogue run of stage4q_perspective.py: "
        f"{nfv} differing lines of {len(fl)}; stored file vs the fresh "
        f"output of stage4q_perspective.py ({len(fl)} lines) followed by "
        f"that of calcs/stage4q_ceilingcheck.py ({len(cl)} lines): {nsb} "
        f"differing lines of {len(sl)} -> "
        f"{'PASS' if (nfv == 0 and nsb == 0) else 'FAIL'}")
    # C6
    te, _ = _reader_tail('calcs/dr4_t3_cfg_edr3x.json')
    td, _ = _reader_tail('calcs/dr4_t3_cfg_edr3x_dr4.json')
    c6 = te == td and len(te) > 0
    rep(f"C6 reader letters, config edr3x with \"source\": \"edr3\" vs "
        f"\"dr4\" (T3_PULLDIR={STANDIN}): {len(te)} vs {len(td)} lines from "
        f"the first '[simple' line, identical {te == td} -> "
        f"{'PASS' if c6 else 'FAIL'}")
    # C6b (added): letters never reads the per-pair cells; the bootstrap
    # does (pairs(cfg) -> t3_load), so it exercises the source key
    nb = ('--nboot', '20')
    be, _ = _reader_tail('calcs/dr4_t3_cfg_edr3x.json', 'bootstrap',
                         'pairs from', nb)
    bd, _ = _reader_tail('calcs/dr4_t3_cfg_edr3x_dr4.json', 'bootstrap',
                         'pairs from', nb)
    be, bd = ([re.sub(r'\b\d+ s\b', 'N s', x) for x in t] for t in (be, bd))
    c6b = be == bd and len(be) > 0
    rep(f"C6b (added) reader bootstrap --nboot 20, same two configs: {len(be)}"
        f" vs {len(bd)} lines after the 'pairs from t3_load(...)' line "
        f"(elapsed seconds masked), identical {be == bd} -> "
        f"{'PASS' if c6b else 'FAIL'}")
    # C7
    scr = ('calcs/stage7j_marginal.py', 'calcs/stage9i_finealpha.py',
           'calcs/stage9j_stdext.py')
    r = subprocess.run([sys.executable, '-X', 'utf8', '-c',
                        "import ast,sys; [ast.parse(open(f, encoding='utf-8')"
                        ".read()) for f in sys.argv[1:]]", *scr],
                       capture_output=True)
    diff = subprocess.run(['git', 'diff', '-U0', 'HEAD', '--', *scr],
                          capture_output=True).stdout.decode('utf-8')
    added = [s for s in diff.splitlines()
             if s.startswith('+') and not s.startswith('+++')]
    removed = [s for s in diff.splitlines()
               if s.startswith('-') and not s.startswith('---')]
    c7 = r.returncode == 0
    rep(f"C7 the three scripts parse (ast): exit {r.returncode}; diff vs "
        f"HEAD: {len(added)} lines added, {len(removed)} changed or removed "
        f"(each read in the diff: new code sits behind T3_SRC == 'dr4', "
        f"apart from the T3_SRC definition; see the report) -> "
        f"{'PASS' if c7 else 'FAIL'}")
    rep(f"(gates C0-C7: {time.time()-t0:.0f} s)")
    with io.open(GATES, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(G) + '\n')
    print(f"written {GATES}")


def main():
    a = sys.argv[1:]
    if not a:
        print(__doc__)
        return
    from astropy.io import fits
    if a[0] == 'gates':
        gates()
        return
    if a[0] == 'c0before':
        from dr4_t3_loader import t3_load, t3_strata
        d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
        L = t3_load('edr3', 'scale:1', d=d)
        H = array_hashes(L, t3_strata(L))
        with io.open(C0_BEFORE, 'w', encoding='utf-8', newline='\n') as f:
            json.dump(H, f, indent=1)
        print(f'{len(H)} hashes written to {C0_BEFORE}')
        return
    d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
    if a[0] == 'upload':
        up = upload_table(d, frozen(d))
        write_csv(a[1], up, ('star', 'ra_t', 'dec_t', 'g_edr3'))
        print(f"{len(up['star'])} stars written to {a[1]}")
    elif a[0] == 'cpupload':
        pulls = read_pulls(a[1])
        okf = frozen(d)
        M = match(upload_table(d, okf), pulls['A'])
        hit = M['cp'] >= 0
        sid = np.asarray(pulls['A']['source_id'], dtype=np.int64)
        write_csv(a[2], dict(star=np.nonzero(hit)[0],
                             source_id=sid[M['cp'][hit]]),
                  ('star', 'source_id'))
        print(f"{int(hit.sum())} counterparts written to {a[2]}")
    elif a[0] == 'edr3pull':
        nd = int(a[a.index('--drop') + 1]) if '--drop' in a else 0
        edr3_as_pull(d, a[1], with_b='--no-b' not in a, drop=nd)
        print(f"stand-in pulls written to {a[1]}")
    elif a[0] == 'report':
        L = build(d, read_pulls(a[1]))
        print(f"kept pairs {int(L['ok'].sum())}, velocities {L['has_vel']}")
    else:
        raise SystemExit(f"unknown command {a[0]!r}")


if __name__ == '__main__':
    main()
