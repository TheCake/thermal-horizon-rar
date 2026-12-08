# DR4 Test 3, descriptive read: the further lookup of the dated addition
# of 2026-12-08 to PREREG-DR4-T3T4.md, A3 (e). For the rows of pull A,
# four columns of all_source_astrometry by identifier (no kinematic
# column), to report what the release says about the rows that are not
# in gaia_source. It decides nothing.
#
# Usage (repo root):
#   py -X utf8 calcs/dr4_t3_lookup_e.py pull     (archive jobs, recorded
#                                  in data/dr4_t3_jobs.json)
#   py -X utf8 calcs/dr4_t3_lookup_e.py report   -> data/dr4_t3_lookup_e.txt
import io, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dr4_t3_build as B
import dr4_t3_loader as LDR

OUT = 'data/dr4_t3_lookup_e.txt'
NROW = 3000
ADQL_E = f"""SELECT a.source_id, a.in_gaia_source, a.duplicated_source,
  a.astrometric_duplicate_source_id, a.raw_g_mean_mag
FROM TAP_UPLOAD.t3id AS u
JOIN {B.T_AGIS} AS a ON a.source_id = u.source_id"""
L = []


def P(s):
    print(s)
    L.append(s)


def pulldir():
    return os.environ.get('T3_PULLDIR', LDR.PULLDIR)


def pull():
    import dr4_t3_tap as T
    up = os.path.join(pulldir(), 'parts', 't3id.csv')
    t = T.run_parts('lookupE', ADQL_E, 't3id', up, NROW)
    if t is None:
        raise SystemExit("a part did not complete (data/dr4_t3_jobs.json)")
    out = os.path.join(pulldir(), 'lookupE.vot')
    t.write(out, format='votable', overwrite=True)
    print(f"{len(t)} rows written to {out}")


def report():
    from astropy.io import fits
    E = B._read_one(os.path.join(pulldir(), 'lookupE.vot'))
    A = B.read_pulls(pulldir())['A']
    d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
    up = B.upload_table(d, B.frozen(d))
    P(f"DR4 Test 3, lookup (e) of the dated addition of 2026-12-08, "
      f"{time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC (no "
      f"kinematic column; decides nothing)")
    sidA = np.asarray(A['source_id'], dtype=np.int64)
    sidE = np.asarray(E['source_id'], dtype=np.int64)
    o = np.argsort(sidE)
    pos = np.searchsorted(sidE[o], sidA)
    pos = np.clip(pos, 0, len(sidE) - 1)
    found = sidE[o][pos] == sidA
    P(f"rows of pull A {len(sidA)}; identifiers returned {len(sidE)} "
      f"(distinct {len(np.unique(sidE))}); rows of pull A found "
      f"{int(found.sum())}")
    e = {k: v[o][pos] for k, v in E.items()}
    ins = B._in_src(A)
    star = np.asarray(A['star'], dtype=np.int64)

    def tf(a):
        a = np.ma.filled(a, False) if isinstance(a, np.ma.MaskedArray) else a
        a = np.asarray(a)
        if a.dtype.kind in 'USO':
            return np.char.lower(a.astype(str)) == 'true'
        return a.astype(bool)

    flag = tf(e['in_gaia_source'])
    P(f"in_gaia_source true: {int((flag & found).sum())} rows; equal to "
      f"'identifier found in gaia_source by pull A' in "
      f"{int(((flag == ins) & found).sum())} of {int(found.sum())} rows")
    dup = tf(e['duplicated_source'])
    dsid = e['astrometric_duplicate_source_id']
    dnull = np.ma.getmaskarray(dsid) if isinstance(dsid, np.ma.MaskedArray) \
        else np.zeros(len(sidA), dtype=bool)
    dval = np.asarray(np.ma.filled(dsid, 0) if isinstance(
        dsid, np.ma.MaskedArray) else dsid).astype(np.int64)
    dnull = dnull | (dval == 0)
    # identifier of the star's own row (the one row in gaia_source)
    own = np.full(len(up['star']), -1, dtype=np.int64)
    own[star[ins]] = sidA[ins]
    g = B._f64(e['raw_g_mean_mag'])
    gown = np.full(len(up['star']), np.nan)
    gown[star[ins]] = g[ins]
    for name, m in (('rows in gaia_source', ins & found),
                    ('rows not in gaia_source', ~ins & found)):
        n = int(m.sum())
        P(f"{name}: {n}")
        if not n:
            continue
        P(f"  duplicated_source true: {int((dup & m).sum())}")
        P(f"  astrometric_duplicate_source_id present: "
          f"{int((~dnull & m).sum())}; of these equal to the identifier "
          f"of the star's row in gaia_source: "
          f"{int((~dnull & m & (dval == own[star])).sum())}")
        gm = g[m]
        P(f"  raw_g_mean_mag present: {int(np.isfinite(gm).sum())}"
          + (f"; median {np.nanmedian(gm):.2f}" if np.isfinite(gm).any()
             else ''))
        if name.endswith('not in gaia_source') and np.isfinite(gm).any():
            dg = gm - gown[star[m]]
            ok = np.isfinite(dg)
            q = np.percentile(dg[ok], [10, 50, 90])
            P(f"  raw_g_mean_mag minus that of the star's own row "
              f"({int(ok.sum())} rows): 10th, 50th, 90th percentile "
              f"{q[0]:+.2f}, {q[1]:+.2f}, {q[2]:+.2f} mag")
    # rows in gaia_source that are named as the duplicate of another row
    with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(L) + '\n')


if __name__ == '__main__':
    {'pull': pull, 'report': report}[sys.argv[1]]()
