# DR4 Test 3, descriptive read: the third pull (dated addition of
# 2026-12-11 to calcs/dr4_t3_spec_D.md). For the rows of pull A, columns
# of gaiadr4.gaia_source by identifier: the proper motions the release
# adopts (for a star with a companion solution they come from that
# solution), its radial velocities, and the image, spectroscopy and
# photometry columns that the ladder of cuts of the same addition uses.
# The descriptive read fires no letter and moves no credence.
#
# Usage (repo root):
#   py -X utf8 calcs/dr4_t3_pull_c.py pull     (archive jobs, recorded
#                                  in data/dr4_t3_jobs.json)
#   py -X utf8 calcs/dr4_t3_pull_c.py report   -> data/dr4_t3_pullC_report.txt
import io, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dr4_t3_build as B
import dr4_t3_loader as LDR

OUT = 'data/dr4_t3_pullC_report.txt'
NROW = 3000
COLS = ('source_id', 'astrometry_origin', 'astrometric_params',
        'pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'pmra_pmdec_corr',
        'parallax', 'parallax_error', 'ruwe', 'astrometric_excess_noise',
        'visibility_periods_used', 'blended', 'unreliable_astrometry',
        'ipd_frac_multi_peak', 'ipd_frac_odd_win',
        'ipd_gof_harmonic_amplitude', 'ipd_frac_high_gof',
        'radial_velocity', 'radial_velocity_error', 'radial_velocity_origin',
        'rv_nb_transits', 'rv_renormalised_gof',
        'rv_single_outlier_probability', 'rv_assumed_sb2',
        'fraction_double_lined', 'has_systemic_rv', 'rv_used_in_astrometry',
        'vbroad', 'phot_g_mean_mag', 'phot_bp_mean_mag', 'phot_rp_mean_mag',
        'bp_rp', 'phot_variable_flag')
ADQL_C = ("SELECT " + ', '.join('s.' + c for c in COLS)
          + f"\nFROM TAP_UPLOAD.t3id AS u\nJOIN {B.T_SRC} AS s "
          "ON s.source_id = u.source_id")
L = []


def P(s):
    print(s)
    L.append(s)


def pulldir():
    return os.environ.get('T3_PULLDIR', LDR.PULLDIR)


def path():
    return os.path.join(pulldir(), 'pullC.vot')


def pull():
    import dr4_t3_tap as T
    up = os.path.join(pulldir(), 'parts', 't3id.csv')
    t = T.run_parts('pullC', ADQL_C, 't3id', up, NROW)
    if t is None:
        raise SystemExit("a part did not complete (data/dr4_t3_jobs.json)")
    t.write(path(), format='votable', overwrite=True)
    print(f"{len(t)} rows written to {path()}")


def report():
    """row and null counts only: no proper motion, radial velocity or
    other value of the pull is printed here"""
    C = B._read_one(path())
    A = B.read_pulls(pulldir())['A']
    P(f"DR4 Test 3, third pull (dated addition of 2026-12-11), "
      f"{time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC (row and "
      f"null counts; no kinematic value)")
    sidA = np.asarray(A['source_id'], dtype=np.int64)
    sidC = np.asarray(C['source_id'], dtype=np.int64)
    ins = B._in_src(A)
    found = np.isin(sidA, sidC)
    P(f"rows of pull A {len(sidA)}, of which in gaia_source {int(ins.sum())}"
      f"; rows returned {len(sidC)} (distinct identifiers "
      f"{len(np.unique(sidC))}); rows of pull A found {int(found.sum())}; "
      f"found equals 'in gaia_source' in {int((found == ins).sum())} rows")
    for c in COLS[1:]:
        a = C[c]
        m = np.ma.getmaskarray(a) if isinstance(a, np.ma.MaskedArray) \
            else np.zeros(len(sidC), dtype=bool)
        v = np.asarray(np.ma.filled(a, 0) if isinstance(
            a, np.ma.MaskedArray) else a)
        if v.dtype.kind == 'f':
            m = m | ~np.isfinite(v)
        P(f"  {c}: dtype {v.dtype.kind}, null {int(m.sum())}")
    with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(L) + '\n')


if __name__ == '__main__':
    {'pull': pull, 'report': report}[sys.argv[1]]()
