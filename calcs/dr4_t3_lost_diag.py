# DR4 Test 3: where the lost pairs of pull A come from. The registered
# matching rule (PREREG-DR4-T3T4.md Section 1, match() of
# calcs/dr4_t3_build.py) is run as written; then, as a diagnostic only,
# the same rule with the rows whose identifier is not in gaia_source
# (no G in pull A) left out of the candidates. Reads pull A only: no DR4
# proper motion or parallax.
#
# Usage (repo root): py -X utf8 calcs/dr4_t3_lost_diag.py
#   -> data/dr4_t3_lost_diag.txt
import io, os, sys, time
import numpy as np
from astropy.io import fits
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dr4_t3_build as B
import dr4_t3_loader as LDR

OUT = 'data/dr4_t3_lost_diag.txt'
L = []


def P(s):
    print(s)
    L.append(s)


def lost_pairs(reason):
    return (reason[0::2] != '') | (reason[1::2] != '')


d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
okf = B.frozen(d)
idx = np.nonzero(okf)[0]
up = B.upload_table(d, okf)
A = B.read_pulls(os.environ.get('T3_PULLDIR', LDR.PULLDIR))['A']
star = np.asarray(A['star'])
G = B._f64(A['phot_g_mean_mag'])
has = np.isfinite(G)
dist = B._dist_mas(B._f64(A['ra']), B._f64(A['dec']), up['ra_t'][star],
                   up['dec_t'][star])
P(f"DR4 Test 3, lost pairs of pull A, "
  f"{time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC "
  f"(pull A only; no DR4 proper motion or parallax read)")
P(f"rows of pull A (astro_pipeline = 3, within {B.R_MATCH_MAS:g} mas): "
  f"{len(star)} for {len(up['star'])} stars; identifier in gaia_source "
  f"(G present): {int(has.sum())}; not in gaia_source (no G): "
  f"{int((~has).sum())}")
P(f"distance to the moved EDR3 position: rows with G median "
  f"{np.median(dist[has]):.2f} mas, largest {dist[has].max():.2f}; rows "
  f"without G median {np.median(dist[~has]):.2f} mas, smallest "
  f"{dist[~has].min():.2f}")

M = B.match(up, A, out=lambda s: None)
rs = M['reason']
lp = lost_pairs(rs)
P(f"registered rule: unmatched stars "
  f"{ {k: int((rs == k).sum()) for k in B.REASONS} }; pairs lost "
  f"{int(lp.sum())} of {len(lp)} = {100*lp.mean():.2f}% (Test 3 stops "
  f"above {B.LOST_STOP:.0%}, that is from "
  f"{int(np.floor(B.LOST_STOP*len(lp))) + 1} pairs)")

A2 = {k: v[has] for k, v in A.items()}
M2 = B.match(up, A2, out=lambda s: None)
r2 = M2['reason']
l2 = lost_pairs(r2)
P(f"diagnostic, not a registered rule: candidates only among the rows "
  f"whose identifier is in gaia_source: unmatched stars "
  f"{ {k: int((r2 == k).sum()) for k in B.REASONS} }; pairs lost "
  f"{int(l2.sum())} of {len(l2)}")

sep = np.asarray(d['sep_AU'][idx], dtype=np.float64)/1e3
P("lost under the registered rule, by separation bin (kAU):")
for b in B.SBINS:
    m = (sep >= b[0]) & (sep < b[1])
    P(f"  {b[0]:g}-{b[1]:g}: {int((lp & m).sum())} of {int(m.sum())} pairs "
      f"= {100*(lp & m).sum()/m.sum():.1f}%")
g = up['g_edr3']
multi = rs == B.REASONS[1]
P("stars with several candidates under the registered rule, by EDR3 G:")
for lo, hi in ((0, 9), (9, 11), (11, 13), (13, 15), (15, 25)):
    m = (g >= lo) & (g < hi)
    P(f"  G {lo:g}-{hi:g}: {int((multi & m).sum())} of {int(m.sum())} stars "
      f"= {100*(multi & m).sum()/max(int(m.sum()), 1):.1f}%")
with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(L) + '\n')
