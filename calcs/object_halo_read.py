"""object_halo_read.py: section H of the dated addition of 2026-12-14 to OBJECT-TABLE.md. Do the published dark-halo
fits of the SPARC rotation curves still take a heavy stellar disk for the nine gas-dominated first-half disks of
66 to 163 km/s that ask for one in our own fits? A reading of published tables; nothing is fitted here.

sources (retrieved 2026-12-14; the files sit under data/ext_seed/, which git does not track):
  Li, Lelli, McGaugh and Schombert 2020 (ApJS 247, 31; arXiv:2001.10538), machine-readable Table 1: twelve fits per
  galaxy (seven halo profiles; flat priors on the halo for all seven, the paper's "LCDM priors" as well for five)
    the journal's table as VizieR holds it, J/ApJS/247/31/table1, taken from the CfA mirror:
      https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/247/31/table1&-out.max=unlimited&-out.all
    beside it, as a cross-check, the authors' files on the SPARC site, Fits/ByModel/Table/parameter_*.mrt inside
      https://astroweb.cwru.edu/SPARC/PXL/Fits.tar.gz
  Li, Lelli, McGaugh and Schombert 2018 (A&A 615, A3; arXiv:1803.00022), fits of the radial acceleration relation
    the table of the appendix, file Table.tex of https://arxiv.org/e-print/1803.00022 (v2)
    beside it, as a cross-check, parameter_RAR.mrt of the same Fits.tar.gz
  in both papers the disk's mass-to-light ratio at 3.6 micron carries a prior centred on 0.5 with a width of 0.1 dex
  (bulges: 0.7), distance and inclination are fitted as well under Gaussian priors, and the tabulated values are
  those of the maximum of the posterior probability; the tables carry a reduced chi-squared

first half of the object table only: every table is filtered by name while it is loaded, the rows of all other
galaxies are dropped before anything is counted or printed

usage, from the repository root:
    py -I -X utf8 calcs/object_halo_read.py data/ext_seed/li2020/vizier_J_ApJS_247_31_table1.tsv
        data/ext_seed/li2020/sparc_Fits_ByModel_Table data/ext_seed/li2018/arxiv_1803.00022v2_Table.tex
        data/ext_seed/li2018/sparc_Fits_parameter_RAR.mrt data/object_table.csv data/object_own.csv
        data/object_halo_read.txt
"""
import csv
import hashlib
import math
import os
import re
import statistics
import sys

# fixed on 2026-12-14 before any row of a galaxy was read: the line's table, fit and column, and the threshold
LINE_TABLE = 'J/ApJS/247/31/table1'         # the journal's machine-readable Table 1 as VizieR holds it
LINE_MODEL = 'NFW-LCDM'                     # the NFW profile with the paper's LCDM priors (label of the paper's Table 1)
LINE_COLUMN = 'Ydisk'                       # "Stellar mass-to-light ratio for disks", solar units at 3.6 micron
THRESH = 1.0                                # twice the catalogue's 0.5; "above" is strictly above
V_LO, V_HI = 66.2, 163.0                    # km/s, the band
ASK = 2.0                                   # a galaxy asks if its own disk factor 10**own0 is above this
ML = 0.5                                    # the catalogue's mass-to-light ratio at 3.6 micron
MODELS = (('pISO-Flat', 'parameter_pISO.mrt'), ('Burkert-Flat', 'parameter_Burkert.mrt'),
          ('NFW-Flat', 'parameter_NFW_Flat.mrt'), ('NFW-LCDM', 'parameter_NFW_LCDM.mrt'),
          ('Einasto-Flat', 'parameter_Einasto_Flat.mrt'), ('Einasto-LCDM', 'parameter_Einasto_LCDM.mrt'),
          ('DC14-Flat', 'parameter_DC14_Flat.mrt'), ('DC14-LCDM', 'parameter_DC14_LCDM.mrt'),
          ('coreNFW-Flat', 'parameter_coreNFW_Flat.mrt'), ('coreNFW-LCDM', 'parameter_coreNFW_LCDM.mrt'),
          ('Lucky13-Flat', 'parameter_Lucky13_Flat.mrt'), ('Lucky13-LCDM', 'parameter_Lucky13_LCDM.mrt'))
# loader check: IC2574 (first half) as printed in Table 1 of the 2020 paper (arXiv v2, Table1.tex): Ydisk, reduced chi2
PRINTED = {'pISO-Flat': (0.77, 2.51), 'Burkert-Flat': (0.69, 2.41), 'NFW-Flat': (0.26, 36.55), 'NFW-LCDM': (0.44, 36.30),
           'Einasto-Flat': (0.41, 36.30), 'Einasto-LCDM': (0.44, 36.30), 'DC14-Flat': (0.44, 2.17), 'DC14-LCDM': (0.42, 2.43),
           'coreNFW-Flat': (0.50, 3.08), 'coreNFW-LCDM': (0.43, 6.22), 'Lucky13-Flat': (0.54, 2.27), 'Lucky13-LCDM': (0.39, 2.70)}
PRINTED_2018 = 0.07                         # IC2574's disk ratio as stated in the text of the 2018 paper (section 3)
CHECK = 'IC2574'

a_viz, a_dir, a_tex, a_rar, a_tab, a_own, a_out = sys.argv[1:8]


def norm(s):
    s = re.sub(r'[^0-9A-Za-z-]', '', s).upper()
    m = re.match(r'(NGC|UGCA|UGC|IC|DDO|PGC)0*(\d.*)$', s)
    return m.group(1) + m.group(2) if m else s


def fl(s):
    try:
        return float(s)
    except ValueError:
        return None


def first_number(s):
    m = re.search(r'[-+]?\d+\.?\d*', s.replace('$', ''))
    return float(m.group(0)) if m else None


def sha(p):
    with open(p, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


# ---------------------------------------------------------------- the committed tables, first half only --
with open(a_tab, encoding='utf-8', newline='') as f:
    tab = {x['name']: x for x in csv.DictReader(f) if x['kind'] == 'disk' and x['half'] == 'first'}
with open(a_own, encoding='utf-8', newline='') as f:
    own = {x['name']: x for x in csv.DictReader(f) if x['name'] in tab}
first = {norm(n): n for n in tab}
assert len(first) == len(tab)


def keep(raw):
    """the object table's name if this is a first-half disk, else None (the row is then dropped)"""
    return first.get(norm(raw))


band = sorted(n for n, t in tab.items() if V_LO < float(t['V']) <= V_HI)
for n in band:
    assert tab[n]['half'] == 'first' and own[n]['half'] == 'first', n
    assert float(own[n]['gas_dominated']) == float(tab[n]['gas_dominated']) and float(tab[n]['gas_dominated']) in (0.0, 1.0), n
gas = {n: float(tab[n]['gas_dominated']) == 1.0 for n in band}
factor = {n: 10.0**float(own[n]['own0']) for n in band}
nine = [n for n in band if gas[n] and factor[n] > ASK]
three = [n for n in band if not gas[n] and factor[n] > ASK]
rest = [n for n in band if not factor[n] > ASK]
assert (len(band), len(nine), len(three), len(rest)) == (41, 9, 3, 29)
assert CHECK in tab

# ---------------------------------------------------------------- the published tables, filtered while loaded --
viz = {m: {} for m, _ in MODELS}                             # the 2020 paper, VizieR: the line's source
with open(a_viz, encoding='utf-8', newline='') as f:
    rows = csv.reader((l for l in f if l.strip() and not l.startswith('#')), delimiter='\t', quoting=csv.QUOTE_NONE)
    head = [h.strip() for h in next(rows)]
    next(rows), next(rows)                                   # the units and the dashes
    ix = {h: i for i, h in enumerate(head)}
    for r in rows:
        n = keep(r[ix['Name']])
        if n is None:
            continue
        m = r[ix['Model']].strip()
        assert n not in viz[m], (n, m)
        viz[m][n] = {'Y': fl(r[ix[LINE_COLUMN]]), 'chi': fl(r[ix['chi2']]), 'D': fl(r[ix['Dist']]), 'inc': fl(r[ix['inc']])}
site, tokens = {m: {} for m, _ in MODELS}, set()             # the 2020 paper, the authors' files: cross-check
for m, fn in MODELS:
    with open(os.path.join(a_dir, fn), encoding='utf-8') as f:
        for l in f:
            t = l.split()
            n = None if (l.startswith('#') or not t) else keep(t[0])
            if n is None:
                continue
            tokens.add(len(t))
            site[m][n] = {'Y': fl(t[1]), 'chi': fl(t[-1])}
assert tokens <= {20, 22}, tokens                            # name, nine or ten values with errors, reduced chi2
p18 = {}                                                     # the 2018 paper, the table of its appendix
with open(a_tex, encoding='utf-8') as f:
    for l in f:
        c = l.split('&')
        n = keep(c[1]) if len(c) == 10 else None
        if n is None:
            continue
        assert n not in p18, n
        p18[n] = {'Y': first_number(c[3]), 'chi': first_number(c[9]), 'D': first_number(c[5]), 'inc': first_number(c[7])}
s18, tokens18 = {}, set()                                    # the 2018 fits as the SPARC site carries them: cross-check
with open(a_rar, encoding='utf-8') as f:
    for l in f:
        t = l.split()
        n = None if (l.startswith('#') or not t) else keep(t[0])
        if n is None:
            continue
        tokens18.add(len(t))
        s18[n] = {'Y': fl(t[1]), 'chi': fl(t[-1])}
for d in list(viz.values()) + list(site.values()) + [p18, s18]:
    assert all(tab[n]['half'] == 'first' for n in d)         # every kept row is of the first half

fits = [('RAR 2018', p18)] + [(m, viz[m]) for m, _ in MODELS]
sitefits = [('RAR 2018', s18)] + [(m, site[m]) for m, _ in MODELS]
L = []


def med(v):
    v = [x if x is not None else math.inf for x in v]
    return statistics.median(v) if v else math.nan


def above(d, names):
    v = [d[n]['Y'] for n in names if n in d and d[n]['Y'] is not None]
    return sum(x > THRESH for x in v), len(v), med(v)


L.append('object_halo_read.py: published halo fits of first-half SPARC disks, read for the disk mass-to-light ratio they take')
L.append('sources: Li et al. 2020 (ApJS 247, 31), VizieR %s, and Li et al. 2018 (A&A 615, A3), the table of its appendix;' % LINE_TABLE)
L.append('         beside them the copies of both on the SPARC site (cross-check only). Nothing is fitted here.')
for tag, p in (('VizieR table1', a_viz), ('2018 Table.tex', a_tex), ('site parameter_RAR.mrt', a_rar)) + tuple(
        ('site ' + fn, os.path.join(a_dir, fn)) for _, fn in MODELS):
    L.append('  SHA-256 %-34s %s' % (tag, sha(p)))
L.append('THE LINE, fixed before any row was read: table %s, fit %s, column %s, above %.1f (strictly).' % (LINE_TABLE, LINE_MODEL, LINE_COLUMN, THRESH))
L.append('  k of the nine above: 2 or fewer = a halo takes the demand over; 6 or more = the demand stays; 3 to 5 = undecided.')
L.append('first half only. Band %.1f < V <= %.0f km/s: %d first-half disks = %d gas-dominated that ask (own factor 10**own0 > %.0f)'
         ' + %d star-dominated that ask + %d that do not ask.' % (V_LO, V_HI, len(band), len(nine), ASK, len(three), len(rest)))
L.append('rows kept (first-half disks, of %d): VizieR %s; 2018 table %d; site RAR %d; site halo tables %s.'
         % (len(tab), sorted({len(viz[m]) for m, _ in MODELS}), len(p18), len(s18), sorted({len(site[m]) for m, _ in MODELS})))
L.append('')
L.append('Loader checks (not the line).')
okY = sum(viz[m][CHECK]['Y'] == PRINTED[m][0] for m, _ in MODELS)
okC = sum(viz[m][CHECK]['chi'] == PRINTED[m][1] for m, _ in MODELS)
L.append('  %s against Table 1 as printed in the 2020 paper (arXiv v2): VizieR disk ratio agrees in %d of 12 fits, reduced chi2 in %d of 12;'
         % (CHECK, okY, okC))
L.append('      site files: disk ratio %d of 12, reduced chi2 %d of 12. 2018 table: disk ratio %s against %.2f stated in that paper\'s text.'
         % (sum(site[m][CHECK]['Y'] == PRINTED[m][0] for m, _ in MODELS), sum(site[m][CHECK]['chi'] == PRINTED[m][1] for m, _ in MODELS),
            p18[CHECK]['Y'], PRINTED_2018))
dY = sum(1 for m, _ in MODELS for n in band if n in viz[m] and n in site[m] and viz[m][n]['Y'] != site[m][n]['Y'])
dC = sum(1 for m, _ in MODELS for n in band if n in viz[m] and n in site[m] and viz[m][n]['chi'] != site[m][n]['chi'])
nb = sum(1 for m, _ in MODELS for n in band if n in viz[m] and n in site[m])
L.append('  VizieR against the site files, the %d band disks in 12 fits (%d pairs of rows): disk ratio differs in %d, reduced chi2 in %d.' % (len(band), nb, dY, dC))
L.append('      reduced chi2 differs, per fit: ' + '; '.join('%s %d' % (m, sum(viz[m][n]['chi'] != site[m][n]['chi'] for n in band)) for m, _ in MODELS) + '.')
same = [sum(d[m][n]['chi'] == d[LINE_MODEL][n]['chi'] for n in band) for d in (viz, site) for m in ('Einasto-Flat', 'Einasto-LCDM')]
L.append('      the reduced chi2 of Einasto-Flat / Einasto-LCDM equals that of %s in %d / %d of the %d band disks in VizieR, in %d / %d in the site files%s'
         % (LINE_MODEL, same[0], same[1], len(band), same[2], same[3],
            ': the published table repeats one column of reduced chi2 in the two Einasto fits; for those two the site files are the ones to read.'
            if same[0] == same[1] == len(band) and max(same[2:]) < len(band)/2 else '.'))
d18 = [n for n in band if n in p18 and n in s18]
L.append('  2018 table against the site RAR file, band disks in both (%d): disk ratio differs in %d, reduced chi2 in %d (largest difference %.3f); tokens per row in the site RAR file: %s.'
         % (len(d18), sum(p18[n]['Y'] != s18[n]['Y'] for n in d18), sum(p18[n]['chi'] != s18[n]['chi'] for n in d18),
            max(abs(p18[n]['chi'] - s18[n]['chi']) for n in d18), sorted(tokens18)))
L.append('  band names not found: ' + '; '.join('%s %d' % (tag, sum(n not in d for n in band)) for tag, d in fits)
         + '; site RAR %d; site halo tables %s.' % (sum(n not in s18 for n in band), sorted({sum(n not in site[m] for n in band) for m, _ in MODELS})))
L.append('')

short = [tag.replace('-Flat', '-F').replace('-LCDM', '-L').replace('Einasto', 'Ein').replace('Burkert', 'Burk').replace('Lucky13', 'L13')
         .replace('coreNFW', 'cNFW').replace('RAR 2018', 'RAR18') for tag, _ in fits]
L.append('The nine (gas-dominated, in the band, own factor above %.0f): the disk mass-to-light ratio at 3.6 micron of each published fit.' % ASK)
L.append('  own = %.1f x 10**own0 (our fit, no halo); RAR18 = Li et al. 2018; then the twelve fits of Li et al. 2020 (F = flat priors on the halo, L = LCDM priors).' % ML)
L.append('  %-10s %5s  ' % ('name', 'own') + ' '.join('%6s' % s for s in short))
for n in nine:
    L.append('  %-10s %5.2f  ' % (n, ML*factor[n]) + ' '.join('%6s' % ('-' if n not in d or d[n]['Y'] is None else '%.2f' % d[n]['Y']) for _, d in fits))
L.append('The nine: the reduced chi-squared of the same fits (the 2018 one is on accelerations, the 2020 ones on velocities).')
L.append('  %-10s %5s  ' % ('name', '') + ' '.join('%6s' % s for s in short))
for n in nine:
    L.append('  %-10s %5s  ' % (n, '') + ' '.join('%6s' % ('-' if n not in d or d[n]['chi'] is None else '%.2f' % d[n]['chi']) for _, d in fits))
L.append('The nine: the reduced chi-squared in the copies of the SPARC site (the file of the RAR fits, then the twelve halo files).')
L.append('  %-10s %5s  ' % ('name', '') + ' '.join('%6s' % s for s in short))
for n in nine:
    L.append('  %-10s %5s  ' % (n, '') + ' '.join('%6s' % ('-' if n not in d or d[n]['chi'] is None else '%.2f' % d[n]['chi']) for _, d in sitefits))
L.append('')

k, found, _ = above(viz[LINE_MODEL], nine)
assert found == 9, found
reading = 'a halo takes the demand over' if k <= 2 else ('the demand stays' if k >= 6 else 'undecided')
L.append('THE LINE: under %s of %s, k = %d of the nine have a disk ratio above %.1f (exactly at %.1f: %d). Reading by the line: %s.'
         % (LINE_MODEL, LINE_TABLE, k, THRESH, THRESH, sum(viz[LINE_MODEL][n]['Y'] == THRESH for n in nine), reading.upper()))
L.append('  the same count in the site copy of that fit: %d of %d.' % above(site[LINE_MODEL], nine)[:2])
L.append('')
L.append('Without a line: disks above %.1f and the median disk ratio, per published fit (no names). "a/b med" = a above of b found, median.' % THRESH)
L.append('  %-13s %-16s %-16s %-16s' % ('fit', 'the nine', 'the 3 that ask', 'the 29 that do not'))
for tag, d in fits:
    L.append('  %-13s ' % tag + ' '.join('%d/%-2d %-10.2f' % above(d, g) for g in (nine, three, rest))
             + ('   <- the line' if tag == LINE_MODEL else ''))
L.append('  site copies, the nine only: ' + '; '.join('%s %d/%d' % ((tag,) + above(d, nine)[:2]) for tag, d in [('RAR', s18)] + [(m, site[m]) for m, _ in MODELS]))
L.append('')
L.append('Without a line: median reduced chi-squared per published fit (a blank in the table counts as infinite; no names).')
L.append('  %-13s %-10s %-16s %-16s' % ('fit', 'the nine', 'the 3 that ask', 'the 29 that do not'))
for tag, d in fits:
    L.append('  %-13s %-10.2f %-16.2f %-16.2f' % ((tag,) + tuple(med([d[n]['chi'] for n in g if n in d]) for g in (nine, three, rest)))
             + '   blanks: %d' % sum(d[n]['chi'] is None for n in band if n in d))
L.append('The same medians from the copies of the SPARC site (see the loader checks for where the copies differ from the published tables).')
for tag, d in sitefits:
    L.append('  %-13s %-10.2f %-16.2f %-16.2f' % ((tag,) + tuple(med([d[n]['chi'] for n in g if n in d]) for g in (nine, three, rest)))
             + '   blanks: %d' % sum(d[n]['chi'] is None for n in band if n in d))
L.append('')
L.append('Beside, not in the plan: these fits move the distance and the inclination too. The nine under %s and in the 2018 fits:' % LINE_MODEL)
L.append('  fitted distance over the object table\'s, and fitted inclination minus the object table\'s (degrees).')
for n in nine:
    d0, i0, a, b = float(tab[n]['D']), float(tab[n]['Inc']), viz[LINE_MODEL][n], p18.get(n)
    L.append('  %-10s %s: D ratio %.2f, inclination %+.1f; 2018: %s' % (n, LINE_MODEL, a['D']/d0, a['inc'] - i0,
             'not found' if b is None else 'D ratio %.2f, inclination %+.1f' % (b['D']/d0, b['inc'] - i0)))
print('\n'.join(L))
with open(a_out, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(L) + '\n')
