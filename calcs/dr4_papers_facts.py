# -*- coding: utf-8 -*-
"""dr4_papers_facts.py -- the arithmetic behind DR4-T0-PAPERS.md.

Every number of that record that is not printed in a paper is computed here
from numbers that are (each input is quoted in the record with its paper and
page).  No DR4 table is read and no network request is made.

Usage:  py calcs/dr4_papers_facts.py   -> data/dr4_papers_facts.txt
"""
import datetime, io, os

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUTP = 'data/dr4_papers_facts.txt'
LINES = []
def P(s=''):
    print(s, flush=True); LINES.append(str(s))

UTC = datetime.timezone.utc
def jd2dt(jd):
    return datetime.datetime(1970, 1, 1, tzinfo=UTC) + datetime.timedelta(days=jd - 2440587.5)
def dt2jd(dt):
    return (dt - datetime.datetime(1970, 1, 1, tzinfo=UTC)).total_seconds()/86400.0 + 2440587.5
YR = 365.25

P("dr4_papers_facts.py: arithmetic on numbers printed in the Gaia DR4 papers (no DR4 table read)")
P()
P("1. Time spans")
# the astrometric solution (aa62345, p. 3): start 11 October 2014 02:54 UTC, 1927.8 days
t_agis = datetime.datetime(2014, 10, 11, 2, 54, tzinfo=UTC)
span_agis = 1927.8
t_end = t_agis + datetime.timedelta(days=span_agis)
P(f"   astrometric solution: start {t_agis:%Y-%m-%d %H:%M} UTC = JD {dt2jd(t_agis):.4f}, "
  f"1927.8 d = {span_agis/YR:.2f} yr, so the data end {t_end:%Y-%m-%d %H:%M} UTC")
# the binary pipelines (216, p. 11): used JD 2456991.4814814813; the paper names 2456941.621854619 as the
# start that should be set
jd_used, jd_should = 2456991.4814814813, 2456941.621854619
P(f"   start used by the binary pipelines: JD {jd_used} = {jd2dt(jd_used):%Y-%m-%d %H:%M} UTC")
P(f"   the earlier start that 216 names:   JD {jd_should} = {jd2dt(jd_should):%Y-%m-%d %H:%M} UTC "
  f"(differs from the start of the astrometric solution by {abs(jd_should - dt2jd(t_agis))*1440:.1f} min)")
lost = jd_used - jd_should
span_nss = span_agis - (jd_used - dt2jd(t_agis))
P(f"   not used: {lost:.2f} d; span used by the binary pipelines: {span_nss:.1f} d = {span_nss/YR:.2f} yr")
# data collection (aa62345, p. 3): from 25 July 2014 (10:30 UTC) until 20 Jan 2020 (22:00 UTC), printed as
# 2005.5 days; the first 77.7 days were not used in the astrometric solution
t0 = datetime.datetime(2014, 7, 25, 10, 30, tzinfo=UTC)
full = (t_end - t0).total_seconds()/86400.0
P(f"   data collection: start {t0:%Y-%m-%d %H:%M} UTC; to the start of the astrometric solution "
  f"{(t_agis - t0).total_seconds()/86400.0:.1f} d (printed 77.7); to the end of the data {full:.1f} d "
  f"(printed 2005.5) = {full/YR:.2f} yr = {full/30.4375:.1f} months")
# the exoplanet pipeline (223, p. 2): data before 29 November 2014 discarded, ~127 days since 25 July 2014
d127 = (datetime.date(2014, 11, 29) - datetime.date(2014, 7, 25)).days
P(f"   25 July 2014 to 29 November 2014, by calendar date: {d127} d (223 prints ~127), "
  f"{100*d127/full:.1f}% of the collection")
P(f"   the three baselines: {full/YR:.2f} yr (data collection), {span_agis/YR:.2f} yr (astrometric "
  f"solution), {span_nss/YR:.2f} yr (binary pipelines); the last is {100*span_nss/full:.1f}% of the first")
P()
P("2. Ratios of printed counts")
def ratio(label, a, b):
    P(f"   {label}: {a:,} / {b:,} = {100*a/b:.1f}%")
ratio("DR3 nine-parameter accelerations that are orbits in DR4 (216, p. 8)", 84293, 91268)
ratio("DR3 seven-parameter accelerations that are orbits in DR4 (216, p. 8)", 166647, 246947)
ratio("OrbitalPoorlyConstrained within 200 pc that also have an alternative orbit (216, p. 10)", 6576, 9665)
ratio("resolved pairs with an accelerating component over all pairs (299, p. 18)", 945523, 22829105)
ratio("known visual binaries with any non-single-star solution (284, p. 11)", 75, 664)
ratio("DR4 physical pairs within 200 pc over the El-Badry and Rix count (299, p. 9)", 92166, 55128)
P(f"   resolved-pair types, the diagonal of the table of 299 on p. 20: FX + LN + AC + JK + DA + DJ = "
  f"{20032214 + 1844267 + 4932 + 2169 + 471765 + 473758:,} (printed total of pairs 22,829,105); "
  f"DA + DJ = {471765 + 473758:,} (printed 945,523)")
# 299, Table 2 (p. 9): pairs by physical separation (below 50 au, 50 to 500 au, above 500 au) and the count
# of the type on the diagonal of Table 3 (p. 20)
T2 = [('JK', 237, 1009, 923, 2169), ('AC', 2608, 1257, 1067, 4932), ('LN', 21006, 781077, 1042184, 1844267),
      ('DA', 2615, 66699, 402451, 471765), ('DJ', 2738, 101542, 369478, 473758),
      ('FX', 848917, 1347973, 17835324, 20032214)]
for nm, a, b, c, tot in T2:
    P(f"   Table 2 of 299 (p. 9), {nm}: {a:,} + {b:,} + {c:,} = {a + b + c:,} (pairs of the type: {tot:,}); "
      f"above 500 au {100*c/tot:.1f}%")
P("   (the text of 299 prints 85% for DA and 78% for DJ on p. 8, 57% for LN and 89% for FX on p. 9)")
ratio("DA and DJ pairs with an astrometric orbit in the orbit tables, as the text of 299 counts them after naming "
      "the types of route 1 and the combined types of route 6 (p. 18; printed 14.4%)",
      135967, 945523)
# 299, Table 3 (p. 20): sources with a solution of the row's type that are the primary / the secondary of a
# pair of the column's type; AstroSpectroSB2 is printed as one number per column
T3 = {'FX': {'Orbital': (34709, 762), 'OrbitalPoorlyConstrained': (2025, 49)},
      'DA': {'Orbital': (16322, 1424), 'OrbitalPoorlyConstrained': (7062, 260), 'AstroSpectroSB1': (728, 17),
             'AstroSpectroSB2': (7, 0)},
      'DJ': {'Orbital': (74079, 6211), 'OrbitalPoorlyConstrained': (34108, 1456), 'AstroSpectroSB1': (4204, 72),
             'AstroSpectroSB2': (7, 0)}}
fx = sum(a + b for a, b in T3['FX'].values())
P(f"   Table 3 of 299 (p. 20), Orbital and OrbitalPoorlyConstrained on the primaries and secondaries of FX "
  f"pairs: 34,709 + 762 + 2,025 + 49 = {fx:,} (the text prints 37 545 on p. 10)")
dadj = sum(a + b for k in ('DA', 'DJ') for a, b in T3[k].values())
dadj1 = sum(a for k in ('DA', 'DJ') for a, _ in T3[k].values())
P(f"   the same table, the four types that the text names (Orbital, OrbitalPoorlyConstrained, "
  f"AstroSpectroSB1, AstroSpectroSB2) in the DA and DJ columns: {dadj:,} sources, of which {dadj1:,} in "
  f"the first number of each cell; the text prints 135 967 systems and does not say how they were counted")
# 283: sources by outcome of the source environment analysis (Table 3, p. 4) and the sentence on p. 3
tot283 = 2793009568
ratio("283, sources with fewer than 10 transits (p. 3; printed 34.2%)", 955347662, tot283)
for nm, v in [('NotEnoughUsableTransits', 1083059107), ('SinglePointSource', 1257552092),
              ('MultiplePointSources', 110139646), ('NoSourcesFound', 231126561),
              ('MaxGapLimitExceededTransits', 89134440)]:
    ratio(f"283, Table 3 (p. 4), {nm}", v, tot283)
# 284: the sample of the binary test
P(f"   284: 838,713 sources are printed as 11.92% of the sources with residual images (p. 9), which gives "
  f"{838713/0.1192/1e6:.2f} million of them (the abstract says approximately seven million); the 664 systems "
  f"kept are {100*664/1552:.1f}% of the 1,552 matched (p. 10)")
# the catalogue behind the 55,128 of 299, p. 9: the reference list gives VizieR J/MNRAS/480/4884, which is the
# catalogue of El-Badry & Rix (2018); our local copy of that catalogue (not in the repository; REPRO.md)
EBR = 'data/widebinaries_elbadry_rix2018.csv'
if os.path.exists(EBR):
    with io.open(EBR, encoding='utf-8', errors='replace') as fh:
        nrow = sum(1 for ln in fh if ln.strip()) - 1
    P(f"   rows of {EBR} (El-Badry & Rix 2018, from VizieR): {nrow:,} (299, p. 9 prints 55 128)")
else:
    P(f"   {EBR} is not present: the row count of the El-Badry & Rix (2018) catalogue was not checked")
n = 123729
P(f"   sources within 200 pc with an orbit from either pipeline (216, p. 10): {n:,}; 75% = "
  f"{round(0.75*n):,} from the binary pipeline, 87% = {round(0.87*n):,} from the exoplanet pipeline, "
  f"62% = {round(0.62*n):,} from both; 75 + 87 - 62 = {75 + 87 - 62}")
P(f"   from the same shares: of the sources with an orbit from the exoplanet pipeline, 62 / 87 = "
  f"{100*62/87:.0f}% also have one from the binary pipeline; of those with an orbit from the binary "
  f"pipeline, 62 / 75 = {100*62/75:.0f}% also have one from the exoplanet pipeline")
T1 = [('Orbital', 3421010), ('AstroSpectroSB1', 262011), ('AstroSpectroSB2', 1182),
      ('OrbitalPoorlyConstrained', 551418), ('JerkColour', 3365820), ('VIMO', 200), ('VIMA2', 38),
      ('VIMA4', 89), ('VIMF', 2841), ('VIML', 934)]
P(f"   Table 1 of 216 (p. 7), sum of the ten rows: {sum(v for _, v in T1):,}; orbits of the three "
  f"largest orbital rows: {3421010 + 262011 + 551418:,}; Orbital + OrbitalPoorlyConstrained + "
  f"JerkColour = {3421010 + 551418 + 3365820:,} (the 7,338,248 of DR4-T0-READING.md, Section 9)")
ratio("nearby low-mass stars of the GCNS with no probable match in DR4 (211, p. 8)", 8883, 206010)
P(f"   the same paper's counts: 206,010 - 197,129 = {206010 - 197129:,} (printed 8883)")
# 211, Table 3 (p. 15): its high-confidence binary candidates found in nss_resolved_pair, nss_resolved_pair_supp
# and optical_pair
ratio("211, Table 3 (p. 15), high-confidence binary candidates found in one of the three tables that are in "
      "optical_pair", 26262, 160369 + 90 + 26262)
ratio("published single-Keplerian alternative orbits over the exoplanet pipeline's input (223, p. 8; 248, p. 2)",
      132616, 5798902)
ratio("solutions with an orbit retained by the exoplanet pipeline's internal selection over its input (223, p. 6)",
      1959283, 5798902)
P(f"   combined astrometric and spectroscopic orbits: 262,011 + 1,182 = {262011 + 1182:,} (270, p. 1 prints "
  f"263 193); TrendSB1: 77,586 (270, p. 1) against 78,400 (documentation, Table 11.1): {78400 - 77586}")
P(f"   optical pairs: OpticalPair 9,915,773 + OpticalPairAcceleration 571,530 (documentation, Table 11.1) = "
  f"{9915773 + 571530:,} (299, p. 20 prints 10 487 303)")
main2 = 56235757 + 58403893
P(f"   input lists of 216, Appendix A: distance-limited 56,235,757 + magnitude-limited and not in it "
  f"58,403,893 = {main2:,} = {100*main2/118530288:.1f}% of the 118,530,288 sources processed")
P()
P("3. The parallax-error ceiling of the acceptance criteria, in its two readings")
P(f"   sqrt(0.5) mas = {0.5**0.5:.4f} mas (216, Appendix B); 0.5 mas (the release documentation, as "
  f"quoted in DR4-T0-READING.md)")
io.open(OUTP, 'w', encoding='utf-8', newline='\n').write("\n".join(LINES) + "\n")
print(f"saved: {OUTP}")
