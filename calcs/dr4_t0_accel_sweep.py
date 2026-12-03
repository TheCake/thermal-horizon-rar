# -*- coding: utf-8 -*-
"""dr4_t0_accel_sweep.py -- keyword sweep behind one statement of the additions of
2026-12-03 to DR4-T0-READING.md and DR4-T0-PAPERS.md: that we found no passage which
says on which residuals the excess noise and the weights of DR4's ten-parameter fit
(acceleration and jerk) were estimated.

For two papers and fourteen pages of the documentation (eleven of its text, three of
its data model) the script counts the words excess, weight and outlier, and prints
every occurrence that lies within 400 characters of a mention of the ten-parameter fit
(10p, 10-parameter, ten-parameter, ten adjusted, accelerat..., jerk, non-single) or of
the procedure of the single-star solution (6p, six-parameter, six astrometric, source
update, secondary solution), with 130 characters of context on either side.  The text
is normalised first (NFKC, so that ligatures match; soft hyphens removed; line-end
hyphens joined; white space collapsed).  The sweep finds words, not statements: the
printed contexts are what was read.  An occurrence farther than 400 characters from
every such mention is counted and not printed.  The pages of the documentation carry
their navigation menu, whose entries are counted like any other text.  The three
data-model pages, the terms 10-parameter and ten-parameter of the first group and the
whole second group were added after a fresh reader had pointed out that the first
version of the sweep left them out.  The sweep is blind where none of its three words
occurs: page 26 of aa62345, which describes the production of the ten-parameter
solutions, holds none of them.

The texts are kept outside the repository (private/dr4_papers/txt, one .txt per saved
PDF with "=== page N ===" markers; private/dr4_docs_2026-12-02 and _2026-12-03, the
saved pages converted to text).  No DR4 table is read and no network request is made.

Usage:  py -I -X utf8 calcs/dr4_t0_accel_sweep.py
Output: data/dr4_t0_accel_sweep.txt
"""
import io, os, re, sys, unicodedata

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'data', 'dr4_t0_accel_sweep.txt')
PAPERS = os.path.join(ROOT, 'private', 'dr4_papers', 'txt')
D2 = os.path.join(ROOT, 'private', 'dr4_docs_2026-12-02', 'rel')
D3 = os.path.join(ROOT, 'private', 'dr4_docs_2026-12-03', 'rel')
AST, NSS = 'Data_processing/chap_cu3ast/', 'Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/'
DM = 'Gaia_archive/chap_datamodel/'

WORDS = r'excess|weight|outlier'
FIT = (r'10p|10-parameter|ten-parameter|ten adjusted|accelerat|jerk|non-single'
       r'|6p|six-parameter|six astrometric|source update|secondary solution')
NEAR, CTX = 400, 130

TEXTS = [('216', os.path.join(PAPERS, 'DR4-DPACP-216-astrometric-binaries.txt')),
         ('aa62345', os.path.join(PAPERS, 'aa62345-26.txt')),
         ('Doc 4.1.6', os.path.join(D2, AST + 'sec_cu3ast_intro/ssec_cu3ast_intro_10pmotion.txt')),
         ('Doc 4.1.7', os.path.join(D3, AST + 'sec_cu3ast_intro/ssec_cu3ast_errormodel.txt')),
         ('Doc 4.4.3', os.path.join(D3, AST + 'sec_cu3ast_proc/ssec_cu3ast_proc_secondary.txt')),
         ('Doc 4.4.4', os.path.join(D2, AST + 'sec_cu3ast_proc/ssec_cu3ast_proc_post.txt')),
         ('Doc 4.4.9', os.path.join(D2, AST + 'sec_cu3ast_proc/ssec_cu3ast_accel_solutions.txt')),
         ('Doc 4.5.1', os.path.join(D3, AST + 'sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.txt')),
         ('Doc 11.2.1', os.path.join(D2, NSS + 'ssec_cu4nss_astrobin_overview.txt')),
         ('Doc 11.2.2', os.path.join(D2, NSS + 'ssec_cu4nss_astrobin_input.txt')),
         ('Doc 11.2.3', os.path.join(D2, NSS + 'ssec_cu4nss_astrobin_processing.txt')),
         ('Doc 11.2.4', os.path.join(D2, NSS + 'ssec_cu4nss_astrobin_models.txt')),
         ('Doc 11.2.5', os.path.join(D2, NSS + 'ssec_cu4nss_astrobin_qa.txt')),
         ('data model, all_source_astrometry',
          os.path.join(D2, DM + 'sec_dm_all--source_catalogues/ssec_dm_all_source_astrometry.txt')),
         ('data model, gaia_source', os.path.join(D2, DM + 'sec_dm_main_source_catalogue/ssec_dm_gaia_source.txt')),
         ('data model, nss_acceleration_astro',
          os.path.join(D2, DM + 'sec_dm_non--single_stars/ssec_dm_nss_acceleration_astro.txt'))]

def norm(t):
    t = unicodedata.normalize('NFKC', t).replace('­', '')
    return re.sub(r'\s+', ' ', re.sub(r'-\s*\n\s*', '', t))

LINES = [f"dr4_t0_accel_sweep.py: the words /{WORDS}/ in {len(TEXTS)} texts, and those within {NEAR} characters "
         f"of a mention of the ten-parameter fit or of the procedure of the single-star solution /{FIT}/ "
         f"(no DR4 table read)"]
NW = NN = 0
for name, path in TEXTS:
    raw = io.open(path, encoding='utf-8', errors='replace').read()
    sp = re.split(r'=== page (\d+) ===', raw)
    text, starts = '', []                 # starts: (offset in the joined text, page)
    if len(sp) == 1:
        text = norm(raw)
    else:
        for i in range(1, len(sp), 2):
            starts.append((len(text), sp[i]))
            text += norm(sp[i + 1]) + ' '
    def page(pos):
        pg = ''
        for off, p in starts:
            if off <= pos:
                pg = p
        return pg
    fit = [m.start() for m in re.finditer(FIT, text, re.I)]
    ws = list(re.finditer(WORDS, text, re.I))
    near = [m for m in ws if any(abs(m.start() - f) <= NEAR for f in fit)]
    dmin = min((abs(m.start() - f) for m in ws for f in fit), default=None)
    times = lambda n: "once" if n == 1 else f"{n} times"
    LINES.append(f"{name}: the words occur {times(len(ws))}, the terms occur {times(len(fit))}, "
                 f"the words lie within {NEAR} characters of a term {times(len(near))}"
                 + ("" if dmin is None else f" (smallest distance {dmin} characters)"))
    if starts and ws:
        pgs = sorted({int(page(m.start())) for m in ws})
        LINES.append("   pages with the words: " + ", ".join(str(p) for p in pgs))
    for m in near:
        where = f"p. {page(m.start())}: " if starts else ""
        LINES.append(f"   {where}...{text[max(0, m.start() - CTX):m.end() + CTX]}...")
    NW, NN = NW + len(ws), NN + len(near)
LINES.append(f"all {len(TEXTS)} texts: the words occur {NW} times, {NN} of them within {NEAR} characters of a term "
             f"(printed above), {NW - NN} farther away (counted, not printed)")
io.open(OUT, 'w', encoding='utf-8', newline='\n').write("\n".join(LINES) + "\n")
print("\n".join(LINES[:1] + [l for l in LINES[1:] if not l.startswith('   ...') and not l.startswith('   p. ')]))
print(f"written: data/dr4_t0_accel_sweep.txt ({len(LINES)} lines)")
