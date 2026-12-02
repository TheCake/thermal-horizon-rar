# -*- coding: utf-8 -*-
"""dr4_papers_sweep.py -- keyword sweep of the Gaia DR4 papers behind DR4-T0-PAPERS.md.

For every paper text (one .txt per saved PDF, with "=== page N ===" markers,
kept outside the repository in private/dr4_papers/txt/) the script lists the
pages on which four groups of words occur:
  modified gravity   MOND (as a word, upper case), Milgrom, modified gravity
                     or dynamics;
  test of gravity    test(s) of gravity / gravitation / general relativity /
                     Newton..., gravity test(s), low-acceleration, weak-field,
                     external field effect;
  wide binaries      wide binar..., wide pair...;
  efficiency words   detection efficiency or probability, completeness,
                     selection function, injection, recovery rate or fraction.
The text is normalised first (NFKC, so that ligatures match; line-end hyphens
joined; white space collapsed).  For the two gravity groups each hit is
printed with 160 characters of context on either side.  The sweep finds
words, not statements: a page listed under "efficiency words" may only say
that completeness was not the aim.  No DR4 table is read and no network
request is made.

Usage:  py -I calcs/dr4_papers_sweep.py [directory of the texts]
Output: data/dr4_papers_sweep.txt
"""
import io, os, re, sys, unicodedata

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TXT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, 'private', 'dr4_papers', 'txt')
OUT = os.path.join(ROOT, 'data', 'dr4_papers_sweep.txt')
CTX = 160

PATS = [('modified gravity', r'\bMOND\b|Milgrom|modified (Newtonian )?(gravity|dynamics)', 0, True),
        ('test of gravity', r'tests? of (gravity|gravitation|general relativity|Newton)|gravity tests?|'
                            r'low[- ]acceleration|weak[- ]field|external field effect', re.I, True),
        ('wide binaries', r'wide[ -](binar|pair)', re.I, False),
        ('efficiency words', r'detection (efficiency|probabilit)|completeness|selection function|'
                             r'injection|recovery (rate|fraction)', re.I, False)]

files = sorted(f for f in os.listdir(TXT) if f.endswith('.txt'))
LINES = [f'dr4_papers_sweep.py: {len(files)} paper texts; pages on which each group of words occurs '
         f'(no DR4 table read)']
CONTEXT = []
total = {name: 0 for name, _, _, _ in PATS}
for f in files:
    raw = io.open(os.path.join(TXT, f), encoding='utf-8', errors='replace').read()
    sp = re.split(r'=== page (\d+) ===', raw)
    LINES.append(f[:-4])
    for name, pat, flags, show in PATS:
        pg = []
        for i in range(1, len(sp), 2):
            t = unicodedata.normalize('NFKC', sp[i + 1])
            t = re.sub(r'\s+', ' ', re.sub(r'-\s*\n\s*', '', t))
            ms = list(re.finditer(pat, t, flags))
            if ms:
                pg.append(sp[i])
                if show:
                    for m in ms:
                        CONTEXT.append(f'   [{name}] {f[:-4]}, p. {sp[i]}: ...'
                                       f'{t[max(0, m.start() - CTX):m.end() + CTX]}...')
        total[name] += 1 if pg else 0
        LINES.append(f"   {name:<17s}: {'p. ' + ', '.join(pg) if pg else '-'}")
LINES.append('')
LINES.append('papers with at least one hit: ' + '; '.join(f'{k} {v}' for k, v in total.items()))
LINES.append('')
LINES.append('context of every hit of the two gravity groups:')
LINES += CONTEXT if CONTEXT else ['   (none)']
io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(LINES) + '\n')
sys.stdout.reconfigure(encoding='utf-8')
print(LINES[0])
print(LINES[-len(CONTEXT) - 3] if CONTEXT else LINES[-4])
for c in CONTEXT:
    print(c)
print(f'saved: {os.path.relpath(OUT, ROOT)}')
