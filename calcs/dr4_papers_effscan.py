# -*- coding: utf-8 -*-
"""dr4_papers_effscan.py -- where the Gaia DR4 papers speak of completeness or
detection efficiency near a word for companions (DR4-T0-PAPERS.md, Section 3).

For every paper text (one .txt per saved PDF, with "=== page N ===" markers,
kept outside the repository in private/dr4_papers/txt/) the script finds each
match of the efficiency pattern EFF on a page, takes the window from 350
characters before it to 450 after it, and keeps the match if the window holds
a match of the companion pattern COMP.  A match that starts less than 500
characters after the last kept one on the same page is counted with it.  The
text is used as extracted, with white space collapsed.  The output gives, per
file, the number of passages and their pages; it holds no text of the papers.
With the word full as second argument the passages are printed to the
terminal for reading and nothing is saved.

The scan finds words, not statements: every passage it counts was read in
context for the record.  No DR4 table is read and no network request is made.

Usage:  py -I calcs/dr4_papers_effscan.py [directory of the texts] [full]
Output: data/dr4_papers_effscan.txt
"""
import io, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TXT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, 'private', 'dr4_papers', 'txt')
FULL = len(sys.argv) > 2 and sys.argv[2] == 'full'
OUT = os.path.join(ROOT, 'data', 'dr4_papers_effscan.txt')
W0, W1, GAP = 350, 450, 500

EFF = re.compile(r'completeness|incomplete|detection (?:efficien|probabil|rate|limit|fraction)|'
                 r'recover(?:y|ed) (?:rate|fraction)|fraction (?:of|is) recover|inject|selection function|'
                 r'detectab|sensitivity (?:map|curve|limit)|recall|fraction of (?:known|the known)|'
                 r'known (?:binar|orbit|spectroscopic|visual)|SB9|ORB6|WDS|Washington Double|'
                 r'cross-?match(?:ed)? (?:with|to|against) (?:the )?(?:known|literature)', re.I)
COMP = re.compile(r'binar|companion|multiple|NSS|non-single|orbit|pairs?\b|secondar', re.I)

LINES = []
def P(s=''):
    print(s, flush=True); LINES.append(str(s))

files = sorted(f for f in os.listdir(TXT) if f.endswith('.txt'))
P("dr4_papers_effscan.py: passages on completeness or detection efficiency near a word for companions")
P(f"texts scanned: {len(files)}; window {W0} characters before and {W1} after each match; "
  f"matches closer than {GAP} characters counted once")
P()
tot = nfile = 0
for f in files:
    raw = io.open(os.path.join(TXT, f), encoding='utf-8', errors='replace').read()
    sp = re.split(r'=== page (\d+) ===', raw)
    hits = []
    for i in range(1, len(sp), 2):
        pg = int(sp[i]); t = re.sub(r'\s+', ' ', sp[i + 1])
        last = -10**9
        for m in EFF.finditer(t):
            a, b = max(0, m.start() - W0), min(len(t), m.end() + W1)
            if not COMP.search(t[a:b]):
                continue
            if m.start() - last < GAP:
                continue
            last = m.start()
            hits.append((pg, m.group(0), t[a:b]))
    tot += len(hits); nfile += bool(hits)
    if FULL:
        for pg, w, win in hits:
            print(f'## {f[:40]} p.{pg} [{w}]'); print('   ' + win); print()
    else:
        pages = sorted(set(h[0] for h in hits))
        P(f"{f[:60]:<60s} {len(hits):4d} passages on pages {pages}")
P()
P(f"total: {tot} passages in {nfile} of {len(files)} files")
if not FULL:
    io.open(OUT, 'w', encoding='utf-8', newline='\n').write("\n".join(LINES) + "\n")
    print("saved: data/dr4_papers_effscan.txt")
