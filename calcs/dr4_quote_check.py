# -*- coding: utf-8 -*-
"""dr4_quote_check.py -- every quotation of DR4-T0-PAPERS.md against its source page.

In that record a quotation is a string in double quotes followed by its
source in parentheses:
  "..." (216, p. 3)        the paper whose file name holds "216", page 3
  "..." (216, pp. 14-15)   pages 14 to 15
  "..." (plan, 9A.3)       the plan signed on 2026-12-02: git show 84f9de6:DR4.md
  "..." (reading record)   DR4-T0-READING.md
The papers are their authors' manuscripts and are not in the repository; the
check runs on the text extracted from the saved PDFs (one .txt per paper, with
"=== page N ===" markers), kept in private/dr4_papers/txt/.  A quotation is
looked for on its page, joined with the start of the next page, at three
levels:
  exact        after normalising typographic characters, ligatures and spaces
               (and dropping the backticks and bold marks of Markdown);
  layout       spaces and hyphens removed, lower case (line-end hyphens and
               line breaks of the PDF text);
  line numbers as layout, and stand-alone multiples of five dropped on both
               sides (the margin line numbers of the proof format, which the
               extraction leaves inside the text).  At this level a number
               of the quotation that is a multiple of five is not checked:
               these lines are listed so that they can be read by eye.
A quotation with an elision (" ... " or "[...]") is checked piece by piece.
A string in double quotes with no source after it is an error.

Added 2026-12-03 for two older papers that are not in that folder:
  "..." (lindegren2021, Section 4.4)   or (..., Table 1) or (..., Appendix B)
The text is the rendering of the paper at ar5iv.labs.arxiv.org as saved on the
day it was read (not the published PDF; no page numbers), kept in
private/edr3_papers_2026-12-03/.  A quotation is looked for in the whole text:
the section or table named in the source is NOT checked.  The rendering
carries every formula twice, so such a quotation leaves its formulas out with
an elision.
A third older paper was added the same day, in a directory of its own:
  "..." (lindegren2012, Section 5.1.2)
kept in private/agis_paper_2026-12-03/.  A rendering is looked for in every
directory of renderings, and its name must be found in exactly one of them.

Usage:  py -I calcs/dr4_quote_check.py [record] [directory of the texts] [directories of the renderings ...]
Output: data/dr4_papers_quote_check.txt (exit status 1 if anything fails)
"""
import io, os, re, subprocess, sys, unicodedata

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
REC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, 'DR4-T0-PAPERS.md')
TXT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, 'private', 'dr4_papers', 'txt')
REN = sys.argv[3:] if len(sys.argv) > 3 else [os.path.join(ROOT, 'private', d)
                                              for d in ('edr3_papers_2026-12-03', 'agis_paper_2026-12-03')]
OUT =os.path.join(ROOT, 'data', 'dr4_papers_quote_check.txt')

INVIS = dict.fromkeys([0x2061, 0x2062, 0x2063, 0x2064, 0x200b, 0x200c, 0x200d, 0xfeff, 0x00ad], None)
MAP = {0x2018: "'", 0x2019: "'", 0x201c: '"', 0x201d: '"', 0x2032: "'", 0x2013: "-", 0x2014: "-",
       0x2212: "-", 0x2010: "-", 0x2011: "-", 0x2264: "<=", 0x2265: ">=", 0x223c: "~", 0x00d7: "x",
       0x2026: "..."}
def norm(s):
    # backticks and the bold marks of Markdown are dropped (the plan and the reading record are Markdown)
    s = unicodedata.normalize('NFKC', s).translate(INVIS).translate(MAP)
    return re.sub(r'\s+', ' ', s.replace('`', '').replace('**', '')).strip()
def lay(s):
    return re.sub(r'[\s\-]+', '', s).lower()
def drop5(s):
    return ' '.join(w for w in s.split(' ')
                    if not (w.isdigit() and len(w) <= 4 and int(w) % 5 == 0))

def pages_of(frag):
    # a number is matched as a whole number ("234" is not found inside "aa62345")
    pat = r'(?<!\d)%s(?!\d)' % frag if frag.isdigit() else re.escape(frag.lower())
    fs = sorted(f for f in os.listdir(TXT) if re.search(pat, f.lower()) and f.endswith('.txt'))
    assert len(fs) == 1, (frag, fs)
    raw = io.open(os.path.join(TXT, fs[0]), encoding='utf-8', errors='replace').read()
    sp = re.split(r'=== page (\d+) ===', raw)
    return fs[0], {int(sp[i]): sp[i+1] for i in range(1, len(sp), 2)}

CACHE = {}
def source_text(tag):
    """-> (label, text) for a source tag, or (None, reason)."""
    m = re.match(r'^(\w[\w\-]*), pp?\. (\d+)(?:-(\d+))?$', tag)
    if m:
        frag, a, b = m.group(1), int(m.group(2)), int(m.group(3) or m.group(2))
        if frag not in CACHE:
            CACHE[frag] = pages_of(frag)
        name, pg = CACHE[frag]
        if any(k not in pg for k in range(a, b + 1)):
            return None, 'no such page'
        t = ' '.join(pg[k] for k in range(a, b + 1)) + ' ' + pg.get(b + 1, '')[:800]
        return name, t
    m = re.match(r'^(\w[\w\-]*), (?:(?:Section|Table) [\d.]+|Appendix [A-Z])$', tag)
    if m:
        fs = sorted(os.path.join(d, f) for d in REN if os.path.isdir(d) for f in os.listdir(d)
                    if m.group(1).lower() in f.lower() and f.endswith('.txt'))
        if len(fs) != 1:
            return None, 'no single rendering of that name'
        return os.path.basename(fs[0]), io.open(fs[0], encoding='utf-8', errors='replace').read()
    if tag.startswith('plan'):
        t = subprocess.run(['git', '-C', ROOT, 'show', '84f9de6:DR4.md'], capture_output=True).stdout
        return 'DR4.md at 84f9de6', t.decode('utf-8')
    if tag.startswith('reading record'):
        return 'DR4-T0-READING.md', io.open(os.path.join(ROOT, 'DR4-T0-READING.md'), encoding='utf-8').read()
    return None, 'source tag not understood'

rec = io.open(REC, encoding='utf-8').read()
body = re.sub(r'(?s)```.*?```', ' ', rec)
flat = re.sub(r'\s+', ' ', body)
LINES, bad = [], 0
count = {'exact': 0, 'layout': 0, 'line numbers': 0}
pos = 0
for m in re.finditer(r'"([^"]+)"', flat):
    if m.start() < pos:
        continue
    pos = m.end()
    q = m.group(1)
    t = re.match(r'\s*\(([^()]*)\)', flat[m.end():])
    if not t:
        bad += 1
        LINES.append(f'NO SOURCE     | {q[:90]}')
        continue
    tag = t.group(1).strip()
    name, text = source_text(tag)
    if name is None:
        bad += 1
        LINES.append(f'BAD SOURCE    | ({tag}) {text} | {q[:70]}')
        continue
    pieces = [x for x in re.split(r'\s*(?:\[\.\.\.\]|\.\.\.)\s*', norm(q)) if len(x) >= 2]
    nt = norm(text)
    forms = [('exact', lambda s: s), ('layout', lay), ('line numbers', lambda s: lay(drop5(s)))]
    got = None
    for label, f in forms:
        ft = f(nt)
        if all(f(p) in ft for p in pieces):
            got = label
            break
    if got is None:
        bad += 1
        LINES.append(f'NOT FOUND     | ({tag}) | {q[:90]}')
    else:
        count[got] += 1
        LINES.append(f'{got:<13} | ({tag}) | {q[:90]}')
head = [f'dr4_quote_check.py on {os.path.basename(REC)}: {sum(count.values()) + bad} quotations; '
        f"exact {count['exact']}, layout {count['layout']}, line numbers {count['line numbers']}, "
        f'failed {bad}',
        'columns: level | source | the first 90 characters of the quotation']
io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(head + LINES) + '\n')
sys.stdout.reconfigure(encoding='utf-8')
print(head[0])
for l in LINES:
    if not l.startswith(('exact', 'layout')):
        print(l)
sys.exit(1 if bad else 0)
