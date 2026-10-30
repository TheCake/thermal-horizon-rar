"""Render a paper's committed markdown to the colleague-package PDF.

General form of calcs/render_paperf.py (which stays as the Paper F
renderer of record): markdown -> one HTML file with the package CSS ->
Edge headless --print-to-pdf -> a pypdf text-fidelity gate.

    py calcs/render_paper.py papers/paper1_wide_binaries.md \
        colleague_package/hajek2026a_wide_binaries.pdf \
        --title "Hajek 2026a - A direction-resolved analysis of Gaia EDR3 wide binaries"

What is stripped, mechanically and disclosed here: ONLY bracketed
internal build apparatus ([ASSEMBLY ...] tags, reference-list (v) /
[verify ...] / [ID corrected ...] tags, [All ... verified ...] notes).
The draft-history header line and the acknowledgments stay: the
acknowledgments cite "the version history", so the history is part of
the manuscript. Nothing else is altered; the committed markdown is the
working copy. Pass --byline "text" to insert an italic line under the
author line (e.g. a DOI line at a Zenodo version).

FIDELITY GATE (hard STOP): every markdown paragraph, caption and list
item is tokenized (letters/digits, length >= 4, lower-cased); at least
97 per cent of each block's distinct tokens must occur in the PDF text
extracted by pypdf, and the global coverage must be >= 99 per cent.
Blocks that fail are printed with their missing tokens. The HTML is
written next to the markdown so figs/ paths resolve; the PDF size and
page count are printed. Exit code 0 only when every gate passes.
"""
import argparse, os, re, subprocess, sys
import markdown

ap = argparse.ArgumentParser()
ap.add_argument('src')
ap.add_argument('out_pdf')
ap.add_argument('--title', default=None, help='HTML <title>; default = the paper title')
ap.add_argument('--byline', default=None, help='italic line inserted under the author line')
ap.add_argument('--html', default=None, help='HTML path (default: beside the markdown)')
ap.add_argument('--min-block', type=float, default=0.97)
ap.add_argument('--min-global', type=float, default=0.99)
args = ap.parse_args()

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

src = open(args.src, encoding='utf-8').read()
lines = src.split('\n')
assert lines[0].startswith('# '), 'first line must be the title'
title = lines[0][2:].strip()

# ---- strip internal apparatus (whitespace-tolerant) --------------------
n0 = len(src)
src = re.sub(r"\s*\[All\s+(?:entries|quotes)\s+verified[^\]]*\]", "", src)
src = re.sub(r"\s*\[ASSEMBLY[^\]]*\]", "", src)
src = re.sub(r"\s*\(v\)(\s*\[[^\]]*\])?", "", src)
src = re.sub(r"\s*\[verify[^\]]*\]", "", src)
src = re.sub(r"\s*\[ID corrected[^\]]*\]", "", src)
stripped = n0 - len(src)
for bad in ('[ASSEMBLY', '(v)', '[verify', '[ID corrected', 'at assembly'):
    assert bad not in src, "internal tag remains: " + bad

if args.byline:
    # insert under the author line (the first line starting with **)
    parts = src.split('\n')
    for i, l in enumerate(parts[1:], start=1):
        if l.startswith('**'):
            parts.insert(i + 1, '')
            parts.insert(i + 2, '*' + args.byline.strip('*') + '*')
            break
    else:
        raise SystemExit('author line (**...**) not found for --byline')
    src = '\n'.join(parts)

body = markdown.markdown(src, extensions=['tables'])

CSS = """
@page { size: A4; margin: 20mm 18mm 20mm 18mm; }
html { -webkit-print-color-adjust: exact; }
body { font-family: "Charter", "Georgia", "Cambria", serif;
  font-size: 10.5pt; line-height: 1.5; color: #111; max-width: 46em;
  margin: 0 auto; padding: 1em; }
h1 { font-size: 17pt; line-height: 1.25; margin: 0 0 0.6em 0; font-weight: 600; }
h2 { font-size: 13pt; margin: 1.6em 0 0.5em 0; font-weight: 600;
     border-bottom: 1px solid #ccc; padding-bottom: 0.15em; page-break-after: avoid; }
h3 { font-size: 11.5pt; margin: 1.2em 0 0.4em 0; font-weight: 600; page-break-after: avoid; }
p { margin: 0 0 0.7em 0; text-align: justify; hyphens: auto; }
em { color: #333; }
hr { border: none; border-top: 1px solid #ccc; margin: 1.4em 0; }
ul, ol { margin: 0 0 0.8em 0; padding-left: 1.6em; }
li { margin-bottom: 0.25em; }
code { font-family: "Consolas", monospace; font-size: 0.88em; background: #f4f4f4;
       padding: 0.08em 0.25em; border-radius: 2px; }
table { border-collapse: collapse; width: 100%; margin: 0.6em 0 1em 0;
        font-size: 9pt; page-break-inside: avoid; }
th, td { border: 1px solid #bbb; padding: 0.32em 0.5em; text-align: left;
         vertical-align: top; }
th { background: #eee; font-weight: 600; }
img { max-width: 100%; margin: 0.6em 0 0.2em 0; page-break-inside: avoid; }
"""

html_title = args.title or title
html = ("<!doctype html>\n<html lang='en'><head><meta charset='utf-8'>"
        "<title>" + html_title.replace('<', '&lt;') + "</title><style>" + CSS +
        "</style></head><body>\n" + body + "\n</body></html>\n")
out_html = os.path.abspath(args.html or os.path.splitext(args.src)[0] + '_render.html')
with open(out_html, 'w', encoding='utf-8') as f:
    f.write(html)
print("wrote", out_html, len(html), "bytes; stripped", stripped, "chars of internal tags")

edges = [r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
         r"C:\Program Files\Microsoft\Edge\Application\msedge.exe"]
edge = next((e for e in edges if os.path.exists(e)), None)
assert edge, "Edge not found"
out_pdf = os.path.abspath(args.out_pdf)
os.makedirs(os.path.dirname(out_pdf), exist_ok=True)
if os.path.exists(out_pdf):
    os.remove(out_pdf)
# a private profile dir: with a user Edge already open, a plain headless
# call is handed to the running instance and returns without printing.
import tempfile, time
prof = tempfile.mkdtemp(prefix='edge_render_')
# Edge 156 (2026-10): the launcher exits in ~20 ms and the print finishes
# in a detached process about a second later, so the file must be polled
# until it exists and its size is stable (measured 2026-10-30; the older
# Edge of the September renders returned synchronously).
subprocess.run([edge, "--headless=new", "--disable-gpu", "--no-first-run",
                "--no-default-browser-check", f"--user-data-dir={prof}",
                f"--print-to-pdf={out_pdf}", "--no-pdf-header-footer",
                "file:///" + out_html.replace('\\', '/')],
               check=True, timeout=180)
t0, last, stable = time.time(), -1, 0
while time.time() - t0 < 180:
    if os.path.exists(out_pdf):
        sz_now = os.path.getsize(out_pdf)
        stable = stable + 1 if (sz_now == last and sz_now > 0) else 0
        last = sz_now
        if stable >= 4:          # unchanged for ~2 s
            break
    time.sleep(0.5)
assert os.path.exists(out_pdf) and stable >= 4, "Edge did not finish writing the PDF"
sz = os.path.getsize(out_pdf)
assert sz > 200000, "PDF suspiciously small: %d" % sz

# ---- fidelity gate -----------------------------------------------------
from pypdf import PdfReader
reader = PdfReader(out_pdf)
pdf_text = '\n'.join((pg.extract_text() or '') for pg in reader.pages)
# ligature/soft-hyphen normalization the print path may introduce
pdf_text = (pdf_text.replace('\ufb01', 'fi').replace('\ufb02', 'fl')
            .replace('\u00ad', '').replace('-\n', ''))

def toks(s):
    s = re.sub(r'!\[[^\]]*\]\([^)]*\)', ' ', s)          # images
    s = re.sub(r'\[([^\]]*)\]\([^)]*\)', r'\1', s)       # links -> text
    s = re.sub(r'[*_`#|>]', ' ', s)                      # markdown marks
    return {t.lower() for t in re.findall(r'[A-Za-z][A-Za-z0-9]{3,}', s)}

pdf_toks = {t.lower() for t in re.findall(r'[A-Za-z][A-Za-z0-9]{3,}', pdf_text)}

blocks, cur = [], []
for l in src.split('\n'):
    if l.strip() == '':
        if cur:
            blocks.append('\n'.join(cur)); cur = []
    else:
        cur.append(l)
if cur:
    blocks.append('\n'.join(cur))

bad, tot_all, hit_all = 0, 0, 0
for b in blocks:
    if b.lstrip().startswith('!['):
        continue
    tk = toks(b)
    if len(tk) < 3:
        continue
    hit = len(tk & pdf_toks)
    tot_all += len(tk); hit_all += hit
    frac = hit / len(tk)
    if frac < args.min_block:
        bad += 1
        miss = sorted(tk - pdf_toks)[:12]
        print(f'FIDELITY LOW {frac:.3f}: {b[:70]!r} missing {miss}')
glob = hit_all / max(tot_all, 1)
print(f"fidelity gate: {len(blocks)} blocks, token coverage {glob:.4f}, "
      f"{bad} block(s) below {args.min_block}")
print("wrote", out_pdf, sz, "bytes,", len(reader.pages), "pages")
assert glob >= args.min_global, 'global token coverage below threshold'
assert bad == 0, f'{bad} block(s) failed the fidelity gate'
print("RENDER GATE PASS")
