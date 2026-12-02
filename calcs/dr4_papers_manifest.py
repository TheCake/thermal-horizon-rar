# -*- coding: utf-8 -*-
"""dr4_papers_manifest.py -- manifest of the Gaia DR4 papers read for the Test 0 counting rule.

No DR4 table is read and no network request is made.  The script hashes the
local copies of the papers that DR4-T0-PAPERS.md reports on (kept outside the
repository, in private/dr4_papers/, because they are their authors'
manuscripts, not ours to redistribute) and writes one line per PDF:

  time of the saved file (UTC; its modification time), size in bytes, sha256,
  number of pages, how it was read, file name, and the title as printed on
  the first page (the text set in the largest type).

How it was read comes from the table READ below, which is written by hand:
  full    = read in full for this program, by the authors of the record or by
            a reader working to a written brief (digest checked against the
            text);
  reduced = the sections on methods, completeness and published statistics
            read, the rest searched by keyword;
  sweep   = searched by keyword only (binaries, completeness, detection
            efficiency, selection function, wide pairs); passages found were
            read in context.
A file not named in READ is listed as "sweep".

The downloaded archive and the text conversions (txt/) are not listed; the
archive's sha256 is given in the header so that the set can be identified.

Usage:  py -I calcs/dr4_papers_manifest.py [directory of the saved papers]
Output: data/dr4_papers_manifest.txt
Needs:  PyMuPDF (pip install pymupdf) for the page counts and titles.
"""
import datetime, hashlib, io, os, re, sys
import pymupdf

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "private", "dr4_papers")
OUT = os.path.join(ROOT, "data", "dr4_papers_manifest.txt")

# how each paper was read (by the leading part of its file name)
READ = {
    "DR4-DPACP-216": "full",     # astrometric binaries
    "DR4-DPACP-299": "full",     # astrometry of resolved pairs
    "DR4-DPACP-215": "full",     # catalogue validation
    "DR4-DPACP-297": "full",     # content and properties
    "DR4-DPACP-223": "full",     # astrometric orbit determination for exoplanet discovery
    "DR4-DPACP-283": "full",     # source environment analysis
    "DR4-DPACP-209": "full",     # the archive
    "DR4-DPACP-226": "full",     # nearest stars
    "DR4-DPACP-248": "full",     # brown dwarfs and giant planets
    "DR4-DPACP-211": "full",     # bottom of the main sequence
    "DR4-DPACP-270": "full",     # single-lined spectroscopic binaries
    "aa62345-26": "full",        # the astrometric solution
    "aa63254-26": "full",        # = DR4-DPACP-223 as published
    "aa62807-26": "full",        # = DR4-DPACP-226 as published
    "DR4-DPACP-292": "reduced",  # exoplanet candidate catalogue
    "DR4-DPACP-225": "reduced",  # dormant black holes
    "DR4-DPACP-234": "reduced",  # masses and luminosities
    "cosmos-datatable-export": "full",  # ESA's list of the DR4 papers, printed from the web page
}

def how(name):
    for k, v in READ.items():
        if name.startswith(k):
            return v
    return "sweep"

def title(doc):
    """Text of the first page set in the largest type (the title), in reading order."""
    spans = []
    for block in doc[0].get_text("dict")["blocks"]:
        for line in block.get("lines", []):
            for s in line["spans"]:
                if s["text"].strip():
                    spans.append((round(s["size"], 1), s["text"].strip()))
    spans = [(sz, tx) for sz, tx in spans if tx not in ("Astronomy", "&", "Astrophysics", "Astronomy &")]
    if not spans:
        return "(no text on the first page)"
    top = max(sz for sz, _ in spans)
    # the subtitle is set one size smaller than the series title: keep both
    t = " ".join(tx for sz, tx in spans if sz >= 0.75 * top)
    return re.sub(r"\s+", " ", t).strip()

rows, zips = [], []
for dp, dn, fn in os.walk(SRC):
    dn[:] = [d for d in dn if d != "txt"]
    for f in fn:
        full = os.path.join(dp, f)
        b = io.open(full, "rb").read()
        h = hashlib.sha256(b).hexdigest()
        t = datetime.datetime.fromtimestamp(os.path.getmtime(full), datetime.timezone.utc)
        if f.lower().endswith(".zip"):
            zips.append((t, len(b), h, f))
            continue
        if not f.lower().endswith(".pdf"):
            continue
        doc = pymupdf.open(full)
        rows.append((f.lower(), t, len(b), h, len(doc), how(f), f, title(doc)))
rows.sort()

count = {k: sum(1 for r in rows if r[5] == k) for k in ("full", "reduced", "sweep")}
lines = [
    "dr4_papers_manifest.py -- Gaia DR4 papers read for the Test 0 counting rule; no DR4 table read",
    f"files: {len(rows)} PDF ({count['full']} read in full, {count['reduced']} reduced, {count['sweep']} keyword sweep),"
    f" {sum(r[4] for r in rows)} pages, {sum(r[2] for r in rows)} bytes",
]
for t, n, h, f in zips:
    lines.append(f"archive as downloaded: {f} | {t:%Y-%m-%d %H:%M:%S} UTC | {n} bytes | sha256 {h}")
lines += [
    "columns: time of the saved file (UTC) | bytes | sha256 | pages | read | file | title as printed",
    "the time of a file unpacked from the archive is the time of unpacking or the time stored in the archive",
]
for _, t, n, h, p, r, f, ti in rows:
    lines.append(f"{t:%Y-%m-%d %H:%M:%S} | {n:>9d} | {h} | {p:>3d} | {r:<7s} | {f} | {ti}")
lines.append("END dr4_papers_manifest.py")
io.open(OUT, "w", encoding="utf-8", newline="\n").write("\n".join(lines) + "\n")
print("\n".join(lines[:5])); print(f"wrote {os.path.relpath(OUT, ROOT)}")
