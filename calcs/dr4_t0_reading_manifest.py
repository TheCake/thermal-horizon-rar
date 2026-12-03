# -*- coding: utf-8 -*-
"""dr4_t0_reading_manifest.py -- manifest of the web pages read for the Test 0 counting rule.

No DR4 table is read and no network request is made.  The script hashes the
local copies of the pages that DR4-T0-READING.md reports on (kept outside the
repository, in private/dr4_docs_2026-12-02/, because they are ESA's and
others' pages, not ours to redistribute) and writes one line per page:

  download time (UTC; the modification time of the saved file),
  size in bytes, sha256 of the bytes as received, and the address requested.

Derived files are not listed: the text conversions (*.txt), the PDF unpacked
from the draft data-model archive, and the download logs.

Usage:  py -I calcs/dr4_t0_reading_manifest.py [directory of the saved pages [output file]]
Output: data/dr4_t0_reading_manifest.txt

Pages read on a later day are kept in a directory of their own and get a
manifest of their own, so that the first one stays as committed:
  py -I calcs/dr4_t0_reading_manifest.py private/dr4_docs_2026-12-03 data/dr4_t0_reading_manifest_1203.txt
"""
import datetime, hashlib, io, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "private", "dr4_docs_2026-12-02")
OUT = (os.path.abspath(sys.argv[2]) if len(sys.argv) > 2
       else os.path.join(ROOT, "data", "dr4_t0_reading_manifest.txt"))

DOC = "https://gea.esac.esa.int/archive/documentation/GDR4/"
COSMOS = "https://www.cosmos.esa.int/web/gaia/"
ARXIV = ("https://arxiv.org/search/?query=%22Gaia+Data+Release+4%22{q}&searchtype=title"
         "&abstracts=hide&order=-announced_date_first&size={n}")
# pages saved under a name that is not their address
NAMED = {
    "cosmos_dr4.html": COSMOS + "dr4",
    "cosmos_dr4_b.html": COSMOS + "dr4",
    "cosmos_dr4_papers.html": COSMOS + "dr4-papers",
    "cosmos_dr4_binary.html": COSMOS + "dr4-binary-stars",
    "aanda_topic2502.html": "https://www.aanda.org/component/toc/?task=topic&id=2502",
    "sp/folder.html": "the file-sharing folder linked from " + COSMOS + "dr4-papers (landing page only)",
    "arxiv_search.html": ARXIV.format(q="", n=100),
    "datamodel/dm.zip": "https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/dr4-prerelease/"
                        "gaia-dr4-prerelease-draft-data-model_2026-06-26.zip",
    "rel/gdr4_index.html": DOC,
    "tools/gaiaunlimited_readme.md": "https://raw.githubusercontent.com/gaia-unlimited/gaiaunlimited/main/README.md",
    "tools/nsstools_readme.md": "https://gitlab.obspm.fr/gaia/nsstools-dr4/-/raw/main/README.md",
    "tools/nsstools_readme_master.md": "https://gitlab.obspm.fr/gaia/nsstools-dr4/-/raw/master/README.md",
}
SKIP_EXT = (".txt", ".pdf")

def address(rel):
    if rel in NAMED:
        return NAMED[rel]
    if rel.startswith("arxiv/s_Gaia+Data+Release+4"):
        return ARXIV.format(q=rel[len("arxiv/s_Gaia+Data+Release+4"):-len(".html")], n=50)
    if rel.startswith("rel/cosmos/"):
        return COSMOS + rel[len("rel/cosmos/"):-len(".html")]
    if rel.startswith("rel/"):
        p = rel[len("rel/"):]
        return DOC + (p[:-len("index.html")] if p.endswith("/index.html") else p)
    raise SystemExit("no address rule for " + rel)

rows = []
for dp, dn, fn in os.walk(SRC):
    for f in fn:
        if f.lower().endswith(SKIP_EXT):
            continue
        full = os.path.join(dp, f)
        rel = os.path.relpath(full, SRC).replace(os.sep, "/")
        b = io.open(full, "rb").read()
        t = datetime.datetime.fromtimestamp(os.path.getmtime(full), datetime.timezone.utc)
        rows.append((t, len(b), hashlib.sha256(b).hexdigest(), address(rel)))
rows.sort()

RELEASE = datetime.datetime(2026, 12, 2, 11, 0, 0, tzinfo=datetime.timezone.utc)
n_pre = sum(1 for r in rows if r[0] < RELEASE)
lines = [
    "dr4_t0_reading_manifest.py -- pages read for the Test 0 counting rule; no DR4 table read",
    f"pages: {len(rows)} ({n_pre} downloaded before 11:00:00 UTC on 2026-12-02, {len(rows) - n_pre} after)",
    "columns: download time (UTC) | bytes | sha256 | address requested",
    "an address ending in / is a chapter or section index page",
]
for t, n, h, a in rows:
    lines.append(f"{t:%Y-%m-%d %H:%M:%S} | {n:>8d} | {h} | {a}")
lines.append("END dr4_t0_reading_manifest.py")
io.open(OUT, "w", encoding="utf-8", newline="\n").write("\n".join(lines) + "\n")
print("\n".join(lines[:4])); print(f"wrote {os.path.relpath(OUT, ROOT)}")
