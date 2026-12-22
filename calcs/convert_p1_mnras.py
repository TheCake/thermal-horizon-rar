# -*- coding: utf-8 -*-
"""convert_p1_mnras.py -- deterministic conversion of Paper 1 from its
markdown source to an MNRAS (mnras.cls) LaTeX manuscript, with a
per-paragraph text-fidelity gate.

DESIGN (conversion week, 2026-10-01):
- SOURCE OF TRUTH stays papers/paper1_wide_binaries.md. This script
  re-derives papers/mnras/paper1_mnras.tex from it on every run; the
  .tex is never hand-edited (re-run the converter instead).
- INTERNAL APPARATUS STRIPPED, disclosed here: the italic draft
  changelog block is not part of the manuscript. The acknowledgments
  italic line becomes the Acknowledgements section (vetted text,
  verbatim). A Data Availability section is composed from Appendix
  B's first sentence (MNRAS requires one; flagged to the author).
- KEYWORDS (MNRAS requires 1-6; flagged to the author):
  gravitation -- binaries: general -- stars: kinematics and dynamics
  -- astrometry -- methods: statistical.
- Literal under-scored tokens (w_rad, f_pm, ...) stay literal, as in
  every circulated PDF of this paper; mathification is a production
  item at acceptance.
- Citations stay textual author-year (as written); the reference
  list renders as an unnumbered hanging-indent list. natbib wiring
  is a production item at acceptance.
- FIDELITY GATE (hard STOP): for every body paragraph, caption, and
  table cell, the lowercase a-z word multiset of the markdown must
  equal that of the generated LaTeX after command stripping. Any
  mismatch prints the paragraph and aborts. A second gate asserts
  the .tex contains no unmapped non-ASCII outside the declared safe
  set (accented Latin letters).
- COMPILE: papers/mnras/ gets mnras.cls/.bst + the referenced
  figures; tectonic (fetched by calcs/fetch_tectonic.py; pinned
  0.17.0) compiles paper1_mnras.tex; the gate prints the PDF size
  and a crude page count.

-> papers/mnras/paper1_mnras.tex (+ compile log tail on stdout)
"""
import os, re, sys, shutil, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
SRC = 'papers/paper1_wide_binaries.md'
OUTDIR = 'papers/mnras'
TECTONIC = os.environ.get('TECTONIC', '')

md = open(SRC, encoding='utf-8').read()
lines = md.split('\n')

# ---------- header pieces -------------------------------------------
assert lines[0].startswith('# ')
TITLE = lines[0][2:].strip()
AUTHOR_LINE = lines[2]
assert AUTHOR_LINE.startswith('**Filip H')
ACK = None
body_start = None
for i, l in enumerate(lines):
    if l.startswith('*Acknowledgments:'):
        ACK = l.strip().strip('*')
        ACK = ACK[len('Acknowledgments:'):].strip()
    if l.startswith('## Abstract'):
        body_start = i
        break
assert ACK and body_start

# ---------- inline transforms ---------------------------------------
M0, M1 = '\x00', '\x01'          # math-protection sentinels

SUP = {'⁰': '0', '¹': '1', '²': '2', '³': '3', '⁴': '4', '⁵': '5',
       '⁶': '6', '⁷': '7', '⁸': '8', '⁹': '9', '⁻': '-'}
CHMAP = {'α': r'\alpha', 'σ': r'\sigma', 'γ': r'\gamma',
         'Δ': r'\Delta', 'ρ': r'\rho', 'θ': r'\theta',
         'η': r'\eta', 'μ': r'\mu', '×': r'\times',
         '≈': r'\approx', '≥': r'\ge', '≤': r'\le',
         '−': '-', '±': r'\pm', '∈': r'\in', 'ℓ': r'\ell',
         '°': r'^\circ', 'π': r'\pi',
         'δ': r'\delta', 'ζ': r'\zeta', 'κ': r'\kappa'}

def mathtok(s):
    return M0 + s + M1

def tex_inline(s):
    # order matters; math segments are sentinel-protected, then the
    # remaining text is LaTeX-escaped, then sentinels unwrap to $..$
    s = re.sub('([A-Za-z])\u0303',
               lambda m: mathtok(r'\tilde{%s}' % m.group(1)), s)
    s = s.replace('ṽ', mathtok(r'\tilde{v}'))
    s = re.sub(r'√\(([^)]*)\)', lambda m: mathtok(r'\sqrt{%s}'
               % m.group(1)), s)
    s = re.sub(r'√([0-9.]+)', lambda m: mathtok(r'\sqrt{%s}'
               % m.group(1)), s)
    s = re.sub('[' + ''.join(SUP) + ']+',
               lambda m: mathtok('^{%s}' % ''.join(SUP[c]
                                 for c in m.group(0))), s)
    s = s.replace('₀', mathtok('_{0}'))
    for ch, mac in CHMAP.items():
        s = s.replace(ch, mathtok(mac))
    # literal caret exponents in prose (e.g. "q^0.4") -> math
    s = re.sub(r'([A-Za-z0-9])\^([0-9.]+)',
               lambda m: m.group(1) + mathtok('^{%s}' % m.group(2)), s)
    s = s.replace('—', '---').replace('–', '--')
    # escape LaTeX specials ONLY outside the math sentinels (the
    # sentinel contents legitimately carry ^ _ { } backslash)
    parts = re.split('(%s[^%s]*%s)' % (M0, M1, M1), s)
    for k in range(0, len(parts)):
        if parts[k].startswith(M0):
            continue
        p = parts[k]
        p = p.replace('&', r'\&').replace('%', r'\%') \
             .replace('#', r'\#').replace('_', r'\_') \
             .replace('^', r'\^{}')
        parts[k] = p
    s = ''.join(parts)
    s = re.sub(r'\*\*([^*]+)\*\*', r'\\textbf{\1}', s)
    # collapse adjacent math tokens, then unwrap
    s = s.replace(M1 + M0, '')
    s = s.replace(M0, '$').replace(M1, '$')
    return s

# ---------- document assembly ---------------------------------------
out = []
state = dict(in_abstract=False, appendix=False, in_refs=False,
             sec_count=0, fig_count=0, tab_count=0)
fig_files = []
pieces = []                      # (md_text, tex_text) for the gate

def emit_par(txt):
    t = tex_inline(txt)
    out.append(t); out.append('')
    pieces.append((txt, t))

i = body_start
N = len(lines)
while i < N:
    l = lines[i]

    if l.startswith('## '):
        h = l[3:].strip()
        if h == 'Abstract':
            out.append('\\begin{abstract}')
            state['in_abstract'] = True
            i += 1
            continue
        if state['in_abstract']:
            out.append('\\end{abstract}')
            out.append('')
            out.append('\\begin{keywords}')
            out.append('gravitation -- binaries: general -- stars: '
                       'kinematics and dynamics -- astrometry -- '
                       'methods: statistical')
            out.append('\\end{keywords}')
            out.append('')
            state['in_abstract'] = False
        if h == 'References':
            state['in_refs'] = True
            out.append('\\section*{ACKNOWLEDGEMENTS}')
            out.append('')
            emit_par(ACK)
            out.append('\\section*{DATA AVAILABILITY}')
            out.append('')
            emit_par('The analysis scripts, outputs, the measurement '
                     'ledger, and the data manifest are public at '
                     'github.com/TheCake/thermal-horizon-rar; the '
                     'manuscript PDFs are archived at '
                     'doi:10.5281/zenodo.22050990. Large catalogs are '
                     're-fetched by documented URLs (El-Badry, Rix & '
                     'Heintz 2021 catalog via Zenodo).')
            out.append('')
            out.append('\\section*{REFERENCES}')
            out.append('')
            i += 1
            continue
        m = re.match(r'Appendix ([AB]): (.*)', h)
        if m:
            if not state['appendix']:
                out.append('\\appendix')
                state['appendix'] = True
                state['in_refs'] = False
            out.append('\\section{%s}'
                       % tex_inline(m.group(2).capitalize()))
            out.append('')
            i += 1
            continue
        m = re.match(r'(\d+)\. (.*)', h)
        assert m, h
        state['sec_count'] += 1
        assert int(m.group(1)) == state['sec_count'], h
        out.append('\\section{%s}' % tex_inline(m.group(2)))
        out.append('')
        i += 1
        continue

    if l.startswith('### '):
        m = re.match(r'(\d+)\.(\d+) (.*)', l[4:].strip())
        assert m, l
        assert int(m.group(1)) == state['sec_count'], l
        out.append('\\subsection{%s}' % tex_inline(m.group(3)))
        out.append('')
        i += 1
        continue

    m = re.match(r'!\[Figure (\d+)\]\(([^)]+)\)', l)
    if m:
        state['fig_count'] += 1
        assert int(m.group(1)) == state['fig_count'], l
        fig_files.append(m.group(2))
        # caption = next non-empty italic line
        j = i + 1
        while not lines[j].strip():
            j += 1
        cap = lines[j].strip()
        assert cap.startswith('*Figure %d.' % state['fig_count']), cap
        cap_txt = cap.strip('*')[len('Figure %d.' % state['fig_count']):].strip()
        # alt text (MNRAS requirement, 2026): an italic '*Alt text: ...*' line
        # directly after the caption is emitted under the legend
        k = j + 1
        while k < N and not lines[k].strip():
            k += 1
        alt = None
        if k < N and lines[k].strip().startswith('*Alt text:'):
            alt = lines[k].strip().strip('*')[len('Alt text:'):].strip()
        out.append('\\begin{figure*}')
        out.append('\\includegraphics[width=\\textwidth]{%s}'
                   % m.group(2))
        out.append('\\caption{%s}' % tex_inline(cap_txt))
        if alt:
            out.append('\\par\\noindent{\\small Alt text: %s}' % tex_inline(alt))
            pieces.append((alt, tex_inline(alt)))
        out.append('\\end{figure*}')
        out.append('')
        pieces.append((cap_txt, tex_inline(cap_txt)))
        i = (k + 1) if alt else (j + 1)
        continue

    if l.startswith('*Table '):
        state['tab_count'] += 1
        cap = l.strip().strip('*')
        assert cap.startswith('Table %d.' % state['tab_count']), cap
        cap_txt = cap[len('Table %d.' % state['tab_count']):].strip()
        # table body follows after a blank line
        j = i + 1
        while not lines[j].strip():
            j += 1
        rows = []
        while j < N and lines[j].startswith('|'):
            cells = [c.strip() for c in lines[j].strip().strip('|')
                     .split('|')]
            if not all(re.fullmatch(r'-{3,}', c) for c in cells):
                rows.append(cells)
            j += 1
        ncol = len(rows[0])
        assert all(len(r) == ncol for r in rows), cap
        out.append('\\begin{table*}')
        out.append('\\caption{%s}' % tex_inline(cap_txt))
        out.append('\\begin{tabular}{%s}' % ('l'*ncol))
        out.append('\\hline')
        for k, r in enumerate(rows):
            cells = [tex_inline(c) for c in r]
            out.append(' & '.join(cells) + r' \\')
            for c_md, c_tex in zip(r, cells):
                pieces.append((c_md, c_tex))
            if k == 0:
                out.append('\\hline')
        out.append('\\hline')
        out.append('\\end{tabular}')
        out.append('\\end{table*}')
        out.append('')
        pieces.append((cap_txt, tex_inline(cap_txt)))
        i = j
        continue

    if l.startswith('- '):
        # bullet run: references render as hanging entries, appendix
        # bullets as itemize
        j = i
        items = []
        while j < N and lines[j].startswith('- '):
            item = lines[j][2:]
            while j + 1 < N and lines[j+1].startswith('  ') \
                    and lines[j+1].strip():
                j += 1
                item += ' ' + lines[j].strip()
            items.append(item)
            j += 1
        if state['in_refs']:
            for it in items:
                t = tex_inline(it)
                out.append('\\noindent\\hangindent=1.5em '
                           '\\hangafter=1 %s\\par\\smallskip' % t)
                pieces.append((it, t))
            out.append('')
        else:
            out.append('\\begin{itemize}')
            for it in items:
                t = tex_inline(it)
                out.append('\\item %s' % t)
                pieces.append((it, t))
            out.append('\\end{itemize}')
            out.append('')
        i = j
        continue

    if not l.strip():
        i += 1
        continue

    # plain paragraph (may wrap over successive non-empty lines in
    # this source each paragraph is a single long line)
    emit_par(l.strip())
    i += 1

assert state['sec_count'] == 11 and state['fig_count'] == 6 \
    and state['tab_count'] == 4, (state)

# ---------- fidelity gate -------------------------------------------
def words_md(s):
    for ch, mac in CHMAP.items():
        s = s.replace(ch, ' ')
    s = re.sub('[' + ''.join(SUP) + ']', ' ', s)
    s = s.replace('ṽ', ' v ').replace('\u0303', ' ')
    s = s.replace('√', ' ').replace('₀', ' ')
    s = re.sub(r'\*+', '', s)
    return sorted(re.findall(r'[a-zA-Z]+', s.lower()))

def words_tex(s):
    s = s.replace('$', ' ')
    s = re.sub(r'\\[a-zA-Z]+', ' ', s)
    s = s.replace('{', ' ').replace('}', ' ').replace('\\', ' ')
    # tilde/sqrt arguments reinjected letters: tilde{v} keeps v etc.
    return sorted(re.findall(r'[a-zA-Z]+', s.lower()))

bad = 0
for md_t, tex_t in pieces:
    a = words_md(md_t)
    # math-macro arguments add single letters (tilde{v}, sqrt{2B});
    # allow the tex side to carry those extras ONLY as single letters
    b = words_tex(tex_t)
    b_f = [w for w in b if len(w) > 1 or w in a]
    a_f = [w for w in a if len(w) > 1 or w in b]
    if a_f != b_f:
        bad += 1
        da = [w for w in a_f if w not in b_f]
        db = [w for w in b_f if w not in a_f]
        print('FIDELITY MISMATCH:')
        print('  md :', md_t[:120])
        print('  only-md:', da[:10], ' only-tex:', db[:10])
assert bad == 0, f'{bad} paragraph(s) failed the fidelity gate'
print(f'fidelity gate: {len(pieces)} text blocks, word streams '
      f'IDENTICAL')

# ---------- preamble + write ----------------------------------------
PRE = r"""\documentclass[fleqn,usenatbib]{mnras}
\usepackage{newtxtext,newtxmath}
\usepackage[T1]{fontenc}
\usepackage{graphicx}
\usepackage{amsmath}
\title[Direction-resolved Gaia EDR3 wide binaries]{%s}
\author[F.~H\'ajek]{Filip H\'ajek$^{1}$\thanks{E-mail: hfilip11@gmail.com}
\\
$^{1}$Independent researcher, Prague, Czech Republic}
\pubyear{2026}
\begin{document}
\label{firstpage}
\maketitle
""" % tex_inline(TITLE)

POST = r"""
\bsp
\label{lastpage}
\end{document}
"""

os.makedirs(OUTDIR, exist_ok=True)
tex = PRE + '\n'.join(out) + POST
open(os.path.join(OUTDIR, 'paper1_mnras.tex'), 'w',
     encoding='utf-8').write(tex)

# non-ASCII residue check (accented Latin letters are XeTeX-safe)
SAFE = set('áéíóúýčďěňřšťžůÁÉ')
resid = sorted({c for c in tex if ord(c) > 127 and c not in SAFE})
assert not resid, f'unmapped non-ASCII in tex: {[hex(ord(c)) for c in resid]}'
print('non-ASCII residue gate: clean (accented names only)')

# figures
os.makedirs(os.path.join(OUTDIR, 'figs'), exist_ok=True)
for f in fig_files:
    shutil.copy(os.path.join('papers', f), os.path.join(OUTDIR, f))
print(f'figures copied: {fig_files}')

# ---------- compile --------------------------------------------------
if TECTONIC and os.path.exists(TECTONIC):
    for aux in ('mnras.cls', 'mnras.bst'):
        src = os.path.join(os.path.dirname(TECTONIC), 'mnras', aux)
        if os.path.exists(src):
            shutil.copy(src, os.path.join(OUTDIR, aux))
    r = subprocess.run([TECTONIC, '-X', 'compile', 'paper1_mnras.tex'],
                       cwd=OUTDIR, capture_output=True, text=True,
                       timeout=900)
    tail = (r.stdout + r.stderr).strip().split('\n')[-6:]
    print('tectonic tail:', *tail, sep='\n  ')
    pdf = os.path.join(OUTDIR, 'paper1_mnras.pdf')
    if r.returncode == 0 and os.path.exists(pdf):
        raw = open(pdf, 'rb').read()
        print(f'PDF: {len(raw):,} B; crude page objects:',
              raw.count(b'/Type /Page') - raw.count(b'/Type /Pages'))
    else:
        sys.exit('COMPILE FAILED')
else:
    print('TECTONIC env not set -- tex written, compile skipped')
