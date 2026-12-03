# -*- coding: utf-8 -*-
"""dr4_papers_curves.py -- three curves that the paper on the DR4 astrometric solution
(aa62345 in DR4-T0-PAPERS.md) prints as figures only, read for the Test 0 emulator.

Papers only: no DR4 table is read and no network request is made.

Fig. A.1 (page 38), per CCD observation and as a function of G:
  * "DR4: RSE of residuals": the robust standard deviation of the post-fit along-scan
    residuals in the primary solution;
  * "DR4: median formal uncertainty": the median formal precision from the image
    parameter determination (the caption's words), which the text calls the
    photon-statistical limit.
Fig. C.2 (page 45): the function z0(G) by which the paper normalises the goodness of
fit of the astrometric solution (its equation C.10).

Both figures are vector graphics, so the curves are taken from the drawing commands of
the PDF: no image is digitised.  The axes are calibrated on the frame of each plot,
and the frame is checked against the printed tick labels.

Needs pymupdf.  The PDF is a downloaded file: run with -I.
  py -I calcs/dr4_papers_curves.py [path of the PDF]
Outputs: data/dr4_papers_curves.txt (the report)
         data/dr4_papers_curves.csv (G, the two curves of Fig. A.1, z0)
"""
import hashlib, io, math, os, sys
import pymupdf

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PDF = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, 'private', 'dr4_papers', 'aa62345-26.pdf')
OUT = os.path.join(ROOT, 'data', 'dr4_papers_curves.txt')
CSV = os.path.join(ROOT, 'data', 'dr4_papers_curves.csv')
MANIFEST = os.path.join(ROOT, 'data', 'dr4_papers_manifest.txt')
LINES = []
def P(s=''):
    print(s, flush=True); LINES.append(str(s))

sha = hashlib.sha256(io.open(PDF, 'rb').read()).hexdigest()
listed = any(sha in ln for ln in io.open(MANIFEST, encoding='utf-8'))
assert listed, "the PDF is not the file of the papers manifest"
P("dr4_papers_curves.py -- curves of Fig. A.1 and Fig. C.2 of the paper on the DR4 astrometric solution; "
  "papers only, no DR4 table read")
P(f"file: {os.path.basename(PDF)}, sha256 {sha} (listed in data/dr4_papers_manifest.txt)")
doc = pymupdf.open(PDF)

def polyline(d):
    pts = []
    for it in d['items']:
        if it[0] != 'l':
            continue
        p, q = it[1], it[2]
        if not pts:
            pts.append((p.x, p.y))
        if abs(pts[-1][0] - p.x) > 1e-6 or abs(pts[-1][1] - p.y) > 1e-6:
            pts.append((p.x, p.y))
        pts.append((q.x, q.y))
    return pts

def read_figure(pno, clip, xlab, ylab, ylog):
    """Frame, tick labels and long curves of the plot inside clip on page index pno.
    xlab, ylab: the tick labels as printed (the text layer writes the decimal point as a colon)."""
    page = doc[pno]
    draws = [d for d in page.get_drawings() if d['rect'].intersects(clip)]
    frames = [d for d in draws if len(d['items']) == 4 and d.get('fill') == (1.0, 1.0, 1.0)]
    fr = max(frames, key=lambda d: d['rect'].width*d['rect'].height)['rect']
    words = page.get_text('words', clip=clip)
    def centre(label, below):
        c = [w for w in words if w[4] == label and ((w[1] > fr.y1 - 1) if below else (w[2] < fr.x0 + 1))]
        assert len(c) == 1, (label, c)
        w = c[0]
        return 0.5*(w[0] + w[2]) if below else 0.5*(w[1] + w[3])
    xv = [float(s) for s in xlab]
    yv = [float(s.replace(':', '.')) for s in ylab]
    fy = (lambda v: math.log10(v)) if ylog else (lambda v: v)
    def X(x):
        return xv[0] + (x - fr.x0)/(fr.x1 - fr.x0)*(xv[-1] - xv[0])
    def Y(y):
        u = fy(yv[0]) + (fr.y1 - y)/(fr.y1 - fr.y0)*(fy(yv[-1]) - fy(yv[0]))
        return 10**u if ylog else u
    # the frame against the tick labels: where the frame mapping puts each label, against its centre
    dx = [abs(fr.x0 + (v - xv[0])/(xv[-1] - xv[0])*(fr.x1 - fr.x0) - centre(s, True)) for s, v in zip(xlab, xv)]
    dy = [abs(fr.y1 - (fy(v) - fy(yv[0]))/(fy(yv[-1]) - fy(yv[0]))*(fr.y1 - fr.y0) - centre(s, False))
          for s, v in zip(ylab, yv)]
    curves = [(d, polyline(d)) for d in draws if len(d['items']) >= 100]
    return fr, X, Y, max(dx), max(dy), curves

def on_grid(pts, X, step=0.1):
    g = [X(x) for x, y in pts]
    return max(abs(v/step - round(v/step))*step for v in g)

# ---- Fig. A.1 ----
fr, X, Y, dx, dy, curves = read_figure(
    37, pymupdf.Rect(40, 185, 300, 365), [str(i) for i in range(3, 22)],
    ['0:02', '0:05', '0:1', '0:2', '0:5', '1', '2', '5', '10', '20'], True)
PT_X = (fr.x1 - fr.x0)/18.0                      # points per magnitude
PT_Y = (fr.y1 - fr.y0)/3.0                       # points per decade
P()
P("Fig. A.1 (page 38): frame G = 3 to 21 across %.2f pt, 0.02 to 20 mas (three decades) across %.2f pt"
  % (fr.x1 - fr.x0, fr.y1 - fr.y0))
P("  the 19 + 10 tick labels sit where the frame puts them within %.2f pt in G (%.3f mag) and %.2f pt in the "
  "value (%.1f%%)" % (dx, dx/PT_X, dy, 100*(10**(dy/PT_Y) - 1)))
assert dx < 0.6 and dy < 0.6
black = [(d, p) for d, p in curves if all(abs(c) < 0.01 for c in d['color'])]
solid = [p for d, p in black if '1.7' not in str(d.get('dashes'))]
dash = [p for d, p in black if '1.7' in str(d.get('dashes'))]
other = [(d, p) for d, p in curves if not all(abs(c) < 0.01 for c in d['color'])]
assert len(solid) == 1 and len(dash) == 1 and len(other) == 2
P("  curves found: black solid (%d vertices), black dashed (%d), and two coloured solid curves (%d, %d); the "
  "legend names them DR4 residuals, DR4 formal uncertainty, DR2 and DR3"
  % (len(solid[0]), len(dash[0]), len(other[0][1]), len(other[1][1])))
P("  vertices on a 0.1 mag grid within %.3f mag (solid), %.3f mag (dashed)"
  % (on_grid(solid[0], X), on_grid(dash[0], X)))
assert on_grid(solid[0], X) < 0.02 and on_grid(dash[0], X) < 0.02
RSE = {round(X(x), 1): Y(y) for x, y in solid[0]}
FORM = {round(X(x), 1): Y(y) for x, y in dash[0]}
assert len(RSE) == len(solid[0]) and len(FORM) == len(dash[0])
# the DR4 curve is the lowest of the three residual curves wherever all three are drawn
for d, p in other:
    for x, y in p:
        g = round(X(x), 1)
        if 5.5 <= g <= 16.0 and g in RSE:
            assert Y(y) > RSE[g], (g, Y(y), RSE[g])
P("  between G = 5.5 and 16 the black solid curve lies below both coloured ones at every vertex (DR4 below DR3 "
  "and DR2, as the paper says)")

# ---- Fig. C.2 ----
fr2, X2, Y2, dx2, dy2, curves2 = read_figure(
    44, pymupdf.Rect(30, 50, 300, 240), [str(i) for i in range(6, 23)],
    ['1:0', '1:5', '2:0', '2:5', '3:0', '3:5', '4:0'], False)
assert len(curves2) == 1 and dx2 < 0.6 and dy2 < 0.6
Z0 = {round(X2(x), 1): Y2(y) for x, y in curves2[0][1]}
P()
P("Fig. C.2 (page 45): frame G = 6 to 22, z0 = 1 to 4; tick labels within %.2f pt in G (%.3f mag) and %.2f pt "
  "in z0 (%.3f); one curve, %d vertices, on a 0.1 mag grid within %.3f mag"
  % (dx2, dx2/((fr2.x1 - fr2.x0)/16.0), dy2, dy2/((fr2.y1 - fr2.y0)/3.0), len(curves2[0][1]),
     on_grid(curves2[0][1], X2)))
assert on_grid(curves2[0][1], X2) < 0.02 and len(Z0) == len(curves2[0][1])

# ---- the table ----
P()
P("per CCD observation (mas); the third column is what the residuals hold beyond the centroid's formal")
P("uncertainty, in quadrature (our arithmetic; the paper prints no such curve):")
P("     G    residuals (RSE)   formal (median)   ratio   sqrt(RSE^2 - formal^2)      z0")
for g10 in list(range(60, 131, 5)) + list(range(140, 211, 10)):
    g = g10/10.0
    a, b = RSE[g], FORM[g]
    P("  %5.1f      %8.4f         %8.4f      %5.2f        %8.4f            %s"
      % (g, a, b, a/b, math.sqrt(max(a*a - b*b, 0.0)), ("%.3f" % Z0[g]) if g in Z0 else "  -"))
gmax = max(Z0, key=Z0.get)
P()
P("z0: %.4f for G <= 7 (constant), largest value %.3f at G = %.1f, %.4f for G >= 21 (constant)"
  % (Z0[6.5], Z0[gmax], gmax, Z0[21.5]))
lo = [RSE[g/10.0] for g in range(90, 121)]
P("residuals per CCD between G = 9 and 12: %.4f to %.4f mas; smallest value of the whole curve %.4f mas at G = %.1f"
  % (min(lo), max(lo), min(RSE.values()), min(RSE, key=RSE.get)))

io.open(OUT, 'w', encoding='utf-8', newline='\n').write("\n".join(LINES) + "\n")
with io.open(CSV, 'w', encoding='utf-8', newline='\n') as f:
    f.write("G,rse_ccd_mas,formal_ccd_mas,z0\n")
    for g in sorted(set(RSE) | set(Z0)):
        f.write("%.1f,%s,%s,%s\n" % (g, ("%.5f" % RSE[g]) if g in RSE else "", ("%.5f" % FORM[g]) if g in FORM else "",
                                     ("%.4f" % Z0[g]) if g in Z0 else ""))
print("saved:", os.path.relpath(OUT, ROOT), os.path.relpath(CSV, ROOT))
