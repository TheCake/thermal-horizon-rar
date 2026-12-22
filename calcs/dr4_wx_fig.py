"""Figure of the open read (DR4-OPEN-READ.md, step L): velocity scale gamma of
the wide pairs against Newtonian internal acceleration and against separation.

Reads data/dr4_wx_sky.txt (step R blocks and the VARIANTS systematic ranges)
and data/dr4_wx_law.txt (the law's predicted gamma per separation bin).
Writes figures/dr4_wx_gamma.png and figures/dr4_wx_gamma.svg.
No number is typed in; the script stops if a block or a cell count is wrong.
"""
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SKY = os.path.join(ROOT, "data", "dr4_wx_sky.txt")
LAW = os.path.join(ROOT, "data", "dr4_wx_law.txt")
OUTDIR = os.path.join(ROOT, "figures")

NUM = r"([+-]?\d+\.\d+)"
CELL = re.compile(NUM + r" \(" + NUM + r"-" + NUM + r"\) \[" + NUM + r", " + NUM + r"\]")


def fail(msg):
    sys.exit("dr4_wx_fig: FAILED: " + msg)


def read_lines(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read().splitlines()


def block_rows(lines, header_start):
    """Rows (non-empty lines) after the header line until the first blank line."""
    idx = [i for i, ln in enumerate(lines) if ln.startswith(header_start)]
    if len(idx) != 1:
        fail("block %r found %d times" % (header_start, len(idx)))
    rows = []
    for ln in lines[idx[0] + 1:]:
        if not ln.strip():
            break
        rows.append(ln)
    return rows


def parse_cell(text, what):
    m = CELL.search(text)
    if not m:
        fail("no cell in %s: %r" % (what, text))
    v = [float(x) for x in m.groups()]
    return {"pt": v[0], "lo68": v[1], "hi68": v[2], "lo90": v[3], "hi90": v[4]}


def parse_step_r(lines, header_start, labels):
    rows = block_rows(lines, header_start)
    out = []
    for lab in labels:
        hits = [r for r in rows if r.split("n ")[0].strip() == lab]
        if len(hits) != 1:
            fail("row %r in block %r found %d times" % (lab, header_start, len(hits)))
        r = hits[0]
        mc = re.search(r"\| ceiling (.*?) \| matched (.*?) \|", r)
        if not mc:
            fail("ceiling/matched not found in row %r" % lab)
        n = int(re.search(r"\bn\s+(\d+)", r).group(1))
        out.append({"label": lab, "n": n,
                    "ceil": parse_cell(mc.group(1), lab + " ceiling"),
                    "match": parse_cell(mc.group(2), lab + " matched")})
    return out


def parse_syst(lines, header_start, ncells):
    idx = [i for i, ln in enumerate(lines) if ln.strip().startswith(header_start)]
    if len(idx) != 1:
        fail("variants block %r found %d times" % (header_start, len(idx)))
    for ln in lines[idx[0] + 1:]:
        s = ln.strip()
        if s.startswith("syst. min-max:"):
            parts = s.split(":", 1)[1].split("|")
            if len(parts) != ncells:
                fail("%r: %d syst cells, expected %d" % (header_start, len(parts), ncells))
            res = []
            for p in parts:
                m = re.fullmatch(r"\s*" + NUM + r"-" + NUM + r"\s*", p)
                if not m:
                    fail("bad syst cell %r" % p)
                res.append((float(m.group(1)), float(m.group(2))))
            return res
        if s.startswith("gamma_"):
            break
    fail("no syst. min-max line under %r" % header_start)


def parse_law(lines):
    key = "node Newton pooled amp 0.8:"
    hits = [ln for ln in lines if ln.strip().startswith(key)]
    if not hits:
        fail("law line %r not found" % key)
    ln = hits[0]
    m = re.search(r"amp 0\.8: b1 " + NUM + " b2 " + NUM + " b3 " + NUM +
                  r" \| amp 1: b1 " + NUM + " b2 " + NUM + " b3 " + NUM, ln)
    if not m:
        fail("law line not parsed: %r" % ln)
    v = [float(x) for x in m.groups()]
    return {"0.8": v[0:3], "1": v[3:6]}


sky = read_lines(SKY)
law_lines = read_lines(LAW)

G_LABELS = ["-8.5..-8", "-9..-8.5", "-9.5..-9", "-10..-9.5", "-10.5..-10", "-inf..-10.5"]
S_LABELS = ["2-6 kAU", "6-20 kAU", "20-50 kAU"]
g = parse_step_r(sky, "STEP R, main sample, bins of log10 g_N", G_LABELS)
s = parse_step_r(sky, "STEP R, main sample, separation bins", S_LABELS)
g_sys = parse_syst(sky, "gamma_ceiling [g] bins:", 6)
s_sys = parse_syst(sky, "gamma_ceiling [s] bins:", 3)
law = parse_law(law_lines)
anchor = parse_step_r(sky, "STEP R, main sample, bins of log10 g_N", ["-8..inf (anchor)"])
n_total = sum(r["n"] for r in g) + anchor[0]["n"]

print("source files: data/dr4_wx_sky.txt, data/dr4_wx_law.txt")
for name, rows, sysr in (("g bins", g, g_sys), ("s bins", s, s_sys)):
    print(name)
    for r, sy in zip(rows, sysr):
        c, mt = r["ceil"], r["match"]
        print("  %-12s n %5d | ceiling %.4f (%.4f-%.4f) [%.4f, %.4f] | matched %.4f (%.4f-%.4f) [%.4f, %.4f] | syst %.4f-%.4f"
              % (r["label"], r["n"], c["pt"], c["lo68"], c["hi68"], c["lo90"], c["hi90"],
                 mt["pt"], mt["lo68"], mt["hi68"], mt["lo90"], mt["hi90"], sy[0], sy[1]))
print("law (node Newton pooled, from the median): amp 0.8 %s | amp 1 %s" % (law["0.8"], law["1"]))
print("pairs in all seven g bins (anchor included): %d" % n_total)

# ---------------- drawing ----------------
C_DATA = "#0072B2"   # blue: data
C_LAW = "#D55E00"    # vermillion: law prediction
C_BAND = "#D9D9D9"
C_INK = "#333333"
C_MUTED = "#777777"

plt.rcParams.update({
    "font.size": 9.5, "axes.edgecolor": C_MUTED, "axes.labelcolor": C_INK,
    "xtick.color": C_INK, "ytick.color": C_INK, "axes.spines.top": False,
    "axes.spines.right": False, "svg.fonttype": "none",
})

fig, (axg, axs) = plt.subplots(1, 2, figsize=(11, 4.9), sharey=True,
                               gridspec_kw={"width_ratios": [1.6, 1.0], "wspace": 0.06})


def draw_point(ax, x, cell, filled):
    if filled:
        ax.vlines(x, cell["lo90"], cell["hi90"], color=C_DATA, lw=0.9, zorder=3)
        ax.vlines(x, cell["lo68"], cell["hi68"], color=C_DATA, lw=2.6, zorder=3)
        ax.plot(x, cell["pt"], "o", ms=7, color=C_DATA, mec="white", mew=1.2, zorder=4)
    else:
        ax.vlines(x, cell["lo90"], cell["hi90"], color=C_DATA, lw=0.9, zorder=3)
        ax.plot(x, cell["pt"], "o", ms=7, mfc="white", mec=C_DATA, mew=1.4, zorder=4)


# left panel: x = log10 g_N, decreasing to the right (weaker gravity to the right)
edges = [(-8.0, -8.5), (-8.5, -9.0), (-9.0, -9.5), (-9.5, -10.0), (-10.0, -10.5), (-10.5, -11.2)]
xc = [-8.25, -8.75, -9.25, -9.75, -10.25, -10.9]
dx = 0.07
for (e0, e1), x, r, sy in zip(edges, xc, g, g_sys):
    axg.fill_between([e1 + 0.03, e0 - 0.03], sy[0], sy[1], color=C_BAND, lw=0, zorder=1)
    # the axis runs from high to low g: x + dx sits on the left, as in the right panel
    draw_point(axg, x + dx, r["ceil"], True)
    draw_point(axg, x - dx, r["match"], False)
axg.axhline(1.0, color=C_MUTED, lw=1.0, ls="-", zorder=2)
a0 = np.log10(1.2e-10)
axg.axvline(a0, color=C_MUTED, lw=1.0, ls="--", zorder=2)
axg.set_xlim(-7.95, -11.25)
axg.set_ylim(0.82, 1.16)
axg.set_xticks([-8, -8.5, -9, -9.5, -10, -10.5, -11])
axg.set_xticklabels(["-8", "-8.5", "-9", "-9.5", "-10", "-10.5", ""])
axg.set_xlabel("log10 g_N  [m/s^2]  (Newtonian internal acceleration)")
axg.set_ylabel("velocity scale gamma (close pairs = 1)")
axg.text(-11.22, 1.003, "Newton", color=C_MUTED, fontsize=9, va="bottom", ha="right")
axg.text(a0 - 0.04, 1.150, "a0", color=C_MUTED, fontsize=9, va="top", ha="left")
axg.text(-10.85, 0.827, "all below -10.5", color=C_MUTED, fontsize=8.5, ha="center", va="bottom")
axg.annotate("weaker gravity", xy=(-11.2, 1.150), xytext=(-10.35, 1.150), color=C_INK,
             fontsize=9, va="center", ha="left",
             arrowprops=dict(arrowstyle="->", color=C_INK, lw=0.9))

# right panel: separation bins as categories
xs = np.arange(3)
for x, r, sy in zip(xs, s, s_sys):
    axs.fill_between([x - 0.38, x + 0.38], sy[0], sy[1], color=C_BAND, lw=0, zorder=1)
    draw_point(axs, x - 0.1, r["ceil"], True)
    draw_point(axs, x + 0.1, r["match"], False)
for x, v1, v8 in zip(xs, law["1"], law["0.8"]):
    axs.hlines(v1, x - 0.3, x + 0.3, color=C_LAW, lw=2.2, zorder=3)
    axs.hlines(v8, x - 0.3, x + 0.3, color=C_LAW, lw=1.6, ls=(0, (3, 1.6)), zorder=3)
axs.axhline(1.0, color=C_MUTED, lw=1.0, zorder=2)
axs.set_xlim(-0.55, 2.55)
axs.set_xticks(xs)
axs.set_xticklabels(["2-6", "6-20", "20-50"])
axs.set_xlabel("projected separation  [kAU]")
axs.tick_params(axis="y", left=False)
axs.spines["left"].set_visible(False)

handles = [
    Line2D([], [], marker="o", color=C_DATA, mec="white", ms=7, lw=2.6,
           label="reference without companions (bars: 16-84 and 5-95 per cent)"),
    Line2D([], [], marker="o", mfc="white", mec=C_DATA, color=C_DATA, ms=7, lw=0.9,
           label="companion share matched to the fast tail (bar: 5-95 per cent)"),
    Line2D([], [], color=C_LAW, lw=2.2, label="law, full strength"),
    Line2D([], [], color=C_LAW, lw=1.6, ls=(0, (3, 1.6)), label="law, 0.8"),
    Patch(color=C_BAND, label="range of the point over all variants"),
]
fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=8.8,
           bbox_to_anchor=(0.5, 0.055), columnspacing=1.6, handlelength=2.4)
fig.suptitle("Wide binaries in Gaia DR4: velocity scale relative to the close pairs",
             fontsize=11.5, color=C_INK, y=0.975)
fig.text(0.5, 0.012, "%s clean pairs; reference: Newtonian simulation pair by pair with measured noise; "
         "resampling intervals hold the eccentricity law fixed" % "{:,}".format(n_total),
         ha="center", va="bottom", fontsize=8.3, color=C_MUTED)
fig.subplots_adjust(left=0.065, right=0.985, top=0.91, bottom=0.27)

os.makedirs(OUTDIR, exist_ok=True)
fig.savefig(os.path.join(OUTDIR, "dr4_wx_gamma.png"), dpi=200, facecolor="white")
fig.savefig(os.path.join(OUTDIR, "dr4_wx_gamma.svg"), facecolor="white")
print("wrote figures/dr4_wx_gamma.png and figures/dr4_wx_gamma.svg")
