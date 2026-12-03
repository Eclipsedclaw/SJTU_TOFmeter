#!/usr/bin/env python3
"""
pipeline_diagram.py  -  the paddle muon analysis, levels L0 to L3, on one slide

Draws the four levels of the analysis side by side: L0 (each run: pulses, event matching, the track events),
L1 (each run: the paddles' calibration, the physical hits, the event tags), L2 (one run or several together:
muons, the trident search, slow muons) and L3 (physics only, to come). Every box carries the ID it has in the
detailed block diagram of ../ANALYSIS.md, so either picture can be used to name a box ("in 1a, ...").
Writes pipeline.svg, pipeline.pdf and pipeline.png next to this script: 16:9, 13.33 x 7.5 inches, the size
of a widescreen slide.

    python3 docs/pipeline_diagram.py               # -> docs/pipeline.svg, .pdf, .png
    python3 docs/pipeline_diagram.py --out DIR --dpi 300

When a level changes, change its boxes in CARDS below and in the ANALYSIS.md diagram, then run this again.
Only matplotlib is needed (no ROOT). A label too long for its box is reported (exit code 1): shorten it.
"""

import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Ellipse, FancyBboxPatch, Rectangle  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))

# Colours of ../scripts/daqyy_common.py (the palette of the analysis plots), so the slide matches them.
SURFACE, INK, INK2, MUTED = "#fcfcfb", "#0b0b0b", "#52514e", "#898781"
GRID, AXIS = "#e1e0d9", "#c3c2b7"
ACCENT = "#2a78d6"   # categorical slot 1: level badges and box IDs
CARD = "#f2f1ec"     # background of a card
BOX = "#ffffff"

SANS = dict(fontfamily="DejaVu Sans", fontstretch="condensed")  # narrow, so that the labels fit
MONO = dict(fontfamily="DejaVu Sans Mono")

# ---- what the picture shows ----

INPUTS = {  # cylinders at the top
    "raw": ("raw ROOT files", "a run: waveforms, 2 ns"),
    "setup": ("setup file  setups/*.toml", "geometry, channel map, settings"),
    "sim": ("Geant4 simulation", "muons with truth"),
}

# One entry per card: level badge, name, script, what it writes, what it is run on, and its boxes:
# (ID, what, detail), with True added for a box that is simulation or only quoted, never applied to the data
# (drawn dashed). IDs as in the ANALYSIS.md diagram.
CARDS = {
    "L0": ("L0", "Pulses, events", "L0/run_l0.py", "runNNNNN/L0/l0.root", "each run", [
        ("0a", "Pulses", "filter, baseline, height, flags"),
        ("0b", "Pulse time", "rising-edge template fit"),
        ("0c", "Event matching", "A + B → hits, 30 ns → events"),
        ("0d", "Track events kept", "hits in two layers: 3 %"),
        ("0e", "Edge table", "every two-end hit: tA − tB"),
        ("0f", "Run info, quality plots", "triggers, noise, rates"),
    ]),
    "L1": ("L1", "Calibration, hits", "L1/run_l1.py", "runNNNNN/L1/l1.root", "each run", [
        ("1a", "Box fit of tA − tB", "v, offset, σ: every two-end hit"),
        ("1b", "Light and muon peak", "λ, gA/gB, MIP; second pass"),
        ("1c", "Layer, neighbour times", "quoted only, never applied", True),
        ("1d", "Physical hits", "x, y, z, t, signal: as measured"),
        ("1e", "Event tags", "single, adjacent, multi, partial"),
        ("1f", "Paddle plots", "resolutions, hit and heat maps"),
        ("1g", "Constants run by run", "--multi: drifts between runs"),
    ]),
    "muons": ("L2", "Muons", "L2/muons/run_muons.py", "…/L2/muons", "one run or runs together", [
        ("2a", "Tracks", "points, line fit: zenith, azimuth"),
        ("2b", "Path, TOF, 1/β", "as measured, no time offsets"),
        ("2c", "Toy expectation", "rates, angles, map check", True),
        ("2d", "Correction", "ECP, ESC, Bayesian unfolding"),
        ("2e", "Plots, event pages", "angles, β, 3D tracks"),
    ]),
    "slow": ("L2", "Slow muons", "L2/slow_muons/slow_muon_…py", "…/L2/slow_muons", "one run or runs together", [
        ("2f", "Late minus early", "the fast muons' peak mirrored"),
        ("2g", "Against Geant4", "EXPACS, Guan; concrete", True),
    ]),
    "trident": ("L2", "Trident search", "L2/trident/run_trident.py", "…/L2/trident", "one run or runs together", [
        ("2h", "Classes", "pileup, single, dense, edge …"),
        ("2i", "Event pages", "kept groups, cut-flow examples"),
    ]),
    "L3": ("L3", "Physics", "L3/ (to come)", "physics results", "from L2's results", [
        ("3a", "Physics only", "no detector effect left"),
        ("3b", "e.g. flux, spectra, rates", "from L2's corrected values"),
    ]),
}

# ---- layout, in inches (1 data unit = 1 inch) ----

W, H = 13.333, 7.5          # a 16:9 slide
MARGIN = 0.2
COLS = 5                    # L0 | L1 | L2 muons | L2 trident + slow muons | L3
GAP = 0.3                   # between the columns: the arrows
CW = (W - 2 * MARGIN - (COLS - 1) * GAP) / COLS
CYL_H, CYL_RY = 0.62, 0.065
BUS_Y = H - MARGIN - CYL_H  # the line the inputs stand on
CARD_TOP = BUS_Y - 0.34
NAME_Y, SCRIPT_Y, OUT_Y, USES_Y, HEAD = 0.27, 0.53, 0.71, 0.89, 1.02   # below a card's top
BOX_H, BOX_GAP, PAD, INSET = 0.56, 0.08, 0.09, 0.08
STACK_GAP = 0.3             # between the slow-muon and the trident cards
L2_LABEL_Y = 1.02           # the L2 bracket under its cards
LEGEND_Y = 0.33

FITS = []                   # (text, left, right, label): checked once everything is drawn


def text(ax, x, y, s, size, color=INK, weight="normal", font=SANS, ha="left", fit=None):
    """Text centred on y; fit = (left, right) edges it must stay within."""
    t = ax.text(x, y, s, fontsize=size, color=color, fontweight=weight, ha=ha, va="center", **font)
    if fit:
        FITS.append((t, fit[0], fit[1], s))
    return t


def arrow(ax, xy_from, xy_to, color=INK2, lw=1.4, scale=13):
    ax.annotate("", xy=xy_to, xytext=xy_from, arrowprops=dict(
        arrowstyle="-|>", color=color, lw=lw, mutation_scale=scale, shrinkA=0, shrinkB=0))


def dotted(ax, xs, ys):
    ax.plot(xs, ys, color=MUTED, lw=1.2, ls=(0, (0.1, 2.2)), dash_capstyle="round", solid_capstyle="round")


def dotted_arrow(ax, xy_from, xy_to):
    """Dotted line with a small solid head (a dotted head looks frayed)."""
    (x0, y0), (x1, y1) = xy_from, xy_to
    d = ((x1 - x0) ** 2 + (y1 - y0) ** 2) ** 0.5
    xm, ym = x1 - 0.09 * (x1 - x0) / d, y1 - 0.09 * (y1 - y0) / d
    dotted(ax, [x0, xm], [y0, ym])
    arrow(ax, (xm, ym), xy_to, color=MUTED, lw=1.2, scale=9)


def cylinder(ax, xc, w, title, detail):
    """An input, standing on the line y = BUS_Y."""
    x0, y0, h, ry = xc - w / 2, BUS_Y, CYL_H, CYL_RY
    ax.add_patch(Ellipse((xc, y0 + ry), w, 2 * ry, fc=BOX, ec=AXIS, lw=0.9, zorder=2))
    ax.add_patch(Rectangle((x0, y0 + ry), w, h - 2 * ry, fc=BOX, ec="none", zorder=2.1))
    for x in (x0, x0 + w):
        ax.plot([x, x], [y0 + ry, y0 + h - ry], color=AXIS, lw=0.9, zorder=2.2)
    ax.add_patch(Ellipse((xc, y0 + h - ry), w, 2 * ry, fc=GRID, ec=AXIS, lw=0.9, zorder=2.3))
    yc = y0 + 0.5 * (h - ry)
    edges = (x0 + 0.06, x0 + w - 0.06)
    text(ax, xc, yc + 0.09, title, 10.5, INK, "bold", ha="center", fit=edges).set_zorder(3)
    text(ax, xc, yc - 0.1, detail, 8.8, INK2, ha="center", fit=edges).set_zorder(3)


def box(ax, x0, y0, w, entry):
    bid, what, detail = entry[:3]
    aside = len(entry) > 3 and entry[3]
    ax.add_patch(FancyBboxPatch((x0, y0), w, BOX_H, boxstyle="round,pad=0,rounding_size=0.06",
                                fc=SURFACE if aside else BOX, ec=MUTED if aside else GRID, lw=0.9,
                                ls=(0, (3.5, 2.2)) if aside else "-"))
    right = x0 + w - 0.07
    text(ax, x0 + 0.09, y0 + 0.66 * BOX_H, bid, 9.5, ACCENT, "bold", MONO)
    text(ax, x0 + 0.37, y0 + 0.66 * BOX_H, what, 10.5, INK2 if aside else INK, "bold", fit=(x0, right))
    text(ax, x0 + 0.37, y0 + 0.29 * BOX_H, detail, 8.8, INK2, fit=(x0, right))


def card_height(key):
    n = len(CARDS[key][5])
    return HEAD + n * BOX_H + (n - 1) * BOX_GAP + PAD


def card(ax, x0, top, key):
    """One card: header (level badge, name, script, output, what it runs on), then its boxes. Returns its bottom."""
    badge, name, script, out, runs_on, boxes = CARDS[key]
    h = card_height(key)
    ax.add_patch(FancyBboxPatch((x0, top - h), CW, h, boxstyle="round,pad=0,rounding_size=0.1", fc=CARD, ec="none"))
    right = x0 + CW - 0.08
    ax.add_patch(FancyBboxPatch((x0 + 0.1, top - NAME_Y - 0.13), 0.42, 0.26,
                                boxstyle="round,pad=0,rounding_size=0.07", fc=ACCENT, ec="none"))
    text(ax, x0 + 0.31, top - NAME_Y, badge, 10.5, "white", "bold", ha="center")
    text(ax, x0 + 0.62, top - NAME_Y, name, 13, INK, "bold", fit=(x0, right))
    text(ax, x0 + 0.1, top - SCRIPT_Y, script, 8.2, INK2, font=MONO, fit=(x0, right))
    text(ax, x0 + 0.1, top - OUT_Y, "→ " + out, 8.2, INK2, font=MONO, fit=(x0, right))
    text(ax, x0 + 0.1, top - USES_Y, runs_on, 8.5, MUTED, fit=(x0, right))
    y = top - HEAD
    for entry in boxes:
        box(ax, x0 + INSET, y - BOX_H, CW - 2 * INSET, entry)
        y -= BOX_H + BOX_GAP
    return top - h


def bracket(ax, x_left, x_right, y, label):
    """A level's bracket under its cards: a line with turned-up ends and its name below."""
    ax.plot([x_left + 0.05, x_left + 0.05, x_right - 0.05, x_right - 0.05], [y + 0.1, y, y, y + 0.1], color=ACCENT,
            lw=1.6, solid_capstyle="round", solid_joinstyle="round")
    text(ax, 0.5 * (x_left + x_right), y - 0.17, label, 9.5, ACCENT, "bold", ha="center", fit=(x_left, x_right))


def legend(ax, renderer):
    """One line at the bottom: what the three kinds of lines and boxes mean."""
    x, y = MARGIN + 0.05, LEGEND_Y

    def label(x, s):
        t = text(ax, x, y, s, 8.8, INK2)
        return ax.transData.inverted().transform(t.get_window_extent(renderer))[1, 0] + 0.45

    arrow(ax, (x, y), (x + 0.42, y))
    x = label(x + 0.52, "data files, from level to level")
    dotted_arrow(ax, (x, y), (x + 0.42, y))
    x = label(x + 0.52, "the setup file, and the simulation's truth")
    ax.add_patch(FancyBboxPatch((x, y - 0.1), 0.42, 0.2, boxstyle="round,pad=0,rounding_size=0.04",
                                fc=SURFACE, ec=MUTED, lw=0.9, ls=(0, (3.5, 2.2))))
    x = label(x + 0.52, "simulation or quoted only: never applied to the data")
    text(ax, x, y, "detector effects: L0–L2;  L3: physics only", 8.8, INK2, "bold")


def draw():
    fig = plt.figure(figsize=(W, H), facecolor=SURFACE)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.set_aspect("equal")
    ax.axis("off")
    x0 = [MARGIN + k * (CW + GAP) for k in range(COLS)]

    # the cards: L0, L1, L2 muons, L2 slow muons above L2 trident, L3
    card(ax, x0[0], CARD_TOP, "L0")
    card(ax, x0[1], CARD_TOP, "L1")
    mu_bottom = card(ax, x0[2], CARD_TOP, "muons")
    slow_bottom = card(ax, x0[3], CARD_TOP, "slow")
    tri_top = slow_bottom - STACK_GAP
    card(ax, x0[3], tri_top, "trident")
    card(ax, x0[4], CARD_TOP, "L3")
    bracket(ax, x0[2], x0[3] + CW, L2_LABEL_Y, "L2 · one run, or several runs as one data set")

    # data flow: L0 -> L1 -> L2 muons; L1 also -> L2 slow muons and trident (a branch under the muons card,
    # then up the gap beside it); L2 -> L3
    y_flow = CARD_TOP - NAME_Y
    arrow(ax, (x0[0] + CW, y_flow), (x0[1], y_flow))
    arrow(ax, (x0[1] + CW, y_flow), (x0[2], y_flow))
    xb = x0[1] + CW + 0.5 * GAP
    xg = x0[2] + CW + 0.5 * GAP
    y_low = mu_bottom - 0.24
    ax.plot([xb, xb, xg, xg], [y_flow, y_low, y_low, y_flow], color=INK2, lw=1.4, solid_joinstyle="miter")
    arrow(ax, (xg, y_flow), (x0[3], y_flow))
    arrow(ax, (xg, tri_top - NAME_Y), (x0[3], tri_top - NAME_Y))
    arrow(ax, (x0[3] + CW, y_flow), (x0[4], y_flow))

    # inputs: the raw files into L0; the setup file into every level; the simulation into L2
    raw_x = x0[0] + 0.5 * CW
    cylinder(ax, raw_x, 1.9, *INPUTS["raw"])
    arrow(ax, (raw_x, BUS_Y), (raw_x, CARD_TOP))
    setup_x = x0[1] + 0.5 * CW
    cylinder(ax, setup_x, 2.35, *INPUTS["setup"])
    dotted(ax, [x0[0] + 0.85 * CW, x0[2] + 0.35 * CW], [BUS_Y, BUS_Y])
    for xd in (x0[0] + 0.85 * CW, setup_x, x0[2] + 0.35 * CW):
        dotted_arrow(ax, (xd, BUS_Y), (xd, CARD_TOP))
    sim_x = x0[3] + 0.42 * CW                     # the simulation: the muons' correction test and the slow muons
    cylinder(ax, sim_x, 1.75, *INPUTS["sim"])
    dotted(ax, [x0[2] + 0.75 * CW, x0[3] + 0.42 * CW], [BUS_Y, BUS_Y])
    for xd in (x0[2] + 0.75 * CW, x0[3] + 0.42 * CW):
        dotted_arrow(ax, (xd, BUS_Y), (xd, CARD_TOP))

    renderer = fig.canvas.get_renderer()
    legend(ax, renderer)
    return fig, ax


def too_long(fig, ax):
    """Labels that run past their box, as lines of text."""
    fig.canvas.draw()
    renderer, inv = fig.canvas.get_renderer(), ax.transData.inverted()
    out = []
    for t, left, right, s in FITS:
        (x0, _), (x1, _) = inv.transform(t.get_window_extent(renderer))
        over = max(x1 - right, left - x0)
        if over > 0.005:
            out.append(f"  '{s}': {over:.2f} in too wide")
    return out


def main():
    ap = argparse.ArgumentParser(description="Draw the analysis levels L0-L3 on one 16:9 slide "
                                             "(pipeline.svg, .pdf, .png).")
    ap.add_argument("--out", default=HERE, help="folder for the three files (default: next to this script)")
    ap.add_argument("--dpi", type=int, default=300, help="resolution of the PNG (default 300: 4000 x 2250 pixels)")
    args = ap.parse_args()

    plt.rcParams.update({"svg.hashsalt": "pipeline", "pdf.fonttype": 42})  # same files from the same picture
    fig, ax = draw()
    bad = too_long(fig, ax)
    os.makedirs(args.out, exist_ok=True)
    for ext, meta in (("svg", {"Date": None}), ("pdf", {"CreationDate": None}), ("png", {})):
        path = os.path.join(args.out, f"pipeline.{ext}")
        fig.savefig(path, dpi=args.dpi, facecolor=SURFACE, metadata=meta)
        print("wrote", path)
    if bad:
        print("Labels too long for their boxes (shorten them in CARDS):", *bad, sep="\n")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
