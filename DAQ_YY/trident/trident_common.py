"""
trident_common.py  -  what the steps of the trident candidate selection share

The trident selection is a level-1 (L1) analysis: it reads the results of the paddle muon analysis (L0:
../analysis/run_analysis.py) of one run and never changes them. Steps:
    trident_select.py   every track event of the run into one class -> trident.root, selection_summary.txt
    trident_plots.py    plots to look for patterns -> plots/
    trident_pages.py    event pages of the kept events (and a few rejected ones) -> event_displays/
    run_trident.py      the three, one after the other
Results go to runNNNNN/trident/, next to the L0 folder runNNNNN/muon/ (old flat layout: <run>_trident next
to <run>_muon).
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANALYSIS = os.path.normpath(os.path.join(HERE, os.pardir, "analysis"))
if ANALYSIS not in sys.path:
    sys.path.insert(0, ANALYSIS)

import muon_common as mc  # noqa: E402  (the L0 helpers: setup, files, ROOT trees, plot style)

VERSION = "0.1.0"
KIND = "trident"
SELECT_FILE = "trident.root"
SUMMARY_FILE = "selection_summary.txt"
PLOTS_DIR = "plots"
PAGES_DIR = "event_displays"

# The settings of the selection; run_trident.py / trident_select.py --set NAME=VALUE changes one.
SETTINGS = {
    "pileup_gap_ns": 5.0,       # the two-end hits of an event sorted by crossing time: a gap larger than this
                                # starts a new time group (one particle crosses both layers in ~1-2 ns)
    "dense_min_mip": 2.5,       # single track: at least this signal (x the paddle's muon peak) in every layer
                                # keeps it as 'dense' (several particles in one paddle per layer?)
    "edge_du_nsigma": 3.0,      # edge double: the two neighbours' positions along them agree within this x sigma
    "edge_max_mip": 2.0,        # edge double: their summed signal at most this (one muon's path, shared by the two)
    "edge_slope_nsigma": 2.0,   # edge double: the track's slope across them reaches gap / thickness (needed to
                                # pass from one paddle into the other) within this x its error
    "pages_per_group": 20,      # trident_pages.py: event pages per kept class and pattern
    "pages_rejected": 5,        # trident_pages.py: event pages per rejected class (pileup, edge), to check them
}

# The classes, in the order the selection takes them: (code, name, kept, what it is)
CLASSES = [
    (0, "pileup", False, "the two-end hits fall into separate time groups: particles at unrelated times"),
    (1, "single", False, "one two-end hit in every layer with a hit, the signal of one muon"),
    (2, "dense", True, "one two-end hit in every layer with a hit, at least dense_min_mip in every one: "
                       "several particles in one paddle per layer?"),
    (3, "edge", False, "two neighbouring two-end hits in one layer, one hit in the others: one muon through the "
                       "edges of both paddles (same time, same position along, the signal of one muon, a slope "
                       "that can pass from one paddle into the other)"),
    (4, "candidate", True, "several two-end hits in a layer, at one time, not an edge double: kept to check further"),
]
CODE = {name: code for code, name, _, _ in CLASSES}
NAME = {code: name for code, name, _, _ in CLASSES}
KEPT = {code for code, _, kept, _ in CLASSES if kept}
CLASS_COLOR = {"candidate": mc.CATEGORICAL[0], "dense": mc.CATEGORICAL[1], "edge": mc.CATEGORICAL[2],
               "pileup": mc.CATEGORICAL[3], "single": mc.MUTED}

# bits of edge_flags: which edge-double conditions an event with the edge topology meets
EDGE_NEIGHBOURS, EDGE_SAME_U, EDGE_SIGNAL, EDGE_SLOPE = 1, 2, 4, 8
EDGE_ALL = EDGE_NEIGHBOURS | EDGE_SAME_U | EDGE_SIGNAL | EDGE_SLOPE

# what the trident simulation gives (SJTU_TOFmeter-work, sim_signature.py): for the README and the summary
SIM_NOTE = ("simulation (SJTU_TOFmeter-work, 10 cm lead 20-30 cm above the top layer, sim_signature.py): "
            "detectable tridents leave ~3 muon signals per layer, all hits within ~20 ps; 34 % put the three "
            "muons in one paddle per layer (class dense), 66 % fire two or more paddles of a layer (class "
            "candidate); about 13 a year with the 10 cm of lead")


def settings_with(changes):
    """SETTINGS with the NAME=VALUE texts of --set applied (each value of its default's type)."""
    out = dict(SETTINGS)
    for text in changes or []:
        if "=" not in text:
            sys.exit(f"ERROR: --set needs NAME=VALUE, not {text!r}")
        name, value = (part.strip() for part in text.split("=", 1))
        if name not in SETTINGS:
            sys.exit(f"ERROR: no setting {name!r}; the settings: {', '.join(SETTINGS)}")
        try:
            out[name] = type(SETTINGS[name])(value)
        except ValueError:
            sys.exit(f"ERROR: {name} = {value!r} is not a {type(SETTINGS[name]).__name__}")
    return out


def find_l0(path):
    """The L0 analysis folder (with tracks.root) of a run: the run folder, its muon/ or trident/ folder, the
    L0 folder itself, or any data file of the run."""
    p = os.path.realpath(os.path.expanduser(path))
    if not os.path.exists(p):
        sys.exit(f"ERROR: no such file or folder: {p}")
    if os.path.isdir(p) and os.path.isfile(os.path.join(p, mc.TRACKS_FILE)):
        return p
    if os.path.isdir(p) and os.path.isfile(os.path.join(p, SELECT_FILE)):      # a trident folder: its L0
        info = mc.read_info(os.path.join(p, SELECT_FILE))
        if info.get("l0_folder") and os.path.isdir(info["l0_folder"]):
            return info["l0_folder"]
    if os.path.isdir(p) and os.path.basename(p) == KIND:
        p = os.path.dirname(p)
    l0 = mc.run_files(p).out
    if not os.path.isfile(os.path.join(l0, mc.TRACKS_FILE)):
        sys.exit(f"ERROR: no L0 results in {l0} (no {mc.TRACKS_FILE}): run ../analysis/run_analysis.py on the run first")
    return l0


def default_out(l0):
    """Where the trident results of an L0 folder go: runNNNNN/trident next to runNNNNN/muon, or
    <run>_trident next to <run>_muon."""
    l0 = os.path.realpath(l0)
    parent, base = os.path.split(l0)
    if base == mc.KIND:
        return os.path.join(parent, KIND)
    if base.endswith("_" + mc.KIND):
        return os.path.join(parent, base[:-len(mc.KIND)] + KIND)
    return l0 + "_" + KIND


def pattern_text(counts):
    """'2+1' for 2 two-end hits in the first layer (the top) and 1 in the second."""
    return "+".join(str(int(n)) for n in counts)
