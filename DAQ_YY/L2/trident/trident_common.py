"""
trident_common.py  -  what the steps of the trident candidate selection share

The trident selection is a level-2 (L2) analysis: it reads the L1 results of the paddle muon analysis (the
physical hits and the event tags: ../../L1/run_l1.py; L0's run information and pulses) of one run or several and
never changes them. Steps:
    trident_select.py   every track event into one class -> trident.root, selection_summary.txt
    trident_plots.py    plots to look for patterns -> plots/
    trident_pages.py    event pages of the kept events (and a few rejected ones) -> event_displays/
    run_trident.py      the three, one after the other
Results go to runNNNNN/L2/trident/ (several runs: <data>/combined/runAAAAA-BBBBB/L2/trident).
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMMON = os.path.normpath(os.path.join(HERE, os.pardir, os.pardir, "common"))
if COMMON not in sys.path:
    sys.path.insert(0, COMMON)

import muon_common as mc  # noqa: E402  (the shared helpers: setup, files, ROOT trees, plot style)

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
    "pages_rejected": 5,        # trident_pages.py: event pages per rejected class (late_hit, edge), to check them
}

# The classes, in the order the selection takes them: (code, name, kept, what it is)
CLASSES = [
    (0, "late_hit", False, "the two-end hits fall into separate time groups (a gap > pileup_gap_ns): a late hit; far "
                           "more than unrelated particles give by chance, so mostly slow particles or a paddle "
                           "with poor timing (L1)"),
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
               "late_hit": mc.CATEGORICAL[3], "single": mc.MUTED}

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


def find_run(path):
    """The run folder of a path: the run folder itself, one of its level folders (L0/, L1/, L2/trident), a trident
    folder (its first run), or a data file of the run; the run must have its L1 results."""
    p = os.path.realpath(os.path.expanduser(path))
    if not os.path.exists(p):
        sys.exit(f"ERROR: no such file or folder: {p}")
    if os.path.isdir(p) and os.path.isfile(os.path.join(p, SELECT_FILE)):      # a trident folder: its first run
        info = mc.read_info(os.path.join(p, SELECT_FILE))
        if info.get("runs"):
            return mc.current_path(info["runs"][0])
    run = mc.run_folder_of(p) if os.path.isdir(p) else None
    run = run or (p if os.path.isdir(p) else mc.run_files(p).folder)
    if not mc.done(run, "L1"):
        sys.exit(f"ERROR: no L1 results in {mc.l1_of(run)}: run ../../L1/run_l1.py on the run first")
    return run


def default_out(run):
    """Where the trident results of one run go: runNNNNN/L2/trident (runNNNNN_analysis/L2/trident beside a run folder that
    cannot be written)."""
    return os.path.join(mc.level_of(run, "L2"), KIND)


def pattern_text(counts):
    """'2+1' for 2 two-end hits in the first layer (the top) and 1 in the second."""
    return "+".join(str(int(n)) for n in counts)
