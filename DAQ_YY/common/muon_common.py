"""
muon_common.py

Code shared by the levels of the paddle muon analysis (DAQ_YY/L0, L1, L2, L3):

  * the setup file (../setups/*.toml): which channel reads which end of which
    paddle, and where the paddles are;
  * the run's .conf, which XIAOLAB DAQ writes next to every data file;
  * the files the levels hand on to each other (L0: l0.root; L1: l1.root and
    calibration.json; L2 muons: tracks.root), where each level's results of a
    run go (runNNNNN/L0, L1, L2), and their 'info' record;
  * fit helpers, the straight-line track fit, and a toy cosmic-muon
    simulation that predicts rates and angles for the setup's geometry;
  * prompts, progress bars and the plot style, from ../scripts/daqyy_common.py.

Units: times in ns, lengths in cm, angles in degrees, pulse heights in ADC
counts, charges in ADC x ns.
"""

import os

# One thread is plenty; keep numpy's BLAS from starting one per core.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import datetime
import glob
import json
import math
import re
import sys
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.normpath(os.path.join(HERE, os.pardir, "scripts"))
SETUPS = os.path.normpath(os.path.join(HERE, os.pardir, "setups"))
KEEP_FULL_FILE = os.path.join(SETUPS, "keep_full_runs.txt")    # keep_full_runs(): the runs that stay whole
sys.path.insert(0, SCRIPTS)

import daqyy_common as dc  # noqa: E402  (puts ROOT in batch mode and sets the plot style)
from daqyy_common import (  # noqa: E402,F401  (re-exported for the step scripts)
    ROOT, Progress, ask, existing_file, output_folder, enable_path_completion,
    open_root, channel_trees, run_name, make_output_folder, clock,
    SURFACE, INK, INK2, MUTED, GRID, AXIS, SEQUENTIAL,
)

try:
    import tomllib
except ImportError:  # Python < 3.11
    try:
        import tomli as tomllib
    except ImportError:
        tomllib = None

VERSION = "0.1.0"

# ---- units and constants ----
NS_PER_SAMPLE = 2.0        # AD9694: 500 MS/s
NS_PER_TICK = 2.0          # ttt ticks
NS_PER_BUSY_TICK = 4.0     # tbusy ticks (see the AD9694 notes in ../README.md)
C_CM_PER_NS = 29.9792458   # speed of light
ADC_MAX = 16383            # 14-bit samples
PS_PER_NS = 1000.0         # time resolutions (sigma, spread) are shown in ps; times, offsets and the files: ns


def to_ps(ns):
    """A time resolution in ns (as stored in the files) in ps (as shown); None stays None."""
    return None if ns is None else PS_PER_NS * float(ns)


# ---- the levels and the files they hand on ----
LEVELS = ("L0", "L1", "L2")    # a run's results: runNNNNN/L0, L1, L2 (unwritable run folder: runNNNNN_analysis/L0 ...)
ANALYSIS_SUFFIX = "_analysis"  # runNNNNN_analysis/: a run's results beside a run folder that cannot be written
L0_FILE = "l0.root"            # L0: the run's track events, the edge table and the run information
L1_FILE = "l1.root"            # L1: the physical hits of the track events and the event tags
CALIB_FILE = "calibration.json"    # L1: the paddle constants
TRACKS_FILE = "tracks.root"    # L2 muons: the muon tracks
LEVEL_FILE = {"L0": L0_FILE, "L1": L1_FILE}
WORK_DIR = "work"              # L0's intermediate files, removed at its end (run_l0.py --keep-work keeps them)
PULSES_FILE = "pulses.root"    # L0 work: the pulse of every waveform
EVENTS_FILE = "events.root"    # L0 work: every hit and every event
PLOTS_DIR = "plots"
DISPLAY_DIR = "event_displays"
COMBINED_DIR = "combined"      # several runs' results: <data root>/combined/runAAAAA-BBBBB/<level>/...

# ---- why L0 keeps an event (bits of 'keep' in l0.root's events) ----
KEEP_LAYERS = 1                # hits (either end) in two layers or more: a particle crossed the setup
KEEP_NEIGHBOURS = 2            # two-end hits in two paddles side by side of one layer (the board offsets check)

# ---- event tags of L1 (l1.root's events: 'tag') ----
TAG_SINGLE, TAG_ADJACENT, TAG_MULTI, TAG_PARTIAL, TAG_ONE_LAYER = 0, 1, 2, 3, 4
EVENT_TAGS = [
    (TAG_SINGLE, "single", "one two-end hit in every layer"),
    (TAG_ADJACENT, "adjacent", "several two-end hits in a layer, all side by side within 5 ns (one particle shared "
                               "by neighbouring paddles)"),
    (TAG_MULTI, "multi", "two-end hits in a layer that are not side by side (several particles, or one plus noise)"),
    (TAG_PARTIAL, "partial", "a layer without a two-end hit (one end only, or no hit: with three layers mostly "
                             "tracks through two of them)"),
    (TAG_ONE_LAYER, "one_layer", "two-end hits side by side in one layer only (kept for the board offsets check)"),
]
TAG_NAME = {code: name for code, name, _ in EVENT_TAGS}
MERGE_DT_NS = 5.0              # two-end hits of neighbouring paddles within this time are one particle

# ---- pulse flags (bits of 'flags' in pulses.root) ----
FLAG_SHORT = 1             # record too short for the baseline or the peak search
FLAG_NO_EDGE = 2           # no rising edge found
FLAG_NOISE = 4             # noise burst, not a pulse (flat-top or undershoot test)
FLAG_LOW = 8               # height below min_height
FLAG_SATURATED = 16        # a sample at the ADC limit: the height is a lower limit
FLAG_PILEUP = 32           # a second pulse rises on the tail
FLAG_SLOPE = 64            # baseline window not flat (tail of an earlier pulse)
FLAG_NOISY = 128           # baseline noise above max_baseline_rms
FLAG_NO_FIT = 256          # timing = "fit", but no edge fit: the time is the 20 % crossing
REJECT_MASK = FLAG_SHORT | FLAG_NO_EDGE | FLAG_NOISE | FLAG_LOW
PULSE_FLAGS = [
    (FLAG_SHORT, "SHORT", "record too short for the baseline window or the peak search (rejected)"),
    (FLAG_NO_EDGE, "NO_EDGE", "no rising edge through the constant fraction of the height (rejected)"),
    (FLAG_NOISE, "NOISE", "noise burst: no flat top after the peak, or a deep swing below the baseline (rejected)"),
    (FLAG_LOW, "LOW", "height below min_height (rejected)"),
    (FLAG_SATURATED, "SATURATED", "a sample at the ADC limits or beyond max_raw_adc / min_raw_adc (the amplifier "
                                  "clips): the height is only a lower limit (kept, left out of the muon-peak fits)"),
    (FLAG_PILEUP, "PILEUP", "a second pulse rises on the tail of the first (kept)"),
    (FLAG_SLOPE, "SLOPE", "the baseline window is not flat, e.g. the tail of an earlier pulse (kept)"),
    (FLAG_NOISY, "NOISY", "baseline noise above max_baseline_rms (kept)"),
    (FLAG_NO_FIT, "NO_FIT", "no rising-edge fit (window beyond the record, fit more than fit_max_shift from the "
                            "crossing, or no template): the time is the 20 % crossing (kept)"),
]

# ---- hit kinds and track flags ----
HIT_AB, HIT_A_ONLY, HIT_B_ONLY = 0, 1, 2
TRACK_ADJACENT = 1         # a layer had hits in neighbouring paddles, merged into one point
TRACK_AMBIGUOUS = 2        # a layer had hits in paddles that are not neighbours: the best-fitting group was used
TRACK_OUTSIDE = 4          # a hit's position along its paddle lies beyond the paddle's end (> 3 sigma)
TRACK_POOR_TIME = 8        # the time of flight uses a paddle with poor timing (L1): no beta for this track
TRACK_FLAGS = [
    (TRACK_ADJACENT, "ADJACENT", "hits in neighbouring paddles of one layer, merged into one point"),
    (TRACK_AMBIGUOUS, "AMBIGUOUS", "hits in paddles of one layer that are not neighbours; the group giving the "
                                   "smallest track-fit chi2 was used (two layers: the biggest)"),
    (TRACK_OUTSIDE, "OUTSIDE", "a position along a paddle lies more than 3 sigma beyond the paddle's end"),
    (TRACK_POOR_TIME, "POOR_TIME", "the time of flight would use a paddle with poor timing (L1: slow edge or wide "
                                   "tA - tB fit): left out of the time of flight, beta and energy (times kept)"),
]

# ---- defaults of the setup file's settings sections ----
PULSE_DEFAULTS = {
    "polarity": "conf",          # "conf" (pulsePolarity of the run's .conf), "positive" or "negative"
    "baseline_end": -20,         # the baseline is the mean of samples 0 .. trigger sample + baseline_end
    "search": [-30, 50],         # the peak is searched in trigger sample + search[0] .. + search[1]
    "smooth": 5,                 # samples averaged for the height (running mean)
    "cfd_fraction": 0.2,         # the pulse time is where the rising edge crosses this fraction of the height
    "timing": "fit",             # "fit": the rising edge fitted with the channel's own template, the time where the
                                 # fit reaches cfd_fraction of its height; "cfd": the crossing between two samples
    "fit_window": [-4, 4],       # samples fitted, around the one at or before the crossing: the edge, not the top
    "fit_max_shift": 1.5,        # samples; a fit further than this from the crossing has failed (NO_FIT)
    "template_pulses": 5000,     # clean pulses (no flag) per channel averaged into its edge template
    "template_min_height": 300.0,  # ADC; smaller pulses are left out of the template
    "template_min_pulses": 50,   # fewer clean pulses: no template, the channel keeps the crossing (NO_FIT)
    "charge_window": [-5, 130],  # samples around the edge summed for the charge
    "min_height": 100.0,         # ADC; lower peaks are not pulses
    "plateau_window": [5, 45],   # samples after the peak where a real pulse stays high (flat-top test)
    "min_plateau": 0.5,          # flat-top test: mean there / height; 0 switches the test off
    "max_undershoot": 0.5,       # noise test: deepest swing below the baseline / height
    "pileup_fraction": 0.25,     # a later rise of 4 samples above this fraction of the height ...
    "pileup_min": 200.0,         # ... and above this many ADC counts is a second pulse
    "max_baseline_slope": 100.0, # ADC between the first and last 30 baseline samples
    "max_baseline_rms": 60.0,    # ADC
    "max_raw_adc": 16383,        # a raw sample at or above this: SATURATED (the amplifier clips lower)
    "min_raw_adc": 0,            # a raw sample at or below this: SATURATED
    "lowpass_mhz": 0.0,          # low-pass filter (-3 dB frequency, MHz) before measuring; 0 = off
    "lowpass_kind": "gauss",     # "gauss" (no overshoot) or "butter" (4th order); both zero-phase
    "lowpass_timing": True,      # the pulse time from the filtered waveform too (false: raw samples)
}
EVENT_DEFAULTS = {
    "pair_margin_ns": 5.0,       # A and B pulses pair up if |tA - tB| <= length / v_eff + this
    "window_ns": 30.0,           # hits within this time of an event's first hit belong to the event
}
CALIBRATION_DEFAULTS = {
    "v_eff_mode": "per_paddle",  # "per_paddle": each paddle its own signal speed; "shared": one for all
    "v_eff_cm_per_ns": 15.0,     # signal speed along a paddle until calibrate.py measures it
    "speed_min_mip": 0.8,        # speed and attenuation fits use hits with sqrt(hA hB) > this x muon peak
    "tdiff_sigma_ns": 0.6,       # resolution of tA - tB until calibrate.py measures it
    "min_hits": 50,              # fewer A&B hits in a paddle: keep the defaults
    "min_tof_events": 20,        # events per paddle needed for per-paddle time offsets
    "poor_sigma_ns": 1.0,        # a paddle whose tA - tB box fit sigma is above this by > 2 errors has poor timing
    "slow_edge_ns": 0.5,         # a channel whose 20 % time comes this much late (slower rising edge than the median
                                 # channel's template) gives its paddle poor timing; L2 leaves such tracks out of
                                 # the time of flight
    "mip_mev": 0.0,              # most probable energy loss of a vertical muon in a paddle, MeV; 0 = from its
                                 # thickness (plastic scintillator, Landau formula: 0.95 MeV for 0.6 cm)
}
DISPLAY_DEFAULTS = {
    "side": "",                  # a side of the room to mark in the event pictures: "+x", "-x", "+y", "-y"
    "side_label": "",            # its name, e.g. "wall"
    "top_up": "+y",              # the direction drawn upwards in the TOP views: "+y", "-x", "-y" or "+x"
}                                # (the picture is turned, never mirrored: it stays the view from above)
UNIT = {"+x": (1, 0), "-x": (-1, 0), "+y": (0, 1), "-y": (0, -1)}
TRACK_DEFAULTS = {
    "points": "measured",        # a hit's position along its paddle for the track fit: "measured" = where tA - tB
                                 # puts it (error: the resolution; near an end it can lie beyond the paddle, as in
                                 # the heat maps), "inside" = the best estimate inside the paddle (the measurement's
                                 # Gaussian cut to the paddle, error: its spread); tracks.root keeps both
}
FLUX_DEFAULTS = {
    "vertical_intensity": 70.0,  # muons / (m^2 s sr) at sea level above ~1 GeV (PDG review)
    "cos_power": 2.0,            # I(theta) = I0 cos^n(theta)
    "toy_muons": 1000000,        # toy muons generated per layer
    "seed": 1,
}

# ---- plot colours: the dataviz reference palette, categorical slots in their fixed order ----
CATEGORICAL = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
END_COLORS = {"A": CATEGORICAL[0], "B": CATEGORICAL[1]}
FIT_COLOR = CATEGORICAL[1]           # fit curves over a blue (slot 1) histogram
EXPECTED_COLOR = CATEGORICAL[0]      # toy expectation (line) under the data (ink points)
# [[objects]] of the setup by kind, in the simulation's colours (scripts/geometry_lyso.sh): Al plates, target, LYSO
OBJECT_COLOR = {"support": "#a8cce8", "target": "#f29c12", "detector": "#7a40a1"}


def layer_color(index):
    return CATEGORICAL[index % len(CATEGORICAL)]


class SetupError(ValueError):
    pass


# =====================================================================
# setup file
# =====================================================================

def _date(value, where):
    """valid_from / valid_until: a date (2026-11-12) or a date and time (2026-12-10T19:40:00)."""
    if value is None or isinstance(value, datetime.date):     # (a TOML date and time is a datetime.date too)
        return value
    try:
        text = str(value).strip()
        return datetime.datetime.fromisoformat(text) if ("T" in text or ":" in text) else \
            datetime.date.fromisoformat(text)
    except ValueError:
        raise SetupError(f"{where}: '{value}' is not a date (write 2026-11-12, or 2026-12-10T19:40:00)")


def setup_moment(value, end=False):
    """A setup's valid_from (end=False) or valid_until (end=True) as a datetime: a date alone starts at 00:00 of
    that day, and as valid_until it covers the whole day (up to the next midnight)."""
    if value is None or isinstance(value, datetime.datetime):
        return value
    moment = datetime.datetime.combine(value, datetime.time())
    return moment + datetime.timedelta(days=1) if end else moment


def parse_channel(value, where):
    """Channel id from 10010 or "ch10010" (DAQ_YY: 10000 + 10 x board + channel)."""
    text = str(value).strip().lower()
    if text.startswith("ch"):
        text = text[2:]
    if not text.isdigit() or int(text) < 10010:
        raise SetupError(f"{where}: channel '{value}' is not a DAQ_YY channel id such as 10010 "
                         f"(10000 + 10 x board + channel)")
    return int(text)


def channel_board(chid):
    return (chid - 10000) // 10


def channel_number(chid):
    return (chid - 10000) % 10


def _merge(defaults, given, where):
    out = dict(defaults)
    for key, value in (given or {}).items():
        if key not in defaults:
            print(f"WARNING: {where}: unknown setting '{key}' ignored (known: {', '.join(defaults)})")
            continue
        out[key] = value
    return out


class Layer:
    def __init__(self, name, z):
        self.name, self.z = name, z
        self.index = -1
        self.paddles = []


class Paddle:
    """One scintillator bar. Its position along its length is u (cm from the
    centre, positive towards the end that channel A reads)."""

    def __init__(self, index, spec, layers, where):
        def need(key):
            if key not in spec:
                raise SetupError(f"{where}: missing '{key}'")
            return spec[key]

        self.index = index
        self.name = str(need("name"))
        where = f"{where} ({self.name})"
        self.label = str(spec.get("label", self.name))
        layer = str(need("layer"))
        if layer not in layers:
            raise SetupError(f"{where}: layer '{layer}' is not one of the [[layers]] ({', '.join(layers)})")
        self.layer = layers[layer]
        self.axis = str(need("axis")).strip().lower()
        if self.axis not in ("x", "y"):
            raise SetupError(f"{where}: axis must be \"x\" or \"y\" (the paddle's long direction)")
        self.x = float(need("x_cm"))
        self.y = float(need("y_cm"))
        self.z = float(spec.get("z_cm", self.layer.z))
        self.length = float(need("length_cm"))
        self.width = float(need("width_cm"))
        self.thickness = float(spec.get("thickness_cm", 1.0))
        if min(self.length, self.width, self.thickness) <= 0:
            raise SetupError(f"{where}: sizes must be positive")
        a_end = str(need("A_end")).strip().lower()
        if a_end not in (f"+{self.axis}", f"-{self.axis}"):
            raise SetupError(f"{where}: A_end must be \"+{self.axis}\" or \"-{self.axis}\" for a paddle "
                             f"along {self.axis} (the end that channel A reads)")
        self.a_end = a_end
        self.a_sign = 1.0 if a_end[0] == "+" else -1.0
        channels = need("channels")
        self.channels = {}
        for end in ("A", "B"):
            if end in channels:
                self.channels[end] = parse_channel(channels[end], where)
        unknown = set(channels) - {"A", "B"}
        if unknown or not self.channels:
            raise SetupError(f"{where}: channels must be {{ A = <id>, B = <id> }}")

    @property
    def size_x(self):
        return self.length if self.axis == "x" else self.width

    @property
    def size_y(self):
        return self.width if self.axis == "x" else self.length

    @property
    def both_ends(self):
        return "A" in self.channels and "B" in self.channels

    def point(self, u):
        """(x, y, z) arrays of the points u cm from the centre along the paddle."""
        u = np.asarray(u, dtype=np.float64)
        if self.axis == "x":
            return self.x + self.a_sign * u, np.full_like(u, self.y), np.full_like(u, self.z)
        return np.full_like(u, self.x), self.y + self.a_sign * u, np.full_like(u, self.z)

    def u_of(self, x, y):
        """Position along the paddle of the point (x, y)."""
        return self.a_sign * ((np.asarray(x) - self.x) if self.axis == "x" else (np.asarray(y) - self.y))

    def contains(self, x, y):
        return (np.abs(np.asarray(x) - self.x) <= 0.5 * self.size_x) & \
               (np.abs(np.asarray(y) - self.y) <= 0.5 * self.size_y)

    def neighbours(self, other, tolerance=0.5):
        """Side by side in the same layer, along the same axis, touching or with a small gap."""
        if other.layer is not self.layer or other.axis != self.axis or other is self:
            return False
        if self.axis == "x":
            gap = abs(other.y - self.y) - 0.5 * (self.width + other.width)
            overlap = abs(other.x - self.x) < 0.5 * (self.length + other.length)
        else:
            gap = abs(other.x - self.x) - 0.5 * (self.width + other.width)
            overlap = abs(other.y - self.y) < 0.5 * (self.length + other.length)
        return overlap and gap <= tolerance

    def describe(self):
        chans = ", ".join(f"ch{c} ({e})" for e, c in self.channels.items())
        return (f"{self.name}: {self.layer.name} layer, along {self.axis}, centre ({self.x:g}, {self.y:g}, "
                f"{self.z:g}) cm, {self.length:g} x {self.width:g} x {self.thickness:g} cm, A end at "
                f"{self.a_end}; {chans}")


class Setup:
    """The setup file: layers, paddles, channel map and analysis settings."""

    def __init__(self, raw, path):
        self.path = os.path.abspath(path)
        where = os.path.basename(path)
        self.name = str(raw.get("name") or os.path.splitext(where)[0])
        self.description = str(raw.get("description", ""))
        self.geometry_source = str(raw.get("geometry_source", ""))
        self.valid_from = _date(raw.get("valid_from"), where)
        self.valid_until = _date(raw.get("valid_until"), where)
        layers = {}
        for i, spec in enumerate(raw.get("layers") or []):
            if "name" not in spec or "z_cm" not in spec:
                raise SetupError(f"{where}: [[layers]] number {i + 1} needs name and z_cm")
            name = str(spec["name"])
            if name in layers:
                raise SetupError(f"{where}: layer '{name}' is listed twice")
            layers[name] = Layer(name, float(spec["z_cm"]))
        if not layers:
            raise SetupError(f"{where}: no [[layers]]")
        self.layers = sorted(layers.values(), key=lambda layer: -layer.z)   # top first
        for i, layer in enumerate(self.layers):
            layer.index = i
        self.paddles = []
        for i, spec in enumerate(raw.get("paddles") or []):
            p = Paddle(i, spec, layers, f"{where}: [[paddles]] number {i + 1}")
            if any(q.name == p.name for q in self.paddles):
                raise SetupError(f"{where}: paddle name '{p.name}' is used twice")
            self.paddles.append(p)
            p.layer.paddles.append(p)
        if not self.paddles:
            raise SetupError(f"{where}: no [[paddles]]")
        self.channels = {}
        for p in self.paddles:
            for end, chid in p.channels.items():
                if chid in self.channels:
                    q, e = self.channels[chid]
                    raise SetupError(f"{where}: ch{chid} is both {q.name}-{e} and {p.name}-{end}")
                self.channels[chid] = (p, end)
        # other detectors read by the DAQ ([[detectors]]: name, channels = {readout: channel}, e.g. the LYSO panel's
        # P, Q, R, S) and boxes that are not paddles ([[objects]]: name, kind, material, centre_cm, size_cm, note)
        self.detectors = {}
        for i, spec in enumerate(raw.get("detectors") or []):
            name, chans = str(spec.get("name") or ""), spec.get("channels") or {}
            if not name or not chans or name in self.detectors:
                raise SetupError(f"{where}: [[detectors]] number {i + 1} needs a name of its own and channels")
            self.detectors[name] = {str(k): parse_channel(v, where) for k, v in chans.items()}
            for k, chid in self.detectors[name].items():
                if chid in self.channels:
                    raise SetupError(f"{where}: ch{chid} is both {self.channel_label(chid)} and {name} {k}")
        self.objects = []
        for i, spec in enumerate(raw.get("objects") or []):
            c, s = spec.get("centre_cm"), spec.get("size_cm")
            if not spec.get("name") or not all(isinstance(v, list) and len(v) == 3 for v in (c, s)) \
                    or min(float(v) for v in s) <= 0:
                raise SetupError(f"{where}: [[objects]] number {i + 1} needs name, centre_cm [x, y, z] and "
                                 "size_cm [dx, dy, dz] (positive)")
            self.objects.append({"name": str(spec["name"]), "kind": str(spec.get("kind", "")),
                                 "material": str(spec.get("material", "")), "note": str(spec.get("note", "")),
                                 "centre": tuple(float(v) for v in c), "size": tuple(float(v) for v in s)})
        self.pulse = _merge(PULSE_DEFAULTS, raw.get("pulse"), f"{where} [pulse]")
        self.events = _merge(EVENT_DEFAULTS, raw.get("events"), f"{where} [events]")
        self.calibration = _merge(CALIBRATION_DEFAULTS, raw.get("calibration"), f"{where} [calibration]")
        self.flux = _merge(FLUX_DEFAULTS, raw.get("flux"), f"{where} [flux]")
        self.display = _merge(DISPLAY_DEFAULTS, raw.get("display"), f"{where} [display]")
        if self.display["top_up"] not in UNIT:
            raise SetupError(f"{where} [display]: top_up must be \"+y\", \"-x\", \"-y\" or \"+x\"")
        self.tracks = _merge(TRACK_DEFAULTS, raw.get("tracks"), f"{where} [tracks]")
        if self.tracks["points"] not in ("measured", "inside"):
            raise SetupError(f"{where} [tracks]: points must be \"measured\" or \"inside\", "
                             f"not {self.tracks['points']!r}")
        self.board_offsets = {int(k): float(v) for k, v in (raw.get("board_offsets_ns") or {}).items()}
        self.channel_offsets = {parse_channel(k, where): float(v)
                                for k, v in (raw.get("channel_offsets_ns") or {}).items()}
        for key in ("search", "charge_window", "plateau_window"):
            v = self.pulse[key]
            if not (isinstance(v, (list, tuple)) and len(v) == 2 and int(v[0]) < int(v[1])):
                raise SetupError(f"{where} [pulse]: {key} must be two numbers, low first")
        if not 0.02 <= float(self.pulse["cfd_fraction"]) <= 0.95:
            raise SetupError(f"{where} [pulse]: cfd_fraction must lie in 0.02 .. 0.95")
        if self.pulse["timing"] not in ("fit", "cfd"):
            raise SetupError(f"{where} [pulse]: timing must be \"fit\" or \"cfd\", not {self.pulse['timing']!r}")
        v = self.pulse["fit_window"]
        if not (isinstance(v, (list, tuple)) and len(v) == 2 and int(v[0]) <= 0 < int(v[1])):
            raise SetupError(f"{where} [pulse]: fit_window must be two numbers of samples, the first <= 0 < the second")
        if not 0 < float(self.pulse["fit_max_shift"]) <= 5:
            raise SetupError(f"{where} [pulse]: fit_max_shift must lie in 0 .. 5 samples")

    def paddle(self, name):
        for p in self.paddles:
            if p.name == name:
                return p
        raise KeyError(name)

    def channel_label(self, chid):
        if chid in self.channels:
            p, end = self.channels[chid]
            return f"{p.name}-{end}"
        return "not in setup"

    def time_offset(self, chid):
        """ns subtracted from every pulse time of the channel (board + channel offsets)."""
        return self.board_offsets.get(channel_board(chid), 0.0) + self.channel_offsets.get(chid, 0.0)

    def describe(self):
        lines = [f"setup {self.name} ({self.path})"]
        if self.description:
            lines.append(f"  {self.description}")
        if self.geometry_source:
            lines.append(f"  geometry: {self.geometry_source}")
        for layer in self.layers:
            lines.append(f"  layer {layer.name}: z = {layer.z:g} cm, {len(layer.paddles)} paddles")
        for p in self.paddles:
            lines.append(f"    {p.describe()}")
        return "\n".join(lines)


def load_setup(path):
    if tomllib is None:
        sys.exit("ERROR: reading the setup file needs Python 3.11 or newer (or: pip install tomli)")
    try:
        with open(path, "rb") as f:
            raw = tomllib.load(f)
    except OSError as err:
        sys.exit(f"ERROR: cannot read setup file {path}: {err.strerror}")
    except tomllib.TOMLDecodeError as err:
        sys.exit(f"ERROR: {path} is not valid TOML: {err}")
    try:
        return Setup(raw, path)
    except SetupError as err:
        sys.exit(f"ERROR: {err}")


def run_datetime(path):
    """Start of the run from its file name (..._20261112_221007), or None."""
    m = re.search(r"_(\d{8})_(\d{6})", os.path.basename(path))
    if not m:
        return None
    try:
        return datetime.datetime.strptime(m.group(1) + m.group(2), "%Y%m%d%H%M%S")
    except ValueError:
        return None


def choose_setup(explicit, data_path):
    """The given setup file, else the file in setups/ that is valid for the run's date
    (the latest valid_from on or before it)."""
    if explicit:
        return load_setup(os.path.abspath(os.path.expanduser(explicit)))
    when = run_datetime(data_path)
    files = sorted(glob.glob(os.path.join(SETUPS, "*.toml")))
    if not files:
        sys.exit(f"ERROR: no setup files in {SETUPS}; give one with --setup")
    valid = []
    for path in files:
        s = load_setup(path)
        if when is not None:                 # the run's start (from its file name) against date and time limits
            if (s.valid_from and when < setup_moment(s.valid_from)) or \
                    (s.valid_until and when >= setup_moment(s.valid_until, end=True)):
                continue
        valid.append(s)
    if not valid:
        sys.exit(f"ERROR: no setup file in {SETUPS} is valid for a run of {when:%Y-%m-%d}; "
                 f"give one with --setup")
    valid.sort(key=lambda s: (setup_moment(s.valid_from) or datetime.datetime.min, s.path))
    return valid[-1]


# =====================================================================
# the run's .conf
# =====================================================================

class RunConf:
    """Settings of a run from <run>.conf, which XIAOLAB DAQ writes next to the data."""

    def __init__(self, path):
        self.path = path
        with open(path, encoding="utf-8", errors="replace") as f:
            self.text = f.read()
        body = "\n".join(re.sub(r"#.*", "", line) for line in self.text.splitlines())

        def number(name, text=body):
            m = re.search(rf"\b{name}\s*=\s*(-?0[xX][0-9a-fA-F]+|-?\d+)", text)
            return int(m.group(1), 0) if m else None

        self.pulse_pre_typed = number("pulse_pre")
        self.pulse_post = number("pulse_post")
        self.trigmode = number("trigmode")
        self.ctrlmode = number("ctrlmode")
        self.daqruntime = number("daqruntime")
        self.trig_pre = number("trig_pre")
        self.trig_post = number("trig_post")
        # the board library uses 20 for pulse_pre outside 5..1020 (as analyze_sync.py)
        p = self.pulse_pre_typed
        self.pulse_pre = p if p is not None and 5 <= p <= 1020 else (20 if p is not None else None)
        self.boards = {}
        m = re.search(r"board_config\s*=\s*\((.*)\)", body, re.S)
        for block in re.findall(r"\{(.*?)\}", m.group(1), re.S) if m else []:
            brd = number("brdID", block)
            if brd is None:
                continue
            thresholds = {int(c): int(v, 0) for c, v in
                          re.findall(r"\bch(\d+)_threshold\s*=\s*(-?0[xX][0-9a-fA-F]+|-?\d+)", block)}
            self.boards[brd] = {
                "enable": number("channelenable", block),
                "polarity": number("pulsePolarity", block),
                "thresholds": thresholds,
            }
        m = re.search(r"^# ---- note ----\n(.*?)^# ---- end of note ----", self.text, re.M | re.S)
        self.note = " ".join(line.lstrip("#").strip() for line in m.group(1).splitlines()
                             if line.strip("# ")) if m else ""
        m = re.search(r"^#\s*started by (\S+) at (.+)$", self.text, re.M)
        self.started_by, self.started = (m.group(1), m.group(2).strip()) if m else ("", "")

    def threshold(self, chid):
        b = self.boards.get(channel_board(chid))
        return None if b is None else b["thresholds"].get(channel_number(chid))

    def positive(self, chid):
        """True / False from pulsePolarity (bit = 1: positive), None if unknown."""
        b = self.boards.get(channel_board(chid))
        if b is None or b["polarity"] is None:
            return None
        return bool((b["polarity"] >> channel_number(chid)) & 1)

    def summary(self):
        return {"file": self.path, "pulse_pre": self.pulse_pre, "pulse_pre_typed": self.pulse_pre_typed,
                "pulse_post": self.pulse_post, "trigmode": self.trigmode, "ctrlmode": self.ctrlmode,
                "daqruntime": self.daqruntime, "trig_pre": self.trig_pre, "trig_post": self.trig_post,
                "note": self.note, "started": self.started, "started_by": self.started_by,
                "boards": {str(k): {"enable": v["enable"], "polarity": v["polarity"],
                                    "thresholds": {str(c): t for c, t in v["thresholds"].items()}}
                           for k, v in self.boards.items()}}


def read_conf(data_path):
    """RunConf of <run>.conf next to the data file (in a run folder: in its dat folder), or None."""
    stem = os.path.splitext(data_path)[0]
    for path in (stem + ".conf", os.path.join(os.path.dirname(os.path.dirname(stem)), "dat",
                                              os.path.basename(stem) + ".conf")):
        if os.path.isfile(path):
            return RunConf(path)
    return None


# =====================================================================
# the files of a run
# =====================================================================

RUN_FILE = re.compile(r"^(run\d+)_file(\d+)_(\d{8}_\d{6})")


def run_key(name):
    """(run, file number, start) of a file name such as run00073_file0001_20261126_170256.root, or None."""
    m = RUN_FILE.match(os.path.basename(name))
    return (m.group(1), int(m.group(2)), m.group(3)) if m else None


def number_list(text):
    """[0, 2, 3, 4] for "0,2-4"."""
    out = []
    for part in str(text).replace(" ", "").split(","):
        if part:
            a, _, b = part.partition("-")
            out.extend(range(int(a), int(b or a) + 1))
    return out


LEVEL_DIR = re.compile(r"^(run\d+.*)_(L[0-3])$")     # older layout, a level folder beside its run: run00078_L0
ANALYSIS_DIR = re.compile(r"^(run\d+.*)" + ANALYSIS_SUFFIX + "$")   # results beside the run: run00091_analysis


def level_dir(folder, level):
    """The folder of one level's results of a run folder: runNNNNN/<level>, with everything else of the run;
    runNNNNN_analysis/<level> beside it when the run folder cannot be written (e.g. a DAQ run in raw/ that the
    DAQ account made read-only for others). Results that exist already are used where they are (also in the
    older layout runNNNNN_<level> beside the run folder)."""
    inside = os.path.join(folder, level)
    analysis = os.path.join(os.path.normpath(folder) + ANALYSIS_SUFFIX, level)
    older = os.path.normpath(folder) + "_" + level
    for p in (inside, analysis, older):
        if os.path.isdir(p):
            return p
    return inside if os.access(folder, os.W_OK) else analysis


def current_path(path, _moved=True):
    """Where a file or folder that a finished analysis stored (its L0/L1 folders, calibration) lies now: results
    of the older layout runNNNNN_<level>/... beside the run folder (and the old runNNNNN_muon/) were moved into the
    run folder (runNNNNN/<level>) or into runNNNNN_analysis/<level> (2026-12-10), and runNNNNN_analysis/... into
    the run folder once it could be written (2026-12-11); run folders moved into raw/ (or out of it) are found
    there too. Paths that exist, or that cannot be found, come back unchanged."""
    if not path or os.path.exists(path):
        return path
    parts = os.path.normpath(path).split(os.sep)
    for k, part in enumerate(parts):
        m = re.match(r"^(run\d+.*)_(L[0-3]|muon)$", part)
        if m:
            run = os.path.join(os.sep.join(parts[:k]) or os.sep, m.group(1))
            if is_run_folder(run):
                new = os.path.join(level_dir(run, m.group(2)), *parts[k + 1:])
                if os.path.exists(new):
                    return new
            break
        m = ANALYSIS_DIR.match(part)
        if m:                                  # runNNNNN_analysis/<rest> -> runNNNNN/<rest>
            new = os.path.join(os.sep.join(parts[:k]) or os.sep, m.group(1), *parts[k + 1:])
            if os.path.exists(new):
                return new
            break
    if _moved:
        for k, part in enumerate(parts):
            if re.match(r"^run\d+", part):      # the run folder (or its old results) one level into or out of raw/
                alt = parts[:k - 1] + parts[k:] if k and parts[k - 1] == "raw" else parts[:k] + ["raw"] + parts[k:]
                new = current_path(os.sep.join(alt) or os.sep, _moved=False)
                if os.path.exists(new):
                    return new
                break
    return path


def is_run_folder(path):
    """A run folder: runNNNNN... with dat/ or root/ inside."""
    return os.path.isdir(path) and any(os.path.isdir(os.path.join(path, s)) for s in ("root", "dat"))


def run_folder_of(path):
    """The run folder that a folder belongs to: a run folder itself, a folder inside it (dat/, root/, L0/, L1/,
    L2/ or L2/<analysis>), its results folder beside it or a folder in that (runNNNNN_analysis/L1 -> runNNNNN),
    or an older level folder beside it (runNNNNN_L1 -> runNNNNN); None if none of these."""
    p = os.path.realpath(os.path.expanduser(path))
    for _ in range(3):
        if is_run_folder(p):
            return p
        m = LEVEL_DIR.match(os.path.basename(p)) or ANALYSIS_DIR.match(os.path.basename(p))
        if m and is_run_folder(os.path.join(os.path.dirname(p), m.group(1))):
            return os.path.join(os.path.dirname(p), m.group(1))
        p = os.path.dirname(p)
    return None


def run_files(path, only=None):
    """The ROOT files of the run that `path` belongs to, in file order, and where its analysis goes.
    path: a run folder (runNNNNN/ with dat/ and root/), its dat or root folder, or any .root, .dat or
    .conf file of the run; in the old flat layout (every run in one folder) the run is the file 0 of that
    run number and the files after it, up to the next file 0. only: the file numbers to keep. Returns a
    namespace: files (.root, in order), first, name (the first one's name: run, file number, start),
    missing (.dat files of the run without their .root yet), layout, out (the run's L0 folder: runNNNNN/L0, or
    runNNNNN_analysis/L0 beside a run folder that cannot be written; in the flat layout <name>_L0 next to the files)."""
    p = os.path.realpath(os.path.expanduser(path))
    folder = p if os.path.isdir(p) else os.path.dirname(p)
    folder = run_folder_of(folder) or folder
    if os.path.isdir(os.path.join(folder, "root")) or os.path.isdir(os.path.join(folder, "dat")):
        layout = "run folder"
        stems = {os.path.splitext(os.path.basename(f))[0] for sub in ("root", "dat")
                 for f in glob.glob(os.path.join(folder, sub, "run*_file*.*")) if run_key(f)}
        empty = lambda s: (os.path.isfile(os.path.join(folder, "dat", s + ".dat")) and      # noqa: E731
                           not os.path.getsize(os.path.join(folder, "dat", s + ".dat")))
        stems = {s for s in stems if os.path.isfile(os.path.join(folder, "root", s + ".root")) or not empty(s)}
        numbers = {run_key(s)[0] for s in stems}    # (an empty .dat: no record, so no ROOT file, not "missing")
        if not os.path.isdir(p) and run_key(p):           # a file: its own run, should others lie there too
            stems = {s for s in stems if run_key(s)[0] == run_key(p)[0]}
        elif len(numbers) > 1:
            sys.exit(f"ERROR: {folder} holds several runs ({', '.join(sorted(numbers))}): give one of its files")
        where = {"root": os.path.join(folder, "root"), "dat": os.path.join(folder, "dat")}
    else:
        layout = "flat"
        key = run_key(p)
        if key is None and os.path.isfile(p) and p.lower().endswith(".root"):     # a ROOT file of its own name
            name = os.path.splitext(os.path.basename(p))[0]                       # (e.g. tests/make_fake_run.py)
            return types.SimpleNamespace(files=[p], first=p, name=name, missing=[], layout="single file",
                                         out=os.path.join(folder, f"{name}_L0"), folder=folder)
        if key is None:
            sys.exit(f"ERROR: {p} is neither a run folder nor a file of a run (runNNNNN_fileNNNN_YYYYMMDD_HHMMSS...)")
        same = sorted({k for k in map(run_key, os.listdir(folder)) if k and k[0] == key[0]}, key=lambda k: k[2])
        sessions = []
        for k in same:                                   # a file 0 starts a run of this number
            if k[1] == 0 or not sessions:
                sessions.append([])
            sessions[-1].append(k)
        session = next(s for s in sessions if key in s)
        stems = {f"{k[0]}_file{k[1]:04d}_{k[2]}" for k in session}
        where = {"root": folder, "dat": folder}
    stems = sorted((s for s in stems if not s.endswith(("_events", "_muon") + tuple("_" + lv for lv in LEVELS))),
                   key=lambda s: run_key(s)[1])
    if only is not None:
        absent = sorted(set(only) - {run_key(s)[1] for s in stems})
        if absent:
            print(f"WARNING: the run has no file {', '.join(map(str, absent))} (it has "
                  f"{', '.join(str(run_key(s)[1]) for s in stems) or 'none'})")
        stems = [s for s in stems if run_key(s)[1] in set(only)]
    roots = [os.path.join(where["root"], s + ".root") for s in stems]
    files = [r for r in roots if os.path.isfile(r)]
    missing = [os.path.join(where["dat"], s + ".dat") for s, r in zip(stems, roots)
               if not os.path.isfile(r) and os.path.isfile(os.path.join(where["dat"], s + ".dat"))]
    if not files:
        sys.exit(f"ERROR: {len(missing)} .dat file(s) of this run but no ROOT file yet (still being converted?)"
                 if missing else f"ERROR: no data file of this run in {where['root']}"
                 + (" (files " + ", ".join(map(str, only)) + ")" if only is not None else ""))
    name = os.path.splitext(os.path.basename(files[0]))[0]
    out = level_dir(folder, "L0") if layout == "run folder" else os.path.join(folder, f"{name}_L0")
    return types.SimpleNamespace(files=files, first=files[0], name=name, missing=missing, layout=layout, out=out,
                                 folder=folder)


def check_run_files(rf, report=print):
    """Print the run's files; stop if a .dat of it has no .root yet (still being converted)."""
    report(f"Run files   : {len(rf.files)} ROOT file{'s' if len(rf.files) > 1 else ''} ({rf.layout} layout): "
           + ", ".join(os.path.basename(f) for f in rf.files))
    if rf.missing:
        sys.exit("ERROR: no ROOT file yet for " + ", ".join(os.path.basename(m) for m in rf.missing)
                 + " (still being converted?): wait for it, or take the converted ones with --files")


REDUCTION_FILE = "reduction.json"     # in a run folder whose raw data scripts/reduce_run.py reduced (2026-12-17)
REDUCTION_ENTRIES = "reduction_entries.npz"     # beside it: per channel the full-run entries the reduced files keep


def reduction_of(path):
    """The reduction record (runNNNNN/reduction.json, ../scripts/reduce_run.py) of the run that `path` belongs to;
    None for a run with its full raw data. A reduced run keeps only the TOF records of the events with a two-end hit
    and the LYSO records near them: its per-run results (L0, L1, LYSO/pqrs and every partial made from them) come
    from the full data and are never made again from the reduced files."""
    p = os.path.realpath(os.path.expanduser(path))
    run = run_folder_of(p if os.path.isdir(p) else os.path.dirname(p))
    f = os.path.join(run, REDUCTION_FILE) if run else ""
    if not run or not os.path.isfile(f):
        return None
    try:
        with open(f, encoding="utf-8") as fh:
            rec = json.load(fh)
    except (OSError, ValueError):
        rec = {}
    rec["path"] = f
    return rec


def refuse_reduced(path, what):
    """Stop when the run of `path` is reduced: `what` would be made from the reduced raw data."""
    rec = reduction_of(path)
    if rec is not None:
        sys.exit(f"ERROR: {os.path.dirname(rec['path'])} is reduced ({REDUCTION_FILE}, {rec.get('created', '?')}): "
                 f"its raw files keep only the TOF events with a two-end hit and the LYSO records near them, so {what} "
                 "would differ from the results made from the full data, which stay as they are")


DIRECT_FILE = "direct_run.json"     # in a run folder that ../scripts/direct_run.py analyses from its .dat files
DIRECT_WORK = "direct_work"     # direct_run.py 1.2.0: per .dat file what its one reading gave (until reduced)
FULL_ROOT_FILE = "full_root_removal.json"     # in a run folder whose full ROOT files ../scripts/remove_full_root.py deleted


def direct_of(path):
    """The record of the direct pass (runNNNNN/direct_run.json, ../scripts/direct_run.py) of the run that `path`
    belongs to, or None. Until the run is reduced, its root/ holds only the TOF channels (for L0): the LYSO
    analysis (pqrs_area.py) reads the LYSO records from the .dat files, and the record holds the records of every
    channel per file (L0 counts the LYSO ones without measuring them, as in a full ROOT file)."""
    p = os.path.realpath(os.path.expanduser(path))
    run = run_folder_of(p if os.path.isdir(p) else os.path.dirname(p))
    f = os.path.join(run, DIRECT_FILE) if run else ""
    if not run or not os.path.isfile(f):
        return None
    try:
        with open(f, encoding="utf-8") as fh:
            rec = json.load(fh)
    except (OSError, ValueError):
        rec = {}
    rec["path"] = f
    return rec


def direct_skipped(files):
    """{channel: records} of the channels that the direct pass left out of these ROOT files (the LYSO board's), summed
    over the files (only channels with records: a full file has a tree only for those); {} for files of a full
    conversion, None when the record lacks one of the files."""
    rec = direct_of(files[0]) if files else None
    if rec is None or not rec.get("skipped_channels"):
        return {}
    out = {int(c): 0 for c in rec["skipped_channels"]}
    for path in files:
        f = (rec.get("files") or {}).get(os.path.splitext(os.path.basename(path))[0])
        if f is None:
            return None
        for c in out:
            out[c] += int((f.get("channels") or {}).get(str(c), [0])[0])
    return {c: n for c, n in out.items() if n}


def channel_chains(files):
    """{channel id: TChain of its ch<id> tree through the run's ROOT files in file order}: entries count on
    from file to file, as step 1 numbers them (the event pages read the waveforms back the same way)."""
    chains = {}
    for path in files:
        f = open_root(path)
        if f is None:
            sys.exit(f"ERROR: cannot open {path}")
        names = sorted({name for chans in channel_trees(f).values() for name in chans.values()})
        f.Close()
        for name in names:
            chid = int(name[2:])
            if chid not in chains:
                chains[chid] = ROOT.TChain(name)
            chains[chid].Add(path)
    return chains


def locate_raw(path, folder):
    """A run's ROOT file where L0's step 1 read it, or, after the run's files were moved, in the run folder of the
    analysis folder (runNNNNN/root/ for runNNNNN/L0 or runNNNNN_analysis/L0), or beside it; None if not found."""
    if path and os.path.isfile(path):
        return path
    base = os.path.basename(path or "")
    run = run_folder_of(folder) if os.path.isdir(folder) else None
    cands = ([os.path.join(run, "root", base)] if run else []) + \
        [os.path.join(os.path.dirname(folder), "root", base), os.path.join(os.path.dirname(folder), base)]
    for cand in cands:
        if base and os.path.isfile(cand):
            return cand
    return None


# =====================================================================
# analysis files
# =====================================================================

_LEAF = {np.dtype("float64"): "D", np.dtype("float32"): "F", np.dtype("int64"): "L",
         np.dtype("int32"): "I", np.dtype("uint64"): "l", np.dtype("uint32"): "i"}


def write_tree(path, name, columns, update=False):
    """Write {column: numpy array} as TTree `name` (RECREATE, or UPDATE to add a tree)."""
    columns = {k: np.ascontiguousarray(v) for k, v in columns.items()}
    for k, v in columns.items():
        if v.dtype not in _LEAF:
            raise TypeError(f"column {k}: dtype {v.dtype} cannot be written (use float64/32, int64/32)")
    n = len(next(iter(columns.values())))
    if n:
        opts = ROOT.RDF.RSnapshotOptions()
        opts.fMode = "UPDATE" if update else "RECREATE"
        ROOT.RDF.FromNumpy(columns).Snapshot(name, path, list(columns), opts)
        return
    # RDF cannot take empty arrays: write the empty tree by hand
    f = ROOT.TFile(path, "UPDATE" if update else "RECREATE")
    tree = ROOT.TTree(name, name)
    buffers = []
    for k, v in columns.items():
        buf = np.zeros(1, dtype=v.dtype)
        buffers.append(buf)
        tree.Branch(k, buf, f"{k}/{_LEAF[v.dtype]}")
    tree.Write()
    f.Close()


def read_tree(path, name, columns=None):
    """{column: numpy array} of TTree `name` (all columns, or the listed ones)."""
    df = ROOT.RDataFrame(name, path)
    data = df.AsNumpy(columns) if columns else df.AsNumpy()
    return {k: np.asarray(v) for k, v in data.items()}


def write_info(path, info):
    """Store a JSON record as the TNamed 'info' in a ROOT file (UPDATE)."""
    f = ROOT.TFile(path, "UPDATE")
    ROOT.TNamed("info", json.dumps(info, default=_json_default)).Write("info", ROOT.TObject.kOverwrite)
    f.Close()


def read_info(path):
    f = open_root(path)
    if f is None:
        sys.exit(f"ERROR: cannot open {path}")
    obj = f.Get("info")
    if obj:
        ROOT.SetOwnership(obj, True)      # read from the file, owned by no one: Python deletes it (no leak per call)
    info = json.loads(obj.GetTitle()) if obj else {}
    f.Close()
    return info


def _json_default(value):
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (datetime.date, datetime.datetime)):
        return value.isoformat()
    raise TypeError(f"not JSON serialisable: {type(value)}")


def write_json(path, data):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, default=_json_default)
        f.write("\n")


def read_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def need_file(folder, name, made_by):
    """Path of an analysis file in `folder`; stop with a hint if it is missing."""
    path = os.path.join(folder, name)
    if not os.path.isfile(path):
        sys.exit(f"ERROR: no {name} in {folder}; run {made_by} first")
    return path


def calibration_of(l1, info1=None):
    """The calibration.json an L1 folder used: the one its l1.root names (where it lies now: current_path, since
    results and run folders moved), else the folder's own calibration.json."""
    if info1 is None:
        info1 = read_info(need_file(l1, L1_FILE, "../../L1/run_l1.py"))
    path = current_path(info1.get("calibration"))
    if path and os.path.isfile(path):
        return path
    return need_file(l1, CALIB_FILE, "../../L1/run_l1.py")


def now_text():
    return datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def stamp(step):
    return {"step": step, "version": VERSION, "created": now_text()}


def memory_peak_reset():
    """Start a new count of this process's peak memory (Linux: /proc/self/clear_refs 5); quiet if not possible."""
    try:
        with open("/proc/self/clear_refs", "w") as f:
            f.write("5")
    except OSError:
        pass


def memory_peak_gib():
    """This process's peak resident memory since the last memory_peak_reset, in GiB (Linux VmHWM), or nan."""
    try:
        with open("/proc/self/status") as f:
            for line in f:
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) / 1048576.0
    except OSError:
        pass
    return float("nan")


def short_run(name):
    """run00056 for run00056_file0000_20261112_221007; run00073-00076 for a combined name (run00073-00076 (4 runs))."""
    m = re.match(r"run\d+(?:-\d+)?", name)
    return m.group(0) if m else name


def ask_data_file(given):
    """The run from the command line, or asked on the terminal: its folder or any of its ROOT files."""
    def existing(text):
        path = os.path.abspath(os.path.expanduser(text))
        if not os.path.exists(path):
            raise ValueError(f"no such file or folder: {path}")
        return path

    if given:
        path = os.path.realpath(os.path.expanduser(given))
        if not os.path.exists(path):
            sys.exit(f"ERROR: no such file or folder: {path}")
        return path
    enable_path_completion()
    return os.path.realpath(ask("The run: its folder or a ROOT file of it", convert=existing))


def ask_out_folder(given, default):
    """Output folder from --out, or asked (Enter keeps the default next to the data)."""
    if given:
        path = os.path.abspath(os.path.expanduser(given))
        make_output_folder(path)
        return path
    enable_path_completion()
    return ask("Output folder", default=default, convert=output_folder)


def ask_analysis_folder(given, needed, made_by):
    """Folder with the outputs of the earlier steps, from the command line or asked."""
    def check(text):
        path = os.path.abspath(os.path.expanduser(text))
        if not os.path.isfile(os.path.join(path, needed)):
            raise ValueError(f"no {needed} in {path} (made by {made_by})")
        return path
    if given:
        try:
            return check(given)
        except ValueError as err:
            sys.exit(f"ERROR: {err}")
    enable_path_completion()
    return ask(f"Analysis folder (with {needed})", convert=check)


# ---- several runs at a time (--multi) ----
DATA_ROOT = os.environ.get("DAQYY_DATA", "/data/data/jiancheng/DAQ_yy_data")    # where the run folders runNNNNN are
RUNS_LIST = "runs.txt"               # the runs of a combined folder, one path per line
COMBINED_ENV = "DAQYY_COMBINED"      # set by combine_run_analysis.sh: its combined folder (with --add: any name)
RUN_DIR =re.compile(r"^run(\d+)(?:_.*)?$")
MULTI_HELP = ("several runs as one dataset: run numbers (73 74), ranges (73-76), comma lists (73,75-76) or paths; "
              "without any, the runs found are listed and asked for")


def keep_full_runs():
    """The source and special runs that stay whole (setups/keep_full_runs.txt; the user, 2026-12-17): never reduced,
    their full ROOT and .dat files kept. Exits if the list cannot be read (the protection must not vanish unseen)."""
    try:
        with open(KEEP_FULL_FILE, encoding="utf-8") as f:
            return {int(line.split("#")[0].split()[0]) for line in f if line.split("#")[0].strip()}
    except (OSError, ValueError) as err:
        sys.exit(f"ERROR: cannot read the runs to keep whole ({KEEP_FULL_FILE}): {err}")


def run_number(path):
    """The run number of a run folder (run00073, run00068_20261119_175732) or of a file of a run, else None."""
    base = os.path.basename(os.path.normpath(path))
    m = RUN_DIR.match(base)
    if m and os.path.isdir(path):
        return int(m.group(1))
    key = run_key(base)
    return int(key[0][3:]) if key else None


def run_folders(root=None):
    """{run number: [run folders]} in root (default DATA_ROOT) and its raw/ subfolder: runNNNNN or
    runNNNNN_<suffix>, with root/ or dat/ inside."""
    root = root or DATA_ROOT
    out = {}
    for where in (root, os.path.join(root, "raw")):
        try:
            names = sorted(os.listdir(where))
        except OSError:
            continue
        for name in names:
            p = os.path.join(where, name)
            m = RUN_DIR.match(name)
            if m and os.path.isdir(p) and any(os.path.isdir(os.path.join(p, s)) for s in ("root", "dat")):
                out.setdefault(int(m.group(1)), []).append(p)
    return out


def max_parallel():
    """90 % of the physical cores, at least 1 (the server's rule: other users keep their share)."""
    import subprocess
    try:
        text = subprocess.run(["lscpu", "-p=Core,Socket"], capture_output=True, text=True, check=True).stdout
        cores = len({line for line in text.splitlines() if line and not line.startswith("#")})
    except (OSError, subprocess.CalledProcessError):
        cores = os.cpu_count() or 1
    return max(1, cores * 9 // 10)


def memory_available_gib():
    """Memory the system can still give (MemAvailable, GiB), or inf if unknown."""
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) / 1048576.0
    except OSError:
        pass
    return float("inf")


def level_of(run, level):
    """The <level> folder (L0, L1 or L2) of a run, given as its run folder, a file of it or one of its level
    folders (runNNNNN/L0, runNNNNN_analysis/L1, ...); it need not exist yet."""
    p = os.path.realpath(os.path.expanduser(run))
    folder = run_folder_of(p) if os.path.isdir(p) else None
    if folder:
        return level_dir(folder, level)
    m = re.match(r"^(.+)_(L[0-3])$", os.path.basename(p))
    if os.path.isdir(p) and m:                         # flat layout: <run name>_L0 next to the files
        return os.path.join(os.path.dirname(p), f"{m.group(1)}_{level}")
    if os.path.isdir(p) and os.path.isfile(os.path.join(p, L0_FILE)):   # an L0 folder of another name (--out)
        return p if level == "L0" else os.path.normpath(p) + "_" + level
    rf = run_files(p)
    return level_dir(rf.folder, level) if rf.layout == "run folder" else os.path.join(rf.folder, f"{rf.name}_{level}")


def l0_of(run):
    """The L0 folder of a run (see level_of)."""
    return level_of(run, "L0")


def l1_of(run):
    """The L1 folder of a run (see level_of)."""
    return level_of(run, "L1")


def done(run, level):
    """Has the run its results of this level (L0: l0.root, L1: l1.root)?"""
    return os.path.isfile(os.path.join(level_of(run, level), LEVEL_FILE[level]))


def run_line(folder):
    """One line about a run folder for the --multi list: ROOT files, size, planned length, L0 done or not."""
    roots = sorted(glob.glob(os.path.join(folder, "root", "run*.root")))
    size = sum(os.path.getsize(f) for f in roots) / 2 ** 30
    confs = sorted(glob.glob(os.path.join(folder, "dat", "*.conf"))) or sorted(glob.glob(os.path.join(folder, "*.conf")))
    planned = ""
    if confs:
        try:
            secs = RunConf(confs[0]).daqruntime
            planned = f", planned {secs / 3600:.2g} h" if secs else ""
        except OSError:
            pass
    state = ", ".join(f"{lv} {'done' if done(folder, lv) else '-'}" for lv in ("L0", "L1"))
    return f"{os.path.basename(folder):26s} {len(roots)} ROOT file{'s' if len(roots) != 1 else ' '} " \
           f"{size:5.1f} GiB{planned:14s}  {state}"


def parse_runs(tokens, root=None):
    """Runs from --multi's words: numbers (73), ranges (73-76: numbers without a run are skipped), comma lists
    (73,75-76) or paths (a run folder, a folder inside it such as muon/, a file of the run). In run order, each
    once. Raises ValueError with a message."""
    root = root or DATA_ROOT
    found = run_folders(root)
    out = []
    for tok in tokens:
        for part in str(tok).split(","):
            part = part.strip()
            if not part:
                continue
            if re.fullmatch(r"\d+(-\d+)?", part):
                a, _, b = part.partition("-")
                for n in range(int(a), int(b or a) + 1):
                    folders = found.get(n, [])
                    if len(folders) > 1:
                        raise ValueError(f"run {n} has {len(folders)} folders ("
                                         + ", ".join(os.path.basename(f) for f in folders) + "): give one as a path")
                    if folders:
                        out.append(folders[0])
                    elif not b:
                        raise ValueError(f"no run {n} in {root}")
                continue
            p = os.path.realpath(os.path.expanduser(part))
            if not os.path.exists(p):
                raise ValueError(f"no such run, file or folder: {part}")
            if os.path.isdir(p):
                p = run_folder_of(p) or p                  # L0/, L1/, L2/<analysis>, runNNNNN_analysis/... of a run
            out.append(p)
    runs = list(dict.fromkeys(out))
    if not runs:
        raise ValueError("no run chosen")
    return sorted(runs, key=lambda p: (run_number(p) if run_number(p) is not None else 10 ** 9, p))


def select_runs(tokens, root=None, need=None):
    """The runs of --multi: from its words (parse_runs) or, without any, from the list of the runs in root (default
    DATA_ROOT), asked on the terminal. need = "L0" or "L1": every run must have that level's results."""
    root = root or DATA_ROOT
    if tokens:
        try:
            runs = parse_runs(tokens, root)
        except ValueError as err:
            sys.exit(f"ERROR: {err}")
    else:
        found = run_folders(root)
        if not found:
            sys.exit(f"ERROR: no run folders in {root}: give the runs after --multi (numbers or paths)")
        print(f"Runs in {root}:")
        for n in sorted(found):
            for f in found[n]:
                print("  " + run_line(f))
        enable_path_completion()
        runs = ask("Runs (numbers like 73-76,78 or paths, separated by spaces)",
                   convert=lambda text: parse_runs(text.split(), root))
    if need:
        missing = [r for r in runs if not done(r, need)]
        if missing:
            script = {"L0": "L0/run_l0.py", "L1": "L1/run_l1.py"}[need]
            sys.exit(f"ERROR: no {need} results yet for " + ", ".join(os.path.basename(r) for r in missing)
                     + f": run DAQ_YY/{script} --multi " + " ".join(str(run_number(r) or r) for r in missing) + " first")
    print(f"{len(runs)} run{'s' if len(runs) > 1 else ''}: " + ", ".join(os.path.basename(r) for r in runs))
    return runs


def combined_out(runs, kind, given=None):
    """Output folder of an analysis of several runs: given (--out), else <data root>/combined/<name>/<kind> (kind:
    L1 for the run-by-run table of the L1 constants, L2/<analysis> for the L2 analyses),
    name = runAAAAA-BBBBB (first and last run; _<n>runs added when not every run in between is in). Created, with
    runs.txt (the runs, one per line) in <name>/ (in the given folder itself with --out); a folder made for other
    runs stops with an error. With $DAQYY_COMBINED (set by combine_run_analysis.sh): <that folder>/<kind>, its
    runs.txt beside <kind> (with --add the script writes it first). runs.txt is written only when it changes, so
    its time is when the runs last changed."""
    combined = os.environ.get(COMBINED_ENV)
    if given:
        out = os.path.realpath(os.path.expanduser(given))
        listing = os.path.join(out, RUNS_LIST)
    elif combined:
        out = os.path.join(os.path.realpath(combined), kind)
        listing = os.path.join(os.path.realpath(combined), RUNS_LIST)
    else:
        nums = [run_number(r) for r in runs]
        if None in nums:
            sys.exit("ERROR: a run without a run number (runNNNNN): give the output folder with --out")
        first, last = min(nums), max(nums)
        name = f"run{first:05d}-{last:05d}" + ("" if len(set(nums)) == last - first + 1 else f"_{len(nums)}runs")
        p = os.path.realpath(runs[0])
        root = os.path.dirname(p) if os.path.isdir(p) else os.path.dirname(os.path.dirname(p))
        if os.path.basename(root) == "raw":                # runs in <data>/raw: combined/ beside raw/
            root = os.path.dirname(root)
        out = os.path.join(root, COMBINED_DIR, name, kind)
        listing = os.path.join(root, COMBINED_DIR, name, RUNS_LIST)
    text = "".join(os.path.realpath(r) + "\n" for r in runs)
    old = None
    if os.path.isfile(listing):              # the same runs, wherever they lie now (folders moved into raw/)
        with open(listing, encoding="utf-8") as f:
            old = f.read()
        before = [os.path.realpath(current_path(line.strip())) for line in old.splitlines() if line.strip()]
        if before != [os.path.realpath(r) for r in runs]:
            sys.exit(f"ERROR: {os.path.dirname(listing)} was made for other runs (see {RUNS_LIST}): "
                     "choose the folder with --out")
    make_output_folder(out)
    if old != text:                          # new, or the runs' folders moved
        with open(listing, "w", encoding="utf-8") as f:
            f.write(text)
    return out


def combined_name(runs):
    """runAAAAA-BBBBB (n runs) for a list of runs, for titles and footers."""
    nums = sorted(n for n in (run_number(r) for r in runs) if n is not None)
    if not nums:
        return f"{len(runs)} runs"
    return (f"run{nums[0]:05d}-{nums[-1]:05d}" if len(nums) > 1 else f"run{nums[0]:05d}") + \
        f" ({len(runs)} run{'s' if len(runs) > 1 else ''})"


def run_ranges(runs, max_parts=6):
    """Runs (names such as run00134, folders or numbers) as short text for titles: '134–181, 184, 185, 188'. Three or
    more runs in a row become one range; with more than max_parts pieces (None: no limit, for summaries) only
    'first–last, with gaps'. A title that lists every run grows with the runs (2026-12-16: 80 runs made a 5570 px plot)."""
    def num(r):
        if isinstance(r, (int, np.integer)):
            return int(r)
        m = re.match(r"run(\d+)", os.path.basename(os.path.normpath(str(r))))
        return int(m.group(1)) if m else None
    nums = sorted({num(r) for r in runs} - {None})
    if not nums:
        return ", ".join(str(r) for r in runs)
    parts, start = [], nums[0]
    for a, b in zip(nums, nums[1:] + [None]):
        if b == a + 1:
            continue
        parts += [f"{start}–{a}"] if a - start >= 2 else [str(n) for n in range(start, a + 1)]
        start = b
    if max_parts is not None and len(parts) > max_parts:
        return f"{nums[0]}–{nums[-1]}, with gaps"
    return ", ".join(parts)


def setup_of(folder, explicit=None):
    """The setup a run was analysed with: the one recorded in the info of the folder's analysis file (l0.root,
    l1.root, tracks.root, L0's work/pulses.root, or L2 muons' track_sums.npz), or the given one. A recorded file that is gone (e.g. the setups
    folder moved) is taken by its name from ../setups."""
    if explicit:
        return load_setup(os.path.abspath(os.path.expanduser(explicit)))
    sums = os.path.join(folder, "track_sums.npz")          # L2 muons of several runs (no tracks.root)
    for name in (L0_FILE, L1_FILE, TRACKS_FILE, os.path.join(WORK_DIR, PULSES_FILE), PULSES_FILE):
        if os.path.isfile(os.path.join(folder, name)):
            rec = read_info(os.path.join(folder, name)).get("setup", {})
            if rec:                     # (a file of a killed step, written before its info, names none: the next)
                break
    else:
        if not os.path.isfile(sums):
            sys.exit(f"ERROR: no analysis file in {folder} names its setup; give one with --setup")
        with np.load(sums, allow_pickle=False) as z:
            rec = json.loads(str(z["info"])).get("setup", {})
    path = rec.get("path")
    if not path or not os.path.isfile(path):
        by_name = os.path.join(SETUPS, f"{rec.get('name')}.toml")
        if not rec.get("name") or not os.path.isfile(by_name):
            sys.exit(f"ERROR: the setup file recorded in {folder} ({path}) is gone; give one with --setup")
        path = by_name
    return load_setup(path)


def flag_text(flags, table=PULSE_FLAGS):
    names = [name for bit, name, _ in table if flags & bit]
    return "+".join(names) if names else "ok"


# =====================================================================
# fits
# =====================================================================

def numerical_errors(nll, p, scale):
    """Errors and covariance from the numerical Hessian of a negative log-likelihood."""
    p = np.asarray(p, dtype=np.float64)
    n = len(p)
    h = np.asarray(scale, dtype=np.float64) * 1e-3 + 1e-9
    hess = np.zeros((n, n))
    f0 = nll(p)
    for i in range(n):
        for j in range(i, n):
            if i == j:
                pp, pm = p.copy(), p.copy()
                pp[i] += h[i]
                pm[i] -= h[i]
                hess[i, i] = (nll(pp) - 2 * f0 + nll(pm)) / h[i] ** 2
            else:
                ppp, ppm, pmp, pmm = p.copy(), p.copy(), p.copy(), p.copy()
                ppp[i] += h[i]; ppp[j] += h[j]
                ppm[i] += h[i]; ppm[j] -= h[j]
                pmp[i] -= h[i]; pmp[j] += h[j]
                pmm[i] -= h[i]; pmm[j] -= h[j]
                hess[i, j] = hess[j, i] = (nll(ppp) - nll(ppm) - nll(pmp) + nll(pmm)) / (4 * h[i] * h[j])
    try:
        cov = np.linalg.inv(hess)
        err = np.sqrt(np.where(np.diag(cov) > 0, np.diag(cov), np.nan))
    except np.linalg.LinAlgError:
        cov = np.full((n, n), np.nan)
        err = np.full(n, np.nan)
    return err, cov


def _phi(z):
    return np.exp(-0.5 * z * z) / math.sqrt(2 * math.pi)


def _Phi(z):
    from scipy.special import ndtr
    return ndtr(z)


def box_pdf(t, lo, hi, sigma, bkg, r0, r1):
    """Uniform distribution lo..hi smeared by a Gaussian of sigma, plus a flat fraction
    bkg, normalised on r0..r1 (the distribution of tA - tB along a paddle)."""
    def G(x, m):
        z = (x - m) / sigma
        return (x - m) * _Phi(z) + sigma * _phi(z)
    box = (_Phi((t - lo) / sigma) - _Phi((t - hi) / sigma)) / (hi - lo)
    norm = (G(r1, lo) - G(r0, lo) - G(r1, hi) + G(r0, hi)) / (hi - lo)
    return (1 - bkg) * box / max(norm, 1e-12) + bkg / (r1 - r0)


def box_fit(t, r0, r1, half_width=None):
    """Unbinned fit of box_pdf to t in r0..r1. Free: the box's ends lo, hi, the
    resolution sigma and the background fraction; with half_width given the box
    is centre +- half_width and only centre, sigma and background are free.
    Returns dict (lo, hi, sigma, bkg, err, cov, n, nll) or None."""
    from scipy.optimize import minimize
    t = np.asarray(t, dtype=np.float64)
    t = t[(t >= r0) & (t <= r1)]
    if len(t) < 10:
        return None

    def nll4(p):
        lo, hi, sigma, bkg = p
        if not (r0 <= lo < hi <= r1) or not 0.02 <= sigma <= 0.5 * (r1 - r0) or not 0 <= bkg < 0.9:
            return 1e30
        return -np.sum(np.log(np.maximum(box_pdf(t, lo, hi, sigma, bkg, r0, r1), 1e-300)))

    if half_width is None:
        nll = nll4
        p0 = [np.percentile(t, 4), np.percentile(t, 96), 0.4, 0.02]
        starts = (p0, [p0[0] + 0.3, p0[1] - 0.3, 0.6, 0.05], [p0[0] - 0.3, p0[1] + 0.3, 0.25, 0.01])
        scale = [1, 1, 0.3, 0.05]
    else:
        def nll(p):
            return nll4([p[0] - half_width, p[0] + half_width, p[1], p[2]])
        m = float(np.median(t))
        starts = ([m, 0.4, 0.02], [m, 0.8, 0.05], [m, 0.2, 0.01])
        scale = [0.3, 0.3, 0.05]
    best = None
    for start in starts:
        res = minimize(nll, start, method="Nelder-Mead",
                       options={"xatol": 1e-5, "fatol": 1e-7, "maxiter": 20000, "maxfev": 20000})
        if best is None or res.fun < best.fun:
            best = res
    if best.fun >= 1e29:
        return None
    err, cov = numerical_errors(nll, best.x, scale)
    if half_width is None:
        lo, hi, sigma, bkg = best.x
    else:
        centre, sigma, bkg = best.x
        lo, hi = centre - half_width, centre + half_width
        # in the lo, hi, sigma, bkg order of the free fit (lo and hi move together)
        c = cov
        cov = np.array([[c[0, 0], c[0, 0], c[0, 1], c[0, 2]], [c[0, 0], c[0, 0], c[0, 1], c[0, 2]],
                        [c[1, 0], c[1, 0], c[1, 1], c[1, 2]], [c[2, 0], c[2, 0], c[2, 1], c[2, 2]]])
        err = np.array([err[0], err[0], err[1], err[2]])
    return {"lo": lo, "hi": hi, "sigma": sigma, "bkg": bkg, "err": err, "cov": cov, "n": len(t),
            "nll": best.fun, "range": (r0, r1)}


def shared_speed_fit(samples, v_range=(6.0, 30.0)):
    """One signal speed for several paddles: samples = [(tdiff array, length, r0, r1)].
    Each paddle's box is offset +- length / v; for every v the paddles' offsets,
    resolutions and backgrounds are fitted, and v minimises the summed -log L
    (a profile likelihood). Returns dict (v, err, nll, per-paddle fits) or None."""
    from scipy.optimize import minimize_scalar

    def total(v):
        s = 0.0
        for t, length, r0, r1 in samples:
            f = box_fit(t, r0, r1, half_width=length / v)
            if f is None:
                return 1e30
            s += f["nll"]
        return s

    vs = np.linspace(v_range[0], v_range[1], 25)
    scan = np.array([total(v) for v in vs])
    k = int(np.argmin(scan))
    lo, hi = vs[max(k - 1, 0)], vs[min(k + 1, len(vs) - 1)]
    res = minimize_scalar(total, bounds=(lo, hi), method="bounded", options={"xatol": 1e-3})
    v = float(res.x)
    f0 = total(v)

    def crossing(direction):
        from scipy.optimize import brentq
        target = f0 + 0.5
        step, x = 0.05 * v, v
        for _ in range(60):
            x2 = x + direction * step
            if not v_range[0] * 0.5 <= x2 <= v_range[1] * 1.5:
                return float("nan")
            if total(x2) >= target:
                return brentq(lambda y: total(y) - target, min(x, x2), max(x, x2), xtol=1e-3)
            x = x2
        return float("nan")

    up, down = crossing(+1), crossing(-1)
    err = 0.5 * (up - down) if np.isfinite(up) and np.isfinite(down) else float("nan")
    fits = [box_fit(t, r0, r1, half_width=length / v) for t, length, r0, r1 in samples]
    return {"v": v, "err": err, "err_up": up - v, "err_down": v - down, "nll": f0, "fits": fits,
            "scan_v": vs, "scan_nll": scan}


def moyal_pdf(x, mpv, width):
    z = (np.asarray(x, dtype=np.float64) - mpv) / width
    return np.exp(-0.5 * (z + np.exp(-z))) / (width * math.sqrt(2 * math.pi))


def moyal_cdf(x, mpv, width):
    from scipy.special import erfc
    z = (np.asarray(x, dtype=np.float64) - mpv) / width
    return erfc(np.exp(-0.5 * z) / math.sqrt(2))


def mode_estimate(x):
    """Most frequent value: peak of a smoothed histogram in log(x)."""
    x = np.asarray(x, dtype=np.float64)
    x = x[x > 0]
    if len(x) < 5:
        return float(np.median(x)) if len(x) else float("nan")
    lx = np.log(x)
    bins = max(10, min(60, int(len(x) / 6)))
    counts, edges = np.histogram(lx, bins=bins, range=(np.percentile(lx, 1), np.percentile(lx, 99)))
    smooth = np.convolve(counts, [1, 2, 3, 2, 1], mode="same")
    k = int(np.argmax(smooth))
    return float(np.exp(0.5 * (edges[k] + edges[k + 1])))


def moyal_fit(x, lo=None, hi=None):
    """Unbinned fit of a Moyal distribution (a close approximation of the Landau
    shape of energy loss) to x in lo..hi, normalised on that range. MPV = the peak."""
    from scipy.optimize import minimize
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x) & (x > 0)]
    if len(x) < 20:
        return None
    mode = mode_estimate(x)
    lo = 0.75 * mode if lo is None else lo
    hi = np.percentile(x, 98) if hi is None else hi
    sel = x[(x >= lo) & (x <= hi)]
    if len(sel) < 15 or hi <= lo:
        return None

    def nll(p):
        mpv, width = p
        if width <= 0.005 * mode or not lo - 0.5 * mode < mpv < hi:
            return 1e30
        norm = moyal_cdf(hi, mpv, width) - moyal_cdf(lo, mpv, width)
        if norm <= 1e-12:
            return 1e30
        return -np.sum(np.log(np.maximum(moyal_pdf(sel, mpv, width) / norm, 1e-300)))

    res = minimize(nll, [mode, 0.12 * mode], method="Nelder-Mead",
                   options={"xatol": 1e-4, "fatol": 1e-7, "maxiter": 10000})
    if res.fun >= 1e29:
        return None
    err, _ = numerical_errors(nll, res.x, [0.05 * mode, 0.02 * mode])
    return {"mpv": res.x[0], "width": res.x[1], "mpv_err": err[0], "width_err": err[1],
            "n": len(sel), "n_all": len(x), "range": (lo, hi), "mode": mode}


# ---- Landau x Gauss: the energy a muon leaves in a thin layer, seen with a resolution (2026-12-14) ----

LANDAU_PEAK = -0.22278298       # where the standard Landau density (location 0, scale 1) is largest
LANGAUS_FLOOR = 1e-6            # langaus_density: share of a uniform floor on lo .. hi (keeps the likelihood smooth)
_LANDAU = None


def landau_standard(lam):
    """The standard Landau density phi(lambda) (ROOT::Math::landau_pdf, tabulated once in steps of 0.01 from -8 to
    400 by a small compiled loop; 0 below -8, its 1 / lambda^2 tail above 400)."""
    global _LANDAU
    if _LANDAU is None:
        if not hasattr(ROOT, "daqyy_landau_fill"):
            ROOT.gInterpreter.Declare(
                '#include "Math/PdfFuncMathCore.h"\n'
                "void daqyy_landau_fill(const double* x, double* y, int n) "
                "{ for (int i = 0; i < n; ++i) y[i] = ROOT::Math::landau_pdf(x[i]); }")
        grid = np.arange(-8.0, 400.0 + 0.005, 0.01)
        out = np.empty_like(grid)
        ROOT.daqyy_landau_fill(grid, out, len(grid))
        _LANDAU = (grid, out)
    grid, out = _LANDAU
    lam = np.asarray(lam, dtype=np.float64)
    tail = out[-1] * (grid[-1] / np.maximum(lam, grid[-1])) ** 2
    return np.where(lam > grid[-1], tail, np.interp(lam, grid, out, left=0.0))


def langaus_density(lo, hi, mpv, xi, sigma):
    """A Landau (most probable value mpv, width xi) convolved with a Gaussian (sigma), normalised to 1 on lo .. hi:
    (grid, density) on a fixed grid over lo .. hi and half the range beyond each end (fixed for given lo, hi, so a
    likelihood built on it changes smoothly with the parameters)."""
    from scipy.signal import fftconvolve
    step = (hi - lo) / 4000.0
    u = lo + step * np.arange(-2000, 6001)
    f = landau_standard((u - mpv) / xi + LANDAU_PEAK) / xi
    sigma = abs(sigma)
    if sigma > 2.0 * step:
        k = step * np.arange(-math.ceil(6.0 * sigma / step), math.ceil(6.0 * sigma / step) + 1)
        g = np.exp(-0.5 * (k / sigma) ** 2)
        f = np.maximum(fftconvolve(f, g / g.sum(), mode="same"), 0.0)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * step)])
    norm = np.interp(hi, u, cdf) - np.interp(lo, u, cdf)
    if not norm > 0:
        return u, np.full_like(f, np.nan)
    # plus a uniform share of LANGAUS_FLOOR: far in the tails the density is below double precision and the FFT
    # leaves round-off there, so the likelihood would jump (and trap the fit) without it; too small to show
    return u, (1.0 - LANGAUS_FLOOR) * f / norm + LANGAUS_FLOOR / (hi - lo)


def langaus_fit(x, lo=None, hi=None):
    """Unbinned maximum-likelihood fit of a Landau convolved with a Gaussian ('langaus') to the values x in lo .. hi
    (default 0.5 to 2 x their most frequent value: the muon peak, without the low values of tracks that clip the
    layer and below where saturation thins the high tail), normalised on that range. Returns the Landau's most
    probable value (mpv) and width (xi), the Gaussian's sigma (the resolution, with the spread of the paths), each
    with its error from the likelihood's curvature, 'peak', where the fitted curve is highest, and 'limits', the
    parameters that ended at a limit of the fit (xi at 0.002 x the most frequent value, sigma at 0.3 x the range;
    sigma at 0): those have no error, the others' errors are with them held there."""
    from scipy.optimize import minimize
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x) & (x > 0)]
    if len(x) < 20:
        return None
    mode = mode_estimate(x)
    lo = 0.5 * mode if lo is None else lo
    hi = 2.0 * mode if hi is None else hi
    sel = x[(x >= lo) & (x <= hi)]
    if len(sel) < 15 or hi <= lo:
        return None

    def nll(p):
        mpv, xi, sigma = p
        if xi <= 0.002 * mode or sigma < 0 or sigma > 0.3 * (hi - lo) or not lo < mpv < hi:
            return 1e30
        u, f = langaus_density(lo, hi, mpv, xi, sigma)
        return -np.sum(np.log(np.maximum(np.interp(sel, u, f), 1e-300)))

    best = None
    for s0 in (0.02, 0.06):     # two starts for the Gaussian's share of the width
        res = minimize(nll, [mode, 0.05 * mode, s0 * mode], method="Nelder-Mead",
                       options={"xatol": 1e-6 * mode, "fatol": 1e-6, "maxiter": 20000})
        if best is None or res.fun < best.fun:
            best = res
    if best.fun >= 1e29:
        return None
    scale = np.array([0.02, 0.01, 0.01]) * mode
    err, _ = numerical_errors(nll, best.x, scale)
    if not np.isfinite(err[0]):     # sigma at 0 (the Landau's width takes it all): errors with sigma held there
        err2, _ = numerical_errors(lambda p: nll([p[0], p[1], best.x[2]]), best.x[:2], scale[:2])
        err = [err2[0], err2[1], float("nan")]
    err, limits = list(err), []
    for i, name in ((1, "xi"), (2, "sigma")):    # at a limit of the fit: no error of its own (the others' errors
        for sign in (-1.0, 1.0):                 # are those with it held there)
            p = best.x.copy()
            p[i] += sign * (scale[i] * 1e-3 + 1e-9)          # numerical_errors' step
            if nll(p) >= 1e29:
                err[i] = float("nan")
                limits.append(f"{name} {'lower' if sign < 0 else 'upper'}")
    u, f = langaus_density(lo, hi, *best.x)
    inside = (u >= lo) & (u <= hi)
    return {"mpv": float(best.x[0]), "xi": float(best.x[1]), "sigma": abs(float(best.x[2])),
            "mpv_err": float(err[0]), "xi_err": float(err[1]), "sigma_err": float(err[2]),
            "peak": float(u[inside][np.argmax(f[inside])]), "n": len(sel), "n_all": len(x), "range": (lo, hi),
            "mode": mode, "nll": float(best.fun), "limits": limits}


def expected_position(u_measured, half_length, sigma):
    """Mean true position along a paddle given the measured one, for muons spread
    evenly over -half_length..+half_length and a Gaussian resolution sigma: the mean
    of N(u_measured, sigma) cut to the paddle. Fitting against it instead of the
    measured u keeps a straight-line slope unbiased ("regression calibration")."""
    from scipy.special import ndtr
    um = np.asarray(u_measured, dtype=np.float64)
    if not sigma or sigma <= 0:
        return np.clip(um, -half_length, half_length)
    a = (-half_length - um) / sigma
    b = (half_length - um) / sigma
    return um + sigma * (_phi(a) - _phi(b)) / np.maximum(ndtr(b) - ndtr(a), 1e-12)


def position_in_paddle(u_measured, half_length, sigma):
    """Best estimate of where along a paddle a muon crossed, knowing it crossed inside.

    The measured position (from tA - tB) scatters around the true one with the
    resolution sigma, so near an end it often lies beyond the paddle (about
    2 sigma / (sqrt(2 pi) L) of all hits for muons spread evenly). Combining the
    measurement with "the muon was inside -L/2..L/2" gives a Gaussian cut to the
    paddle: its mean is the estimate (always inside) and its spread the error
    (smaller near the ends). Returns (mean, sigma) arrays."""
    from scipy.stats import truncnorm
    um = np.asarray(u_measured, dtype=np.float64)
    if not sigma or sigma <= 0:
        return np.clip(um, -half_length, half_length), np.zeros_like(um)
    a = (-half_length - um) / sigma
    b = (half_length - um) / sigma
    mean, var = truncnorm.stats(a, b, loc=um, scale=sigma, moments="mv")
    mean = np.clip(np.nan_to_num(np.asarray(mean, dtype=np.float64), nan=0.0), -half_length, half_length)
    std = np.sqrt(np.clip(np.nan_to_num(np.asarray(var, dtype=np.float64), nan=0.0), 1e-6, None))
    return mean, std


def track_point(u_measured, paddle, sigma, setup):
    """Position along a paddle that a track goes through, and its error, as the setup's [tracks] points
    says: "measured" = the measured position itself with the resolution sigma (default), "inside" = the
    best estimate inside the paddle (position_in_paddle). Returns (u, error) arrays."""
    um = np.asarray(u_measured, dtype=np.float64)
    if setup.tracks["points"] == "inside":
        return position_in_paddle(um, 0.5 * paddle.length, sigma)
    return um, np.full_like(um, float(sigma or 0.0))


def robust_line(x, y, rounds=5, clip=3.0):
    """Straight line y = a + b x by least squares, dropping points beyond clip x rms
    in each round. Returns dict or None."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    keep = np.isfinite(x) & np.isfinite(y)
    if keep.sum() < 5:
        return None
    for _ in range(rounds):
        xs, ys = x[keep], y[keep]
        A = np.vstack([np.ones_like(xs), xs]).T
        coef, *_ = np.linalg.lstsq(A, ys, rcond=None)
        resid = y - (coef[0] + coef[1] * x)
        rms = np.sqrt(np.mean(resid[keep] ** 2))
        new = np.isfinite(x) & np.isfinite(y) & (np.abs(resid) <= clip * max(rms, 1e-12))
        if new.sum() < 5 or np.array_equal(new, keep):
            break
        keep = new
    xs, ys = x[keep], y[keep]
    n = len(xs)
    resid = ys - (coef[0] + coef[1] * xs)
    s2 = np.sum(resid ** 2) / max(n - 2, 1)
    sxx = np.sum((xs - xs.mean()) ** 2)
    b_err = math.sqrt(s2 / sxx) if sxx > 0 else float("nan")
    a_err = math.sqrt(s2 * (1 / n + xs.mean() ** 2 / sxx)) if sxx > 0 else float("nan")
    return {"a": coef[0], "b": coef[1], "a_err": a_err, "b_err": b_err, "rms": math.sqrt(s2),
            "n": n, "n_all": int(np.isfinite(x).sum()), "keep": keep}


# =====================================================================
# tracks
# =====================================================================

def fit_lines(x, y, z, sx, sy):
    """Straight lines x = ax + bx (z - z0), y = ay + by (z - z0), one per row, through
    the points of the row weighted by 1/sigma^2. NaN entries are skipped. Every row
    needs points at two different z at least. Returns a dict of arrays."""
    x, y, z = (np.asarray(a, dtype=np.float64) for a in (x, y, z))
    use = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    wz = np.where(use, 1.0, 0.0)
    z0 = np.sum(np.where(use, z, 0), axis=1) / np.maximum(wz.sum(axis=1), 1)
    dz = np.where(use, z - z0[:, None], 0.0)
    out = {"z0": z0, "npoints": use.sum(axis=1)}
    chi2 = np.zeros(len(z0))
    for name, v, s in (("x", x, sx), ("y", y, sy)):
        w = np.where(use, 1.0 / np.asarray(s, dtype=np.float64) ** 2, 0.0)
        v0 = np.where(use, v, 0.0)
        S, Sz, Szz = w.sum(1), (w * dz).sum(1), (w * dz * dz).sum(1)
        Sv, Szv = (w * v0).sum(1), (w * dz * v0).sum(1)
        D = S * Szz - Sz * Sz
        with np.errstate(invalid="ignore", divide="ignore"):
            b = (S * Szv - Sz * Sv) / D
            a = (Szz * Sv - Sz * Szv) / D
            var_b = S / D
        chi2 += np.sum(w * (v0 - a[:, None] - b[:, None] * dz) ** 2 * use, axis=1)
        out[f"a{name}"], out[f"b{name}"], out[f"var_b{name}"] = a, b, var_b
    out["chi2"] = chi2
    out["ndf"] = 2 * out["npoints"] - 4
    return out


def direction(bx, by, var_bx=None, var_by=None):
    """Zenith and azimuth (degrees) of the direction the muon came from, for lines
    x = ax + bx z, y = ay + by z (z up). Azimuth 0 = from +x, 90 = from +y.
    With variances: the zenith's error too."""
    bx, by = np.asarray(bx, dtype=np.float64), np.asarray(by, dtype=np.float64)
    r = np.hypot(bx, by)
    theta = np.degrees(np.arctan(r))
    phi = np.degrees(np.arctan2(by, bx)) % 360.0
    if var_bx is None:
        return theta, phi
    with np.errstate(invalid="ignore", divide="ignore"):
        s2 = np.where(r > 1e-9, (bx * bx * var_bx + by * by * var_by) / np.maximum(r * r, 1e-18),
                      0.5 * (var_bx + var_by))
        sigma_theta = np.degrees(np.sqrt(s2) / (1 + r * r))
    return theta, phi, sigma_theta


# plastic scintillator (polyvinyltoluene based), PDG atomic and nuclear properties
PVT = {"density": 1.032, "z_over_a": 0.54141, "i_ev": 64.7,
       "x0": 0.1464, "x1": 2.4855, "c_bar": 3.1997, "a": 0.16101, "k": 3.2393}


def _landau_terms(thickness_cm, beta_gamma, m):
    bg2 = beta_gamma ** 2
    b2 = bg2 / (1 + bg2)
    x = np.asarray(thickness_cm, dtype=np.float64) * m["density"]   # g / cm^2
    xi = 0.5 * 0.307075 * m["z_over_a"] * x / b2                     # MeV
    lx = math.log10(beta_gamma)
    if lx >= m["x1"]:
        delta = 2 * math.log(10) * lx - m["c_bar"]
    elif lx >= m["x0"]:
        delta = 2 * math.log(10) * lx - m["c_bar"] + m["a"] * (m["x1"] - lx) ** m["k"]
    else:
        delta = 0.0
    return xi, b2, bg2, delta


def landau_mpv_mev(thickness_cm, beta_gamma=20.0, m=PVT):
    """Most probable energy loss (MeV) of a minimum-ionising particle crossing a plastic
    slab of this thickness (cm; a number or an array) straight through (PDG review,
    'Passage of particles through matter': Delta_p = xi [ln(2 m c^2 b^2 g^2 / I) +
    ln(xi / I) + j - b^2 - delta], xi = K/2 Z/A x / b^2, j = 0.2). It is lower than the
    mean loss (about 2 MeV/cm), which the long Landau tail pulls up. Cosmic muons (beta
    gamma 10-100) give 0.945-0.964 MeV for 0.6 cm (0.953 at the beta gamma 20 used).
    Used only by the simulation (known values), never on the data."""
    xi, b2, bg2, delta = _landau_terms(thickness_cm, beta_gamma, m)
    i_mev = m["i_ev"] * 1e-6
    out = xi * (math.log(2 * 0.51099895 * bg2 / i_mev) + np.log(xi / i_mev) + 0.2 - b2 - delta)
    return float(out) if np.ndim(out) == 0 else out


def landau_xi_mev(thickness_cm, beta_gamma=20.0, m=PVT):
    """Width parameter xi (MeV) of the Landau energy-loss distribution (FWHM about 4 xi)."""
    xi = _landau_terms(thickness_cm, beta_gamma, m)[0]
    return float(xi) if np.ndim(xi) == 0 else xi


def sample_moyal(rng, loc, scale):
    """Random numbers from a Moyal distribution (close to Landau) with peak loc and width scale."""
    from scipy.special import erfcinv
    loc = np.asarray(loc, dtype=np.float64)
    u = rng.uniform(1e-9, 1 - 1e-9, loc.shape)
    return loc + np.asarray(scale) * (-2.0 * np.log(math.sqrt(2.0) * erfcinv(u)))


def mip_mev(paddle, setup):
    """A vertical muon's most probable energy loss in the paddle (MeV), for the simulation and
    for text on plots only: the data processing never converts ADC to MeV with it."""
    given = float(setup.calibration.get("mip_mev") or 0.0)
    return given if given > 0 else landau_mpv_mev(paddle.thickness)


def position_sigma(calib, paddle, setup):
    """Resolution (cm) of the position along a paddle: (v_eff / 2) x sigma(tA - tB)."""
    pc = (calib or {}).get("paddles", {}).get(paddle.name, {})
    v = pc.get("v_eff_cm_per_ns", setup.calibration["v_eff_cm_per_ns"])
    s = pc.get("tdiff_sigma_ns", setup.calibration["tdiff_sigma_ns"])
    return 0.5 * v * s


# =====================================================================
# toy cosmic-muon simulation
# =====================================================================

def toy_cosmics(setup, calib=None, n_per_layer=None, seed=None):
    """Toy cosmic muons through the setup's paddles, to predict rates and angles.

    For each layer as the highest layer crossed, muons are started on a rectangle
    around that layer's paddles, with I(theta) = I0 cos^n(theta) (through a
    horizontal plane: dN ~ cos^(n+1)(theta) dcos(theta) dphi). Each straight line is
    followed to every paddle's centre plane; a paddle is crossed if the point lies
    inside its outline. Muons that cross a higher layer are left to that layer's
    sample, so none is counted twice. Detection efficiency, the trigger threshold,
    the soft (electron, gamma) component, multiple scattering and the paddles'
    thickness are not simulated.

    Each muon crossing two layers or more is reconstructed as the data are: the
    position along each crossed paddle smeared by its resolution (and then taken
    inside the paddle if the setup's [tracks] points = "inside"), the position
    across it set to the paddle's centre, then the same line fit.

    Returns a dict of arrays (one row per such muon) with 'weight' in Hz per muon.
    """
    flux = setup.flux
    n = int(n_per_layer or flux["toy_muons"])
    rng = np.random.default_rng(flux["seed"] if seed is None else seed)
    power = float(flux["cos_power"])
    i0 = float(flux["vertical_intensity"]) * 1e-4          # per cm^2 s sr
    nl = len(setup.layers)
    rows = []
    for layer in setup.layers:
        if not layer.paddles:
            continue
        x0 = min(p.x - 0.5 * p.size_x for p in layer.paddles)
        x1 = max(p.x + 0.5 * p.size_x for p in layer.paddles)
        y0 = min(p.y - 0.5 * p.size_y for p in layer.paddles)
        y1 = max(p.y + 0.5 * p.size_y for p in layer.paddles)
        area = (x1 - x0) * (y1 - y0)
        weight = i0 * area * 2 * math.pi / (power + 2) / n
        xs = rng.uniform(x0, x1, n)
        ys = rng.uniform(y0, y1, n)
        cos_t = rng.random(n) ** (1.0 / (power + 2))
        tan_t = np.sqrt(1 - cos_t ** 2) / cos_t
        ph = rng.uniform(0, 2 * math.pi, n)
        bx, by = tan_t * np.cos(ph), tan_t * np.sin(ph)
        crossed = np.full((n, nl), -1, dtype=np.int64)
        multi = np.zeros(n, dtype=bool)
        for other in setup.layers:
            for p in other.paddles:
                px = xs + bx * (p.z - layer.z)
                py = ys + by * (p.z - layer.z)
                inside = p.contains(px, py)
                multi |= inside & (crossed[:, other.index] >= 0)
                crossed[:, other.index] = np.where(inside & (crossed[:, other.index] < 0),
                                                   p.index, crossed[:, other.index])
        keep = crossed[:, layer.index] >= 0
        if layer.index > 0:
            keep &= (crossed[:, :layer.index] < 0).all(axis=1)
        keep &= (crossed >= 0).sum(axis=1) >= 2
        idx = np.where(keep)[0]
        if not len(idx):
            continue
        rows.append({"weight": np.full(len(idx), weight), "paddles": crossed[idx], "multi": multi[idx],
                     "x0": xs[idx], "y0": ys[idx], "z0": np.full(len(idx), layer.z),
                     "bx_true": bx[idx], "by_true": by[idx]})
    if not rows:
        return None
    toy = {k: np.concatenate([r[k] for r in rows]) for k in rows[0]}
    m = len(toy["weight"])
    xm = np.full((m, nl), np.nan)
    ym = np.full((m, nl), np.nan)
    zm = np.full((m, nl), np.nan)
    sxm = np.full((m, nl), np.nan)
    sym = np.full((m, nl), np.nan)
    utm = np.full((m, nl), np.nan)                                     # true position along the crossed paddle
    for p in setup.paddles:
        rowsel = toy["paddles"][:, p.layer.index] == p.index
        if not rowsel.any():
            continue
        dz = p.z - toy["z0"][rowsel]
        xt = toy["x0"][rowsel] + toy["bx_true"][rowsel] * dz
        yt = toy["y0"][rowsel] + toy["by_true"][rowsel] * dz
        sig = position_sigma(calib, p, setup)
        j = p.layer.index
        utm[rowsel, j] = p.u_of(xt, yt)
        u_meas = utm[rowsel, j] + rng.normal(0, sig, rowsel.sum())
        u, s_u = track_point(u_meas, p, sig, setup)                    # as the data's reconstruction
        px, py, pz = p.point(u)
        xm[rowsel, j], ym[rowsel, j], zm[rowsel, j] = px, py, pz
        along_x = p.axis == "x"
        sxm[rowsel, j] = s_u if along_x else p.width / math.sqrt(12)
        sym[rowsel, j] = p.width / math.sqrt(12) if along_x else s_u
    fit = fit_lines(xm, ym, zm, np.where(np.isfinite(sxm), sxm, 1.0), np.where(np.isfinite(sym), sym, 1.0))
    theta, phi = direction(fit["bx"], fit["by"])
    theta_true, phi_true = direction(toy["bx_true"], toy["by_true"])
    zmax = np.nanmax(zm, axis=1)
    zmin = np.nanmin(zm, axis=1)
    s_meas = (zmax - zmin) * np.sqrt(1 + fit["bx"] ** 2 + fit["by"] ** 2)
    s_true = (zmax - zmin) * np.sqrt(1 + toy["bx_true"] ** 2 + toy["by_true"] ** 2)
    toy.update({"x": xm, "y": ym, "z": zm, "u_true": utm, "theta": theta, "phi": phi, "theta_true": theta_true,
                "phi_true": phi_true, "s": s_meas, "s_true": s_true, "tof_true": s_true / C_CM_PER_NS})
    return toy


def singles_rate(paddle, setup):
    """Expected rate (Hz) of muons crossing a horizontal paddle, any direction."""
    power = float(setup.flux["cos_power"])
    i0 = float(setup.flux["vertical_intensity"]) * 1e-4
    return i0 * paddle.length * paddle.width * 2 * math.pi / (power + 2)


# =====================================================================
# plots
# =====================================================================

def save_figure(fig, path):
    import matplotlib.pyplot as plt
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def footer(fig, text):
    """Small grey line (run, setup) under everything the axes draw, x labels included."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = [ax.get_tightbbox(renderer) for ax in fig.axes]
    boxes = [b for b in boxes if b is not None]
    bottom = min(b.y0 for b in boxes) if boxes else 0.0
    left = min(b.x0 for b in boxes) if boxes else 0.0
    gap = 4 * fig.dpi / 72
    fig.text(left / fig.bbox.width, (bottom - gap) / fig.bbox.height, text, fontsize=6.5, color=MUTED,
             ha="left", va="top")


def headroom(ax, factor=1.38, log=False):
    """Room above the data for the legend and the notes in the upper corners."""
    lo, hi = ax.get_ylim()
    if log:
        ax.set_ylim(lo, hi * factor ** 4)
    else:
        ax.set_ylim(lo, lo + (hi - lo) * factor)


def title(ax, text, sub=None):
    """Left-aligned title, with an optional second line in secondary ink."""
    ax.set_title(text if sub is None else f"{text}\n{sub}", loc="left", fontsize=9)


class TopView:
    """How a TOP view is drawn. [display] top_up points up on the page and the page's right is top_up
    turned 90 degrees clockwise: the picture is turned, never mirrored, so it stays the view from above.
    page(x, y) gives page coordinates; .paddles (in setup order) and .layers hold the paddles as drawn:
    x, y, axis, a_sign, size_x, size_y on the page, name, index, z, length, width, channels as set up."""

    def __init__(self, setup):
        self.up = setup.display.get("top_up") or "+y"
        self.u = UNIT[self.up]
        self.r = (self.u[1], -self.u[0])
        self.paddles, self.layers = [None] * len(setup.paddles), []
        for L in setup.layers:
            layer = types.SimpleNamespace(name=L.name, index=L.index, z=L.z, paddles=[])
            for p in L.paddles:
                ex, ey = self.page(*((1, 0) if p.axis == "x" else (0, 1)))     # the long axis on the page
                axis = "x" if ex else "y"
                x, y = self.page(p.x, p.y)
                q = types.SimpleNamespace(name=p.name, index=p.index, layer=layer, z=p.z, length=p.length,
                                          width=p.width, thickness=p.thickness, channels=p.channels, axis=axis,
                                          a_sign=p.a_sign * (ex or ey), x=x, y=y,
                                          size_x=p.length if axis == "x" else p.width,
                                          size_y=p.width if axis == "x" else p.length)
                layer.paddles.append(q)
                self.paddles[p.index] = q
            self.layers.append(layer)
        self.turned = self.up != "+y"

    def page(self, x, y):
        """(right, up) on the page for the setup's (x, y): numbers or numpy arrays."""
        return self.r[0] * x + self.r[1] * y, self.u[0] * x + self.u[1] * y

    def errors(self, sx, sy):
        """Errors along x and y of the setup as errors along the page's right and up."""
        return abs(self.r[0]) * sx + abs(self.r[1]) * sy, abs(self.u[0]) * sx + abs(self.u[1]) * sy

    def side(self, side):
        """The page side ("+x" right, "-x" left, "+y" up, "-y" down) where a room side of the setup lies."""
        if side not in UNIT:
            return side
        h, v = self.page(*UNIT[side])
        return ("+" if (h or v) > 0 else "-") + ("x" if h else "y")

    def label_axes(self, ax):
        """Axis titles and numbers in the setup's coordinates (a page axis along -x counts down)."""
        from matplotlib.ticker import FuncFormatter
        for axis, vec in ((ax.xaxis, self.r), (ax.yaxis, self.u)):
            axis.set_label_text(f"{'x' if vec[0] else 'y'} (cm)")
            if (vec[0] or vec[1]) < 0:
                axis.set_major_formatter(FuncFormatter(lambda v, pos: f"{-v + 0:g}"))


def draw_top_view(setup):
    """TOP view of the setup from the setup file alone: every paddle, each end's readout box labelled
    with paddle-end and channel id, the room side of [display] and the layers' heights, turned as
    [display] top_up says. Layers are drawn from the lowest up, so the top layer lies over the others
    as seen from above. Returns the figure; the caller saves it (make_plots: plots/setup_top_view.png,
    setup_from_xlsx.py: next to the setup file)."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch, Rectangle
    box = 2.0                                            # cm: readout box beyond each end
    view = TopView(setup)
    ext = max(max(abs(p.x) + 0.5 * p.size_x, abs(p.y) + 0.5 * p.size_y) for p in view.paddles) + box + 9.0
    fig, ax = plt.subplots(figsize=(8.2, 8.2))
    handles = []
    labels = {}       # where a readout's label goes -> [(layer height, text, zorder)]: stacked layers share a place
    for rank, layer in enumerate(sorted(view.layers, key=lambda L: L.z)):
        col, z0 = layer_color(layer.index), 2 + 4 * rank
        for p in layer.paddles:
            corner = (p.x - 0.5 * p.size_x, p.y - 0.5 * p.size_y)
            ax.add_patch(Rectangle(corner, p.size_x, p.size_y, facecolor=col, alpha=0.16, lw=0, zorder=z0))
            ax.add_patch(Rectangle(corner, p.size_x, p.size_y, fill=False, edgecolor=col, lw=1.0, zorder=z0 + 1))
            for end, chid in p.channels.items():
                sign = p.a_sign if end == "A" else -p.a_sign          # the end sits at + or - along the axis
                tip = 0.5 * p.length
                if p.axis == "x":
                    rect = (p.x + sign * tip - (box if sign < 0 else 0), p.y - 0.5 * p.width, box, p.width)
                    at, align = (p.x + sign * (tip + box + 0.4), p.y), dict(ha="left" if sign > 0 else "right",
                                                                           va="center")
                else:
                    rect = (p.x - 0.5 * p.width, p.y + sign * tip - (box if sign < 0 else 0), p.width, box)
                    at, align = (p.x, p.y + sign * (tip + box + 0.4)), dict(ha="center", rotation=90,
                                                                           va="bottom" if sign > 0 else "top")
                ax.add_patch(Rectangle(rect[:2], rect[2], rect[3], facecolor=SURFACE, edgecolor=col, lw=0.8,
                                       zorder=z0 + 2))
                key = (round(at[0], 1), round(at[1], 1), tuple(sorted(align.items())))
                labels.setdefault(key, []).append((layer.z, f"{p.name}-{end}  {chid}", z0 + 2))
        handles.append(Patch(facecolor=col, alpha=0.5, edgecolor=col,
                             label=f"{layer.name} layer, z = {layer.z:g} cm: {len(layer.paddles)} paddles"))
    from matplotlib.lines import Line2D
    extra = []
    for o in setup.objects:                              # boxes that are not paddles ([[objects]]): dashed outlines
        (cx, cy, cz), (sx, sy, sz) = o["centre"], o["size"]
        (x0, y0), (x1, y1) = view.page(cx - sx / 2, cy - sy / 2), view.page(cx + sx / 2, cy + sy / 2)
        if max(abs(x0), abs(x1), abs(y0), abs(y1)) > ext:
            continue                                     # larger than the drawing (a support plate)
        col = OBJECT_COLOR.get(o["kind"], MUTED)
        ax.add_patch(Rectangle((min(x0, x1), min(y0, y1)), abs(x1 - x0), abs(y1 - y0), fill=False, edgecolor=col,
                               lw=1.5, ls="--", zorder=30))
        extra.append(Line2D([], [], color=col, lw=1.5, ls="--",
                            label=f"{o['name']} (dashed), {sx:g} x {sy:g} cm, z = {cz - sz / 2:g} to {cz + sz / 2:g} cm"))
    # one text per place: layers right above each other (same position, same direction) get one line each, the
    # higher layer first (seen from above, the top one), instead of their labels printed over each other
    stacked = False
    for (x, y, align), entries in labels.items():
        entries.sort(key=lambda e: -e[0])
        stacked |= len(entries) > 1
        ax.text(x, y, "\n".join(e[1] for e in entries), fontsize=6.5, color=INK, linespacing=1.25,
                zorder=max(e[2] for e in entries), **dict(align))
    side, label = view.side(setup.display.get("side", "")), setup.display.get("side_label", "")
    if side in UNIT and label:
        sgn, band = (1 if side[0] == "+" else -1), 1.6
        edge = sgn * ext - (band if sgn > 0 else 0)
        if side[1] == "x":
            ax.add_patch(Rectangle((edge, -ext), band, 2 * ext, color=AXIS, lw=0, zorder=1))
            ax.text(edge + 0.5 * band, 0, label, rotation=90, ha="center", va="center", fontsize=8, color=INK)
        else:
            ax.add_patch(Rectangle((-ext, edge), 2 * ext, band, color=AXIS, lw=0, zorder=1))
            ax.text(0, edge + 0.5 * band, label, ha="center", va="center", fontsize=8, color=INK)
    ax.set_xlim(-ext, ext)
    ax.set_ylim(-ext, ext)
    ax.set_aspect("equal")
    view.label_axes(ax)
    ax.grid(False)
    ax.legend(handles=handles[::-1] + extra, loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=7.5,
              borderaxespad=0)
    title(ax, f"TOP view: setup {setup.name}",
          f"seen from above{f', turned: {view.up} points up' if view.turned else ''}; at each end its readout: "
          "paddle-end and channel id (10000 + 10 x board + channel)"
          + ("\npaddles right above each other: their labels one line each, the higher layer first" if stacked else ""))
    return fig


def box_faces(cx, cy, cz, sx, sy, sz):
    """The six faces of a box (centre, full sizes) for a Poly3DCollection."""
    xs, ys, zs = (cx - sx / 2, cx + sx / 2), (cy - sy / 2, cy + sy / 2), (cz - sz / 2, cz + sz / 2)
    k = [(xs[i], ys[j], zs[m]) for i in (0, 1) for j in (0, 1) for m in (0, 1)]      # index 4i + 2j + m
    return [[k[a] for a in f] for f in ((0, 1, 3, 2), (4, 5, 7, 6), (0, 1, 5, 4), (2, 3, 7, 6), (0, 2, 6, 4),
                                        (1, 3, 7, 5))]


def draw_setup_3d(setup, elev=20, azim=-45):
    """3D view of the setup from the setup file alone, in the setup's own frame (x, y, z, not turned): every
    paddle as a box at its height, coloured by its layer, the readout box at each end (dark: the A end, light:
    the B end), each paddle's name beyond its A end, every layer's name and height, and the room side of
    [display] as a pale wall. Layers right above each other, which the TOP view can only overlay, lie apart
    here. Returns the figure; the caller saves it (L0: plots/setup_3d.png, setup_from_xlsx.py: next to the
    setup file)."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgba
    from matplotlib.patches import Patch
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    box = 2.0                                            # cm: readout box beyond each end
    pads = setup.paddles
    reach = max(max(abs(p.x) + 0.5 * p.size_x, abs(p.y) + 0.5 * p.size_y) for p in pads) + box + 6.0
    zs = [L.z for L in setup.layers]
    z_lo, z_hi = min(zs) - 8.0, max(zs) + 8.0
    fig = plt.figure(figsize=(9.0, 9.0))                 # resized to the drawing at the end
    ax = fig.add_axes([0.1, 0.1, 0.8, 0.8], projection="3d", computed_zorder=False)
    layer_labels = []
    side, label = setup.display.get("side", ""), setup.display.get("side_label", "")
    if side in UNIT and label:                           # the wall: a pale plane at the setup's edge
        ux, uy = UNIT[side]
        if ux:
            x0 = ux * reach
            wall = [[(x0, -reach, z_lo), (x0, reach, z_lo), (x0, reach, z_hi), (x0, -reach, z_hi)]]
            at = (x0, 0.0, z_hi)
        else:
            y0 = uy * reach
            wall = [[(-reach, y0, z_lo), (reach, y0, z_lo), (reach, y0, z_hi), (-reach, y0, z_hi)]]
            at = (0.0, y0, z_hi)
        ax.add_collection3d(Poly3DCollection(wall, facecolor=to_rgba(AXIS, 0.22), edgecolor=to_rgba(AXIS, 0.6),
                                             linewidths=0.6, zorder=0))
        ax.text(*at, f" {label}", fontsize=11, color=INK2, zorder=1)
    handles = []
    order = 2
    for L in sorted(setup.layers, key=lambda L: L.z):    # drawn from the lowest up: the higher ones in front
        col = layer_color(L.index)
        for p in L.paddles:
            ax.add_collection3d(Poly3DCollection(box_faces(p.x, p.y, p.z, p.size_x, p.size_y, p.thickness),
                                                 facecolor=to_rgba(col, 0.30), edgecolor=to_rgba(col, 0.95),
                                                 linewidths=0.6, zorder=order))
            for end in p.channels:
                sign = p.a_sign if end == "A" else -p.a_sign
                off = sign * (0.5 * p.length + 0.5 * box)
                cx, cy = (p.x + off, p.y) if p.axis == "x" else (p.x, p.y + off)
                sx, sy = (box, p.width) if p.axis == "x" else (p.width, box)
                shade = to_rgba(INK2, 0.75) if end == "A" else to_rgba(MUTED, 0.35)
                ax.add_collection3d(Poly3DCollection(box_faces(cx, cy, p.z, sx, sy, p.thickness), facecolor=shade,
                                                     edgecolor=to_rgba(INK2, 0.8), linewidths=0.4, zorder=order))
            if "A" in p.channels:                        # the name just beyond the A end's readout
                off = p.a_sign * (0.5 * p.length + box + 0.8)
                tx, ty = (p.x + off, p.y) if p.axis == "x" else (p.x, p.y + off)
                ax.text(tx, ty, p.z, p.name, fontsize=7.5, color=INK, zorder=order + 1,
                        ha="right" if (p.a_sign < 0) == (p.axis == "x") else "left", va="center")
        layer_labels.append((L.z, f"  {L.name}\n  z = {L.z:g} cm"))
        handles.append(Patch(facecolor=to_rgba(col, 0.45), edgecolor=col,
                             label=f"{L.name} layer, z = {L.z:g} cm: {len(L.paddles)} paddles along "
                                   f"{L.paddles[0].axis if L.paddles else '-'}"))
        order += 2
    extra = []
    for o in setup.objects:                              # boxes that are not paddles, between the layers they lie in
        col = OBJECT_COLOR.get(o["kind"], MUTED)
        (cx, cy, cz), (sx, sy, sz) = o["centre"], o["size"]
        x0, x1 = max(cx - sx / 2, -reach), min(cx + sx / 2, reach)       # a big plate is cut at the drawing's edge
        y0, y1 = max(cy - sy / 2, -reach), min(cy + sy / 2, reach)
        ax.add_collection3d(Poly3DCollection(box_faces(0.5 * (x0 + x1), 0.5 * (y0 + y1), cz, x1 - x0, y1 - y0, sz),
                                             facecolor=to_rgba(col, 0.3), edgecolor=to_rgba(col, 0.9), linewidths=0.6,
                                             zorder=2 * sum(L.z < cz for L in setup.layers) + 1))
        extra.append(Patch(facecolor=to_rgba(col, 0.5), edgecolor=col,
                           label=f"{o['name']}: {sx:g} x {sy:g} x {sz:g} cm, z = {cz - sz / 2:g} to {cz + sz / 2:g} cm"
                                 + (" (cut at the edge)" if (x1 - x0, y1 - y0) != (sx, sy) else "")))
    handles = handles[::-1] + extra + [                 # the layers top first, as they stand
                Patch(facecolor=to_rgba(INK2, 0.75), edgecolor=INK2, label="readout at the A end (name beside it)"),
                Patch(facecolor=to_rgba(MUTED, 0.35), edgecolor=INK2, label="readout at the B end")]
    ax.set_xlim(-reach, reach)
    ax.set_ylim(-reach, reach)
    ax.set_zlim(z_lo, z_hi)
    ax.set_box_aspect((2 * reach, 2 * reach, z_hi - z_lo), zoom=1.04)           # true proportions
    for axis, name in ((ax.xaxis, "x"), (ax.yaxis, "y")):
        axis.set_label_text(f"{name} (cm)", color=INK2, fontsize=11)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.set_pane_color(to_rgba(SURFACE, 0.0))
    ax.set_zticks(sorted(set(zs)))                       # grid lines at the layers; their labels say the height
    ax.set_zticklabels([])
    ax.tick_params(labelsize=9.5, colors=INK2, pad=1)
    ax.view_init(elev=elev, azim=azim)
    # the page follows the drawing: project the box's corners, scale the (square) axes so that the box is 6.2 inch
    # wide, and make the page just tall enough for it, the title and the legend above, the tick labels below. A
    # low stack (2 layers) so gets a lower page instead of white space.
    from mpl_toolkits.mplot3d import proj3d
    from matplotlib.transforms import Bbox
    for c in [*ax.collections, ax.patch]:                # the boxes' extent is taken before the projection, the
        c.set_in_layout(False)                           # background is the whole frame: both would widen the crop

    def drawn_extent(renderer=None, **kwargs):           # matplotlib counts a 3D axes' whole square frame in the
        boxes = [axis.get_tightbbox(renderer) for axis in (ax.xaxis, ax.yaxis, ax.zaxis)]      # crop; a tall
        return Bbox.union([q for q in boxes if q is not None and q.width > 0])                  # stack is narrower
    ax.get_tightbbox = drawn_extent

    def on_page(points):                                 # projected 3D points in inches on the page
        fig.canvas.draw()
        xy = [proj3d.proj_transform(x, y, z, ax.M)[:2] for x, y, z in points]
        return ax.transData.transform(xy) / fig.dpi
    pts = on_page([(x, y, z) for x in (-reach, reach) for y in (-reach, reach) for z in (z_lo, z_hi)])
    (x_min, y_min), (x_max, y_max) = pts.min(0), pts.max(0)
    k = 6.2 / (x_max - x_min)
    head, foot, left = 1.35, 0.5, 0.6                    # inches: title + legend, tick labels, the left edge
    page_w, page_h = 9.0, head + k * (y_max - y_min) + foot
    fig.set_size_inches(page_w, page_h)
    ax.set_position([(left - k * (x_min - 0.9)) / page_w, (foot - k * (y_min - 0.9)) / page_h,
                     k * 7.2 / page_w, k * 7.2 / page_h])                # the axes as made: 0.9 inch in, 7.2 wide
    for (px, py), (z, text) in zip(on_page([(reach, reach, z) for z, _ in layer_labels]), layer_labels):
        fig.text(px / page_w, py / page_h, text, ha="left", va="center", fontsize=11, color=INK)  # 2D: in the crop
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.04, 1 - 0.74 / page_h), ncol=2, fontsize=10,
               frameon=False, columnspacing=2.0, handlelength=1.6)
    fig.text(0.04, 1 - 0.15 / page_h, f"3D view: setup {setup.name}", ha="left", va="top", fontsize=14, color=INK)
    fig.text(0.04, 1 - 0.42 / page_h, f"{len(setup.layers)} layers, {len(pads)} paddles, true proportions (the TOP view "
                                      "shows them from straight above)", ha="left", va="top", fontsize=10.5, color=INK2)
    return fig


def poisson_band(counts):
    """Approximate 68 % error bars for counts (Gehrels-like: sqrt(n + 0.75) + 1 above, sqrt(n - 0.25) below)."""
    c = np.asarray(counts, dtype=np.float64)
    up = np.sqrt(c + 0.75) + 1.0
    down = np.where(c > 0, np.sqrt(np.maximum(c - 0.25, 0)), 0.0)
    return down, up


# ---- drawing helpers shared by the plots of every level ----

def note(ax, text, loc="upper right", align=None):
    """A small boxed text in a corner of the axes."""
    x, ha = (0.98, "right") if "right" in loc else (0.02, "left")
    y, va = (0.97, "top") if "upper" in loc else (0.03, "bottom")
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=7, color=INK2, linespacing=1.4,
            multialignment=align or ha, bbox=dict(boxstyle="round,pad=0.45", fc=SURFACE, ec=GRID, lw=0.6), zorder=5)


def caption(ax, text, gap_pt=6.0, fontsize=7):
    """A plot's notes as text under the axes (below the tick and axis labels), left-aligned with the axes, so they
    cover no data; each line wrapped at the width of the axes (continued lines indented); PlotContext.save puts
    the footer under them."""
    from matplotlib.font_manager import FontProperties
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    box = ax.get_tightbbox(renderer)
    limit, font = ax.get_window_extent(renderer).width, FontProperties(size=fontsize)
    lines = []
    for line in text.split("\n"):
        cur = ""
        for word in line.split(" "):
            trial = f"{cur} {word}" if cur else word
            if cur.strip() and renderer.get_text_width_height_descent(trial, font, ismath=False)[0] > limit:
                lines.append(cur)
                cur = "    " + word
            else:
                cur = trial
        lines.append(cur)
    y = ax.transAxes.inverted().transform((0.0, box.y0 - gap_pt * fig.dpi / 72))[1]
    ax.text(0.0, y, "\n".join(lines), transform=ax.transAxes, ha="left", va="top", fontsize=fontsize, color=INK2,
            linespacing=1.4)


def stairs(ax, values, bins, color, label=None, weights=None, wash=False, lw=1.1):
    """A histogram as a line (wash: a light fill under it; off by default, no shaded areas on spectra); returns
    its counts and edges."""
    counts, edges = np.histogram(values, bins=bins, weights=weights)
    if wash:
        ax.stairs(counts, edges, fill=True, color=color, alpha=0.10, lw=0)
    ax.stairs(counts, edges, color=color, lw=lw, label=label)
    return counts, edges


def points(ax, values, bins, label="data"):
    """Counts as points with approximate Poisson 68 % error bars; empty bins are not drawn."""
    counts, edges = np.histogram(values, bins=bins)
    centres = 0.5 * (edges[1:] + edges[:-1])
    down, up = poisson_band(counts)
    m = counts > 0
    ax.errorbar(centres[m], counts[m], yerr=[down[m], up[m]], fmt="o", ms=4, color=INK, mec=SURFACE,
                mew=1.0, elinewidth=0.9, capsize=0, label=label, zorder=4)
    return counts, edges


def figure(w=6.4, h=4.2):
    import matplotlib.pyplot as plt
    return plt.subplots(figsize=(w, h))


def fmt_err(value, err, digits=2):
    if err is None or not np.isfinite(err):
        return f"{value:.{digits}f}"
    return f"{value:.{digits}f} ± {err:.{digits}f}"


class PlotContext:
    """What a level's plots share: the folder, its plots/ subfolder, the footer, and the list of the plots made."""

    def __init__(self, folder, footer_text):
        self.folder = folder
        self.plots = os.path.join(folder, PLOTS_DIR)
        os.makedirs(self.plots, exist_ok=True)
        self.footer = footer_text
        self.made = []

    def save(self, fig, name):
        footer(fig, self.footer)
        path = os.path.join(self.plots, f"{name}.png")
        save_figure(fig, path)
        self.made.append(path)


# ---- neighbouring two-end hits: one particle (L1 tags them, L2 merges them into one track point) ----

def neighbour_groups(idx, paddle, t, weight, setup):
    """Split the two-end hits idx of ONE layer of one event into groups of side-by-side paddles fired within
    MERGE_DT_NS (one particle shared by neighbouring paddles). The hits are taken by falling weight (the signal
    sqrt(hA hB)); each joins the first group with a neighbouring paddle close in time, else starts a group.
    Returns the groups as lists of hit indices, the biggest weight first inside each group."""
    groups = []
    for i in sorted(idx, key=lambda i: -weight[i]):
        p = setup.paddles[int(paddle[i])]
        for g in groups:
            if any(setup.paddles[int(paddle[j])].neighbours(p) and abs(t[j] - t[i]) < MERGE_DT_NS for j in g):
                g.append(i)
                break
        else:
            groups.append([i])
    return groups


# ---- several runs, one after the other or a few at a time, each in its own process (L0, L1 --multi) ----
RUN_GIB = 4.0           # --jobs: a new run starts only while this much memory is free (a 2-hour run's L0 peaks at ~2.7)
STATUS_EVERY_S = 300    # --jobs: a status line every 5 minutes


def without_options(argv, names, with_value=()):
    """The command line without the options `names` (and their words: --multi takes every word up to the next
    option; an option in with_value takes one word)."""
    out, skip, one = [], False, False
    for tok in argv:
        if one:
            one = False
            continue
        if tok.split("=")[0] in names:
            skip = tok in names and tok not in with_value
            one = tok in with_value
            continue
        if skip and not tok.startswith("-"):
            continue
        skip = False
        out.append(tok)
    return out


def last_step(log):
    """The step a run's log has reached ('step 3'), 'done', or 'starting' (read from the end of the file)."""
    try:
        with open(log, "rb") as f:
            f.seek(0, 2)
            f.seek(max(0, f.tell() - 20000))
            text = f.read().decode("utf-8", errors="replace")
    except OSError:
        return ""
    steps = [line.split(":")[0].replace("====", "").strip() for line in text.splitlines() if line.startswith("==== step")]
    return "done" if "Done in" in text else (steps[-1] if steps else "starting")


def run_multi(script, runs, options, jobs, level):
    """Run `script` once per run, each in its own process (its memory is freed when it ends), with the options;
    jobs > 1: that many at once, each run's messages in <its level folder>.log, a status line every few minutes,
    a new run started only while RUN_GIB of memory is free. A table of the outcomes at the end; exits with an
    error if a run failed (the others go on)."""
    import subprocess
    import time
    cmd = [sys.executable, os.path.abspath(script)]
    finished = []
    env = None
    if jobs > 1:            # (2026-12-18) each run's own processes (L1's forked plots) share the cores: as the combine
        per = max(1, max_parallel() // jobs - 1)          # --parallel N gives each run 90 % of the cores / N - 1
        try:
            per = min(per, int(os.environ.get("DAQYY_PQRS_THREADS", per)))
        except ValueError:
            pass
        env = dict(os.environ, DAQYY_PQRS_THREADS=str(per))
    if jobs <= 1:
        for k, run in enumerate(runs, 1):
            print(f"\n######## run {k} of {len(runs)}: {run} " + "#" * 20, flush=True)
            t0 = time.monotonic()
            code = subprocess.run(cmd + [run] + options).returncode
            finished.append((run, code, time.monotonic() - t0, None))
    else:
        print(f"{len(runs)} runs, {jobs} at a time; each run's messages: its {level}.log (e.g. "
              f"{level_of(runs[0], level)}.log)", flush=True)
        todo, running, last_status = list(runs), {}, time.monotonic()
        while todo or running:
            for run, (proc, t0, log, fh) in list(running.items()):
                if proc.poll() is not None:
                    fh.close()
                    finished.append((run, proc.returncode, time.monotonic() - t0, log))
                    del running[run]
                    print(f"{time.strftime('%H:%M')}  {os.path.basename(run)} "
                          f"{'done' if proc.returncode == 0 else 'FAILED'} in {clock(time.monotonic() - t0)}  "
                          f"({len(finished)} of {len(runs)})", flush=True)
            while todo and len(running) < jobs:
                free = memory_available_gib()
                if running and free < RUN_GIB:
                    break                                   # wait for memory: try again at the next round
                run = todo.pop(0)
                log = level_of(run, level) + ".log"
                os.makedirs(os.path.dirname(log), exist_ok=True)
                fh = open(log, "w", encoding="utf-8")
                running[run] = (subprocess.Popen(cmd + [run] + options, stdout=fh, stderr=subprocess.STDOUT, env=env),
                                time.monotonic(), log, fh)
                print(f"{time.strftime('%H:%M')}  {os.path.basename(run)} started ({free:.0f} GiB free); log {log}",
                      flush=True)
            if running and time.monotonic() - last_status >= STATUS_EVERY_S:
                last_status = time.monotonic()
                print(f"{time.strftime('%H:%M')}  " + ", ".join(f"{os.path.basename(r)} {last_step(v[2])}"
                                                               for r, v in running.items())
                      + f"  |  {len(finished)} of {len(runs)} done", flush=True)
            time.sleep(2)
    print(f"\n######## {len(runs)} runs:")
    for run, code, secs, log in sorted(finished, key=lambda d: runs.index(d[0])):
        print(f"  {os.path.basename(run):26s} {'done' if code == 0 else f'FAILED (exit {code})':16s} {clock(secs)}"
              + (f"  -> {level_of(run, level)}" if code == 0 else f"  see {log}" if log else ""))
    failed = [d for d in finished if d[1] != 0]
    if failed:
        sys.exit(f"{len(failed)} of {len(runs)} runs failed; their messages are "
                 + ("above" if jobs <= 1 else "in their logs"))


def run_step(n, text, fn, *a, **kw):
    """One step of a level in a child process (fork): its memory goes back to the system when it ends, so the steps
    do not pile up; its peak memory is printed. A failed step stops the run with its exit code."""
    import multiprocessing
    print(f"\n==== step {n}: {text} " + "=" * max(0, 60 - len(text)), flush=True)

    def child():
        memory_peak_reset()
        fn(*a, **kw)
        print(f"     step {n} peak memory: {memory_peak_gib():.2f} GiB", flush=True)

    p = multiprocessing.get_context("fork").Process(target=child)
    p.start()
    p.join()
    if p.exitcode != 0:
        sys.exit(f"ERROR: step {n} failed (exit code {p.exitcode}); its messages are above")


# ---- the low-pass filter of the waveforms (L0 step 1; the event pictures draw the filtered records too) ----

def lowpass(W, mhz, kind):
    """Zero-phase low-pass filter of every row of W (2 ns samples), NaN past the end of a
    record kept. "gauss": Gaussian smoothing whose response falls to -3 dB at `mhz` (no
    overshoot, no ringing of its own); "butter": 4th-order Butterworth with that design
    frequency, run forwards and backwards. Both leave a pulse's timing unshifted."""
    X = np.array(W, dtype=np.float64, copy=True)
    bad = ~np.isfinite(X)
    if bad.any():   # continue each record with its last sample, so the filter sees no NaN
        idx = np.where(~bad, np.arange(X.shape[1])[None, :], 0)
        np.maximum.accumulate(idx, axis=1, out=idx)
        X = X[np.arange(len(X))[:, None], idx]
        X[~np.isfinite(X)] = 0.0
    if kind == "gauss":
        from scipy.ndimage import gaussian_filter1d
        sigma = math.sqrt(math.log(2)) / (2 * math.pi * mhz * 1e6) / (NS_PER_SAMPLE * 1e-9)
        Y = gaussian_filter1d(X, sigma, axis=1, mode="nearest")
    elif kind == "butter":
        from scipy.signal import butter, sosfiltfilt
        sos = butter(4, mhz * 1e6, fs=1e9 / NS_PER_SAMPLE, output="sos")
        Y = sosfiltfilt(sos, X, axis=1)
    else:
        raise ValueError(f"lowpass_kind must be gauss or butter, not {kind}")
    Y[bad] = np.nan
    return Y
