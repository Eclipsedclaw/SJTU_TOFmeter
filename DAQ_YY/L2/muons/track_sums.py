#!/usr/bin/env python3
"""
track_sums.py  -  L2 muons: the tracks of many runs added up one run at a time

Several runs (run_muons.py --multi) are not joined into one tracks.root any more: its memory and size grew with every
run (1500 runs: ~14 million tracks, ~8 GB). Instead each run's tracks are kept in a small partial file and the
combined numbers are sums over the runs, taken in turn, so the memory stays that of one run:

    partial   runNNNNN/L2/muons/partial_tracks.npz: the run's tracks (tracking.run_tracks with the run's own
              calibration) with the columns the plots and the summary need, and for each track the paddles whose hits
              made its highest and lowest point (the time of flight). Made again when the run's L0 or L1 results, its
              calibration or setup file, the track code (../../common/tracking.py) or the partial format change.
    sums      fixed fine histograms (angles 0.01 deg, times 1 ps, paths 0.01 cm, beta 1e-4, energy deposits 1 ADC,
              kinetic energy 1000 bins per decade) and exact counters: medians and percentiles come out to within a
              fine bin; the plots' bins are sums of fine bins (exact where their edges fall on the fine grid).
              Tracks through a paddle with poor timing in ANY of the runs (L1) get no beta, as before (the
              partials keep which paddles each track's time of flight used, so this is applied when adding).
    sample    tracks_3d draws at most 2000 tracks: the 2000 with the smallest random key (fixed per run and event), a
              random sample of all runs' tracks kept while adding (another random sample than before: same
              statistics, other tracks).

Written in the L2 muons folder: track_sums.npz (the sums, the sample and the info record that tracks.root had),
toy.root (the toy expectation, tree 'toy'). One run (no --multi) still writes its tracks.root as before, and its
track_sums.npz and partial too, so the plots are made the same way for one run and for many.
"""

import hashlib
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir, os.pardir, "common")))
import muon_common as mc  # noqa: E402

PARTIAL = "partial_tracks.npz"
PARTIAL_VERSION = 1        # raise when what a partial holds changes: the older partials are then made again
SUMS_FILE = "track_sums.npz"
TOY_FILE = "toy.root"
SAMPLE_3D = 2000           # tracks kept for tracks_3d (muon_plots.MAX_3D_TRACKS)
LAYER_COLS = ("paddle", "x", "y", "z", "u", "uamp", "hgeo")
TRACK_COLS = ("event", "flags", "tag", "theta_deg", "phi_deg", "sigma_theta_deg", "tof_ns", "s_cm", "ax", "bx",
              "ay", "by", "z0")
SAMPLE_COLS = ("ax", "bx", "ay", "by", "z0")      # + x, y, z, u, paddle of each layer


MUON_MASS_MEV = 105.658     # as muon_plots.MUON_MASS: only to turn a measured beta into a kinetic energy


def kinetic_energy(beta):
    """As muon_plots.kinetic_energy: T = m (gamma - 1) of a muon at speed beta (MeV)."""
    return MUON_MASS_MEV * (1.0 / np.sqrt(1.0 - beta * beta) - 1.0)


def beta_at(t_mev):
    """As leadscan_compare.beta_of: the speed of a muon of kinetic energy t_mev."""
    g = 1.0 + t_mev / MUON_MASS_MEV
    return math.sqrt(1.0 - 1.0 / (g * g))


# ---- fine histograms ----

class Fine:
    """A histogram on a fixed fine grid (lo .. hi in steps; log: of log10 of the value) with the values below and
    above it counted apart, and the smallest and largest value seen. Quantiles and counts come from the bins'
    centres (to within half a step)."""

    def __init__(self, lo, hi, step, log=False):
        self.lo, self.hi, self.step, self.log = float(lo), float(hi), float(step), bool(log)
        self.n = int(round((self.hi - self.lo) / self.step))
        self.counts = np.zeros(self.n, dtype=np.int64)
        self.under = self.over = 0
        self.vmin, self.vmax = math.inf, -math.inf

    def add(self, v):
        v = np.asarray(v, dtype=np.float64)
        v = v[np.isfinite(v)]
        if self.log:
            v = v[v > 0]
        if not len(v):
            return
        self.vmin, self.vmax = min(self.vmin, float(v.min())), max(self.vmax, float(v.max()))
        x = np.log10(v) if self.log else v
        i = np.floor((x - self.lo) / self.step).astype(np.int64)
        self.under += int((i < 0).sum())
        self.over += int((i >= self.n).sum())
        ok = (i >= 0) & (i < self.n)
        self.counts += np.bincount(i[ok], minlength=self.n)

    @property
    def total(self):
        return int(self.counts.sum()) + self.under + self.over

    def centres(self):
        x = self.lo + (np.arange(self.n) + 0.5) * self.step
        return 10.0 ** x if self.log else x

    def _all(self):
        """Values (bin centres; under/over at the smallest/largest value seen) and their counts."""
        x = np.concatenate([[self.vmin], self.centres(), [self.vmax]])
        w = np.concatenate([[self.under], self.counts, [self.over]]).astype(np.float64)
        return x, w

    def quantile(self, q, f=None):
        """The q quantile of the values (of f(values) if given), nan without values."""
        x, w = self._all()
        if f is not None:
            x = f(x)
        m = w > 0
        return weighted_quantile(x[m], w[m], q) if m.any() else float("nan")

    def median(self):
        return self.quantile(0.5)

    def mad(self):
        """Median absolute deviation from the median."""
        med = self.median()
        return self.quantile(0.5, lambda x: np.abs(x - med))

    def count(self, cond):
        """Values whose bin centre (under/over: the smallest/largest value) satisfies cond(x)."""
        x, w = self._all()
        return float(w[cond(x)].sum())

    def rebin(self, edges, clip=False):
        """Counts in [edges[i], edges[i+1]) by bin centre (the last edge included); clip: the values below the
        first edge in the first bin and those above the last in the last, as np.clip before np.histogram."""
        x, w = self._all()
        edges = np.asarray(edges, dtype=np.float64)
        j = np.searchsorted(edges, x, side="right") - 1
        j[x == edges[-1]] = len(edges) - 2
        if clip:
            j = np.clip(j, 0, len(edges) - 2)
        ok = (j >= 0) & (j < len(edges) - 1) & (w > 0)
        return np.bincount(j[ok], weights=w[ok], minlength=len(edges) - 1)

    def merge(self, other):
        self.counts += other.counts
        self.under += other.under
        self.over += other.over
        self.vmin, self.vmax = min(self.vmin, other.vmin), max(self.vmax, other.vmax)

    def state(self):
        return np.array([self.lo, self.hi, self.step, float(self.log), self.under, self.over, self.vmin, self.vmax])

    @classmethod
    def from_state(cls, state, counts):
        f = cls(state[0], state[1], state[2], bool(state[3]))
        f.counts = np.asarray(counts, dtype=np.int64).copy()
        f.under, f.over, f.vmin, f.vmax = int(state[4]), int(state[5]), float(state[6]), float(state[7])
        return f


def weighted_quantile(x, w, q):
    """The q quantile of values x with counts w: the lowest x whose cumulative count reaches q of the total; the
    median of an even number of equal-weight values is the mean of the two middle ones, as np.median."""
    o = np.argsort(x, kind="stable")
    x, c = x[o], np.cumsum(w[o])
    tot = c[-1]
    if tot <= 0:
        return float("nan")
    pos = q * (tot - 1)                       # np.percentile's linear position among the sorted values
    lo, hi = int(math.floor(pos)), int(math.ceil(pos))
    a = x[min(len(x) - 1, int(np.searchsorted(c, lo + 1)))]
    b = x[min(len(x) - 1, int(np.searchsorted(c, hi + 1)))]
    return float(a + (b - a) * (pos - lo))


# fine grids: (lo, hi, step, log)
GRIDS = {
    "theta": (0.0, 95.0, 0.01, False), "phi": (0.0, 365.0, 0.01, False), "sig_theta": (0.0, 60.0, 0.001, False),
    "tof": (-100.0, 100.0, 0.001, False), "s": (0.0, 600.0, 0.01, False), "dt": (-100.0, 100.0, 0.001, False),
    "inv_beta": (-10.0, 10.0, 1e-4, False), "res_d": (-100.0, 100.0, 0.001, False),
    "res_texp": (0.0, 30.0, 0.001, False), "beta": (-1.0, 3.0, 1e-4, False), "beta_s": (0.0, 600.0, 0.01, False),
    "slow_t": (-3.0, 7.0, 1e-3, True),
}
HGEO_GRID = (0.0, 32768.0, 1.0, False)


def fine(name):
    lo, hi, step, log = GRIDS[name]
    return Fine(lo, hi, step, log)


# ---- partials ----

def file_id(path):
    """Name, size and modification time of a file (None if missing): a partial is made again when one changes."""
    if not path or not os.path.isfile(path):
        return None
    st = os.stat(path)
    return [os.path.basename(path), int(st.st_size), int(st.st_mtime_ns)]


def tracking_id():
    with open(os.path.join(HERE, os.pardir, os.pardir, "common", "tracking.py"), "rb") as f:
        return hashlib.sha1(f.read()).hexdigest()


def partial_path(run):
    return os.path.join(mc.level_of(run, "L2"), "muons", PARTIAL)


def partial_key(run, setup):
    l0, l1 = mc.l0_of(run), mc.l1_of(run)
    info1 = mc.read_info(mc.need_file(l1, mc.L1_FILE, "../../L1/run_l1.py"))
    cal = mc.calibration_of(l1, info1)
    key = {"version": PARTIAL_VERSION, "tracking": tracking_id(), "l0": file_id(os.path.join(l0, mc.L0_FILE)),
           "l1": file_id(os.path.join(l1, mc.L1_FILE)), "calibration": file_id(cal), "setup": file_id(setup.path)}
    return key, cal


def read_key(path):
    try:
        with np.load(path, allow_pickle=False) as z:
            return json.loads(str(z["key"])), json.loads(str(z["meta"]))
    except Exception:
        return None, None


def hilo_mask(cols, pts, setup):
    """Per track: the bits (1 << paddle index) of the paddles whose hits were used for the track's point in its
    highest and in its lowest layer: the paddles its time of flight comes from (tracking.run_tracks)."""
    names = [layer.name for layer in setup.layers]
    n = len(cols["event"])
    mask = np.zeros(n, dtype=np.uint64)
    if not n:
        return mask
    Z = np.stack([cols[f"z_{nm}"] for nm in names], axis=1).reshape(n, len(names))
    hi = np.argmax(np.where(np.isfinite(Z), Z, -np.inf), axis=1)
    lo = np.argmin(np.where(np.isfinite(Z), Z, np.inf), axis=1)
    idx = np.array([layer.index for layer in setup.layers])
    used = pts["used"] == 1
    tr, ly, pd = pts["track"][used], pts["layer"][used], pts["paddle"][used]
    at = (ly == idx[hi[tr]]) | (ly == idx[lo[tr]])
    np.bitwise_or.at(mask, tr[at], np.left_shift(np.uint64(1), pd[at].astype(np.uint64)))
    return mask


def make_partial(run, setup, calib_path, key):
    """Tracks of one run with its own calibration -> its partial (written under another name first)."""
    import tracking
    l0, l1 = mc.l0_of(run), mc.l1_of(run)
    info0 = mc.read_info(mc.need_file(l0, mc.L0_FILE, "../../L0/run_l0.py"))
    calib = mc.read_json(calib_path)
    cols, pts = tracking.run_tracks(l1, setup, calib, 0)
    return save_partial(run, setup, cols, pts, info0, calib_path, key)


def save_partial(run, setup, cols, pts, info0, calib_path, key):
    names = [layer.name for layer in setup.layers]
    arrays = {f"T.{c}": cols[c] for c in TRACK_COLS}
    for nm in names:
        for c in LAYER_COLS:
            arrays[f"T.{c}_{nm}"] = cols[f"{c}_{nm}"]
    arrays["T.hilo"] = hilo_mask(cols, pts, setup)
    meta = {"run": os.path.realpath(run), "name": os.path.basename(mc.run_folder_of(run) or run),
            "number": mc.run_number(run), "span_s": float(info0["span_ns"]) * 1e-9,
            "setup": info0.get("setup", {}).get("name"), "calibration": calib_path, "n_tracks": int(len(cols["event"])),
            "ab": {p.name: int(info0.get("paddles", {}).get(p.name, {}).get("AB", 0)) for p in setup.paddles}}
    path = partial_path(run)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path[:-len('.npz')]}.{os.getpid()}.tmp.npz"
    np.savez_compressed(tmp, key=np.array(json.dumps(key)), meta=np.array(json.dumps(meta)), **arrays)
    os.replace(tmp, path)
    return path, meta


def ensure_partial(run, setup, remake=False):
    """The run's partial (path, meta, made now?, calibration path), made first if missing or out of date."""
    key, cal = partial_key(run, setup)
    path = partial_path(run)
    if not remake:
        old, meta = read_key(path)
        if old == key:
            return path, meta, False, cal
    path, meta = make_partial(run, setup, cal, key)
    return path, meta, True, cal


def load_partial(path, setup):
    names = [layer.name for layer in setup.layers]
    with np.load(path, allow_pickle=False) as z:
        T = {c: z[f"T.{c}"] for c in TRACK_COLS}
        for nm in names:
            for c in LAYER_COLS:
                T[f"{c}_{nm}"] = z[f"T.{c}_{nm}"]
        T["hilo"] = z["T.hilo"]
    return T


# ---- calibrations of many runs, one at a time ----

class MeanCalibration:
    """tracks.mean_calibration and share_poor for runs taken in turn: each paddle's constants averaged over the runs,
    weighted by the run's two-end hits of the paddle; a paddle with poor timing in any run is poor in all."""

    def __init__(self, averaged):
        self.averaged = averaged
        self.first, self.n_runs, self.runs = None, 0, []
        self.sw, self.swv, self.hits, self.poor, self.note = {}, {}, {}, {}, {}
        self.ch_sum, self.ch_n = {}, {}

    def add(self, calib):
        self.n_runs += 1
        self.runs.append(calib.get("info", {}).get("run"))
        if self.first is None:
            self.first = json.loads(json.dumps(calib))
        for name in self.first["paddles"]:
            r = calib["paddles"].get(name, {}) or {}
            w = float(r.get("n_hits", 0) or 0)
            self.hits[name] = self.hits.get(name, 0.0) + w
            if r.get("timing_poor"):
                self.poor[name] = True
                self.note.setdefault(name, r.get("timing_note", ""))
            for key in self.averaged:
                v = float(r[key]) if r.get(key) is not None else np.nan
                if np.isfinite(v) and w > 0:
                    self.sw[(name, key)] = self.sw.get((name, key), 0.0) + w
                    self.swv[(name, key)] = self.swv.get((name, key), 0.0) + w * v
        for chid in self.first.get("channels", {}):
            r = calib.get("channels", {}).get(chid, {}) or {}
            v = float(r["mip_adc"]) if r.get("mip_adc") else np.nan
            if np.isfinite(v):
                self.ch_sum[chid] = self.ch_sum.get(chid, 0.0) + v
                self.ch_n[chid] = self.ch_n.get(chid, 0) + 1

    def poor_names(self):
        return [n for n in self.first["paddles"] if self.poor.get(n)]

    def result(self):
        if self.n_runs == 1:
            out = json.loads(json.dumps(self.first))
            return out
        out = {"info": {"runs": self.runs,
                        "what": "every paddle's constants averaged over the runs, weighted by their two-end hits"},
               "paddles": {}, "channels": {}}
        for name, row in self.first["paddles"].items():
            merged = dict(row or {})
            for key in self.averaged:
                sw = self.sw.get((name, key), 0.0)
                merged[key] = float(self.swv[(name, key)] / sw) if sw > 0 else (row or {}).get(key)
            merged["n_hits"] = int(self.hits.get(name, 0.0))
            merged["timing_poor"] = bool(self.poor.get(name))
            merged["timing_note"] = self.note.get(name, "") if self.poor.get(name) else ""
            out["paddles"][name] = merged
        for chid, row in self.first.get("channels", {}).items():
            merged = dict(row or {})
            if self.ch_n.get(chid):
                merged["mip_adc"] = float(self.ch_sum[chid] / self.ch_n[chid])
            out["channels"][chid] = merged
        return out


# ---- the sums ----

class Sums:
    """Everything the L2 muons summary and plots take from the tracks, added one run at a time."""

    def __init__(self, setup, poor_names, sample=SAMPLE_3D):
        self.setup = setup
        self.names = [layer.name for layer in setup.layers]
        self.poor_bits = np.uint64(0)
        for p in setup.paddles:
            if p.name in poor_names:
                self.poor_bits |= np.uint64(1) << np.uint64(p.index)
        self.poor_idx = {p.index for p in setup.paddles if p.name in poor_names}
        self.n = 0
        self.flag_counts = {bit: 0 for bit, _, _ in mc.TRACK_FLAGS}
        self.tag_counts = {}
        npad = len(setup.paddles)
        self.pairs = {}
        for i, la in enumerate(setup.layers):
            for lb in setup.layers[i + 1:]:
                self.pairs[(la.name, lb.name)] = np.zeros((npad, npad), dtype=np.int64)
        self.h = {name: fine(name) for name in GRIDS}
        self.theta_sum = 0.0
        self.n_poor = self.n_poor_tof = 0
        self.beta_cnt = {"gt1": 0, "lt0": 0, "ge1": 0, "le0": 0, "low10": 0}
        self.hgeo = {p.name: Fine(*HGEO_GRID) for p in setup.paddles}
        self.map = {}                           # (L, M, method, paddle name) -> [n, sum, sumsq]
        self.k = sample
        self.sample = None
        self.n_3d = 0
        self.runs = []

    def add(self, T, run_number):
        """One run's tracks (its partial, or the arrays of tracking.run_tracks + hilo)."""
        n = len(T["event"])
        self.runs.append(int(run_number) if run_number is not None else len(self.runs))
        if not n:
            return
        self.n += n
        flags = T["flags"].copy()
        if self.poor_idx:
            newly = (T["hilo"] & self.poor_bits) != 0
            flags[newly] |= mc.TRACK_POOR_TIME
        bad = (flags & mc.TRACK_POOR_TIME) != 0
        tof, s = T["tof_ns"], T["s_cm"]
        with np.errstate(invalid="ignore", divide="ignore"):
            beta = np.where(bad, np.nan, s / (mc.C_CM_PER_NS * tof))
            inv_beta = np.where(bad, np.nan, mc.C_CM_PER_NS * tof / s)
            texp = s / mc.C_CM_PER_NS
        for bit in self.flag_counts:
            self.flag_counts[bit] += int(((flags & bit) != 0).sum())
        codes, k = np.unique(T["tag"], return_counts=True)
        for c, m in zip(codes, k):
            self.tag_counts[int(c)] = self.tag_counts.get(int(c), 0) + int(m)
        for (a, b), M in self.pairs.items():
            pa, pb = T[f"paddle_{a}"], T[f"paddle_{b}"]
            ok = (pa >= 0) & (pb >= 0)
            np.add.at(M, (pa[ok].astype(np.int64), pb[ok].astype(np.int64)), 1)
        th = T["theta_deg"]
        ok = np.isfinite(th)
        self.theta_sum += float(th[ok].sum())
        self.h["theta"].add(th[ok])
        self.h["sig_theta"].add(T["sigma_theta_deg"][ok])
        self.h["phi"].add(T["phi_deg"])
        good = np.isfinite(inv_beta)                                     # tracks.py's summary
        self.h["tof"].add(tof[good])
        self.h["s"].add(s[good])
        self.h["inv_beta"].add(inv_beta[good])
        self.h["dt"].add((tof - texp)[good])
        res = np.isfinite(tof) & np.isfinite(s) & ~bad                   # tof_residual and the headline
        self.h["res_d"].add((tof - texp)[res])
        self.h["res_texp"].add(texp[res])
        self.n_poor += int(bad.sum())
        self.n_poor_tof += int((bad & np.isfinite(tof)).sum())
        bok = np.isfinite(beta) & np.isfinite(s)                         # beta, muon energy, lead scan
        b = beta[bok]
        self.h["beta"].add(b)
        self.h["beta_s"].add(s[bok])
        slow = (b > 0) & (b < 1)
        self.h["slow_t"].add(kinetic_energy(b[slow]))
        beta10 = beta_at(10.0)
        self.beta_cnt["gt1"] += int((b > 1).sum())
        self.beta_cnt["lt0"] += int((b < 0).sum())
        self.beta_cnt["ge1"] += int((b >= 1).sum())
        self.beta_cnt["le0"] += int((b <= 0).sum())
        self.beta_cnt["low10"] += int(((b > 0) & (b < beta10)).sum())
        plain = (flags & (mc.TRACK_ADJACENT | mc.TRACK_AMBIGUOUS)) == 0  # energy deposit
        for layer in self.setup.layers:
            for p in layer.paddles:
                sel = plain & (T[f"paddle_{layer.name}"] == p.index)
                self.hgeo[p.name].add(T[f"hgeo_{layer.name}"][sel])
        self._map_add(T, flags)
        self._sample_add(T, run_number)

    def _map_add(self, T, flags):
        ok = (flags & mc.TRACK_ADJACENT) == 0
        setup = self.setup
        for L in setup.layers:
            axes = {p.axis for p in L.paddles}
            if len(axes) != 1:
                continue
            axis = next(iter(axes))
            coord = f"{axis}_{L.name}"
            for M in setup.layers:
                if M is L or len(M.paddles) < 2 or {q.axis for q in M.paddles} == {axis}:
                    continue
                for method in ("timing", "light"):
                    if method == "timing":
                        data = T[coord]
                    else:
                        data = np.full(len(T[coord]), np.nan)
                        for p in L.paddles:
                            sel = T[f"paddle_{L.name}"] == p.index
                            centre = p.x if axis == "x" else p.y
                            data[sel] = centre + p.a_sign * T[f"uamp_{L.name}"][sel]
                    for q in M.paddles:
                        sel = ok & (T[f"paddle_{M.name}"] == q.index) & np.isfinite(data)
                        v = data[sel]
                        acc = self.map.setdefault((L.name, M.name, method, q.name), [0, 0.0, 0.0])
                        acc[0] += int(len(v))
                        acc[1] += float(v.sum())
                        acc[2] += float((v * v).sum())

    def _sample_add(self, T, run_number):
        ok = np.isfinite(T["ax"]) & np.isfinite(T["bx"]) & np.isfinite(T["ay"]) & np.isfinite(T["by"])
        self.n_3d += int(ok.sum())
        if not ok.any():
            return
        rng = np.random.default_rng([3, int(run_number or 0) & 0xFFFFFFFF])
        key = rng.random(len(ok))[ok]
        cols = list(SAMPLE_COLS) + [f"{c}_{nm}" for nm in self.names for c in ("x", "y", "z", "u", "paddle")]
        part = {c: T[c][ok] for c in cols}
        part["key"] = key
        if len(key) > self.k:
            keep = np.argpartition(key, self.k - 1)[:self.k]
            part = {c: v[keep] for c, v in part.items()}
        if self.sample is not None:
            part = {c: np.concatenate([self.sample[c], part[c]]) for c in part}
        if len(part["key"]) > self.k:
            keep = np.argpartition(part["key"], self.k - 1)[:self.k]
            part = {c: v[keep] for c, v in part.items()}
        o = np.argsort(part["key"], kind="stable")
        self.sample = {c: v[o] for c, v in part.items()}

    # ---- reading the sums ----

    def map_rows(self, L, M, method, q):
        n, s1, s2 = self.map.get((L, M, method, q), (0, 0.0, 0.0))
        if n < 1:
            return 0, float("nan"), float("nan")
        m = s1 / n
        if n < 2:
            return n, m, float("nan")
        var = max(s2 - n * m * m, 0.0) / (n - 1)
        return n, m, math.sqrt(var / n)

    def lead_data(self):
        """What leadscan_compare.analyse takes from the data's beta and s (see there)."""
        return lead_data(self.h["beta"], self.h["beta_s"], self.h["slow_t"], self.beta_cnt)

    # ---- file ----

    def save(self, path, info):
        arrays = {}
        for name, f in self.h.items():
            arrays[f"h.{name}"], arrays[f"hs.{name}"] = f.counts, f.state()
        for p, f in self.hgeo.items():
            arrays[f"g.{p}"], arrays[f"gs.{p}"] = f.counts, f.state()
        for (a, b), M in self.pairs.items():
            arrays[f"pair.{a}.{b}"] = M
        if self.sample is not None:
            for c, v in self.sample.items():
                arrays[f"sample.{c}"] = v
        scal = {"n": self.n, "flag_counts": {str(k): v for k, v in self.flag_counts.items()},
                "tag_counts": {str(k): v for k, v in self.tag_counts.items()}, "theta_sum": self.theta_sum,
                "n_poor": self.n_poor, "n_poor_tof": self.n_poor_tof, "beta_cnt": self.beta_cnt, "n_3d": self.n_3d, "k": self.k,
                "names": self.names, "runs": self.runs, "poor": sorted(self.poor_idx),
                "map": [[list(k), v] for k, v in self.map.items()]}
        tmp = f"{path[:-len('.npz')]}.{os.getpid()}.tmp.npz"
        np.savez_compressed(tmp, scalars=np.array(json.dumps(scal)),
                            info=np.array(json.dumps(info, default=mc._json_default)), **arrays)
        os.replace(tmp, path)

    @classmethod
    def load(cls, path, setup):
        with np.load(path, allow_pickle=False) as z:
            scal = json.loads(str(z["scalars"]))
            info = json.loads(str(z["info"]))
            S = cls.__new__(cls)
            S.setup, S.names = setup, scal["names"]
            S.n, S.theta_sum, S.n_poor, S.n_poor_tof = scal["n"], scal["theta_sum"], scal["n_poor"], scal["n_poor_tof"]
            S.flag_counts = {int(k): v for k, v in scal["flag_counts"].items()}
            S.tag_counts = {int(k): v for k, v in scal["tag_counts"].items()}
            S.beta_cnt, S.n_3d, S.k, S.runs = scal["beta_cnt"], scal["n_3d"], scal["k"], scal["runs"]
            S.poor_idx = set(scal["poor"])
            S.map = {tuple(k): v for k, v in scal["map"]}
            S.h = {name: Fine.from_state(z[f"hs.{name}"], z[f"h.{name}"]) for name in GRIDS}
            S.hgeo = {p.name: Fine.from_state(z[f"gs.{p.name}"], z[f"g.{p.name}"]) for p in setup.paddles}
            S.pairs = {}
            for i, la in enumerate(setup.layers):
                for lb in setup.layers[i + 1:]:
                    S.pairs[(la.name, lb.name)] = z[f"pair.{la.name}.{lb.name}"]
            cols = [k[len("sample."):] for k in z.files if k.startswith("sample.")]
            S.sample = {c: z[f"sample.{c}"] for c in cols} if cols else None
        return S, info


def lead_data(beta_h, s_h, slow_t_h, cnt):
    """The data side of leadscan_compare.analyse: number of tracks with a beta and a path, their median path, the
    kinetic energies of those at 0 < beta < 1 (fine log histogram, smallest and largest), and the beta classes."""
    import types
    return types.SimpleNamespace(n=beta_h.total, s_med=s_h.median(), beta=beta_h, slow_t=slow_t_h,
                                 n_slow=slow_t_h.total, t_min=slow_t_h.vmin, t_max=slow_t_h.vmax,
                                 n_ge1=cnt["ge1"], n_le0=cnt["le0"], n_low10=cnt["low10"])


def lead_data_from_arrays(beta, s_cm):
    """lead_data of a tracks.root's beta and s_cm (leadscan_compare.py run by hand on one run)."""
    b, s = np.asarray(beta, dtype=np.float64), np.asarray(s_cm, dtype=np.float64)
    ok = np.isfinite(b) & np.isfinite(s)
    b, s = b[ok], s[ok]
    hb, hs, ht = fine("beta"), fine("beta_s"), fine("slow_t")
    hb.add(b)
    hs.add(s)
    slow = (b > 0) & (b < 1)
    ht.add(kinetic_energy(b[slow]))
    beta10 = beta_at(10.0)
    cnt = {"ge1": int((b >= 1).sum()), "le0": int((b <= 0).sum()), "low10": int(((b > 0) & (b < beta10)).sum())}
    return lead_data(hb, hs, ht, cnt)


def info_path(folder):
    """The file holding a L2 muons folder's info record: track_sums.npz, else tracks.root (older folders)."""
    p = os.path.join(folder, SUMS_FILE)
    return p if os.path.isfile(p) else os.path.join(folder, mc.TRACKS_FILE)


def read_folder_info(folder):
    p = os.path.join(folder, SUMS_FILE)
    if os.path.isfile(p):
        with np.load(p, allow_pickle=False) as z:
            return json.loads(str(z["info"]))
    return mc.read_info(mc.need_file(folder, mc.TRACKS_FILE, "tracks.py"))


def toy_path(folder):
    """The toy expectation of a L2 muons folder: toy.root (several runs), else the tree 'toy' of tracks.root."""
    p = os.path.join(folder, TOY_FILE)
    return p if os.path.isfile(p) else os.path.join(folder, mc.TRACKS_FILE)
