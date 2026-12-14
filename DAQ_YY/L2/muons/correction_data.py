"""
correction_data.py  -  the tracks the correction works on

    read_runs(folder)   the clean two-layer tracks of an L2 muons folder (tracks.root of tracks.py, one run or several),
                        with each run's L1 hits (pulse heights) and calibration, and its L0 edge table (every two-end
                        hit: the ESC maps); only read
    blur_sim(...)       Geant4 tracks (SJTU_TOFmeter slow_muon_tof output) with their truth, blurred like the run:
                        the run's paddle constants and fitted resolution, random cable constants
Clean track = track flags 0: one paddle per layer, read at both ends, no point more than 3 sigma beyond its paddle's
end.
"""

import glob
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
COMMON = os.path.normpath(os.path.join(HERE, os.pardir, os.pardir, "common"))
if COMMON not in sys.path:
    sys.path.insert(0, COMMON)
import muon_common as mc  # noqa: E402
import correction_model as cm  # noqa: E402

KIND = "correction"                      # the correction's folder inside the L2 muons folder
SIM_DIR = "/data/data/jiancheng/SJTU_TOFmeter-work/output/slow_muon_tof"
DEFAULT_SIM = os.path.join(SIM_DIR, "expacs_c0")      # no concrete above: its effect is unknown (2026-12-11)
SIM_PITCH_CM = 4.0                       # the simulation's bars (real: 4.2 cm, 2 mm gaps)
SIM_FIRST_CM = -16.0


def muons_folder(path):
    """The L2 muons folder (with tracks.root) of a path: the folder itself, its correction/ folder, or a run (its
    runNNNNN/L2/muons)."""
    p = os.path.realpath(os.path.expanduser(path))
    if not os.path.exists(p):
        sys.exit(f"ERROR: no such file or folder: {p}")
    if os.path.basename(p) == KIND and os.path.isfile(os.path.join(os.path.dirname(p), mc.TRACKS_FILE)):
        p = os.path.dirname(p)
    if os.path.isdir(p) and os.path.isfile(os.path.join(p, mc.TRACKS_FILE)):
        return p
    folder = os.path.join(mc.level_of(p, "L2"), "muons")
    if not os.path.isfile(os.path.join(folder, mc.TRACKS_FILE)):
        sys.exit(f"ERROR: no muon tracks in {folder} (no {mc.TRACKS_FILE}): run run_muons.py first")
    return folder


class Paddles:
    """The paddles' geometry (cm.Geometry) and their L1 constants, indexed by the setup's paddle index."""

    def __init__(self, geom, v, sigma_l0, sqrt_g, atten, mip, l0_offsets, layer_names):
        self.geom = geom
        self.v, self.sigma_l0, self.sqrt_g = v, sigma_l0, sqrt_g
        self.atten, self.mip, self.l0_offsets = atten, mip, l0_offsets
        self.layer_names = layer_names                       # (top, middle)
        self.top = np.where(geom.layer == 0)[0]
        self.middle = np.where(geom.layer == 1)[0]

    @property
    def names(self):
        return self.geom.names

    def __len__(self):
        return len(self.geom)

    def with_geometry(self, geom):
        q = Paddles.__new__(Paddles)
        q.__dict__.update(self.__dict__)
        q.geom = geom
        return q


class TrackSet:
    """One row per clean track: paddles, measured points, pulse heights, time of flight (as measured, no cable
    constants); simulation sets also carry .truth."""

    def __init__(self, **cols):
        self.__dict__.update(cols)
        self.truth = cols.get("truth")

    def __len__(self):
        return len(self.tof)

    def subset(self, sel):
        cols = {}
        for k, v in self.__dict__.items():
            if isinstance(v, np.ndarray) and len(v) == len(self.tof):
                cols[k] = v[sel]
            elif k == "truth" and v is not None:
                cols[k] = {tk: (tv[sel] if isinstance(tv, np.ndarray) and len(tv) == len(self.tof) else tv)
                           for tk, tv in v.items()}
            else:
                cols[k] = v
        return TrackSet(**cols)


def layer_names(setup):
    """(top, middle): the setup's two layers, highest first."""
    if len(setup.layers) != 2:
        sys.exit(f"ERROR: the correction needs exactly two layers; the setup has {len(setup.layers)}")
    hi, lo = sorted(setup.layers, key=lambda layer: -layer.z)
    return hi.name, lo.name


def run_paddles(setup, calib):
    top, middle = layer_names(setup)
    names, layer, x, y, z, along, a, length, width = ([] for _ in range(9))
    v, sig, sg, att, mip = ([] for _ in range(5))
    cal = calib.get("paddles", {})
    for p in setup.paddles:
        names.append(p.name)
        layer.append(0 if p.layer.name == top else 1 if p.layer.name == middle else -1)
        x.append(p.x)
        y.append(p.y)
        z.append(p.z)
        along.append(p.axis == "x")
        a.append(p.a_sign)
        length.append(p.length)
        width.append(p.width)
        c = cal.get(p.name, {})
        v.append(float(c.get("v_eff_cm_per_ns", setup.calibration["v_eff_cm_per_ns"])))
        sig.append(float(mc.position_sigma(calib, p, setup)))
        sg.append(math.sqrt(float(c.get("gain_ratio_A_over_B") or 1.0)))
        att.append(float(c.get("attenuation_cm") or np.nan))
        mip.append(float(c.get("mip_adc") or np.nan))
    geom = cm.Geometry(names, layer, x, y, z, along, a, length, width)
    quoted = calib.get("tof", {}).get("paddle_offsets_ns", {}) or {}
    l0_off = np.array([float(quoted.get(nm, np.nan)) for nm in names])
    return Paddles(geom, np.array(v), np.array(sig), np.array(sg), np.array(att), np.array(mip), l0_off,
                   (top, middle))


def l0_edges(setup, calib, H):
    """Each paddle's two-end hits as L1's edge fit used them (L0's edge table; ../../L1/l1_plots.py
    tdiff_resolution_<paddle>: sqrt(hA hB) above the paddle's speed cut, inside the fit range) with that fit's box:
    {paddle index: dict with tdiff (ns), u (cm, L1's u = -(v/2)(tdiff - offset)), lo, hi, sigma, background, range,
    cut, v, offset}."""
    out = {}
    cal = calib.get("paddles", {})
    for p in setup.paddles:
        c = cal.get(p.name, {})
        if not str(c.get("tdiff_status", "")).startswith("fitted"):
            continue
        sel = (H["paddle"] == p.index) & (H["kind"] == mc.HIT_AB)
        td = H["tdiff_ns"][sel].astype(np.float64)
        cut = c.get("speed_cut_adc")
        if cut:
            td = td[np.sqrt(H["hA"][sel] * H["hB"][sel]) > cut]
        r0, r1 = (float(x) for x in c["tdiff_fit_range_ns"])
        td = td[(td >= r0) & (td <= r1)]
        v, off = float(c["v_eff_cm_per_ns"]), float(c.get("tdiff_offset_ns", 0.0))
        out[p.index] = {"tdiff": td, "u": -0.5 * v * (td - off), "lo": float(c["tdiff_lo_ns"]),
                        "hi": float(c["tdiff_hi_ns"]), "sigma": float(c["tdiff_sigma_ns"]),
                        "background": float(c["tdiff_background"]), "range": (r0, r1), "cut": cut, "v": v,
                        "offset": off, "name": p.name}
    return out


def read_run(l0, l1, calib_path, T, rows_all):
    """The clean tracks of one run and its paddles (with each paddle's edge hits and ESC map: pads.l0_edges,
    pads.esc_maps). T: the run's tracks (its rows of tracks.root, rows_all: their row numbers there).
    Returns (TrackSet, Paddles, setup, calib)."""
    setup = mc.setup_of(l0)
    calib = mc.read_json(calib_path)
    pads = run_paddles(setup, calib)
    t, m = pads.layer_names
    ok = (T["flags"] == 0) & (T["n_layers"] == 2) & np.isfinite(T["tof_ns"]) & (T[f"paddle_{t}"] >= 0) & \
        (T[f"paddle_{m}"] >= 0) & np.isfinite(T[f"u_meas_{t}"]) & np.isfinite(T[f"u_meas_{m}"])
    if [p.index for p in setup.paddles] != list(range(len(pads))):
        sys.exit("ERROR: the setup's paddle indices are not 0, 1, 2, ... in order")
    E = mc.read_tree(os.path.join(l0, mc.L0_FILE), "edges", ["paddle", "tdiff_ns", "hA", "hB"])
    E = {"paddle": E["paddle"], "kind": np.full(len(E["paddle"]), mc.HIT_AB), "tdiff_ns": E["tdiff_ns"],
         "hA": E["hA"].astype(np.float64), "hB": E["hB"].astype(np.float64)}
    pads.l0_edges = l0_edges(setup, calib, E)
    del E
    pads.esc_maps = {p: cm.EdgeSquareMap(e["u"], 0.5 * pads.geom.length[p], pads.sigma_l0[p])
                     for p, e in pads.l0_edges.items()}
    rows = np.where(ok)[0]
    H = mc.read_tree(os.path.join(l1, mc.L1_FILE), "hits", ["hit", "hA", "hB"])
    hit_t, hit_m = T[f"hit_{t}"][rows].astype(np.int64), T[f"hit_{m}"][rows].astype(np.int64)
    ht, hm = np.searchsorted(H["hit"], hit_t), np.searchsorted(H["hit"], hit_m)     # the hits' rows in l1.root
    if not (np.array_equal(H["hit"][ht], hit_t) and np.array_equal(H["hit"][hm], hit_m)):
        sys.exit(f"ERROR: the tracks' hits are not all in {os.path.join(l1, mc.L1_FILE)}: redo L2 muons")
    ts = TrackSet(row=np.asarray(rows_all)[rows].astype(np.int64), event=T["event"][rows].astype(np.int64),
                  pid_t=T[f"paddle_{t}"][rows].astype(np.int64), pid_m=T[f"paddle_{m}"][rows].astype(np.int64),
                  um_t=T[f"u_meas_{t}"][rows].astype(np.float64), um_m=T[f"u_meas_{m}"][rows].astype(np.float64),
                  ha_t=np.maximum(H["hA"][ht], 1.0), hb_t=np.maximum(H["hB"][ht], 1.0),
                  ha_m=np.maximum(H["hA"][hm], 1.0), hb_m=np.maximum(H["hB"][hm], 1.0),
                  tof=T["tof_ns"][rows].astype(np.float64), theta_l0=T["theta_deg"][rows], s_l0=T["s_cm"][rows],
                  truth=None, n_all=len(T["event"]))
    return ts, pads, setup, calib


def read_runs(folder):
    """The clean tracks of an L2 muons folder (tracks.py: one run or several), read one run at a time: the tracks
    joined (column run = the run's line in runs.txt, row = its row in tracks.root); the paddles' constants averaged
    over the runs, weighted by each paddle's edge hits; each paddle's edge hits pooled along the paddle (each run's
    own calibration puts its box ends at the paddle ends) and its ESC map made from all of them. The runs share the
    setup. Returns (TrackSet, Paddles, setup, calib of the first run)."""
    tp = os.path.join(folder, mc.TRACKS_FILE)
    info = mc.read_info(tp)
    l0s, l1s, cals = ([mc.current_path(p) for p in info[k]] for k in ("l0_folders", "l1_folders", "calibrations"))
    t, m = layer_names(mc.setup_of(folder))
    cols = ["run", "event", "flags", "n_layers", "tof_ns", f"paddle_{t}", f"paddle_{m}", f"u_meas_{t}",
            f"u_meas_{m}", f"hit_{t}", f"hit_{m}", "theta_deg", "s_cm"]
    T = mc.read_tree(tp, "tracks", cols)

    def one(k):
        sel = np.where(T["run"] == k)[0]
        return read_run(l0s[k], l1s[k], cals[k], {c: T[c][sel] for c in cols}, sel)

    if len(l0s) == 1:
        ts, pads, setup, calib = one(0)
        ts.run = np.zeros(len(ts), dtype=np.int64)
        return ts, pads, setup, calib
    parts, pads_list, setup0, calib0 = [], [], None, None
    for k, l0 in enumerate(l0s):
        ts, pads, setup, calib = one(k)
        if setup0 is None:
            setup0, calib0 = setup, calib
        elif setup.path != setup0.path:
            sys.exit(f"ERROR: {l0} was analysed with the setup {setup.name}, the first run with {setup0.name}: "
                     "runs of one dataset must share the setup")
        ts.run = np.full(len(ts), k, dtype=np.int64)
        parts.append(ts)
        pads_list.append(pads)
        name = os.path.basename(mc.run_folder_of(l0) or l0)
        print(f"  {name}: {len(ts)} clean tracks of {ts.n_all}", flush=True)
    keys = [k for k, v in parts[0].__dict__.items() if isinstance(v, np.ndarray) and len(v) == len(parts[0].tof)]
    cols = {k: np.concatenate([getattr(t, k) for t in parts]) for k in keys}
    ts = TrackSet(**cols, truth=None, n_all=sum(t.n_all for t in parts))
    pads = pads_list[0].with_geometry(pads_list[0].geom)
    n_pad = len(pads)
    w = np.array([[len(q.l0_edges[p]["u"]) if p in q.l0_edges else 0 for p in range(n_pad)] for q in pads_list],
                 dtype=float)                                         # (runs, paddles): each paddle's edge hits
    ws = np.maximum(w.sum(axis=0), 1.0)
    for name in ("v", "sigma_l0", "sqrt_g", "atten", "mip", "l0_offsets"):
        vals = np.array([getattr(q, name) for q in pads_list])
        good = np.isfinite(vals) & (w > 0)
        setattr(pads, name, np.where(good.any(axis=0),
                                     np.nansum(np.where(good, vals * w, 0.0), axis=0) / np.maximum(
                                         np.sum(np.where(good, w, 0.0), axis=0), 1.0), vals[0]))
    pads.l0_edges = {}
    for p in range(n_pad):
        have = [q.l0_edges[p] for q in pads_list if p in q.l0_edges]
        if not have:
            continue
        u = np.concatenate([e["u"] for e in have])
        v = float(pads.v[p])
        off = float(np.average([e["offset"] for e in have], weights=[len(e["u"]) for e in have]))
        half = 0.5 * float(pads.geom.length[p])
        sig_u = float(np.average([0.5 * e["v"] * e["sigma"] for e in have], weights=[len(e["u"]) for e in have]))
        pads.l0_edges[p] = {"tdiff": off - 2.0 * u / v, "u": u, "lo": off - 2.0 * half / v, "hi": off + 2.0 * half / v,
                            "sigma": 2.0 * sig_u / v, "range": have[0]["range"],
                            "background": float(np.average([e["background"] for e in have],
                                                           weights=[len(e["u"]) for e in have])),
                            "cut": have[0]["cut"], "v": v, "offset": off, "name": have[0]["name"]}
    pads.esc_maps = {p: cm.EdgeSquareMap(e["u"], 0.5 * pads.geom.length[p], pads.sigma_l0[p])
                     for p, e in pads.l0_edges.items()}
    return ts, pads, setup0, calib0


# =====================================================================
# simulation
# =====================================================================

def sim_geometry(pads):
    """The simulation's paddles: the run's paddles (names, ends, constants) at the simulation's positions (9 bars per
    layer, 4.0 cm pitch from -16 cm; top layer z 70.1, middle 40.1 cm): the k-th top paddle by y is bar k."""
    g = pads.geom
    x, y, z = g.x.copy(), g.y.copy(), g.z.copy()
    for ids, coord in ((pads.top, "y"), (pads.middle, "x")):
        order = ids[np.argsort((g.y if coord == "y" else g.x)[ids])]
        for k, pid in enumerate(order):
            pos = SIM_FIRST_CM + SIM_PITCH_CM * k
            if coord == "y":
                y[pid], x[pid] = pos, 0.0
            else:
                x[pid], y[pid] = pos, 0.0
    z[pads.top] = 70.1
    z[pads.middle] = 40.1
    geom = cm.Geometry(g.names, g.layer, x, y, z, g.along_x, g.a_sign, g.length, g.width)
    bars = {0: pads.top[np.argsort(g.y[pads.top])], 1: pads.middle[np.argsort(g.x[pads.middle])]}
    return geom, bars


def read_geant4(folder, threshold=0.6):
    """The simulated two-layer tracks: one bar above threshold (MeV) per layer, both crossed by the primary muon.
    Returns a dict of arrays (bar ids, deposits, energy-weighted points, first-deposit times, top kinetic energy)."""
    files = sorted(glob.glob(os.path.join(folder, "slow_*.root")))
    if not files:
        sys.exit(f"ERROR: no slow_*.root in {folder}")
    rows = []
    for path in files:
        f = mc.ROOT.TFile.Open(path)
        for ev in f.Get("events"):
            top = [i for i in range(len(ev.bar_st)) if ev.bar_st[i] == 0 and ev.bar_e[i] > threshold]
            mid = [i for i in range(len(ev.bar_st)) if ev.bar_st[i] == 1 and ev.bar_e[i] > threshold]
            if len(top) != 1 or len(mid) != 1:
                continue
            a, b = top[0], mid[0]
            if int(ev.prim_top) != int(ev.bar_id[a]) or int(ev.prim_mid) != int(ev.bar_id[b]):
                continue                    # the primary's own bars (see ../slow_muons/slow_muon_compare.py)
            if ev.bar_z[a] <= ev.bar_z[b]:
                continue
            rows.append((int(ev.bar_id[a]), int(ev.bar_id[b]), ev.bar_e[a], ev.bar_e[b], ev.bar_x[a], ev.bar_y[a],
                         ev.bar_z[a], ev.bar_x[b], ev.bar_y[b], ev.bar_z[b], ev.bar_t[a], ev.bar_t[b],
                         float(ev.top_ke)))
        f.Close()
    arr = np.array(rows, dtype=np.float64)
    keys = ("bar_t", "bar_m", "e_t", "e_m", "xt", "yt", "zt", "xm", "ym", "zm", "tt", "tm", "ke")
    out = {k: arr[:, i] for i, k in enumerate(keys)}
    out["bar_t"] = out["bar_t"].astype(np.int64)
    out["bar_m"] = out["bar_m"].astype(np.int64)
    out["files"] = len(files)
    return out


def sim_esc_maps(ts, pads, scales, truth_split, seed, n=30000):
    """The simulation's ESC maps, made like the run's: from hits spread evenly along each paddle (all the muons that
    cross it, as L0's edge table holds them; the clean tracks' own points are not even, the two-layer acceptance falls towards the
    ends), blurred with the paddle's simulated resolution (the median over its tracks' hits); window from L1's sigma."""
    rng = np.random.default_rng(seed + 7)
    maps = {}
    for p in range(len(pads)):
        sig = [cm.hit_errors(truth_split, scales[p], pads.v[p], pads.sqrt_g[p], ha[pid == p], hb[pid == p])[0]
               for pid, ha, hb in ((ts.pid_t, ts.ha_t, ts.hb_t), (ts.pid_m, ts.ha_m, ts.hb_m)) if np.any(pid == p)]
        if not sig or not np.isfinite(scales[p]):
            continue
        half = 0.5 * float(pads.geom.length[p])
        u = rng.uniform(-half, half, n) + rng.normal(0.0, float(np.median(np.concatenate(sig))), n)
        maps[p] = cm.EdgeSquareMap(u, half, pads.sigma_l0[p])
    return maps


def blur_sim(raw, pads, scales, truth_split, seed, offset_sigma=0.08, common=-0.05):
    """Measure the Geant4 tracks like the run. scales: each paddle's fitted resolution scale for truth_split.
    Light at each end from the deposit (MIP-normalised to the paddle's muon peak) and the paddle's attenuation and
    gain ratio; end-time errors from cm.hit_errors(truth_split); random cable constants (sigma offset_sigma, top mean
    0, middle mean `common`). Returns (TrackSet with .truth, Paddles with the simulation's geometry)."""
    geom, bars = sim_geometry(pads)
    sp = pads.with_geometry(geom)
    sp.l0_edges, sp.esc_maps = None, None          # the simulation's own ESC maps: sim_esc_maps below
    rng = np.random.default_rng(seed)
    o = rng.normal(0.0, offset_sigma, len(pads))
    o[pads.top] -= o[pads.top].mean()
    o[pads.middle] += common - o[pads.middle].mean()
    fit = mc.moyal_fit(np.concatenate([raw["e_t"], raw["e_m"]]))
    mip_sim = fit["mpv"] if fit else float(np.median(raw["e_t"]))
    pid_t, pid_m = bars[0][raw["bar_t"]], bars[1][raw["bar_m"]]
    u_t = geom.a_sign[pid_t] * (raw["xt"] - geom.x[pid_t])          # top paddles along x
    u_m = geom.a_sign[pid_m] * (raw["ym"] - geom.y[pid_m])          # middle paddles along y
    dx, dy, dz = raw["xt"] - raw["xm"], raw["yt"] - raw["ym"], raw["zt"] - raw["zm"]
    s_true = np.sqrt(dx * dx + dy * dy + dz * dz)
    tof_true = raw["tm"] - raw["tt"]
    meas = {}
    for key, pid, u, e in (("t", pid_t, u_t, raw["e_t"]), ("m", pid_m, u_m, raw["e_m"])):
        lam = np.where(np.isfinite(pads.atten[pid]), pads.atten[pid], 30.0)
        mip = np.where(np.isfinite(pads.mip[pid]), pads.mip[pid], 1000.0)
        h = mip * e / mip_sim
        ha = h * np.exp(u / lam) * pads.sqrt_g[pid]
        hb = h * np.exp(-u / lam) / pads.sqrt_g[pid]
        _, _, _, sa2, sb2 = cm.hit_errors(truth_split, scales[pid], pads.v[pid], pads.sqrt_g[pid], ha, hb)
        ea = rng.normal(0.0, 1.0, len(u)) * np.sqrt(sa2)
        eb = rng.normal(0.0, 1.0, len(u)) * np.sqrt(sb2)
        meas[key] = {"um": u - 0.5 * pads.v[pid] * (ea - eb), "dt": 0.5 * (ea + eb), "ha": ha, "hb": hb}
    tof = tof_true + (o[pid_m] - o[pid_t]) + meas["m"]["dt"] - meas["t"]["dt"]
    keep = (np.abs(meas["t"]["um"]) <= 0.5 * geom.length[pid_t] + 3 * pads.sigma_l0[pid_t]) & \
        (np.abs(meas["m"]["um"]) <= 0.5 * geom.length[pid_m] + 3 * pads.sigma_l0[pid_m])
    truth = {"u_top": u_t, "u_middle": u_m, "s": s_true, "theta": np.degrees(np.arctan2(np.hypot(dx, dy), dz)),
             "kappa": cm.C_CM_PER_NS * tof_true / s_true, "ke": raw["ke"], "offsets": o, "split": truth_split,
             "mip_sim_mev": mip_sim, "n_generated": len(u_t)}
    ts = TrackSet(row=np.arange(len(u_t)), event=np.arange(len(u_t)), pid_t=pid_t, pid_m=pid_m,
                  um_t=meas["t"]["um"], um_m=meas["m"]["um"], ha_t=meas["t"]["ha"], hb_t=meas["t"]["hb"],
                  ha_m=meas["m"]["ha"], hb_m=meas["m"]["hb"], tof=tof, truth=truth, n_all=len(u_t))
    ts = ts.subset(keep)
    sp.esc_maps = sim_esc_maps(ts, sp, scales, truth_split, seed)
    return ts, sp
