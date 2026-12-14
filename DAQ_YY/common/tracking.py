"""
tracking.py

The straight-track reconstruction of the paddle muon analysis, from L1's physical hits; shared by L2 muons
(tracks.py), the event pictures (event_display.py) and the trident search (L2/trident).

    track_points   the point of every two-end hit the track fit uses (setup [tracks] points: "measured" = L1's
                   measured position, or "inside" = the best estimate inside the paddle), with its errors
    layer_point    one point per layer: side-by-side hits within 5 ns merged (weighted by their signal), or the
                   biggest group of a layer with hits apart
    run_tracks     every track of one run: events with two-end hits in two layers or more (L1), each layer's
                   point, the line fit, angles, path, time of flight, speed
"""

import itertools
import math
import os

import numpy as np

import muon_common as mc


def track_points(Hh, setup, calib):
    """The track point of every two-end hit of L1 (setup [tracks] points), with L1's measured numbers."""
    n = len(Hh["t_ns"])
    out = {"x": Hh["x"].copy(), "y": Hh["y"].copy(), "z": Hh["z"].copy(), "u_meas": Hh["u_meas"],
           "t": Hh["t_cross_ns"], "sx": Hh["sx"].copy(), "sy": Hh["sy"].copy(), "uamp": Hh["uamp"],
           "hgeo": Hh["hgeo"], "hmip": Hh["hmip"], "outside": Hh["outside"].astype(bool),
           "u": np.full(n, np.nan), "u_inside": np.full(n, np.nan)}
    for p in setup.paddles:
        sel = (Hh["paddle"] == p.index) & (Hh["kind"] == mc.HIT_AB)
        if not sel.any():
            continue
        sig_u = mc.position_sigma(calib, p, setup)
        u_meas = Hh["u_meas"][sel]
        u, s_u = mc.track_point(u_meas, p, sig_u, setup)
        out["u"][sel] = u
        out["u_inside"][sel] = mc.position_in_paddle(u_meas, 0.5 * p.length, sig_u)[0]
        out["x"][sel], out["y"][sel], out["z"][sel] = p.point(u)
        along_x = p.axis == "x"
        out["sx"][sel] = s_u if along_x else p.width / math.sqrt(12)
        out["sy"][sel] = p.width / math.sqrt(12) if along_x else s_u
    return out


def best_picks(lis, H, T, setup):
    """{layer index: group} for the layers whose hits form groups apart (AMBIGUOUS): with three layers or more the
    combination giving the smallest chi2 of the line fit; with two any line fits, so {} (the biggest group)."""
    amb = {L.index: len(mc.neighbour_groups(li, H["paddle"], T["t"], T["hgeo"], setup)) for L, li in lis}
    amb = {k: g for k, g in amb.items() if g > 1}
    best, low = {}, np.inf
    for combo in (itertools.islice(itertools.product(*[range(g) for g in amb.values()]), 256)
                  if amb and len(lis) >= 3 else ()):
        P = [layer_point(li, H, T, setup, dict(zip(amb, combo)).get(L.index))[0] for L, li in lis]
        A = {k: np.array([[p[k] if np.isfinite(p[k]) else 1.0 for p in P]]) for k in ("x", "y", "z", "sx", "sy")}
        chi2 = float(mc.fit_lines(A["x"], A["y"], A["z"], A["sx"], A["sy"])["chi2"][0])
        if chi2 < low:
            best, low = dict(zip(amb, combo)), chi2
    return best


def layer_point(idx, H, T, setup, pick=None):
    """One point for the two-end hits `idx` of one layer in one event, and its flags; pick = the group to use
    (default: the biggest)."""
    if len(idx) == 1:
        i = idx[0]
        return {k: T[k][i] for k in ("x", "y", "z", "sx", "sy", "u", "u_meas", "u_inside", "t", "uamp", "hgeo",
                                     "hmip")} | \
            {"paddle": int(H["paddle"][i]), "hit": int(H["hit"][i]), "outside": bool(T["outside"][i])}, 0, [i]
    groups = mc.neighbour_groups(idx, H["paddle"], T["t"], T["hgeo"], setup)
    flags = mc.TRACK_ADJACENT if any(len(g) > 1 for g in groups) else 0
    if len(groups) > 1:
        flags |= mc.TRACK_AMBIGUOUS
    best = groups[pick] if pick is not None else max(groups, key=lambda g: sum(T["hgeo"][j] for j in g))
    w = np.array([T["hgeo"][j] for j in best])
    w = w / w.sum()
    pt = {k: float(np.sum(w * np.array([T[k][j] for j in best]))) for k in ("x", "y", "z", "u", "u_meas", "u_inside",
                                                                            "t")}
    for k in ("uamp", "hmip"):
        vals = np.array([T[k][j] for j in best])
        pt[k] = float(np.nansum(vals * w)) if np.isfinite(vals).any() else float("nan")
    pt["hgeo"] = float(np.sum([T["hgeo"][j] for j in best]))
    if len(best) > 1:   # the point lies between the paddles' centre lines: spread as resolution
        for k, s in (("x", "sx"), ("y", "sy")):
            spread = np.sqrt(np.sum(w * (np.array([T[k][j] for j in best]) - pt[k]) ** 2))
            pt[s] = float(max(np.max([T[s][j] for j in best]), spread))
    else:
        pt["sx"], pt["sy"] = float(T["sx"][best[0]]), float(T["sy"][best[0]])
    i0 = best[0]
    pt.update({"paddle": int(H["paddle"][i0]), "hit": int(H["hit"][i0]),
               "outside": bool(any(T["outside"][j] for j in best))})
    return pt, flags, list(best)


def run_tracks(l1, setup, calib, run_index):
    """The tracks and points of one run from its L1 hits (each layer's point, the track fit, angles, speed)."""
    hp = mc.need_file(l1, mc.L1_FILE, "../../L1/run_l1.py")
    Hh = mc.read_tree(hp, "hits")
    Ev = mc.read_tree(hp, "events", ["event", "t_ns", "n_layers_ab", "tag"])
    nl = len(setup.layers)
    T = track_points(Hh, setup, calib)
    cand = np.where(Ev["n_layers_ab"] >= 2)[0]
    ab_idx = np.where(Hh["kind"] == mc.HIT_AB)[0]
    keep_ev = set(Ev["event"][cand].tolist())
    by_event = {}
    for i in ab_idx:
        e = int(Hh["event"][i])
        if e in keep_ev:
            by_event.setdefault(e, []).append(i)
    n = len(cand)
    cols = {"run": np.full(n, run_index, dtype=np.int32), "event": Ev["event"][cand].astype(np.int64),
            "t_ns": Ev["t_ns"][cand].astype(np.float64), "tag": Ev["tag"][cand].astype(np.int32),
            "flags": np.zeros(n, dtype=np.int32), "n_layers": np.zeros(n, dtype=np.int32)}
    per_layer = {}
    for layer in setup.layers:
        for k in ("paddle", "hit"):
            per_layer[f"{k}_{layer.name}"] = np.full(n, -1, dtype=np.int64 if k == "hit" else np.int32)
        for k in ("x", "y", "z", "u", "u_meas", "u_inside", "t", "sx", "sy", "uamp", "hgeo", "hmip"):
            per_layer[f"{k}_{layer.name}"] = np.full(n, np.nan)
    pts = {k: [] for k in ("run", "event", "track", "layer", "paddle", "hit", "x", "y", "z", "u", "u_meas",
                           "u_inside", "hgeo", "used")}
    poor = [bool((calib.get("paddles", {}).get(p.name) or {}).get("timing_poor")) for p in setup.paddles]
    used_by = [dict() for _ in range(n)]
    bar = mc.Progress(f"Tracks ({os.path.basename(mc.run_folder_of(l1) or l1)})", max(n, 1))
    for row, e in enumerate(cols["event"]):
        idx = by_event.get(int(e), [])
        lis = [(L, [i for i in idx if Hh["layer"][i] == L.index]) for L in setup.layers]
        lis = [(L, li) for L, li in lis if li]
        picks = best_picks(lis, Hh, T, setup)
        for layer, li in lis:
            pt, fl, used = layer_point(li, Hh, T, setup, picks.get(layer.index))
            used_by[row][layer.index] = used
            for i in li:      # every two-end hit of this layer, at its own paddle
                for k, v in (("run", run_index), ("event", int(e)), ("track", row), ("layer", layer.index),
                             ("paddle", int(Hh["paddle"][i])), ("hit", int(Hh["hit"][i])), ("x", T["x"][i]),
                             ("y", T["y"][i]), ("z", T["z"][i]), ("u", T["u"][i]), ("u_meas", T["u_meas"][i]),
                             ("u_inside", T["u_inside"][i]), ("hgeo", T["hgeo"][i]), ("used", 1 if i in used else 0)):
                    pts[k].append(v)
            cols["flags"][row] |= fl | (mc.TRACK_OUTSIDE if pt["outside"] else 0)
            cols["n_layers"][row] += 1
            for k in ("paddle", "hit", "x", "y", "z", "u", "u_meas", "u_inside", "t", "sx", "sy", "uamp", "hgeo",
                      "hmip"):
                per_layer[f"{k}_{layer.name}"][row] = pt[k]
        bar.update(1)
    bar.close()
    cols.update(per_layer)

    names = [layer.name for layer in setup.layers]
    X = np.stack([cols[f"x_{nm}"] for nm in names], axis=1).reshape(n, nl)
    Y = np.stack([cols[f"y_{nm}"] for nm in names], axis=1).reshape(n, nl)
    Z = np.stack([cols[f"z_{nm}"] for nm in names], axis=1).reshape(n, nl)
    SX = np.stack([cols[f"sx_{nm}"] for nm in names], axis=1).reshape(n, nl)
    SY = np.stack([cols[f"sy_{nm}"] for nm in names], axis=1).reshape(n, nl)
    Tt = np.stack([cols[f"t_{nm}"] for nm in names], axis=1).reshape(n, nl)
    fit = mc.fit_lines(X, Y, Z, np.where(np.isfinite(SX), SX, 1.0), np.where(np.isfinite(SY), SY, 1.0))
    theta, phi, sig_theta = mc.direction(fit["bx"], fit["by"], fit["var_bx"], fit["var_by"])
    with np.errstate(invalid="ignore"):
        hi = np.argmax(np.where(np.isfinite(Z), Z, -np.inf), axis=1) if n else np.zeros(0, dtype=int)
        lo = np.argmin(np.where(np.isfinite(Z), Z, np.inf), axis=1) if n else np.zeros(0, dtype=int)
        r = np.arange(n)
        dz = Z[r, hi] - Z[r, lo]
        s = dz * np.sqrt(1 + fit["bx"] ** 2 + fit["by"] ** 2)
        tof = Tt[r, lo] - Tt[r, hi]
        for row in range(n):    # the time of flight uses the highest and the lowest layer: a poor paddle there
            if any(poor[int(Hh["paddle"][j])] for L in {int(hi[row]), int(lo[row])} for j in used_by[row].get(L, [])):
                cols["flags"][row] |= mc.TRACK_POOR_TIME
        bad = (cols["flags"] & mc.TRACK_POOR_TIME) != 0
        beta = np.where(bad, np.nan, s / (mc.C_CM_PER_NS * tof))
        inv_beta = np.where(bad, np.nan, mc.C_CM_PER_NS * tof / s)
    cols.update({"ax": fit["ax"], "ay": fit["ay"], "z0": fit["z0"], "bx": fit["bx"], "by": fit["by"],
                 "theta_deg": theta, "phi_deg": phi,
                 "sigma_theta_deg": sig_theta, "chi2": fit["chi2"], "ndf": fit["ndf"].astype(np.int32),
                 "s_cm": s, "tof_ns": tof, "tof_expected_ns": s / mc.C_CM_PER_NS, "beta": beta,
                 "inv_beta": inv_beta})
    cols = {k: (np.asarray(v, dtype=np.float64) if np.asarray(v).dtype.kind == "f" else np.asarray(v))
            for k, v in cols.items()}
    ints = ("event", "track", "hit")
    pts = {k: np.asarray(v, dtype=np.int64 if k in ints else
                         (np.int32 if k in ("run", "layer", "paddle", "used") else np.float64)) for k, v in pts.items()}
    return cols, pts

