"""
correction_fit.py  -  one run (or simulation) through the correction, for one way of sharing the time error

run_split(tracks, paddles, split) does, in order:
    1 each paddle's true position density and resolution scale (fit_position_prior), from the measured points
    2 each hit's errors with that scale: sigma_u, and for the time the coupling rho and Var(dt | du)
    3 each track's point posteriors: with the unfolded densities and with flat ones (same resolution)
    4 the speed: the cable constants, the timing core and tail and the speed distribution (maximum likelihood from
      three starting bulk speeds), and the scan of the time zero; also with no cable constants (zero, as L1 and tracks.py)
    5 each track's estimates: unfolded priors (also with zero offsets), the map, ECP and ESC
Returns a SplitResult: the fits, the estimates per algorithm, and the numbers for the data test.
"""

import numpy as np

import correction_model as cm

ALGORITHMS = ("measured", "ecp", "esc", "unfolded", "map")
ALGO_TEXT = {"measured": "as measured", "ecp": "ECP (edge cell projection)", "esc": "ESC (edge square correction)",
             "unfolded": "priors unfolded from the run", "map": "distribution-preserving map",
             "unfolded_zero": "unfolded, no cable constants"}
MIN_HITS = 50


class SplitResult:
    def __init__(self, split):
        self.split = split
        self.priors = {}
        self.est = {}


def speed_text(fit):
    lo, hi = fit.common_err
    err = "" if fit.profile is None else \
        f" (-{1000 * (fit.common - lo) if lo is not None else float('nan'):.1f} " \
        f"+{1000 * (hi - fit.common) if hi is not None else float('nan'):.1f})"
    return (f"time zero (cable level middle - top) {1000 * fit.common:+.1f} ps{err}; timing core x {fit.lam_median:.3f} (median of the paddles), "
            f"tail {100 * fit.eps:.2f} % at {fit.w:.1f} x the core; bulk {100 * fit.share(1.0, cm.BULK_MAX - 1e-9):.2f} % "
            f"at 1/beta {fit.kappa_bulk:.4f}, {100 * fit.share(cm.KAPPA_SLOW):.2f} % {cm.SLOW_TEXT}, "
            f"{100 * fit.share(hi=0):.2f} % going up ({fit.iterations} iterations)")


def run_split(ts, pads, split, log=print, profile=True):
    geom = pads.geom
    n_pad = len(pads)
    r = SplitResult(split)
    r.geom_length, r.layer = geom.length, geom.layer
    n = len(ts)
    rel = {"t": cm.relative_sigma(split, pads.v[ts.pid_t], pads.sqrt_g[ts.pid_t], ts.ha_t, ts.hb_t),
           "m": cm.relative_sigma(split, pads.v[ts.pid_m], pads.sqrt_g[ts.pid_m], ts.ha_m, ts.hb_m)}
    hits = {"t": (ts.pid_t, ts.um_t), "m": (ts.pid_m, ts.um_m)}
    # 1 positions per paddle
    for p in range(n_pad):
        key = "t" if geom.layer[p] == 0 else "m"
        pid, um = hits[key]
        sel = pid == p
        if sel.sum() < MIN_HITS:
            continue
        span = geom.length[p] + 6.0 * pads.sigma_l0[p]
        scale0 = pads.sigma_l0[p] / float(np.median(rel[key][sel]))
        r.priors[p] = cm.fit_position_prior(um[sel], rel[key][sel], geom.length[p], span, scale0)
    r.scales = np.array([r.priors[p].scale if p in r.priors else np.nan for p in range(n_pad)])
    r.sigma_u_median = np.full(n_pad, np.nan)
    for p, pp in r.priors.items():
        key = "t" if geom.layer[p] == 0 else "m"
        r.sigma_u_median[p] = pp.scale * float(np.median(rel[key][hits[key][0] == p]))
    r.loglik_positions = float(sum(pp.loglik for pp in r.priors.values()))
    log(f"  [{split}] position densities and resolutions fitted for {len(r.priors)} paddles "
        f"(log-likelihood {r.loglik_positions:.1f})")
    # 2 errors per hit
    sig_t, rho_t, vc_t, _, _ = cm.hit_errors(split, r.scales[ts.pid_t], pads.v[ts.pid_t], pads.sqrt_g[ts.pid_t],
                                             ts.ha_t, ts.hb_t)
    sig_m, rho_m, vc_m, _, _ = cm.hit_errors(split, r.scales[ts.pid_m], pads.v[ts.pid_m], pads.sqrt_g[ts.pid_m],
                                             ts.ha_m, ts.hb_m)
    r.hit = {"sigma_t": sig_t, "sigma_m": sig_m, "rho_t": rho_t, "rho_m": rho_m, "vc_t": vc_t, "vc_m": vc_m}
    # 3 point posteriors
    lpt = cm.LayerPoints(ts.pid_t, ts.um_t, sig_t, r.priors)
    lpm = cm.LayerPoints(ts.pid_m, ts.um_m, sig_m, r.priors)
    tm = cm.TrackModel(geom, ts.pid_t, ts.pid_m, ts.um_t, ts.um_m, lpt.nodes, lpm.nodes, rho_t, rho_m, vc_t, vc_m,
                       ts.tof)
    r.points_only = {"u_top": lpt.mean, "u_middle": lpm.mean, "u_top_sd": lpt.sd, "u_middle_sd": lpm.sd}
    # 4 speed
    r.fit = cm.profile_time_zero(tm, n_pad, pads.top, pads.middle) if profile else \
        cm.fit_speed_best(tm, n_pad, pads.top, pads.middle)
    log(f"  [{split}] {speed_text(r.fit)}")
    r.fit0 = cm.fit_speed_best(tm, n_pad, pads.top, pads.middle, fix_offsets=True)
    log(f"  [{split}] no cable constants: {speed_text(r.fit0)}; log-likelihood {r.fit0.loglik - r.fit.loglik:+.1f} "
        f"against the fitted constants")
    # 5 estimates
    r.est["unfolded"], wt, wm, wk = cm.track_estimates(tm, r.fit)
    r.est["unfolded_zero"] = cm.track_estimates(tm, r.fit0)[0]
    u = r.est["unfolded"]
    ut = cm.triple_goal(u["u_top"], tm.nodes_t, wt, ts.pid_t)
    um = cm.triple_goal(u["u_middle"], tm.nodes_m, wm, ts.pid_m)
    s, th = cm.path_and_zenith(geom, ts.pid_t, ut, ts.pid_m, um)
    k = cm.triple_goal(u["kappa"] - 2 * u["p_up"], r.fit.grid[None, :], wk, np.zeros(n, dtype=np.int64), gap=(-1, 1))
    r.est["map"] = {"u_top": ut, "u_middle": um, "s": s, "theta": th, "kappa": k, "beta": 1.0 / k}
    s0, th0 = cm.path_and_zenith(geom, ts.pid_t, ts.um_t, ts.pid_m, ts.um_m)
    off = r.fit.o[ts.pid_m] - r.fit.o[ts.pid_t]
    k0 = cm.C_CM_PER_NS * ts.tof / s0
    k1 = cm.C_CM_PER_NS * (ts.tof - off) / s0
    with np.errstate(divide="ignore", invalid="ignore"):
        r.est["measured"] = {"u_top": ts.um_t, "u_middle": ts.um_m, "s": s0, "theta": th0, "kappa": k1,
                             "beta": 1 / k1, "kappa_zero": k0, "beta_zero": 1 / k0}
    r.est["ecp"] = ecp_estimates(ts, geom, r.fit)
    r.est["esc"] = esc_estimates(ts, geom, r.fit, esc_maps(ts, pads))
    # the data test: time of flight minus what the points predict for a muon at c (no time used for the points)
    r.test = {"measured": ts.tof - off - s0 / cm.C_CM_PER_NS,
              "corrected": ts.tof - off - tm.m_mean - tm.b_mean, "shift": tm.b_mean,
              "path": ts.tof - off - tm.m_mean}
    r.tm_m_mean = tm.m_mean
    r.loglik_total = r.loglik_positions + r.fit.loglik
    log(f"  [{split}] done: log-likelihood positions {r.loglik_positions:.1f} + time of flight {r.fit.loglik:.1f}")
    return r


def moved_estimates(ts, geom, fit, ut, um):
    """Path and zenith between moved points, and 1/beta = the time of flight (minus the fitted cable constants) over
    that path: only the path changes 1/beta, the times are not touched (ECP, ESC)."""
    s, th = cm.path_and_zenith(geom, ts.pid_t, ut, ts.pid_m, um)
    k = cm.C_CM_PER_NS * (ts.tof - (fit.o[ts.pid_m] - fit.o[ts.pid_t])) / s
    with np.errstate(divide="ignore"):
        return {"u_top": ut, "u_middle": um, "s": s, "theta": th, "kappa": k, "beta": 1 / k}


def ecp_estimates(ts, geom, fit):
    """ECP (edge cell projection): the measured points near the paddle ends moved by cm.edge_cell_projection."""
    return moved_estimates(ts, geom, fit, cm.edge_cell_projection(ts.um_t, 0.5 * geom.length[ts.pid_t]),
                           cm.edge_cell_projection(ts.um_m, 0.5 * geom.length[ts.pid_m]))


def esc_maps(ts, pads):
    """Each paddle's ESC map (cm.EdgeSquareMap), pads.esc_maps: the run's from all its two-end hits (L0's edge table, read_run),
    the simulation's from hits spread evenly along each paddle (correction_data.sim_esc_maps); without either, from
    these tracks' own points. The window is the paddle's L1 edge width."""
    if getattr(pads, "esc_maps", None):
        return pads.esc_maps
    maps = {}
    for p in range(len(pads)):
        u = np.concatenate([ts.um_t[ts.pid_t == p], ts.um_m[ts.pid_m == p]])
        if len(u) >= MIN_HITS:
            maps[p] = cm.EdgeSquareMap(u, 0.5 * pads.geom.length[p], pads.sigma_l0[p])
    return maps


def esc_estimates(ts, geom, fit, maps):
    """ESC (edge square correction): each measured point through its paddle's map (esc_maps)."""
    ut, um = ts.um_t.copy(), ts.um_m.copy()
    for p, f in maps.items():
        st, sm = ts.pid_t == p, ts.pid_m == p
        ut[st], um[sm] = f(ts.um_t[st]), f(ts.um_m[sm])
    return moved_estimates(ts, geom, fit, ut, um)


def metrics(ts, r, algos=ALGORITHMS):
    """Numbers of each algorithm against the truth (simulation) or the bounds alone (data)."""
    out = {}
    g = None
    for a in algos:
        e = r.est[a]
        m = {}
        lt = np.abs(e["u_top"]) > 0.5 * _length(ts, "t", r)
        lm = np.abs(e["u_middle"]) > 0.5 * _length(ts, "m", r)
        m["beyond"] = float(np.mean(lt | lm))
        m["faster"] = float(np.mean(np.abs(e["kappa"]) < 1.0))
        m["up"] = float(np.mean(e["kappa"] < 0.0))
        m["theta_median"] = float(np.median(e["theta"]))
        m["s_median"] = float(np.median(e["s"]))
        m["kappa_median"] = float(np.median(e["kappa"]))
        if ts.truth is not None:
            t = ts.truth
            du = np.concatenate([e["u_top"] - t["u_top"], e["u_middle"] - t["u_middle"]])
            ut = np.concatenate([t["u_top"], t["u_middle"]])
            L = np.concatenate([_length(ts, "t", r), _length(ts, "m", r)])
            near = np.abs(ut) > 0.5 * L - 4.0
            m["u_rms"] = float(np.sqrt(np.mean(du ** 2)))
            m["u_rms_ends"] = float(np.sqrt(np.mean(du[near] ** 2)))
            m["u_bias_ends"] = float(np.mean((du * np.sign(ut))[near]))       # + = outwards
            m["theta_rms"] = float(np.sqrt(np.mean((e["theta"] - t["theta"]) ** 2)))
            m["theta_bias"] = float(np.mean(e["theta"] - t["theta"]))
            m["s_bias"] = float(np.mean(e["s"] - t["s"]))
            m["s_rms"] = float(np.sqrt(np.mean((e["s"] - t["s"]) ** 2)))
            m["kappa_rms"] = float(np.sqrt(np.mean((e["kappa"] - t["kappa"]) ** 2)))
            m["kappa_bias"] = float(np.mean(e["kappa"] - t["kappa"]))
            for name, est, tru in (("u_emd", np.concatenate([e["u_top"], e["u_middle"]]), ut),
                                   ("theta_emd", e["theta"], t["theta"]), ("kappa_emd", e["kappa"], t["kappa"])):
                m[name] = earth_mover(est, tru)
            m["slow_share"] = float(np.mean(e["kappa"] > cm.KAPPA_SLOW))
            m["slow_share_true"] = float(np.mean(t["kappa"] > cm.KAPPA_SLOW_TRUE))
            if a == "unfolded":
                inside = np.abs(du) < np.concatenate([e["u_top_sd"], e["u_middle_sd"]])
                m["u_cover"] = float(np.mean(inside))
                m["kappa_cover"] = float(np.mean(np.abs(e["kappa"] - t["kappa"]) < e["kappa_sd"]))
                slow_t = t["kappa"] > cm.KAPPA_SLOW_TRUE
                tag = e["p_slow"] > 0.5
                m["slow_true"] = int(slow_t.sum())
                m["slow_tagged"] = int(tag.sum())
                m["slow_right"] = int((tag & slow_t).sum())
                m["slow_expected"] = float(e["p_slow"].sum())
        out[a] = m
    if ts.truth is not None:
        g = ts.truth["offsets"]
        out["offsets_rms"] = float(np.sqrt(np.mean((r.fit.o - g) ** 2)))
        out["common_true"] = float(np.mean(g[_ids(r, 1)]) - np.mean(g[_ids(r, 0)]))
    return out


def _length(ts, key, r):
    return r.geom_length[ts.pid_t if key == "t" else ts.pid_m]


def _ids(r, layer):
    return np.where(r.layer == layer)[0]


def earth_mover(a, b):
    """Earth mover's (Wasserstein-1) distance between two samples' distributions, in their own unit: how far, on
    average, the values of one must move to give the other's distribution (0 = the same)."""
    from scipy.stats import wasserstein_distance
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    return float(wasserstein_distance(a, b)) if len(a) and len(b) else float("nan")
