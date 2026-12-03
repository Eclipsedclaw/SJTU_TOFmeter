#!/usr/bin/env python3
"""
check_fake_run.py  -  compare the analysis of a simulated run with its truth

Reads the analysis of a run made by make_fake_run.py (its L0, L1 and L2 muons
folders: <name>_L0, <name>_L1, <name>_L2/muons next to the files) and the run's
_truth.json / _truth.root (found next to the raw file recorded in l0.root), and
prints, for every constant and every track quantity, the true value, the
analysis result and their difference in units of the stated error.

Usage:
    python3 tests/make_fake_run.py /path/to/folder
    python3 L0/run_l0.py /path/to/folder/fake_run_....root
    python3 L1/run_l1.py /path/to/folder/fake_run_..._L0
    python3 L2/muons/run_muons.py /path/to/folder/fake_run_..._L1 --to 3
    python3 tests/check_fake_run.py /path/to/folder/fake_run_..._L0      # any of its level folders
"""

import os
import sys
import math

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "common"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import muon_common as mc  # noqa: E402
from make_fake_run import PEAK  # noqa: E402  (the pulse shape's maximum: the measured height is h x PEAK)


def line(name, true, got, err=None, unit=""):
    pull = (got - true) / err if err and np.isfinite(err) and err > 0 else float("nan")
    e = f" +- {err:.3g}" if err is not None and np.isfinite(err) else ""
    p = f"{pull:+6.1f} sigma" if np.isfinite(pull) else ""
    d = 0 if unit == "ps" else 3            # time resolutions in whole ps
    print(f"  {name:<34}{true:>10.{d}f}{got:>10.{d}f}{e:<12} {unit:<6}{p}")


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    folder = os.path.abspath(sys.argv[1])
    l0, l1 = mc.l0_of(folder), mc.l1_of(folder)
    muons = os.path.join(mc.level_of(folder, "L2"), "muons")
    pinfo = mc.read_info(mc.need_file(l0, mc.L0_FILE, "L0/run_l0.py"))
    base = os.path.splitext(pinfo["raw_file"])[0]
    truth = mc.read_json(base + "_truth.json")
    mu = mc.read_tree(base + "_truth.root", "muons")
    cal = mc.read_json(mc.need_file(l1, mc.CALIB_FILE, "L1/run_l1.py"))
    T = mc.read_tree(mc.need_file(muons, mc.TRACKS_FILE, "L2/muons/run_muons.py"), "tracks")
    tinfo = mc.read_info(os.path.join(muons, mc.TRACKS_FILE))
    setup = mc.setup_of(l0)
    print(f"Simulated run: {pinfo['raw_file']}")
    print(f"  {'quantity':<34}{'truth':>10}{'analysis':>10}")
    sp = cal.get("speed", {})
    if sp.get("mode") == "shared":
        line("signal speed (shared)", truth["v_eff_cm_per_ns"], sp["v_eff_cm_per_ns"], sp["err"], "cm/ns")
    for p in setup.paddles:
        c, t = cal["paddles"][p.name], truth["paddles"][p.name]
        print(f" {p.name}:")
        if "v_free_cm_per_ns" in c:
            line("signal speed (this paddle alone)", truth["v_eff_cm_per_ns"], c["v_free_cm_per_ns"],
                 c.get("v_free_err_cm_per_ns"), "cm/ns")
        line("offset of tA - tB", t["tdiff_offset_ns"], c["tdiff_offset_ns"], c.get("tdiff_offset_err_ns"), "ns")
        line("sigma(tA - tB) >= sqrt2 x jitter", mc.to_ps(math.sqrt(2) * truth["jitter_ns"]),
             mc.to_ps(c["tdiff_sigma_ns"]), mc.to_ps(c.get("tdiff_sigma_err_ns")), "ps")
        if c.get("attenuation_cm"):
            line("attenuation length", truth["attenuation_cm"], c["attenuation_cm"], c.get("attenuation_err_cm"), "cm")
        if c.get("gain_ratio_A_over_B"):
            line("gain ratio A / B", t["gain_ratio_A_over_B"], c["gain_ratio_A_over_B"], None)
        if c.get("mip_adc"):
            # the peak is measured on the tracks without angle correction: the truth for vertical
            # muons times the tracks' typical path factor 1 / cos(zenith)
            layer = p.layer.name
            others = [lay.name for lay in setup.layers if lay.name != layer]
            th = (mu[f"paddle_{layer}"] == p.index) & np.all([mu[f"paddle_{o}"] >= 0 for o in others], axis=0)
            path = float(np.median(1 / np.cos(np.radians(mu["theta_deg"][th])))) if th.any() else 1.0
            line(f"muon peak ({c.get('mip_sample', '?')}, path x{path:.2f})",
                 truth["mip_adc"] * PEAK * math.sqrt(t["gain_A"] * t["gain_B"]) * path,
                 c["mip_adc"], c.get("mip_err_adc"), "ADC")

    # ---- tracks matched to true muons by time ----
    origin = pinfo["ttt_origin"] * mc.NS_PER_TICK
    tmu = mu["t_ns"] - origin
    names = [layer.name for layer in setup.layers]
    two = np.ones(len(tmu), dtype=bool)
    for nm in names:
        two &= mu[f"paddle_{nm}"] >= 0
    order = np.argsort(tmu)
    ts = tmu[order]
    j = np.clip(np.searchsorted(ts, T["t_ns"]), 1, len(ts) - 1)
    near = np.where(np.abs(ts[j - 1] - T["t_ns"]) < np.abs(ts[j] - T["t_ns"]), j - 1, j)
    dt = T["t_ns"] - ts[near]
    m = order[near]
    matched = np.abs(dt) < 50
    print()
    print(f"Tracks: {len(T['t_ns'])} reconstructed, {matched.sum()} matched to a simulated muon (|dt| < 50 ns); "
          f"{two.sum()} simulated muons crossed {' and '.join(names)} -> {matched.sum() / max(two.sum(), 1):.1%} "
          f"reconstructed (losses: thresholds)")
    exp = tinfo.get("expected", {})
    if exp:
        print(f"  toy expectation for the run: {exp['total_hz'] * truth['duration_s']:.1f} muons through two layers "
              f"(simulated: {two.sum()})")
    ok = matched & ((T["flags"] & mc.TRACK_ADJACENT) == 0)
    print(f"  {'residual (analysis - truth)':<34}{'mean':>10}{'rms':>10}")
    for nm in names:
        for axis in ("x", "y"):
            r = T[f"{axis}_{nm}"][ok] - mu[f"{axis}_{nm}"][m[ok]]
            r = r[np.isfinite(r)]
            if len(r):
                print(f"  {axis + ' at the ' + nm + ' layer (cm)':<34}{r.mean():>10.2f}{r.std():>10.2f}")
    r = T["theta_deg"][ok] - mu["theta_deg"][m[ok]]
    print(f"  {'zenith angle (deg)':<34}{r.mean():>10.2f}{r.std():>10.2f}")
    dphi = (T["phi_deg"][ok] - mu["phi_deg"][m[ok]] + 180) % 360 - 180
    big = T["theta_deg"][ok] > 15
    print(f"  {'azimuth, zenith > 15 deg (deg)':<34}{dphi[big].mean():>10.2f}{dphi[big].std():>10.2f}")
    # no time offsets applied: the measured tof is shifted by the simulated cables' mean delays
    cable = {p.index: 0.5 * (truth["paddles"][p.name]["offset_A_ns"] + truth["paddles"][p.name]["offset_B_ns"])
             for p in setup.paddles}
    up, low = names[0], names[-1]
    sel = ok & np.isfinite(T["tof_ns"])
    shift = np.array([cable[int(b)] - cable[int(a)] for a, b in zip(T[f"paddle_{up}"][sel], T[f"paddle_{low}"][sel])])
    resid = (T["tof_ns"] - T["tof_expected_ns"])[sel]
    print(f"  {'tof - s/c - cables (ns; rms: ps)':<34}{np.median(resid - shift):>10.3f}"
          f"{mc.to_ps(1.4826 * np.median(np.abs(resid - shift - np.median(resid - shift)))):>10.0f}   "
          f"(the cables alone shift it by {np.median(shift):+.3f} ns)")
    print()
    print("Pass if: the constants agree within about 2 sigma (sigma(tA - tB) is larger than sqrt2 x jitter: the ADC")
    print("noise adds to the timing), the position residuals have a mean near 0 and an rms")
    print("near the position resolution (across a paddle: width / sqrt 12 = 1.2 cm for 4 cm), the angles no bias.")


if __name__ == "__main__":
    main()
