#!/usr/bin/env python3
"""Pictures of the geometry simulated for the CZT Al X-ray study (2026-12-02; the user: "a visual of the geometry that
you worked on, just to confirm we are on the same page"), to scale, one plot per file (.png and .pdf):
  czt_al_geometry_side   side view, the cut at y = 0: everything the runs of scripts/czt_al_xray.sh simulate (the
                         concrete above of the cosmic and stops runs, the lead castle, the frame, the TOF stations, the
                         CZT, the floor of the room runs) and where each run's particles start
  czt_al_geometry_zoom   the same cut around the CZT: the middle TOF, Al2, the 1 cm gap and the CZT's pixels, with sizes
  czt_al_geometry_top    seen from above, turned like DAQ_YY's setup_top_view.png (the setup file's top_up): both TOF
                         layers, the CZT, the frame and the lead walls, with the setup file's paddles drawn over the
                         simulated bars
Sizes and positions are Geant4's own: the script runs ./TOFmeter (one thread, no events) on the geometry commands of the
runs' job macros (<dir>/cosmic/log/job1.mac: the cosmic and stops runs; <dir>/floor/log/job1.mac: the floor and radon
runs) and reads every volume's global extent from /vis/drawTree (ASCIITree verbosity 16). The start regions come from
the job macros of the four runs. Refuses to start TOFmeter at 85% memory use or more. Run in the work folder:
  python3 scripts/czt_al_geometry.py [--dir output/czt_al_xray] [--setup <setup .toml>] [--redump]
Writes <dir>/geometry/: the dumps (geometry_cosmic.mac/.log, geometry_room.mac/.log) and the pictures. --setup defaults
to DAQ_YY/analysis/setups/two_layer_2026-11-26.toml of the source tree (found through CMakeCache.txt).
"""
import argparse
import os
import re
import subprocess
import sys
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon, Rectangle

BACKGROUND = "#fcfcfa"
MATERIAL = {   # face, edge
    "G4_Pb": ("#7b818a", "#3f444b"),
    "G4_STAINLESS-STEEL": ("#b4bcc6", "#59626d"),
    "G4_Al": ("#cfe0ee", "#5b7fa3"),
    "G4_CONCRETE": ("#e9e0c9", "#b3a27f"),
    "CZT": ("#c62828", "#7f1d1d"),
}
STATION = {   # TOFmeter station: name, face, edge (the colours of setup_top_view.png)
    "Al1": ("top TOF", "#b9d3f5", "#2f6fd0"),
    "Al2": ("middle TOF", "#f7cdb6", "#e0602a"),
    "Al4": ("bottom TOF", "#ddd5ee", "#7e6bb5"),
}
SOURCE = {"cosmic": "#2e7d32", "stops": "#d81b60", "floor": "#8d6e63", "radon": "#00897b"}
PV = re.compile(r'^\s*"([^"]+)":(\d+) / "[^"]+"(?: \([^)]*\))? / "[^"]+"\((\w+)\),')


def num(v):
    """a length without trailing zeros"""
    return f"{v:.2f}".rstrip("0").rstrip(".")


def memory_used():
    info = {}
    with open("/proc/meminfo") as f:
        for line in f:
            key, value = line.split(":", 1)
            info[key] = float(value.split()[0])
    return 100. * (1. - info["MemAvailable"] / info["MemTotal"])


def dump_geometry(job_mac, base, preinit, redump):
    """the job macro's commands up to /update, then the ASCIITree dump; returns the dump's log"""
    mac, log = base + ".mac", base + ".log"
    if not redump and os.path.exists(log) and "EndModeling" in open(log).read():
        return log
    lines = []
    with open(job_mac) as f:
        for line in f:
            lines.append(line.rstrip("\n"))
            if line.strip() == "/update":
                break
        else:
            sys.exit(f"{job_mac}: no /update line")
    with open(mac, "w") as f:
        f.write("\n".join(lines + ["/vis/ASCIITree/verbose 16", "/vis/drawTree ! ATree"]) + "\n")
    used = memory_used()
    if used >= 85.:
        sys.exit(f"memory: {used:.0f}% in use, not starting TOFmeter (85% or more)")
    with open(log, "w") as out:
        status = subprocess.run(["./TOFmeter", "--preinit", preinit, mac], stdout=out, stderr=subprocess.STDOUT,
                                env=dict(os.environ, OMP_NUM_THREADS="1")).returncode
    if status != 0 or "EndModeling" not in open(log).read():
        sys.exit(f"TOFmeter's geometry dump failed (exit status {status}): see {log}")
    return log


def read_dump(log):
    """every physical volume: name, copy, solid type, material, global extent x, y, z (cm), and for an extruded
    solid its outline in global x, y"""
    vols, cur, mode, rows, poly = [], None, None, [], []
    for line in open(log):
        m = PV.match(line)
        if m:
            cur = {"name": m.group(1), "copy": int(m.group(2)), "solid": m.group(3),
                   "material": re.findall(r"\(([^()]+)\)", line)[-1]}
            vols.append(cur)
            mode, poly = None, []
            continue
        if cur is None:
            continue
        s = line.strip()
        vertex = re.match(r"#\d+\s+vx = (\S+) mm\s+vy = (\S+) mm", s)
        if vertex:
            poly.append((float(vertex.group(1)), float(vertex.group(2))))
        elif s.startswith("Global transformation of volume"):
            mode, rows = "transform", {}
        elif mode == "transform":   # the matrix's columns can run together: read the translation and the turned axes
            if s.startswith("= translation:"):
                rows["next"] = "t"
            elif rows.pop("next", "") == "t":
                if len(s.split()) != 3:
                    sys.exit(f"{cur['name']}: cannot read the translation {s!r}")
                rows["t"] = [float(t) / 10. for t in s.split()]   # cm
            elif s[:3] in ("x':", "y':"):
                rows[s[0]] = [float(t) for t in s.split("(", 1)[1].rstrip(")").split(",")]
                if all(k in rows for k in "xyt"):   # global x, y = R (vx, vy) + t, R's columns the turned axes
                    ex, ey, t = rows["x"], rows["y"], rows["t"]
                    if abs(ex[2]) > 1e-9 or abs(ey[2]) > 1e-9:
                        sys.exit(f"{cur['name']}: turned out of the x-y plane; not drawn by this script")
                    cur["outline"] = [((ex[0] * x + ey[0] * y) / 10. + t[0], (ex[1] * x + ey[1] * y) / 10. + t[1])
                                      for x, y in poly]
                    mode = None
        elif s.startswith("Global extent of volume"):
            mode = "extent"
        elif mode == "extent" and s[:1] in "XYZ" and "limits:" in s:
            lo, hi = (float(t) / 10. for t in s.split(":", 1)[1].split())
            cur[s[0].lower()] = (lo, hi)
            if s[0] == "Z":
                mode = None
    missing = [v["name"] for v in vols if not all(k in v for k in "xyz")]
    if missing:
        sys.exit(f"{log}: no global extent for {missing[:5]}")
    for v in vols:
        if v["solid"] != "G4ExtrudedSolid":
            v.pop("outline", None)   # boxes: their extent is the box (none of them is turned but by 90 degrees)
    return vols


def macro_values(path):
    values = {}
    for line in open(path):
        parts = line.split()
        if parts and parts[0].startswith("/"):
            values[parts[0]] = parts[1:]
    return values


def lengths(values, key, n):
    v = values[key]
    unit = {"mm": 0.1, "cm": 1., "m": 100.}[v[n]]
    return [float(t) * unit for t in v[:n]]


def default_setup():
    try:
        for line in open("CMakeCache.txt"):
            if line.startswith("CMAKE_HOME_DIRECTORY:"):
                src = line.split("=", 1)[1].strip()
                return os.path.join(os.path.dirname(src), "DAQ_YY", "analysis", "setups", "two_layer_2026-11-26.toml")
    except OSError:
        pass
    return ""


def station_of(name):
    m = re.search(r"_(Al\d)_", name)
    return m.group(1) if m else ""


def rect(ax, x, z, **kw):
    ax.add_patch(Rectangle((x[0], z[0]), x[1] - x[0], z[1] - z[0], **kw))


def style(v):
    if v["name"].startswith("ScintillatorPhys"):
        _, face, edge = STATION.get(station_of(v["name"]), ("", "#dddddd", "#777777"))
        return face, edge
    return MATERIAL.get(v["material"], ("#eeeeee", "#888888"))


def leaders(ax, items, x_text, gap, low, side="left", size=9.5):
    """labels in a column at x_text, each at least gap above the one below it, with a line to its target"""
    placed = -1e9
    for target_x, target_z, text in sorted(items, key=lambda t: t[1]):
        z = max(target_z, low, placed + gap)
        placed = z
        ax.annotate(text, xy=(target_x, target_z), xytext=(x_text, z), fontsize=size, va="center", ha=side,
                    color="#222222", zorder=20,
                    arrowprops=dict(arrowstyle="-", color="#777777", lw=0.7, shrinkA=2, shrinkB=1))


def finish(fig, ax, title, subtitle, footer, out, name):
    ax.set_title(f"{title}\n{subtitle}", loc="left", fontsize=12, color="#111111")
    ax.annotate(footer, xy=(0., 0.), xycoords="axes fraction", xytext=(-40., -48.), textcoords="offset points",
                fontsize=8, color="#808080", ha="left", va="top", annotation_clip=False)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=130, facecolor=BACKGROUND, bbox_inches="tight")
    plt.close(fig)
    print(f"  {name}.png, .pdf")


def axes(width, height):
    fig, ax = plt.subplots(figsize=(width, height))
    fig.patch.set_facecolor(BACKGROUND)
    ax.set_facecolor("white")
    ax.set_aspect("equal")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return fig, ax


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dir", default="output/czt_al_xray")
    parser.add_argument("--setup", default=None, help="setup .toml whose paddles are drawn over the simulated bars")
    parser.add_argument("--preinit", default="macro/preinit_lyso.mac")
    parser.add_argument("--redump", action="store_true", help="run the geometry dumps again")
    args = parser.parse_args()
    if not os.access("./TOFmeter", os.X_OK):
        sys.exit("run this in the work folder (./TOFmeter is missing)")
    out = os.path.join(args.dir, "geometry")
    os.makedirs(out, exist_ok=True)

    # the geometry, from Geant4
    cosmic = read_dump(dump_geometry(os.path.join(args.dir, "cosmic/log/job1.mac"), os.path.join(out, "geometry_cosmic"),
                                     args.preinit, args.redump))
    room = read_dump(dump_geometry(os.path.join(args.dir, "floor/log/job1.mac"), os.path.join(out, "geometry_room"),
                                   args.preinit, args.redump))
    key = lambda v: (v["name"], v["copy"])
    room_only = [v for v in room if key(v) not in {key(c) for c in cosmic}]
    for c in cosmic:   # the setup must be the same in both
        r = next((v for v in room if key(v) == key(c)), None)
        if c["name"] not in ("WorldPhys", "Floors") and (r is None or any(abs(a - b) > 1e-6 for k in "xyz"
                                                                         for a, b in zip(c[k], r[k]))):
            print(f"warning: {c['name']}:{c['copy']} differs between the cosmic and the room geometry")
    vols = [v for v in cosmic if v["name"] != "WorldPhys"] + [v for v in room_only if v["name"] != "WorldPhys"]
    find = lambda name: next(v for v in vols if v["name"] == name)
    czt = [v for v in vols if v["name"].startswith("CZTPixel")]
    czt_x = (min(v["x"][0] for v in czt), max(v["x"][1] for v in czt))
    czt_y = (min(v["y"][0] for v in czt), max(v["y"][1] for v in czt))
    czt_z = czt[0]["z"]
    al = {k: find(f"FrameworkAlPhys{k}") for k in (1, 2, 3, 4)}
    bars = [v for v in vols if v["name"].startswith("ScintillatorPhys")]
    station_z = {s: next(v["z"] for v in bars if station_of(v["name"]) == s) for s in STATION if any(station_of(v["name"]) == s for v in bars)}

    # where the runs' particles start
    cm = macro_values(os.path.join(args.dir, "cosmic/log/job1.mac"))
    plane = lengths(cm, "/tof/cosmic/planeCenter", 3)
    half_x, half_y = lengths(cm, "/tof/cosmic/halfX", 1)[0], lengths(cm, "/tof/cosmic/halfY", 1)[0]
    theta = float(cm["/tof/cosmic/thetaMax"][0])
    regions = {}
    for run in ("stops", "floor", "radon"):
        mv = macro_values(os.path.join(args.dir, f"{run}/log/job1.mac"))
        centre = lengths(mv, "/gps/pos/centre", 3)
        half = [lengths(mv, f"/gps/pos/half{a}", 1)[0] for a in "xyz"]
        regions[run] = [(centre[i] - half[i], centre[i] + half[i]) for i in range(3)]

    # the setup file's paddles, in the simulation's frame (its z = 0: the middle layer's centre plane)
    setup_path = args.setup if args.setup is not None else default_setup()
    paddles, setup_name, top_up = [], "", "-x"
    if setup_path and os.path.exists(setup_path):
        setup = tomllib.load(open(setup_path, "rb"))
        setup_name = setup.get("name", os.path.basename(setup_path))
        top_up = setup.get("display", {}).get("top_up", "-x")
        wall_side, wall_label = setup.get("display", {}).get("side", ""), setup.get("display", {}).get("side_label", "")
        layer_z = {l["name"]: l["z_cm"] for l in setup.get("layers", [])}
        z0 = sum(station_z["Al2"]) / 2.
        for p in setup.get("paddles", []):
            along_x = p["axis"] == "x"
            hl, hw = p["length_cm"] / 2., p["width_cm"] / 2.
            zc = z0 + layer_z[p["layer"]]
            paddles.append({"name": p["name"], "layer": p["layer"],
                            "x": (p["x_cm"] - (hl if along_x else hw), p["x_cm"] + (hl if along_x else hw)),
                            "y": (p["y_cm"] - (hw if along_x else hl), p["y_cm"] + (hw if along_x else hl)),
                            "z": (zc - p["thickness_cm"] / 2., zc + p["thickness_cm"] / 2.)})
    else:
        wall_side = wall_label = ""
        print(f"no setup file ({setup_path or 'none found'}): the pictures show the simulation alone")
    over = lambda p, x, y: p["x"][0] < x < p["x"][1] and p["y"][0] < y < p["y"][1]
    above = [p["name"] for p in paddles if over(p, 0., 0.)]

    # what the pictures show, in numbers
    gap = al[2]["z"][0] - czt_z[1]
    print(f"geometry of {args.dir} (Geant4): CZT x {num(czt_x[0])}..{num(czt_x[1])} y {num(czt_y[0])}..{num(czt_y[1])} "
          f"z {num(czt_z[0])}..{num(czt_z[1])} cm; Al2 z {num(al[2]['z'][0])}..{num(al[2]['z'][1])}: gap {num(gap)} cm; "
          f"bars at z {', '.join(f'{num(z[0])}..{num(z[1])}' for z in station_z.values())}; above the CZT: {', '.join(above) or '-'}")
    footer = (f"Geant4's geometry dump of {args.dir} (the job macros cosmic/log/job1.mac and floor/log/job1.mac)"
              + (f"  ·  setup file {setup_name}" if setup_name else "") + "  ·  scripts/czt_al_geometry.py")

    # ------------------------------------------------------------------ side view, the cut at y = 0
    fig, ax = axes(16, 10)
    cut = [v for v in vols if v["y"][0] < 0. < v["y"][1] and not v["name"].startswith("StationPhys")]
    for v in cut:
        face, edge = style(v)
        big = v["material"] == "G4_CONCRETE"
        rect(ax, v["x"], v["z"], facecolor=face, edgecolor=edge, lw=0.5, zorder=1 if big else 3,
             hatch=".." if big else None)
    for v in vols:   # the corner beams lie outside the cut: their outline
        if v["name"].startswith("SupportBeamPhys"):
            rect(ax, v["x"], v["z"], facecolor="none", edgecolor=MATERIAL[v["material"]][1], lw=0.8, ls=":", zorder=2)
    ax.plot([plane[0] - half_x, plane[0] + half_x], [plane[2], plane[2]], color=SOURCE["cosmic"], lw=1.8, ls="--", zorder=6)
    for x in range(-120, 121, 40):
        ax.annotate("", xy=(x, plane[2] + 1.), xytext=(x, plane[2] + 10.), zorder=6,
                    arrowprops=dict(arrowstyle="-|>", color=SOURCE["cosmic"], lw=1.0))
    for run, ls in (("floor", "--"), ("radon", "--")):
        r = regions[run]
        rect(ax, r[0], r[2], facecolor="none", edgecolor=SOURCE[run], lw=1.4, ls=ls, zorder=7)
    s = regions["stops"]
    rect(ax, s[0], s[2], facecolor=SOURCE["stops"], edgecolor=SOURCE["stops"], lw=1.5, zorder=8)
    ax.set_xlim(-165., 215.)   # room on the right for the labels
    ax.set_ylim(-36., plane[2] + 16.)
    ax.set_xlabel("x (cm)")
    ax.set_ylabel("z (cm)")
    floors, floor = find("Floors"), next((v for v in vols if v["name"] == "Floor"), None)
    ax.text(0., sum(floors["z"]) / 2., f"concrete {num(floors['z'][1] - floors['z'][0])} cm for the floors above "
            f"(cosmic and stops runs), {num(floors['x'][1] - floors['x'][0])} x {num(floors['y'][1] - floors['y'][0])} cm, "
            f"z {num(floors['z'][0])} to {num(floors['z'][1])}", ha="center", va="center", fontsize=10, zorder=20,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=2))
    ax.text(plane[0] - half_x, plane[2] + 12., f"cosmic muons (EXPACS) start on this plane: z {num(plane[2])} cm, "
            f"{num(2 * half_x)} x {num(2 * half_y)} cm, zenith below {num(theta)} deg", fontsize=10, color=SOURCE["cosmic"],
            va="center", zorder=20)
    if floor:
        ax.text(135., sum(floor["z"]) / 2., f"floor: concrete {num(floor['z'][1] - floor['z'][0])} cm,\n"
                f"{num(floor['x'][1] - floor['x'][0])} x {num(floor['y'][1] - floor['y'][0])} cm (room runs only)",
                ha="center", va="center", fontsize=9.5, zorder=20)
    fr = regions["floor"]
    ax.text(0., sum(fr[2]) / 2., f"floor decays (U, Th, K-40): {num(fr[0][1] - fr[0][0])} x {num(fr[1][1] - fr[1][0])} x "
            f"{num(fr[2][1] - fr[2][0])} cm", ha="center", va="center", fontsize=9.5, color="#5d4037", zorder=20)
    roof, steel, wall = find("AbsorberPhys"), find("FrameworkFePhys"), find("LeadWallPosX")
    size = lambda v: f"{num(v['x'][1] - v['x'][0])} x {num(v['y'][1] - v['y'][0])} cm"
    zr = lambda v: f"z {num(v['z'][0])} to {num(v['z'][1])}"
    names = {"Al1": "top", "Al2": "middle", "Al4": "bottom"}
    right = [(roof["x"][1], sum(roof["z"]) / 2., f"lead roof {num(roof['z'][1] - roof['z'][0])} cm ({size(roof)}), {zr(roof)}"),
             (steel["x"][1], sum(steel["z"]) / 2., f"steel plate {num(steel['z'][1] - steel['z'][0])} cm ({size(steel)}), {zr(steel)}"),
             (wall["x"][1], 50., f"lead walls {num(wall['x'][1] - wall['x'][0])} cm on all four sides, {zr(wall)}"),
             (czt_x[1], sum(czt_z) / 2., f"CZT {num(10 * (czt_x[1] - czt_x[0]))} x {num(10 * (czt_y[1] - czt_y[0]))} x "
              f"{num(10 * (czt_z[1] - czt_z[0]))} mm, z {num(czt_z[0])} to {num(czt_z[1])} (zoom: next picture)")]
    for k, v in al.items():
        st = {1: "Al1", 2: "Al2", 4: "Al4"}.get(k)
        holds = f", holds the {names[st]} TOF" if st in station_z else ", no paddles"
        right.append((v["x"][1], sum(v["z"]) / 2., f"Al{k} {num(10 * (v['z'][1] - v['z'][0]))} mm ({size(v)}){holds}, {zr(v)}"))
    for st, z in station_z.items():
        along = "x" if any(station_of(v["name"]) == st and v["x"][1] - v["x"][0] > v["y"][1] - v["y"][0] for v in bars) else "y"
        n = sum(station_of(v["name"]) == st for v in bars)
        b = next(v for v in bars if station_of(v["name"]) == st)
        length = max(b["x"][1] - b["x"][0], b["y"][1] - b["y"][0])
        width = min(b["x"][1] - b["x"][0], b["y"][1] - b["y"][0])
        end = max(v["x"][1] for v in cut if station_of(v["name"]) == st)
        bars_text = f"{n} bars along {along}" if st == "Al4" else \
            f"{n} bars {num(length)} x {num(width)} x {num(z[1] - z[0])} cm along {along}"
        right.append((end, sum(z) / 2., f"{names[st]} TOF{' (not in your lab)' if st == 'Al4' else ''}: {bars_text}, "
                      f"z {num(z[0])} to {num(z[1])}"))
    leaders(ax, right, 60., 6.2, 4.)
    rr = regions["radon"]
    beam = next(v for v in vols if v["name"].startswith("SupportBeamPhys"))
    left = [(-40., 80., f"radon decays: the air in the castle\n({num(rr[0][1] - rr[0][0])} x {num(rr[1][1] - rr[1][0])} x "
             f"{num(rr[2][1] - rr[2][0])} cm; room runs)"),
            (s[0][0], sum(s[2]) / 2., f"stops run: negative muons at rest\nin Al2 within x, y {num(s[0][0])} to {num(s[0][1])} cm"),
            (-36., 20., f"steel corner beams ({num(beam['x'][1] - beam['x'][0])} x {num(beam['y'][1] - beam['y'][0])} cm angles),\n"
             f"at y = {num(abs(beam['y'][0]))} to {num(abs(beam['y'][1]))} cm: outside this cut")]
    leaders(ax, left, -62., 13., 8., side="right")
    finish(fig, ax, "SIDE view of the simulated geometry: the cut at y = 0, to scale",
           "x across the middle paddles, z up; one colour per material, the TOF stations as in setup_top_view.png; "
           "coloured dashes: where each run's particles start", footer, out, "czt_al_geometry_side")

    # ------------------------------------------------------------------ zoom on the CZT, the same cut
    fig, ax = axes(15, 6.6)
    xw, zw = (-10.5, 10.5), (czt_z[0] - 1.25, station_z["Al2"][1] + 1.35)
    inside = lambda v: v["x"][1] > xw[0] and v["x"][0] < xw[1] and v["z"][1] > zw[0] and v["z"][0] < zw[1]
    for v in cut:
        if inside(v) and not v["name"].startswith("CZTPixel"):
            face, edge = style(v)
            rect(ax, v["x"], v["z"], facecolor=face, edgecolor=edge, lw=0.8, zorder=3)
    for v in cut:   # the CZT's pixels in the cut: one row
        if v["name"].startswith("CZTPixel"):
            rect(ax, v["x"], v["z"], facecolor=MATERIAL["CZT"][0], edgecolor="white", lw=0.8, zorder=5)
    rect(ax, czt_x, czt_z, facecolor="none", edgecolor=MATERIAL["CZT"][1], lw=1.2, zorder=6)
    for p in paddles:
        if p["y"][0] < 0. < p["y"][1] and p["z"][1] > zw[0] and p["z"][0] < zw[1]:
            rect(ax, p["x"], p["z"], facecolor="none", edgecolor="#222222", lw=1.0, ls="--", zorder=7)
            if over(p, 0., 0.):
                ax.text(sum(p["x"]) / 2., p["z"][1] + 0.18, f"{p['name']}: the middle paddle over the CZT", ha="center",
                        va="bottom", fontsize=10, zorder=20)
    a2, mz = al[2]["z"], station_z["Al2"]
    def dim(x0, x1, z0, z1, text="", tx=0., tz=0., ha="left"):   # a dimension arrow and its text
        ax.annotate("", xy=(x0, z0), xytext=(x1, z1), arrowprops=dict(arrowstyle="<->", lw=0.9, color="#222222",
                                                                       shrinkA=0, shrinkB=0), zorder=21)
        if text:
            ax.text(tx, tz, text, ha=ha, va="center", fontsize=10, zorder=21)
    dim(1.7, 1.7, czt_z[1], a2[0], f"{num(gap)} cm", 1.85, (czt_z[1] + a2[0]) / 2.)
    dim(1.7, 1.7, a2[1], mz[0], f"{num(mz[0] - a2[1])} cm", 1.85, (a2[1] + mz[0]) / 2.)
    dim(-7., -7., a2[0], a2[1], f"{num(10 * (a2[1] - a2[0]))} mm", -7.15, a2[1] + 0.35, ha="right")
    dim(-1.6, -1.6, czt_z[0], czt_z[1], f"{num(10 * (czt_z[1] - czt_z[0]))} mm", -1.75, sum(czt_z) / 2., ha="right")
    dim(czt_x[0], czt_x[1], czt_z[0] - 0.3, czt_z[0] - 0.3)
    npix = sum(1 for v in cut if v["name"].startswith("CZTPixel"))
    ax.text(0., czt_z[0] - 0.6, f"{num(10 * (czt_x[1] - czt_x[0]))} mm: {npix} pixels of "
            f"{num(10 * (czt[0]['x'][1] - czt[0]['x'][0]))} mm across (11 x 11 in all)", ha="center", va="center", fontsize=10)
    ax.text(3.4, sum(czt_z) / 2., f"CZT, z {num(czt_z[0])} to {num(czt_z[1])} cm,\nno housing simulated", va="center",
            fontsize=10)
    ax.text(3.0, a2[1] + 0.75, f"Al2, z {num(a2[0])} to {num(a2[1])} cm: the stops run\nputs negative muons at rest in it,\n"
            f"within {num(s[0][0])} to {num(s[0][1])} cm in x and y", va="center", fontsize=10)
    bw = next(v for v in cut if station_of(v["name"]) == "Al2")
    handles = [Patch(facecolor=STATION["Al2"][1], edgecolor=STATION["Al2"][2],
                     label=f"middle TOF bars, simulation: {num(bw['x'][1] - bw['x'][0])} cm wide, "
                           f"{num(10 * (bw['z'][1] - bw['z'][0]))} mm thick, edge to edge"),
               Line2D([], [], color="#222222", ls="--", lw=1.0, label=f"paddles of the setup file {setup_name}"),
               Patch(facecolor=MATERIAL["G4_Al"][0], edgecolor=MATERIAL["G4_Al"][1], label="aluminium"),
               Patch(facecolor=MATERIAL["CZT"][0], edgecolor="white", label="CZT pixels")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False, fontsize=9.5)
    ax.set_xlim(*xw)
    ax.set_ylim(*zw)
    ax.set_xlabel("x (cm)")
    ax.set_ylabel("z (cm)")
    top = station_z.get("Al1")
    finish(fig, ax, "ZOOM: the CZT under the middle TOF, the cut at y = 0, to scale",
           f"the top TOF is {num(sum(top) / 2. - sum(mz) / 2.)} cm higher (z {num(top[0])} to {num(top[1])} cm); "
           f"over the CZT: {', '.join(above) if above else 'no setup file'}", footer, out, "czt_al_geometry_zoom")

    # ------------------------------------------------------------------ top view, turned like setup_top_view.png
    fig, ax = axes(13.5, 11)
    turn = {"-x": lambda x, y: (y, x), "+x": lambda x, y: (-y, -x), "-y": lambda x, y: (-x, y), "+y": lambda x, y: (x, -y)}[top_up]
    # plotted (h, v) with the vertical axis drawn downwards: "-x" up means v = x grows downwards
    def box(xr, yr, **kw):
        corners = [turn(x, y) for x, y in ((xr[0], yr[0]), (xr[1], yr[0]), (xr[1], yr[1]), (xr[0], yr[1]))]
        ax.add_patch(Polygon(corners, closed=True, **kw))
    for v in vols:
        if v["name"].startswith("LeadWall"):
            box(v["x"], v["y"], facecolor=MATERIAL["G4_Pb"][0], edgecolor=MATERIAL["G4_Pb"][1], lw=0.6, zorder=2)
        elif v["name"].startswith("SupportBeamPhys"):
            ax.add_patch(Polygon([turn(x, y) for x, y in v["outline"]], closed=True, facecolor=MATERIAL[v["material"]][0],
                                 edgecolor=MATERIAL[v["material"]][1], lw=0.6, zorder=3))
    box(al[1]["x"], al[1]["y"], facecolor="none", edgecolor=MATERIAL["G4_Al"][1], lw=1.0, ls="--", zorder=4)
    box(al[2]["x"], al[2]["y"], facecolor=MATERIAL["G4_Al"][0], edgecolor=MATERIAL["G4_Al"][1], lw=1.0, alpha=0.7, zorder=1)
    box(roof["x"], roof["y"], facecolor="none", edgecolor=MATERIAL["G4_Pb"][1], lw=1.0, ls=":", zorder=4)
    box(steel["x"], steel["y"], facecolor="none", edgecolor=MATERIAL["G4_STAINLESS-STEEL"][1], lw=1.0, ls="-.", zorder=4)
    for v in bars:
        st = station_of(v["name"])
        if st in ("Al1", "Al2"):   # the bottom station lies under the top one's footprint
            _, face, edge = STATION[st]
            box(v["x"], v["y"], facecolor=face, edgecolor=edge, lw=0.9, alpha=0.55, zorder=5 if st == "Al1" else 6)
    for p in paddles:
        box(p["x"], p["y"], facecolor="none", edgecolor="#222222", lw=0.8, ls="--", zorder=8)
    box(s[0], s[1], facecolor="none", edgecolor=SOURCE["stops"], lw=1.6, ls="--", zorder=9)
    box(czt_x, czt_y, facecolor=MATERIAL["CZT"][0], edgecolor=MATERIAL["CZT"][1], lw=0.8, zorder=10)
    lim = 63.
    ax.set_xlim(-lim, lim)
    ax.set_ylim(lim, -lim)
    hname, vname = {"-x": ("y", "x"), "+x": ("-y", "-x"), "-y": ("-x", "y"), "+y": ("x", "-y")}[top_up]
    ax.set_xlabel(f"{hname} (cm)")
    ax.set_ylabel(f"{vname} (cm)")
    if wall_side:
        h, v = turn(*{"-x": (-60.5, 0.), "+x": (60.5, 0.), "-y": (0., -60.5), "+y": (0., 60.5)}[wall_side])
        ax.text(h, v, f"{wall_label} side (setup file: {wall_side})", ha="center", va="center", fontsize=10,
                rotation=0 if abs(v) > abs(h) else 90, color="#555555",
                bbox=dict(facecolor="#d6d6cc", edgecolor="none", pad=3))
    for p in paddles:   # the names of the paddles over the CZT, just past their ends
        if over(p, 0., 0.):
            hs, vs = zip(*[turn(x, y) for x in p["x"] for y in p["y"]])
            if max(hs) - min(hs) > max(vs) - min(vs):   # drawn across
                ax.text(max(hs) + 0.8, sum(vs) / 2., p["name"], fontsize=9.5, ha="left", va="center", zorder=12)
            else:   # drawn up-down; the vertical axis grows downwards
                ax.text(sum(hs) / 2., max(vs) + 0.8, p["name"], fontsize=9.5, ha="center", va="top", zorder=12)
    handles = [Patch(facecolor=STATION["Al1"][1], edgecolor=STATION["Al1"][2], alpha=0.55,
                     label=f"top TOF bars, simulation, z {num(station_z['Al1'][0])} to {num(station_z['Al1'][1])} cm"),
               Patch(facecolor=STATION["Al2"][1], edgecolor=STATION["Al2"][2], alpha=0.55,
                     label=f"middle TOF bars, simulation, z {num(station_z['Al2'][0])} to {num(station_z['Al2'][1])} cm"),
               Line2D([], [], color="#222222", ls="--", lw=0.8, label=f"paddles of the setup file {setup_name}"),
               Patch(facecolor=MATERIAL["CZT"][0], edgecolor=MATERIAL["CZT"][1],
                     label=f"CZT {num(10 * (czt_x[1] - czt_x[0]))} x {num(10 * (czt_y[1] - czt_y[0]))} mm, under the middle TOF"),
               Line2D([], [], color=SOURCE["stops"], ls="--", lw=1.6, label="negative muons at rest in Al2 (stops run)"),
               Patch(facecolor=MATERIAL["G4_Al"][0], edgecolor=MATERIAL["G4_Al"][1], alpha=0.7, label=f"Al2 ({size(al[2])})"),
               Line2D([], [], color=MATERIAL["G4_Al"][1], ls="--", lw=1.0, label=f"Al1, Al3, Al4 ({size(al[1])})"),
               Line2D([], [], color=MATERIAL["G4_STAINLESS-STEEL"][1], ls="-.", lw=1.0, label=f"steel plate above ({size(steel)})"),
               Line2D([], [], color=MATERIAL["G4_Pb"][1], ls=":", lw=1.0, label=f"lead roof above ({size(roof)})"),
               Patch(facecolor=MATERIAL["G4_Pb"][0], edgecolor=MATERIAL["G4_Pb"][1], label="lead walls"),
               Patch(facecolor=MATERIAL["G4_STAINLESS-STEEL"][0], edgecolor=MATERIAL["G4_STAINLESS-STEEL"][1],
                     label="steel corner beams (angles)")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=9.5)
    finish(fig, ax, "TOP view of the simulated geometry, seen from above, to scale",
           f"turned like setup_top_view.png ({top_up} up); the bottom TOF of the simulation lies under the top layer's "
           f"footprint (not drawn)", footer, out, "czt_al_geometry_top")


if __name__ == "__main__":
    main()
