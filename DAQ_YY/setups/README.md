# Setup files: which channel reads which paddle, and where the paddles are

[`two_layer_2026-11-12.toml`](two_layer_2026-11-12.toml) describes the first test: which
channel reads which end of which paddle, where the paddles are, and the analysis settings. Every level
uses the setup file whose `valid_from` is the latest on or before the run's date (from the file name).
**Whenever paddles, cables or positions change, copy the file, edit it and give it a new `valid_from`**;
keep the old one so old runs are still analysed with their own setup. `--setup file.toml` (L0) overrides the
choice; the later levels take the setup L0 recorded in `l0.root`.

Coordinates of the first setup, seen from above (slide 17, the wall at the top):

```text
                 wall  (+y)
            TOP1A(ch0)  TOP2A(ch2)
               |  |       |  |
 MID1A(ch4) ===|==|=======|==|=== MID1B(ch5)      x to the right (MID A ends on the left)
 MID2A(ch6) ===|==|=======|==|=== MID2B(ch7)      z up; the top layer 30 cm above the middle one
               |  |       |  |                    the layers cross at x = y = 0
            TOP1B(ch1)  TOP2B(ch3)
```

[`two_layer_2026-11-26.toml`](two_layer_2026-11-26.toml) (from run 71) has nine paddles per
layer on boards 1–5, from the mapping sheet `261126_TOFmeter_mapping.xlsx`. It uses the simulation's frame
(`simulation/src/DetectorConstruction.cc`): the sheet's `geo_paddle` k is simulation bar k, the top layer
(station Al1) runs along x, the middle one (Al2) along y, and the paddles are 4.2 cm apart (2 mm gaps):

```text
                                 +y
                B   B   B   B   B   B   B   B   B          middle B ends (+y)
     P21 (9)  A ===================================== B    top, along x, y = +16.8
              :                                       :
     P29 (1)  A ===================================== B    y = -16.8
                A   A   A   A   A   A   A   A   A          middle A ends (-y)
               P12 P13 P14 P15 P16 P17 P18 P19 P20         middle, along y: x = -16.8 ... +16.8
```

The top A ends are at the wall (−x); run 71's channel-map check (L2 muons, box 2c) puts both layers' A ends at the
negative end. `[display] top_up = "-x"` turns the TOP views (event pages, `setup_top_view`) so the wall is
on top; a turn, never a mirror, so they stay views from above.

## Changing the setup: the spreadsheet

The hardware lives in a spreadsheet next to the setup file, e.g.
[`two_layer_2026-11-26.xlsx`](two_layer_2026-11-26.xlsx): sheet `channels` (the mapping sheet:
board, IP, channel, paddle ID, side, geo_layer, geo_paddle, geo_side, optional measured x/y/z and cable
delays), sheet `layers` (z, direction, A end, pitch, first position, paddle size), sheet `setup` (name,
valid_from, wall, top_up, board offsets, notes); sheet `help` explains every column. For a new setup:

```bash
cd SJTU_TOFmeter/DAQ_YY/setups
cp two_layer_2026-11-26.xlsx my_new_setup.xlsx      # edit rows; new name and valid_from
python3 setup_from_xlsx.py my_new_setup.xlsx        # writes <name>.toml + <name>_top_view.png + <name>_3d.png here
```

Look at the TOP view and the 3D view before analysing. The analysis settings (`[pulse]` … `[flux]`) are copied, comments
included, from the previous setup file and can still be edited in the TOML; re-running the script with
`--force` keeps them.

One `[[paddles]]` table per paddle:

```toml
[[paddles]]
name = "TOP1"
layer = "top"                        # one of the [[layers]] (each with name and z_cm)
axis = "y"                           # long direction: "x" or "y"
x_cm = -2.0                          # centre (z_cm too, if not the layer's)
y_cm = 0.0
length_cm = 40.0                     # scintillator length: tA - tB spans 2 x length / v
width_cm = 4.0
thickness_cm = 0.6
A_end = "+y"                         # where the end read by channel A sits
channels = { A = 10010, B = 10011 }  # DAQ_YY id = 10000 + 10 x board + channel
```

- **More paddles:** add `[[paddles]]` tables; more layers: add `[[layers]]` (sorted by `z_cm`, top first).
  Paddles of one layer side by side are recognised as neighbours (a muon crossing both is merged into one
  point).
- **More boards:** the boards' clocks start together in ctrlmode 3. A fixed time offset per board goes under
  `[board_offsets_ns]` (ns subtracted from its pulse times, e.g. `2 = 4.766`), a single cable delay under
  `[channel_offsets_ns]`. The pulser sync runs of 2026-11-07 ([`../scripts/analyze_sync.py`](../scripts/analyze_sync.py))
  gave up to ±5 ns, but they do **not** hold for the paddle data: in run 71 the boards agree to ~0.2 ns as
  recorded, so the 2026-11-26 setup has no board offsets. L1 checks this in every run (box 1c): two
  neighbouring paddles lie at the same height, so a particle crossing both gives the same time at any speed,
  and a pair on two boards must look like a pair on one board (L1's `calibration_summary.txt`, plot
  `neighbour_times`).
- **Settings** (`[pulse]` and `[events]` for L0, `[calibration]` for L1, `[tracks]` for the track points, `[flux]`
  for the toy and `[display]` for the side of the room the event pages mark, L2) are explained line by line in the file;
  every key is optional. The geometry of the first setup is the simulation design
  (`simulation/src/DetectorConstruction.cc`): replace it with the measured values.

## LYSO crystal ID map

`<setup>_lyso_id_map.csv` (e.g. [`three_layer_2026-12-10_lyso_id_map.csv`](three_layer_2026-12-10_lyso_id_map.csv))
says which spot of the LYSO flood map is which crystal of the 20 × 20 panel. [`../scripts/pqrs_area.py`](../scripts/pqrs_area.py)
reads it for every run of that setup (`--id-map file` takes another file; `--own-map` the old way: 400 spots searched in
each run's own map). It lists only the crystals that show a spot; the others get crystal 0. Rows and columns are
positions on the panel, 1–20. Since pqrs_area.py 1.6.0 the flood map's positions come from the corner pulse heights
(sharper spots than the charges: 387 crystals instead of 232), and the file says so in its line
`# positions: heights`; a map without that line (charge positions) is refused.

Build it with pqrs_area.py from runs with many LYSO events. It starts from the crystals of the map it replaces (each
moved to the nearest spot, so every crystal keeps its number; spots placed by hand stay), then follows every row and
column outwards to the panel's edge. Look at `flood_spots.png`, `flood_grid.png` and `crystal_counts.png` beside
`id_map_summary.txt` in `combined/<runs>/LYSO/pqrs`, edit the file by hand if a spot is wrong, then rerun the LYSO
steps (pqrs_area on the runs, L2 muonic, L3):

```bash
python3 ../scripts/pqrs_area.py 186 --build-id-map --force    # three_layer_2026-12-10_lyso_id_map.csv again (old kept)
# edit a line (xx, yy; source = hand), or add or delete one, then rerun pqrs_area.py on the runs
```

The map of three_layer_2026-12-10 comes from run 186 (2026-12-16: the LYSO alone at 50 ADC with the clean power
supply, 1.0 million complete events), 387 crystals. A new setup file has no ID map until one is built for it
(`--build-id-map` then grows the lattice from the flood map's centre); until then pqrs_area.py falls back to each
run's own map.

## LYSO energy range frozen per setup

`frozen/<setup>.toml` holds the LYSO energy range every run of that setup is summed in (`[lyso] en_min, en_max,
en_bin`, ADC × ns: the bottom and top of the crystal spectra and their bin); in the subfolder `frozen/`, because
every `.toml` file in `setups/` itself is taken for a setup file. With it (and the ID map above),
[`../scripts/pqrs_area.py`](../scripts/pqrs_area.py) `--combined-only` adds the runs one after the other from small
partial files in each run's `LYSO/pqrs/` (`partial_records.npz`, `partial_events.npz`), so its memory does not grow
with the number of runs. [`../scripts/combine_run_analysis.sh`](../scripts/combine_run_analysis.sh) freezes it by
itself at a setup's first combination (from those runs; logged). By hand:

```bash
python3 ../scripts/pqrs_area.py 109-118 --freeze           # writes frozen/three_layer_2026-12-10.toml
python3 ../scripts/pqrs_area.py 109-134 --freeze --force   # replace it (the old file is kept with a date)
```

The file may be edited by hand; the runs' `partial_events.npz` are then made again by themselves. The combined
summary prints the share of complete events above `en_max`; outside 0.1–1.5 % it warns that the runs drifted from
the frozen range (gain change, new threshold): freeze again for the new runs, or make a new setup file.

## LYSO muon peak from simulation

`simulation/<setup>_lyso_mip.toml` (e.g. [`simulation/three_layer_2026-12-10_lyso_mip.toml`](simulation/three_layer_2026-12-10_lyso_mip.toml))
holds the most probable energy that straight through-going cosmic muons leave in the LYSO panel of that setup, from
Geant4 (`[lyso_mip] mpv_mev`, with its error and the fit's other numbers). [`../L3/muonic_xray/muonic_xray.py`](../L3/muonic_xray/muonic_xray.py)
sets the measured muon peak to it, with 0 at 0, for its preliminary keV scale (known muon values only from simulation).
In the subfolder `simulation/` for the same reason as `frozen/`. Made by the script, not by hand:

```bash
cd /data/data/jiancheng/SJTU_TOFmeter-work                       # the simulation's build directory (./TOFmeter)
sh <SJTU_TOFmeter>/simulation/scripts/lyso_mip_sim.sh 7 920000   # 7 jobs of 920 000 muons: 6.1 h of muons, ~21 min
python3 <SJTU_TOFmeter>/DAQ_YY/L3/muonic_xray/lyso_mip_sim.py    # fit -> simulation/three_layer_2026-12-10_lyso_mip.toml
```

A setup without this file gets no keV scale: muonic_xray.py's spectra stay in ADC × ns and say why.

## Muonic X-ray cuts

`<setup>_muonic.cuts` (e.g. [`three_layer_2026-12-10_muonic.cuts`](three_layer_2026-12-10_muonic.cuts)) holds the
cuts that choose the muonic X-ray events by hand from the corner plot of
[`../L3/muonic_xray/corner_select.py`](../L3/muonic_xray/corner_select.py) (`L3/muonic_xray/corner/plots/corner`),
written like the simulation's `analysis/cuts/*.cuts`: one line `name lo hi` per variable, `-` for an open side. A
cut keeps lo ≤ value ≤ hi; a track without a value (none) fails it; the cut flow takes the lines in their order.
The variables (track, zenith, top, middle, inv_beta, energy, dt, bottom, delayed, corners) are explained in the
file's header. The script writes the file with every cut open (no cut) when it is missing. Edit it, then run the
script again (half a minute), or the combine: its step 7 is made again when this file is newer than its results.

```bash
python3 ../L3/muonic_xray/corner_select.py /data/data/jiancheng/DAQ_yy_data/combined/run_LYSO/L2/muonic
```
