# Paddle muon analysis

From the raw waveforms of a DAQ_YY run to reconstructed cosmic muons: pulses, hits at both ends of every
scintillator paddle, events, calibration from the run itself, straight tracks with angles and time of
flight, a toy-simulation expectation, plots and a summary. Made for self-trigger runs of paddles read out
at both ends, starting with the two-layer test of 2026-11-12 (two top and two middle paddles on board 1,
channels 0–7) and then the full two layers of 2026-11-26 (nine top and nine middle paddles on boards 1–5,
from run 71). Every paddle, channel, layer and board comes from a setup file, so adding channels means
editing that file, not the code. This is the level-0 (L0) analysis; level-1 analyses read its results and
never change them: [`../trident/`](../trident/) selects trident candidates (`runNNNNN/trident`).

**No known muon values in the data processing.** Every number the analysis applies to the data is fitted
from the data themselves (speeds, offsets, resolutions, attenuation, signal peaks) or comes from the setup
file (geometry) or from signal processing (filter, timing). What muons are known to do (the cosmic flux and
its cos²θ, β = 1, the energy loss of a minimum-ionising particle) enters only the toy simulation, and every
plot that shows it says so ("simulation"). The setup is a test and may be wrong; an analysis that forced it
towards textbook values would hide that.

## Quick start

```bash
cd SJTU_TOFmeter/DAQ_YY/analysis
python3 run_analysis.py
```

```text
The run: its folder or a ROOT file of it: /data/data/jiancheng/DAQ_yy_data/run00075
Run files   : 2 ROOT files (run folder layout): run00075_file0000_....root, run00075_file0001_....root
Output folder [/data/data/jiancheng/DAQ_yy_data/run00075/muon]:
```

**A run is all its ROOT files**: testDAQ starts a new `.dat` every 2 GiB (about an hour of 18 paddles), the DAQ
makes one `.root` per `.dat`, and the analysis reads them in file order as one run (the clock runs on from
file to file). Give the run's folder (`runNNNNN/` with `dat/` and `root/`, as the DAQ app writes them from
v1.0.28; output `runNNNNN/muon`) or any file of the run, also in the old flat folder where every run lies
side by side (output `<first file>_muon` next to the files, as before). Tab completes paths; Enter keeps the
folder in brackets. A run whose `.dat` files are not all converted yet stops with a message. To skip the
questions:

```bash
python3 run_analysis.py /data/data/jiancheng/DAQ_yy_data/run00075     # all files of the run
python3 run_analysis.py /path/to/run00073_file0001_....root            # any file: still the whole run
python3 run_analysis.py /path/to/run.root --files 0                    # only file 0 (a quick look; 0-2, 0,3)
python3 run_analysis.py /path/to/run.root --out /path/to/folder
```

Older runs move into run folders with [`../scripts/organize_runs.py`](../scripts/organize_runs.py); the event
pages find the ROOT files again in the run's `root/` folder.
A 30-minute run (125 000 waveforms) takes about 2 minutes on one CPU core, a 2-hour run (497 000) about 5.
**Passes if** the last lines
read `Done in ...` and `Start with .../analysis_summary.txt`.

Before the first run, check that Python finds ROOT (as for the scripts in [`../scripts`](../scripts)):
`python3 -c "import ROOT, numpy, scipy, matplotlib; print('OK')"`. If ROOT is missing,
`source /opt/root/root_install/bin/thisroot.sh`. The setup file needs Python 3.11 or newer (`tomllib`).

## What the analysis does

`run_analysis.py` runs six scripts one after the other; each can also be run on its own on the output
folder (they ask for it, or take it as the first argument), for example after changing a setting.

| Step | Script | Reads → writes | What it does |
|---|---|---|---|
| 1 | `extract_pulses.py` | raw ROOT file → `pulses.root` | Measures every waveform: baseline, height, time, charge, shape tests (flags) |
| 2 | `build_events.py` | → `events.root` | Pairs the pulses of a paddle's two ends into hits; groups hits within 30 ns into events |
| 3 | `calibrate.py` | → `calibration.json` | Signal speed, offsets and resolution of tA − tB, attenuation, muon peak, layer time offsets |
| 4 | `reconstruct.py` | → `tracks.root` | Hit points, straight tracks, angles, time of flight; toy expectation; channel-map check |
| 5 | `make_plots.py` | → `plots/`, `analysis_summary.txt` | 30-odd plots, one per file, and the summary |
| 6 | `event_display.py` | → `event_displays/` | One page per event (views, readout heights, info table, waveforms): the first 10 tracks and 5 with several paddles of one layer (`--events 12,57`, `--several N`; `--all-events` for every track, off by default: ~640 pages, ~13 min, ~200 MB for a 30-minute run) |

### Block diagram

Every box has an ID (1a, 3d, ...): name it to ask for a change, e.g. "in 3a, fit each edge on its own".
Cylinders are input files; dotted arrows bring in a part of the setup file or the run's `.conf`.
(GitHub draws the diagram; in VS Code it needs a Mermaid extension, e.g. "Markdown Preview Mermaid Support".)

**For a slide:** [docs/pipeline.png](docs/pipeline.png) (also [.svg](docs/pipeline.svg) and [.pdf](docs/pipeline.pdf),
16:9) shows the same boxes and IDs with short labels, drawn by [docs/pipeline_diagram.py](docs/pipeline_diagram.py)
(matplotlib only: `python3 docs/pipeline_diagram.py`). When a box changes, change it in both places.

```mermaid
flowchart TB
    raw[("raw ROOT file<br/>one tree per channel, 2 ns samples")]
    conf[("run .conf<br/>pulse polarity, thresholds")]
    setup[("setup file setups/*.toml<br/>geometry, channel map, settings")]

    subgraph S1["1 · extract_pulses.py → pulses.root"]
        direction TB
        s1a["1a low-pass filter<br/>butter 80 MHz, zero-phase"]
        s1b["1b baseline and noise<br/>mean and rms of the samples up to the trigger − 20"]
        s1c["1c height (running mean of 5), 20 % crossing,<br/>rise time, charge"]
        s1d["1d shape tests → flags<br/>SHORT, NO_EDGE, NOISE, LOW: left out later<br/>SATURATED, PILEUP, SLOPE, NOISY: kept, marked"]
        s1e["1e edge template of each channel<br/>mean edge of its first 5000 clean pulses"]
        s1f["1f pulse time: template fit of the rising edge,<br/>where it reaches 20 % of the fitted height<br/>(no fit: the crossing, flag NO_FIT)<br/>minus the board and channel offsets"]
        s1a --> s1b --> s1c --> s1d --> s1e --> s1f
    end

    subgraph S2["2 · build_events.py → events.root"]
        direction TB
        s2a["2a pair the A and B pulses of each paddle<br/>tA − tB within ±(L / v + 5 ns), closest first"]
        s2b["2b hits: two-end (tA − tB, mean time, hA, hB)<br/>or one-end"]
        s2c["2c events: every hit within 30 ns of the first"]
        s2d["2d coincidences by chance<br/>(one layer shifted in time)"]
        s2a --> s2b --> s2c --> s2d
    end

    subgraph S3["3 · calibrate.py → calibration.json"]
        direction TB
        s3a["3a box fit of tA − tB, each paddle<br/>v = 2L / (hi − lo), offset = (lo + hi) / 2, σ"]
        s3b["3b attenuation: ln(hA / hB) against u<br/>λ and the gain ratio gA / gB"]
        s3c["3c muon peak: √(hA·hB) of the tracks' hits,<br/>Moyal fit, as measured"]
        s3d["3d second pass: 3a and 3b with the hits<br/>√(hA·hB) above 0.8 × the muon peak<br/>(σ also with the crossings, to compare)"]
        s3e["3e layer time offsets that β = 1 would need<br/>quoted only, never applied"]
        s3f["3f neighbouring paddles: time between their hits<br/>in one event (same height, any speed): checks<br/>the board offsets, quoted only, never applied"]
        s3a --> s3b --> s3c --> s3d --> s3e --> s3f
    end

    subgraph S4["4 · reconstruct.py → tracks.root"]
        direction TB
        s4a["4a hit point along the paddle<br/>u = −(v/2)(tA − tB − offset), error (v/2)σ<br/>as measured (tracks: points = measured)<br/>or the best estimate inside (points = inside)"]
        s4b["4b across the paddle: its centre line, error width / √12"]
        s4c["4c one point per layer<br/>neighbours within 5 ns merged (ADJACENT),<br/>else the biggest group (AMBIGUOUS)"]
        s4d["4d straight lines x(z), y(z), weights 1 / σ²<br/>zenith ± error, azimuth"]
        s4e["4e path, time of flight, β<br/>no time offsets applied"]
        s4f["4f toy cosmic muons, I0 cos²θ, through the geometry,<br/>reconstructed the same way: expected rates and angles"]
        s4g["4g channel-map check: data against the toy"]
        s4a --> s4b --> s4c --> s4d --> s4e
        s4d --> s4f --> s4g
    end

    subgraph S5["5 · make_plots.py → plots/, analysis_summary.txt"]
        s5a["5a the plots, one per file (tracks_3d also as a GIF),<br/>from every file of steps 1-4"]
        s5b["5b the run's summary: main numbers,<br/>then the summaries of steps 1-4"]
        s5a --> s5b
    end

    subgraph S6["6 · event_display.py → event_displays/"]
        s6a["6a one page per track: views with the hits and the track,<br/>info table, waveforms with the edge fits"]
    end

    raw --> S1
    S1 --> S2 --> S3 --> S4 --> S5
    S4 --> S6
    raw -.->|waveforms| S6
    conf -.->|polarity| S1
    conf -.->|thresholds| S3
    setup -.->|pulse section| S1
    setup -.->|paddles, events section| S2
    setup -.->|calibration section| S3
    setup -.->|tracks and flux sections, geometry| S4
    setup -.->|geometry| S5
    setup -.->|display section| S6
```

The ideas behind each step (the scripts' `--help` has the details):

1. **Pulse.** The front end integrates the charge: a pulse rises in ~10 ns, stays flat for ~20 ns and
   decays over ~1 µs. The waveform first goes through a low-pass filter (Butterworth, 80 MHz, run forwards
   and backwards so that no time moves) that removes the ringing at 110–190 MHz; see *The low-pass filter*.
   The *height* (running mean of 5 samples at the peak) measures the light. The *time* is where the rising
   edge reaches 20 % of the height ("constant fraction": the same point on every pulse, small or big, so
   no time walk), from a fit of the edge with the channel's own average edge; see *The pulse time*. Noise
   bursts (an oscillation that crossed the threshold) have no flat top and swing below the baseline; they
   are flagged and left out.
2. **Hit.** A muon crossing a paddle at u (cm from its centre, + towards end A) gives
   tA − tB = −2u/v + offset (v = signal speed along the paddle) and a mean time (tA + tB)/2 that does
   not depend on u. A pulse without a partner at the other end is a one-end hit.
3. **Calibration from the run itself.** Particles cross a paddle evenly along its length, so tA − tB
   spreads evenly over 2L/v: a box, smeared by the time resolution. Fitting its edges gives v (each paddle
   its own), the offset and the resolution. Light falls as exp(−d/λ) towards each end, so
   ln(hA/hB) = 2u/λ + ln(gA/gB) gives the attenuation length λ and the ends' gain ratio. The paddle's
   signal peak (most probable √(hA·hB), which does not depend on u) is taken from the tracks' hits as
   measured. No time offsets are applied between the layers: the paddles' cable delays would need a
   pulser measurement; the offsets that β = 1 would need are only quoted as text.
4. **Track.** The position along each paddle comes from the timing; across it, the paddle's centre line
   (resolution width/√12). The measured position scatters by the resolution (about 4 cm) and so lands
   beyond a paddle's end for muons near it; the track goes through the points as measured, the same as the
   hit maps show (setup `[tracks] points`; `"inside"` would use the best estimate inside the paddle, see
   *Positions beyond the paddle ends*). A straight line through the points of the layers gives the zenith θ and the
   azimuth φ of the arrival direction; the time between the layers gives the time of flight and β.
   A toy simulation (muons with I₀ cos²θ through the same geometry, reconstructed like the data) gives the
   rates and angle distributions expected for fully efficient paddles.

## The setup file

[`setups/two_layer_2026-11-12.toml`](setups/two_layer_2026-11-12.toml) describes the first test: which
channel reads which end of which paddle, where the paddles are, and the analysis settings. The analysis
uses the setup file whose `valid_from` is the latest on or before the run's date (from the file name).
**Whenever paddles, cables or positions change, copy the file, edit it and give it a new `valid_from`**;
keep the old one so old runs are still analysed with their own setup. `--setup file.toml` overrides the
choice.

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

[`setups/two_layer_2026-11-26.toml`](setups/two_layer_2026-11-26.toml) (from run 71) has nine paddles per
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

The top A ends are at the wall (−x); run 71's channel-map check (box 4g) puts both layers' A ends at the
negative end. `[display] top_up = "-x"` turns the TOP views (event pages, `setup_top_view`) so the wall is
on top; a turn, never a mirror, so they stay views from above.

### Changing the setup: the spreadsheet

The hardware lives in a spreadsheet next to the setup file, e.g.
[`setups/two_layer_2026-11-26.xlsx`](setups/two_layer_2026-11-26.xlsx): sheet `channels` (the mapping sheet:
board, IP, channel, paddle ID, side, geo_layer, geo_paddle, geo_side, optional measured x/y/z and cable
delays), sheet `layers` (z, direction, A end, pitch, first position, paddle size), sheet `setup` (name,
valid_from, wall, top_up, board offsets, notes); sheet `help` explains every column. For a new setup:

```bash
cp setups/two_layer_2026-11-26.xlsx setups/my_new_setup.xlsx   # edit rows; new name and valid_from
python3 setup_from_xlsx.py setups/my_new_setup.xlsx             # writes setups/<name>.toml + <name>_top_view.png
```

Look at the TOP view before analysing. The analysis settings (`[pulse]` … `[flux]`) are copied, comments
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
  recorded, so the 2026-11-26 setup has no board offsets. Step 3 checks this in every run (box 3f): two
  neighbouring paddles lie at the same height, so a particle crossing both gives the same time at any speed,
  and a pair on two boards must look like a pair on one board (`calibration_summary.txt`, plot
  `neighbour_times`).
- **Settings** (`[pulse]`, `[events]`, `[calibration]`, `[tracks]` for the track points, `[flux]`, `[display]`
  for the side of the room the event pages mark) are explained line by line in the file;
  every key is optional. The geometry of the first setup is the simulation design
  (`simulation/src/DetectorConstruction.cc`): replace it with the measured values.

## Outputs

In the output folder:

| File | Contents |
|---|---|
| `analysis_summary.txt` | **Start here.** The main numbers, then the summaries of steps 1–4 |
| `pulses.root` | Tree `pulses`: one entry per waveform (channel, time, height, charge, flags, ...; `edge` = the time in samples, `edge_cfd` = the 20 % crossing, `fit_amp`/`fit_rms` = the edge fit's height and rms residual); tree `templates`: each channel's edge template; tree `shapes`: average pulse per channel |
| `events.root` | Tree `hits` (one per hit, with its event number); tree `events` (one per event) |
| `calibration.json` | Every constant, with how it was found; reusable for other runs (`run_analysis.py --calibration`) |
| `tracks.root` | Tree `tracks` (one per reconstructed muon; per layer the position along the paddle the track used, `u_<layer>`, and both kinds, `u_meas_<layer>` as measured and `u_inside_<layer>` the best estimate inside); tree `points` (every two-end hit of the tracks' layers at its own paddle); tree `toy` (the toy muons, with weights in Hz and their true positions along the crossed paddles, `u_true_<layer>`) |
| `*_summary.txt` | The tables each step printed |
| `plots/*.png` | One plot per file, listed below |
| `event_displays/` | `event_<n>.png`, one page per event: the setup from above and from two sides, each paddle end's readout box coloured by its pulse height (the light sharing at a glance), every hit at its own paddle as the track fit used it, with its ±1σ error (as measured, the same as the hit maps, so near an end it can lie beyond the paddle; with `[tracks] points = "inside"` the best estimate inside and an open marker where tA − tB alone puts it), the fitted track as an arrow, the room's wall; an info table; the records and their rising edges divided by the height, where the time differences show, with the samples each edge fit used and the fitted template |

The ROOT trees can be browsed directly, e.g. `root -l tracks.root` then `tracks->Draw("theta_deg")`.

| Plot | Look for |
|---|---|
| `setup_top_view` | The setup as configured, seen from above (turned as `[display] top_up`): every paddle's name, its readout ends with the channel ids, the wall |
| `baseline_noise` | Channels with a noisy baseline (the rejected pulses per channel: the table in `pulses_summary.txt`) |
| `position_<paddle>` | Measured position along the paddle: how many lie beyond the ends, against the smearing alone |
| `tdiff_resolution_<paddle>` | How σ(tA − tB) is measured, step by step: the fit's parts, each edge zoomed (σ = the edge's width), the likelihood against σ (see *Reading the plots*) |
| `track_tdiff` | tA − tB of every paddle for the 2-hit events only (one two-end hit in each layer), one panel per paddle in rows of 3, against the simulation of tracks through both layers: the same shape and width means the timing works; dashed: the paddle's ends. Not a flat box: a track must cross where the layers overlap, near the paddles' centres |
| `tdiff_vs_ratio_<paddle>` | The same check with no calibration: raw ln(hA/hB) against raw tA − tB, 2D, with their correlation |
| `mip_<paddle>` | The signal peak of the tracks (blue) against all two-end hits (grey, mostly not muons) |
| `layer_delay_<a>_<b>` | One peak above a flat chance level (left, ±1000 ns) and its shape (right, ±10 ns) |
| `neighbour_times` | Pairs of paddles side by side: their time difference in one event; pairs on two boards like the others (board offsets right) |
| `resolutions` | Every paddle's σ(tA − tB) in ps (rising-edge fit; hollow: the 20 % crossing on the same hits) and the muon peak's FWHM/MPV (Moyal fit of √(hA·hB) of the tracks' hits), against the energy-loss fluctuations alone (simulation: Landau, 0.22 for 6 mm): the rest is light statistics and path length |
| `event_tags` | Every event in one class by the layers with a two-end hit, and every track by its tags: no tag (one paddle per layer, every hit within 3σ), ADJACENT, AMBIGUOUS, OUTSIDE and the combinations that occur |
| `event_quality` | The selection steps: all events → a paddle at both ends → a track → one paddle per layer, or several paddles of one layer |
| `event_types`, `coincidences_<a>_<b>`, `rates_vs_time` | Counts and rates; tracks per paddle pair against the toy |
| `hitmap_<layer>` | Where the tracks cross the layer, each hit as measured: along its paddle from tA − tB alone (scattered by the resolution, so hits near an end can lie beyond it), across it on the centre line (not measured); strips alongside the outer paddles: the hits per cm along each paddle, tails beyond the ends included. The track fit uses the same points (setup `[tracks] points = "measured"`) |
| `heatmap_<layer>` | TOP view heat map of the tracks' hits, as measured: one column of cells per paddle (its width across), cells along it about one position resolution σ long (the length cut into round(L/σ) equal cells), colour = hits per cm², the count in each cell; hatched: the hits beyond an end, one cell past it. Turned like the other TOP views |
| `tracks_3d` | Every track in 3D, for showing: its fitted straight line through the hit points it was fitted through (as measured, the same as the hit maps; across a paddle on its centre line, not measured), over the paddles and their readout ends; where many tracks overlap the bundle darkens. The tracks with a hit beyond a paddle end (a real muon cannot have one: the resolution put the hit there) are pale and lighter than the others, drawn under them: visible where they run alone, not the eye-catcher. PNG at 300 dpi for slides, and `tracks_3d.gif`: the view turning once around the vertical (6 s, 72 frames) |
| `zenith`, `azimuth` | The tracks' angles against the toy (5° bins) |
| `tof_residual` | Measured time of flight minus s/c, against the simulation of β = 1 with the measured resolution |
| `beta` | β over its whole measured range; shaded where no particle going down can be (β > 1, β < 0) |
| `energy_deposit` | The tracks' signal per paddle as measured (ADC); each paddle has its own scale |
| `energy_deposit_sim` | Simulation: the energy muons lose in the paddles (MeV, PDG Landau formula) |

## Read the results

`analysis_summary.txt` starts with a block like this (run 58):

```text
Coincid.  : top+middle: 639 events = 0.355 ± 0.014 Hz (by chance 0.013)
Tracks    : 639; zenith mean 24.8° (toy 24.0°)
Expected  : 730.8 tracks for fully efficient paddles; measured / expected = 0.87 ± 0.03
TOF       : measured tof - s/c median +0.00 ns, robust σ 320 ps (simulation of β = 1 with the measured
            resolution: σ 340 ps) over a median path of 33.2 cm; no layer time offsets applied
β         : median 0.99; 312 of 639 tracks measured at β ≥ 1, 5 below 0 (time resolution)
Map check : top layer y (timing) by middle paddle: slope -0.49 ± 0.44 (+1 expected), ...
```

- **Event quality**: each selection step with its count and share of all events. In run 58: 80 503
  events (hits within 30 ns), 47.8 % with a paddle seen at both ends, 639 tracks (0.8 %), of which 615 have
  one paddle per layer and 24 two neighbouring paddles of one layer (a muon crossing at their joint, or a
  shower); none had two paddles of a layer that are not neighbours.
- **DAQ triggers and events count different things.** In self-trigger mode every channel that crosses its
  threshold writes one record. The DAQ's trigger count is the number of distinct trigger times: records of
  one board in the same 2 ns tick count once. Run 59: 497 002 records, 458 406 triggers (the DAQ's
  number). The analysis then drops 14 640 records (noise bursts, too low) and keeps 482 362 pulses. It
  pairs a paddle's A and B pulses within L/v + 5 ns into two-end hits (156 656, of which 34 924 had both
  ends in one tick, one DAQ trigger) and keeps the rest as one-end hits (169 050): 325 706 hits. Hits
  within 30 ns make one event: 321 168. A muon through both layers is 4 records, up to 4 triggers,
  2 hits and 1 event. The summary and `event_quality` show this chain for every run.
- **threshold/peak** (per channel, in the paddle lines): the threshold as a fraction of that end's signal
  for a muon through the paddle's centre. A muon near the far end gives only exp(−L/2λ) of it (≈ 0.5 here),
  so thresholds above ~0.3 lose muons near the paddle ends.
- **both-ends share** (`events_summary.txt`): the fraction of a paddle's hits seen at both ends.
- **measured / expected**: the product of the paddles' efficiencies and of the true flux over the assumed
  one (70 /(m² s sr), cos²θ, sea level).
- **Speeds**: every paddle keeps its own signal speed (`v_eff_mode = "per_paddle"`; run 58 rejects one
  common speed). With `"shared"` the summary also shows each paddle's own fit and warns if they disagree.
- **Map check**: where a muon crosses the top layer along its paddles depends on which middle paddle it
  then crosses (and the other way round). The data's mean positions are fitted against the toy's as
  shift + slope × toy: slope +1 = the channel map is as the setup file says; −1 = one direction (the A/B
  cables) or one order (which paddle is 1 or 2) is the other way round. It uses the timing and,
  independently, the light sharing. A simulated run with the top cables swapped gives −1.4 ± 0.7.

## Reading the plots

- **Time resolution** (`tdiff_resolution_<paddle>`). Muons cross a paddle evenly along it, so tA − tB fills
  a box between the paddle's two ends (lo, hi); the time resolution blurs the box's edges by a Gaussian of
  σ. The model for each hit, f(t) = (1 − b)·[Φ((t − lo)/σ) − Φ((t − hi)/σ)]/(hi − lo) + b/range, is
  fitted to every hit without bins (maximum likelihood); lo, hi, σ and the background b are free.
  Panel 1: the data with the model's parts (the sharp box, the blurred box, the background). Panels 2
  and 3: each edge zoomed. The fitted edge passes 16 %, 50 % and 84 % of its step at lo − σ, lo and
  lo + σ (mirrored at hi), so σ is the width of the edge, drawn as an arrow; the same edge with σ/2 and
  1.5σ shows why the data choose σ. Panel 4: the likelihood against σ, the other parameters refitted at
  each σ. Its minimum is σ, and where −2 Δln L = 1 gives the 68 % range (run 59, TOP1: 460 ps, 451–469).
  The same σ, stored in ns as `tdiff_sigma_ns` (the files keep every time in ns; plots and summaries show
  time resolutions in ps), sets the position resolution (v/2)·σ and the mean-time resolution σ/2.
  It assumes muons evenly along the paddle; the plateau is flat within a few % here.
- **Attenuation** (numbers in `calibration_summary.txt`). A hit at u (cm from the centre, + towards end A) is L/2 − u
  from end A and L/2 + u from end B. The light reaching an end falls as exp(−distance/λ), so
  hA ∝ gA·exp(−(L/2 − u)/λ) and hB ∝ gB·exp(−(L/2 + u)/λ), and the energy deposit cancels in their ratio:
  ln(hA/hB) = 2u/λ + ln(gA/gB). The y axis is that log ratio (right axis: the ratio hA/hB itself), the x
  axis the position from the timing. The slope of the straight line gives λ (λ ≈ 30 cm here: the light
  halves every λ ln 2 ≈ 21 cm), its value at u = 0 the gain ratio of the ends. λ does **not** come from the
  edges of the tA − tB box: those give only the signal speed v, which sets the position scale. The fitted
  line looks S-shaped because measured positions beyond the ends come from hits near the ends.
  `tdiff_vs_ratio_<paddle>` makes the same comparison with nothing calibrated: the raw height ratio
  against the raw time difference. A hit nearer end A gives A more light and gives it earlier, so the two
  must follow each other if the light fades along the paddle. Runs 56–58: rank correlation −0.89 to −0.95
  in every paddle (−0.93 in run 58), and the medians lie on a straight line that flattens only beyond the
  ends. The scatter of ln(hA/hB) around the attenuation line (0.24–0.27) is about what the timing's own
  position error alone gives (2/λ × 4 cm ≈ 0.27), so the light sharing places a hit at least as well as the
  timing; telling the two apart needs a third measurement (a third layer's track, or a source).
- **Coincidences** (`coincidences_<a>_<b>`). Each cell: tracks measured through that paddle pair, the
  simulation's number, and their ratio. The simulation sends cosmic muons with the sea-level flux
  I = I₀ cos²θ, I₀ = 70 /(m² s sr) (PDG, muons above ~1 GeV) through the setup's paddles in straight lines,
  every paddle fully efficient, for the run's duration. The ratio is the pair's efficiency times the true
  over the assumed flux (the lab's floors above, the altitude and the soft component change the flux).
- **Two paddles of one layer**. The bars touch; a track crossing a layer near the joint of two bars at an
  angle goes through both inside the 0.6 cm thickness. The simulation predicts this for 4.2 % of the tracks
  (27 in run 58); 24 were measured. The hit map and the event pictures show each bar's own hit; the
  track's point for the fit is their mean, weighted by the signal.
- **Why √(hA·hB)** (`mip_<paddle>`, `energy_deposit`). A deposit E at position u gives
  hA = gA·E·exp(−(L/2 − u)/λ) and hB = gB·E·exp(−(L/2 + u)/λ). In the product the two distances add up to
  the paddle's length, whatever u is: hA·hB = gA·gB·E²·exp(−L/λ). So √(hA·hB) = √(gA·gB)·exp(−L/2λ)·E is
  proportional to the deposit and, for a light loss that is one exponential, independent of where the
  paddle was hit; the plain mean (hA + hB)/2 grows towards the ends like cosh(u/λ). It is a signal in
  ADC, not an energy: the gains and the light yield are inside. In run 58 the tracks' √(hA·hB) is flat
  within ±5 % over the middle 24 cm and 16–42 % higher in the outer 13 cm (the mean (hA + hB)/2: 23–70 %).
  Half of that is the path: tracks hitting near an end are inclined (mean 1/cos θ 1.16 there, 1.06 at the
  centre). The ~10 % left is largest (+26 %) where the far end has the highest threshold (TOP2's B side,
  far end A at 0.62 of its muon signal): near an end only the larger deposits pass the far end's threshold.
  A run with lower thresholds would tell this apart from a light loss that is not one exponential.
- **β** (`beta`). β = path / (c × time of flight). The flight between the layers lasts ~1.1 ns and is
  measured with σ ≈ 350 ps, so half the tracks come out at β > 1: not faster than light, but measured too
  fast. The plot shows every track from −1 to 3 (the outer bins hold the few beyond), shaded where no
  particle going down can be: β > 1, and β < 0, where the lower layer fired first (a particle going up, or
  the resolution). The simulation of β = 1 particles with the same resolution lies over the data. The full
  TOF-meter (top to bottom 70 cm) and better timing will separate slow particles.
- **Energy and the track angle** (`energy_deposit`). A minimum-ionising particle loses
  energy at a nearly constant rate per cm of path (dE/dx ≈ 2 MeV/cm in plastic), and that rate does not
  depend on the angle. The energy deposited in a slab does: a track at zenith θ crosses thickness / cos θ
  of it, so it deposits 1/cos θ times more (1.41 times at 45°). Its run 58 test on the data (plot `signal_vs_path`, removed
  2026-11-26): the signal rose with 1/cos θ (from 1.01 to 1.30 times the peak; "∝ path" χ² 10 for 7,
  "no dependence" χ² 105 for 7). Without the angle the peak of the tracks is ~10 % higher and 15–25 %
  wider than for vertical tracks; the analysis quotes it as measured and leaves the angle correction to
  plots that say so.

## The low-pass filter

Most channels ring at 110–190 MHz (2–6 times more noise power there than at 2–40 MHz; ch6 also at
50 MHz), far above the 35–50 MHz a 10 ns edge needs. Run 58 analysed with each filter setting (σ(tA − tB)
errors ±15 ps):

| Filter | σ(tA − tB), ps: TOP1 / TOP2 / MID1 / MID2 | TOF σ | Positions > 3σ beyond the ends |
|---|---|---|---|
| none | 509 / 596 / 566 / 613 | 373 ps | 0.23 % |
| Gaussian 120 MHz | 499 / 546 / 546 / 563 | 356 ps | 0.14 % |
| Gaussian 80 MHz | 495 / 522 / 537 / 519 | 360 ps | 0.12 % |
| Gaussian 40 MHz | 528 / 528 / 550 / 544 | 366 ps | 0.08 % |
| **Butterworth 80 MHz** (used) | **504 / 502 / 534 / 505** | **338 ps** | 0.14 % |
| Gaussian 60 MHz, time from the raw samples | 510 / 592 / 566 / 607 | 374 ps | 0.21 % |

The filter improves the timing, most for the noisy channels (TOP2 and MID2 by 18 %), and halves the far
position outliers. Below ~60 MHz it starts to slow the edge (TOP1 gets worse). Both filters are run forwards
and backwards (zero phase), so they move no pulse in time; the baseline noise in `pulses_summary.txt` is
always measured on the raw samples. Settings: `[pulse]` `lowpass_mhz` (0 = off), `lowpass_kind`,
`lowpass_timing`; or `--lowpass 0` to compare without it. A simulated run (white noise, no ringing) gives
the same constants with and without the filter.

## The pulse time: a fit of the rising edge

Each pulse's time comes from a least-squares fit of its rising edge with its channel's own **template**
(`[pulse] timing = "fit"`, the default):

1. The 20 % crossing between two samples gives every pulse a first time.
2. A channel's template is the mean edge of its first 5000 clean pulses (no flag, height ≥ 300 ADC):
   each pulse divided by its height and placed at its crossing, averaged in bins of 0.1 sample (0.2 ns),
   then smoothed by a Gaussian of σ = 0.2 sample (0.4 ns) so that the fit does not follow the bins' noise
   (the edge itself spans 6 samples). It comes from the run itself, so no pulse shape is assumed, and it
   is shifted so that it crosses 20 % exactly at its zero (tree `templates` in `pulses.root`). With fewer than
   50 clean pulses a channel keeps the crossing.
3. Every pulse is fitted with *height × template(t − t₀)* over the 9 samples −4 … +4 around its crossing
   (−10 … +8 ns): the edge from before it starts to near 80 % of the top, not the flat top. Height and t₀
   are both free. t₀ is searched on a grid of 0.025 samples within ±1.5 samples (3 ns) of the crossing,
   and a parabola through the three best points refines it. The pulse time is t₀, where the fitted edge
   reaches 20 % of the fitted height.
4. A pulse that cannot be fitted (its window runs past the record's end, or t₀ sits at the grid's limit)
   keeps its crossing and gets the flag NO_FIT: 70 of 497 002 pulses in run 59.

**Why 20 % and not the start of the pulse.** The template is fitted as one rigid curve, so every point
of it moves with t₀ and gives the same resolution. The start (where the steepest tangent meets the
baseline, 1.9–2.0 ns before the 20 % point here) is a constant offset per channel, drawn on the template
plot. A straight line fitted to each pulse's edge and extrapolated to the baseline is 25–40 % worse: the
foot of the pulse has the smallest slope, and the extrapolation multiplies the slope's error.

Run 58, the same 29 000 muon-like two-end hits for every method (errors ±15 ps):

| Pulse time | σ(tA − tB), ps: TOP1 / TOP2 / MID1 / MID2 | Layer time difference, robust σ |
|---|---|---|
| 20 % crossing between two samples | 482 / 603 / 412 / 490 | 344 ps |
| **edge fit, samples −4 … +4, template smoothed** (used) | **475 / 577 / 387 / 484** | **337 ps** |
| the same, template of only 50 pulses | 480 / 573 / 390 / 492 | 322 ps |
| the same, template not smoothed | 481 / 577 / 398 / 489 | 337 ps |
| *variants below: template not smoothed, compare with the row above* | | |
| edge fit, −3 … +3 (edge only partly) | 506 / 608 / 399 / 526 | 379 ps |
| edge fit, −5 … +5 | 474 / 596 / 404 / 482 | 336 ps |
| edge fit with the flat top, −4 … +8 | 496 / 606 / 432 / 519 | 384 ps |
| edge fit with a free baseline | 497 / 606 / 412 / 486 | 343 ps |
| template re-made from the fitted times | 485 / 593 / 411 / 509 | 342 ps |
| edge fit with the height fixed to the measured one | 573 / 663 / 495 / 586 | 420 ps |
| straight line through the edge, read at 20 % | 490 / 613 / 411 / 499 | 374 ps |
| the same line extrapolated to the baseline (start) | 648 / 725 / 513 / 632 | 474 ps |

- **The fit gains 1–6 %** over the crossing (MID1 −6 %, TOP2 −4 %) and is nowhere worse on these data.
  Without the smoothing a template of 250 pulses or fewer made MID2 5 % worse; smoothed, 50 pulses are as
  good as 5000. The gain is small because the detector, not the noise, sets the resolution. The baseline
  noise divided by the edge's slope accounts for only 150–200 ps of σ(tA − tB) = 420–610 ps. The other
  400–570 ps is the scintillation light's own time spread (decay time, few photons at the far end,
  different light paths), which no pulse analysis can remove. With more noise or fewer photons per pulse,
  the fit gains more.
- **The height must stay free.** Fixing it to the measured height makes the timing about 20 % worse: the
  flat top of these pulses does not follow the edge exactly. A fit that takes its height from the edge
  alone is immune to that; the crossing, taken low at 20 %, only partly.
- **Simulated run** (one rigid pulse shape plus white noise): both methods give the same constants (all
  within 2σ of the truth). There the crossing is about 1 % better than the fit, and the fit with a fixed
  height about 1 % better than the crossing, because a rigid shape makes the flat-top height exact. Real
  pulses are not rigid, so the free-height fit wins on the data.

To check the fit on a run:

- `pulses_summary.txt`: for each channel the template (pulses, 10–90 % rise, start), the share of pulses
  fitted, the median and spread of fit − crossing (+0.05 ns and 120–150 ps in run 58), and the fit's rms
  residual against the baseline noise; warnings if `fit_window` misses the edge.
- `calibration_summary.txt` and the *Timing* line of `analysis_summary.txt`:
  σ(tA − tB) of the same hits with the fit and with the crossing, in every run.
- `event_displays/`: in the zoom of the rising edges, the samples each fit used and the fitted template.

Settings in `[pulse]`: `timing` (`"fit"` or `"cfd"`), `fit_window`, `fit_max_shift`, `template_pulses`,
`template_min_height`, `template_min_pulses`. To compare without the fit, use `--timing cfd` on
`run_analysis.py` or `extract_pulses.py`.

## Positions beyond the paddle ends

A muon cannot cross outside a paddle, but its *measured* position can lie beyond the end: the position comes
from tA − tB with a resolution of about 4 cm, so a muon 1 cm from the end is measured beyond it almost half
the time. For muons spread evenly along a 40 cm paddle that puts 2σ/(√(2π) L) ≈ 8 % of the hits beyond the
ends, and that is what the data show (`position_<paddle>.png`, run 58: 7.5–8.5 % measured, 7.5–8.0 % from
the resolution). Far beyond (more than 3σ) Gaussian smearing gives 0.01 %; there were 0.2 % without the
filter, small pulses whose edge time the ringing had pulled, and 0.06–0.13 % with it.

The setup's `[tracks] points` chooses the point a track goes through:

- `"measured"` (the default since 2026-11-14): the measured position itself, its error the resolution σ:
  exactly what the data show, the same points as the hit maps. Near an end the point, and so the track,
  can lie beyond the paddle (run 59: 9.7 % of the tracks have such a point); the event pages and `tracks_3d`
  draw it there. In the toy muons of the setup (run 59 resolutions) u ± σ holds the true position for
  68.4 % of the hits (68.3 % is right), but for 58 % of those measured within σ of an end and 35 % of those
  measured beyond it: those are mostly the ones the resolution scattered outwards. The zenith error holds
  the true zenith for 68.3–70.0 % of the toy tracks in each 10° range up to 45°; the zenith comes out
  1.1° high on average (4.5° below 10°: a zenith angle cannot be negative; simulated run +1.5 ± 8.3°).
  The toy is reconstructed the same way, so data and expectation compare like with like.
- `"inside"`: the best estimate given that the muon crossed inside: the measurement's Gaussian cut to the
  paddle, its mean as the point and its spread as the error. It always lies inside and moves hits near the
  ends inwards (run 59: the zenith of 20 % of the tracks changes by more than 2°, mean 25.0° → 23.9°). In a
  simulated run it and the filter together brought the position error along the paddle from 5.4 to 4.6 cm
  and the zenith error from 8.3° to 7.3°. Its ±1σ ranges hold the true position for 68.3–68.6 % of the toy
  hits (65–70 % near the ends), the zenith error for 67–73 %. The event pages then add an open marker where
  tA − tB alone puts a hit that lies beyond its paddle's end.

`tracks.root` keeps both positions (`u_meas_<layer>`, `u_inside_<layer>`; `u_<layer>` is the one used), and the
flag OUTSIDE marks a measurement more than 3σ beyond its paddle.

## Check the analysis with a simulated run

[`tests/make_fake_run.py`](tests/make_fake_run.py) simulates a run with known constants (cosmic muons and a
low-energy background through the setup's paddles, the measured pulse shape, noise, self-trigger records)
and writes it in the raw2root_new format; [`tests/check_fake_run.py`](tests/check_fake_run.py) compares the
analysis with the truth:

```bash
python3 tests/make_fake_run.py /path/to/test_folder                  # 600 s; --swap-top-ends to test the map check
python3 run_analysis.py /path/to/test_folder/fake_run_20261112_120000.root --out /path/to/test_folder/fake_muon
python3 tests/check_fake_run.py /path/to/test_folder/fake_muon
```

**Passes if** the constants agree with the truth within about 2σ and the position residuals have a mean
near 0. On 2026-11-13 (filter and edge fit on, no assumptions): each paddle's signal speed 15.7–16.2
(truth 16.0) cm/ns, λ 37.3–38.3 (38.0) cm, offsets and signal peaks within 1.1σ (the peak as measured
equals the truth times the tracks' path factor, ×1.09–1.10), σ(tA − tB) 580–740 ps against √2 × the
simulated jitter, 640 ps (the noise adds to it), positions unbiased (rms 1.1 cm across a paddle,
5.3–5.4 cm along it as measured), zenith +1.5 ± 8.3° (2026-11-14, track points as measured; with
`points = "inside"` 4.5–4.9 cm and −0.9 ± 7.3°). With no time offsets applied, the measured time of flight
carries the simulated cables' delays (+0.11 ns); after them 0.00 ns remain. `--timing cfd` gives the
same constants (see *The pulse time*).

## Reference: runs 56–59 (2026-11-12/13, board 1, thresholds 400 ADC; run 56: 600; filter and edge fit on)

| | run 56 (40 s) | run 57 (10 min) | run 58 (30 min, longer window) | run 59 (2 h) |
|---|---|---|---|---|
| DAQ records / triggers | 1 973 / 1 848 | 44 248 / 40 914 | 124 516 / 114 605 | 497 002 / 458 406 |
| Events / with a paddle at both ends | 1 374 / 39 % | 26 968 / 49 % | 80 503 / 48 % | 321 168 / 48 % |
| Tracks (top + middle) | 11 | 205 | 639 | 2 509 |
| Rate | 0.28 ± 0.08 Hz | 0.342 ± 0.024 Hz | 0.355 ± 0.014 Hz | 0.348 ± 0.007 Hz |
| Measured / expected | 0.68 ± 0.21 | 0.84 ± 0.06 | 0.87 ± 0.03 | 0.86 ± 0.02 |
| Signal speed (each paddle) | 16.3–22.2 cm/ns (too few hits) | 14.7–16.9 cm/ns | 14.5–16.7 cm/ns | 14.5–16.4 cm/ns |
| σ(tA − tB), edge fit | 490–1000 ps | 450–610 ps | 400–580 ps | 430–550 ps |
| σ(tA − tB), same hits, 20 % crossing | 430–1120 ps | 460–620 ps | 420–610 ps | 450–560 ps |
| Position resolution along a paddle | 4.0–9.9 cm | 3.3–5.1 cm | 2.9–4.9 cm | 3.1–4.5 cm |
| Signal peak of the tracks √(hA·hB) | 796–982 ADC (all hits) | 671–964 ADC | 694–991 ADC | 692–945 ADC |
| TOF − s/c, median and robust σ (no offsets) | −0.05 ns, 560 ps (11 tracks) | +0.06 ns, 340 ps | +0.00 ns, 320 ps | −0.00 ns, 330 ps |
| Tracks measured at β ≥ 1 | 6 of 11 | 93 of 205 | 312 of 639 | 1 243 of 2 509 |
| Zenith mean (toy), track points as measured | 29.5° (25.9°) | 26.0° (24.2°) | 24.8° (24.0°) | 25.0° (23.9°) |

- The edge fit against the crossing, same hits: run 59 TOP1 −4.8 %, TOP2 −2.5 %, MID1 −4.7 %, MID2
  −2.3 %; run 58 −2.3 / −3.5 / −5.0 / −0.8 %; run 57 −9.5 / −1.6 / −2.8 / +1.6 %. Run 56 has too few hits
  (72–218 per paddle, background included) for the comparison.

- Two-end hits per paddle are 2–4 times the expected muon rate: single paddles also see electrons, gammas
  and radioactivity, mostly below the muon peak (`mip_<paddle>.png`).
- ch6 (MID2-A) flags up to 31 % of its triggers as noise bursts, ch2 (TOP2-A) 14 % (run 57).
- Thresholds were 0.38–0.62 of the muon signal at the paddle centre (run 58); TOP2-A is the highest.
- The amplifiers clip at raw 14 600–15 100 ADC (6300–6900 above the baseline): a few dozen pulses per
  channel above ~7 muon peaks pile up there. `max_raw_adc = 14500` flags them SATURATED.
- Map check (run 58): the middle layer follows TOP1/TOP2 as expected (slope +1.36 ± 0.45); the top layer's
  position along its paddles does **not** follow MID1/MID2 (slopes −0.49 ± 0.44 timing, −0.09 ± 0.42
  light; +1 excluded at 3.4 and 2.6σ; run 59: −0.51 ± 0.22 and −0.46 ± 0.22). To check: are TOP1A/TOP2A (ch0, ch2) at the wall, and is BOTTOM1
  (ch4/ch5) the middle paddle nearer the wall? Also the top hits sit 1.4 ± 0.4 cm towards −y (run 59: 1.6 ± 0.2).
- `track_tdiff`: the middle paddles' 2-hit events are centred on the simulation (run 59: +0.00 and
  −0.05 ± 0.05 ns); both top paddles sit +0.18 and +0.22 ± 0.04 ns off, 1.4–1.8 cm towards −y (the same
  in runs 57 and 58, and like the map check's shift). Only 42 ± 1 % of the inclined tracks arrive from the
  wall side (+y), against 50 % in the simulation (±x: 50 %). Both numbers come from the same top-layer
  positions, so they cannot tell a top layer placed ~1.6 cm off from fewer muons arriving through the
  wall. Measuring the paddles' positions, or a run with the setup turned by 180°, would.

## Known limitations

- **Geometry not measured**: sizes and the 30 cm between the layers are the simulation design. The
  expected rates, angles, path lengths and β depend on them.
- **End losses can bias the signal speed.** With thresholds near the muon signal the far end misses
  particles near the paddle ends, the tA − tB box looks narrower and v comes out high, more for higher
  thresholds (run 58: TOP2 16.5 with the highest threshold, MID1 14.4 cm/ns with the lowest). Positions
  near the ends can then be off by about (Δv/v) × L/2 ≈ 1–2 cm. Lower thresholds remove it.
- **No time offsets between the paddles.** Their cable delays are unknown; the time of flight and β are
  as measured (the delays happen to be small here: TOF − s/c median +0.02 ns in runs 58 and 59). A pulser into all
  channels would measure them without assuming anything about the particles.
- The box fit assumes muons evenly along the paddle. Low-energy hits (mostly near the centre) are removed
  by a cut on √(hA·hB) > 0.8 × the muon peak; without it a simulated run gave v 7 % too high.
- With two layers the track goes through both points, so nothing checks a single hit; a third layer
  would give a χ² per track and a direct calibration of the middle layer's positions.
- The filter was chosen on run 58's ringing, the edge fit's window on its edge (10–90 % in 12 ns);
  another front end (faster or slower pulses) needs its own scan. `pulses_summary.txt` warns when
  `fit_window` ends before the edge reaches 80 % or starts less than a sample before the pulse.
- Checked on self-trigger runs (trigmode 0) only. Other trigger modes may place the trigger elsewhere in
  the record.
- Reads DAQ_YY files only (raw2root_new format). Another DAQ needs its own reader for step 1.
- The toy has no efficiencies, no soft component and no building above the lab.

## Units and conventions

- Times in ns, lengths in cm, angles in degrees, speed as β = v/c; pulse heights in ADC counts above the
  baseline, charges in ADC × ns. Samples and ttt ticks are 2 ns.
- u: position along a paddle from its centre, positive towards the end that channel A reads.
- Zenith θ from the vertical; azimuth φ of the direction the muon came from, 0 = from +x, 90° = from +y.
- Pulse flags (`pulses.root`, column `flags`; explained in `pulses_summary.txt`): SHORT, NO_EDGE, NOISE,
  LOW are rejected; SATURATED, PILEUP, SLOPE, NOISY and NO_FIT (no edge fit: the time is the 20 % crossing)
  are kept.
- Track flags (`tracks.root`): ADJACENT (hits in neighbouring paddles merged), AMBIGUOUS (hits in
  separate paddles of one layer: the biggest used), OUTSIDE (a position > 3σ beyond a paddle's end).
- Python + PyROOT, one thread; progress bars on stderr; the plot style of `../scripts/daqyy_common.py`,
  which every script imports (keep the folders together).
