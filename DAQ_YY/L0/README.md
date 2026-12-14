# L0: from the raw waveforms to the track events

The first level of the paddle muon analysis ([`../ANALYSIS.md`](../ANALYSIS.md), boxes 0a–0f). It does only what
the raw data need, with no calibration: every waveform's baseline, pulse height and time (a fit of the rising
edge), its trigger time tag; the event matching (a paddle's two ends paired into hits, hits within 30 ns into
events); the run's information and event-quality plots. Then it keeps only the **track events**, a few per cent of
the events (5-9 % in runs 102-118), in one compact file, `l0.root`, which the next levels read. Most events are one end of one paddle (noise,
radioactivity, single particles); L1 never needs them one by one, only in L0's counts.

```bash
cd SJTU_TOFmeter/DAQ_YY/L0
python3 run_l0.py                                          # asks for the run and the output folder
python3 run_l0.py /data/data/jiancheng/DAQ_yy_data/raw/run00075     # all files of the run -> run00075/L0
python3 run_l0.py /path/to/run00073_file0001_....root            # any file: still the whole run
python3 run_l0.py /path/to/run.root --files 0                    # only file 0 (a quick look; 0-2, 0,3)
python3 run_l0.py /path/to/run.root --out /path/to/folder
python3 run_l0.py RUN --timing cfd                                # times from the 20 % crossing, not the fit
python3 run_l0.py RUN --keep-work                                 # keep work/ (~250 MB for 2 h): then
python3 run_l0.py RUN --keep-work --from 3                        #   steps 3-4 can be redone alone
python3 run_l0.py --multi 74-76                                   # several runs, each in its own L0 folder
python3 run_l0.py --multi 78-90 --jobs 4                          # 4 runs at a time (one core, ~2 GiB each)
python3 run_l0.py --multi                                         # list the runs and ask
```

**A run is all its ROOT files**: testDAQ starts a new `.dat` every 2 GiB (about an hour of 18 paddles), the DAQ
makes one `.root` per `.dat`, and L0 reads them in file order as one run (the clock runs on from file to file).
Give the run's folder (`runNNNNN/` with `dat/` and `root/`, as the DAQ app writes them from v1.0.28; output
`runNNNNN/L0`) or any file of the run, also in the old flat folder where every run lies side by side (output
`<first file>_L0` next to the files). A run folder that cannot be written (a DAQ run in `raw/`) gets
its results in one folder beside it, `runNNNNN_analysis/L0/`. Tab completes paths; Enter keeps the folder in brackets. A run whose `.dat` files are
not all converted yet stops with a message.

**Several runs (`--multi`).** Each run gets its own L0, exactly as if run alone, one after the other, each in a fresh
process so that its memory is freed before the next; a run that fails is reported and the next one goes on, with a
table of the outcomes at the end. Runs by number, range, comma list or path (numbers find the run folders in
`DAQ_yy_data/` and `DAQ_yy_data/raw/`); without any, the runs are listed (files, size, planned length, L0 and L1
done or not) and asked for. `--out` and `--files` are per run and not allowed with `--multi`. With `--jobs N` (at
most 90 % of the cores) N runs go at once; each run's messages go to its `L0.log` beside its L0 folder, the screen
shows when each run starts and ends and every 5 minutes the step each running run is in, and a new run starts
only while 4 GiB of memory is free. **Passes if** the last lines read `Done in ...` and
`Start with .../l0_summary.txt`.

| Step | Script | Reads → writes | What it does |
|---|---|---|---|
| 1 | [`extract_pulses.py`](extract_pulses.py) | raw ROOT files → `work/pulses.root`, `pulses_summary.txt` | Every waveform: low-pass filter, baseline and its noise, height, charge, rise time, shape tests (flags), the pulse time from the rising-edge fit, the trigger time tag and the busy time (boxes 0a, 0b) |
| 2 | [`build_events.py`](build_events.py) | → `work/events.root`, `events_summary.txt` | Event matching: a paddle's A and B pulses paired one to one within L/v + 5 ns (closest first; v from the setup, 15 cm/ns) into two-end hits, the rest one-end hits; hits within 30 ns of an event's first into events; coincidences expected by chance (box 0c) |
| 3 | [`l0_file.py`](l0_file.py) | → `l0.root` | Keeps the track events with their hits and pulses, the edge table of every two-end hit, the run's information (boxes 0d, 0e) |
| 4 | [`l0_plots.py`](l0_plots.py) | → `plots/`, `l0_summary.txt` | The quality plots from the full work files, and the summary (box 0f) |

`work/` (every waveform's pulse, every hit and event) is removed at the end unless `--keep-work`. Each step runs in
its own child process and prints its peak memory (`step N peak memory: … GiB`); a 2-hour run (2.4 million
waveforms) takes ~12 minutes on one core and peaks at ~1.9 GiB (step 1).

## What l0.root keeps

| Tree | One entry per | Columns |
|---|---|---|
| `events` | track event: hits (either end) in two layers or more (`keep` bit 1: a particle crossed the setup; this also keeps the events where one layer fired at one end only, which the efficiency needs), or two-end hits in two paddles side by side of one layer (`keep` bit 2: L1's board-offsets check) | `event` (the number in the run's full list of events: the same in L0, L1 and L2), `t_ns`, `duration_ns`, `n_hits`, `n_ab_<layer>`, `n_one_<layer>` (two-end and one-end hits per layer), `layers_ab`, `paddles_ab`, `n_layers_ab`, `keep` |
| `hits` | hit of those events | `paddle`, `layer`, `kind` (0 = both ends, 1 = A only, 2 = B only), `t_ns` ((tA + tB)/2, or the one end's time), `tA_ns`, `tB_ns`, `tdiff_ns`, `hA`, `hB`, `qA`, `qB`, `flagsA`, `flagsB`, `pulseA`, `pulseB` (rows of `pulses`), `chA`, `chB`, `event`, `hit` (the number in the run's full list of hits) |
| `pulses` | pulse of those hits | every column of step 1: `channel`, `board`, `entry` (the raw record: the event pages read its waveform), `ttt` (trigger time tag), `tbusy`, `t_ns`, `edge`, `edge_cfd`, `fit_amp`, `fit_rms`, `baseline`, `baseline_rms`, `height`, `charge`, `rise_ns`, `flags`, ... |
| `edges` | **every** two-end hit of the run | `paddle`, `tdiff_ns`, `hA`, `hB`, `flags` (both ends'), `tdiff_cfd_ns` (the same hit timed with the 20 % crossings): L1 fits the paddles' tA − tB edges on all muons crossing a paddle; the hits of tracks alone are ~10 × fewer and thin out near the paddle ends (the other layer is only 37.6 cm wide, 30 cm away) |
| `channels` | channel | records, pulses used, rate, DAQ threshold, baseline noise (median, 16 and 84 %), dead time, median height, fitted share, flagged waveforms per flag |
| `paddles` | paddle | pulses at each end, two-end and one-end hits, two-end rate |
| `templates`, `shapes` | channel × point | each channel's rising-edge template and mean pulse shape |
| `info` (JSON) | the run | files, start, length, setup, settings, trigger sample, the totals (records, triggers per board, pulses used, hits, events), events by the layers with a two-end hit, coincidences with the numbers expected by chance, per-paddle and per-channel numbers, what was kept |

Run 73 (2 h): 2 405 152 records, 2 218 683 triggers, 1 502 202 events → 46 815 kept (42 776 with hits in both
layers, 4 039 with side-by-side two-end hits in one layer), 100 910 hits, 196 165 pulses; edge table 792 047
two-end hits; `l0.root` 33 MiB (before the levels, the run's L0 files were ~290 MB).

## Outputs

| File | Contents |
|---|---|
| `l0_summary.txt` | **Start here.** The run's main numbers (files, length, pulses, triggers, noise, each paddle's hits and thresholds, the chain from records to events, event quality, coincidences, what `l0.root` keeps), then the summaries of steps 1 and 2 |
| `l0.root` | The L0 data file (above) |
| `pulses_summary.txt` | Step 1: one line per channel (records, used, rate, flags, height, noise, dead time), the edge templates and fits |
| `events_summary.txt` | Step 2: hits per paddle (both ends, one end), events by layers, coincidences with chance, events per paddle pair |
| `plots/*.png` | One plot per file (below) |

| Plot | Look for |
|---|---|
| `setup_top_view` | The setup as configured, seen from above (turned as `[display] top_up`): every paddle's name, its readout ends with the channel ids, the wall, the setup's objects (dashed outlines, e.g. the Al block and the LYSO); paddles right above each other get one label line each, the higher layer first (a layer right under another one is hidden by it) |
| `setup_3d` | The same setup in 3D, true proportions: each layer apart at its height, its paddles' directions, the A ends (dark, names beside them) and B ends (light), the wall and the setup's objects (e.g. the Al2 plate, the Al block, the LYSO) |
| `baseline_noise` | Channels with a noisy baseline: the rms of the raw baseline samples of the pulses used (rejected records such as noise bursts left out), and per channel the pulses used of all its records (the flags per channel: the table in `pulses_summary.txt`) |
| `layer_delay_<a>_<b>` | One peak, far above the chance level (left, ±1000 ns; the expected number of chance pairs is in the caption, the few pairs far from the peak are partly later hits of the same particle) and its shape (right, ±10 ns): the event window holds the coincidences; side peaks come from channels with slow rising edges (named in the caption) |
| `event_types` | Events by the layers with a two-end hit (one dot per kind; 'top' = two-end hits in the top layer only) |
| `rates_vs_time` | Two-end hit rate per layer and coincidence rate over the run, with Poisson errors: steady, or a problem during the run |

**DAQ triggers and events count different things.** In self-trigger mode every channel that crosses its threshold
writes one record. The DAQ's trigger count is the number of distinct trigger times: records of one board in the same
2 ns tick count once. Run 59: 497 002 records, 458 406 triggers (the DAQ's number). L0 then drops 14 640 records
(noise bursts, too low) and keeps 482 362 pulses. It pairs a paddle's A and B pulses within L/v + 5 ns into two-end
hits (156 656) and keeps the rest as one-end hits (169 050): 325 706 hits. Hits within 30 ns make one event:
321 168. A muon through both layers is 4 records, up to 4 triggers, 2 hits and 1 event. The summary
(`l0_summary.txt`, "Event quality") shows this chain for every run. The both-ends share (`events_summary.txt`) is the fraction of a
paddle's hits seen at both ends.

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
   is shifted so that it crosses 20 % exactly at its zero (tree `templates` in `l0.root`). With fewer than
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
- L1's `calibration_summary.txt` and the *Timing* line of `l1_summary.txt`: σ(tA − tB) of the same
  hits with the fit and with the crossing (L0's edge table keeps both), in every run.
- the waveform pages of L2 muons (`event_displays/event_<n>_waveforms.png`, with `--waveforms`): in the
  zoom of the rising edges, the samples each fit used and the fitted template.

Settings in `[pulse]`: `timing` (`"fit"` or `"cfd"`), `fit_window`, `fit_max_shift`, `template_pulses`,
`template_min_height`, `template_min_pulses`. To compare without the fit, use `--timing cfd` on
`run_l0.py` or `extract_pulses.py`.


## Check with a simulated run

[`../tests/make_fake_run.py`](../tests/make_fake_run.py) simulates a run with known constants (cosmic muons and a
low-energy background through the setup's paddles, the measured pulse shape, noise, self-trigger records) and
writes it in the raw2root_new format; [`../tests/check_fake_run.py`](../tests/check_fake_run.py) compares L0, L1 and
L2 muons with the truth:

```bash
cd SJTU_TOFmeter/DAQ_YY
python3 tests/make_fake_run.py /path/to/test_folder                 # 600 s; --swap-top-ends to test the map check
python3 L0/run_l0.py /path/to/test_folder/fake_run_20261112_120000.root
python3 L1/run_l1.py /path/to/test_folder/fake_run_20261112_120000_L0
python3 L2/muons/run_muons.py /path/to/test_folder/fake_run_20261112_120000_L1 --to 3
python3 tests/check_fake_run.py /path/to/test_folder/fake_run_20261112_120000_L0
```

**Passes if** the constants agree with the truth within about 2σ and the position residuals have a mean near 0
(2026-12-03, with the levels: signal speeds 15.7–16.2 (truth 16.0) cm/ns, λ 37.3–38.2 (38.0) cm, every simulated
muon through both layers reconstructed).

## Known limitations

- Checked on self-trigger runs (trigmode 0) only. Other trigger modes may place the trigger elsewhere in the record.
- Reads DAQ_YY files only (raw2root_new format). Another DAQ needs its own reader for step 1.
- The filter was chosen on run 58's ringing, the edge fit's window on its edge (10–90 % in 12 ns); another front
  end (faster or slower pulses) needs its own scan. `pulses_summary.txt` warns when `fit_window` ends before the
  edge reaches 80 % or starts less than a sample before the pulse.
- The events L0 does not keep (a hit in one layer only) are gone after L0, except in its counts: an analysis that
  needs them one by one must run L0 with `--keep-work` and read `work/events.root`.

## Units and conventions

- Times in ns, pulse heights in ADC counts above the baseline, charges in ADC × ns. Samples and ttt ticks are 2 ns,
  tbusy ticks 4 ns. Time resolutions are shown in ps (the files keep every time in ns).
- Pulse flags (`pulses`, column `flags`; explained in `pulses_summary.txt`): SHORT, NO_EDGE, NOISE, LOW are left out
  of the hits; SATURATED, PILEUP, SLOPE, NOISY and NO_FIT (no edge fit: the time is the 20 % crossing) are kept.
- Python + PyROOT, one thread; progress bars on stderr; the shared code in [`../common`](../common) and the plot
  style of [`../scripts/daqyy_common.py`](../scripts/daqyy_common.py) (keep the folders together).
