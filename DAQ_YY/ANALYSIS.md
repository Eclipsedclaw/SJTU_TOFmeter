# Paddle muon analysis: levels L0 to L3

From the raw waveforms of a DAQ_YY run to muons and their physics, in four levels. Each level reads only what the
level before wrote, and never changes it:

| Level | What it is for | Runs on | Code | Writes |
|---|---|---|---|---|
| **L0** | Only what the raw data need: baseline, pulse height, rising-edge fit (time), trigger time tags, event matching (a paddle's two ends paired into hits, hits into events), the run's information and event-quality plots. Keeps only the **track events** | each run | [`L0/`](L0/) `run_l0.py` | `runNNNNN/L0/l0.root` |
| **L1** | Event reconstruction: the paddles' calibration from the run's own muons (signal speed, offsets, time resolution, attenuation, muon peak), every hit of the track events as a **physical hit** (position, time, signal, as measured), each event **tagged** (single hit per layer, several, ...); paddle plots, resolutions, hit maps, heat maps | each run | [`L1/`](L1/) `run_l1.py` | `runNNNNN/L1/l1.root`, `calibration.json` |
| **L2** | Physics with detector corrections: muon reconstruction (tracks, angles, speed; the detector's effects taken out: ECP, ESC, Bayesian unfolding), the trident search (late hits and trident candidates), slow muons against the simulation; one folder per physics goal | one run, or several runs as one data set | [`L2/`](L2/) | `runNNNNN/L2/<analysis>/`, `combined/runAAAAA-BBBBB/L2/<analysis>/` |
| **L3** | Pure physics: no detector characteristic left. First analyses (2026-12-11): the LYSO spectrum of the muons that stop in the Al block, [`L3/muonic_xray`](L3/muonic_xray/); the LYSO's keV scale from its own Lu-176 and those events in keV, [`L3/lyso_energy`](L3/lyso_energy/); the muonic X-ray events chosen by hand from a corner plot, [`L3/muonic_xray/corner_select.py`](L3/muonic_xray/corner_select.py) (2026-12-16, its cuts in `setups/<setup>_muonic.cuts`) | L2's results (lyso_energy also the LYSO events) | [`L3/`](L3/) | `runNNNNN/L3/<analysis>/`, `combined/runAAAAA-BBBBB/L3/<analysis>/` |

Detector effects are handled in L0–L2, so that L3 can work with physics quantities only.

**No known muon values in the data processing.** Every number applied to the data is fitted from the data
themselves (speeds, offsets, resolutions, attenuation, signal peaks), comes from the setup file (geometry) or from
signal processing (filter, timing). What muons are known to do (the cosmic flux and its cos²θ, β = 1, the energy
loss of a minimum-ionising particle) enters only simulations, and every plot that shows it says so. The step-4
correction of L2 muons uses two facts only: a muon crosses inside the paddles, nothing is faster than light.

## Quick start

```bash
cd SJTU_TOFmeter/DAQ_YY
python3 L0/run_l0.py /data/data/jiancheng/DAQ_yy_data/raw/run00073        # L0 of one run   (~12 min for 2 h of data)
python3 L1/run_l1.py /data/data/jiancheng/DAQ_yy_data/raw/run00073        # L1 of that run  (~4 min)
python3 L2/muons/run_muons.py /data/data/jiancheng/DAQ_yy_data/raw/run00073 --to 3   # muons (~10 min; step 4 ~1 h)
python3 L2/trident/run_trident.py /data/data/jiancheng/DAQ_yy_data/raw/run00073      # trident search (~10 min)
python3 L2/slow_muons/slow_muon_compare.py /data/data/jiancheng/DAQ_yy_data/raw/run00073   # slow muons (~2 min)
```

One run of the LYSO + TOF setup through every step of the muonic X-ray search (L0 with `--keep-work`, L1, LYSO,
L2 muonic, L3 muonic_xray, then L2 muons), one step after the other (~8 min for a 30-min run like 109):

```bash
sh scripts/single_run_analysis.sh /data/data/jiancheng/DAQ_yy_data/raw/run00110   # --from N --to N, --dry-run
```

Several runs of this setup as one data set: each run's L0, L1 and LYSO are made only where missing (complete ones
are kept), then all the runs together in `combined/runAAAAA-BBBBB/` (L1 constants by run, LYSO of all runs, L2
muonic, L3 muonic_xray, L2 muons), each only when its results are missing or older than what they are made from.
A run that fails (or has no usable raw data) is reported (`LEFT OUT`) and left out; the other runs go on, in the
folder named after them, and the script ends with exit code 4:

```bash
sh scripts/combine_run_analysis.sh 109-118          # --from N --to N, --force, --dry-run (what exists, what would run)
sh scripts/combine_run_analysis.sh 102-107 109-118  # runs that are not continuous: several words ...
sh scripts/combine_run_analysis.sh 102,105,109-111  # ... or one comma list (no spaces); folder runAAAAA-BBBBB_<n>runs
sh scripts/combine_run_analysis.sh 135-140 --add run00102-0XXXX   # add runs to a folder that keeps growing
sh scripts/combine_run_analysis.sh 225-240 --parallel 3   # steps 0-3 of three runs at a time (up to 4)
```

With `--parallel N` (1-4; 2026-12-18) the per-run steps 0-3 of N runs go on at the same time, each run in the
background with its own lock and its messages in `<combined folder>/parallel/<run>.out` (the terminal shows a line when
a run starts and ends, and the last lines of a run that fails). The cores are shared (step 3 reads with 10/N - 1
threads) and a further run starts only while the memory in use plus 3 GiB per run in progress stays below 85 %.
Only one direct pass at a time reads its `.dat` files over the network (its convert part, the lock file
`parallel/.read_gate`; 2026-12-18): two at once filled the 1 Gbit/s link and pushed each other's files out of the page
cache, so each file went over the network twice. The other runs do their L0, LYSO, histograms, reduction and L1
meanwhile; steps 4-8 stay one at a time. Ctrl-C stops the runs in progress too (since `direct_run.py` 1.6.0 also the
steps they started). Time per 30-min run (24 files, 50 GB; network tests on runs 226-234, 2026-12-19): alone ~19 min
for the direct pass and ~2.5 min for L1; `--parallel 2` ~11.5 min per run; `--parallel 3` ~10 min per run, the limit
of the 1 Gbit/s link (the `.dat` files plus the files that later steps read back: this computer's NFS keeps no file it
has just written in memory). So `--parallel 3` is the choice for a batch of new runs (up to ~46 % of the memory in
use with three runs), `--parallel 2` while the computer is busy.

Progress bars (both scripts, on a terminal; `scripts/progress_bars.sh`): the bottom lines of the terminal stay fixed and
show the step in progress, its run and (combine) all the runs together; `--parallel` shows one line per run. The direct
pass reports its own progress (files converted, files reduced); the other steps compare their time so far with their
usual time (median of the last 5 in the runs' logs). Not drawn into a file, a pipe or cron, nor with `DAQYY_NO_BARS=1`.
A script killed with `kill -9` may leave the terminal scrolling in its top part: type `reset`.

With `--add <folder>` (a path, or a name in `combined/`) the folder keeps its name: its `runs.txt` lists the runs it
holds, the runs given join them (a run left out does not), and steps 4-8 are made again for all of them from the
runs' partial files, so only the new runs are read in full. `--add <folder>` alone makes the folder's own runs again
(with `--force` after a code change); deleting a line of `runs.txt` takes that run out.

The LYSO of all runs, L2 muonic and L2 muons (steps 5, 6 and 8) take the runs one at a time, so their memory does not
grow with the number of runs: each run keeps small partial files (`LYSO/pqrs/partial_records.npz`, `partial_events.npz`,
`L2/muonic/partial.npz`, `L2/muons/partial_tracks.npz`), made once and used again by every later combination (made again by themselves when the
run's results, the setup's ID map or frozen range, or the code's format change). The LYSO spectra are summed in the
setup's frozen energy range (`setups/frozen/<setup>.toml`, frozen at the setup's first combination; see
[`setups/README.md`](setups/README.md#lyso-energy-range-frozen-per-setup)).

The LYSO's keV scale from its own Lu-176, and the stop candidates in keV (after the steps above; ~2 min):

```bash
python3 L3/lyso_energy/lyso_energy.py --multi 109-118   # or one run folder
```

Shrinking a run after its analysis (2026-12-17; a 30-min multi-thread run: ~68 GB of `.dat` and `.root` -> ~1 GB):
[`scripts/reduce_run.py`](scripts/reduce_run.py) checks every `.root` file record by record against its `.dat`,
keeps the TOF records of the events with a two-end hit and the LYSO records within -10..+20 us of them, deletes each
checked `.dat` older than 3 days (younger ones stay for `purge_dat.py`, below) and replaces `root/` with the reduced
files; `LYSO/pqrs/lyso_events.root` is shrunk the same way. It needs the run's L0 (with `--keep-work`), LYSO and `lyso_energy` histograms made first from the full data
(it checks them). A reduced run (`runNNNNN/reduction.json`) is never analysed again from its raw data: L0 step 1,
`pqrs_area.py` and `lyso_energy.py` keep its results of the full data, the combined steps add up its partial files as
they are, and the event pages find its waveforms through `reduction_entries.npz`.

```bash
python3 scripts/reduce_run.py 109-118 --check   # what is missing; nothing written
python3 scripts/reduce_run.py 109-118           # one run after the other
```

Runs without ROOT files (2026-12-17; the DAQ no longer converts by default since Web9694DAQ 1.0.34):
[`scripts/direct_run.py`](scripts/direct_run.py) makes the same results straight from the `.dat` files, with no full
conversion. It writes `root/` files with the TOF channels only, computed record by record as raw2root_new does, for
L0. Since 1.2.0 (2026-12-18) each `.dat` file is read only once over the network: while it is still in the page cache,
a second thread measures its LYSO corners as `pqrs_area.py` does and keeps the LYSO records near any TOF record (in
`runNNNNN/direct_work/`, deleted once the run is reduced). Then it runs L0, `pqrs_area.py` (from those measurements)
and the `lyso_energy` histograms. Last, it reduces the run by the rules of `reduce_run.py`, copying the kept records
from `root/` and the LYSO candidates (from the `.dat` only where those could miss one): each reduced file is read
back and compared with the records taken from its `.dat`, and a checked `.dat` older than 3 days is deleted (younger
ones stay for `purge_dat.py`). A 30-min run (22 files, 47 GB): ~29 min, of it ~12 min reading (1.1.x: 47 min, the
files read three times; since 1.6.0/1.7.0, 2026-12-19: ~19 min, of it ~8.5 min reading, less per run in
`combine_run_analysis.sh --parallel`; 1.7.0 reads each file ahead in step 5 and L0 locks its files in memory, which
keeps steps 2-5 fast while another run reads); the results are bit-identical to 1.1.x (checked on run 225). The run then looks
like any run that `reduce_run.py` reduced. `single_run_analysis.sh` and `combine_run_analysis.sh` run it by themselves
for a run that has `.dat` files and no ROOT files. To keep a run whole (a source run, ...), convert it first with
`--full` (every channel, as raw2root_new; the `.dat` files stay), or switch the conversion on in the DAQ before it.

```bash
python3 scripts/direct_run.py 208 --check       # what is done; nothing written
python3 scripts/direct_run.py 208               # the direct pass (a stopped one goes on where it stopped)
python3 scripts/direct_run.py 208 --full        # every channel converted, nothing analysed or deleted
```

Freeing the disk (2026-12-17). A checked `.dat` file younger than 3 days stays, so a reduction found wrong can still
be made again. [`scripts/purge_dat.py`](scripts/purge_dat.py) deletes it later: only in a reduced run, only when
`reduction.json` lists its check as OK with the file's size and time, the file is still that file, older than 3 days,
and no analysis holds the run's lock. Run it by hand or once a day from your crontab.
[`scripts/remove_full_root.py`](scripts/remove_full_root.py) deletes the DAQ's full ROOT files of runs that keep their
`.dat` files (the paddle runs), each only after the same record-by-record check as `reduce_run.py`. It leaves alone
the source and special runs (`setups/keep_full_runs.txt`, which `direct_run.py`, `reduce_run.py` and `purge_dat.py`
respect too), the runs for `reduce_run.py` (L0 work files and LYSO partials there),
reduced runs and runs being reduced; a ROOT file without its `.dat`, or one that differs from it, stays. The results
are in `runNNNNN/full_root_removal.json`. `direct_run.py <run> --full` converts the files again (checked identical on
runs 70 and 207); do that before analysing such a run again (`direct_run.py` without `--full` stops on it, and L0
stops while a `.dat` has no ROOT file).

```bash
python3 scripts/purge_dat.py                    # what would go; nothing deleted
python3 scripts/purge_dat.py --delete           # crontab: 30 6 * * * /usr/bin/python3 <DAQ_YY>/scripts/purge_dat.py --delete >> <log> 2>&1
python3 scripts/remove_full_root.py             # every run: its ROOT files and what happens; nothing read
python3 scripts/remove_full_root.py 0-101 --check    # check them; nothing deleted
python3 scripts/remove_full_root.py 0-101 --delete   # delete those that passed (checked again unless checked OK before)
```

Several runs: L0 and L1 analyse every run on its own (each in a fresh process, `--jobs N` at a time); the L2
analyses take the runs together as one data set:

```bash
python3 L0/run_l0.py --multi 73-76 78-90 --jobs 4     # each run's L0; messages in its L0.log
python3 L1/run_l1.py --multi 73-76 78-90 --jobs 4     # each run's L1; then the constants run by run
python3 L2/muons/run_muons.py --multi 73-76 78-90 --jobs 6
python3 L2/trident/run_trident.py --multi 73-76 78-90
python3 L2/slow_muons/slow_muon_compare.py --multi 73-76 78-90
```

Runs are given by number (`73`), range (`73-76`: numbers without a run are skipped), comma list or path; without
any, the runs in `/data/data/jiancheng/DAQ_yy_data` (and its `raw/`) are listed with their state (L0, L1 done or
not) and asked for. A run is all its ROOT files (one per 2 GiB `.dat`), read in file order. Every step runs in its
own process and prints its peak memory, so memory depends on one run only, never on how many runs there are.

Before the first run, check that Python finds ROOT: `python3 -c "import ROOT, numpy, scipy, matplotlib; print('OK')"`
(if not: `source /opt/root/root_install/bin/thisroot.sh`). The setup file needs Python 3.11 or newer (`tomllib`).

## Where the results go

| Level | One run | Several runs | Start with |
|---|---|---|---|
| L0 | `runNNNNN/L0/` | (each run its own) | `l0_summary.txt` |
| L1 | `runNNNNN/L1/` | (each run its own) + `combined/runAAAAA-BBBBB/L1/constants_by_run.txt` | `l1_summary.txt` |
| L2 muons | `runNNNNN/L2/muons/` | `combined/runAAAAA-BBBBB/L2/muons/` | `muons_summary.txt`, `correction/track_correction_summary.txt` |
| L2 trident | `runNNNNN/L2/trident/` | `combined/runAAAAA-BBBBB/L2/trident/` | `selection_summary.txt` |
| L2 slow muons | `runNNNNN/L2/slow_muons/` | `combined/runAAAAA-BBBBB/L2/slow_muons/` | `slow_muons_summary.txt` |

All under `/data/data/jiancheng/DAQ_yy_data/`. Every result of a run sits in its run folder, next to `dat/` and
`root/`: `runNNNNN/L0/`, `L1/`, `L2/` (and `L0.log` ... of `--multi`). A run folder that cannot be written (a DAQ run
in `raw/` that the DAQ account made read-only for others) gets one folder beside it instead, `raw/runNNNNN_analysis/`
with `L0/`, `L1/`, `L2/` in it; every level finds them there. `combined/runAAAAA-BBBBB/runs.txt` lists the runs of a
combined data set (a name ending in `_<n>runs` when not every run in between is in); the column `run` of its files is
a run's line there, from 0. Event numbers are the run's own and stay the same in L0, L1 and L2.

The results of the analysis before the levels (`runNNNNN/muon`, `track_correction`, `trident`, `slow_muons`,
`raw/runNNNNN_muon`, `combined/.../track_correction` ...) are left as they were.

## Block diagram

Every box has an ID (0c, 1a, 2d, ...): name it to ask for a change, e.g. "in 1a, fit each edge on its own".
Cylinders are inputs; dotted arrows bring in the setup file, the run's `.conf` or a simulation. (GitHub draws the
diagram; in VS Code it needs a Mermaid extension, e.g. "Markdown Preview Mermaid Support".)

**For a slide:** [docs/pipeline.png](docs/pipeline.png) (also [.svg](docs/pipeline.svg) and [.pdf](docs/pipeline.pdf),
16:9) shows the same boxes and IDs with short labels, drawn by [docs/pipeline_diagram.py](docs/pipeline_diagram.py)
(matplotlib only: `python3 docs/pipeline_diagram.py`). When a box changes, change it in both places.

```mermaid
flowchart TB
    raw[("raw ROOT files of a run<br/>one tree per channel, 2 ns samples")]
    conf[("run .conf<br/>pulse polarity, thresholds")]
    setup[("setup file setups/*.toml<br/>geometry, channel map, settings")]
    sim[("Geant4 simulations<br/>muons with their truth")]

    subgraph L0["L0 · each run · L0/run_l0.py → runNNNNN/L0/l0.root"]
        direction TB
        l0a["0a pulses (extract_pulses.py): low-pass filter 80 MHz,<br/>baseline and noise, height, charge, rise time,<br/>shape tests → flags; trigger time tag, dead time"]
        l0b["0b pulse time: template fit of the rising edge,<br/>where it reaches 20 % of the fitted height<br/>(no fit: the 20 % crossing, flag NO_FIT)"]
        l0c["0c event matching (build_events.py): A and B pulses<br/>of a paddle paired into hits, hits within 30 ns<br/>→ events, coincidences expected by chance"]
        l0d["0d the track events kept (l0_file.py): hits in two layers<br/>or more, or side-by-side two-end hits of one layer<br/>(3 % of the events), with their hits and pulses"]
        l0e["0e edge table: every two-end hit of the run<br/>(paddle, tA − tB, hA, hB, flags, tA − tB at 20 %)"]
        l0f["0f run information and quality plots (l0_plots.py):<br/>records, triggers, rates, noise, thresholds,<br/>dead time; layer delay, event types<br/>(event quality: in the summary)"]
        l0a --> l0b --> l0c --> l0d --> l0f
        l0c --> l0e
    end

    subgraph L1["L1 · each run · L1/run_l1.py → runNNNNN/L1/l1.root, calibration.json"]
        direction TB
        l1a["1a box fit of tA − tB, every two-end hit (calibrate.py):<br/>v = 2L / (hi − lo), offset = (lo + hi) / 2, σ"]
        l1b["1b attenuation λ and gain ratio gA / gB, muon peak<br/>(Moyal fit of the tracks' hits); second pass of 1a<br/>above 0.8 × the peak; thresholds in muon peaks"]
        l1c["1c layer times (offsets β = 1 would need) and<br/>neighbouring paddles' delays (board check):<br/>quoted only, never applied"]
        l1d["1d physical hits, as measured (hits.py): u from tA − tB,<br/>x, y, z, crossing time, signal in ADC and in muon<br/>peaks, errors; one-end hits: time and height"]
        l1e["1e event tags: single, adjacent, multi,<br/>partial, one_layer"]
        l1f["1f paddle plots (l1_plots.py): time resolution,<br/>muon peak, light sharing (all paddles),<br/>resolutions, neighbours, tags, heat maps"]
        l1g["1g --multi: every run calibrated on its own,<br/>then its constants run by run"]
        l1a --> l1b --> l1c
        l1b --> l1d --> l1e --> l1f --> l1g
    end

    subgraph L2["L2 · one run, or several runs as one data set · L2/&lt;analysis&gt;"]
        direction TB
        subgraph M["L2/muons · run_muons.py"]
            direction TB
            l2a["2a tracks (tracks.py): one point per layer<br/>(neighbours within 5 ns merged), straight line:<br/>zenith, azimuth"]
            l2b["2b path, time of flight, 1/β,<br/>as measured, no time offsets"]
            l2c["2c toy cosmic muons: expected rates and angles,<br/>tracks per paddle pair, channel-map check"]
            l2d["2d correction (run_correction.py): ECP, ESC,<br/>Bayesian fit of the measurement → unfolded 1/β,<br/>positions, angles, cable constants"]
            l2e["2e plots (muon_plots.py) and event pages<br/>(event_display.py)"]
            l2a --> l2b --> l2d
            l2a --> l2c
            l2b --> l2e
        end
        subgraph S["L2/slow_muons · slow_muon_compare.py"]
            direction TB
            l2f["2f late minus early arrivals:<br/>the fast muons' peak mirrored"]
            l2g["2g against Geant4 (EXPACS, Guan;<br/>no concrete)"]
            l2f --> l2g
        end
        subgraph T["L2/trident · run_trident.py"]
            direction TB
            l2h["2h classes: late hit, single, dense,<br/>edge double, candidate"]
            l2i["2i event pages: the kept groups,<br/>examples of each cut-flow line"]
            l2h --> l2i
        end
    end

    subgraph L3["L3 · physics only (to come) · L3/"]
        l3a["3a physics quantities only:<br/>no detector effect left"]
        l3b["3b e.g. muon flux, spectra, rates,<br/>from L2's corrected values"]
        l3a --> l3b
    end

    raw --> L0
    L0 --> L1
    L1 --> M
    L1 --> S
    L1 --> T
    M --> L3
    S --> L3
    T --> L3
    raw -.->|waveforms for the waveform pages| l2e
    raw -.->|waveforms for the waveform pages| l2i
    conf -.->|polarity, thresholds| L0
    setup -.->|pulse, events sections; paddles| L0
    setup -.->|calibration section; geometry| L1
    setup -.->|tracks, flux, display sections| L2
    sim -.->|test with truth| l2d
    sim -.-> l2g
```

The levels' READMEs explain each box: [L0](L0/README.md), [L1](L1/README.md), [L2](L2/README.md)
([muons](L2/muons/README.md), [trident](L2/trident/README.md), [slow muons](L2/slow_muons/README.md)),
[L3](L3/README.md); the setup file: [setups/README.md](setups/README.md).

## The files handed on

| File | Made by | Holds | Read by |
|---|---|---|---|
| `L0/l0.root` | L0 | trees `events` (the track events; `keep` = why), `hits` (their hits), `pulses` (their pulses, with the raw record's `channel` and `entry`), `edges` (every two-end hit of the run), `channels`, `paddles`, `templates`, `shapes`; `info` (the run: files, length, setup, settings, triggers, counts, coincidences) | L1; L2 (pulses for the pages, run information) |
| `L1/calibration.json` | L1 | every paddle's and channel's constants, with how each was found | L1, L2 |
| `L1/l1.root` | L1 | trees `hits` (every hit of the track events: L0's columns and the physical ones), `events` (tags, hits and groups per layer); `info` | L2 |
| `L2/muons/track_sums.npz` | L2 muons | the tracks added up one run at a time: fine histograms, counters, 2000 random tracks; `info` (the runs, their L0/L1 folders and calibrations) | L2 muons plots, leadscan_compare, the event pages |
| `L2/muons/tracks.root` | L2 muons, one run | trees `tracks`, `points`, `toy`; `info` (several runs: none, `toy.root` holds the toy) | L2 muons step 4, the event pages |
| `L2/muons/partial_tracks.npz` | L2 muons | one run's tracks (the columns the plots need) and the paddles of each track's time of flight | L2 muons of several runs |
| `L2/muons/correction/corrected.root` | L2 muons step 4 | every clean track corrected by each algorithm; the fitted model | L3 |
| `LYSO/pqrs/lyso_events.root` | [`scripts/pqrs_area.py`](scripts/pqrs_area.py) | tree `events`: every LYSO event (time = the earliest trigger stamp of its corners, P, Q, R, S charges and pulse heights, flood-map position X, Y from the heights (since 1.6.0), crystal from the setup's ID map `setups/<setup>_lyso_id_map.csv` (0 = no crystal): row, column, its centre in the panel's own frame); `info` | L2 muonic, L3 lyso_energy, `pqrs_area.py --build-id-map` |
| `L2/muonic/muonic.root` | L2 muonic | tree `tracks`: the stop candidates and the top + middle tracks with a prompt LYSO event (`--all-rows`: every top + middle track), with the stop flags (accepted, into, vetoed, heavy, late) and their prompt and delayed LYSO events (signal, corners, crystal); `info` (runs, layers, LYSO offset and rate, the counts of all kept tracks) | L3 muonic_xray, lyso_energy |
| `LYSO/pqrs/partial_records.npz`, `partial_events.npz` | `scripts/pqrs_area.py` | one run's share of the LYSO of all runs: channel charge histograms; flood map, crystal spectra and sum spectrum in the setup's frozen range | `pqrs_area.py --combined-only` |
| `L2/muonic/partial.npz` | L2 muonic | one run's kept tracks (the numbers that need no setting), delayed hits, and the LYSO events near its tracks | L2 muonic of several runs |

The ROOT trees can be browsed directly, e.g. `root -l l1.root` then `hits->Draw("u_meas")`.

## Memory and time (2-hour run 73, one core)

| Level | Steps (peak memory, GiB) | Time | Output |
|---|---|---|---|
| L0 | pulses 1.86, events 1.47, l0.root 1.47, plots 0.75 | 12 min | `l0.root` 33 MiB (+ summaries, 6 plots); the full intermediate files (~250 MB) removed |
| L1 | calibration 0.66, hits 0.68, plots 0.70 | 4 min | `l1.root`, `calibration.json`, 79 plots |
| L2 muons | tracks 0.96, plots 1.33, pages 0.73 | 10 min | + step 4: ~1 h for one 2-h run, ~5 h for 16 runs |
| L2 trident | (before the levels: 1.7) | 10 min (with 240 pages) | |
| L2 slow muons | (before the levels: 0.7) | 2 min | |

All 16 runs 73-76, 78-80, 82-90 (2026-12-03, 28.3 h of data): L0 of 14 runs 6 at a time 33 min (peak 9.75 GiB
together, 2.67 GiB the largest run, 87 with 3 files); L1 of 16 runs 8 at a time 9 min (0.71 GiB per run); L2 muons
steps 1-3 26 min (tracks 1.25, plots 2.45, pages 1.23 GiB), trident 23 min (1.74 GiB), slow muons 5 min (0.79 GiB).

Before the levels, one run's analysis wrote ~290 MB (pulses, events, tracks) and its later analyses re-read the full
files; now L1 and L2 read only the track events (3 % of the events) and the edge table.

## Code layout

| Folder | Holds |
|---|---|
| [`common/`](common/) | `muon_common.py` (setup files, run folders, levels, ROOT trees, fits, the toy, the plot style, `--multi`), `tracking.py` (the track points and the track fit), `event_display.py` (event pages) |
| [`setups/`](setups/) | the setup files (`*.toml`, one per hardware state, by date), their spreadsheets, `setup_from_xlsx.py` the LYSO crystal ID maps (`*_lyso_id_map.csv`) and the hand-chosen muonic X-ray cuts (`*_muonic.cuts`) |
| [`L0/`](L0/), [`L1/`](L1/), [`L2/`](L2/), [`L3/`](L3/) | the levels |
| [`tests/`](tests/) | `make_fake_run.py` and `check_fake_run.py`: a simulated run with known truth through L0, L1 and L2 muons |
| [`docs/`](docs/) | the slide of the levels |
| [`scripts/`](scripts/) | the DAQ checks (baselines, waveforms, board timing), `daqyy_common.py` (prompts, ROOT, plot style), `pqrs_area.py` (the LYSO panel and, with `--build-id-map`, its crystal ID map), `reduce_run.py` (a run's raw data shrunk after its analysis), `direct_run.py` (a run analysed and reduced straight from its `.dat` files), `purge_dat.py` (checked `.dat` files deleted after 3 days), `remove_full_root.py` (the DAQ's full ROOT files deleted where the `.dat` files stay), `single_run_analysis.sh` (one run through every step of the muonic X-ray search) and `combine_run_analysis.sh` (several runs as one data set, made only where results are missing) |

## Reference results

Runs 56–59 (2026-11-12/13, two layers of two paddles on board 1, thresholds 400 ADC; run 56: 600; filter and edge
fit on):

| | run 56 (40 s) | run 57 (10 min) | run 58 (30 min) | run 59 (2 h) |
|---|---|---|---|---|
| DAQ records / triggers (L0) | 1 973 / 1 848 | 44 248 / 40 914 | 124 516 / 114 605 | 497 002 / 458 406 |
| Events / with a paddle at both ends (L0) | 1 374 / 39 % | 26 968 / 49 % | 80 503 / 48 % | 321 168 / 48 % |
| Tracks, top + middle (L2) | 11 | 205 | 639 | 2 509 |
| Measured / expected (L2) | 0.68 ± 0.21 | 0.84 ± 0.06 | 0.87 ± 0.03 | 0.86 ± 0.02 |
| Signal speed, each paddle (L1) | 16.3–22.2 cm/ns (too few hits) | 14.7–16.9 cm/ns | 14.5–16.7 cm/ns | 14.5–16.4 cm/ns |
| σ(tA − tB), edge fit (L1) | 490–1000 ps | 450–610 ps | 400–580 ps | 430–550 ps |
| Position resolution along a paddle (L1) | 4.0–9.9 cm | 3.3–5.1 cm | 2.9–4.9 cm | 3.1–4.5 cm |
| TOF − s/c, median and robust σ, no offsets (L2) | −0.05 ns, 560 ps | +0.06 ns, 340 ps | +0.00 ns, 320 ps | −0.00 ns, 330 ps |

- The edge fit against the crossing, same hits: run 59 TOP1 −4.8 %, TOP2 −2.5 %, MID1 −4.7 %, MID2
  −2.3 %; run 58 −2.3 / −3.5 / −5.0 / −0.8 %; run 57 −9.5 / −1.6 / −2.8 / +1.6 %. Run 56 has too few hits
  (72–218 per paddle, background included) for the comparison.

- Two-end hits per paddle are 2–4 times the expected muon rate: single paddles also see electrons, gammas
  and radioactivity, mostly below the muon peak (L1's `mip_<paddle>.png`).
- ch6 (MID2-A) flags up to 31 % of its triggers as noise bursts, ch2 (TOP2-A) 14 % (run 57).
- Thresholds were 0.38–0.62 of the muon signal at the paddle centre (run 58); TOP2-A is the highest.
- The amplifiers clip at raw 14 600–15 100 ADC (6300–6900 above the baseline): a few dozen pulses per
  channel above ~7 muon peaks pile up there. `max_raw_adc = 14500` (L0) flags them SATURATED.
- Map check (run 58, L2 muons): the middle layer follows TOP1/TOP2 as expected (slope +1.36 ± 0.45); the top layer's
  position along its paddles does **not** follow MID1/MID2 (slopes −0.49 ± 0.44 timing, −0.09 ± 0.42
  light; +1 excluded at 3.4 and 2.6σ; run 59: −0.51 ± 0.22 and −0.46 ± 0.22). To check: are TOP1A/TOP2A (ch0, ch2) at the wall, and is BOTTOM1
  (ch4/ch5) the middle paddle nearer the wall? Also the top hits sit 1.4 ± 0.4 cm towards −y (run 59: 1.6 ± 0.2).
- `track_tdiff` (L2 muons): the middle paddles' 2-hit events are centred on the simulation (run 59: +0.00 and
  −0.05 ± 0.05 ns); both top paddles sit +0.18 and +0.22 ± 0.04 ns off, 1.4–1.8 cm towards −y (the same
  in runs 57 and 58, and like the map check's shift). Only 42 ± 1 % of the inclined tracks arrive from the
  wall side (+y), against 50 % in the simulation (±x: 50 %). Both numbers come from the same top-layer
  positions, so they cannot tell a top layer placed ~1.6 cm off from fewer muons arriving through the
  wall. Measuring the paddles' positions, or a run with the setup turned by 180°, would.

Run 73 (2026-11-26, 2 h, nine top and nine middle paddles on boards 1–5), the first run analysed with the levels and
checked against the analysis before them (2026-12-03: every number the same):

| | |
|---|---|
| L0 | 2 405 152 records, 2 218 683 triggers; 1 502 202 events, of which 46 815 kept (42 776 with hits in both layers, 4 039 with side-by-side two-end hits in one layer); edge table 792 047 two-end hits |
| L1 | tags: single 34 908, adjacent 1 488, multi 2 336, partial 4 044, one_layer 4 039; 38 639 with two-end hits in both layers |
| L2 muons | 38 639 tracks; clean (track flags 0) 34 864, the input of the correction |
| L2 trident | 3 638 kept (93 dense, 3 545 candidates) = 1 819 per hour; pileup (now late_hit) 11 |
