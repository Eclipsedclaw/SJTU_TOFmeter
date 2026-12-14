# Trident candidate selection (L2)

A muon **trident** is a muon that makes a μ⁺μ⁻ pair in the field of a nucleus: one muon comes in,
three go out, from one point. This folder holds the first selection of trident candidates in the
paddle data. It is a level-2 (L2) analysis ([`../../ANALYSIS.md`](../../ANALYSIS.md), boxes 2h–2i): it reads
the L1 results of a run (the physical hits and the event tags, [`../../L1/run_l1.py`](../../L1/run_l1.py); L0's
run information and pulses for the pages) and never changes them.

```bash
cd SJTU_TOFmeter/DAQ_YY/L2/trident
python3 run_trident.py /data/data/jiancheng/DAQ_yy_data/raw/run00073      # a run with L1 results
python3 run_trident.py --multi 73-76                                   # several runs as one data set
```

Results go to `runNNNNN/L2/trident/`. Start with `selection_summary.txt`, then `plots/`, then the event
pages in `event_displays/`. With `--multi` each run is read and classified on its own (only the columns
needed), then joined; the results go to `DAQ_yy_data/combined/runAAAAA-BBBBB/L2/trident/` (column `run` = the
run's line in `../../runs.txt`, from 0), the pages are drawn run by run with the run in their names, and the
examples come from the first run.

## What a trident looks like (simulation)

From the TOF-meter simulation in `SJTU_TOFmeter-work` (the 2026-11-07 searches of
`scripts/trident_views_lyso.sh`: 10 cm of lead and 1 cm of steel 20–30 cm above the top layer, tridents
made 10⁵ times more often), reproduced by [`sim_signature.py`](sim_signature.py):

| Detectable tridents (all three muons cross the top and middle layer): 62 of 6778 | |
|---|---|
| Signal per layer | ~3 MIP (median 3.3 top, 3.2 middle; MIP = a vertical muon, 1.2 MeV in 0.6 cm) |
| Time spread of the hits in a layer | ~20 ps: the three muons cross together |
| One paddle per layer (the muons stay together) | 34 %; 19 of these 21 have ≥ 2.5 MIP in both layers |
| Two or more paddles in a layer | 66 %, more often in the middle layer (the muons spread over the 30 cm) |
| Expected rate with the 10 cm of lead | about 13 a year (rough: one every ~4 weeks) |

So a 2-hour run holds about 0.003 tridents, even with the lead. The current runs teach us the
**backgrounds** a trident search has to remove; real candidates need months of data with the design's
lead roof.

## The selection

The events are the track events with a two-end hit in two layers or more (L1's tags tell which). Each
two-end hit is taken as the track fit takes it ([`../../common/tracking.py`](../../common/tracking.py)
`track_points`, from L1's physical hits):
- the crossing time (tA + tB)/2 − L/(2v);
- the position along the paddle, from tA − tB;
- across, the paddle's centre line;
- the signal √(hA·hB) divided by the paddle's muon peak, in **MIP** (1 = a typical muon of this run).

One-end hits are counted (`n_one_<layer>`) but not used. Each event goes into one class, in this order:

| Class | What it is | |
|---|---|---|
| `late_hit` (was `pileup` until 2026-12-12) | the hits, sorted by time, have a gap > 5 ns: two or more time groups. Far more than unrelated particles give by chance (run 118: 11 against 0.06), so mostly slow particles or a paddle with poor timing (L1: P22, P11 in runs 102–118) | rejected |
| `single` | one two-end hit in every layer with a hit: a single muon | rejected |
| `dense` | one hit per layer, but ≥ 2.5 MIP in every layer: several particles in one paddle per layer (34 % of the simulated tridents) | **kept** |
| `edge` | two neighbouring hits in one layer, one hit elsewhere, and one muon could have made them (the three tests below) | rejected |
| `candidate` | every other event with several hits in a layer | **kept** |

**Edge double** (one muon through the edges of two neighbouring paddles). The event is rejected only
if all three tests pass:
1. **Signal:** the summed signal is at most 2.0 MIP. One muon shares one path between the two paddles,
   so together they see at most what one paddle sees; 93 % of single muons stay below 2.0.
2. **Position along:** the two positions along the paddles agree within 3σ. Both measure the same
   point.
3. **Slope:** the track's slope across the two paddles reaches gap / thickness (0.2 / 0.6 = 0.33),
   within 2× its error. A muon must be this inclined to pass from one paddle into the other. The slope
   comes from the boundary between the two paddles and the hit of the farthest other layer.

**Settings** (`--set NAME=VALUE`, written into `trident.root` and the summary):

| Setting | Default | Meaning |
|---|---|---|
| `pileup_gap_ns` | 5 | a larger gap between successive crossing times starts a new time group |
| `dense_min_mip` | 2.5 | the dense class's signal in every layer |
| `edge_max_mip` | 2.0 | edge test 1 |
| `edge_du_nsigma` | 3 | edge test 2 |
| `edge_slope_nsigma` | 2 | edge test 3 |
| `pages_per_group` | 20 | event pages per kept group (step 3) |
| `pages_rejected` | 5 | event pages per rejected class, to check the rejection |

## Steps and outputs

| Step | Script | Writes |
|---|---|---|
| 1 | [`trident_select.py`](trident_select.py) | `trident.root`: tree `events` (one row per track event: class, hits per layer, signals, spreads, the edge tests, the track's angles), tree `hits` (its two-end hits as measured), `info` (settings, cut flow, the runs' L0 and L1 folders); `selection_summary.txt` |
| 2 | [`trident_plots.py`](trident_plots.py) | `plots/`, one plot per file (below) |
| 3 | [`trident_pages.py`](trident_pages.py) | `event_displays/<group>/event_<n>.png`: the event page ([`../../common/event_display.py`](../../common/event_display.py)) with the class, pattern and signals in its title; groups `dense_1+1`, `candidate_<pattern>` (the 8 most frequent patterns), `candidate_other`, `rejected_edge`, `rejected_late_hit`; `pages.txt` lists every page with its numbers. And `event_displays/examples/NN_<line>_<k>_event_<n>.png`: 3 examples per line of the cut flow (the first events of the run that show what the line adds; late_hit: the clearest; line 1: the kinds of events without a track that L0 keeps (side-by-side hits in one layer; both layers at one end only; a two-end hit in one layer and one end in the other), on a page without a track; line 8: one failing each edge test), `examples.txt` says why each was chosen (`--examples-only`: only these) |

[`run_trident.py`](run_trident.py) runs the three (`--from 2`: plots and pages again; `--pages N`,
`--all-pages`, `--waveforms`: also a waveform page per event page). A **pattern** is the number of two-end hits per layer, top first:
`1+2` = one in the top layer, two in the middle layer.

| Plot | Shows |
|---|---|
| `cut_flow` | the classes and their events, kept and rejected, per hour |
| `multiplicity_<a>_<b>` | two-end hits per layer in all track events, one plot per pair of layers (0 = no hit in that layer) |
| `time_in_layer` | time between two hits of one layer, against the chance level of unrelated hits; the hits of paddles with poor timing (L1) left out |
| `edge_test` | the three edge tests on the events with two neighbouring hits in a layer |
| `layer_signals` | the summed signal of each layer, top against middle, one dot per event, by class; events without a hit in a layer at "no hit" |
| `hit_signals` | each hit's signal: single muons against the kept events' hits |
| `paddle_pairs_<layer>` | which paddles of a layer fire together in the candidates (a crosstalk pair would stand out) |
| `spread` | how far apart the hits of a layer lie, top against middle, in the candidates with hits in both; the two layers' paddles cross, so the two spreads are along different directions |
| `patterns` | the kept events by pattern, hits side by side or apart |
| `kept_vs_time` | kept events over the run (at least 10 time bins) against the single muons (bursts would point to noise) |

## First look: run 73 (2026-11-26, 2 h, 18 paddles)

| | Events | Per hour |
|---|---|---|
| Track events | 38 639 | 19 320 |
| Pileup (now `late_hit`, rejected) | 11 (0.26 expected by chance) | 5.5 |
| Single muons (rejected) | 34 811 | 17 406 |
| Dense (kept) | 93 | 47 |
| Edge doubles (rejected) | 179 | 90 |
| Candidates (kept) | 3 545 | 1 773 |

- **Unrelated muons hardly matter** (the `late_hit` class is mostly something else, see above). The hits of one layer come within ~1 ns of each other
  (robust σ 416 ps), and random hits would add only ~0.25 events in 2 h.
- **Most neighbour pairs are not one muon.** Of the 1320 events with two neighbouring hits in a layer,
  only 22 % carry ≤ 2 MIP. The rest carry ~2.5 MIP (two particles, e.g. a muon and a knock-on electron
  from the material above). About a fifth of these pairs come from tracks too close to vertical for one
  muon to cross both paddles.
- **The candidates** (~10 % of the tracks) are mostly `2+1` and `1+2`, with hits at any distance across
  the layer (`paddle_pairs_*`). No single pair of paddles stands out, so this is not crosstalk. The
  rate is steady over the run (`kept_vs_time`).

Next questions, to decide from the pages and plots: which of the candidates are knock-on electrons
(a second hit next to the muon, small signal) and which are particle showers (many hits, large
signals). Separating them needs either a third layer (the bottom TOF: muons go through, electrons
stop) or the simulation of this setup's own surroundings.

## Notes

- The scripts use the shared code in [`../../common`](../../common): `muon_common.py`, `tracking.py` (the
  track points and the tracks, as L2 muons fits them) and `event_display.py` for the pages. Run L0 and L1
  first, and again after changing them; then run this.
- Since the L0–L3 levels (2026-12-03) L0 keeps only the track events: a lone hit in one layer (most events)
  is no longer in `l0.root`, so example line 1 shows the no-track events L0 keeps; the counts of all events
  come from L0's run information. Run 73's cut flow is the same as before, event for event.
- The waveform pages (`--waveforms`, off by default since 2026-12-11) read the waveforms one record at a time
  (`event_display.RawRecords`): memory stays at ~1.5 GB for any number of pages. Kept open, the 36 raw channel
  trees grew ~50 MB a page.
- The trident rate and the spread of the three muons depend on the material above the top layer. The
  simulation has 10 cm of lead and 1 cm of steel 20–30 cm above it. Per gram of material, tridents go
  with Z²/A: about 5 times more in lead than in concrete or aluminium.
