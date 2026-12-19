# Muons that stop in the Al block (L2)

From 2026-12-10 the three-layer setup has a 20 x 20 x 4 cm Al block right under the middle layer's support
plate, and the LYSO panel (20 x 20 pixels, PQRS readout on board 8) 2 cm under the block. A negative muon that
stops in the block is caught by an Al atom and sends out muonic X-rays within ~1e-13 s (Al K-alpha 347 keV,
K-beta 413 keV, L lines ~66 keV); then it decays (0.86 µs, 39 %) or is captured by the nucleus. A positive muon
just decays (2.2 µs). [`muonic_select.py`](muonic_select.py) looks for these stops.

A muon stops in the block only if it is slow when it gets there:

| Energy at the block | Speed β | Later than light over the 30 cm top → middle | Signal in a paddle vs a fast muon | Range in Al |
|---|---|---|---|---|
| 10 MeV | 0.41 | 1460 ps | 3.9 x | 0.3 cm |
| 20 MeV | 0.54 | 850 ps | 2.4 x | 1.1 cm |
| 30 MeV | 0.63 | 600 ps | 1.9 x | 2.3 cm |
| 40 MeV | 0.69 | 450 ps | 1.6 x | 3.6 cm |
| 45 MeV | 0.71 | 400 ps | 1.5 x | 4.4 cm (goes through) |
| 1 GeV | 0.995 | 5 ps | 1 x | metres |

(Bethe formula and the continuous-slowing-down range; for orientation only, nothing of it is used on the data.)

So a stopped muon has: hits in the top and middle layers, a line through them that enters the block, **no hit in
the bottom layer** although the line points into it, a **big signal** in the middle layer (≥ 1.6 x a fast
muon's), it **arrives late** (≥ 400 ps; the timing resolution is ~310 ps), maybe a **LYSO event at the same
time** (the X-rays), and **a later hit** (100 ns – 10 µs) when its decay electron crosses the middle layer just
above.

| Step | Rule (defaults) |
|---|---|
| tracks | L1's hits fitted as L2 muons fits them ([`../../common/tracking.py`](../../common/tracking.py)); one particle in the top and in the middle layer, both points inside their paddles |
| line | through the top and middle points only, so tracks with and without a bottom hit are treated alike; its error at any height from the points' errors |
| accepted | the line meets the bottom layer inside its edges (`--bottom-sigma` 0; more: that many of its own errors inside) |
| into / control | the line has a path in the block / meets the block's top face > `--outside-cm` (2 cm) beyond its edge |
| veto | no hit at all (either end, any paddle) in the bottom layer in the event: the flag `vetoed`, with the hits it counts (`bottom_hits` = `n_ab_bottom` two-end + `n_one_bottom` one-end) |
| candidates | every accepted track into the block, **with or without a bottom hit** (since 0.4.0: a loose selection here, the bottom-layer cut in L3; until 0.3.3 only the vetoed ones) |
| expected | for a subset (heavy, late, ...) of a sample (into the block / control): the vetoed share of *all* the sample's tracks in the same bin of distance to the bottom layer's edge, so geometry and the layer's inefficiency cancel; per threshold group (runs with the same thresholds). Stops make heavy/late tracks *into the block* lose their bottom hit more often; the control shows what slow-looking tracks do anyway, so the block's own stops = excess per track into the block − that of the control |
| heavy / late | middle signal ≥ `--heavy-mip` (1.6) muon peaks / dt > `--late-sigma` (2) x the early width of its paddle pair's fast muons; dt = (t_middle − t_top) − path × ⟨1/β⟩ / c, minus the pair's median |
| LYSO | the run's PQRS events ([`../../scripts/pqrs_area.py`](../../scripts/pqrs_area.py)) on L0's time axis (an event's time: the earliest trigger stamp of its corners, `pqrs_area.py` 1.5.0); the board-8 offset from the peak of t_LYSO − t_middle of all tracks; the prompt window from the peak − 3σ to an end that depends on the event's charge (0.5.0: small pulses come later, see below); the prompt event's signal, corners and crystal on the flood map (row, column, its centre in the panel's own frame) go into `muonic.root` for [`../../L3/muonic_xray`](../../L3/muonic_xray/) |
| delayed | every hit of L0 (also one-layer events: needs `../../L0/run_l0.py --keep-work`) 100 ns – `--delayed-us` (10 µs) after the track, per layer, with the chance level; two-end hits (a particle crossed the paddle) are counted apart, since one-end hits are mostly noise and afterpulses |

No MIP energy or muon energy is put into the data: times, signals and LYSO charges stay as measured. The one
expectation is ⟨1/β⟩ in dt's path term (inclined tracks fly longer): not β = 1 but the median 1/β of EXPACS sea-level
muons through the lab's lead, taken at each start (~15 s) from the Geant4 lead scan of
[`../muons/leadscan_compare.py`](../muons/leadscan_compare.py) (10 cm roof: 1.0012; `--scan`, `--lead`, or `--inv-beta`
by hand). Against β = 1 it moves dt by ≤ 2 ps (0.4 ps after the pair median).

```bash
cd SJTU_TOFmeter/DAQ_YY
python3 L0/run_l0.py --multi 102-107 --jobs 6 --keep-work     # keeps every hit (work/), for the delayed hits
python3 L1/run_l1.py 105                                      # L1; short runs with a long run's constants:
python3 L1/run_l1.py 107 --calibration /data/data/jiancheng/DAQ_yy_data/raw/run00105/L1/calibration.json
python3 scripts/pqrs_area.py 102-107                          # the LYSO events and their crystals
python3 L2/muonic/muonic_select.py --multi 102-107            # -> combined/run00102-00107/L2/muonic
python3 L3/muonic_xray/muonic_xray.py --multi 102-107         # the stops' LYSO spectrum -> .../L3/muonic_xray
```

Outputs: `muonic_summary.txt` (the runs, the selection step by step, the vetoed tracks against the control's
expectation for all / heavy / late tracks, the LYSO offset and live share, the delayed hits, the candidates),
`candidates.csv` (every candidate, with `vetoed`, `bottom_hits`, `n_ab_bottom`, `n_one_bottom`), `muonic.root` (the
candidates and the tracks with a prompt LYSO event, with the numbers above; the counts of all kept tracks in its `info`; `--all-rows`: every kept track) and one
plot per file in `plots/`: `no_bottom_fraction`, `middle_signal`, `time_of_flight`, `candidates_top_view`,
`delayed_hits`, `lyso_time_offset`, `lyso_time_walk` (0.5.0) (`lyso_muon_signal` was dropped in 0.4.4: the muons' LYSO signal is L3 muonic_xray's `lyso_mip_fit`). `inv_beta_cache.json` keeps ⟨1/β⟩ from the lead scan
(reading the scan takes ~13 s): it is used while the scan files (size, time), `--lead`, this script and
`../muons/leadscan_compare.py` are unchanged, and made again otherwise (0.3.3).

**The prompt window follows the time walk (0.5.0, 2026-12-19, the user: "fix the L2 prompt window").** A small
LYSO pulse crosses its corners' trigger threshold later than a big one, so a window of ±3σ around the muons' peak
(11.7–32.5 ns after the middle layer in the combined runs 102–238) missed most events below ~300 keV: of the
candidates without a bottom hit, 356 had their first LYSO event at 20–500 keV 32.5–80 ns after the middle layer,
against 38 inside the window (20–100 keV arrive 40–80 ns after the middle layer, 100–200 keV 32–60 ns, 300–500 keV
20–40 ns; tracks with a bottom hit show the same, so it is the detector, not physics). The window still starts at the
peak − 3σ; its end now depends on the LYSO event's charge q: in charge bins of 5 a decade (10⁴–10⁷ ADC × ns), measured
on all runs together with the LYSO events near the kept tracks that cross the panel or enter the block, the end is
t50 + 3 × (t84 − t50) of the bin's events above its chance level (the bin's events 0.5–5 µs before the tracks; t50 and
t84: the times by which 50 % and 84 % of them have arrived; for a Gaussian this is the 99.9 % point). It never comes
before the end of a bin of higher charge (bins with fewer than 30 such events take that end), is at least the
big-pulse window's end and at most the peak + 150 ns. The 99 % point itself cannot be measured: 1 % of a bin is 2–3
events, less than the noise of its chance level over 150 ns plus a few real delayed events (in the first test the
755–1197 keV bin's 99 % point came out at 134 ns, and every lower bin took that end); t50 + 3 × (t84 − t50) keeps
about 98–100 % of each bin's events (runs 200–238). A charge without a value keeps the big-pulse window; `--no-walk` gives one window
for every event, as before. The table of the ends is in the summary, the measurement in plot `lyso_time_walk`.
Delayed LYSO events are the later ones. Chance LYSO events in the prompt window: each run's LYSO rate × the window's
mean width for chance events (its bins weighted by the chance events' charges; in `info` as `lyso_chance_per_track`
and per run in `run_counts`). `info['run_counts']` (per run: kept, accepted, into, stop, core, core_live, LYSO events,
LYSO time, chance per track) and the column `run` of the tree `area_rest` let L3 take a subset of the runs. The
partials are unchanged (no new partial version): the combination is redone from them.

**The LYSO's live share for muons that really cross it (0.5.1, 2026-12-19).** Of the kept tracks whose line crosses
the panel 2 cm inside its edges only ~66 % have a prompt LYSO event (runs 200–238), while board 8 is busy 0–0.6 % of
these runs. The missing third is the lines' extrapolation error, not dead time: at the panel the line's point has
σ ≈ 1.8 cm in x and ≈ 4.4 cm in y, and the share with a LYSO event follows each line's chance to cross the panel
(Gaussian with those errors) from the panel's centre (0.86 against 0.87 expected) to beyond its edge (0.07 against
0.05). The summary now also gives `core_thru_live / core_thru_pgeo`: the through-going core tracks (a bottom hit)
with a prompt LYSO event, against the sum of their chances to cross the panel (≈ 94–97 %), in `info` as
`lyso_live_geo` and per run in `run_counts` (`core_thru`, `core_thru_live`, `core_thru_pgeo`). L3 muonic_xray
scales the simulation with it (0.15.0).

0.4.0 (2026-12-15, the user: loosen the selection first, cut later in L3): the bottom layer is no longer a veto for
the candidates. Every accepted track into the block is kept with its bottom hits (57 runs 102–161: 80,339 instead of
19,157), so L3 can cut on them. The stop test, `no_bottom_fraction`, `middle_signal`, `time_of_flight` and
`delayed_hits` still compare the tracks with and without a bottom hit; `candidates_top_view` shows both. L3
`muonic_xray.py` still takes only the tracks without a bottom hit as its stop candidates (its own cut in `numbers()`).
0.4.1: `candidates_top_view` in two panels on the same axes, with and without a bottom hit (in one panel the 71k
tracks with a bottom hit were hidden under the others).
0.4.2 (the user: keep it simple): `candidates_top_view` is one plot of three nested sets, drawn from the biggest to
the smallest: every accepted track in the block's area + 10 cm on each side (`TOP_VIEW_MARGIN_CM`), those without a
bottom hit, and those of them with a prompt LYSO event. 0.4.3: a new set 2, every accepted track there with a prompt
LYSO event (with or without a bottom hit); the two sets without a bottom hit are now 3 and 4.

0.3.3 (2026-12-14): the LYSO live share (`core_live / core` in `muonic.root`'s info) counts only the runs that have
LYSO events (before, a run without `lyso_events.root` lowered it); a run of another setup than the first run stops
the combination before its partial is made with the first run's block and panel; `muonic.root` is written under a
temporary name and renamed when complete.

**Many runs (0.3.0, 2026-12-12).** The runs are taken one at a time, so the memory does not grow with every run's
LYSO events and hits (31 runs: ~1.3 million LYSO events each). Each run is read once into
`runNNNNN/L2/muonic/partial.npz`: its kept tracks with every number that needs no setting, its delayed hits, and
only the LYSO events near a track (−5.6 … +15.2 µs). A partial is made again by itself when the run's L0, L1 or LYSO
results, its calibration or setup file, `../../common/tracking.py`, `--delayed-us` or the partial format change
(`--remake`: always). The combination then reads the partials twice: first for what all runs measure together
(each paddle pair's median dt per calibration, the early width, the board-8 offset), then for the settings' flags,
the LYSO matches, the counts and the fixed-bin histograms. Only the candidates and the tracks with a prompt
LYSO event stay in memory (~0.3 MB per 25-min run; ~1.2 MB since 0.4.0 keeps the tracks with a bottom hit too). The numbers, `candidates.csv` and the plots are the same as
with 0.2.0, which held every run at once (tested on synthetic runs).

First look (runs 102–107, 42 min, 2026-12-10): 2020 tracks into the block, 487 without a bottom hit. In runs
105–107, heavy-or-late tracks into the block lose their bottom hit +9.5 ± 3.3 % more often than all tracks there,
but the control shows the same (+9.1 ± 6.5 %), so no block-specific stop signal yet (+0.4 ± 7.3 %). Best single
candidate: run 107 event 35358 (1.84 muon peaks, 578 ps late, 4.4 cm into the block, two-end hits in two middle
paddles 1.34 µs later). The LYSO saw none of the slow ones.

Limits (runs 102–107): each paddle layer misses ~10 % of the muons that cross it (gaps between the 4 cm paddles),
so most tracks without a bottom hit simply slipped through the bottom layer; runs 102–104 ran at 1000 ADC
thresholds, where 46 % of the tracks into the block have no bottom hit (23 % at 600/400/400): a much weaker veto
there. Board 8 was busy 85–99 % of the time,
so the LYSO saw a prompt event for only ~5 % of the muons crossing it, and would see ~1 stop in 20 even when an
X-ray reaches it.
