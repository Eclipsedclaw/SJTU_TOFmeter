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
| LYSO | the run's PQRS events ([`../../scripts/pqrs_area.py`](../../scripts/pqrs_area.py)) on L0's time axis (an event's time: the earliest trigger stamp of its corners, `pqrs_area.py` 1.5.0); the board-8 offset from the peak of t_LYSO − t_middle of all tracks; the prompt event's signal, corners and crystal on the flood map (row, column, its centre in the panel's own frame) go into `muonic.root` for [`../../L3/muonic_xray`](../../L3/muonic_xray/) |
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
`delayed_hits`, `lyso_time_offset` (`lyso_muon_signal` was dropped in 0.4.4: the muons' LYSO signal is L3 muonic_xray's `lyso_mip_fit`). `inv_beta_cache.json` keeps ⟨1/β⟩ from the lead scan
(reading the scan takes ~13 s): it is used while the scan files (size, time), `--lead`, this script and
`../muons/leadscan_compare.py` are unchanged, and made again otherwise (0.3.3).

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
