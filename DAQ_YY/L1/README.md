# L1: the paddles' calibration and the physical hits

The second level of the paddle muon analysis ([`../ANALYSIS.md`](../ANALYSIS.md), boxes 1a–1g). It reconstructs
the events: from the run's own muons it calibrates every paddle (cosmic muons cross a paddle evenly along it), then
turns every hit of L0's track events into a **physical hit** — where along the paddle and in the setup, when, how
much signal, with errors — and **tags** every event by its hits per layer. Everything stays as measured: L1 corrects
nothing (hits beyond a paddle's end, times faster than light: that is L2's). Each run is calibrated by its own
muons, so drifts between runs show.

```bash
cd SJTU_TOFmeter/DAQ_YY/L1
python3 run_l1.py /data/data/jiancheng/DAQ_yy_data/raw/run00073            # run00073/L0 -> run00073/L1
python3 run_l1.py 76 --calibration /data/data/jiancheng/DAQ_yy_data/raw/run00075/L1/calibration.json
                                    # a short run with a longer run's constants (skips step 1)
python3 run_l1.py RUN --from 2      # the hits and plots again (after editing the calibration, e.g.)
python3 run_l1.py --multi 73-76 78-90 --jobs 4
                                    # each run on its own (messages in its L1.log), then the constants run by run
```

Every run needs its L0 (`../L0/run_l0.py`). Output in the run's L1 folder, `runNNNNN/L1` (`runNNNNN_analysis/L1` beside a run
folder that cannot be written). With `--multi`, after the runs, `constants_by_run.txt` in
`DAQ_yy_data/combined/runAAAAA-BBBBB/L1/`: every paddle's speed, offset, σ, position resolution, λ, gain ratio and
muon peak, a column per run, with the spread over the runs and that spread over the fits' errors (≈ 1: only the
statistics vary; well above 1: the constant changed between runs).

| Step | Script | Writes | What it does |
|---|---|---|---|
| 1 | [`calibrate.py`](calibrate.py) | `calibration.json`, `calibration_summary.txt` | For every paddle: the box fit of tA − tB on every two-end hit of the run (L0's edge table) gives the signal speed v, the offset and the time resolution σ; ln(hA/hB) against the position gives the attenuation length λ and the gain ratio; the muon peak of the tracks' hits; a second pass of the fits with the hits above 0.8 × the muon peak; every channel's muon peak and its threshold in muon peaks; the layer times and the neighbouring paddles' delays, quoted only (boxes 1a–1c) |
| 2 | [`hits.py`](hits.py) | `l1.root`, `hits_summary.txt` | Every hit of the track events as a physical hit, and every event tagged (boxes 1d, 1e) |
| 3 | [`l1_plots.py`](l1_plots.py) | `plots/`, `l1_summary.txt` | The paddle plots and the summary (box 1f) |

## The calibration

- **tA − tB.** A muon crossing a paddle at u (cm from its centre, + towards end A) gives tA − tB = −2u/v + offset
  (v = signal speed along the paddle), and a mean time (tA + tB)/2 that does not depend on u. Particles cross a
  paddle evenly along its length, so tA − tB spreads evenly over 2L/v: a box, smeared by the time resolution.
  Fitting its edges (unbinned, every two-end hit) gives v = 2L/(hi − lo) (each paddle its own), the offset
  (lo + hi)/2 and σ. The position resolution is (v/2)σ, the mean-time resolution σ/2. L0 keeps every two-end hit of
  the run in its edge table for this: the hits of the tracks alone are ~10 × fewer and thin out near the ends.
- **Light.** Light falls as exp(−d/λ) towards each end, so ln(hA/hB) = 2u/λ + ln(gA/gB) gives λ and the ends' gain
  ratio (fitted against the mean true u given the measured one, so the position resolution does not flatten it).
- **Muon peak.** The paddle's signal peak, the most probable √(hA·hB) (it does not depend on u), from the hits of
  the events with one two-end hit in each of two layers, as measured (no angle correction), with a Moyal fit.
- **Second pass.** Single paddles also see low-energy hits (electrons, gammas, radioactivity), mostly near the
  centre: the speed, offset, resolution and attenuation are fitted again on the hits above 0.8 × the muon peak
  (`speed_min_mip`; without the cut a simulated run gave v 7 % too high).
- **Time offsets.** No time offsets are applied between the paddles: their cable delays would need a pulser
  measurement. The offsets that β = 1 would need are only quoted as text (box 1c). The neighbour check compares
  two paddles side by side in one event (same height, so one particle gives the same time at any speed): their
  delays, and across a board boundary a check of the board offsets. L0 keeps those events for it.
- **Speeds**: every paddle keeps its own signal speed (`[calibration] v_eff_mode = "per_paddle"`; run 58 rejects one
  common speed). With `"shared"` the summary also shows each paddle's own fit and warns if they disagree.
- **threshold/peak** (per channel): the threshold as a fraction of that end's signal for a muon through the
  paddle's centre. A muon near the far end gives only exp(−L/2λ) of it (≈ 0.5 here), so thresholds above ~0.3
  lose muons near the paddle ends.

## The physical hits and the tags (step 2)

| Column (`l1.root`, tree `hits`) | Meaning |
|---|---|
| L0's columns | `event`, `hit`, `paddle`, `layer`, `kind`, `t_ns`, `tA_ns`, `tB_ns`, `tdiff_ns`, `hA`, `hB`, `qA`, `qB`, `flagsA`, `flagsB`, `pulseA`, `pulseB` (rows of L0's `pulses`), `chA`, `chB` |
| `u_meas`, `sigma_u` | position along the paddle from tA − tB, as measured, and its resolution (v/2)σ (two-end hits) |
| `x`, `y`, `z`, `sx`, `sy` | the point at `u_meas` on the paddle's centre line, in the setup's frame; its errors (along: σ_u, across: width/√12) |
| `t_cross_ns`, `sigma_t_ns` | when the particle crossed, (tA + tB)/2 − L/(2v) (no cable delays taken out), error σ/2; one-end hits: the pulse time, error σ/√2 |
| `hgeo`, `hmip` | the signal √(hA·hB) in ADC and in the paddle's muon peaks (one-end hits: the one end's height, and in that channel's peak) |
| `uamp` | the position from the light sharing, (λ/2)(ln(hA/hB) − ln(gA/gB)), independent of the timing |
| `outside` | 1 if `u_meas` lies more than 3σ_u beyond the paddle's end |
| `group` | the group of side-by-side paddles in its layer of the event (within 5 ns, biggest signal first; −1: one-end hit) |

Tree `events`, one entry per track event: `event`, `t_ns`, `keep`, `n_layers_ab`, `n_ab_<layer>`, `n_one_<layer>`,
`n_groups_<layer>`, `n_outside`, and the **tag**:

| Tag | The event | Run 73 (2 h) |
|---|---|---|
| `single` (0) | one two-end hit in every layer | 34 908 |
| `adjacent` (1) | several two-end hits in a layer, all side by side within 5 ns (one particle shared by neighbouring paddles); every layer one group | 1 488 |
| `multi` (2) | two-end hits in a layer that are not side by side, or not at the same time | 2 336 |
| `partial` (3) | a layer without a two-end hit (one end only, or no hit: with three layers mostly tracks through two of them) | 4 044 |
| `one_layer` (4) | side-by-side two-end hits in one layer only (kept by L0 for the board check) | 4 039 |

The muon candidates of L2 are the events with two-end hits in two layers or more (`n_layers_ab ≥ 2`): the single,
adjacent and multi events, and with three layers also the partial events with two-end hits in the other two layers
(run 73, two layers: 38 639).

## Outputs

| File | Contents |
|---|---|
| `l1_summary.txt` | **Start here.** Every paddle's constants, the timing of the edge fit against the 20 % crossing, the light/time correlation, the layer times, the tags; then `calibration_summary.txt` and `hits_summary.txt` |
| `calibration.json` | Every constant, with how it was found; reusable for other runs (`run_l1.py --calibration`) |
| `l1.root` | The physical hits and the tagged events (above) |
| `plots/*.png` | One plot per file (below) |

| Plot | Look for |
|---|---|
| `tdiff_resolution_<paddle>` | How σ(tA − tB) is measured, step by step: the fit's parts, each edge zoomed (σ = the edge's width), the likelihood against σ |
| `tdiff_vs_ratio` | The same check with no calibration, all paddles together: raw ln(hA/hB) against raw tA − tB, 2D, with their correlation (each paddle's own: in `l1_summary.txt`) |
| `mip_<paddle>` | The signal of the tracks' hits (points, as measured) against all two-end hits (grey line: also electrons, gammas, noise), with the Moyal fit; MPV, width, FWHM and the hits above the plot written below it |
| `resolutions` | Every paddle's σ(tA − tB) in ps (rising-edge fit; hollow: the 20 % crossing on the same hits) and the muon peak's FWHM/MPV, against the energy-loss fluctuations alone (expected: Landau, PDG formula, 0.22 for 6 mm); the poor-timing paddles named below the plot |
| `neighbour_times` | Pairs of paddles side by side: their time difference in one event; pairs on two boards like the others (board offsets right); dotted: the same-board median ± robust spread; a pair off by 3 or more is named, with the late paddle where one is late against both neighbours or has poor timing |
| `event_tags` | Every event of the run by the layers with a two-end hit (L0), every track event by its L1 tag |
| `heatmap_<layer>` | Where the track events cross the layer, each hit as measured (along its paddle from tA − tB alone, across it on the centre line), as a TOP view heat map: one column of cells per paddle, cells about one position resolution long, colour = hits per cm², the count in each cell; hatched: the hits beyond an end |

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
  axis the position from the timing (calibrate.py fits it; no plot since 2026-12-11). The slope of the straight line gives λ (λ ≈ 30 cm here: the light
  halves every λ ln 2 ≈ 21 cm), its value at u = 0 the gain ratio of the ends. λ does **not** come from the
  edges of the tA − tB box: those give only the signal speed v, which sets the position scale. The fitted
  line looks S-shaped because measured positions beyond the ends come from hits near the ends.
  `tdiff_vs_ratio` (all paddles together; each paddle's correlation in `l1_summary.txt`) makes the same
  comparison with nothing calibrated: the raw height ratio
  against the raw time difference. A hit nearer end A gives A more light and gives it earlier, so the two
  must follow each other if the light fades along the paddle. Runs 56–58: rank correlation −0.89 to −0.95
  in every paddle (−0.93 in run 58), and the medians lie on a straight line that flattens only beyond the
  ends. The scatter of ln(hA/hB) around the attenuation line (0.24–0.27) is about what the timing's own
  position error alone gives (2/λ × 4 cm ≈ 0.27), so the light sharing places a hit at least as well as the
  timing; telling the two apart needs a third measurement (a third layer's track, or a source).
- **Why √(hA·hB)** (`mip_<paddle>`; L2 muons: `energy_deposit`). A deposit E at position u gives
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

## Positions beyond the paddle ends

A muon cannot cross outside a paddle, but its *measured* position can lie beyond the end: the position comes
from tA − tB with a resolution of about 4 cm, so a muon 1 cm from the end is measured beyond it almost half
the time. For muons spread evenly along a 40 cm paddle that puts 2σ/(√(2π) L) ≈ 8 % of the hits beyond the
ends, and that is what the data show (run 58, the per-paddle position plots made until 2026-12-11: 7.5–8.5 % measured, 7.5–8.0 % from
the resolution). Far beyond (more than 3σ) Gaussian smearing gives 0.01 %; there were 0.2 % without the
filter, small pulses whose edge time the ringing had pulled, and 0.06–0.13 % with it.

L1 keeps every position as measured; the heat maps show them as they are (hatched: beyond an end). L2 muons decides what to do with them
(the setup's `[tracks] points`, and the correction of its step 4).

## Known limitations

- **End losses can bias the signal speed.** With thresholds near the muon signal the far end misses particles near
  the paddle ends, the tA − tB box looks narrower and v comes out high, more for higher thresholds (run 58: TOP2 16.5
  with the highest threshold, MID1 14.4 cm/ns with the lowest). Positions near the ends can then be off by about
  (Δv/v) × L/2 ≈ 1–2 cm. Lower thresholds remove it.
- The box fit assumes muons evenly along the paddle. Low-energy hits (mostly near the centre) are removed by the cut
  on √(hA·hB) > 0.8 × the muon peak.
- **No time offsets between the paddles.** Their cable delays are unknown; L1's times are as measured.
- **Poor timing.** A paddle is marked `timing_poor` in `calibration.json` when one of its channels has a slow rising
  edge (its template's 20 % point at least `slow_edge_ns` = 0.5 ns later than the median channel's) or its box fit
  gives σ(tA − tB) above `poor_sigma_ns` = 1 ns by more than twice the fit's error (so a short run's noisy fit
  does not count; the combined analysis takes a paddle poor in any run as poor). Runs 102–118: P22 (both ends, +1.9 and +2.7 ns; rise ~40 ns against
  11.5 ns) and P11 (end B, +2.8 ns). Its hits stay as measured; L2 leaves the tracks through it out of the time of
  flight, β and the muon energy. `neighbour_times` shows the same delays (P22 against P21 and P23, P11 against P10).
- **Geometry not measured**: the setup file's positions are the design (or the mapping sheet); the points' x, y, z
  depend on them.
- With two layers a track goes through both points, so nothing checks a single hit; a third layer would give a χ²
  per track and a direct calibration of the middle layer's positions.

## Units and conventions

- Times in ns, lengths in cm; pulse heights in ADC counts above the baseline; signals also in muon peaks ("MIP": 1 =
  a typical muon of this run, as measured; no MeV).
- u: position along a paddle from its centre, positive towards the end that channel A reads.
