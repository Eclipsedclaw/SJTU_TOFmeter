# L2 muons: muon reconstruction of one run, or of several runs as one data set

The level-2 muon analysis ([`../../ANALYSIS.md`](../../ANALYSIS.md), boxes 2a–2e). It starts from L1's physical
hits, each run with its own calibration ([`../../L1`](../../L1)), and reconstructs the muons: a straight track
through the layers, its zenith and azimuth, the path, the time of flight and 1/β. It also compares them with a
toy expectation, and then takes the detector's effects out (step 4). Steps 1–3 keep every number as measured;
step 4 is the correction. It works on one run, or on several runs as one data set (`--multi`).

```bash
cd SJTU_TOFmeter/DAQ_YY/L2/muons
python3 run_muons.py /data/data/jiancheng/DAQ_yy_data/raw/run00073            # one run: run00073/L2/muons
python3 run_muons.py --multi 73-76 78-90 --jobs 6                         # 16 runs as one data set
python3 run_muons.py --multi 73-90 --to 3                                 # without the correction (minutes)
python3 run_muons.py RUN --from 4 --no-sim                                # the correction alone, without the
                                                                          #   simulation test
python3 run_muons.py RUN --from 3 --events 30                             # pictures of the first 30 tracks
```

Output: `runNNNNN/L2/muons/` for one run (`runNNNNN_analysis/L2/muons/` beside a run folder that cannot be written);
`DAQ_yy_data/combined/runAAAAA-BBBBB/L2/muons/` for several (runs.txt in `combined/runAAAAA-BBBBB/` lists the runs;
the column `run` = a run's line, from 0). Numbers in the run list are skipped if no run has them
(`--multi 73-90` = the runs that exist). Every run must have its L1 results.

| Step | Script | Writes | What it does |
|---|---|---|---|
| 1 | [`tracks.py`](tracks.py) | `track_sums.npz`, `tracks_summary.txt`, `mean_calibration.json`; one run also `tracks.root`, several runs `toy.root` | One point per layer from L1's hits (neighbouring paddles within 5 ns merged, weighted by their signal; hits not side by side: with three layers the group giving the smallest track-fit χ², with two the biggest group), straight lines x(z), y(z) weighted by 1/σ², zenith ± error, azimuth, path, time of flight, 1/β (no time offsets applied); the toy cosmic muons through the setup (expected rates and angles), tracks per paddle pair against it, the channel-map check |
| 2 | [`muon_plots.py`](muon_plots.py) | `plots/`, `muons_summary.txt` | The muon plots below, one per file, and the summary |
| 3 | [`../../common/event_display.py`](../../common/event_display.py) | `event_displays/` | One page per track for the first 10 tracks and 5 with several paddles of one layer, of the first run (several runs: `runNNNNN_event_<n>.png`): the TOP view, the side views from −y and from +x, and the 3D view (the setup as L0's `setup_3d.png`, with the Al block and LYSO, the paddles that fired and the track's arrow); readout boxes coloured by pulse height, the track's numbers in the title. `--waveforms`: also `event_<n>_waveforms.png` (the waveforms with the edge fits, the hit table) |
| 4 | [`run_correction.py`](run_correction.py) | `correction/` | ECP, ESC and the Bayesian fit of the measurement (below); tested on Geant4 tracks with truth. The long step: a 2-hour run ~1 h, 16 runs ~5 h with 6 processes |

The track fit itself is in [`../../common/tracking.py`](../../common/tracking.py) (the trident search and the slow
muons use the same). With several runs every run's tracks use its own L1 calibration; the toy and the plots'
reference values use the runs' calibrations averaged by their hits (`mean_calibration.json`).

**Many runs (2026-12-14).** Several runs are not joined into one `tracks.root` any more (1500 runs would be ~14
million tracks, ~8 GB, all in memory for the plots). Each run's tracks go into its own small file,
`runNNNNN/L2/muons/partial_tracks.npz` (made when missing or out of date: the run's L0/L1 results, its calibration or
setup file, or `../../common/tracking.py` changed; also written by a one-run analysis), and
[`track_sums.py`](track_sums.py) adds the runs up one at a time into fine histograms (angles 0.01°, times 1 ps,
paths 0.01 cm, β and 1/β 10⁻⁴, signals 1 ADC, energies 1000 bins per decade) and exact counters, so the memory is
that of one run. Medians and percentiles are then right to within a fine bin (on 16 fake runs: the summary's robust
σ 1 ps apart, histogram bins of the energy deposit a few tracks apart, everything else identical). A paddle with poor
timing in any run still takes β from the tracks through it in all runs (each partial keeps which paddles its tracks'
time of flight used). `tracks_3d` draws 2000 tracks picked at random from all runs. Step 4 (the correction) needs the
tracks in one `tracks.root`: with several runs it is skipped; run it per run.

## Outputs of steps 1–3

| File | Contents |
|---|---|
| `muons_summary.txt` | **Start here.** The main numbers, then `tracks_summary.txt` |
| `track_sums.npz` | The tracks added up (one run or several): fine histograms, counters, the paddle-pair counts, the channel-map check's sums, 2000 random tracks for `tracks_3d`, and the `info` record (runs, calibrations, expected rates); read by `muon_plots.py`, `leadscan_compare.py` and the event pages |
| `toy.root` | Several runs: tree `toy` (one run: in `tracks.root`) |
| `tracks.root` | One run only. Tree `tracks` (one per reconstructed muon: `run`, `event` (the run's event number, the same in L0, L1 and L2), `tag` (L1's event tag), `flags`, per layer the point used `x_/y_/z_<layer>`, `u_<layer>`, both positions along the paddle `u_meas_<layer>` (as measured) and `u_inside_<layer>` (the best estimate inside), `t_<layer>`, `hgeo_`/`hmip_<layer>`; the line, `theta_deg`, `phi_deg`, `s_cm`, `tof_ns`, `beta`, `inv_beta`); tree `points` (every two-end hit of the tracks' layers at its own paddle; `used` = 1 if it went into the layer's point); tree `toy` (the toy muons crossing two layers, with weights in Hz and their true positions `u_true_<layer>`) |
| `mean_calibration.json` | The calibration the toy and the plots use (one run: its own; several: averaged by hits) |
| `plots/*.png` | One plot per file, listed below |
| `event_displays/` | Event pages |

| Plot | Look for |
|---|---|
| `coincidences_<a>_<b>` | Tracks per paddle pair against the toy (cosmic muons, I₀ cos²θ, fully efficient paddles, the run time): their ratio is the pair's efficiency times the true over the assumed flux |
| `tracks_3d` | Every track in 3D through the points it was fitted through, over the paddles (PNG at 300 dpi); more than 2000 tracks: 2000 picked at random from all runs, said in the title |
| `zenith`, `azimuth` | The tracks' angles against the toy (5° bins) |
| `tof_residual` | Measured time of flight minus s/c, against the simulation of β = 1 with the measured resolution |
| `beta` | β over its whole measured range; shaded where no particle going down can be (β > 1, β < 0); against the Geant4 lead scan ([`leadscan_compare.py`](leadscan_compare.py): EXPACS sea-level muons through the lab's lead, tracks built like the data's), each simulated flight time with the data's Gaussian timing error (bin probabilities), scaled to the data's tracks; the notes under the plot give the rate ratio and the shares at β > 1 and β < 0 |
| `muon_energy` | Kinetic energy from each track's measured β, T = m_μ(1/√(1−β²) − 1), for the tracks at 0 < β < 1, as E·dJ/dE = dJ/d(ln E) in cm⁻² s⁻¹ (the flux per log-energy bin: tracks / (run time × A_eff × ln(E_high/E_low)); A_eff = area × acceptance from the toy, I₀ cos²θ and 100 % efficient paddles; no efficiencies, no time offsets, nothing else corrected), against the Geant4 lead scan ([`leadscan_compare.py`](leadscan_compare.py), absolute): its muons measured the same way (solid) and its input (dashed: the EXPACS sea-level muons it starts from, at the primary energy above the lead roof, a flux through the source plane; peaks near 3 GeV), to show the simulation's setup — what the lead roof and the setup do to these muons shows in the solid line; the notes are under the plot. The data peak near 70 MeV because the timing cannot tell fast muons apart; tracks measured at β ≥ 1 get no energy |
| `muon_energy_dJdE` | The same spectra as `muon_energy` as dJ/dE in cm⁻² s⁻¹ GeV⁻¹ (tracks / (run time × A_eff × (E_high − E_low)), E in GeV): the flux per GeV, where the sea-level muons peak near 0.4 GeV instead of near 3 GeV |
| `energy_deposit_<layer>` | The tracks' signal per paddle as measured (ADC), one plot per layer |
| `energy_deposit_sim` | Simulation: the energy muons lose in the paddles (MeV, PDG Landau formula) |

## Reading the results

- **Track points.** The setup's `[tracks] points` chooses the point a track goes through: `"measured"` (the default):
  L1's position from tA − tB itself, its error the resolution σ, the same points as L1's heat maps; near an end the
  point can lie beyond the paddle (run 59: 9.7 % of the tracks have such a point). `"inside"`: the best estimate
  given that the muon crossed inside (the measurement's Gaussian cut to the paddle). `tracks.root` keeps both.
  Step 4 is the full correction; `"inside"` is the simple one-hit version of it.
- **Two paddles of one layer.** A track crossing a layer near the joint of two bars at an angle goes through both
  inside the 0.6 cm thickness. The layer's point is their mean weighted by the signal (flag ADJACENT); the event
  pages show each bar's own hit.
- **Map check.** Where a muon crosses the top layer along its paddles depends on which middle paddle it then
  crosses (and the other way round). The data's mean positions are fitted against the toy's as shift + slope × toy:
  slope +1 = the channel map is as the setup file says; −1 = one direction (the A/B cables) or one order is the
  other way round. It uses the timing and, independently, the light sharing.
- **β.** β = path / (c × time of flight). The flight runs from the highest to the lowest hit layer: ~1.1 ns
  between two neighbouring layers (30 cm), ~2.3 ns from top to bottom with three layers, measured with σ ≈ 330–370
  ps (run 118), so half the tracks come out at β > 1: not faster than light, but measured too fast (step 4 takes
  that out). No time offsets are applied between the layers: the paddles' cable delays are unknown, and setting
  them from β = 1 would force the result.
- **Poor timing** (since 2026-12-12). L1 marks paddles whose times are late or wide (`timing_poor` in
  `calibration.json`: a slow rising edge, or σ(tA − tB) above 1 ns by more than twice its error; runs 102–118: P22
  and P11; several runs: a paddle poor in any of them counts in all, as a short run may not measure it). A track
  whose highest or lowest used hit lies in such a paddle gets the flag POOR_TIME: its times stay as measured, but it
  has no β and no muon energy, and the TOF, β and energy plots leave it out of the data and say how many. The
  simulation of `leadscan_compare.py` and A_eff keep every paddle (an ideal detector, the user's choice 2026-12-12),
  so data / simulation is lower by these tracks. Before this, P22's ~2.5 ns late edges put 86 % of its tracks at β < 0 (run 118:
  β < 0 5.7 % of the tracks, now 0.8 %).
- **Energy and the track angle** (`energy_deposit_<layer>`). The energy deposited in a slab grows with the path, 1/cos θ;
  the signal is shown as measured, and plots that correct for the angle say so.

## Known limitations of steps 1–3

- **Geometry not measured**: sizes and the 30 cm between the layers are the design. The expected rates, angles,
  path lengths and β depend on them.
- The toy has no efficiencies, no soft component and no building above the lab: measured / expected is the
  paddles' efficiency times the true over the assumed flux.
- With two layers the track goes through both points, so nothing checks a single hit. With three layers each
  track has a χ² (event pages: χ²/ndf); the bottom layer's height is the setup's value, not measured.

## Against the lead scan simulation

[`leadscan_compare.py`](leadscan_compare.py) compares the energy spectrum of an L2 muons folder with the Geant4
lead scan of `SJTU_TOFmeter/simulation` at one roof thickness (default 10 cm, the lab's roof and walls; no
building), its 60 mono-energetic runs weighted to the EXPACS sea-level muons as in `analysis/lead_after_spectrum.C`.
Step 2 draws it as `muon_energy` (its `analyse()` and `plot()`); run by hand it adds the numbers:

```bash
python3 leadscan_compare.py /data/data/jiancheng/DAQ_yy_data/combined/run00073-00090_16runs/L2/muons
python3 leadscan_compare.py FOLDER --scan /data/data/jiancheng/JC_local_data/leadscan_thick --lead 10
```

- **Simulated tracks built like the data's**: bars of the setup's layers (simulation stations 0 top, 1 middle,
  2 bottom) above a threshold, the data's thresholds over their paddles' muon peaks (median, from the runs' `.conf`
  and the calibration) times the simulated muon peak; the bars within the setup's event window
  (`[events] window_ns`) of the first one; per layer the bar with the most energy; two layers or more make a track,
  timed between the highest and the lowest. Three layers: between the middle and bottom layers the lab has a
  20 x 20 x 4 cm Al block (and from 2026-12-10 the LYSO panel under it), the simulation a 1 cm Al target and a
  Si/YSO stack; the simulation's bottom bars run along x, the lab's along y (the plot says so).
- **Two lines, absolute**: the simulation measured like the data (simulated tracks per second over the same A_eff
  as the data; its flight time with the data's Gaussian timing error, as bin probabilities, then the same β → T),
  and, dashed, its input: the EXPACS muon flux through the source plane above the lead roof (zenith < 75°) at the
  primary energy, each energy point's flux from its run tree spread evenly over its band — the simulation's setup;
  the lead roof's effect shows in the measured line. The y axis is E·dJ/dE (cm⁻² s⁻¹; sea-level muons peak
  near 3 GeV), and a second picture `_dJdE` shows dJ/dE (cm⁻² s⁻¹ GeV⁻¹, per bin over E_high − E_low in GeV;
  the peak sits near 0.4 GeV); the notes are under the plot, wrapped at its width.
- **Writes** `leadscan_compare/`: `plots/muon_energy_leadscan.png` and `muon_energy_leadscan_dJdE.png` (the same
  pictures as `muon_energy` and `muon_energy_dJdE`), `muon_energy_leadscan.csv` (the three spectra per bin:
  tracks, tracks per second, E·dJ/dE, dJ/dE),
  `leadscan_compare_summary.txt` (rates, β classes with the simulation scaled to the data's tracks, the threshold
  check with the lowest and highest paddle ratio, the scan's check run `leadspec_t<cm>.root`, and the shift of the
  simulated flight times that gives the data's share at β ≥ 1: a diagnostic of a time offset in the data, applied
  to nothing).

## Step 4: the correction (points beyond the paddle ends, speeds faster than light)

Two of the measured results cannot be literally true:

- **Points beyond a paddle's end.** About 9 % of the clean tracks have one.
- **Muons faster than light.** About half of the tracks.

Both come from the timing at the two ends of each paddle. Step 4 finds the best estimate of each track's true values,
using a model of how the measurement works and two physical facts:

1. the muon crossed **inside** both paddles;
2. **nothing is faster than light**: |1/β| ≥ 1 (β may be negative: a particle going up, middle layer first).

No track is clipped or set by hand. Each track's corrected value is the expected value of its own posterior: its
measurement combined with what the data say true tracks look like. A point measured 3 cm beyond an end moves
inside, by as much as its resolution says it should. A point in the middle of a paddle hardly moves. For
comparison, two fixed rules per paddle move the points near the ends instead: ECP (edge cell projection) and ESC
(edge square correction).

```bash
python3 run_correction.py /data/data/jiancheng/DAQ_yy_data/raw/run00073/L2/muons   # data + simulation test (~1 h)
python3 run_correction.py FOLDER --no-sim                                      # the data only
python3 run_correction.py FOLDER --replot                                      # outputs again from fits.pkl (~30 s)
python3 run_correction.py FOLDER --first 3000 --out /some/test/folder         # a quick test (~3 min)
python3 run_correction.py --multi 73-76                                        # their combined L2 muons folder
```

Results in `<L2 muons folder>/correction/`; the folder's files are only read. With several runs the clean tracks
are read one run at a time and fitted as one data set: one cable constant per paddle for all the runs (so they must
share the setup and its cabling), each paddle's L1 constants averaged over the runs (weighted by its hits), ESC's
maps from all the runs' two-end hits.

### The measurement

A paddle read at both ends gives two times. Write u for the crossing point along the paddle (from its centre,
positive towards the A end) and v for the signal speed. Then:

```
tA = τ + (L/2 − u)/v + cA + εA        tB = τ + (L/2 + u)/v + cB + εB
u_meas = u − (v/2)(εA − εB)            (L1's point)
t_meas = τ + (cA + cB)/2 + (εA + εB)/2 (L1's crossing time)
```

The same two timing errors εA and εB move both the point and the time. How they are shared between the two ends
decides whether correcting a point should also shift its time. Both ways are fitted and compared:

| Split | Assumption | Effect of moving a point inside |
|---|---|---|
| `equal` | σA = σB | the time stays; β changes only through the shorter path |
| `height` | σ_end² ∝ gain / pulse height (photon statistics) | the far end, with the smaller pulse, carries most of the error, so the time shifts too: E[δt \| δu] = ρ δu |

### What is fitted from the run (correction_fit.py)

Every number below comes from the run itself. The only physics put in is the two facts above.

| Quantity | How |
|---|---|
| Each paddle's position resolution | How far the measured points leak past the paddle's ends. Fitted together with the paddle's true density along its length (a smooth tilt + bump: the acceptance of two-layer tracks) and a small share of points without position content (bad timing) |
| One time constant per paddle (cables) | With the speed distribution. Only differences count; the top paddles' mean is 0, so the middle paddles' mean is the **time zero** between the layers |
| Timing core and tail | The time error is a Gaussian core plus a tail (a share at a multiple of the core). The core is each paddle's own timing scale times its hits' predicted error. The time of flight measures each scale to ~2 %, better than the ±8 % the end leaks give the position resolution. The early side of the time of flight measures the tail, because no speed can fill it |
| Distribution of 1/β | The main peak gets one speed: the resolution (~0.28 in 1/β) cannot see a spread inside it. That speed is fitted, bounded to 1 ≤ 1/β ≤ 1.2. Free weights cover the slow tail (1/β from 1.5 to 4: at least 2 σ from the peak, where the resolution separates it) and particles going up (1/β from −4 to −1). Nothing in \|1/β\| < 1 is possible |

Two simpler versions were tried first and failed; the simulation shows why:

- **A free shape inside the main peak** traded against the timing width and the time zero, and put half of the
  muons 5–30 % below c.
- **One timing scale for all paddles** let the per-paddle resolution errors (±8 %) bias the time zero by up to
  50 ps, through a speed component placed only 0.8 σ from the peak.

**What the slow tail means.** It holds the muons that are truly slower than about 1/β = 1.2 (below ~85 MeV). In
the simulation its share, 1.29 %, matches the true share above 1.2, 1.28 %. The resolution cannot say where between
1.2 and 1.5 they are, so the tail sits at 1.5 and up, and each slow track's 1/β comes out too high. Use the slow-tail
probability `p_slow`, not that 1/β.

The time zero and the bulk speed can also trade against each other through the path lever arm. The fit therefore
starts from three bulk speeds and keeps the best result, and scans the log-likelihood around the time zero for its
error.

Each track's speed estimate takes its likelier direction first: P(going up) is kept as its own column. Within that
direction it takes the posterior mean. A track whose posterior is shared between "up at c" and "down at c" would
otherwise get a plain mean near 0, a speed no particle can have.

### The algorithms compared

| Algorithm | Prior (what true tracks look like) | Per track |
|---|---|---|
| as measured | none (steps 1–3) | the measured values |
| **ECP** (edge cell projection) | none: a fixed rule | the points from 4 cm inside to 4 cm beyond each end mapped linearly onto the last 4 cm inside (end + 4 → end, end → end − 2, end − 4 stays; further out → the end); path, zenith and 1/β from the moved points, the times untouched |
| **ESC** (edge square correction) | none: a fixed rule per paddle | at each end, the points from 3 σ inside the end outwards (σ = L1's fitted edge width, 2.8–5.3 cm; the shaded window of L1's `tdiff_resolution_<paddle>`, and everything beyond) keep their order and are spread evenly over the last 3 σ inside: a square edge. The rank map is built from all the paddle's two-end hits (L0's edge table) and applied to the clean tracks' points; path, zenith and 1/β from the moved points, the times untouched |
| priors unfolded from the run | the run's own true densities and speed distribution | the posterior mean |
| distribution-preserving map | the same | the posterior means' order, spread over the expected distribution (triple-goal estimate, Shen & Louis 1998) |

The posterior mean is the best value for each track by itself. A histogram of posterior means, though, is narrower
than the truth, because every track is pulled towards what is typical. The map keeps each track's rank but restores
the histogram's shape: it suits distributions, and is worse for single tracks.

ECP and ESC change 1/β only through the path, because the time of flight is not touched. ESC's map comes from all
the paddle's two-end hits (L0's edge table) because muons cross a paddle evenly along it (L1's box model); the clean two-layer tracks are
not even (their acceptance falls towards the ends), and forcing their own points flat would remove that real slope.
In the simulation the maps are built the same way, from hits spread evenly along each paddle and blurred with its
simulated resolution. MPB (flat priors, the posterior mean with bounds only) was removed on 2026-12-01; its code is
in commit `c692da6`.

The plots compare as measured, ECP and ESC; `tdiff_ecp_<paddle>` and `tdiff_esc_<paddle>` show each paddle's two-end hits
corrected, laid out like L1's `tdiff_resolution_<paddle>`. The unfolded priors and the map stay in `corrected.root`
and the summary; the unfolded fit also gives the cable constants that ECP and ESC use for 1/β.

The test on Geant4 tracks with known truth uses SJTU_TOFmeter `slow_muon_tof`, EXPACS spectrum, no concrete above (`expacs_c0`: the building's effect is
unknown; `--sim .../expacs_c60` for 60 cm of concrete).
The tracks are blurred like the run:

- each paddle's fitted resolution, attenuation, gain ratio and muon peak;
- random cable constants;
- each split of the time error in turn.

Each blurred set is then corrected with both splits. This shows what each algorithm gets right and wrong, and what
using the wrong split costs.

### Results: run 73 (2026-11-26, 2 h; corrected 2026-12-01)

34 864 clean tracks, of 38 639 tracks. The data prefer equal ends (next section), so the numbers are for that
split.

| | As measured | ECP | ESC | Unfolded priors | Map |
|---|---|---|---|---|---|
| Tracks with a point beyond a paddle end | 9.45 % | 0 | 0 | 0 | 0 |
| Tracks faster than light (fitted cable constants; without them, as in steps 1–3: 56.8 %) | 45.6 % | 44.8 % | 45.0 % | 0 | 0 |
| Tracks going up | 0.57 % | 0.57 % | 0.57 % | 0.30 % | 0.24 % |
| Median zenith | 25.02° | 24.46° | 24.57° | 24.40° | 24.46° |
| Median 1/β | 1.028 | 1.034 | 1.032 | 1.031 | 1.031 |

Per paddle, on all its two-end hits (L0's edge table, 24 000–31 000 each; plots `tdiff_ecp_<paddle>`, `tdiff_esc_<paddle>`, table in
the summary): 5.2–10.3 % of the hits lie beyond the fitted box; ECP and ESC leave none. Measured against a square
edge, 12.3–13.8 % of the hits near the ends are out of place (a Gaussian blur gives 13 %, so L1's model describes the
edges well). ESC brings this to 0.1–0.2 %. ECP gets 6.7–14.8 %: its fixed 4 cm band helps the soft edges but squeezes
the sharp ones (P16, P18: σ 384–391 ps) into a spike just inside the end with a gap before it, worse than measured.

The fitted measurement model (equal ends):

- **Position resolution:** 2.2–4.5 cm per paddle. L1's box fits gave 2.8–5.3 cm: the core is sharper, and 0–1.8 %
  of the points carry no position (bad timing).
- **Time zero** (cable level middle − top): −92 ± 15 ps, with the main peak at 1/β = 1.031. With the main peak
  exactly at c, the fit is only 2.8 log-likelihood units worse (time zero −56 ps). The run fixes the absolute speed
  scale only to a few per cent; see the path slope below.
- **Timing:** each paddle's core is 0.66–1.44 × its hits' predicted error (median 0.97); a tail of 0.9 % sits at
  7 × the core.
- **Speeds:** main peak 99.32 %, slow tail 0.44 %, going up 0.24 %.

#### Does correcting a point shift its time too? No

The pulse-height split, where position and time shift together, is rejected: the data prefer equal ends by 1084
log-likelihood units. That split predicts that tracks with a top point beyond an end have their time shifted by up
to −600 ps (middle layer: +500 ps). The data show nothing of the kind: the data test's χ² against flat is 530/9 and
723/9, against 256/9 and 193/9 for equal ends (plots `tof_vs_position_*`). In these paddles, correcting a point
changes β only through the shorter path.

#### Found in the data on the way

- **Particles going up.** 0.24 % of the clean tracks cross the middle layer first, at about c (1/β ≈ −1), with
  normal MIP pulses: albedo from below.
- **A timing tail.** 0.9 % of the tracks have their timing off by ~7 × the core width, on both sides.
- **The time of flight grows too slowly with the path.** Inside each paddle pair, the slope of time of flight
  against path/c is 0.68 ± 0.01 (measured points) and 0.77 ± 0.01 (corrected points). Any particle at v ≤ c must
  give ≥ 1 (plot `tof_vs_path`). Something in the timing or the positions depends on where a paddle is hit: the
  signal speed v (positions stretched), or a time along the paddle that is not linear (light paths). It also shows
  as ±75 ps structure along the paddles in the data test, and it is what pulls the main peak to 1/β = 1.03.
  Worth checking: v from local edge fits, a finger counter, or the stack turned over.

#### The algorithms against the Geant4 truth

Truth equal ends, corrected with equal ends:

| | As measured | ECP | ESC | Unfolded priors | Map |
|---|---|---|---|---|---|
| Position error, rms (cm) | 3.04 | 2.88 | 2.89 | 2.83 | 2.87 |
| … within 4 cm of an end (cm) | 3.05 | 2.38 | 2.39 | 2.76 | 2.53 |
| … mean shift near an end (cm, + outwards) | +0.01 | −1.26 | −0.90 | −1.88 | −1.09 |
| Position distribution against the truth (earth mover's distance, cm) | 0.29 | 0.16 | 0.11 | 0.26 | 0.02 |
| Zenith bias (deg) | +0.87 | +0.35 | +0.49 | +0.62 | +0.34 |
| Zenith distribution against the truth (EMD, deg) | 0.87 | 0.36 | 0.49 | 0.63 | 0.34 |
| 1/β error, rms | 0.259 | 0.259 | 0.259 | 0.048 | 0.054 |
| 1/β bias | −0.011 | −0.007 | −0.008 | −0.010 | −0.010 |
| 1/β distribution against the truth (EMD) | 0.195 | 0.195 | 0.195 | 0.011 | 0.012 |
| Share whose truth lies within the error bars: positions / 1/β (68 % ideal) | – | – | – | 65 % / 82 % | – |

Near the ends (plot `sim_positions`): ECP puts about 1.8 × the true density at 16–17 cm from the centre, where its
band starts (8 cm squeezed into 4), and half of it at 19–20 cm; ESC follows the truth to within ~9 % up to the end
(a little high in the last 2 cm). Neither changes 1/β: the faster-than-light tracks come from the timing, not the
points. The unfolded priors tag 59 simulated tracks as slow (P(slow) > 0.5), 46 of them right.

- **The fit itself.** The time zero is found again in all four truth × split cases: −46 to −55 ps for a true −50.
  The cable constants come back to 6–9 ps rms.
- **The slow tail.** In the truth, 1.28 % of the tracks are slower than 1/β = 1.2. The fitted tail holds 0.4–2.0 %
  across the four cases (1.29 % when the truth and the fit share the pulse-height split). A track with P(slow) > 0.5
  is truly slow in 63–78 % of the cases, and 10–30 % of the true slow muons get there.

#### Which algorithm for what

| Algorithm | Good for | Not for |
|---|---|---|
| Unfolded priors (posterior mean) | Single tracks: their path, zenith, 1/β (5 × more precise than measured), P(slow), P(up); honest error bars | Histograms: every track is pulled towards what is typical, so distributions come out too narrow (posterior means pile up just inside the ends) |
| Map | Histograms: hit maps, zenith, path (the position distribution matches the truth to 0.02 cm) | Single tracks: a little worse than the posterior mean |
| ESC | Hit maps and per-paddle distributions: square edges (0.1–0.2 % out of place), positions near the ends (2.39 cm rms), the closest position histogram of the fixed rules (EMD 0.11 cm) | 1/β: only the path changes, so 45 % stay faster than light; it assumes an even true density within 3 σ of each end |
| ECP | Positions near the ends (2.38 cm rms within 4 cm of an end); zenith histograms | 1/β, as ESC; hit maps near the ends (the squeeze at the band's start; worse than measured for the sharpest edges) |
| As measured | Anything that must not depend on a model | Physical values near the bounds |

#### Limits

- **The absolute speed scale** (the time zero) is fixed only to ±15 ps statistically, and to a few tens of ps by the
  path-slope effect above.
- **One time constant per paddle.** Time varying along a paddle is not modelled: the ±75 ps structure stays.
- **Clean tracks only:** one paddle per layer.
- **The slow tail** is placed coarsely (at 1/β ≥ 1.5), so its single-track 1/β values are too high. Use `p_slow`.

### Outputs

| File | Content |
|---|---|
| `corrected.root` | tree `tracks`: every clean track (`run` = its run's line in runs.txt, `row` = its row in `../tracks.root`), measured and corrected points, path, zenith, 1/β, β, for each algorithm (`ecp`, `esc`, `unfolded`, `map`) and split, e.g. `inv_beta_esc_equal`; errors, P(slow), P(going up) for `unfolded`; tree `paddles` (resolutions, densities, cable constants); tree `speed` (the unfolded 1/β distributions); `info` (all fitted numbers, the simulation's scores) |
| `track_correction_summary.txt` | the fitted model, the algorithms on the run, the data tests, the simulation's scores |
| `plots/` | one plot per file, listed in [`correction_plots.py`](correction_plots.py); positions by distance from the paddle centre (both ends added), 1/β from −1 to 4 (one bin each side for everything beyond) |
| `fits.pkl` | everything fitted (Python pickle of this code's objects), for `--replot`; ~0.2 GB |

### Files

| File | Content |
|---|---|
| `correction_model.py` | the measurement model, the fits, the posteriors, the map, ECP's projection, ESC's rank map |
| `correction_data.py` | reading the clean tracks of an L2 muons folder (each run's L1 hits and calibration, its L0 edge table); the Geant4 tracks and their blurring |
| `correction_fit.py` | one run through everything for one split; the scores against the truth |
| `correction_plots.py` | the plots |
| `run_correction.py` | step 4 (also on its own): data and simulation fits in parallel, outputs |
