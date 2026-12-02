# Track correction (L1): points beyond the paddle ends and speeds faster than light

L0 ([`../analysis`](../analysis)) keeps every track exactly as measured. Two of the results cannot be literally
true:

- **Points beyond a paddle's end.** About 9 % of the clean tracks have one.
- **Muons faster than light.** About half of the tracks.

Both come from the timing at the two ends of each paddle. This analysis finds the best estimate of each track's true
values, using a model of how the measurement works and two physical facts:

1. the muon crossed **inside** both paddles;
2. **nothing is faster than light**: |1/β| ≥ 1 (β may be negative: a particle going up, middle layer first).

No track is clipped or set by hand. Each track's corrected value is the expected value of its own posterior: its
measurement combined with what the run says true tracks look like. A point measured 3 cm beyond an end moves
inside, by as much as its resolution says it should. A point in the middle of a paddle hardly moves. For
comparison, two fixed rules per paddle move the points near the ends instead: ECP (edge cell projection) and ESC
(edge square correction).

```bash
python3 run_correction.py /data/data/jiancheng/DAQ_yy_data/run00073      # run + test on the simulation (~47 min)
python3 run_correction.py RUN --no-sim                                   # the run only
python3 run_correction.py RUN --replot                                   # outputs again from fits.pkl, no fits (~30 s)
python3 run_correction.py RUN --first 3000 --out /some/test/folder       # a quick test (~3 min)
```

Results in `runNNNNN/track_correction/`, next to `runNNNNN/muon/`. The L0 files are only read.

## The measurement

A paddle read at both ends gives two times. Write u for the crossing point along the paddle (from its centre,
positive towards the A end) and v for the signal speed. Then:

```
tA = τ + (L/2 − u)/v + cA + εA        tB = τ + (L/2 + u)/v + cB + εB
u_meas = u − (v/2)(εA − εB)            (the L0 point)
t_meas = τ + (cA + cB)/2 + (εA + εB)/2 (the L0 crossing time)
```

The same two timing errors εA and εB move both the point and the time. How they are shared between the two ends
decides whether correcting a point should also shift its time. Both ways are fitted and compared:

| Split | Assumption | Effect of moving a point inside |
|---|---|---|
| `equal` | σA = σB | the time stays; β changes only through the shorter path |
| `height` | σ_end² ∝ gain / pulse height (photon statistics) | the far end, with the smaller pulse, carries most of the error, so the time shifts too: E[δt \| δu] = ρ δu |

## What is fitted from the run (correction_fit.py)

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

## The algorithms compared

| Algorithm | Prior (what true tracks look like) | Per track |
|---|---|---|
| as measured | none (L0) | the measured values |
| **ECP** (edge cell projection) | none: a fixed rule | the points from 4 cm inside to 4 cm beyond each end mapped linearly onto the last 4 cm inside (end + 4 → end, end → end − 2, end − 4 stays; further out → the end); path, zenith and 1/β from the moved points, the times untouched |
| **ESC** (edge square correction) | none: a fixed rule per paddle | at each end, the points from 3 σ inside the end outwards (σ = L0's fitted edge width, 2.8–5.3 cm; the shaded window of `tdiff_resolution_<paddle>`, and everything beyond) keep their order and are spread evenly over the last 3 σ inside: a square edge. The rank map is built from all the paddle's L0 two-end hits and applied to the clean tracks' points; path, zenith and 1/β from the moved points, the times untouched |
| priors unfolded from the run | the run's own true densities and speed distribution | the posterior mean |
| distribution-preserving map | the same | the posterior means' order, spread over the expected distribution (triple-goal estimate, Shen & Louis 1998) |

The posterior mean is the best value for each track by itself. A histogram of posterior means, though, is narrower
than the truth, because every track is pulled towards what is typical. The map keeps each track's rank but restores
the histogram's shape: it suits distributions, and is worse for single tracks.

ECP and ESC change 1/β only through the path, because the time of flight is not touched. ESC's map comes from all
the paddle's L0 hits because muons cross a paddle evenly along it (L0's box model); the clean two-layer tracks are
not even (their acceptance falls towards the ends), and forcing their own points flat would remove that real slope.
In the simulation the maps are built the same way, from hits spread evenly along each paddle and blurred with its
simulated resolution. MPB (flat priors, the posterior mean with bounds only) was removed on 2026-12-01; its code is
in commit `c692da6`.

The plots compare as measured, ECP and ESC; `tdiff_ecp_<paddle>` and `tdiff_esc_<paddle>` show each paddle's L0 hits
corrected, laid out like L0's `tdiff_resolution_<paddle>`. The unfolded priors and the map stay in `corrected.root`
and the summary; the unfolded fit also gives the cable constants that ECP and ESC use for 1/β.

The test on Geant4 tracks with known truth uses SJTU_TOFmeter `slow_muon_tof`, EXPACS spectrum + 60 cm of concrete.
The tracks are blurred like the run:

- each paddle's fitted resolution, attenuation, gain ratio and muon peak;
- random cable constants;
- each split of the time error in turn.

Each blurred set is then corrected with both splits. This shows what each algorithm gets right and wrong, and what
using the wrong split costs.

## Results: run 73 (2026-11-26, 2 h; corrected 2026-12-01)

34 864 clean tracks, of 38 639 L0 tracks. The data prefer equal ends (next section), so the numbers are for that
split.

| | As measured | ECP | ESC | Unfolded priors | Map |
|---|---|---|---|---|---|
| Tracks with a point beyond a paddle end | 9.45 % | 0 | 0 | 0 | 0 |
| Tracks faster than light (fitted cable constants; L0 without them: 56.8 %) | 45.6 % | 44.8 % | 45.0 % | 0 | 0 |
| Tracks going up | 0.57 % | 0.57 % | 0.57 % | 0.30 % | 0.24 % |
| Median zenith | 25.02° | 24.46° | 24.57° | 24.40° | 24.46° |
| Median 1/β | 1.028 | 1.034 | 1.032 | 1.031 | 1.031 |

Per paddle, on all its L0 two-end hits (24 000–31 000 each; plots `tdiff_ecp_<paddle>`, `tdiff_esc_<paddle>`, table in
the summary): 5.2–10.3 % of the hits lie beyond the fitted box; ECP and ESC leave none. Measured against a square
edge, 12.3–13.8 % of the hits near the ends are out of place (a Gaussian blur gives 13 %, so L0's model describes the
edges well). ESC brings this to 0.1–0.2 %. ECP gets 6.7–14.8 %: its fixed 4 cm band helps the soft edges but squeezes
the sharp ones (P16, P18: σ 384–391 ps) into a spike just inside the end with a gap before it, worse than measured.

The fitted measurement model (equal ends):

- **Position resolution:** 2.2–4.5 cm per paddle. L0's box fits gave 2.8–5.3 cm: the core is sharper, and 0–1.8 %
  of the points carry no position (bad timing).
- **Time zero** (cable level middle − top): −92 ± 15 ps, with the main peak at 1/β = 1.031. With the main peak
  exactly at c, the fit is only 2.8 log-likelihood units worse (time zero −56 ps). The run fixes the absolute speed
  scale only to a few per cent; see the path slope below.
- **Timing:** each paddle's core is 0.66–1.44 × its hits' predicted error (median 0.97); a tail of 0.9 % sits at
  7 × the core.
- **Speeds:** main peak 99.32 %, slow tail 0.44 %, going up 0.24 %.

### Does correcting a point shift its time too? No

The pulse-height split, where position and time shift together, is rejected: the data prefer equal ends by 1084
log-likelihood units. That split predicts that tracks with a top point beyond an end have their time shifted by up
to −600 ps (middle layer: +500 ps). The data show nothing of the kind: the data test's χ² against flat is 530/9 and
723/9, against 256/9 and 193/9 for equal ends (plots `tof_vs_position_*`). In these paddles, correcting a point
changes β only through the shorter path.

### Found in the data on the way

- **Particles going up.** 0.24 % of the clean tracks cross the middle layer first, at about c (1/β ≈ −1), with
  normal MIP pulses: albedo from below.
- **A timing tail.** 0.9 % of the tracks have their timing off by ~7 × the core width, on both sides.
- **The time of flight grows too slowly with the path.** Inside each paddle pair, the slope of time of flight
  against path/c is 0.68 ± 0.01 (measured points) and 0.77 ± 0.01 (corrected points). Any particle at v ≤ c must
  give ≥ 1 (plot `tof_vs_path`). Something in the timing or the positions depends on where a paddle is hit: the
  signal speed v (positions stretched), or a time along the paddle that is not linear (light paths). It also shows
  as ±75 ps structure along the paddles in the data test, and it is what pulls the main peak to 1/β = 1.03.
  Worth checking: v from local edge fits, a finger counter, or the stack turned over.

### The algorithms against the Geant4 truth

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

### Which algorithm for what

| Algorithm | Good for | Not for |
|---|---|---|
| Unfolded priors (posterior mean) | Single tracks: their path, zenith, 1/β (5 × more precise than measured), P(slow), P(up); honest error bars | Histograms: every track is pulled towards what is typical, so distributions come out too narrow (posterior means pile up just inside the ends) |
| Map | Histograms: hit maps, zenith, path (the position distribution matches the truth to 0.02 cm) | Single tracks: a little worse than the posterior mean |
| ESC | Hit maps and per-paddle distributions: square edges (0.1–0.2 % out of place), positions near the ends (2.39 cm rms), the closest position histogram of the fixed rules (EMD 0.11 cm) | 1/β: only the path changes, so 45 % stay faster than light; it assumes an even true density within 3 σ of each end |
| ECP | Positions near the ends (2.38 cm rms within 4 cm of an end); zenith histograms | 1/β, as ESC; hit maps near the ends (the squeeze at the band's start; worse than measured for the sharpest edges) |
| As measured | Anything that must not depend on a model | Physical values near the bounds |

### Limits

- **The absolute speed scale** (the time zero) is fixed only to ±15 ps statistically, and to a few tens of ps by the
  path-slope effect above.
- **One time constant per paddle.** Time varying along a paddle is not modelled: the ±75 ps structure stays.
- **Clean tracks only:** one paddle per layer.
- **The slow tail** is placed coarsely (at 1/β ≥ 1.5), so its single-track 1/β values are too high. Use `p_slow`.

## Outputs

| File | Content |
|---|---|
| `corrected.root` | tree `tracks`: every clean track (`row` = its L0 tracks row), measured and corrected points, path, zenith, 1/β, β, for each algorithm (`ecp`, `esc`, `unfolded`, `map`) and split, e.g. `inv_beta_esc_equal`; errors, P(slow), P(going up) for `unfolded`; tree `paddles` (resolutions, densities, cable constants); tree `speed` (the unfolded 1/β distributions); `info` (all fitted numbers, the simulation's scores) |
| `track_correction_summary.txt` | the fitted model, the algorithms on the run, the data tests, the simulation's scores |
| `plots/` | one plot per file, listed in [`correction_plots.py`](correction_plots.py); positions by distance from the paddle centre (both ends added), 1/β from −1 to 4 (one bin each side for everything beyond) |
| `fits.pkl` | everything fitted (Python pickle of this code's objects), for `--replot`; ~0.2 GB |
| `run_correction.log` | the progress lines of the run |

## Files

| File | Content |
|---|---|
| `correction_model.py` | the measurement model, the fits, the posteriors, the map, ECP's projection, ESC's rank map |
| `correction_data.py` | reading the run's clean tracks; the Geant4 tracks and their blurring |
| `correction_fit.py` | one run through everything for one split; the scores against the truth |
| `correction_plots.py` | the plots |
| `run_correction.py` | the command line: run and simulation in parallel, outputs |
