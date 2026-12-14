# Slow muons in the time of flight (L2)

Can the time of flight between the two paddle layers measure the muons' energy? Only for slow ones. Over
the ~33 cm path a muon arrives after light by:

| Kinetic energy | Speed β | Later than light | In units of the resolution (300 ps) |
|---|---|---|---|
| 20 MeV | 0.54 | 930 ps | 3.1 |
| 30 MeV | 0.63 | 650 ps | 2.2 |
| 50 MeV | 0.73 | 400 ps | 1.3 |
| 100 MeV | 0.86 | 180 ps | 0.6 |
| 1 GeV | 0.995 | 5 ps | 0.02 |
| 4 GeV (typical) | 0.9997 | 0.4 ps | 0.001 |

So no energy spectrum: almost every muon is "as fast as light" within the resolution, and about half are
measured faster than light (an error, not physics; those events are kept as they are). But slow muons leave a
mark. The measurement error spreads the arrival times evenly to both sides of the fast muons' peak, while slow
muons can only arrive **late**. The late side minus the mirrored early side counts them, without knowing the
resolution in advance.

[`slow_muon_compare.py`](slow_muon_compare.py) compares that count with Geant4 simulations of the setup, passed
through the same selection and blurred with the measured resolution. It is a level-2 (L2) analysis
([`../../ANALYSIS.md`](../../ANALYSIS.md), boxes 2f–2g): it needs the runs' L1 results and fits their tracks as
L2 muons does ([`../../common/tracking.py`](../../common/tracking.py)).

```bash
# 1. the simulation, in the simulation's build directory (SJTU_TOFmeter-work); model expacs or guan, concrete in cm
sh scripts/slow_muon_tof.sh expacs 0 10 500000
# 2. the comparison, on a run with L1 results (results in runNNNNN/L2/slow_muons)
cd SJTU_TOFmeter/DAQ_YY/L2/slow_muons
python3 slow_muon_compare.py /data/data/jiancheng/DAQ_yy_data/raw/run00073
# or several runs as one data set (each centred on its own pairs; results in combined/runAAAAA-BBBBB/L2/slow_muons)
python3 slow_muon_compare.py --multi 73-76
```

## Method

**Data** (the L1 results, only read):
- two-layer setups only (three layers: the script stops); the clean tracks: one paddle per layer, every hit within 3σ of its paddle (track flags 0), zenith < 35°;
- dt = time of flight − s/c, as measured (no time offsets);
- centred on each paddle pair's own median, because the 81 pairs' cable delays differ by ~0.1–0.2 ns and
  their mixture need not be symmetric (`--center global`: one median for all).

**Simulation** ([`simulation/scripts/slow_muon_tof.sh`](../../../simulation/scripts/slow_muon_tof.sh)):
- sea-level cosmic muons, EXPACS or Guan spectrum, zenith < 45°;
- the setup as built in the lab: the 10 cm lead roof and walls, the frame, both TOF layers;
- no concrete by default: the building's floors are not modelled, their effect is unknown (`slow_muon_tof.sh
  MODEL 60` puts a 60 cm slab just above the lead roof; compare it with `--sim expacs_c60=FOLDER`);
- a track: one bar above 0.6 MeV (about half a muon's signal) in each layer, both crossed by the primary muon,
  zenith < 35°;
- its true delay δ = (t_middle − t_top) − s/c, from the bars' first-deposit times and energy-weighted positions.

**Blurring.** Each simulation is blurred exactly (no random sampling) with two resolution models:
- a Gaussian of the data's robust σ;
- the data's own early side within 6σ, mirrored (the measured shape, tails included).

**Comparison.**
- Each simulation is scaled to the number of data tracks, so only the share of late arrivals is compared.
- Late − early counts in windows of 1–2, 2–3, 3–4 and 4–6σ.
- One number per simulation: a = (data excess) / (simulated excess), fitted over the windows.
- The absolute track rates are compared too, the data corrected by the two-end efficiency.

## Results: run 73 (2026-11-26, 2 h)

Since 2026-12-11 the script compares with the simulations without concrete only (`expacs_c0`, `guan_c0`); the
results below were made before, with both.

Simulated (2026-11-28, 10 jobs each): EXPACS and Guan under 60 cm of concrete (30 000 and 28 553 tracks after the
selection) and without (22 949 and 22 254). Results in `run00073/slow_muons/` (all tracks) and its
`middle_mip_1.8/` (`--min-mip-middle 1.8`).

| | All clean tracks (27 015) | Middle-layer signal ≥ 1.8 MIP (1856) |
|---|---|---|
| Simulated share of slow muons (below 60 MeV at the top layer) | 0.64 % | 8.4 % |
| Data: late − early, 2–6σ | −15 ± 39 | +30 ± 14 |
| EXPACS, 60 cm concrete: expected | +67 | +55 |
| a = data / simulation (EXPACS, 60 cm) | −0.13 ± 0.43 | 0.53 ± 0.24 |
| a (Guan, 60 cm) | −0.12 ± 0.38 | 0.49 ± 0.21 |
| Track rate, data / simulation (EXPACS, 60 cm) | 0.81 | 0.99 |

- **All tracks:** no late excess where slow muons belong (2–6σ late); the simulations expect +45 to +80. The
  +223 ± 84 at 1–2σ is not slow muons (expected ≈ 0 there): it is a skew of ordinary tracks' timing, and it
  vanishes for large signals.
- **Large signals** (slow muons lose energy faster): a late excess of +30 ± 14, a 2.2σ hint, about half the
  simulated one (a ≈ 0.5 ± 0.2), stable for cuts from 1.8 to 2.6 MIP (0.53, 0.62, 0.56 ± 0.24; nested samples).
  The rate of these tracks matches the simulation (0.99), so data and simulation share the signal scale.
- **Models:** under the lead and the concrete, EXPACS and Guan predict nearly the same slow share (0.64 and
  0.68 %): the absorbers remove the low energies where the two differ (0.34× below 100 MeV in open sky). These
  data test the setup's slow-muon yield, not the spectrum model.
- **Rate:** with 60 cm of concrete the simulated flux is 19 % above the data (efficiency-corrected; 35 % without
  concrete). More concrete, muons that fire neither end, or the geometry could account for the rest.

To go beyond a 2σ hint: more data (4 times run 73 gives ~4σ if a ≈ 0.5), the bottom TOF (a path 2.2× longer
doubles every delay, for the muons that get that far), better timing, and a check of the resolution's symmetry
that does not use muons.

## Limits

- **A lopsided resolution looks like slow muons.** Small pulses timed late, for example, would give a late
  excess. The data's +223 ± 84 at 1–2σ is such an effect: slow muons would sit at 2–4σ.
- **The simulation's geometry is close, not exact:** the bars are 4.0 cm apart (real: 4.2), no concrete by
  default; in the 60 cm version it lies directly on the lead roof (the floors' real thickness is not known; the order of the absorbers hardly matters
  for the muons' energy loss), and there is no light or threshold per channel (0.6 MeV for all).
- **The zenith cut** (35°, the simulation generated up to 45°) is the same in data and simulation; only shares
  are compared, so it cancels.
