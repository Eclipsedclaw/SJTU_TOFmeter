# The LYSO panel's keV scale from its own Lu-176 (L3)

LYSO contains lutetium, and 2.6 % of natural lutetium is radioactive Lu-176. Every crystal of the panel is
therefore its own calibration source. A decay sends out an electron (0–593 keV) and then gammas of 307, 202 and
88 keV; the 3 mm panel sees the electron plus whatever part of the gammas stays in it. The four-corner sum
s = P + Q + R + S is therefore a broad hump whose shape comes from the simulation (TOFmeter `lyso20_concept`:
100,000 Lu-176 decays in the panel as built, 20 × 20 crystals of 6.25 × 6.25 × 3 mm).
[`lyso_energy.py`](lyso_energy.py) does three things:

1. It makes the LYSO spectrum with no selection.
2. It finds the keV per ADC × ns by fitting that simulated shape, per crystal and for the whole panel.
3. It gives the stop candidates' LYSO events in keV.

The energy is E = k × f × s: linear, through zero.

| Step | Rule | Why |
|---|---|---|
| 0 per run (0.3.0) | each run's four-corner events are counted once into small histograms kept with the run (`runNNNNN/L3/lyso_energy/partial_hist.npz`, ~0.1 MB): s per crystal in bins of 1000 ADC × ns (~1.9 keV), and per crystal s / threshold against the weakest corner's share. Made again only when the run's `lyso_events.root`, its threshold or the histogram format change; **never for a reduced run** (`runNNNNN/reduction.json`, [`../../scripts/reduce_run.py`](../../scripts/reduce_run.py)), whose `lyso_events.root` keeps only the LYSO events near TOF events | the runs' histograms are added one run at a time, so memory no longer grows with the runs: 99 runs need 1.2 GiB instead of 16 GiB (0.2.1 held every event) |
| 1 spectrum | every LYSO event with all four corners (pqrs_area.py's complete events), nothing else selected | only four-corner events have a full sum and a crystal |
| 2 windows | per crystal, the weakest corner's median share of s (pulse height / s, from events far above threshold) gives the turn-on = threshold / share. The **window** runs from 2 × the turn-on (at least 150 keV) up to 1000 keV | an event keeps four corners only when its weakest corner passes its threshold. At 100 ADC this happens from ~260 keV in the centre, but only from ~1000 keV in the outermost ring, above the hump |
| 3 crystal factors | each crystal's own scale k_c comes from fitting its window with the simulated spectrum of its **ring** of the panel, smeared with the resolution. f = k_c / k_ref, where k_ref is the median k_c of the inner 12 × 12 crystals, so f = 1 is a typical inner crystal. Crystals with fewer than 200 events in their window take their ring's median factor | crystals collect light differently. Edge crystals also lose more gammas: the simulated median is 501 keV in the outermost ring and 547 keV in the inner 12 × 12, so each ring is compared with its own spectrum (rings do not depend on how the flood map is turned) |
| 4 one scale | one fit on all crystals' windows at once gives k and the resolution sigma(E) = a √(662 keV × E). The systematic error is how much k moves with the margin (1.5, 3), the upper end (900, 1100 keV), one spectrum for all rings, or sigma/E constant; these shifts are added in quadrature | |
| 5 stop candidates | L2 muonic's stop candidates, selected exactly as in [`../muonic_xray`](../muonic_xray/) (imported from it). Four-corner events get E = k × f × s. Events with a corner missing get k × (the sum of the corners present), with no crystal (f = 1): a lower limit | |

The run-to-run check fits each run alone, every run in the windows of the highest threshold present. This matters
because a window that starts above the hump moves k by itself (about −2 % at twice the threshold).

**Fits (0.3.0):** binned likelihood on the summed histograms. Each window (one per crystal and threshold) compares
its events per s bin with the smeared simulated spectrum integrated over the bin, normalised inside the window.
Windows start and end on the nearest bin edge, at most ~1 keV from 0.2.1's event-by-event windows. The systematic
refits use all events (0.2.1 used a random 400,000). The smeared spectrum's cumulative curve is a cubic spline
through its 2-keV points, so the likelihood is smooth in k and the errors from its curvature do not depend on the
step. With straight lines between the points they did: 0.2.1's run-by-run errors were ~1.8 times too small
(0.20 % instead of 0.35 % for a 30-min run at 100 ADC).

```bash
cd SJTU_TOFmeter/DAQ_YY
python3 L3/lyso_energy/lyso_energy.py --multi 102-107 109-114    # -> combined/run00102-00114_12runs/L3/lyso_energy
python3 L3/lyso_energy/lyso_energy.py /data/data/jiancheng/DAQ_yy_data/raw/run00113   # -> run00113/L3/lyso_energy
python3 L3/lyso_energy/lyso_energy.py --multi 102-107 --partials-only   # step 0 only: the runs' histograms
```

`--multi 102-114` gives the same result: a run without data (run 108, an empty `.dat`) is left out, as in
`scripts/combine_run_analysis.sh`.

**Options**

| Option | Default | What it sets |
|---|---|---|
| `--margin` | 2 | where each window starts, in units of the turn-on |
| `--e-range` | 150 1000 | the windows' lowest start and their upper end, keV |
| `--min-events` | 200 | events a crystal needs in its window for its own factor |
| `--sim` | `lyso20_concept` run | the Lu-176 decays |
| `--muonic` | the same runs' L2 muonic | another L2 muonic folder |
| `--out` | see below | the output folder |
| `--partials-only` | off | make the runs' histograms (step 0) where missing or out of date, then stop |
| `--remake` | off | make the runs' histograms again (never a reduced run's) |

**Needs**

- each run's `LYSO/pqrs/lyso_events.root` ([`../../scripts/pqrs_area.py`](../../scripts/pqrs_area.py) 1.1.0 or
  later) and its `.conf` (the thresholds), or, for a reduced run, its histograms made before the reduction;
- for step 5, the L2 muonic results of the same runs. Without them, steps 1–4 still run.

Time and memory on one core: 1:16 and 0.85 GiB for one 30-min run; 2:15 and 1.4 GiB for 12 runs (0.2.1).
0.3.0, 99 runs (102–207, 375 million LYSO events): the histograms 6:10 once (1.3 GiB, the biggest run), then
every fit 1:00 and 1.2 GiB. The result agrees with 0.2.1: k +0.03 %, sigma/E 4.87 → 4.89 %, crystal factors
within their errors (median difference 0.5 %).

**Outputs** (in `runNNNNN/L3/lyso_energy` or `combined/runAAAAA-BBBBB/L3/lyso_energy`):

- `lyso_energy_summary.txt`: the steps, the runs, the scale, and every stop candidate in keV.
- `lyso_calibration.json`: k, its errors, the resolution and the 400 crystal factors, with the formula, and the
  crystal map the runs' crystal numbers come from (`crystal_map`; 0.1.1: a warning when the runs used different
  maps, since crystal N is then not the same crystal in every run).
- `crystals.csv`: per crystal, its share, window, k_c and factor, and how the factor was found.
- `stop_candidates_kev.csv`: the stop candidates' prompt LYSO events in keV (their spectra: L3 muonic_xray's
  `stop_spectrum*` plots, which the combine keeps up to date).
- `plots/`, one plot per file:
  - `crystal_window`: where each crystal's window starts, in keV;
  - `crystal_factors`: the factors f, with the crystals that are not measured left blank;
  - `lu176_fit`: the events in the windows against the fitted simulation, and their ratio; since 0.2.0 Lu-176's
    onsets dotted (290 keV: the 307 keV gamma escaped; 395 keV: the 202 keV one escaped; 597 keV: all three kept;
    the electron adds on top, so each is a step up) and a bracket 597 − 290 = 307 keV, the 307 keV gamma (the panel
    adds up every crystal, so no gamma shows as a peak of its own; ../muonic_xray/README.md).
  - Dropped in 0.2.1 (the user, 2026-12-16: duplicated plots; old files are deleted when the script runs):
    `lyso_spectrum_raw` (= `LYSO/pqrs/sum_spectrum_full`), `lyso_spectrum_kev` (≈ the same in keV; L3 muonic_xray's
    `lyso_sum_spectrum` shows its central part, there without crystal factors) and `stop_spectrum_kev`,
    `stop_spectrum_missing_corners_kev`, `stop_spectrum_all_kev` (= muonic_xray's `stop_spectrum` and the black lines
    of its `stop_spectrum_xray` and `stop_spectrum_logx`).

**First result** (2026-12-11, runs 102–107 and 109–114, 12 runs, 3.7 h of LYSO data)

- **Events:** 2,123,312 of the 10,843,412 LYSO events have all four corners (19.6 %; 24.5 % at 100 ADC, 6 % at
  200 ADC).
- **Scale:** k = 2.162e-3 keV per ADC × ns ± 1.1 % for a typical inner crystal, i.e. 1 keV = 463 ADC × ns.
- **Resolution:** sigma/E = 5.2 % at 662 keV; that is sigma = 25 keV at Al K-alpha, 346.8 keV.
- **Fit quality:** the simulated shape matches the data within a few % per 10-keV bin from 280 to 1000 keV,
  shoulder near 450 keV and peak above 600 keV included (chi2/ndf 655/72 with 1.07 million events).
- **Crystal factors:** 325 of 400 crystals have their own factor (10–90 %: 0.88–1.05). 64 of the 76 outermost
  crystals take their ring's median, because at 100 ADC their window starts above the hump.
- **Runs:** runs 109–114 agree with each other within 1 %. Runs 103 and 105 (200 ADC, Dec 10) come out 1.3 % and
  2.8 % lower.
- **Stop candidates:** 2637, of which 20 have a prompt LYSO event and 10 of those have all four corners. All 10 are
  1.8–3.5 MeV, muon-sized: the muons that went through the panel have a median of 2.6 MeV. None lies within 2 sigma
  of Al K-alpha (297–397 keV), where Lu-176 by chance would give 0.0006.

**Limits**

- **Range of the check:** the scale is checked only from ~280 to 1000 keV. Muon-sized energies rely on the panel
  staying linear (the SiPMs may saturate).
- **The simulated shape:** k rests on the simulated shape, i.e. Geant4's Lu-176 electron spectrum and the panel's
  geometry. The 1.1 % systematic error does not cover a wrong shape.
- **The outermost ring:** most of its factors are not measured. A lower LYSO threshold (50 ADC halves the window
  start) would measure them.
- **Why this is in L3:** [`../README.md`](../README.md) keeps detector constants out of L3. This analysis measures
  one, and it sits in L3 by choice (2026-12-11), next to the stop candidates it is applied to.
