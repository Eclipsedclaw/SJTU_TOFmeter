# Muonic X-rays from the Al block in the LYSO panel (L3)

A negative muon that stops in the Al block is caught by an Al atom and falls to the atom's ground state within
~1e-13 s, sending out muonic X-rays at once (Al K-alpha 347 keV, K-beta 413 keV, L lines ~66 keV). The LYSO panel
2 cm under the block can catch them at the time of the muon. [`muonic_xray.py`](muonic_xray.py) makes the LYSO
spectrum of the candidates: the tracks into the Al block, with or without a hit in the bottom layer (since 0.8.0).

It reads only L2 muonic's results ([`../../L2/muonic`](../../L2/muonic/): `muonic.root`, which holds the stop
candidates and the tracks with a prompt LYSO event, and in its `info` the counts of all kept tracks), which carry
everything:

| Step | Rule | Made in |
|---|---|---|
| clear single track | one particle in the top and in the middle layer (one two-end hit, or two neighbouring paddles hit together), both points inside their paddles | L2 muonic (`clean`) |
| passes the Al block | the straight line through the top and middle points has a path in the block (`into`) and meets the bottom layer inside its edges (`accepted`): a muon that went on would cross the bottom layer | L2 muonic |
| bottom layer | not a cut since 0.8.0 (the user, 2026-12-15: loosen first, cut later; an unrelated bottom hit must not throw away a stopped muon): the candidates are kept with and without a bottom hit; `vetoed` (1 = no hit at all, either end, any paddle) and the hits are in the summary's event list and `stop_lyso_events.csv` | L2 muonic |
| LYSO at the same time | a LYSO event in the prompt window, t_LYSO − t_middle = board-8 offset ± 3 σ (20.7–40.7 ns for runs 102–107); since L2 muonic 0.5.0 the window's end grows for small charges (time walk: runs 200–238, 32 ns after the middle TOF for big pulses, 94 ns at 19–30 keV) | L2 muonic |
| position | the event's crystal on the flood map (row, column; its centre in the panel's own frame) from the setup's crystal ID map ([`setups/<setup>_lyso_id_map.csv`](../../setups/README.md#lyso-crystal-id-map)); crystal 0 = no crystal spot there (the panel's corners and outer rings). Without an ID map: the run's own crystal map, or that of all the runs given for a run with too few LYSO events | [`../../scripts/pqrs_area.py`](../../scripts/pqrs_area.py) |
| signal | s = P + Q + R + S as measured (ADC × ns), no crystal gain correction | pqrs_area.py |
| energy | keV scale E = k × s through 0: the Lu-176 scale of L3 lyso_energy (default since 0.9.0, the user's choice 2026-12-15), or with `--scale muon` the muon-peak scale; the calibration points and a straight line through them are shown and reported (see below) | this step |

Events with all four corners (each once, a clean pulse) go into the spectrum. Events with a corner missing or bad
have no flood-map position and a sum that is too low; they are shown apart. For the picture of where the events hit
(`stop_crystals`), every event with a charge gets X, Y from its corners' charges by pqrs_area.py's formula, a corner
without a charge counted as 0 (the user's choice, 2026-12-14): exact for four clean corners, rough for the others
(one corner: on it; two: on their edge). This needs the corners' charges from L2 muonic (`lyso_qP` .. `lyso_qS`,
muonic_select.py 0.3.2 or later).

**Energy scale.** Since 0.9.0 (the user's choice, 2026-12-15) the spectra use the Lu-176 scale of
[`../lyso_energy`](../lyso_energy/): the panel's own Lu-176 spectrum fitted with Geant4's Lu-176 decays at
150–1000 keV (nearest the X-ray range), a line through 0, one k for all crystals (no crystal gains); its
`lyso_calibration.json` of the same runs together (the L3 folder beside this one), else the mean of the runs' own.
`--scale muon` (or no Lu-176 scale) uses the muon-peak scale of 0.4.0–0.8.1 instead: a line through 0 and the muon
peak. Without either the spectra stay in ADC × ns and say why. Axes of s are in ADC × ns with ×10³ at the axis' end,
k is written as (… ± …) × 10⁻³ keV per ADC × ns (no "1000 ADC × ns" unit, the user's choice, 2026-12-14).

**The muon peak.** Straight through-going muons: a clear track in the top and the middle layer whose line crosses
the panel, one particle in the bottom layer within 3 σ of that line (in x and y; the line's error there is ~7 cm
across the bottom paddles and ~12 cm along them, from the paddles' timing, so only bottom hits far off the line go),
and a prompt LYSO event with four clean corners. A Landau × Gauss fit (`muon_common.langaus_fit`: unbinned
likelihood, 0.5 to 2 × the most frequent s, where saturated corners do not yet thin the tail) gives their most
probable s (`plots/lyso_mip_fit`; the Landau's most probable value, not the top of the fitted curve). Its energy is
measured (since 0.9.0, the user's choice 2026-12-15; until 0.8.1 Geant4's): the user's 6 mm LYSO block (Sun 2026,
JINST 21 P11038, table 2, CH0) has its muon peak at 4862.4 keV for cosmic muons crossing at their own angles, like
ours (the paper's track correction changed it by only +1.2 %, from 4802.6 keV); half of it, 2431.2 keV, for the
panel's 3 mm crystals, with no other factor (0.9.1; 0.9.0 also multiplied it by a Geant4 path factor, 1.057). The
energy's error is half the paper's σ = 262.4 keV (131.2 keV): that σ is the width of the paper's muon peak, not the
error of its position, so the error is generous; it also covers the thickness conversion (the most probable loss
grows a little faster than the thickness: the Landau formula gives 0.48 instead of 1/2). Geant4's value for the same
muons is shown for comparison (summary, `lyso_mip_fit`, `energy_calibration`): [`lyso_mip_sim.py`](lyso_mip_sim.py)
fits the muons that [`../../../simulation/scripts/lyso_mip_sim.sh`](../../../simulation/scripts/lyso_mip_sim.sh)
sends through the setup and writes `setups/simulation/<setup>_lyso_mip.toml` (three_layer_2026-12-10: 2592 keV, 4896
simulated muons, 2.2 h).

**Calibration points and the line (0.9.0).** [`energy_points.py`](energy_points.py) (imported here, not run by
itself) draws `plots/energy_calibration`: each point is a measured s and the energy E it stands for, both with errors.

- Muon peak: s from `lyso_mip_fit`, E as above.
- Lu-176 shoulder and peak: the two humps of the central 8 × 8 crystals' own Lu-176 spectrum (their four corners turn
  on below ~290 keV at 100 ADC, under the humps; farther out the turn-on cuts into the shoulder), summed from each
  run's `LYSO/pqrs/partial_events.npz` over the runs of lyso_energy's calibration at its usual threshold. s: the
  centres of two Gaussians fitted to the measured spectrum (started at 430 and 640 keV on the Lu-176 scale). E: the
  centres of the same fit to Geant4's Lu-176 decays in the inner 12 × 12 crystals made to look like the data (each
  decay used 50 times with lyso_energy's resolution, a random central crystal's gain and its four-corner turn-on), in
  the same windows carried over through the straight line between the two points, repeated until both move by less
  than 1 keV (`plots/lu176_humps`). E's error: Geant4's statistics (20 resamples of the decays) and the largest shift
  with another fit window, the turn-on × 0.8 or × 1.25, the resolution × 0.9 or × 1.1, or the central 6 × 6 crystals.
- Sources: the lines of `setups/<setup>_lyso_sources.csv` when it exists (columns
  `source,line_kev,line_err_kev,s,s_err,runs,note`; `energy_points.SOURCES_FORMAT`), e.g. Am-241 or Na-22 runs.
  three_layer_2026-12-10 (2026-12-15): Am-241, 59.54 keV at s = 35,200 ± 1,300 (runs 187 − 186; how it was
  measured is in the file's comments).

A straight line E = a + b × s is fitted through all points with the errors of both axes (each point weighted with
1/(σ_E² + b² σ_s²), repeated until b settles); the plot and the summary give a, b, χ²/ndf and R² (weighted), and the
lower panel each point minus the line in % of the line. The plot shows this one line only (the user, 2026-12-16; the
scale the spectra use is named in its note). R² is close to 1 for nearly any line over 0.06–2.4 MeV, so
χ²/ndf and the residuals say more. The spectra keep the Lu-176 scale; `stop_lyso_events.csv` has `energy_kev_line`
(E from the line) beside `energy_kev`. The method was checked on synthetic runs with known lines (E = 1.8913e-3 × s,
−45 + 2.03e-3 × s, −130 + 2.27e-3 × s): all three recovered within 0.6 σ, and the line fit's pulls were unit
Gaussians.

```bash
cd SJTU_TOFmeter/DAQ_YY
python3 scripts/pqrs_area.py 102-107                          # LYSO events and their crystals
python3 L2/muonic/muonic_select.py --multi 102-107            # stop selection, LYSO matching
python3 L3/muonic_xray/muonic_xray.py --multi 102-107         # -> combined/run00102-00107/L3/muonic_xray
python3 L3/muonic_xray/muonic_xray.py --multi 102-107 --scale muon   # the spectra on the muon-peak scale instead
python3 L3/muonic_xray/muonic_xray.py --multi 102-107 --sim /data/data/jiancheng/SJTU_TOFmeter-work/output/lyso/analysis/al_60d_newskim   # another simulation (or --sim none)
python3 L3/muonic_xray/muonic_xray.py /data/data/jiancheng/DAQ_yy_data/combined/run_LYSO/L2/muonic --runs 200-   # only runs 200 and later (0.15.0)
```

One run from its raw data through every step (L0, L1, LYSO, L2 muonic, this L3, then L2 muons), one after the other:
`sh scripts/single_run_analysis.sh /data/data/jiancheng/DAQ_yy_data/raw/run00110` (options at the top of the script).
Several runs together, making only what is missing: `sh scripts/combine_run_analysis.sh 109-118`.
The Lu-176 scale itself (each crystal's Lu-176 spectrum fitted with Geant4's decays) and the same stop candidates on it: [`../lyso_energy`](../lyso_energy/).

Outputs: `muonic_xray_summary.txt` (the selection step by step, the LYSO's live share, the chance expectation,
the keV scale, every stop candidate with a prompt LYSO event and its E), `stop_lyso_events.csv` (the same events, all
columns, `energy_kev`) and one plot per file in `plots/`: `lyso_mip_fit` (s of the straight through-going muons with
the fit), `energy_calibration` (the calibration points with their error bars and the straight line through them,
since 0.9.0), `lu176_humps` (the central crystals' measured Lu-176 spectrum and Geant4's made to look like the data,
with the two Gaussians that give the Lu-176 points), `lyso_sum_spectrum` (the panel's own
spectrum of every complete event, mostly Lu-176, in keV: pqrs_area.py's `sum_spectrum` added up run after run from
each run's `LYSO/pqrs/partial_events.npz`, only its sum spectra read; since 0.7.0 with two Gaussians fitted together
to its two Lu-176 humps, the shoulder and the peak, their centres marked and in the summary, ± statistical and the
effect of the fit range and the smoothing; and Lu-176's onsets 290, 395 and 597 keV dotted, placed with the Lu-176 scale, with a 307 keV
bracket — see below) — these only with the keV scale — and the spectra in keV `stop_spectrum` (four corners),
`stop_spectrum_xray` (every prompt event with a charge, four corners or not, as a black line, the four-corner ones as
a blue line, at 20–500 keV in 5 keV bins, the range of the simulation's spectra, with the muonic Al
lines marked at their measured energies Lα 66.1, Lβ 89.2, Kα 346.8 and Kβ 412.9 keV; only with the keV scale),
`stop_spectrum_xray_four` (since 0.14.0, with the simulation's corner model: the four-corner events alone against
the simulation's events with all four corners above the threshold),
`stop_spectrum_logx` (the same on a log energy axis from 10 keV, 20 bins of equal width in log E a decade: the X-ray
range and the muon peak in one view),
`stop_crystals` (since 0.10.0: the 20 × 20 panel with the number of the candidates' four-corner prompt events in
each crystal, rows down and columns across as on the flood map; blank: no spot in the setup's ID map; the events
outside every crystal cell or without four clean corners are counted in the note).
**The simulation on `stop_spectrum_xray` (0.13.0, 2026-12-18).** In orange, what the TOFmeter simulation of the
lab setup expects in the same plot: `output/lyso/analysis/al_lab` of the work folder (`SIM_DEFAULT`; the Condor run
`--detector lyso --lab`: the block and the panel where they are, the paddles on a 4.2 cm pitch with the bottom ones
along y; nothing is drawn until that folder holds its skims, `--sim DIR` takes another, `--sim none` none). Its
skims go through the same selection, one row per event: the TOF trigger, one group of neighbouring bars in the top
and in the middle layer (one particle), the line through their points into the block and onto the bottom layer
inside its outer edges, no bottom hit (−5 to +50 ns of the middle TOF), the LYSO energy within half the prompt window
of the middle TOF with every pixel added (as the four corners) and smeared on to the data's resolution (L3
lyso_energy's σ/E at 662 keV); its own Lu-176 is left out (the chance expectation stands for it). Each band (muons
below and above 1 GeV) is scaled to the runs' TOF data (every run's first to last kept track) × the LYSO's live
share. Until 0.14.0: solid orange, every simulated event that passes the selection (Al X-rays and all the rest:
Compton electrons, shower particles, ...); dashed, the part of it with a muonic X-ray of the block (the signal).
Since 0.15.0 only the signal is drawn, with the data's own TOF selection (see below).

**The panel's corners in the simulation (0.14.0, 2026-12-19).** Until 0.13.0 the simulated panel was ideal (every
event recorded with all its pixels). Since 0.14.0 the orange lines show the events as the real panel records them:
each pixel's light is shared over its crystal's four corners with the charge shares measured in the data (the median
shares of each crystal's four-corner prompt events in L2; crystals with fewer than 10 such events get their
neighbours' mean), counted as photoelectrons (0.63 per keV, from the data's σ/E of 4.89 % at 662 keV) and turned into
charges with L3 lyso_energy's k and crystal factors (`crystals.csv`); a corner's height is its charge / τ (τ =
163 ns, charge / height of big pulses), at least the crystal's weakest height share × s. A corner fires when its
height reaches its run's threshold (the runs' `.conf`; runs 102–238: 90 ADC for 70 % of the expectation, 100 ADC for
28 %). `stop_spectrum_xray` counts the events with any corner fired, the energy k × the fired corners (compare with
the black line); the new `stop_spectrum_xray_four` those with all four corners fired (compare with the blue line).
The simulated pixels are placed on the crystals with rows along +y and columns along −x: the muons through the panel
pass a median 3.3 cm from their crystal's centre that way, 5.2 cm with the best other orientation (the summary
repeats this check).

Runs 102–238 (2.46 days of TOF data × 23.3 % live; candidates without a bottom hit, events at 20–500 keV):

| | simulation al_lab | data |
|---|---|---|
| any corner (black line) | 303.6 (16.4 with an Al X-ray) | 38 |
| four corners (blue line) | 30.1 (2.2 with an Al X-ray) | 7 |
| ideal panel | 333.0 (19.4 with an Al X-ray) | — |
| late LYSO events (32.5–80 ns, see below) | — | 356 (4.0 by chance) |

The thresholds alone remove only 9 % of the events with any corner (ideal 333.0 → 303.6) and decide where the
four-corner events start (none expected below ~120 keV, none seen); above 500 keV the four-corner numbers agree
(21.8 expected, 21 seen), below they do not (30.1 against 7), and the black line is 8 times below the orange one.
The missing low-energy events come late. A small pulse crosses the threshold later (time walk), so its LYSO event
falls after the prompt window (11.7–32.5 ns after the middle TOF): 356 candidates without a bottom hit have no
prompt LYSO event but a first LYSO event at 20–500 keV 32.5–80 ns after the middle TOF (4.0 expected by chance),
against 38 inside the window. At 200–500 keV only 28 of ~119 events (24 %) are inside the window, which also
explains the four-corner shortfall (24 % of 26.9 expected there = 6.3; 7 seen). Counted together (390) the data
are 1.3 times the simulation (303.6). The summary's table per energy range lists them (late, chance, sum) beside
the simulation. They are not in the spectra: that needs a prompt window that follows the walk (L2 muonic; done in
L2 muonic 0.5.0, see below). Two
normalisation effects are not modelled: the live share (23.3 %) also contains the tracks that miss the panel's core
by their errors, which makes the orange lines ~1.35 times too low; and the simulation has ~1.6 times the data's muon
rate (305 top + middle tracks a minute in the data, 493 in the simulation), which makes them too high. Together
the orange lines are probably ~1.2 times too high, so the data would be ~1.5 times the simulation.

The earlier preview (0.13.0 with the al_60d geometry, `al_60d_newskim`, runs 102–216): 155.5 events expected at
20–500 keV against 27 measured.

**Signal only, the data's selection, runs from 200 (0.15.0, 2026-12-19).** The user's choices: the orange line
shows only the muonic X-ray signal (the data's TOF trigger and cuts already suppress the background), the simulation
passes exactly the data's selection, and the comparison uses the runs with the right data, run 200 and later.

- Orange = the simulated events with a muonic X-ray of the block (src bit 1) alone. Every other selected simulated
  event stays in the summary (`Simulation ... not drawn`), with a breakdown by source and by where the muon ended.
- `--runs 200-` (also `A-B`, `-B`, `A`): only those runs of the L2 results. Their counts, live share, LYSO rate and
  chance come from L2's counts per run (muonic_select.py 0.5.0), so the simulation's scale (TOF data time × live
  share) and its threshold mix follow the runs chosen.
- The data's selection on the simulation: the skims' new tree `bars` (muonic_xray_stack_skim.C, 2026-12-19: each
  bar's true energy, first time and position, for the events near a middle TOF) goes through L0/L1/L2's rules in
  `tof_select()`: each end's height (the paddle's muon peak in the data × E / E_MPV × exp(±u / λ)) against its
  threshold (0.904 × the channel's raw threshold with a turn-on of 0.064: run 200's clean pulses turn on at
  452 ± 32 counts for 500), A–B pairs, the 30 ns event window, u smeared with each paddle's measured position error,
  `outside`, the neighbour groups and layer points (L2 muonic_select.py's own code, imported), `clean`, `accepted`,
  `into`, no bottom hit. Each paddle's muon peak, attenuation length, position error and thresholds come from the
  runs' calibrations; the simulation's muon peak, E_MPV = 1.09 MeV, from the skims' `muonBarE` (the largest bar per
  layer crossed by the muon). Every paddle is kept (the simulation is the ideal detector, the user 2026-12-12).
- Live share: L2 muonic 0.5.1 counts it for the muons that really cross the panel: the through-going tracks (a
  bottom hit) with a prompt LYSO event, divided by the sum of each line's chance to cross the panel (its errors at
  the panel: 1.8 cm in x, 4.4 cm in y). Runs 200–238: 95.3 %, against 67.5 % for the lines through the panel's core.
  The missing third was lines that miss the panel, not dead time (board 8 busy 0–0.6 %). The simulation is scaled
  with 95.3 %.

Runs 200–238 (0.752 days of TOF data; candidates without a bottom hit, prompt LYSO event, the walk window of L2
muonic 0.5.0; any corner = the black line):

| keV | simulated muonic X-rays (orange) | all simulated events (not drawn) | data (black line) |
|---|---|---|---|
| 20–100 | 8.6 | 137.9 | 130 |
| 100–200 | 4.9 | 118.1 | 96 |
| 200–300 | 2.3 | 63.6 | 46 |
| 300–400 | 3.1 | 39.4 | 26 |
| 400–500 | 1.0 | 26.4 | 25 |
| 20–500 | 19.8 | 385.4 | 323 |

Four corners (blue line) at 20–500 keV: 2.5 simulated X-ray events, 21 in the data. The data agree with all the
simulated events (323 against 385, 0.84; 0.66–0.95 per range), not with the X-rays alone: the muonic X-rays are ~5 % of
what passes the selection. In the simulation's truth the rest (364 events) are tracks the TOF sees through the top
and the middle layer into the block that never reach the bottom layer: in a check of 10,074 such simulated events
the primary muon crossed the top layer in 70 %, the middle layer in 53 % and the bottom layer in 3 % (too little
energy there to trigger), and it ended far outside the setup, so most hits are most likely other particles of the
same shower (e.g. from the lead roof); not a fault of the model. A
stricter bottom cut does not separate them: with `bottom_sigma` 0, 1 and 2 the data stay 0.76–0.79 of the simulation
(ideal panel)
and the signal's share grows only to 8 and 11 %. So the orange line sits far below the black one, as expected; to
see the X-rays the next cuts are on the muon's slowness (heavy, late: corner_select.py). The old simple selection
gives 24.2 X-ray events with the ideal panel, the matched one 23.4. Not modelled: a bar's energy is summed over all
times (a late deposit in an early bar counts), the photoelectron statistics of each end (the position error is),
and the simulation's x and y are taken as the data's (the bar centres match). corner_select.py's simulation still
uses the simple selection.

Dropped in 0.10.0 (the user, 2026-12-16; old files are deleted when the script runs): `lyso_sum_spectrum_full`
(= `LYSO/pqrs/sum_spectrum_full` in keV), `stop_spectrum_missing_corners` and `stop_spectrum_all` (the black lines
of `stop_spectrum_xray` and `stop_spectrum_logx`; why events lack corners is listed in the summary).

First result (runs 102–107, 42 min, 2026-12-11): 487 stop candidates, 7 with a prompt LYSO event (0.012 expected
by chance), 1 with all four corners: run 105 event 18338, s = 1,287,853 ADC × ns in crystal 400 (the P corner). The
line crosses the panel and the signal is muon-sized (muons that went through the panel: median 1,186,073), so it is
most likely a muon that went on through the block and the panel and that the bottom layer missed. Of the 6 others, 4
are muon-sized too, 1 is 312,573 ADC × ns (corners Q and R only), 2 have no charge. No muonic X-ray yet: the LYSO
was live for only 5.4 % of the muons crossing it (board 8 busy 85–99 %), and only 0–21 % of its events have all
four corners (run 102: 36 of 190,000; runs 103 and 105: 6 %; run 107: 21 %).

**Corner selection (corner_select.py, since 0.11.0, 2026-12-16).** As the simulation's
`analysis/muonic_xray_target_select.C` does (its plot `corner_after`, in output/lyso/analysis/al_60d), the muonic
X-ray events are chosen by hand: [`corner_select.py`](corner_select.py) draws ten variables of the candidates over the
block (L2 muonic's set 2: accepted tracks within the block's area + 10 cm, with a prompt LYSO event) in pairs and
alone, `corner/plots/corner`: the track at the block, the zenith angle, the top- and middle-layer signals (× the
paddle's muon peak), 1/β, the LYSO energy, LYSO time − track time, the bottom-layer hits, the delayed LYSO event and
four clean corners, with the simulation's signal (its events with a muonic X-ray of the target; the lab setup's
run al_lab when it is there, else al_60d) in orange. It
applies the cuts of [`setups/<setup>_muonic.cuts`](../../setups/README.md#muonic-x-ray-cuts) (written with every cut
open; edit it) and makes `corner/plots/cutflow` (tracks left after each cut, with the Al X-ray events expected from
the simulation and the chance LYSO events expected), `spectrum_before` and `spectrum_after` (20–500 keV, the Al lines
marked), `corner_events.csv` and `corner_select_summary.txt`. muonic_xray.py runs it at its end (combine step 7,
single-run step 5); alone: `python3 corner_select.py <L2 muonic folder>` (half a minute).

What it shows for runs 102–195 (87 runs, 39.3 h of TOF data, 2026-12-16): 2,710 tracks, and expected among them 3.7
Al X-ray events (the simulation's 58.5 a day with its LYSO always recording × 1.64 days × the LYSO's live share for
muons, 3.9 %) and 3.0 chance LYSO events (1,030 recorded a second × the 22.7 ns prompt window × the 129,968 tracks into
the block). The TOF does take the Lu-176 away (the panel recorded about 1.5 × 10⁸ events in these runs), but too
little signal is left: with cuts like the simulation's (a trial, not in the cuts file: track ≤ 9 cm, no bottom hit,
top and middle ≥ 1.4 × the muon peak, 1/β ≥ 1.2) 2 tracks remain, both muon-sized in the LYSO (2.7 and 3.6 MeV),
none at 20–500 keV, where 3.0 Al X-ray events and 0.018 chance events are expected. The limit is the LYSO's live
time: it recorded only 3.9 % of the muons that crossed it.

**Lu-176 in the panel spectrum (0.7.0).** A Lu-176 decay sends out an electron (0–596 keV, shared with a neutrino)
and then three gammas, 307, 202 and 88 keV. The four corners add up the light of every crystal, so the panel sees the
electron plus the gammas that stay in it, never a gamma alone: there is no 307 keV peak. The sum starts at 290 keV
when the 307 keV gamma escapes (88 + 202 keV kept), at 395 keV when the 202 keV one escapes (88 + 307) and at 597 keV
when all three stay; the electron adds on top, so each onset is a step up, and 597 − 290 = 307 keV is where the 307 keV
gamma shows. In the Geant4 simulation of the panel (100,000 decays) the panel sum has two humps, near 430 and 630 keV.
A fit of the simulated shape to `lyso_sum_spectrum` itself does not work (χ²/ndf ≈ 10³, even with an offset): that
spectrum puts 400 crystals with different gains on one scale and the four-corner thresholds cut the shoulder, so L3
lyso_energy fits each crystal on its own (its `lu176_fit` carries the same onsets). The two Gaussians give where the
humps are on the spectra's scale (the Lu-176 scale since 0.9.0); they overlap, so their centres are not the tops you see. Since 0.7.1 each
Gaussian starts where the smoothed spectrum (Savitzky-Golay, cubic, over 100 keV) bends down most, the top and the
shoulder (the deepest dip of the second derivative that a stretch bending up parts from the top), and its centre stays
within half their distance d of that place; the fit runs from the shoulder − 0.6 d to the peak + 0.6 d, again with
0.4 d and 0.8 d and with 70 and 140 keV smoothing for the systematic. In 0.7.0 the fit range was 'above half the top':
on runs 102-161 that starts right at the shoulder, and above 60 % of the top the two Gaussians swapped roles (a broad
one under a narrow peak), which moved the shoulder by 215 keV.

**No bottom-hit cut (0.8.0, 2026-12-15).** The user loosens the selection first and cuts later: the candidates are
every accepted track into the Al block, with or without a hit in the bottom layer (until 0.7.1 only those without
one). The summary counts both, and the event list (`Bh`) and `stop_lyso_events.csv` (`vetoed`, `bottom_hits`,
`n_ab_bottom`, `n_one_bottom`) carry the bottom hits for the cuts. File and plot names stay. L3 lyso_energy takes the
same candidates (it imports `numbers()`).
