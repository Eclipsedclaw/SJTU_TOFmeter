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
| LYSO at the same time | a LYSO event in the prompt window, t_LYSO − t_middle = board-8 offset ± 3 σ (20.7–40.7 ns for runs 102–107) | L2 muonic |
| position | the event's crystal on the flood map (row, column; its centre in the panel's own frame) from the setup's crystal ID map ([`setups/<setup>_lyso_id_map.csv`](../../setups/README.md#lyso-crystal-id-map)); crystal 0 = no crystal spot there (the panel's corners and outer rings). Without an ID map: the run's own crystal map, or that of all the runs given for a run with too few LYSO events | [`../../scripts/pqrs_area.py`](../../scripts/pqrs_area.py) |
| signal | s = P + Q + R + S as measured (ADC × ns), no crystal gain correction | pqrs_area.py |
| energy | preliminary keV scale E = k × s: a line through 0 and the muon peak (the user's choice, 2026-12-14; see below) | this step |

Events with all four corners (each once, a clean pulse) go into the spectrum. Events with a corner missing or bad
have no flood-map position and a sum that is too low; they are shown apart. For the picture of where the events hit
(`stop_crystals`), every event with a charge gets X, Y from its corners' charges by pqrs_area.py's formula, a corner
without a charge counted as 0 (the user's choice, 2026-12-14): exact for four clean corners, rough for the others
(one corner: on it; two: on their edge). This needs the corners' charges from L2 muonic (`lyso_qP` .. `lyso_qS`,
muonic_select.py 0.3.2 or later).

**Energy scale (preliminary).** The muon peak sets it: straight through-going muons, a clear track in the top and
the middle layer whose line crosses the panel, one particle in the bottom layer within 3 σ of that line (in x and y;
the line's error there is ~7 cm across the bottom paddles and ~12 cm along them, from the paddles' timing, so only
bottom hits far off the line go), and a prompt LYSO event with four clean corners. A Landau × Gauss fit
(`muon_common.langaus_fit`: unbinned likelihood, 0.5 to 2 × the most frequent s, where saturated corners do not yet
thin the tail) gives their most probable s (`plots/lyso_mip_fit`). k sets it to the most probable energy of the same
muons in Geant4: [`lyso_mip_sim.py`](lyso_mip_sim.py) fits the same way the muons that
[`../../../simulation/scripts/lyso_mip_sim.sh`](../../../simulation/scripts/lyso_mip_sim.sh) sends through the
setup and writes `setups/simulation/<setup>_lyso_mip.toml` (three_layer_2026-12-10: 2.592 ± 0.007 MeV from 4896
simulated muons, 2.2 h). One k for all crystals (no crystal gains), no Lu-176; without that file, or with fewer than
20 straight through-going muons, the spectra stay in ADC × ns and say why. The Landau's most probable value is
compared (not the top of the fitted curve), so the different resolutions of data and simulation drop out.
`plots/energy_calibration` draws the line (E against s, with its ±1 σ band) and, for comparison only, the Lu-176 scale
of [`../lyso_energy`](../lyso_energy/): its `lyso_calibration.json` of the same runs together (the L3 folder beside
this one), else the mean of the runs' own; dashed over the 150–1000 keV it was fitted on, dotted beyond. Axes of s are
in ADC × ns with ×10³ at the axis' end, k is written as (… ± …) × 10⁻³ keV per ADC × ns (no "1000 ADC × ns" unit,
the user's choice, 2026-12-14).

```bash
cd SJTU_TOFmeter/DAQ_YY
python3 scripts/pqrs_area.py 102-107                          # LYSO events and their crystals
python3 L2/muonic/muonic_select.py --multi 102-107            # stop selection, LYSO matching
python3 L3/muonic_xray/muonic_xray.py --multi 102-107         # -> combined/run00102-00107/L3/muonic_xray
```

One run from its raw data through every step (L0, L1, LYSO, L2 muonic, this L3, then L2 muons), one after the other:
`sh scripts/single_run_analysis.sh /data/data/jiancheng/DAQ_yy_data/raw/run00110` (options at the top of the script).
Several runs together, making only what is missing: `sh scripts/combine_run_analysis.sh 109-118`.
The same stop candidates in keV with the panel's own Lu-176 as the energy scale (a check of the muon-peak scale here): [`../lyso_energy`](../lyso_energy/).

Outputs: `muonic_xray_summary.txt` (the selection step by step, the LYSO's live share, the chance expectation,
the keV scale, every stop candidate with a prompt LYSO event and its E), `stop_lyso_events.csv` (the same events, all
columns, `energy_kev`) and one plot per file in `plots/`: `lyso_mip_fit` (s of the straight through-going muons with
the fit), `energy_calibration` (the keV scale's line with the Lu-176 scale), `lyso_sum_spectrum` (the panel's own
spectrum of every complete event, mostly Lu-176, in keV: pqrs_area.py's `sum_spectrum` added up run after run from
each run's `LYSO/pqrs/partial_events.npz`, only its sum spectra read; since 0.7.0 with two Gaussians fitted together
to its two Lu-176 humps, the shoulder and the peak, their centres marked and in the summary, ± statistical and the
effect of the fit range and the smoothing; and Lu-176's onsets 290, 395 and 597 keV dotted, placed with the Lu-176 scale, with a 307 keV
bracket — see below) and `lyso_sum_spectrum_full` (the same from 0
up, log scale) — these three only with the keV scale — and the spectra in keV `stop_spectrum` (four corners), `stop_spectrum_missing_corners`, `stop_spectrum_all`
(every prompt event with a charge, four corners or not, as a black line; the four-corner ones as a blue line),
`stop_spectrum_xray` (the same at 20–500 keV in 10 keV bins, the range of the simulation's spectra, with the muonic Al
lines marked at their measured energies Lα 66.1, Lβ 89.2, Kα 346.8 and Kβ 412.9 keV; only with the keV scale),
`stop_spectrum_logx` (the same on a log energy axis from 10 keV, 20 bins of equal width in log E a decade: the X-ray
range and the muon peak in one view),
`stop_crystals` (where
every prompt event with a charge hit the panel: X, Y of its corners' charges on the flood map's axes, X down and Y
across as in the crystal maps, a marker for each kind (four clean corners in a crystal, four clean corners outside
every crystal cell, a bad corner, three, two, one corner), on the crystal spots of the setup's ID map with their rows
and columns; each event labelled with run, event and s up to 6 events, beyond that `×n` where several coincide).

First result (runs 102–107, 42 min, 2026-12-11): 487 stop candidates, 7 with a prompt LYSO event (0.012 expected
by chance), 1 with all four corners: run 105 event 18338, s = 1,287,853 ADC × ns in crystal 400 (the P corner). The
line crosses the panel and the signal is muon-sized (muons that went through the panel: median 1,186,073), so it is
most likely a muon that went on through the block and the panel and that the bottom layer missed. Of the 6 others, 4
are muon-sized too, 1 is 312,573 ADC × ns (corners Q and R only), 2 have no charge. No muonic X-ray yet: the LYSO
was live for only 5.4 % of the muons crossing it (board 8 busy 85–99 %), and only 0–21 % of its events have all
four corners (run 102: 36 of 190,000; runs 103 and 105: 6 %; run 107: 21 %).

**Lu-176 in the panel spectrum (0.7.0).** A Lu-176 decay sends out an electron (0–596 keV, shared with a neutrino)
and then three gammas, 307, 202 and 88 keV. The four corners add up the light of every crystal, so the panel sees the
electron plus the gammas that stay in it, never a gamma alone: there is no 307 keV peak. The sum starts at 290 keV
when the 307 keV gamma escapes (88 + 202 keV kept), at 395 keV when the 202 keV one escapes (88 + 307) and at 597 keV
when all three stay; the electron adds on top, so each onset is a step up, and 597 − 290 = 307 keV is where the 307 keV
gamma shows. In the Geant4 simulation of the panel (100,000 decays) the panel sum has two humps, near 430 and 630 keV.
A fit of the simulated shape to `lyso_sum_spectrum` itself does not work (χ²/ndf ≈ 10³, even with an offset): that
spectrum puts 400 crystals with different gains on one scale and the four-corner thresholds cut the shoulder, so L3
lyso_energy fits each crystal on its own (its `lu176_fit` carries the same onsets). The two Gaussians give where the
humps are on the muon-peak scale; they overlap, so their centres are not the tops you see. Since 0.7.1 each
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
