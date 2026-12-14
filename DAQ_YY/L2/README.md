# L2: physics with the detector's effects taken out

The third level of the paddle muon analysis ([`../ANALYSIS.md`](../ANALYSIS.md), boxes 2a–2i). It starts from the
L1 results (the physical hits, as measured, and the event tags; L0's run information and pulses for the event
pages) of one run, or of several runs taken together as one data set (`--multi`), and does physics. Each physics goal
has its own folder; they differ with what is asked, and new ones are added beside them:

| Folder | Question | Run it | Results (one run / several runs) |
|---|---|---|---|
| [`muons/`](muons/) | The muons: tracks, zenith and azimuth, path, time of flight and 1/β against the toy expectation; then the detector's effects taken out (step 4: ECP, ESC and the Bayesian fit: unfolded 1/β and positions, P(slow), P(going up), the cable constants) | `muons/run_muons.py` | `runNNNNN/L2/muons` / `combined/runAAAAA-BBBBB/L2/muons` |
| [`trident/`](trident/) | Muon tridents: every track event into one class (late hit, single muon, dense, edge double, candidate); pages of the kept events | `trident/run_trident.py` | `runNNNNN/L2/trident` / `combined/…/L2/trident` |
| [`slow_muons/`](slow_muons/) | Slow muons in the time of flight: late minus early arrivals against Geant4 | `slow_muons/slow_muon_compare.py` | `runNNNNN/L2/slow_muons` / `combined/…/L2/slow_muons` |
| [`muonic/`](muonic/) | Muons that stop in the Al block (three layers, 2026-12-10): tracks into the block, bottom-layer veto against a control, slow (heavy / late) muons, delayed hits, the LYSO panel at the same time | `muonic/muonic_select.py` | `runNNNNN/L2/muonic` / `combined/…/L2/muonic` |

All four fit the tracks the same way, with [`../common/tracking.py`](../common/tracking.py), each run with its own
L1 calibration. Several runs: each run is read on its own (memory stays that of one run), then the runs are joined;
`combined/runAAAAA-BBBBB/runs.txt` lists them, and the column `run` of the results is a run's line there (from 0).

What L2 hands on to L3: physics quantities with the detector's effects taken out (e.g. L2 muons'
`correction/corrected.root`: every clean track's corrected path, zenith and 1/β with errors; the unfolded 1/β
distribution), and selected events (the trident candidates).
