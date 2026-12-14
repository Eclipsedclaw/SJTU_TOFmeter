# L3: physics only

The fourth level of the paddle muon analysis ([`../ANALYSIS.md`](../ANALYSIS.md), boxes 3a–3b).

| Analysis | What it does | Reads |
|---|---|---|
| [`muonic_xray/`](muonic_xray/) (2026-12-11) | the LYSO spectrum of the muons that stop in the Al block (muonic X-rays): four-corner events with their crystal, and apart the events with a corner missing | `L2/muonic/muonic.root` |
| [`lyso_energy/`](lyso_energy/) (2026-12-11) | the LYSO panel's keV scale from its own Lu-176 (no-selection spectrum, per-crystal factors, a fit of the simulated Lu-176 spectrum), then the stop candidates of `muonic_xray` in keV. It measures a detector constant itself: it sits in L3 by choice, next to the events it is applied to | each run's `LYSO/pqrs/lyso_events.root`, `L2/muonic/muonic.root`, the Lu-176 simulation |

L3 is pure physics. It starts from what L2 hands on, physical quantities from which the detector's characteristics
have been taken out in L0–L2: corrected tracks (path, zenith, 1/β, with errors; `../L2/muons/.../correction`),
unfolded distributions, selected events (`../L2/trident`). It never reads the raw data, L0 or L1, and applies no
detector constant of its own: a question that needs one belongs in L2.

Possible first analyses, to be decided with the physics goals: the muon flux and its zenith distribution against the
expectation (with the efficiencies from L1's `partial` events), the slow-muon share and spectrum, the rate of trident
candidates with the material above the setup.

A new L3 analysis gets its own folder here, like the L2 analyses: `L3/<analysis>/`, results in
`combined/runAAAAA-BBBBB/L3/<analysis>/` (or `runNNNNN/L3/<analysis>/`).
