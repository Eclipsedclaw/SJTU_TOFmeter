# L3: physics only

The fourth level of the paddle muon analysis ([`../ANALYSIS.md`](../ANALYSIS.md), boxes 3a–3b). It is not written
yet: nothing here runs.

L3 is pure physics. It starts from what L2 hands on, physical quantities from which the detector's characteristics
have been taken out in L0–L2: corrected tracks (path, zenith, 1/β, with errors; `../L2/muons/.../correction`),
unfolded distributions, selected events (`../L2/trident`). It never reads the raw data, L0 or L1, and applies no
detector constant of its own: a question that needs one belongs in L2.

Possible first analyses, to be decided with the physics goals: the muon flux and its zenith distribution against the
expectation (with the efficiencies from L1's `partial` events), the slow-muon share and spectrum, the rate of trident
candidates with the material above the setup.

A new L3 analysis gets its own folder here, like the L2 analyses: `L3/<analysis>/`, results in
`combined/runAAAAA-BBBBB/L3/<analysis>/` (or `runNNNNN/L3/<analysis>/`).
