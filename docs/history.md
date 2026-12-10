# Reproductions of the earlier layer-offset studies

Package: `crvdesign/studies/history` (README there for how to run).

## Question

Does the fast CRV model, given the geometry and light yield of the earlier standalone offset studies, reproduce
their scans of inefficiency against layer offset, and where does it differ?

## Method

1. **Geometry.** The counters text that every build reads is edited: counter width (5 cm counters of the early
   studies), gaps inside and between di-counters, the module gap, and the sign of the offset. For the studies of the
   top sector standing alone, every other sector is removed from the built geometry, so no other sector can rescue a
   muon.
2. **Muons.** The earlier generators are not available. Toy muons stand in for them: cos^2 zenith with the flux
   weight, cos(zenith) 0.2-1, 3 GeV/c, uniform over the interior of the top sector T4. For the as-built comparison, a
   sample of CE-like cosmic muons is used.
3. **Light yield.** The model's PE per end per cm at 1 m (vertical muon, pe_scale 1) is measured with `ly_calib`.
   The pe_scale that reproduces a quoted yield Y is Y divided by that.
4. **Finder.** The fast model's coincidence finder: 3 of 4 layers, the stock slope window, no time window.
5. **Normalisation.** Inefficiency is computed per muon whose line crosses every layer footprint of the sector, gaps
   included (`denominators.per_crossing`). It is reported per region where a study split its sector
   (`split.py`). Differences between offsets are paired on the same muons.
6. **Geometry-only check.** Vertical lines over two module pitches, with the coating dead or live, give the fraction
   that fails 3 of 4 against the offset (`vertical_geometry.py`).

## Results (development numbers, "validation")

These come from a run against the mu2e-fastsim PR #376 branch at `0c98935`, made before the studies ran from a
released Mu2eBO.

**Run size.**

| Quantity | Value |
|---|---|
| Offset points (jobs) | 1,453 (41) |
| Toy-muon points | 1,264 |
| CE-like-muon points | 189 |
| Geometry and light-yield configurations | 48 |
| CPU (1 core per job) | 70.1 core-h, 0.048 core-h per point |

**Precision.** float32 agrees with float64 at every point, within 0.14 (toy) and 0.30 (CE-like) standard errors.

**Light yield.** The model's PE per cm at 1 m, at pe_scale 1:

| Counters | PE/cm |
|---|---|
| 5 cm | 72.3 |
| 6 cm | 63.2 |
| As built | 71.0 |

**Vertical-line geometry.** 72 offsets were checked. The fast geometry builder agrees with the earlier geometric
calculation to 3 digits at every offset; the largest absolute difference in inefficiency is 0.5e-4.

**Toy offset scans, 5 cm counters, 5 mm module gap.**
- Minima are at 12-14, 22 and 42 mm. The minimum at 42 mm is the deepest.
- With a 2 mm module gap, the 8-12 mm minimum is as deep as the one at 42 mm.

**Smaller gaps.** With module gaps of 3 mm or less, the 12-22 mm minima are as deep as the one at 42 mm.

**As-built geometry with CE-like muons.** The peaks where the gaps line up (0, 26, 50 mm) are reproduced. The fast
model has no offset-independent floor: below 1e-8 at 42 mm. That floor comes from effects not in the model (see
below).

**Not in the model.** Landau fluctuations, SiPM noise and afterpulses, dead SiPMs, digitisation and time windows.
The model's inefficiency minima are therefore lower than those of full simulations, which see these effects.
