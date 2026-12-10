# Missed cosmic muons: offset peaks, classes, flux, redraws

Package: `crvdesign/studies/missed_cosmics` (README there for how to run).

## Questions

1. Why does the top-sector inefficiency against the layer offset have peaks, and where?
2. When a full simulation (Geant4 + reconstruction) lets a muon through that the fast model scores on the same line,
   what went wrong: the muon's path, the light, or the timing?
3. Through which sectors, at which angles, do the cosmic muons that reach the CRV pass, and where do the un-vetoed
   ones go?
4. How much of the statistical error on an inefficiency comes from the muons themselves, and how much from one
   realisation of their path through the overburden?

## Method

**Offset-peak toy** (`toy.py`). One module of a top sector, Run 2 counters: width 51.34 mm, thickness 19.80 mm, gap
0 inside a di-counter, 0.2 mm between di-counters, 3.66 mm between modules, 9.525 mm between layers; a light-free
reflective coating of 0.26 mm per side. Each counter boundary is a dead line of width 2 x coating + gap: 0.52 mm
inside a di-counter, 0.72 mm between di-counters, 4.18 mm at a module joint. Layer L is shifted by L x offset along
z. A straight line of projected slope dz/dy is dark in a layer when it stays inside one dead line over the counter
thickness, or when its path through light-giving scintillator there is shorter than `lit_min`. A 3-of-4 sector misses
the line when two or more layers are dark. The miss fraction is the measure of such lines over one module period,
weighted with the sample's histogram of slopes. Peaks sit where k x offset equals the distance between dead lines of
layers k apart: 51.34 mm (one counter), 51.54 mm (across a di-counter gap), 55.0 mm (across a module joint), or
multiples.

**Classes of missed muons** (`classify.py`). For each muon the full simulation misses while the fast model scores it,
compare the Geant4 primary's energy deposits, the reconstructed pulses (summed per counter within 60 ns) and the fast
model's crossings:

| Class | Condition |
|---|---|
| path | the Geant4 muon touches fewer than half of the model's counters and crosses fewer than k layers of any sector (scattering, another overburden realisation, a muon that stops) |
| light | the Geant4 muon crosses >= k layers of one sector, but fewer than k of them have more than 8 PE |
| timing | >= k layers above 8 PE, but no coincidence (time window, finder) |
| other | none of these |

On vetoed control events the same records give the ratio of reconstructed PE to the model's PE on counters both
cross (chord > 15 mm), per sector type, and the share of the model's counters the Geant4 muon touches.

**Sector crossings** (`flux.py`). Every muon is a straight line from the fast model's starting plane. A line crosses
a sector when it enters at least one of the sector's counter boxes (slab test, exact for directions parallel to an
axis). Per crossing: the entry point into the first counter, the number of counters crossed, and the angles: zenith,
azimuth, angle to the sector normal (the counters' thinnest axis), and the inclinations along and across the
counters. Histograms are per live second; with per-muon miss probabilities, the expected un-vetoed muons per sector,
for muons crossing only that sector, per number of sectors crossed, and for lines through no counter.

**Redraw variance** (`redraws.py`). Each muon i is carried through the overburden K times (draw k), giving
X_ik = P(miss). Over muons with at least two live draws, the variance of single draws splits into a between-muon part
(estimated without bias from pairs of distinct draws of the same muon) and a within-muon part. The error on the
population mean with N muons and K draws each is sqrt((between + within / K) / N); sqrt(between / N) is the floor
that more draws cannot remove.

## Results (development numbers, "validation")

These come from runs against mu2e-fastsim fork code (the layer-offset scan of PR #376 at `0c98935`), made before the
studies ran from a released Mu2eBO.

**Toy against the scan.** Top-sector inefficiency, x 1e-4 of all muons; toy with `lit_min` = 2.5 mm, scan on a 3 mm
grid (nearest scan point in brackets):

| Offset [mm] | Alignment | Toy | Scan |
|---|---|---|---|
| 0 | module joints in all layers | 6.94 | 6.13 |
| 17 | 3 x 17 = 51: boundaries 3 layers apart | 0.47 | 0.27 (18) |
| 26 | 2 x 26 = 52: boundaries 2 layers apart | 1.26 | 0.45 (27) |
| 42 | none near 51.3, 55.0 or 102.7 | 0.00 | 0.00 |
| 51 | neighbouring layers, one counter | 1.82 | 1.68 |
| 54 | a boundary under a module joint | 0.90 | 0.79 |

The toy and the scan have peaks at the same offsets. The toy's heights are higher, most at 26 mm (factor 2.8); the
scan's 3 mm grid does not sample 17 or 26 mm, so those two rows compare the toy's peak with a point beside it.

**Near-vertical muons at 42 mm.** In an inclusive cosmic sample of 885,295 muons whose lines reach the tracker region,
no muon below 60 degrees zenith (804,031 muons) is missed; all 86 expected misses are at 60-90 degrees.

**Precision.** Per-sector crossing rates of the inclusive population generated in float32 and in float64 agree: rate
ratio 0.997 +- 0.002, chi2 28.8 for 23 sectors (p = 0.19).
