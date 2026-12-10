# Whole-CRV module designs

Package: `crvdesign/studies/module` (README there for how to run).

## Question

Which module design (layers, counter size, aluminium, fibre, veto rule) for the whole CRV lowers the CE-like cosmic
veto inefficiency at what deadtime and cost, once it is laid out in the Run 2 envelope?

## Method

1. **Design space.**

   | Knob | Range |
   |---|---|
   | layers N | 3-6 |
   | veto rule k of N | N - k = 0-2 spare layers |
   | counter thickness | 10-30 mm |
   | counter width | 25-60 mm |
   | longest counter | 1.5-6.9 m |
   | aluminium per gap | 0-30 mm |
   | module tilt | 0-30 degrees |
   | WLS fibre diameter | 1.0-2.0 mm |
   | counter profile | rectangle or interlocked prism |

2. **Placement.** Every design is laid out (joints, stagger, fillers, fit shifts) and placed in the Run 2 envelope;
   designs that do not fit are infeasible. The tiling check counts, on a 5 mm grid over the top plane, how many
   layers a vertical track crosses.
3. **Scoring.** CE-like cosmic muons whose straight line reaches a cylinder around the tracker region (r < 800 mm,
   z 5.4-11.8 m); the fast model's optics scaled to the counter; sector-type coincidence groups. Deadtime from the
   analytic rate model relative to Run 2. Cost: price-weighted materials relative to Run 2.
4. **Board.** Each design is scored at every veto rule k; feasible rows place in the envelope and keep a light-yield
   margin of at least 1.
5. **Full-simulation checks.** Test designs run through Geant4 and the Offline reconstruction with the stock
   coincidence finder; the number of muons they miss is compared with the fast model's expected misses on the same
   muons.

## Results (development numbers, "validation")

These come from mu2e-fastsim fork code and optimisation runs made before the studies ran from a released Mu2eBO.
Sample: 885,295 CE-like cosmic muons from 60 M CRY events (11.8 min of live time) on the Run 2 geometry.

**Designs.**

| Design | Module | Cost / Run 2 |
|---|---|---|
| Run 2 | 4 x 19.8 mm x 51.3 mm, 9.5 mm aluminium, 1.4 mm fibre | 1 |
| A | 6 x 30 mm x 42.4 mm, 9.8 mm aluminium, 1.55 mm fibre, counters <= 6.0 m | 1.86 |
| B | 6 x 30 mm x 44.9 mm, 22.3 mm aluminium, 1.67 mm fibre, counters <= 5.5 m | 2.16 |

**Tiling of the top plane** (m2, by layers crossed):

| | all layers | one short | two or more short |
|---|---|---|---|
| Run 2 | 120.3 | 3.39 | 1.02 |
| A, placed | 115.4 | 7.38 | 1.20 |

**Prisms.** Design A with interlocked prisms against the same design with rectangles (each on its own feasible
placement): 2.59e-4 against 2.15e-4 at 5 of 6 (ratio 1.20, 1.9 standard deviations); 1.11e-4 against 1.10e-4 at
4 of 6; cost 1.865 against 1.862.

**Full simulation against the fast model** (missed muons that enter the CE-like region, test designs with two-fibre
rectangular counters): Run 2 1 against 0.0; D1 43 against 42.0; D2 70 against 69.8; D3 76 against 78.2; D4 56
against 69.7; D5 77 against 80.0; D6 93 against 67.6. D4 and D6 differ by 1.8 and 2.6 standard deviations; the
others by 1.8 or less.

**Precision.** float32 against float64 over 11 designs: largest relative difference in inefficiency 1.8e-5.
