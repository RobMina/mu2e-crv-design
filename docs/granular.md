# Granular modules in the Run 2 envelope

Package: `crvdesign/studies/granular` (README there for how to run).

## Question

Can swapping a few Run 2 modules for finer-segmented ones, in the same envelope and mounting, lower the CE-like
cosmic veto inefficiency, and at what cost in money, light yield and deadtime?

## Method

1. **Swap model.** A replacement keeps the stock module's length, counter span (822.84 mm), stack height
   (107.775 mm), position and mounting. Families: (a) n rectangular counters per layer of the Run 2 thickness;
   (b) interlocked triangular prisms (apex up and down alternating, one fibre each); (c) more, thinner layers, either
   spread uniformly over the stack or as each Run 2 layer split in two, with the coincidence requirement k of N
   adjusted. Each layer keeps the footprint of the stock layer it replaces.
2. **Rescoring.** The Run 2 scores of all muons are computed once; for a swapped design only the muons whose lines
   cross a swapped module's envelope are rescored. Range-out in the module stack and the material below the CRV
   plane are included.
3. **Ranking.** For each module, the gain if it were perfect (never misses) is an upper bound on what any
   replacement of it can give. Modules are ordered greedily by that bound. The part of the bound from muons that
   cross fewer than k of the module's layers (its edges and the gaps to its neighbours) is reported apart: finer
   counters cannot recover those muons.
4. **Optimisation.** One study per family varies the number of modules swapped and the family's knobs, with
   inefficiency and cost (and, in a twin study, deadtime) as objectives. The Pareto plots pool the families: one GP
   per objective and family, fitted on the evaluated designs, predicts designs drawn uniformly in the knob box.
5. **Light yield.** The far-end PE of the worst swapped module after aging, over the threshold (margin >= 1 needed).
6. **Deadtime.** The per-design beam-background MC: the stock beam-background energy deposits re-binned onto the
   design's counters, quality-B rung, ratio to Run 2 on the same microbunches. It covers designs whose scintillator
   lies inside the stock scintillator; more or thicker layers need new transport.

## Results (development numbers, "validation")

These come from the mu2e-fastsim branches of PR #369 (swap model, with the material model of PRs #381 and #383)
and PR #372 / #387 (deadtime MC), made before the studies ran from a released Mu2eBO. Sample: 885,295 CE-like
cosmic muons generated with the fast model's CRY on the Run 2 geometry, carried to the CRV.

**Ranking.** Run 2 inefficiency 1.02e-4 +- 0.12e-4; 61 % of it comes from muons that cross no counter at all. The
upper bound with five perfect modules is 36 %, with ten 45 %; 91 % of the bound comes from muons that cross fewer
than k of the module's layers.

**Gain curves** (five modules swapped, greedy order, share of the Run 2 inefficiency):

| Replacement | Gain |
|---|---|
| (a) 32 counters per layer | +1.6 +- 1.1 % |
| (c) 8 layers, 6 of 8 | +1.8 +- 1.3 % |
| (c) Run 2 layers split, 6 of 8 | +2.8 +- 1.7 % |
| (b) prisms 20 x 40 mm | -5.6 +- 2.5 % |

The gains stay far below the perfect-module bound, within two standard deviations of zero.

**Optimisation.** 181 designs in four families, up to ten modules swapped. Lowest inefficiency with light-yield
margin >= 1: five 20.5 mm layers, 48 counters per layer, 3 of 5, five modules, -13.0 +- 4.0 % at +9.2 % cost;
within +5 % cost: 27 counters per layer, four modules, -12.4 +- 3.9 % at +2.6 %. The five-layer gains assume a
coincidence search that pairs their layers with the neighbours' layers.

**Light-yield margin.** Run 2 module 0.85; 32 counters per layer 1.18-1.35; 6 layers of 13.2 mm 0.63; split layers
0.50; prisms 0.56-0.91.

**Deadtime.** With E1.m0 swapped (second in the greedy order, the most beam background), 32 counters per layer give
1.4-1.5 x the Run 2 deadtime, split layers with 6 of 8 1.1 x. Within the Run 2 deadtime only one-module swaps remain:
gain 0.8 +- 0.8 %.

**Precision.** float32 against float64: the same ranking; best design per family within 5 parts in 10^6 in
inefficiency; deadtime, cost and light yield identical.

## Not in this repository yet

- The swap model and its scoring (mu2e-fastsim PR #369) and the per-design deadtime MC with swaps (PRs #372, #387)
  are on mu2e-fastsim main; the swap scoring and deadtime job drivers move here next (`docs/left_behind.md`). The
  drivers of the optimisation studies move when the studies run from a released Mu2eBO.
