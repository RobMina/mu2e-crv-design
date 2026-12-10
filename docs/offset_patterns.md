# Per-layer offset patterns

Package: `crvdesign/studies/offset_patterns` (README there for how to run).

## Question

Can a per-layer pattern of shifts beat the best uniform layer offset for the CE-like cosmic veto inefficiency,
without opening new gaps in the Run 2 envelope? Patterns are given as (shift of layers 0..3); Run 2 is
(0, 42, 84, 126) mm.

## Method

1. **Families.** Each family is one pattern drawn at a scale (`patterns.py`):

   | Family | Shifts |
   |---|---|
   | Uniform | (0, o, 2o, 3o) |
   | Chevron | (0, 2a, 3a, a) |
   | Skewed V | (0, -2a, -3a, -a) |
   | Interleaved zigzag | (0, 2a, a, 3a) |
   | Zigzag | (0, o, 0, o) |
   | V | (0, o, o, 0) |
   | Inverted V | (0, -o, -o, 0) |

2. **Analytic screen.**
   - For a pair of layers i, j, a straight track crosses both layers' module joints at the angle
     atan((s_j - s_i) / ((j - i) x layer pitch)).
   - Patterns that repeat a layer position (V, inverted V, zigzag (0, o, 0, o)) line up joints at normal incidence,
     where most cosmic muons are.
   - The smallest counter-edge separation and the added footprint (max - min shift) are recorded too.
3. **Scan.**
   - Every point is re-tiled and placed in the Run 2 envelope, with a gap census as for the uniform offset.
   - It is scored on the same 885,295 CE-like cosmic muons at the design thresholds and at 8 and 12 PE.
   - Finder variants on the same crossings: the line slope test, Offline's finder, no slope cuts.
4. **Comparison.**
   - Each point is paired per muon against the best uniform offset that opens no new gap.
   - The width of a family's minimum is the scale range within 25 % of the family minimum, linear between
     points (`scans.width`).

## Results (development numbers, "validation")

The scan ran against the mu2e-fastsim PR #376 branch (`0c98935`): 30 designs, float64, 3 of them also float32,
about 81 core-h. Units 1e-5.

**Reference points.**

| Design | Inefficiency |
|---|---|
| Run 2 | 9.76 |
| Best uniform offsets (9, 12, 14 mm, equal) | 8.56 |

- Run 2 minus the best uniform offset: +1.20 ± 0.37 (paired).

**Patterns.**
- Interleaved zigzag (0, 2a, a, 3a) at a = 16 and 20 mm opens no new gaps and is +0.35 ± 0.20 above the best
  uniform offset. That is not a gain.
- Patterns that repeat a layer position (V, inverted V, zigzag (0, o, 0, o)) lose 47-61 against the best uniform
  offset, as the analytic screen predicts.
- Chevrons with a >= 16 mm and skewed V with a >= 12.84 mm open new gaps with today's placement.

**Offline's finder.**
- On 29 of the 30 designs it loses at most 0.23 compared with no slope cuts.
- On the zigzag at a = 6 mm it loses 147 muons (+15.6). There, the slope spread across a module joint exceeds the
  cut for a < 7.3 mm.

**Coverage.** Part of every re-tiled pattern's gain over Run 2 comes from the 6-12 counters the re-tiling adds at
the chain ends. The uncovered part of the inefficiency is 6.02 for Run 2 and 5.56 for the re-tiled patterns.
