# Uniform layer offset

Package: `crvdesign/studies/offset` (README there for how to run).

## Question

How does the CE-like cosmic veto inefficiency, and the deadtime, depend on the uniform layer offset? The offset is
the shift across the counters from one layer to the next (42 mm in Run 2). The question is asked with the module
otherwise unchanged and the CRV kept inside the Run 2 envelope.

## Method

1. **Geometry.** Each offset is built from the Run 2 modules. The offset widens every module into a parallelogram,
   so the chains of modules (T1-T5, R1-R6, L1-L3) are re-tiled: 6 or 12 counters are added where a chain would
   otherwise open a gap. The design is placed in the Run 2 envelope. A chain end without room is clipped (end
   counters cut back) or notched (the shielding cut). A gap census flags every gap that is new or wider than in
   Run 2 (`room.py`).
2. **Sample.** 885,295 CE-like cosmic muons from the device CRY sample of the Run 2 overburden, carried to the CRV.
   Every offset is scored on the same muons.
3. **Finders.** Scored on the same crossings:
   - the stock finder with Offline's slope test (every hit combination per read-out side);
   - the T3 slope window widened to -6..6, as in T4/T5;
   - no slope or cluster-PE cuts.
4. **Statistics.** Per-muon P(miss) is saved. Differences between offsets are paired on the same muons, which cuts
   the error on a difference by about 4 compared with unpaired samples (`tables.py`).
5. **Gap-free plane.** The top sectors are re-laid as one plane per layer, with only the stock gaps between
   counters (`plane.py`). This separates what the module and sector gaps contribute from what the angles
   contribute.
6. **Deadtime.** A per-design beam-background MC: the background step pools are mixed per microbunch and
   re-assigned to the design's counters, with the stock finder. Every design is scored on the same 2,016
   microbunches; the ratio to the nominal design is reported (`deadtime.py`).

## Results (development numbers, "validation")

The scan ran against the mu2e-fastsim PR #376 branch (`0c98935`) from a Mu2eBO fork branch, not from a released
Mu2eBO.

**Scan size.**

| Quantity | Value |
|---|---|
| Clip points, float64 (1 mm steps, 0-60 mm) | 68 |
| float32 points | 0, 42, 60 mm |
| Notch points | 45-60 mm |
| CPU | 32.2 core-h, about 0.5 core-h per point |

**Room.**
- Up to 42 mm, every offset places with no clip or cut.
- Up to 50 mm, the gap census stays clean in both chain-end modes.
- At 55 and 60 mm, wider cracks open at the U and D walls.

**Inefficiency**, stock finder (units 1e-4):

| Offset | Inefficiency |
|---|---|
| Lowest, 12-14 mm | 0.856 ± 0.098 |
| 42 mm (Run 2) | 0.976 ± 0.105 |

- Paired, 12 mm minus 42 mm: -0.120 ± 0.037e-4 (3.2 sigma), about 10 muons.
- Within 2-3 sigma of the minimum: 8-16 and 20-24 mm.
- Peaks at 17, 26, 34-35 and 51-53 mm, where module joints of different layers line up for common track angles.

**Where it comes from.**
- At 8-14 mm and at 42 mm the top sectors add nothing.
- The 12 mm gain over 42 mm comes from the R5 and C1 sectors and from fewer uncovered muons (longer re-tiled
  chains).

**Finders.** The three finders differ by at most 0.034e-4 at any offset.

**Precision.**
- float32 equals float64 within 1e-9 at 42 and 60 mm, and within 0.15 % at 0 mm.
- The notched chain end is within 0.07e-4 of the clipped one at 45-60 mm.

**Gap-free plane.**
- Below 8 mm and at 53-55 mm, the top-sector inefficiency of the plane goes to nearly zero (at 0 mm: 6.13e-4
  placed, 1.72e-4 as a plane).
- The peaks at 17, 26, 34 and 51-52 mm stay (0.3-1.5e-4): they come from the angles, not from the module gaps.

**Deadtime.**
- Nominal: 0.128 ± 0.007 (quality-B rung).
- Ratio to nominal: 0.96-1.00 (± 0.02) over 0-60 mm; at 12 mm, 0.973 ± 0.021.
- The MC builds each offset without the re-tiling, so the 0.45-0.90 % added counters get no deposits and the ratios
  are lower bounds by about that fraction.
