# 0010. Houston is judged outside the deforming areas, without TXGA

- **Status:** accepted (owner, 2026-11-29).
- **Changes:** `configs/benchmark/gate_F08882.yaml`: `defo_area` gets
  `gating: false`, so neither Houston class gates (`subsiding` since
  [decision 0009](0009-drop-f08882-subsiding-condition.md)); both stay scored and
  listed as notes. `configs/benchmark/F08882_v05.yaml`: TXGA joins UH01 in
  `exclude_stations`. No number in `requirements.py` changes.

## Context

With the regenerated UNR grid (`unr_grid_opera-v33u_creep3_canada_IGS20_20261123`,
Venti ADR-0022) Houston failed on two counts against the published grid, the other
nine benchmark frames passing:

- velocity RMSE +0.21 mm/yr (limit 0.2), mostly one station: TXGA on Galveston
  Island (InSAR −7.1 against GNSS +5.9 mm/yr);
- the `defo_area` condition: |median bias| 1.65 mm/yr (limit 1) at the stations
  inside the Houston polygons.

**TXGA is an unwrap-error station.** Its InSAR-minus-GNSS series steps by about one
cycle (27.7 mm) in June 2021, with GAL7 3 km away at the same date. With
unwrap-error correction switched on for this frame (a test only, the default stays
off until Venti T62): 58 accepted whole-cycle shifts in 53 of 204 pairs on the
Galveston side, TXGA −7.1 → −1.5 mm/yr, gate RMSE 4.00 → 3.67 (published grid 3.79).
Unwrap correction is not part of the release, so the station is left out instead.

**The `defo_area` miss is not the calibration.** Inside the deforming areas the
calibration interpolates the surface from outside (remove-restore: InSAR minus grid
is masked there and filled), and the InSAR keeps its own deformation. Against the
published grid on the same area database, the calibration changes by +0.47 mm/yr
(median) inside the areas and its short-wavelength part is 0.06 mm/yr (std): a
smooth surface. Outside the areas both grids match the stations equally (RMSE 4.07
and 4.08 without TXGA). The published grid scores better inside because its nodes
carry the Houston subsidence of the stations the regenerated grid leaves out, which
reaches the polygon edges through the grid sampling: the signal remove-restore keeps
out of the calibration. The 1.65 mm/yr is DISP against GNSS inside the bowls.

## Decision

Houston is judged like every other frame: velocity rules and DD sill on the stations
outside the deforming areas and event footprints (decisions 0002, 0008), with TXGA
left out as a known unwrap-error station. `defo_area` and `subsiding` are scored and
reported, not gated.

Evidence (creep3 grid, cal-disp node exclusion off, unwrap correction off, against
the published grid re-scored with the same validator): PASS. Velocity RMSE 3.52
against 3.54 mm/yr; |median bias| 0.65 against 0.42 (+0.23, not significant, CI
[−0.12, +0.68], decision 0004); DD sill −0.3% [−8.8, +3.5].

## Consequences

- No Houston-specific condition gates any more. The CalVal report keeps the
  per-class numbers and says that users inside the Houston-Galveston bowls should
  expect InSAR to differ from GNSS by about 1–2 mm/yr, and near Galveston more.
- TXGA comes back once unwrap correction is released (Venti T62); this exclusion
  ends then.
- A smoothness check of the calibration inside the deforming areas (its
  short-wavelength part) was the evidence here, run as a study; making it a gate
  metric is a separate change.
- How remove-restore and the grid's nodes in the deforming areas interact is tested
  in Venti T70 (remove-restore on/off × grid from stable stations only / with the
  deforming-area stations).
