# rockmoc vs OpenFOAM: validation findings (v2, 2026-11-21; reruns and recount 2026-11-29)

45 CFD cases, `rhoCentralFoamAxi` (OpenFOAM v2412), 2.5° wedge (planar: 2-D), 8 MPI ranks each. v2 adds:
- a refined throat and mesh;
- wall-resolved viscous cases (y+ 0.2–0.8 on the production bell, about 2 at the throat);
- time-averaged fields;
- rockmoc fixes from v1 (`CHANGELOG.md`, Unreleased).

Results: **309/318 gated checks pass** (v1: 225/335; first v2 report: 291/333). The 9 remaining fails are listed below.

What changed from 291/333:
- 23 fails now pass: MLN centre-line checks rerun on the cosine-clustered walls, and the Rao control-surface field after the reference was re-marched and the field sampling fixed.
- **Gate change, not an improvement:** the centre-line max |Mach error| of MLN and ideal nozzles is now informational (11 former fails and 4 former passes). The peak is a single-cell CFD focusing effect (about 1.7-2.5 %); the rms gates still apply.
- 1 new fail: mass imbalance of the cooled D-5377 rerun.
- Not every case was rerun. Older CFD results were compared with current rockmoc references; their meshed walls match the current walls within 0.4 % of R_t.

Every number comes from the stored results. Full tables and figures are in `results/REPORT.md`; regenerate with `py -3.12 cfdval.py compare`. v1 outputs are kept in `results/raw_v1`, `results/REPORT_v1.md` and `cases_v1/`.

## Vacuum Isp, rockmoc vs CFD

Sign in this file: rockmoc / CFD − 1 (positive = rockmoc high). The HTML/PDF report in `validation/` uses CFD / rockmoc − 1.

| nozzle | v1 (rockmoc v0.9) | v2 (fixed) |
|---|---|---|
| Rao 60 / 80 / 100 % | +3.3 / −0.6 / −2.7 % | **+0.02 / +0.06 / +0.04 %** |
| Rao TOC 80 % | −2.2 % | **+0.03 %** |
| Rao control 80 % | −1.4 % | **+0.12 %** |
| Cone 15° / 10° | −3.8 / −1.65 % | **−0.24 / −0.17 %** (mesh-independent) |
| Ideal M3, TIC 60 / 80 % | ±0.25 % | 0.00 / +0.14 / +0.01 % |
| MLN (Me 2–5, γ 1.15–1.4, n 10–80), production MLN | −0.06 % | ≤ 0.06 % |
| Planar MLN M2.4 (TM-X-1502) | −0.1 %, exit std 0.063 | **+0.03 %, exit std 0.008** |
| Full nozzles with chamber (ideal, TIC, MLN, Rao Rc 0.625/1/2) | — | −0.05 to +0.04 % |
| Production bell with BL correction (viscous, y+ ≈ 0.5) | −0.78 % | **−0.13 %** |
| MLN, uncorrected viscous wall | no friction in ref (+1.1 %) | **−0.14 %** |

Mesh independence (coarse / medium / fine, √2 per direction):
- Isp changes ≤ 0.02 %.

## rockmoc fixes made from CFD evidence

1. **Divergence loss counted twice** (`performance/integrated.py`): λ and ∫cos²θ were both applied. Now the method is chosen automatically:
   - uniform exit → 1;
   - straight exit → λ (source flow);
   - otherwise the MOC wall-pressure integral.
2. **Rao TOP angles and parabola** (`designers/rao.py`):
   - Fixed a sign error in the θe correlation.
   - The bell is now an exact quadratic Bézier, with a Hermite fallback.
   - Fixes short bells: the MOC wall integral captures the lip over-expansion.
3. **Rao TOC** (`rao_toc.py`): it was built by stretching a TOP contour in x, which broke θ and Rc. It is now generated at the target length.
4. **Ideal/TIC throat arc**: polyline kinks of 5.9° are now resampled as an exact arc.
5. **Separation** (`analysis/separation.py`):
   - The Schmucker criterion is applied to the MOC wall pressure, not the 1-D pressure.
   - The vacuum part of Cf is kept separate so losses don't hit the ambient term.
6. **Boundary-layer loss.** rockmoc's wall-shear friction is right (CFD 1.49 % of thrust, rockmoc 1.52 %), but charging all of it as Isp loss overstates the loss by about 0.7 %.
   - BL-corrected wall: loss = exit control volume, P(ρu²θ − p_e δ*)/(p_c A_t), plus p_a on the displacement annulus at ambient.
   - Uncorrected wall: the core sees the effective area ratio, plus the momentum deficit (`delta_cf_uncorrected_vac`).
7. **Planar MLN wall** (`moc/planar_nasa.py`):
   - It was integrated with heuristic steps and rescaled to ε, which made it 7.8 % too long.
   - Now the wall comes from C+ / streamline intersections. Raw ε is within 0.02 % of 1-D, and L/h_t is 8.089 (independent MOC: 8.087).
8. **Transonic start line** (`moc/transonic.py`): Hall's 2nd-order series was used for Rc/Rt ≥ 1.5. It is 6 % high on the axis at 1.5 and has a non-physical minimum near 2.
   - Kliegel–Levine is now used up to Rc/Rt 4.
   - Throat-plane Mach now matches CFD within 2.4 % (axis) and 0.7 % (wall) at Rc/Rt 0.625–2. v1 was 3–9 % off.
9. **CLI default `-n` 40 → 80.** Chosen from the first v2 runs; after the wall fix the axis Mach rms is 2.5 / 0.71 / 0.67 / 0.63 % at n = 10 / 20 / 40 / 80. The API default (160) was already fine.

## Verified correct

| what | evidence |
|---|---|
| MLN contour and field (Me 2–5, γ 1.15–1.4) | exit M within 0.2 %, exit std ≤ 0.016; MOC field Mach rms 0.3–0.5 %, flow angle < 0.25° (n ≥ 20) |
| Axial M, p, T, ρ, u (MLN n = 80, ideal, TIC) | all axis rms gates pass: Mach rms 0.60–0.83 % (n ≥ 20); max 1.7–2.5 % (informational) |
| Discharge coefficient | 8 nozzles with a throat, Rc/Rt 0.625–2: ≤ 0.06 % inviscid, −0.3 % viscous D-5377 |
| Cuffel 1969 | Cd: CFD 0.981, rockmoc 0.982, measured 0.985; throat axis M 0.804 vs 0.80 measured |
| TN D-5377 wall pressure | 20 taps, rms log error 0.047 (cooled), within 0.1 for all runs |
| Real gas (LOX/RP-1, frozen table) | Isp −0.04 % |
| Viscous wall resolution | y+ 0.22–0.80 (median 0.46) on the production bell; CFD wall friction 1.49 % vs rockmoc 1.52 % |
| BL momentum thickness (production bell) | CFD/rockmoc 0.90 |
| Sea-level separation | Rao 80 % at 1 MPa: Cf +0.17 %; at 1.5 MPa: attached, as predicted (Cf −0.7 %). Cone 15° at 1 MPa: ε_sep 4.00 vs 3.90, Cf 1.135 vs 1.130 (−0.4 %, Kalt–Badal recovery correct). Schmucker p_sep/p_a 0.412 vs CFD 0.407 (Rao), 0.419 vs 0.448 (cone) |

## Remaining fails (9) and known offsets

- **MLN axis at n = 10 (6 fails).** Centre-line p, T, ρ, u and Mach rms, plus field flow angle (0.501° against a 0.5° gate). A 10-ray net is too coarse; n = 20 and above pass.
  - The earlier 38 MLN fails at n ≤ 40 are gone after rerunning on the cosine-clustered walls (M3, n = 40: Mach rms 0.67 %). This is consistent with the old hypothesis that wall-slope jumps in the contour launched waves that focus on the axis.
- **D-5377 cooled BL (3 fails).** Rerun with the measured entrance layer at the CFD inlet; θ did not improve.
  - Mean downstream θ is 45 % below rockmoc; θ at x/d* = 3.665 is 39 % below the survey.
  - Mass imbalance is 0.43 % against a 0.2 % limit, so the run may not be fully steady. Treat its θ with caution.
  - rockmoc vs the survey is +5 to +26 %. The adiabatic-inlet run passes all gates (mean θ −13 %). The SST cooled-wall model is the likely cause, but this is not proven.
- **Rao control 80 %: now passes** (field Mach rms 0.26 %, flow angle 0.15°). The earlier internal-shock explanation is withdrawn.
- **Rao 80 % separation at 1 MPa: fixed by the Kliegel–Levine start line (fix 8).** The first v2 reference (Hall start) gave ε_sep 5.45 and Cf 1.041 (−4.2 %).
  - Now rockmoc predicts attached flow, with Cf 0.9955 vs CFD 0.9972 (+0.17 %).
  - The case is borderline: exit wall p/p_a is 0.377 against a Schmucker threshold of 0.3745 (0.6 % margin).
  - CFD separates only over the last 0.5 in ε (5.87 → 6.34), so thrust is unaffected.
  - The ε_sep check (−7.4 %) passes. With a flat bell lip, a 1 % wall-pressure change moves ε_sep by about 4 %.
- **Cone offset:** −0.2 % Isp, mesh-independent, because λ assumes source flow from a point. The MOC wall integral is worse (+0.6 % at 10°; at 15° the march covers only 20 % of the wall).

## CFD-side and design-assumption limits (informational checks)

- **MLN with a real converging section:**
  - Axis rms is 2.3 % against 0.67 % with a sonic start.
  - The MLN design assumes a uniform sonic line at a sharp corner; a real convergent gives a curved one.
  - Isp is unaffected (0.00 %).
- **Equilibrium-designed wall in frozen CFD:** −3.9 % Isp is a bound, not a match. The perfect-gas contour in frozen CFD is +2.0 % off in Isp (CFD high) with exit M 3.01, so the variable-γ path matters.

## Not covered

- Aerospike is not part of the counts above (see T5 below).
- Two-phase flow.
- Finite-rate or equilibrium chemistry inside CFD.

## T5 aerospike (Lee/Vernacchia spike vs OpenFOAM, 2026-11-22)

ε=8, γ=1.25, Pc 5 MPa, Re 50 mm, inviscid 2.5° wedge, 8.5k cells, maxCo 0.2. Table: `results/spike/REPORT.md`.

- Design NPR (pa = pe): Cf −0.61 %, spike wall p median error 2.4 %, exit M 3.250 ± 0.067 vs design 3.250. The Lee contour gives the uniform axial exit it claims.
- Underexpanded (pa = 0.3 pe): Cf −0.68 %. The wall sees no ambient influence, as the model assumes.
- 25 % truncated (pa = pe): Cf −0.02 %. Base pressure is 1.21 pa in CFD, while rockmoc's truncation assumes p_base = pa. The base is ~21 % of the lip-circle area, so the base thrust rockmoc omits is not negligible. The −0.02 % match is likely that gain cancelling the coarse-mesh wall-Mach lag (~2 %); a finer mesh is needed to separate the two.
- Overexpanded (pa = 3 pe): **CFD Cf is 6.8 % above rockmoc**. The ambient compression wave reaches the spike tail and lifts the wall pressure (up to ~10× the design value). This is aerospike altitude compensation. rockmoc integrates (P_design − pa) over a fixed wall-pressure distribution, so it under-predicts overexpanded aerospike thrust, which is conservative. **Fixed:** `spike_off_design` marches the lip fan (ending at p_a) and the free jet boundary by axisymmetric MOC (`rockmoc.moc.plume`), capturing the recompression on the tail. It gives Cf 1.409 against CFD 1.422 (−0.9 %; the fixed-wall model gave −6.8 %). It is grid-converged to 0.1 %, and the residual is consistent with the smeared shock that MOC cannot represent.
- Mesh/BC lessons: (1) A fixed-p (`totalPressure`) face crossed by the supersonic jet edge empties cells (p < 0), so the downstream face must be a zeroGradient outlet. (2) `waveTransmissive` on the supersonic core outlet piled p up at the axis corner. (3) Start the ambient at min(pa, pe): starting at pa = 3 pe, or at 1e5 Pa when pa = 22 kPa, crashed in the first 20 µs.
- Experimental data: no open, tabulated annular-plug dataset was found. The NTRS hits are scanned (CR-179554 is a film-cooled jet plug, not a Lee spike). The reference is ideal theory checked by CFD, as in T1.
