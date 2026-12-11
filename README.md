<div align="center">

# rockmoc

**Rocket nozzle design by the method of characteristics, checked against NASA data and 49 OpenFOAM runs.**

[![PyPI](https://img.shields.io/pypi/v/rockmoc.svg)](https://pypi.org/project/rockmoc/)
[![Python](https://img.shields.io/pypi/pyversions/rockmoc.svg)](https://pypi.org/project/rockmoc/)
[![CI](https://github.com/shanthoshkv/rockmoc/actions/workflows/ci.yml/badge.svg)](https://github.com/shanthoshkv/rockmoc/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/shanthoshkv/rockmoc/blob/main/LICENSE)
[![Downloads](https://img.shields.io/pypi/dm/rockmoc.svg)](https://pypi.org/project/rockmoc/)

[Website](https://aboutkvs.vercel.app/rockmoc.html) ·
[How to use](https://github.com/shanthoshkv/rockmoc/blob/main/docs/how_to_use.md) ·
[Tutorials](https://github.com/shanthoshkv/rockmoc/blob/main/examples/notebooks) ·
[Validation](#validation) ·
[Changelog](https://github.com/shanthoshkv/rockmoc/blob/main/CHANGELOG.md)

![rockmoc axisymmetric MOC characteristic net, Mach-coloured](https://raw.githubusercontent.com/shanthoshkv/rockmoc/main/docs/images/hero_field.png)

*An axisymmetric nozzle solved by the method of characteristics: C+ / C− families, expansion fan, and the Mach field behind them.*

</div>

---

## Why rockmoc

Most open-source nozzle scripts stop at a planar textbook MLN, and nobody checks them against anything. rockmoc was written to be the tool I wanted as a propulsion student: one `pip install`, every contour family you meet in industry, and a public record of where it agrees with CFD and where it doesn't.

- **Every common contour.** Minimum-length (planar and axisymmetric), ideal, truncated ideal (TIC), Rao TOP/TOC, conical, and annular aerospikes (full, truncated, with cowl).
- **Real gas, not just constant γ.** Equilibrium and frozen RocketCEA tables feed the MOC directly, so exit Mach, wall length and Isp all see the same gas.
- **The losses you actually subtract.** Compressible boundary layer, divergence, separation (Summerfield, Kalt–Badal, Schmucker), two-phase and finite-rate kinetics.
- **Validated in the open.** 95 gated checks against published NASA/NACA data, plus 49 OpenFOAM cases. Isp is within **0.06 %** of CFD for MLN and ideal bells (TIC within 0.14 %), and aerospike Cf is within **0.7 %** at design.
- **Goes straight to CAD and CFD.** Exports CSV, SolidWorks curves, DXF, shell offsets and OpenFOAM `blockMeshDict`, in any unit.
- **Light.** The core needs NumPy and SciPy only. The CLI needs nothing extra.

## 30-second start

```bash
pip install "rockmoc[plot]"
```

```python
from rockmoc import PerfectGas, DesignSpec, design_mln

spec = DesignSpec(PerfectGas(gamma=1.25, R=350.0), throat_radius=0.05, exit_mach=3.0)
result = design_mln(spec, store_net=True)

print(result.summary())          # length, area ratio, wall angles, Cf, Isp
result.export_csv("wall.csv")    # x, r, θ, M along the wall
result.plot()                    # characteristic net + wall dashboard
```

Or from the shell, with no Python at all:

```bash
rockmoc design --type rao --Me 3 --gamma 1.25 --Rt 50 --in-units mm --export csv,dxf -o out
```

---

## Table of contents

- [**How to use (full guide)**](https://github.com/shanthoshkv/rockmoc/blob/main/docs/how_to_use.md) ← start here if you are new
- [**Project website**](https://aboutkvs.vercel.app/rockmoc.html) — interactive gallery, validation, API overview
- [What rockmoc is](#what-rockmoc-is)
- [What's new](#whats-new-in-v110)
- [Real-gas nozzle flow](#real-gas-nozzle-flow)
- [Nozzle types](#nozzle-types)
- [Capabilities](#capabilities)
- [Install](#install)
- [Quickstart](#quickstart)
- [Dark plots & post-solve dashboard](#dark-plots--post-solve-dashboard)
- [Validation](#validation)
- [API map](#api-map)
- [Assumptions & limits](#assumptions--limits)
- [Project layout](#project-layout)
- [CLI](#cli)
- [References](#references)
- [Contributing / release checklist](#contributing--release-checklist)
- [Citing rockmoc](#citing-rockmoc)
- [License](#license)

> **New to rockmoc?** Start here:  
> - **[Project website](https://aboutkvs.vercel.app/rockmoc.html)** — figures, validation, and overview  
> - **[How to use (full guide)](https://github.com/shanthoshkv/rockmoc/blob/main/docs/how_to_use.md)** — install, first design, student helpers, FAQ  
> - **[Jupyter tutorials](https://github.com/shanthoshkv/rockmoc/tree/main/examples/notebooks)** — MLN, compare, altitude, NASA planar  
> - **[Homework problems](https://github.com/shanthoshkv/rockmoc/blob/main/docs/student_problems.md)**  
> - **[Glossary & symbols](https://github.com/shanthoshkv/rockmoc/blob/main/docs/glossary.md)**  

---

## What rockmoc is

rockmoc is a **library + CLI** for *preliminary-to-production-engineering* nozzle contour design using the **method of characteristics**, not a full CFD solver.

It is built for:

- Propulsion students and researchers who need **reproducible MOC contours**
- Rocket teams who want **MLN / TIC / Rao / aerospike** options in one package
- Pipelines that export walls to **CAD / CFD** and attach **CEA / Cantera / CoolProp** γ later

**Coordinate system:** SI meters; geometric throat at \(x = 0\), wall radius \(r = R_t\); API angles in **radians** (summaries often print degrees).

---

## What's new in v1.1.0

- `design_engine`: thrust chamber from propellants and thrust, with frozen, equilibrium or finite-rate chemistry, wall heat flux, friction loss and an Isp uncertainty budget.
- Advanced nozzles: contour optimiser, dual-bell, expansion-deflection, linear plug, scarfed nozzle, spike off-design.
- New measured-data checks (NASA thrust and heat transfer, RL10A-3-3A Isp): 95 of 95 gated checks pass. OpenFOAM: 309 of 318.

The advanced nozzles and jet estimates are experimental. Full list in [CHANGELOG.md](https://github.com/shanthoshkv/rockmoc/blob/main/CHANGELOG.md).

## What changed in v1.0.0

v1.0.0 is the **OpenFOAM validation release** (first stable release; 0.10.0 on PyPI is the same code). 45 CFD cases (`cfd_validation/`) compared rockmoc against `rhoCentralFoamAxi`, and the disagreements turned into fixes:

- One geometric exit-loss factor instead of two (the divergence loss was counted twice, 1.6–3.8 % low on Isp).
- Rao TOP angle trend corrected, true quadratic-Bézier parabola; Rao TOC built at its target length.
- Ideal/TIC throat arc resampled (no 3–6° kinks in exported walls).
- Separation evaluated on the real wall pressure, Kalt–Badal recovery by default.
- Boundary-layer loss charged as the exit control volume, not as ∫τ_w dA.
- Kliegel–Levine throat start line up to Rc/Rt = 4; planar MLN wall rebuilt from the characteristic network; CLI default `-n` 80.

Result: Isp within **0.06 %** of CFD for MLN, ideal and production nozzles (TIC 0.14 %), and within 0.25 % for cones and Rao bells. 291 of 333 gated checks passed at release (309 of 318 after the v1.1.0 reruns). See [Against OpenFOAM](#against-openfoam-45-cfd-cases-309-of-318-gated-checks-pass) and [CHANGELOG.md](https://github.com/shanthoshkv/rockmoc/blob/main/CHANGELOG.md).

**v1.0.1:** the aerospike got its own CFD tier. Four annular-spike cases (design point, under- and overexpanded, 25 % truncated) run in OpenFOAM with the ambient air included. See [Aerospike against OpenFOAM](#aerospike-against-openfoam-t5).

Older release notes (v0.8 boundary layer and throat rebuild, v0.9 sweeps and units) are in [CHANGELOG.md](https://github.com/shanthoshkv/rockmoc/blob/main/CHANGELOG.md).

## Real-gas nozzle flow

A constant-γ gas cannot follow a LOX/RP-1 expansion: γ goes from about 1.14 at the throat to 1.2–1.3 at the exit, and the molecular weight changes with it. `--propellants LOX/RP1 --of 2.4 --pc 7e6` now builds an expansion table straight from RocketCEA (equilibrium by default, `--gas-model frozen` for composition frozen at the throat). γ, T, ρ, a and the Prandtl–Meyer angle all come from that table, and the MOC, area ratio, Cf and Isp all see the same gas.

Same design (ε = 25, LOX/RP-1, 70 bar, O/F 2.4, 80 characteristics):

| Gas model | Exit Mach | L / R<sub>t</sub> | Isp vac |
|-----------|----------:|------------------:|--------:|
| constant γ (throat value, 1.142) | 3.656 | 23.3 | 350.1 s |
| **equilibrium** (real gas) | 3.785 | 24.0 | **346.4 s** (RocketCEA: 346.4 s) |
| frozen at throat | 4.042 | 25.5 | 332.8 s |

The constant-γ gas overstates equilibrium Isp by about 1 % and puts the exit Mach and the wall length in the wrong place. Real engines sit between frozen and equilibrium, so `--vary gas_model=frozen,equilibrium` gives the bracket.

How it was checked: exit Mach, Isp (within 0.1 %) and c\* (1e-5) reproduce RocketCEA's own numbers, and an independent Cantera expansion of LOX/LH2 agrees on exit temperature (within 0.5 %) and exit velocity (within 0.15 %).

### Boundary layer and throat

| Boundary layer (δ\* wall offset) | Transonic data line by Rc/Rt |
|:--:|:--:|
| ![Boundary layer wall offset](https://raw.githubusercontent.com/shanthoshkv/rockmoc/main/docs/images/boundary_layer.png) | ![Sauer throat initial line](https://raw.githubusercontent.com/shanthoshkv/rockmoc/main/docs/images/throat_ivl.png) |
| δ\* now starts from the chamber inlet instead of zero at the throat, so the wall offset already has a physical value where the flow goes sonic. | The throat initial line depends strongly on Rc/Rt. This is why one method cannot cover the whole range, and why v0.8.0 picks Hall, Kliegel–Levine or Euler by curvature. |

---

## Nozzle types

| Type | Function(s) | Geometry | Typical use |
|------|-------------|----------|-------------|
| **Planar MLN** | `design_planar_mln_nasa` | 2D sharp-throat minimum-length, uniform exit | Turbine nozzles, educational MOC, NASA TM-X-1502 parity |
| **Axisym MLN** | `design_mln` | Axisymmetric sharp-throat minimum-length bell | Short high-ε vacuum stages, upper stages |
| **Ideal** | `design_ideal` | Circular throat arc + elongated canceling region | Full-length “ideal” contoured bell reference |
| **TIC** | `design_tic` | Truncated ideal contour (`truncate_fraction`) | Flight trade: length vs performance |
| **Rao TOP** | `design_rao` | Thrust-optimized parabolic / engineering TOP | Industry-standard compact high-thrust bells |
| **Rao TOC** | `design_rao_toc`, `design_rao_control` | Length-referenced / control-surface TOC variants | Advanced TOP–TOC studies |
| **Conical** | `design_conical` | Constant half-angle wall (default **15°**) | Textbook baseline vs MOC / TOP |
| **Aerospike (full)** | `design_spike` | Annular plug (Lee / Vernacchia) | Altitude-compensating engines |
| **Aerospike (truncated)** | `design_spike_truncated`, `truncated_spike_with_base` | Truncated spike + base pressure models | Practical plug nozzles |
| **Spike + cowl** | `design_spike_with_cowl`, `design_primary_cowl` | Primary cowl + spike stack | Integrated aerospike packages |
| **Production package** | `design_production` | Any of MLN/ideal/TIC/Rao + BL + field Cf + UQ | Recommended “ship the design” path |

### Contour family (same Me, γ)

Typical length ordering at fixed design point:

```text
MLN  <  Rao TOP (~0.8 × 15° cone)  ≲  TIC (e.g. 80% ideal)  <  Ideal
(+ conical 15° as length/angle baseline)
```

Use `compare_nozzle_designs(spec)` (includes cone by default) then:

```python
cmp = compare_nozzle_designs(spec)
print(cmp.to_markdown())   # lab report
cmp.to_csv("compare.csv")
```

**Student helpers:** `DesignSpec.student`, `example_gas`, `result.report()`, `result.lab_report()`, `explainer("mln")`, `KNOWN_LIMITS` — see [how to use](https://github.com/shanthoshkv/rockmoc/blob/main/docs/how_to_use.md#9-student-helpers-reports-gases-tables-cone).

---

## Capabilities

### Design & mesh

- **Axisymmetric MOC** unit processes (interior / axis / wall) with geometric source terms (Zucrow–Hoffman style)
- **Planar NASA MOC** (TM-X-1502): θ_max = ν_e/2, y_e = A/A*, mesh Δν control
- Dense defaults for accuracy (`n_characteristics` ~ 160, planar Δν down to 0.1°)
- Mesh studies: `mesh_convergence_planar`, `mesh_convergence_axisym`
- Optional **strict canceling wall** + robust schedule fallback
- **Isotropic area match** so geometric ε tracks 1-D A/A*(Me) without warping wall angles

### Thermochemistry

| Backend | Install | Role |
|---------|---------|------|
| `PerfectGas` | core | Constant-γ isentropic / PM |
| `VariableGammaGas` + expansion tables | core | Multi-γ along M (chamber → throat → exit) |
| **Real gas** (`build_cea_table`) | `pip install rocketcea` | Equilibrium / frozen γ(T), ρ, a, ν(M) from RocketCEA; default with `--propellants` |
| RocketCEA (constant-γ) | `pip install rockmoc[cea]` | Single frozen throat γ, R, Tc (`--gas-model perfect`) |
| Cantera | `pip install rockmoc[cantera]` | Equilibrium / frozen mixtures |
| CoolProp | `pip install rockmoc[coolprop]` | Pure-fluid properties |

### Accuracy stack (production)

`design_production(...)` chains:

1. Fine MOC design (MLN / ideal / TIC / Rao)  
2. Expansion table (perfect-gas or multi-γ)  
3. Sauer-style **throat IVL** metadata  
4. Optional **BL δ\*** wall growth (TM-X-2343 spirit)  
5. **Field-integrated Cf / Isp** on the exit station  
6. Altitude off-design sweep  
7. Optional **mesh certificate / UQ** hooks  

### Performance & analysis

- 1-D ideal \(C_F\), \(I_{sp}\) (Sutton form)
- Exit-plane **divergence / kinetic** efficiencies (θ_e-based — no false wall-history penalty)
- `off_design_altitude_sweep` with ISA-style \(p_a(h)\)
- OF / γ / ε design **sweeps** for trade plots
- Monte Carlo / one-at-a-time sensitivity / mesh certificate

### Plotting (optional `rockmoc[plot]`)

Dark aerospace theme:

- Nozzle contour (mirrored walls, metrics box, wall-angle colormap)
- **MOC field**: C+, C−, expansion fan, canceling C−, wall nodes
- Wall profiles r(x), θ(x), M(x)
- Mach & p/p_c along wall
- Performance vs altitude
- O/F, γ, ε sweeps
- Family overlay + comparison bars
- Aerospike contour
- BL inviscid vs corrected

```python
result = design_mln(spec, store_net=True)
result.plot()                              # display dashboard
result.plot(show=False, save_dir="out")    # optional PNG save
```

### Export

```python
result.export_csv("wall.csv")
result.export_json("wall.json")
result.export_contour("wall.txt", n=200, units="mm")   # .csv or .txt, chosen point count
result.performance(pc=7e6, Tc=3600.0, pa=0.0)          # Cf, Isp, thrust, mdot
# Contour also: result.contour.export_csv / export_json
```

---

## Install

### From PyPI

```bash
pip install rockmoc
pip install "rockmoc[plot]"       # figures (CLI needs no extra)
pip install "rockmoc[fast]"       # Numba-compiled MOC kernels
pip install "rockmoc[viz]"        # interactive Plotly field
pip install "rockmoc[all]"        # all optional extras
```

### From GitHub

```bash
pip install "git+https://github.com/shanthoshkv/rockmoc.git"
```

### From a clone (development)

```bash
git clone https://github.com/shanthoshkv/rockmoc.git
cd rockmoc
pip install -e ".[plot,dev]"

# Optional chemistry stacks
pip install -e ".[cea]"
pip install -e ".[cantera]"
pip install -e ".[coolprop]"
```

**Requirements:** Python ≥ 3.10, NumPy ≥ 1.24, SciPy ≥ 1.10.

Publishing notes for maintainers: see [PUBLISH.md](https://github.com/shanthoshkv/rockmoc/blob/main/PUBLISH.md).

---

## Quickstart

For a slower, more detailed tour (inputs, mesh, exports, FAQ), see the **[full how-to guide](https://github.com/shanthoshkv/rockmoc/blob/main/docs/how_to_use.md)** or the **[project website](https://aboutkvs.vercel.app/rockmoc.html)**.

### Axisymmetric MLN

```python
from rockmoc import PerfectGas, DesignSpec, design_mln

gas = PerfectGas(gamma=1.25, R=350.0)
spec = DesignSpec(
    gas=gas,
    throat_radius=0.05,      # m
    exit_mach=3.0,           # or area_ratio=... or pressure_ratio=...
    n_characteristics=80,
)
result = design_mln(spec, store_net=True)
print(result.summary())
result.export_csv("mln_wall.csv")
result.plot(show=True)       # needs rockmoc[plot]
```

### Ideal, TIC, Rao

```python
from rockmoc import design_ideal, design_tic, design_rao, DesignSpec, PerfectGas

spec = DesignSpec(PerfectGas(1.25), throat_radius=0.05, exit_mach=3.0, n_characteristics=64)

ideal = design_ideal(spec)
tic   = design_tic(DesignSpec(PerfectGas(1.25), throat_radius=0.05, exit_mach=3.0,
                              n_characteristics=64, truncate_fraction=0.80))
rao   = design_rao(spec, length_fraction=0.80)
```

### NASA planar MLN (TM-X-1502 sample)

```python
from rockmoc import design_planar_mln_nasa

# Paper sample: Me = 4.05, γ = 1.36
r = design_planar_mln_nasa(4.05, 1.36, dnu_deg=0.1, throat_half_height=0.05)
print(r.summary())
r.contour.export_csv("planar_mln.csv")
```

### Aerospike

```python
from rockmoc import design_spike, design_spike_truncated

spike = design_spike(
    Pc=5e6, Tc=3200.0, gamma=1.25, molar_mass=22.0,
    Re=0.15, expansion_ratio=25.0, Pa=0.0, n_points=5000,
)
print(spike.summary())
trunc = design_spike_truncated(spike, length_fraction=0.25)
```

Runnable version: [`examples/aerospike.py`](https://github.com/shanthoshkv/rockmoc/blob/main/examples/aerospike.py).

> **Experimental (unreleased):** the engine, advanced-nozzle and jet modules below are checked by unit tests and the correlation comparisons noted, but are not yet validated against CFD or measured data the way the nozzle designers are.

### Whole thrust chamber + regen heat load

```python
from rockmoc import PerfectGas, design_engine

e = design_engine(50e3, pc=5e6, Tc=3300.0, gas=PerfectGas(gamma=1.2, R=360.0),
                  exit_mach=3.0, coolant_mdot=4.0, coolant_cp=2500.0)
e["throat_radius"], e["chamber"], e["q_max_W_m2"], e["coolant_dT"][-1]
# throat sized for 50 kN, chamber from L*, Bartz heat flux along the wall, coolant ΔT
```

### Optimiser and advanced nozzles

```python
from rockmoc import (PerfectGas, DesignSpec, design_rao, optimize_contour, design_dual_bell,
                     design_expansion_deflection, design_linear_plug, scarf_nozzle)
g = PerfectGas(gamma=1.2, R=360.0)

# best truncated-ideal contour under a length (m) or wall-mass (kg) limit
best = optimize_contour(g, 0.05, pc=5e6, Tc=3300.0, constraint="mass", limit=3.0)

db = design_dual_bell(g, 0.05, base_mach=3.0, area_ratio=40.0, pc=7e6)
db["pa_transition"], db["cf"](101325.0), db["cf"](0.0)       # mode switch, SL / vac Cf

ed = design_expansion_deflection(g, throat_area=7.85e-3, deflector_radius=0.08, area_ratio=25.0)
plug = design_linear_plug(g, area_ratio=10.0, throat_height=0.01)   # planar aerospike ramp
s = scarf_nozzle(design_rao(DesignSpec(g, throat_radius=0.05, exit_mach=3.0)),
                 scarf_deg=15.0, pc=5e6, Tc=3300.0)           # thrust, side force, vector angle
```

How they are computed:

- **Optimiser:** truncated-ideal (`family="tic"`) or Rao control-surface (`family="rao_control"`, the variational optimum) walls. Thrust is integrated over the MOC exit characteristic minus boundary-layer friction. Mass uses hoop-stress wall thickness t = SF·p·r/σ. A grid search is followed by a Nelder–Mead refinement.
- **Dual bell:** the extension is a true constant-pressure wall from an axisymmetric MOC with a centred lip fan (`rockmoc.moc.cp_boundary`, second-order converged). Cf in each mode comes from wall-pressure integration, and the mode switch from Schmucker (or another) separation criterion.
- **Engine and cooling (`design_engine`):**
  - Chamber volume solves V = L*·A<sub>t</sub> exactly, with the cone and arcs counted.
  - Gas-side heat transfer uses Bartz or a boundary-layer-integral Stanton number.
  - Optional gas radiation and soot resistance. Gas radiation uses a weighted-sum-of-gray-gases H₂O/CO₂ emissivity (Beer–Foster–Siddall / Taylor–Foster) over a 0.95·D beam length.
  - The coolant march couples gas film, wall and finned channel (Sieder–Tate, Dittus–Boelter or Taylor), with a Colebrook pressure drop and CoolProp properties.
  - Channel curvature is handled with the Niino [Re·(D<sub>h</sub>/2R<sub>c</sub>)²]<sup>±0.05</sup> factor.

- **Lip-fan nozzles off design (linear plug, aerospike via `spike_off_design`, E-D):**
  - When overexpanded, an MOC march of the lip fan and the free jet boundary at p<sub>a</sub> (`rockmoc.moc.plume`) captures the wall recompression.
  - Truncated bases and the E-D wake use an open/closed-wake base-pressure model.
  - The aerospike at p<sub>a</sub> = 3 p<sub>e</sub> gives Cf 1.409 against OpenFOAM 1.422, where the fixed-wall model gave 1.332.
- **E-D wall:** the Lee/Angelino lip-fan mass balance, mirrored. Design-point Cf equals 1-D theory to 1e-4.
- **Scarf:** an exact inviscid control volume while the scarf plane is a supersonic outflow surface. The code checks that and warns when it isn't.

Limits:

- Shocks are smeared into isentropic recompression.
- The base-pressure constants `k_open` and `k_closed` default to 1. Calibrate them from test or CFD data; the truncated spike in T5 measured p<sub>b</sub>/p<sub>a</sub> = 1.21.
- Only the aerospike has a CFD tier.

### Jet shock cells

```python
from rockmoc import jet_estimates, jet_map

jet_estimates(NPR=5.5, Me=1.5)                    # Mj, Dj, Prandtl–Pack cell length, Crist Mach disk, RR/MR
m = jet_map(5.5, 1.5)                             # axisymmetric Euler (MUSCL-HLL): M, p fields + cell_x, mach_disk_x
```

Jet extras: real exit profile,
hot/foreign jet (`gamma_j`, `R_ratio`, `T0_ratio`), coflow `M_inf`, mixing-length shear layer with
convective-Mach correction, nozzle-separation flag, `jet_grid_study` (Roache GCI). Shared solver:
`rockmoc.euler` (MUSCL-HLLC, two-gas). OpenFOAM SST jets: `cfd_validation/t7.py`.

Checks: cone shock vs NACA 1135, von Neumann angle vs Ben-Dor, cell length vs Prandtl–Pack (≈3 %),
Mach disk vs Crist (2 %). Empirical knobs (bleed `Q`, buzz fraction) need calibration against data.

### Production pipeline (recommended)

```python
from rockmoc import PerfectGas, DesignSpec, design_production

prod = design_production(
    DesignSpec(PerfectGas(1.25), throat_radius=0.05, exit_mach=3.0),
    kind="mln",                      # mln | ideal | tic | rao
    apply_bl=True,
    multi_gamma=(1.25, 1.22, 1.18), # optional γ_c, γ_t, γ_e
    pc=5e6,
    Tc=3200.0,
)
print(prod.summary())
prod.plot(show=False, save_dir="figures")
# prod.design.contour  — inviscid wall
# prod.bl.corrected    — BL-grown wall
# prod.field           — field Cf / Isp
```

### Fair comparison

```python
from rockmoc import DesignSpec, PerfectGas, compare_nozzle_designs

cmp = compare_nozzle_designs(
    DesignSpec(PerfectGas(1.25), throat_radius=0.05, exit_mach=3.0, n_characteristics=40)
)
print(cmp.summary_table())
```

### Chemistry-backed gas (optional)

```python
from rockmoc.thermo.rocketcea_backend import RocketCEAGas  # rockmoc[cea]

cea = RocketCEAGas(ox="LOX", fuel="LH2", of_ratio=5.0, Pc_psia=500.0)
gas = cea.solve()  # PerfectGas-like with frozen throat γ, R
```

---

## Dark plots & post-solve dashboard

```bash
pip install -e ".[plot]"
py -3.12 tests/generate_all_graphs.py   # writes tests/graphs/*.png
```

| Figure family | Contents |
|--------------|----------|
| Contour | Mirrored wall, throat/exit markers, metric box |
| MOC field | C+/C−, fan, canceling C−, wall & axis nodes |
| Wall profiles | r(x), θ(x), M(x) |
| Thermo edge | M(x) and p/p_c(x) |
| Altitude | C_F and I_sp vs h |
| Sweeps | O/F, γ, ε |
| Family | Overlay + bar comparison |
| Aerospike | Spike + lip radius |
| BL | Inviscid vs δ*-corrected wall |

Saving is always optional (`save_dir=None` → display only).

---

## Validation

rockmoc ships an offline, literature-anchored validation campaign. There are two layers:

1. **Identity and consistency checks** (the "deep" campaign below): PM and isentropic tables, mass conservation, closed-form Cf. These prove the equations are coded right.
2. **Comparison against published data** (new in v0.8.0): measured thrust, engine Isp, wall heat transfer, wall pressures, boundary-layer thicknesses, contour angles and tabulated nozzle geometries from NASA reports. These prove the physics lands where real nozzles land.

The second layer is the one that matters for trust, so it is spelled out first.

### Against published data: 95 gated checks, all passing

Every row has a reference value, a tolerance and a source. Tolerances are set from the reference's own uncertainty (chart-read error, measurement band), not tuned until things pass. Full table with every number: [docs/validation_experimental.md](https://github.com/shanthoshkv/rockmoc/blob/main/docs/validation_experimental.md).

| Nozzle / model | Checks | Reference | What it shows |
|----------------|-------:|-----------|---------------|
| **Measured thrust** | 16 | NASA TN D-293, cold-air tests of three cut-back MOC nozzles (M 5.02 / 5.82 / 6.85) and a 15° cone at ε = 10, 15, 20, 25 | Vacuum thrust coefficient C_M from the full chain (MOC wall, direct-MOC divergence loss, integral-BL friction) within **±0.5 %** for the MOC nozzles and −0.4 to −0.8 % for the cone; the test's own accuracy is ±0.5 %. |
| **Engine Isp** | 1 | RL10A-3-3A, LOX/LH2, O/F 5.0, Pc 475 psia, ε 61 (NASA NTRS 20140011176) | `design_engine(chemistry="kinetic")` gives **444.6 ± 5.1 s** against the rated 444.4 ± 2.5 s. Frozen (441.8 s) and equilibrium (447.8 s) bracket it (informational). |
| **Wall heat transfer** | 4 | NASA TN D-6594, measured h along the 30°–15° cone at two pressures | Energy-integral Stanton method: throat h within 12–14 %, rms log error 0.22–0.23 over 19 stations. Closed-form Bartz shown as informational (+41 % at the throat). |
| **Axisymmetric MLN** | 27 | Zebbiche tables 5.42–5.47, γ = 1.402, Me = 1.5 … 6 | Length L/r\* within **0.03 %** across the whole Mach range, exit radius r_e/r\* exact to the printed digits, corner angle within 0.05°, max wall angle within 0.05°. Plus 3 mass-conservation rows at γ = 1.2 / 1.4. |
| **Conical, boundary layer** | 11 | NASA TN D-5377, adiabatic and cooled inlets, three stations each | Momentum thickness θ and displacement thickness δ\* against measured profiles. Errors run 1–30 %, inside the tolerance set by each measured band. |
| **Rao TOC (MOC)** | 10 | NASA SP-8120 chart and TM-107285 Rao-code bell | Nozzle-inlet and exit wall angles within 1.1° of the chart at ε = 10, 20, 40, 70. Whole 46-point wall of the TM-107285 bell within 0.4 % of r_e. |
| **Aerospike** | 6 | Angelino centred-fan plug, γ = 1.2 and 1.4 | Plug length L/r_e matches to the printed digits, wall radius matches to ~1e-6. |
| **Throat** | 8 | TN D-5377 (Hall), Cuffel 1969 (Kliegel–Levine, 2-D Euler) | Wall pressure within 1.2 % (Hall, Rc/Rt = 2.01). At Rc/Rt = 0.625: axis Mach 0.79 (KL) and 0.82 (Euler) vs 0.8, Cd 0.982 vs 0.985. |
| **Conical, wall pressure** | 3 | TN D-5377 Table I | 1-D p_w/p0 within 1–17 % along the cone. |
| **Kinetics** | 3 | NASA CEA via RocketCEA | Shifting-equilibrium Isp 468.4 s vs 468 s. Zero-rate limit equals frozen, fast-rate limit equals shifting. |
| **Separation** | 3 | RocketCEA separated Cf | Kalt–Badal recovery Cf matches to 1e-6 for three (γ, ε, p0/pa) cases. |
| **Internal shocks** | 2 | Frey et al., EUCASS 2017 | Shock detected in the TOP parabola, correctly absent in the ideal contour. |
| **Two-phase** | 1 | Equilibrium-mixture limit | With particle diameter → 0 the lag model returns Isp ratio 1.000. |

![Wall properties along the ideal nozzle](https://raw.githubusercontent.com/shanthoshkv/rockmoc/main/docs/images/wall_properties.png)

#### Where it does not match, and why that is in the table

Eight additional rows are **informational**: they are printed, compared and explained, but they do not gate the build, because the mismatch is a known limit of the model and not a bug.

- **Sauer, tight throat.** At Rc/Rt = 0.625 first-order Sauer reads axis Mach 0.56 against 0.8 measured (−29 %). That is the whole reason Kliegel–Levine and the Euler solver exist.
- **Sauer vs Hall at Rc/Rt = 2.01.** Sauer is 5–6 % low on wall pressure; Hall is within 1 %. The code picks Hall there.
- **Cooled-wall δ\*.** Near the cold inlet δ\* is almost zero (thick thermal layer), so a relative error against the measured value is not meaningful.
- **Conical near the arc/cone tangency** (ε = 1.9): 1-D theory misses the 2-D flow by about 6 %.
- **Cuffel internal shock location.** The reference is where the shock meets the centreline; the detector finds the crossing near the axis, 14 % earlier.
- **Two-phase loss.** 1.3 % off a typical 2–4 % rule of thumb. This is a plausibility check only; the Hermsen / SPP correlations are not verified here.
- **Heat-flux peak just past the throat.** The integral method is 1.3–1.5× high at x/d\* = 0.1–0.3 (TN D-6594). Flow acceleration is not the cause: the acceleration parameter is small there, and the error is larger at the higher pressure. No published correction applies, so none is fitted.
- **D-293 wall angles at each cut** are 0.1–1° below the report's walls (2° at M 5.02, ε 25), which include a boundary-layer displacement correction.

Not in the table: the `jet.py` Euler jet puts the Mach disk of a sonic jet within 0.3 % of Ashkenas–Sherman at NPR 10, but 28 % (NPR 20) and 42 % (NPR 40) upstream, in runs that did not converge in 12 flow-throughs. Treat `jet.py` Mach-disk positions above NPR ≈ 10 as unvalidated.

Two limits worth stating plainly: the separation rows are **code-to-code** (against RocketCEA, not a hot-fire test), and the axisymmetric MLN only has a published reference for the geometry, so the three mass-conservation rows are consistency checks, not data.

Regenerate the table yourself:

```bash
python -m rockmoc.validate.experimental
```

### Against OpenFOAM: 45 CFD cases, 309 of 318 gated checks pass

Each case designs a nozzle with rockmoc, meshes the wall (2.5° wedge, planar slab for 2-D) and runs `rhoCentralFoamAxi` (OpenFOAM v2412, k-ω SST + wall functions where viscous). The CFD is then reduced to the same quantities rockmoc predicts. Driver, case builder and comparison live in [`cfd_validation/`](https://github.com/shanthoshkv/rockmoc/blob/main/cfd_validation/); findings in [`validation/FINDINGS.md`](https://github.com/shanthoshkv/rockmoc/blob/main/validation/FINDINGS.md); **every one of the 813 check rows** (309 PASS, 9 FAIL, 495 informational) in [docs/validation_cfd.md](https://github.com/shanthoshkv/rockmoc/blob/main/docs/validation_cfd.md).

![rockmoc characteristic net vs OpenFOAM Mach field, MLN Me = 3](https://raw.githubusercontent.com/shanthoshkv/rockmoc/main/docs/images/cfd_t1_mln_M3.png)

| ![Ideal nozzle](https://raw.githubusercontent.com/shanthoshkv/rockmoc/main/docs/images/cfd_t1_ideal_M3.png) | ![Rao 80 %](https://raw.githubusercontent.com/shanthoshkv/rockmoc/main/docs/images/cfd_t1_raoctl_80.png) |
|---|---|

![Isp error across cases](https://raw.githubusercontent.com/shanthoshkv/rockmoc/main/docs/images/cfd_isp_error.png)

Headline numbers (Isp error = CFD / rockmoc − 1, vacuum):

- MLN (Me 2–5, γ 1.15–1.4, n 10–80), ideal, TIC, production: **|error| ≤ 0.06 %** (TIC 60 % 0.14 %).
- Rao TOP 60/80/100 %: **−0.02 to −0.06 %**; Rao TOC 80 % −0.03 %; Rao control 80 % −0.12 %.
- Cones 10° / 15°: **+0.17 / +0.24 %**, mesh independent (coarse, medium, fine within 0.01 %).
- Full nozzles with chamber and converging section: Isp −0.04 to +0.05 %, Cd within 0.001 of rockmoc (0.983–0.996).
- Cuffel 1969 (Rc/Rt = 0.625): Cd CFD 0.981, rockmoc 0.982, measured 0.985; Isp +0.39 %.
- Frozen LOX/RP-1 real gas: −0.03 %. Viscous BL-corrected production bell: +0.13 %.
- Sea-level separation, Rao 80 % at 1 MPa: Cf +0.17 %; cone 15° at 1 MPa: ε_sep 4.00 vs 3.90.

The 9 failing gates: 6 are the MLN with only 10 characteristics (centre-line rms and field flow angle; n ≥ 20 passes), and 3 are the CFD cooled-wall run of TN D-5377 (momentum thickness 39–45 % low, and a mass imbalance above its limit, so that run may not be steady).

The move from 291/333 to 309/318 is partly a gate change: the centre-line **max** Mach error of MLN and ideal nozzles is now informational (11 former fails, 4 former passes), because it is a single-cell CFD focusing peak. The rms gates still apply. Of the rest, 23 former fails pass after reruns and comparison fixes, and 1 check newly fails.

The equilibrium-designed wall in frozen-gas CFD (−3.91 %) is a bound, not a match. The aerospike has its own tier below. Not covered: two-phase, finite-rate chemistry in CFD. The figures above are from the first v2 campaign.

Per case (sign: CFD / rockmoc − 1; `–` = not applicable; the three `t4_sep_*` rows report sea-level thrust Isp, which is separated and not comparable to the vacuum design Isp; the full-report PDF is generated by `cfd_validation/make_validation_report.py`):

| case | tier | description | Isp rockmoc [s] | Isp CFD [s] | Isp err [%] | tol [%] | exit M (CFD) | Cd CFD | Cd rockmoc | axis M rms | field M rms | gated pass/fail |
|---|---|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| `t1_cone_10` | T1 | Conical 10 deg Me=3 | 276.43 | 276.91 | +0.174 | 1.0 | 2.996 | – | – | 0.0535 | – | 2/0 |
| `t1_cone_15` | T1 | Conical 15 deg Me=3 | 273.80 | 274.45 | +0.237 | 1.0 | 2.990 | – | – | 0.0936 | – | 2/0 |
| `t1_cone_15_coarse` | GCI | Conical 15 deg Me=3 [coarse] | 273.80 | 274.43 | +0.229 | 1.0 | 2.990 | – | – | 0.0919 | – | 2/0 |
| `t1_cone_15_fine` | GCI | Conical 15 deg Me=3 [fine] | 273.80 | 274.43 | +0.231 | 1.0 | 2.991 | – | – | 0.0958 | – | 2/0 |
| `t1_ideal_M3` | T1 | Ideal (gradual) Me=3 | 278.55 | 278.54 | -0.003 | 0.5 | 3.000 | – | – | 0.0083 | 0.0053 | 12/0 |
| `t1_mln_M2` | T1 | MLN Me=2 g=1.22 | 241.08 | 241.14 | +0.025 | 0.5 | 2.001 | – | – | 0.0062 | 0.0031 | 12/0 |
| `t1_mln_M3` | T1 | MLN Me=3 g=1.22 | 278.55 | 278.51 | -0.013 | 0.5 | 2.999 | – | – | 0.0067 | 0.0038 | 12/0 |
| `t1_mln_M3_coarse` | GCI | MLN Me=3 g=1.22 [coarse] | 278.55 | 278.50 | -0.016 | 0.5 | 2.998 | – | – | 0.0066 | 0.0045 | 12/0 |
| `t1_mln_M3_fine` | GCI | MLN Me=3 g=1.22 [fine] | 278.55 | 278.50 | -0.015 | 0.5 | 2.999 | – | – | 0.0060 | 0.0032 | 12/0 |
| `t1_mln_M4` | T1 | MLN Me=4 g=1.22 | 303.84 | 303.78 | -0.023 | 0.5 | 3.996 | – | – | 0.0061 | 0.0044 | 12/0 |
| `t1_mln_M5` | T1 | MLN Me=5 g=1.22 | 320.12 | 320.01 | -0.034 | 0.5 | 4.992 | – | – | 0.0062 | 0.0046 | 12/0 |
| `t1_mln_g1.15` | T1 | MLN Me=3 g=1.15 | 296.27 | 296.20 | -0.022 | 0.5 | 2.999 | – | – | 0.0066 | 0.0038 | 12/0 |
| `t1_mln_g1.4` | T1 | MLN Me=3 g=1.4 | 223.77 | 223.77 | -0.003 | 0.5 | 2.999 | – | – | 0.0067 | 0.0041 | 12/0 |
| `t1_mln_n10` | T1 | MLN Me=3, 10 characteristics | 278.55 | 278.39 | -0.057 | 0.5 | 2.996 | – | – | 0.0245 | 0.0082 | 6/6 |
| `t1_mln_n20` | T1 | MLN Me=3, 20 characteristics | 278.55 | 278.49 | -0.022 | 0.5 | 2.998 | – | – | 0.0071 | 0.0042 | 12/0 |
| `t1_mln_n80` | T1 | MLN Me=3, 80 characteristics | 278.55 | 278.52 | -0.009 | 0.5 | 2.999 | – | – | 0.0063 | 0.0037 | 12/0 |
| `t1_planar_M2.4` | T1 | Planar MLN Me=2.4 g=1.4 (TM-X-1502) | 65.11 | 65.09 | -0.028 | 1.0 | 2.397 | – | – | 0.0705 | – | 4/0 |
| `t1_prod_mln` | T1 | Production MLN (n=120) Me=3 | 278.55 | 278.50 | -0.016 | 0.5 | 2.999 | – | – | 0.0061 | 0.0039 | 12/0 |
| `t1_rao_100` | T1 | Rao TOP 100% bell Me=3 | 276.69 | 276.58 | -0.040 | 1.0 | 3.013 | – | – | 0.1274 | – | 2/0 |
| `t1_rao_60` | T1 | Rao TOP 60% bell Me=3 | 263.36 | 263.31 | -0.019 | 1.0 | 2.969 | – | – | 0.1621 | – | 2/0 |
| `t1_rao_80` | T1 | Rao TOP 80% bell Me=3 | 272.85 | 272.68 | -0.064 | 1.0 | 3.011 | – | – | 0.1150 | – | 2/0 |
| `t1_rao_80_coarse` | GCI | Rao TOP 80% bell Me=3 [coarse] | 272.85 | 272.69 | -0.058 | 1.0 | 3.011 | – | – | 0.1147 | – | 2/0 |
| `t1_rao_80_fine` | GCI | Rao TOP 80% bell Me=3 [fine] | 272.85 | 272.74 | -0.042 | 1.0 | 3.012 | – | – | 0.1154 | – | 2/0 |
| `t1_raoctl_80` | T1 | Rao control-surface (MOC) 80% Me=3 | 274.67 | 274.33 | -0.123 | 0.5 | 3.015 | – | – | 0.0052 | 0.0026 | 11/0 |
| `t1_raotoc_80` | T1 | Rao TOC 80% Me=3 | 276.29 | 276.21 | -0.027 | 1.0 | 2.987 | – | – | 0.1322 | – | 2/0 |
| `t1_tic_60` | T1 | TIC 60% Me=3 | 275.64 | 275.26 | -0.138 | 0.5 | 2.911 | – | – | 0.0074 | 0.0050 | 11/0 |
| `t1_tic_80` | T1 | TIC 80% Me=3 | 278.03 | 278.01 | -0.008 | 0.5 | 2.984 | – | – | 0.0076 | 0.0052 | 11/0 |
| `t2_cuffel` | T2 | Cuffel 1969 45/15 deg cone, Rc/Rt=0.625, air | 69.31 | 69.58 | +0.391 | 1.0 | 3.475 | 0.9811 | 0.9817 | 0.1644 | – | 8/0 |
| `t2_d5377_inv` | T2 | NASA TN D-5377 30/15 cone, inviscid | – | 97.72 | – | – | 4.923 | 0.9959 | 0.9962 | 0.0568 | – | 3/0 |
| `t2_ideal_full` | T2 | Full ideal-contour nozzle Me=3 (throat arc Rc/Rt=1.5 both sides) | 278.55 | 278.63 | +0.028 | 1.0 | 3.003 | 0.9942 | 0.9944 | 0.0095 | 0.0048 | 15/0 |
| `t2_mln_full` | T2 | Full MLN Me=3 (real converging section, Rc/Rt=1.5) | 278.55 | 278.54 | -0.003 | 1.0 | 3.000 | 0.9943 | 0.9944 | 0.0228 | 0.0070 | 8/0 |
| `t2_rao80_rc0.625` | T2 | Full Rao 80% nozzle, upstream Rc/Rt=0.625 | 272.85 | 273.00 | +0.053 | 1.0 | 3.021 | 0.9833 | 0.9830 | 0.1053 | – | 5/0 |
| `t2_rao80_rc1` | T2 | Full Rao 80% nozzle, upstream Rc/Rt=1 | 272.85 | 272.87 | +0.008 | 1.0 | 3.017 | 0.9901 | 0.9902 | 0.1103 | – | 5/0 |
| `t2_rao80_rc2` | T2 | Full Rao 80% nozzle, upstream Rc/Rt=2 | 272.85 | 272.75 | -0.038 | 1.0 | 3.013 | 0.9962 | 0.9964 | 0.1136 | – | 5/0 |
| `t2_tic80_full` | T2 | Full TIC 80% nozzle Me=3 (throat arc Rc/Rt=1.5) | 278.03 | 278.07 | +0.014 | 1.0 | 2.986 | 0.9942 | 0.9944 | 0.0070 | 0.0048 | 14/0 |
| `t3_equil` | T3 | MLN designed with equilibrium CEA table, frozen-gas CFD (bound) | 322.71 | 310.09 | -3.912 | 0.5 | 3.238 | – | – | 0.0936 | 0.0589 | 0/0 |
| `t3_frozen` | T3 | MLN designed with frozen CEA table, frozen-gas CFD | 302.68 | 302.61 | -0.026 | 0.5 | 2.998 | – | – | 0.0066 | 0.0044 | 12/0 |
| `t3_perfect_contour` | T3 | MLN designed with perfect gas g=1.210, frozen-gas CFD | 297.14 | 303.02 | +1.977 | 0.5 | 3.010 | – | – | 0.0092 | 0.0040 | 0/0 |
| `t4_d5377_adiabatic` | T4 | TN D-5377 viscous, adiabatic-inlet wall temperature | – | 97.29 | – | – | 4.721 | 0.9928 | 0.9962 | 0.0587 | – | 9/0 |
| `t4_d5377_cooled` | T4 | TN D-5377 viscous, cooled-inlet wall temperature | – | 97.28 | – | – | 4.721 | 0.9930 | 0.9962 | 0.0587 | – | 6/3 |
| `t4_mln_inviscid_wall_visc` | T4 | MLN (no BL correction) viscous, pc=1 MPa: cost of skipping BL | 275.17 | 275.55 | +0.139 | 1.5 | 2.868 | – | – | 0.0078 | 0.0632 | 2/0 |
| `t4_prod_bl` | T4 | Production MLN with BL correction, viscous, pc=1 MPa | 276.09 | 276.45 | +0.133 | 1.5 | 2.896 | – | – | 0.0045 | 0.0341 | 4/0 |
| `t4_sep_cone15_pc1` | T4 | Sea-level separation cone15_pc1 | 273.80 | 188.29 | – | – | 1.445 | – | – | 0.0942 | – | 2/0 |
| `t4_sep_rao80_pc1` | T4 | Sea-level separation rao80_pc1 | 272.85 | 166.12 | – | – | 2.726 | – | – | 0.1176 | – | 2/0 |
| `t4_sep_rao80_pc1.5` | T4 | Sea-level separation rao80_pc1.5 | 272.85 | 200.18 | – | – | 2.953 | – | – | 0.1175 | – | 2/0 |

### Aerospike against OpenFOAM (T5)

An aerospike only makes sense with the outside air in the picture, so this tier meshes the spike, the base and a block of ambient around the jet (5-block wedge, inviscid `rhoCentralFoamAxi`). The design is the Lee/Vernacchia annular spike from `design_spike`: ε = 8, γ = 1.25, p<sub>c</sub> = 5 MPa, lip radius 50 mm, design exit Mach 3.25. Thrust is integrated over the throat and the spike wall, the same way rockmoc does it.

| Case | Ambient | Cf CFD | Cf rockmoc | ΔCf | Spike wall p error (median) | What it shows |
|---|---|--:|--:|--:|--:|---|
| Full spike, design point | p<sub>a</sub> = p<sub>e</sub> | 1.5603 | 1.5698 | **−0.61 %** | 2.4 % | Exit Mach 3.250 ± 0.067 against 3.250 designed: the contour does turn the flow axial |
| Full spike, underexpanded | 0.3 p<sub>e</sub> | 1.6418 | 1.6530 | **−0.68 %** | 2.2 % | Wall flow is unchanged, the plume just expands further outside |
| Full spike, overexpanded | 3 p<sub>e</sub> | 1.4224 | 1.3321 | **+6.8 %** | – | Altitude compensation: ambient pushes back onto the spike tail |
| 25 % truncated spike | p<sub>e</sub> | 1.5464 | 1.5467 | **−0.02 %** | 1.0 % | Base pressure 1.21 p<sub>a</sub> |

| Design point | Overexpanded (p<sub>a</sub> = 3 p<sub>e</sub>) |
|:--:|:--:|
| ![Spike wall, design point](https://raw.githubusercontent.com/shanthoshkv/rockmoc/main/docs/images/cfd_t5_spike_design.png) | ![Spike wall, overexpanded](https://raw.githubusercontent.com/shanthoshkv/rockmoc/main/docs/images/cfd_t5_spike_pa3.png) |

The overexpanded case is the interesting one. Downstream of x ≈ 0.6 R<sub>e</sub> the wall pressure climbs to several times the design value because the free jet boundary collapses toward the spike. That extra pressure is thrust, and it is exactly what makes an aerospike altitude-compensating. rockmoc keeps the design wall pressure at every ambient, so it **under-predicts overexpanded thrust by 6.8 %**. The error is on the conservative side, and it is now written down rather than hidden.

Limits: the mesh is coarse (8.5k cells), so wall Mach reads about 3 % low mid-spike. The truncated-spike match is partly luck. The base thrust rockmoc ignores (base area is about 21 % of the lip circle) roughly cancels that mesh lag. No open, tabulated hot-fire data for an annular plug was found, so this tier is code-to-code. Details are in [`cfd_validation/FINDINGS.md`](https://github.com/shanthoshkv/rockmoc/blob/main/cfd_validation/FINDINGS.md), and the cases are built by [`cfd_validation/spike.py`](https://github.com/shanthoshkv/rockmoc/blob/main/cfd_validation/spike.py).


### Identity and consistency campaign

### Run it

```bash
# Full unit + regression suite
pytest -q

# Deep multi-regime literature campaign → JSON / CSV / Markdown
py -3.12 tests/run_deep_validation.py
```

### Stored validation artifacts

| Path | Role |
|------|------|
| `tests/data/validation_catalog.json` | Reference targets, sources, tolerances |
| `tests/data/validation_results/validation_results.json` | Full ref vs solver |
| `tests/data/validation_results/validation_results.csv` | Flat table with **error_percent** |
| `tests/data/validation_results/validation_report.md` | Human-readable report |
| `tests/data/validation_results/sources.md` | Source index |
| [docs/validation.md](https://github.com/shanthoshkv/rockmoc/blob/main/docs/validation.md) / [validation_deep.md](https://github.com/shanthoshkv/rockmoc/blob/main/docs/validation_deep.md) | Methodology |

### Campaign snapshot (representative)

| Regime | Cases | What is checked | Typical error |
|--------|------:|-----------------|---------------|
| Isentropic / PM tables (γ=1.4) | 6 | ν, A/A*, pe/pc at M=1.5…5 | **≪ 0.02%** |
| Multi-γ round-trip | 5 | M→ν→M, M→A/A*→M | ~0 (machine) |
| NASA TM-X-1502 sample | 1 | θ_max=ν_e/2, y_e=A/A*, throat (0,1) | identity-level |
| NACA planar MLN suite | 5 | Me=2…4 design rules | ≪ 0.1% on rules |
| Axisym MLN multi-regime | 6 | ε vs 1-D, θ_e≈0, L/R_t band, diverging | ε match; θ_max ~4% vs planar half-ν by design |
| Rao TOP | 3 | L/L_15° cone, θ_n>θ_e, ε | few % on engineering L |
| Aerospike Lee | 2 | δ=π/2−ν_e, Me(ε), tip→0 | ≪ 1% identities |
| 1-D C_F (Sutton) | 5 | Closed-form C_F | ~0 |
| Family ordering | 1 | ideal > MLN; TIC < ideal; Rao compact | structural |

**Latest deep run:** **43/43 cases**, **170 metrics**, **12 cited sources**, median error ~0%, thermo table errors typically &lt; 0.02% (max ~4% only on documented axisym θ_max vs planar ν_e/2). That campaign predates v0.7.0's axisymmetric rebuild; the published-data table above is the current reference for axisymmetric MLN accuracy.

### Primary literature anchors (12)

1. **Anderson** — *Modern Compressible Flow* / γ=1.4 PM & isentropic tables  
2. **NACA Report 1135** (Ames, 1953) — compressible flow equations & tables  
3. **NASA TM-X-1502** — Vanco & Goldman (1968), planar sharp-edged MLN  
4. **NACA RM E8J12** — Shames & Seashore (1948), 2D sharp-edge design data  
5. **NASA TM-X-2343** — Goldman & Vanco (1971), MLN + BL displacement  
6. **Rao (1958)** — optimum thrust contour / TOP vs 15° cone  
7. **Lee / Vernacchia** — annular aerospike (δ = π/2 − ν_e)  
8. **Sutton & Biblarz** — ideal 1-D thrust coefficient  
9. **Zucrow & Hoffman** — axisymmetric MOC unit processes  
10. **Huzel & Huang** — conical nozzle practice (15° baseline)  
11. **Sauer / Kliegel** — transonic throat IVL  
12. **Shapiro** — Prandtl–Meyer function form & ν_max  

Catalog + CSV: `tests/data/validation_catalog.json`, `tests/data/validation_results/`.  
Local PDFs: `refs/*.pdf`.

### Also covered by pytest

- Planar MOC interior Riemann invariants  
- Physics regressions (wall angle vs geometry, canceling schedule, η_n = 1 at θ_e = 0)  
- Aerospike, production pipeline, thermo backends (optional skips)  
- Graph generation is separate (`tests/generate_all_graphs.py`)

---

## API map

```text
rockmoc
├── DesignSpec / DesignResult / ProductionResult
├── PerfectGas / VariableGammaGas / build_cea_table (real gas)
├── design_mln | design_ideal | design_tic
├── design_rao | design_rao_toc | design_rao_control
├── design_production
├── design_planar_mln_nasa
├── design_spike | design_spike_truncated | design_spike_with_cowl
├── correct_wall_bl | sauer_throat_ivl
├── integrated_performance | field_integrated_cf | off_design_altitude_sweep
├── compare_nozzle_designs | compare_contours
├── sweep.run_sweep | export_contour | separated_cf
├── monte_carlo_mln | mesh_certificate | sensitivity_one_at_a_time
├── run_all_validation | run_deep_validation | write_validation_outputs
└── plot.*  (optional matplotlib dark theme)
```

Import surface is re-exported from the top-level `rockmoc` package for the main designers and utilities.

---

## Assumptions & limits

| Path | Assumptions |
|------|-------------|
| Planar NASA | 2D, inviscid, isentropic, constant γ |
| Axisym bells | Axisymmetric MOC; inviscid isentropic; γ from PerfectGas / frozen table / CEA |
| Canceling wall | Classic MLN (θ,ν) schedule + streamline integration + isotropic ε match (engineering hybrid, not full inverse CFD) |
| Aerospike | Lee/Vernacchia constant-γ isentropic annular model; needs ν_e &lt; π/2. `design_spike` holds the design wall pressure, so its overexpanded Cf is conservative (−6.8 % vs CFD at p<sub>a</sub> = 3 p<sub>e</sub>). Use `spike_off_design` for an MOC free-boundary result (−0.9 %) |
| BL module | Integral compressible estimate (not full Cohen–Reshotko ODE suite) |
| Performance | Exit-station / 1-D edge models — validate with CFD before hardware |
| Chemistry | Equilibrium and frozen-at-throat real-gas tables (RocketCEA); finite-rate kinetics and two-phase flow are not in the MOC path |
| Boundary layer | Edge states are real-gas; the integral equations still use the throat γ |

**Always:** mesh-converge → export wall → CFD / thermal / structural before flight hardware.

---

## Project layout

```text
rockmoc/
├── src/rockmoc/
│   ├── cli.py           # `rockmoc design | run | sweep | validate | compare`
│   ├── spec_io.py       # TOML specs: gas / propellants / design / performance / export / sweep
│   ├── sweep.py         # Cartesian batch sweeps (parallel), summary CSV
│   ├── export.py        # CSV / TXT / CAD points / shell / DXF / OpenFOAM blockMesh, units
│   ├── thermo/          # Gas models
│   │   ├── perfect_gas.py, variable_gamma.py, expansion_table.py   # constant / multi-γ
│   │   ├── cea_table.py       # real-gas (equilibrium / frozen) table from RocketCEA
│   │   ├── edge_state.py      # isentropic T, p, ρ, a for any gas model
│   │   ├── propellant.py      # O/F → γ, R, Tc (constant-γ stand-in)
│   │   └── rocketcea / cantera / coolprop backends, kinetics.py
│   ├── moc/             # Equations, unit processes, planar NASA, axisym HF,
│   │                    #   transonic.py (Hall / Kliegel–Levine), transonic_euler.py
│   ├── designers/       # MLN, ideal, TIC, Rao TOP/TOC, conical, production
│   ├── aerospike/       # Lee spike, base/cowl
│   ├── analysis/        # BL, throat IVL, separation, atmosphere, UQ, compare
│   ├── performance/     # Metrics, integrated & field Cf, two-phase
│   ├── geometry/        # Contour (resample, offset, from_csv) + export
│   ├── student/         # Reports, explainers, tables, limits
│   ├── plot/            # Dark-themed figures
│   └── validate/        # Literature suite + deep benchmark
├── tests/
│   ├── data/
│   │   ├── validation_catalog.json
│   │   └── validation_results/   # ref vs solver + error %
│   ├── run_deep_validation.py
│   ├── generate_all_graphs.py
│   └── test_*.py        # incl. test_sweep, test_cea_table, test_separation, test_moc_corner
├── docs/
│   ├── how_to_use.md    # Friendly end-to-end usage guide
│   ├── report/          # Technical report (LaTeX / PDF)
│   └── …                # Theory, validation, production notes
├── refs/                # Primary PDFs (NASA/NACA/Rao/…)
├── research_notes/      # Working notes
├── reports/
├── examples/            # quickstart.py, aerospike.py, notebooks/
├── .github/workflows/   # ci.yml (lint + tests), publish.yml (PyPI trusted publishing)
├── CHANGELOG.md
├── PUBLISH.md
├── pyproject.toml
└── README.md
```

---

## CLI

No extra dependency (standard-library `argparse`):

```bash
rockmoc design --type mln   --Me 2.5 --gamma 1.25 --Rt 0.05 --export csv,dxf --units mm -o out
rockmoc design --type ideal --area-ratio 25 --Rt 0.04 --export csv,openfoam -o out
rockmoc design --type tic   --Me 4.0 --truncate 0.8 -o out
rockmoc design --type rao   --Me 3.0 --gamma 1.25 --length 0.8 --export cad -o out
rockmoc design --type conical --Me 3.0 -o out                     # also: rao-toc, rao-top
rockmoc design --type aerospike -e 8 --pc 5e6 --truncate 0.2 -o out    # spike + cowl files
rockmoc design --type dual-bell -e 16 --base-mach 3 --inflection 15 -g 1.2 -o out
rockmoc design --type ed -e 8 --deflector-radius 0.07 -o out
rockmoc design --type linear-plug -e 8 -o out                     # --Rt = throat height
rockmoc run nozzle.toml          # reproducible TOML spec (see rockmoc/spec_io.py)
rockmoc validate nozzle.toml     # check a spec without running the solver

# units: --Rt in mm, wall out in inches, 200 points, CSV + TXT (+ SolidWorks .sldcrv, shell offset)
rockmoc design --Me 3 --Rt 50 --in-units mm --units in --points 200 --export csv,txt,sldcrv
rockmoc design --Me 3 --stdout > wall.csv

# thrust / Isp / mdot with a real-gas (equilibrium) RocketCEA table, pip install rocketcea;
# --gas-model frozen|perfect to change the gas model
rockmoc design --area-ratio 25 --propellants LOX/RP1 --of 2.4 --pc 7e6 --altitude 10000

# batch sweeps: Cartesian grid over Me, area_ratio, pe_pc, pe, pc(_bar/_mpa/_psia), Tc, pa,
# altitude, of, gas_model, gamma, R, Rt, n, rc, type, length, truncate -> one CSV row per case
rockmoc sweep --propellants LOX/RP1 --of 2.4 --vary of=2:3:6 --vary pc_bar=30:100:8 \
              --vary pe_pc=0.005,0.01 --jobs 4 --out sweep.csv --export csv -o cases

rockmoc compare a.csv b.csv --units mm   # max/RMS radial deviation, length & area-ratio diff
```

A `[sweep]` table in the TOML (`Me = [2, 3]`, `pc_bar = "30:100:8"`) makes `rockmoc run` do the
same. Library: `rockmoc.sweep.run_sweep`, `DesignResult.performance(pc, Tc, pa)`,
`DesignResult.export_contour(path, n=, units=)`, `Contour.offset(t)`, `Contour.from_csv(path)`.

Export formats: `csv` (x, r, θ, M), `cad` (header-less `x y z` for SolidWorks/CATIA
curve-through-points), `dxf` (R12 polyline), `openfoam` (axisymmetric wedge
`system/blockMeshDict`, checked with `blockMesh`/`checkMesh`), `json` (summary).

---

## References

- Zucrow, M. J. & Hoffman, J. D. — *Gas Dynamics* (axisym MOC)  
- Anderson, J. D. — *Modern Compressible Flow* / isentropic–PM tables  
- Vanco, M. R. & Goldman, L. J. — NASA TM-X-1502 (1968)  
- Goldman, L. J. & Vanco, M. R. — NASA TM-X-2343 (1971)  
- Shames, H. & Seashore, F. L. — NACA RM E8J12 (1948)  
- Rao, G. V. R. — Exhaust nozzle contour for optimum thrust (1958)  
- Lee, C. C. / Vernacchia — annular aerospike contour methods  
- Sutton, G. P. & Biblarz, O. — *Rocket Propulsion Elements*  
- Kliegel / Sauer — transonic throat approximations  

See `refs/README.md` and `docs/` for mapping from papers → modules.

---

## Contributing / release checklist

Bug reports, new validation cases and pull requests are all welcome. If you have measured nozzle data (wall pressures, thrust, schlieren) that could become a gated check, please open an issue. That is the most useful contribution there is. Issues tagged [`good first issue`](https://github.com/shanthoshkv/rockmoc/labels/good%20first%20issue) are a good way in.

```bash
# 1. Install
pip install -e ".[plot,dev]"

# 2. Tests
pytest -q

# 3. Deep validation (writes tests/data/validation_results/)
python tests/run_deep_validation.py

# 4. Build installable artifacts
python -m build
twine check dist/*

# 5. Optional: regenerate demo graphs (gitignored)
python tests/generate_all_graphs.py
```

Publish to PyPI: [PUBLISH.md](https://github.com/shanthoshkv/rockmoc/blob/main/PUBLISH.md).

`.gitignore` excludes venvs, caches, `website/`, generated PNGs, secrets — while keeping `src/`, `tests/data/`, `docs/`, `examples/`.

---

## Citing rockmoc

If rockmoc helps your coursework, thesis or paper, a citation is appreciated:

```bibtex
@software{rockmoc,
  author  = {Shanthosh KV},
  title   = {rockmoc: Method of characteristics rocket nozzle design in Python},
  year    = {2026},
  version = {1.1.0},
  url     = {https://github.com/shanthoshkv/rockmoc}
}
```

If it saved you a week of writing your own MOC solver, a ⭐ on GitHub helps other people find it.

---

## License

MIT — see [LICENSE](https://github.com/shanthoshkv/rockmoc/blob/main/LICENSE).
