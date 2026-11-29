# rockmoc CFD validation report

Generated 2026-11-29 09:24. OpenFOAM v2412 `rhoCentralFoamAxi` (Kurganov central-upwind, 2.5 deg wedge), driven by `cfd_validation/cfdval.py`.

**309 / 318 gated checks pass** (495 informational).

## Summary

| tier | case | Isp rockmoc [s] | Isp CFD [s] | dIsp | exit M (mean ± std) | MOC field M rms | Cd CFD | gated fails |
|---|---|---|---|---|---|---|---|---|
| GCI | [t1_cone_15_coarse](figures/t1_cone_15_coarse.png) | 273.80 | 274.43 | +0.23 % | 2.990 ± 0.070 | - | 0.9975 | 0 |
| GCI | [t1_cone_15_fine](figures/t1_cone_15_fine.png) | 273.80 | 274.43 | +0.23 % | 2.991 ± 0.071 | - | 0.9975 | 0 |
| GCI | [t1_mln_M3_coarse](figures/t1_mln_M3_coarse.png) | 278.55 | 278.50 | -0.02 % | 2.998 ± 0.005 | 0.45 % | 0.9975 | 0 |
| GCI | [t1_mln_M3_fine](figures/t1_mln_M3_fine.png) | 278.55 | 278.50 | -0.01 % | 2.999 ± 0.003 | 0.32 % | 0.9975 | 0 |
| GCI | [t1_rao_80_coarse](figures/t1_rao_80_coarse.png) | 272.85 | 272.69 | -0.06 % | 3.011 ± 0.208 | - | 0.9975 | 0 |
| GCI | [t1_rao_80_fine](figures/t1_rao_80_fine.png) | 272.85 | 272.74 | -0.04 % | 3.012 ± 0.207 | - | 0.9975 | 0 |
| T1 | [t1_cone_10](figures/t1_cone_10.png) | 276.43 | 276.91 | +0.17 % | 2.996 ± 0.028 | - | 0.9975 | 0 |
| T1 | [t1_cone_15](figures/t1_cone_15.png) | 273.80 | 274.45 | +0.24 % | 2.990 ± 0.070 | - | 0.9975 | 0 |
| T1 | [t1_ideal_M3](figures/t1_ideal_M3.png) | 278.55 | 278.54 | -0.00 % | 3.000 ± 0.004 | 0.53 % | 0.9975 | 0 |
| T1 | [t1_mln_M2](figures/t1_mln_M2.png) | 241.08 | 241.14 | +0.02 % | 2.001 ± 0.003 | 0.31 % | 0.9974 | 0 |
| T1 | [t1_mln_M3](figures/t1_mln_M3.png) | 278.55 | 278.51 | -0.01 % | 2.999 ± 0.004 | 0.38 % | 0.9975 | 0 |
| T1 | [t1_mln_M4](figures/t1_mln_M4.png) | 303.84 | 303.78 | -0.02 % | 3.996 ± 0.009 | 0.44 % | 0.9975 | 0 |
| T1 | [t1_mln_M5](figures/t1_mln_M5.png) | 320.12 | 320.01 | -0.03 % | 4.992 ± 0.016 | 0.46 % | 0.9975 | 0 |
| T1 | [t1_mln_g1.15](figures/t1_mln_g1.15.png) | 296.27 | 296.20 | -0.02 % | 2.999 ± 0.004 | 0.38 % | 0.9974 | 0 |
| T1 | [t1_mln_g1.4](figures/t1_mln_g1.4.png) | 223.77 | 223.77 | -0.00 % | 2.999 ± 0.003 | 0.41 % | 0.9977 | 0 |
| T1 | [t1_mln_n10](figures/t1_mln_n10.png) | 278.55 | 278.39 | -0.06 % | 2.996 ± 0.015 | 0.82 % | 0.9975 | 6 |
| T1 | [t1_mln_n20](figures/t1_mln_n20.png) | 278.55 | 278.49 | -0.02 % | 2.998 ± 0.005 | 0.42 % | 0.9975 | 0 |
| T1 | [t1_mln_n80](figures/t1_mln_n80.png) | 278.55 | 278.52 | -0.01 % | 2.999 ± 0.004 | 0.37 % | 0.9975 | 0 |
| T1 | [t1_planar_M2.4](figures/t1_planar_M2.4.png) | 65.11 | 65.09 | -0.03 % | 2.397 ± 0.008 | - | - | 0 |
| T1 | [t1_prod_mln](figures/t1_prod_mln.png) | 278.55 | 278.50 | -0.02 % | 2.999 ± 0.005 | 0.39 % | 0.9975 | 0 |
| T1 | [t1_rao_100](figures/t1_rao_100.png) | 276.69 | 276.58 | -0.04 % | 3.013 ± 0.167 | - | 0.9975 | 0 |
| T1 | [t1_rao_60](figures/t1_rao_60.png) | 263.36 | 263.31 | -0.02 % | 2.969 ± 0.145 | - | 0.9975 | 0 |
| T1 | [t1_rao_80](figures/t1_rao_80.png) | 272.85 | 272.68 | -0.06 % | 3.011 ± 0.206 | - | 0.9975 | 0 |
| T1 | [t1_raoctl_80](figures/t1_raoctl_80.png) | 274.67 | 274.33 | -0.12 % | 3.015 ± 0.213 | 0.26 % | 0.9975 | 0 |
| T1 | [t1_raotoc_80](figures/t1_raotoc_80.png) | 276.29 | 276.21 | -0.03 % | 2.987 ± 0.039 | - | 0.9975 | 0 |
| T1 | [t1_tic_60](figures/t1_tic_60.png) | 275.64 | 275.26 | -0.14 % | 2.911 ± 0.069 | 0.50 % | 0.9975 | 0 |
| T1 | [t1_tic_80](figures/t1_tic_80.png) | 278.03 | 278.01 | -0.01 % | 2.984 ± 0.022 | 0.52 % | 0.9975 | 0 |
| T2 | [t2_cuffel](figures/t2_cuffel.png) | 69.31 | 69.58 | +0.39 % | 3.475 ± 0.098 | - | 0.9811 | 0 |
| T2 | [t2_d5377_inv](figures/t2_d5377_inv.png) | nan | 97.72 | - | 4.923 ± 0.048 | - | 0.9959 | 0 |
| T2 | [t2_ideal_full](figures/t2_ideal_full.png) | 278.55 | 278.63 | +0.03 % | 3.003 ± 0.005 | 0.48 % | 0.9942 | 0 |
| T2 | [t2_mln_full](figures/t2_mln_full.png) | 278.55 | 278.54 | -0.00 % | 3.000 ± 0.005 | 0.70 % | 0.9943 | 0 |
| T2 | [t2_rao80_rc0.625](figures/t2_rao80_rc0.625.png) | 272.85 | 273.00 | +0.05 % | 3.021 ± 0.203 | - | 0.9833 | 0 |
| T2 | [t2_rao80_rc1](figures/t2_rao80_rc1.png) | 272.85 | 272.87 | +0.01 % | 3.017 ± 0.205 | - | 0.9901 | 0 |
| T2 | [t2_rao80_rc2](figures/t2_rao80_rc2.png) | 272.85 | 272.75 | -0.04 % | 3.013 ± 0.206 | - | 0.9962 | 0 |
| T2 | [t2_tic80_full](figures/t2_tic80_full.png) | 278.03 | 278.07 | +0.01 % | 2.986 ± 0.024 | 0.48 % | 0.9942 | 0 |
| T3 | [t3_equil](figures/t3_equil.png) | 322.71 | 310.09 | -3.91 % | 3.238 ± 0.016 | 5.89 % | - | 0 |
| T3 | [t3_frozen](figures/t3_frozen.png) | 302.68 | 302.61 | -0.03 % | 2.998 ± 0.003 | 0.44 % | - | 0 |
| T3 | [t3_perfect_contour](figures/t3_perfect_contour.png) | 297.14 | 303.02 | +1.98 % | 3.010 ± 0.003 | 0.40 % | - | 0 |
| T4 | [t4_d5377_adiabatic](figures/t4_d5377_adiabatic.png) | nan | 97.29 | - | 4.721 ± 0.529 | - | 0.9928 | 0 |
| T4 | [t4_d5377_cooled](figures/t4_d5377_cooled.png) | nan | 97.28 | - | 4.721 ± 0.530 | - | 0.9930 | 3 |
| T4 | [t4_mln_inviscid_wall_visc](figures/t4_mln_inviscid_wall_visc.png) | 275.17 | 275.55 | +0.14 % | 2.868 ± 0.325 | 6.32 % | 0.9974 | 0 |
| T4 | [t4_prod_bl](figures/t4_prod_bl.png) | 276.09 | 276.45 | +0.13 % | 2.896 ± 0.327 | 3.41 % | 1.0064 | 0 |
| T4 | [t4_sep_cone15_pc1](figures/t4_sep_cone15_pc1.png) | nan | 188.29 | - | 1.445 ± 1.101 | - | 1.0086 | 0 |
| T4 | [t4_sep_rao80_pc1](figures/t4_sep_rao80_pc1.png) | nan | 166.12 | - | 2.726 ± 0.807 | - | 1.0032 | 0 |
| T4 | [t4_sep_rao80_pc1.5](figures/t4_sep_rao80_pc1.5.png) | nan | 200.18 | - | 2.953 ± 0.341 | - | 1.0000 | 0 |

## Mesh independence (GCI)

| case | quantity | coarse | medium | fine | observed order | GCI fine |
|---|---|---|---|---|---|---|
| t1_cone_15 | Isp | 274.43 | 274.45 | 274.43 | None | - |
| t1_cone_15 | exit_M_mean | 2.9898 | 2.9904 | 2.9909 | 1.14 | 0.038 % |
| t1_mln_M3 | Isp | 278.5 | 278.51 | 278.5 | None | - |
| t1_mln_M3 | exit_M_mean | 2.9983 | 2.9987 | 2.999 | 0.30 | 0.140 % |
| t1_mln_M3 | field_M_rms | 0.0045338 | 0.0038299 | 0.0031572 | 0.21 | 361.892 % |
| t1_rao_80 | Isp | 272.69 | 272.68 | 272.74 | None | - |
| t1_rao_80 | exit_M_mean | 3.0112 | 3.011 | 3.0123 | None | - |

## T1

Inviscid, perfect gas, supersonic inlet on the MOC start line (M=1.05). Tests the contour + MOC field itself.

| case | quantity | rockmoc / ref | CFD | error | tol | status | note |
|---|---|---|---|---|---|---|---|
| t1_cone_10 | mass imbalance in/out (mean last half) | 0 | 1.3392e-06 | +1.34e-06 | 0.002 | PASS | steadiness |
| t1_cone_10 | outlet mdot std/mean (last half) | 0 | 0.00099553 | +0.000996 | 0.01 | info |  |
| t1_cone_10 | Isp_vac [s] | 276.43 | 276.91 | +0.17 % | 1.0 % | PASS |  |
| t1_cone_10 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.16846 | +0.168 | 0.02 | info |  |
| t1_cone_10 | axis p/p0 max |err| (1-D) | 0 | 0.4076 | +0.408 | 0.06 | info |  |
| t1_cone_10 | axis p/p0 rms err (1-D) | 0 | 0.1711 | +0.171 | 0.05 | info |  |
| t1_cone_10 | axis T/T0 max |err| (1-D) | 0 | 0.0836 | +0.0836 | 0.01 | info |  |
| t1_cone_10 | axis T/T0 rms err (1-D) | 0 | 0.031574 | +0.0316 | 0.01 | info |  |
| t1_cone_10 | axis rho/rho0 max |err| (1-D) | 0 | 0.32836 | +0.328 | 0.05 | info |  |
| t1_cone_10 | axis rho/rho0 rms err (1-D) | 0 | 0.14048 | +0.14 | 0.04 | info |  |
| t1_cone_10 | axis u/a0 max |err| (1-D) | 0 | 0.14243 | +0.142 | 0.01 | info |  |
| t1_cone_10 | axis u/a0 rms err (1-D) | 0 | 0.037937 | +0.0379 | 0.01 | info |  |
| t1_cone_10 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.053511 | +0.0535 | 0.01 | info |  |
| t1_cone_10 | wall Mach rms err | 0 | 0.02254 | +0.0225 | 0.03 | info | rockmoc wall M |
| t1_cone_15 | mass imbalance in/out (mean last half) | 0 | 1.0042e-06 | +1e-06 | 0.002 | PASS | steadiness |
| t1_cone_15 | outlet mdot std/mean (last half) | 0 | 0.0003897 | +0.00039 | 0.01 | info |  |
| t1_cone_15 | Isp_vac [s] | 273.8 | 274.45 | +0.24 % | 1.0 % | PASS |  |
| t1_cone_15 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.22996 | +0.23 | 0.02 | info |  |
| t1_cone_15 | axis p/p0 max |err| (1-D) | 0 | 0.68589 | +0.686 | 0.06 | info |  |
| t1_cone_15 | axis p/p0 rms err (1-D) | 0 | 0.36744 | +0.367 | 0.05 | info |  |
| t1_cone_15 | axis T/T0 max |err| (1-D) | 0 | 0.11611 | +0.116 | 0.01 | info |  |
| t1_cone_15 | axis T/T0 rms err (1-D) | 0 | 0.066358 | +0.0664 | 0.01 | info |  |
| t1_cone_15 | axis rho/rho0 max |err| (1-D) | 0 | 0.53435 | +0.534 | 0.05 | info |  |
| t1_cone_15 | axis rho/rho0 rms err (1-D) | 0 | 0.2985 | +0.299 | 0.04 | info |  |
| t1_cone_15 | axis u/a0 max |err| (1-D) | 0 | 0.19283 | +0.193 | 0.01 | info |  |
| t1_cone_15 | axis u/a0 rms err (1-D) | 0 | 0.062076 | +0.0621 | 0.01 | info |  |
| t1_cone_15 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.093628 | +0.0936 | 0.01 | info |  |
| t1_cone_15 | wall Mach rms err | 0 | 0.03602 | +0.036 | 0.03 | info | rockmoc wall M |
| t1_ideal_M3 | mass imbalance in/out (mean last half) | 0 | 1.3491e-06 | +1.35e-06 | 0.002 | PASS | steadiness |
| t1_ideal_M3 | outlet mdot std/mean (last half) | 0 | 0.00018837 | +0.000188 | 0.01 | info |  |
| t1_ideal_M3 | Isp_vac [s] | 278.55 | 278.54 | -0.00 % | 0.5 % | PASS |  |
| t1_ideal_M3 | exit Mach (area mean) | 3 | 3.0002 | +0.01 % | 1.0 % | PASS |  |
| t1_ideal_M3 | exit Mach nonuniformity (std) | 0 | 0.0044807 | +0.00448 | 0.03 | PASS |  |
| t1_ideal_M3 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.023977 | +0.024 | 0.02 | info |  |
| t1_ideal_M3 | axis p/p0 max |err| (MOC net) | 0 | 0.10608 | +0.106 | 0.06 | info |  |
| t1_ideal_M3 | axis p/p0 rms err (MOC net) | 0 | 0.037169 | +0.0372 | 0.05 | PASS |  |
| t1_ideal_M3 | axis T/T0 max |err| (MOC net) | 0 | 0.019553 | +0.0196 | 0.01 | info |  |
| t1_ideal_M3 | axis T/T0 rms err (MOC net) | 0 | 0.0065925 | +0.00659 | 0.01 | PASS |  |
| t1_ideal_M3 | axis rho/rho0 max |err| (MOC net) | 0 | 0.088251 | +0.0883 | 0.05 | info |  |
| t1_ideal_M3 | axis rho/rho0 rms err (MOC net) | 0 | 0.030797 | +0.0308 | 0.04 | PASS |  |
| t1_ideal_M3 | axis u/a0 max |err| (MOC net) | 0 | 0.015048 | +0.015 | 0.01 | info |  |
| t1_ideal_M3 | axis u/a0 rms err (MOC net) | 0 | 0.0053031 | +0.0053 | 0.01 | PASS |  |
| t1_ideal_M3 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0083171 | +0.00832 | 0.01 | PASS |  |
| t1_ideal_M3 | wall Mach rms err | 0 | 0.0048741 | +0.00487 | 0.03 | PASS | rockmoc wall M |
| t1_ideal_M3 | MOC field Mach rms err (3891 pts, x>0.5Rt) | 0 | 0.0052674 | +0.00527 | 0.01 | PASS |  |
| t1_ideal_M3 | MOC field flow-angle rms err [deg] | 0 | 0.22841 | +0.228 | 0.5 | PASS |  |
| t1_ideal_M3 | MOC field Mach max |err| | 0 | 0.015949 | +0.0159 | 0.05 | info |  |
| t1_ideal_M3 | MOC field Mach median |err| | 0 | 0.003847 | +0.00385 | 0.01 | info | 99 % of net inside CFD cell hull |
| t1_mln_M2 | mass imbalance in/out (mean last half) | 0 | 7.6618e-05 | +7.66e-05 | 0.002 | PASS | steadiness |
| t1_mln_M2 | outlet mdot std/mean (last half) | 0 | 0.00023954 | +0.00024 | 0.01 | info |  |
| t1_mln_M2 | Isp_vac [s] | 241.08 | 241.14 | +0.02 % | 0.5 % | PASS |  |
| t1_mln_M2 | exit Mach (area mean) | 2 | 2.0013 | +0.06 % | 1.0 % | PASS |  |
| t1_mln_M2 | exit Mach nonuniformity (std) | 0 | 0.0027343 | +0.00273 | 0.03 | PASS |  |
| t1_mln_M2 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.01904 | +0.019 | 0.02 | info |  |
| t1_mln_M2 | axis p/p0 max |err| (MOC net) | 0 | 0.064553 | +0.0646 | 0.06 | info |  |
| t1_mln_M2 | axis p/p0 rms err (MOC net) | 0 | 0.018053 | +0.0181 | 0.05 | PASS |  |
| t1_mln_M2 | axis T/T0 max |err| (MOC net) | 0 | 0.011422 | +0.0114 | 0.01 | info |  |
| t1_mln_M2 | axis T/T0 rms err (MOC net) | 0 | 0.0032504 | +0.00325 | 0.01 | PASS |  |
| t1_mln_M2 | axis rho/rho0 max |err| (MOC net) | 0 | 0.05253 | +0.0525 | 0.05 | info |  |
| t1_mln_M2 | axis rho/rho0 rms err (MOC net) | 0 | 0.014816 | +0.0148 | 0.04 | PASS |  |
| t1_mln_M2 | axis u/a0 max |err| (MOC net) | 0 | 0.016061 | +0.0161 | 0.01 | info |  |
| t1_mln_M2 | axis u/a0 rms err (MOC net) | 0 | 0.0051628 | +0.00516 | 0.01 | PASS |  |
| t1_mln_M2 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0062169 | +0.00622 | 0.01 | PASS |  |
| t1_mln_M2 | wall Mach rms err | 0 | 0.001729 | +0.00173 | 0.03 | PASS | rockmoc wall M |
| t1_mln_M2 | MOC field Mach rms err (2641 pts, x>0.5Rt) | 0 | 0.0030674 | +0.00307 | 0.01 | PASS |  |
| t1_mln_M2 | MOC field flow-angle rms err [deg] | 0 | 0.11419 | +0.114 | 0.5 | PASS |  |
| t1_mln_M2 | MOC field Mach max |err| | 0 | 0.017569 | +0.0176 | 0.05 | info |  |
| t1_mln_M2 | MOC field Mach median |err| | 0 | 0.0010572 | +0.00106 | 0.01 | info | 97 % of net inside CFD cell hull |
| t1_mln_M3 | mass imbalance in/out (mean last half) | 0 | 3.7216e-06 | +3.72e-06 | 0.002 | PASS | steadiness |
| t1_mln_M3 | outlet mdot std/mean (last half) | 0 | 0.00024478 | +0.000245 | 0.01 | info |  |
| t1_mln_M3 | Isp_vac [s] | 278.55 | 278.51 | -0.01 % | 0.5 % | PASS |  |
| t1_mln_M3 | exit Mach (area mean) | 3 | 2.9987 | -0.04 % | 1.0 % | PASS |  |
| t1_mln_M3 | exit Mach nonuniformity (std) | 0 | 0.0035928 | +0.00359 | 0.03 | PASS |  |
| t1_mln_M3 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.02516 | +0.0252 | 0.02 | info |  |
| t1_mln_M3 | axis p/p0 max |err| (MOC net) | 0 | 0.095614 | +0.0956 | 0.06 | info |  |
| t1_mln_M3 | axis p/p0 rms err (MOC net) | 0 | 0.026591 | +0.0266 | 0.05 | PASS |  |
| t1_mln_M3 | axis T/T0 max |err| (MOC net) | 0 | 0.017371 | +0.0174 | 0.01 | info |  |
| t1_mln_M3 | axis T/T0 rms err (MOC net) | 0 | 0.0047391 | +0.00474 | 0.01 | PASS |  |
| t1_mln_M3 | axis rho/rho0 max |err| (MOC net) | 0 | 0.076922 | +0.0769 | 0.05 | info |  |
| t1_mln_M3 | axis rho/rho0 rms err (MOC net) | 0 | 0.021842 | +0.0218 | 0.04 | PASS |  |
| t1_mln_M3 | axis u/a0 max |err| (MOC net) | 0 | 0.020625 | +0.0206 | 0.01 | info |  |
| t1_mln_M3 | axis u/a0 rms err (MOC net) | 0 | 0.0060238 | +0.00602 | 0.01 | PASS |  |
| t1_mln_M3 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0067054 | +0.00671 | 0.01 | PASS |  |
| t1_mln_M3 | wall Mach rms err | 0 | 0.0046369 | +0.00464 | 0.03 | PASS | rockmoc wall M |
| t1_mln_M3 | MOC field Mach rms err (2472 pts, x>0.5Rt) | 0 | 0.0038299 | +0.00383 | 0.01 | PASS |  |
| t1_mln_M3 | MOC field flow-angle rms err [deg] | 0 | 0.18315 | +0.183 | 0.5 | PASS |  |
| t1_mln_M3 | MOC field Mach max |err| | 0 | 0.013879 | +0.0139 | 0.05 | info |  |
| t1_mln_M3 | MOC field Mach median |err| | 0 | 0.0016107 | +0.00161 | 0.01 | info | 97 % of net inside CFD cell hull |
| t1_mln_M4 | mass imbalance in/out (mean last half) | 0 | 3.7306e-08 | +3.73e-08 | 0.002 | PASS | steadiness |
| t1_mln_M4 | outlet mdot std/mean (last half) | 0 | 0.00023557 | +0.000236 | 0.01 | info |  |
| t1_mln_M4 | Isp_vac [s] | 303.84 | 303.78 | -0.02 % | 0.5 % | PASS |  |
| t1_mln_M4 | exit Mach (area mean) | 4 | 3.9957 | -0.11 % | 1.0 % | PASS |  |
| t1_mln_M4 | exit Mach nonuniformity (std) | 0 | 0.008778 | +0.00878 | 0.03 | PASS |  |
| t1_mln_M4 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.023446 | +0.0234 | 0.02 | info |  |
| t1_mln_M4 | axis p/p0 max |err| (MOC net) | 0 | 0.096546 | +0.0965 | 0.06 | info |  |
| t1_mln_M4 | axis p/p0 rms err (MOC net) | 0 | 0.027925 | +0.0279 | 0.05 | PASS |  |
| t1_mln_M4 | axis T/T0 max |err| (MOC net) | 0 | 0.018186 | +0.0182 | 0.01 | info |  |
| t1_mln_M4 | axis T/T0 rms err (MOC net) | 0 | 0.0051636 | +0.00516 | 0.01 | PASS |  |
| t1_mln_M4 | axis rho/rho0 max |err| (MOC net) | 0 | 0.076959 | +0.077 | 0.05 | info |  |
| t1_mln_M4 | axis rho/rho0 rms err (MOC net) | 0 | 0.023101 | +0.0231 | 0.04 | PASS |  |
| t1_mln_M4 | axis u/a0 max |err| (MOC net) | 0 | 0.016292 | +0.0163 | 0.01 | info |  |
| t1_mln_M4 | axis u/a0 rms err (MOC net) | 0 | 0.0048947 | +0.00489 | 0.01 | PASS |  |
| t1_mln_M4 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.006077 | +0.00608 | 0.01 | PASS |  |
| t1_mln_M4 | wall Mach rms err | 0 | 0.0083519 | +0.00835 | 0.03 | PASS | rockmoc wall M |
| t1_mln_M4 | MOC field Mach rms err (2318 pts, x>0.5Rt) | 0 | 0.0043674 | +0.00437 | 0.01 | PASS |  |
| t1_mln_M4 | MOC field flow-angle rms err [deg] | 0 | 0.2163 | +0.216 | 0.5 | PASS |  |
| t1_mln_M4 | MOC field Mach max |err| | 0 | 0.015501 | +0.0155 | 0.05 | info |  |
| t1_mln_M4 | MOC field Mach median |err| | 0 | 0.0019148 | +0.00191 | 0.01 | info | 97 % of net inside CFD cell hull |
| t1_mln_M5 | mass imbalance in/out (mean last half) | 0 | 2.1801e-08 | +2.18e-08 | 0.002 | PASS | steadiness |
| t1_mln_M5 | outlet mdot std/mean (last half) | 0 | 5.9283e-05 | +5.93e-05 | 0.01 | info |  |
| t1_mln_M5 | Isp_vac [s] | 320.12 | 320.01 | -0.03 % | 0.5 % | PASS |  |
| t1_mln_M5 | exit Mach (area mean) | 5 | 4.9919 | -0.16 % | 1.0 % | PASS |  |
| t1_mln_M5 | exit Mach nonuniformity (std) | 0 | 0.015635 | +0.0156 | 0.03 | PASS |  |
| t1_mln_M5 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.020663 | +0.0207 | 0.02 | info |  |
| t1_mln_M5 | axis p/p0 max |err| (MOC net) | 0 | 0.22627 | +0.226 | 0.06 | info |  |
| t1_mln_M5 | axis p/p0 rms err (MOC net) | 0 | 0.044646 | +0.0446 | 0.05 | PASS |  |
| t1_mln_M5 | axis T/T0 max |err| (MOC net) | 0 | 0.041226 | +0.0412 | 0.01 | info |  |
| t1_mln_M5 | axis T/T0 rms err (MOC net) | 0 | 0.0086275 | +0.00863 | 0.01 | PASS |  |
| t1_mln_M5 | axis rho/rho0 max |err| (MOC net) | 0 | 0.17772 | +0.178 | 0.05 | info |  |
| t1_mln_M5 | axis rho/rho0 rms err (MOC net) | 0 | 0.036384 | +0.0364 | 0.04 | PASS |  |
| t1_mln_M5 | axis u/a0 max |err| (MOC net) | 0 | 0.014097 | +0.0141 | 0.01 | info |  |
| t1_mln_M5 | axis u/a0 rms err (MOC net) | 0 | 0.0040343 | +0.00403 | 0.01 | PASS |  |
| t1_mln_M5 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.006223 | +0.00622 | 0.01 | PASS |  |
| t1_mln_M5 | wall Mach rms err | 0 | 0.012533 | +0.0125 | 0.03 | PASS | rockmoc wall M |
| t1_mln_M5 | MOC field Mach rms err (2199 pts, x>0.5Rt) | 0 | 0.0045661 | +0.00457 | 0.01 | PASS |  |
| t1_mln_M5 | MOC field flow-angle rms err [deg] | 0 | 0.20148 | +0.201 | 0.5 | PASS |  |
| t1_mln_M5 | MOC field Mach max |err| | 0 | 0.025687 | +0.0257 | 0.05 | info |  |
| t1_mln_M5 | MOC field Mach median |err| | 0 | 0.0019583 | +0.00196 | 0.01 | info | 96 % of net inside CFD cell hull |
| t1_mln_g1.15 | mass imbalance in/out (mean last half) | 0 | 1.0107e-06 | +1.01e-06 | 0.002 | PASS | steadiness |
| t1_mln_g1.15 | outlet mdot std/mean (last half) | 0 | 0.0002139 | +0.000214 | 0.01 | info |  |
| t1_mln_g1.15 | Isp_vac [s] | 296.27 | 296.2 | -0.02 % | 0.5 % | PASS |  |
| t1_mln_g1.15 | exit Mach (area mean) | 3 | 2.9985 | -0.05 % | 1.0 % | PASS |  |
| t1_mln_g1.15 | exit Mach nonuniformity (std) | 0 | 0.0040056 | +0.00401 | 0.03 | PASS |  |
| t1_mln_g1.15 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.024547 | +0.0245 | 0.02 | info |  |
| t1_mln_g1.15 | axis p/p0 max |err| (MOC net) | 0 | 0.10622 | +0.106 | 0.06 | info |  |
| t1_mln_g1.15 | axis p/p0 rms err (MOC net) | 0 | 0.028896 | +0.0289 | 0.05 | PASS |  |
| t1_mln_g1.15 | axis T/T0 max |err| (MOC net) | 0 | 0.01408 | +0.0141 | 0.01 | info |  |
| t1_mln_g1.15 | axis T/T0 rms err (MOC net) | 0 | 0.0037697 | +0.00377 | 0.01 | PASS |  |
| t1_mln_g1.15 | axis rho/rho0 max |err| (MOC net) | 0 | 0.093458 | +0.0935 | 0.05 | info |  |
| t1_mln_g1.15 | axis rho/rho0 rms err (MOC net) | 0 | 0.025187 | +0.0252 | 0.04 | PASS |  |
| t1_mln_g1.15 | axis u/a0 max |err| (MOC net) | 0 | 0.02227 | +0.0223 | 0.01 | info |  |
| t1_mln_g1.15 | axis u/a0 rms err (MOC net) | 0 | 0.0065414 | +0.00654 | 0.01 | PASS |  |
| t1_mln_g1.15 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0066209 | +0.00662 | 0.01 | PASS |  |
| t1_mln_g1.15 | wall Mach rms err | 0 | 0.0052298 | +0.00523 | 0.03 | PASS | rockmoc wall M |
| t1_mln_g1.15 | MOC field Mach rms err (2447 pts, x>0.5Rt) | 0 | 0.0038178 | +0.00382 | 0.01 | PASS |  |
| t1_mln_g1.15 | MOC field flow-angle rms err [deg] | 0 | 0.2138 | +0.214 | 0.5 | PASS |  |
| t1_mln_g1.15 | MOC field Mach max |err| | 0 | 0.012992 | +0.013 | 0.05 | info |  |
| t1_mln_g1.15 | MOC field Mach median |err| | 0 | 0.0016642 | +0.00166 | 0.01 | info | 97 % of net inside CFD cell hull |
| t1_mln_g1.4 | mass imbalance in/out (mean last half) | 0 | 7.2363e-07 | +7.24e-07 | 0.002 | PASS | steadiness |
| t1_mln_g1.4 | outlet mdot std/mean (last half) | 0 | 0.00025287 | +0.000253 | 0.01 | info |  |
| t1_mln_g1.4 | Isp_vac [s] | 223.77 | 223.77 | -0.00 % | 0.5 % | PASS |  |
| t1_mln_g1.4 | exit Mach (area mean) | 3 | 2.9994 | -0.02 % | 1.0 % | PASS |  |
| t1_mln_g1.4 | exit Mach nonuniformity (std) | 0 | 0.0031814 | +0.00318 | 0.03 | PASS |  |
| t1_mln_g1.4 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.02053 | +0.0205 | 0.02 | info |  |
| t1_mln_g1.4 | axis p/p0 max |err| (MOC net) | 0 | 0.12333 | +0.123 | 0.06 | info |  |
| t1_mln_g1.4 | axis p/p0 rms err (MOC net) | 0 | 0.02629 | +0.0263 | 0.05 | PASS |  |
| t1_mln_g1.4 | axis T/T0 max |err| (MOC net) | 0 | 0.035099 | +0.0351 | 0.01 | info |  |
| t1_mln_g1.4 | axis T/T0 rms err (MOC net) | 0 | 0.007388 | +0.00739 | 0.01 | PASS |  |
| t1_mln_g1.4 | axis rho/rho0 max |err| (MOC net) | 0 | 0.08524 | +0.0852 | 0.05 | info |  |
| t1_mln_g1.4 | axis rho/rho0 rms err (MOC net) | 0 | 0.018887 | +0.0189 | 0.04 | PASS |  |
| t1_mln_g1.4 | axis u/a0 max |err| (MOC net) | 0 | 0.012889 | +0.0129 | 0.01 | info |  |
| t1_mln_g1.4 | axis u/a0 rms err (MOC net) | 0 | 0.0051531 | +0.00515 | 0.01 | PASS |  |
| t1_mln_g1.4 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0067397 | +0.00674 | 0.01 | PASS |  |
| t1_mln_g1.4 | wall Mach rms err | 0 | 0.0037943 | +0.00379 | 0.03 | PASS | rockmoc wall M |
| t1_mln_g1.4 | MOC field Mach rms err (2516 pts, x>0.5Rt) | 0 | 0.0041263 | +0.00413 | 0.01 | PASS |  |
| t1_mln_g1.4 | MOC field flow-angle rms err [deg] | 0 | 0.16566 | +0.166 | 0.5 | PASS |  |
| t1_mln_g1.4 | MOC field Mach max |err| | 0 | 0.020359 | +0.0204 | 0.05 | info |  |
| t1_mln_g1.4 | MOC field Mach median |err| | 0 | 0.0014912 | +0.00149 | 0.01 | info | 97 % of net inside CFD cell hull |
| t1_mln_n10 | mass imbalance in/out (mean last half) | 0 | 6.738e-07 | +6.74e-07 | 0.002 | PASS | steadiness |
| t1_mln_n10 | outlet mdot std/mean (last half) | 0 | 0.00028727 | +0.000287 | 0.01 | info |  |
| t1_mln_n10 | Isp_vac [s] | 278.55 | 278.39 | -0.06 % | 0.5 % | PASS |  |
| t1_mln_n10 | exit Mach (area mean) | 3 | 2.9958 | -0.14 % | 1.0 % | PASS |  |
| t1_mln_n10 | exit Mach nonuniformity (std) | 0 | 0.014684 | +0.0147 | 0.03 | PASS |  |
| t1_mln_n10 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.068999 | +0.069 | 0.02 | info |  |
| t1_mln_n10 | axis p/p0 max |err| (MOC net) | 0 | 0.43474 | +0.435 | 0.06 | info |  |
| t1_mln_n10 | axis p/p0 rms err (MOC net) | 0 | 0.12838 | +0.128 | 0.05 | FAIL |  |
| t1_mln_n10 | axis T/T0 max |err| (MOC net) | 0 | 0.069135 | +0.0691 | 0.01 | info |  |
| t1_mln_n10 | axis T/T0 rms err (MOC net) | 0 | 0.023215 | +0.0232 | 0.01 | FAIL |  |
| t1_mln_n10 | axis rho/rho0 max |err| (MOC net) | 0 | 0.34196 | +0.342 | 0.05 | info |  |
| t1_mln_n10 | axis rho/rho0 rms err (MOC net) | 0 | 0.10483 | +0.105 | 0.04 | FAIL |  |
| t1_mln_n10 | axis u/a0 max |err| (MOC net) | 0 | 0.039441 | +0.0394 | 0.01 | info |  |
| t1_mln_n10 | axis u/a0 rms err (MOC net) | 0 | 0.013576 | +0.0136 | 0.01 | FAIL |  |
| t1_mln_n10 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.024523 | +0.0245 | 0.01 | FAIL |  |
| t1_mln_n10 | wall Mach rms err | 0 | 0.010906 | +0.0109 | 0.03 | PASS | rockmoc wall M |
| t1_mln_n10 | MOC field Mach rms err (148 pts, x>0.5Rt) | 0 | 0.0081931 | +0.00819 | 0.01 | PASS |  |
| t1_mln_n10 | MOC field flow-angle rms err [deg] | 0 | 0.50141 | +0.501 | 0.5 | FAIL |  |
| t1_mln_n10 | MOC field Mach max |err| | 0 | 0.021301 | +0.0213 | 0.05 | info |  |
| t1_mln_n10 | MOC field Mach median |err| | 0 | 0.0073644 | +0.00736 | 0.01 | info | 92 % of net inside CFD cell hull |
| t1_mln_n20 | mass imbalance in/out (mean last half) | 0 | 3.5221e-07 | +3.52e-07 | 0.002 | PASS | steadiness |
| t1_mln_n20 | outlet mdot std/mean (last half) | 0 | 0.0002335 | +0.000233 | 0.01 | info |  |
| t1_mln_n20 | Isp_vac [s] | 278.55 | 278.49 | -0.02 % | 0.5 % | PASS |  |
| t1_mln_n20 | exit Mach (area mean) | 3 | 2.9981 | -0.06 % | 1.0 % | PASS |  |
| t1_mln_n20 | exit Mach nonuniformity (std) | 0 | 0.0045472 | +0.00455 | 0.03 | PASS |  |
| t1_mln_n20 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.023244 | +0.0232 | 0.02 | info |  |
| t1_mln_n20 | axis p/p0 max |err| (MOC net) | 0 | 0.092558 | +0.0926 | 0.06 | info |  |
| t1_mln_n20 | axis p/p0 rms err (MOC net) | 0 | 0.030981 | +0.031 | 0.05 | PASS |  |
| t1_mln_n20 | axis T/T0 max |err| (MOC net) | 0 | 0.017032 | +0.017 | 0.01 | info |  |
| t1_mln_n20 | axis T/T0 rms err (MOC net) | 0 | 0.0055991 | +0.0056 | 0.01 | PASS |  |
| t1_mln_n20 | axis rho/rho0 max |err| (MOC net) | 0 | 0.07426 | +0.0743 | 0.05 | info |  |
| t1_mln_n20 | axis rho/rho0 rms err (MOC net) | 0 | 0.025386 | +0.0254 | 0.04 | PASS |  |
| t1_mln_n20 | axis u/a0 max |err| (MOC net) | 0 | 0.018113 | +0.0181 | 0.01 | info |  |
| t1_mln_n20 | axis u/a0 rms err (MOC net) | 0 | 0.0057271 | +0.00573 | 0.01 | PASS |  |
| t1_mln_n20 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.007125 | +0.00712 | 0.01 | PASS |  |
| t1_mln_n20 | wall Mach rms err | 0 | 0.0068337 | +0.00683 | 0.03 | PASS | rockmoc wall M |
| t1_mln_n20 | MOC field Mach rms err (609 pts, x>0.5Rt) | 0 | 0.0041905 | +0.00419 | 0.01 | PASS |  |
| t1_mln_n20 | MOC field flow-angle rms err [deg] | 0 | 0.223 | +0.223 | 0.5 | PASS |  |
| t1_mln_n20 | MOC field Mach max |err| | 0 | 0.013034 | +0.013 | 0.05 | info |  |
| t1_mln_n20 | MOC field Mach median |err| | 0 | 0.0021591 | +0.00216 | 0.01 | info | 96 % of net inside CFD cell hull |
| t1_mln_n80 | mass imbalance in/out (mean last half) | 0 | 1.2509e-06 | +1.25e-06 | 0.002 | PASS | steadiness |
| t1_mln_n80 | outlet mdot std/mean (last half) | 0 | 0.00025581 | +0.000256 | 0.01 | info |  |
| t1_mln_n80 | Isp_vac [s] | 278.55 | 278.52 | -0.01 % | 0.5 % | PASS |  |
| t1_mln_n80 | exit Mach (area mean) | 3 | 2.9988 | -0.04 % | 1.0 % | PASS |  |
| t1_mln_n80 | exit Mach nonuniformity (std) | 0 | 0.0044071 | +0.00441 | 0.03 | PASS |  |
| t1_mln_n80 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.020579 | +0.0206 | 0.02 | info |  |
| t1_mln_n80 | axis p/p0 max |err| (MOC net) | 0 | 0.11544 | +0.115 | 0.06 | info |  |
| t1_mln_n80 | axis p/p0 rms err (MOC net) | 0 | 0.026358 | +0.0264 | 0.05 | PASS |  |
| t1_mln_n80 | axis T/T0 max |err| (MOC net) | 0 | 0.020592 | +0.0206 | 0.01 | info |  |
| t1_mln_n80 | axis T/T0 rms err (MOC net) | 0 | 0.0046778 | +0.00468 | 0.01 | PASS |  |
| t1_mln_n80 | axis rho/rho0 max |err| (MOC net) | 0 | 0.092935 | +0.0929 | 0.05 | info |  |
| t1_mln_n80 | axis rho/rho0 rms err (MOC net) | 0 | 0.021625 | +0.0216 | 0.04 | PASS |  |
| t1_mln_n80 | axis u/a0 max |err| (MOC net) | 0 | 0.020621 | +0.0206 | 0.01 | info |  |
| t1_mln_n80 | axis u/a0 rms err (MOC net) | 0 | 0.005864 | +0.00586 | 0.01 | PASS |  |
| t1_mln_n80 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0063362 | +0.00634 | 0.01 | PASS |  |
| t1_mln_n80 | wall Mach rms err | 0 | 0.0059593 | +0.00596 | 0.03 | PASS | rockmoc wall M |
| t1_mln_n80 | MOC field Mach rms err (9943 pts, x>0.5Rt) | 0 | 0.0037269 | +0.00373 | 0.01 | PASS |  |
| t1_mln_n80 | MOC field flow-angle rms err [deg] | 0 | 0.19693 | +0.197 | 0.5 | PASS |  |
| t1_mln_n80 | MOC field Mach max |err| | 0 | 0.014067 | +0.0141 | 0.05 | info |  |
| t1_mln_n80 | MOC field Mach median |err| | 0 | 0.0014731 | +0.00147 | 0.01 | info | 97 % of net inside CFD cell hull |
| t1_planar_M2.4 | mass imbalance in/out (mean last half) | 0 | 1.1523e-05 | +1.15e-05 | 0.002 | PASS | steadiness |
| t1_planar_M2.4 | outlet mdot std/mean (last half) | 0 | 0.00014542 | +0.000145 | 0.01 | info |  |
| t1_planar_M2.4 | Isp_vac [s] | 65.109 | 65.091 | -0.03 % | 1.0 % | PASS |  |
| t1_planar_M2.4 | exit Mach (area mean) | 2.4 | 2.3973 | -0.11 % | 1.0 % | PASS |  |
| t1_planar_M2.4 | exit Mach nonuniformity (std) | 0 | 0.0081167 | +0.00812 | 0.03 | PASS |  |
| t1_planar_M2.4 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.21371 | +0.214 | 0.02 | info |  |
| t1_planar_M2.4 | axis p/p0 max |err| (1-D) | 0 | 0.5511 | +0.551 | 0.06 | info |  |
| t1_planar_M2.4 | axis p/p0 rms err (1-D) | 0 | 0.20361 | +0.204 | 0.05 | info |  |
| t1_planar_M2.4 | axis T/T0 max |err| (1-D) | 0 | 0.13362 | +0.134 | 0.01 | info |  |
| t1_planar_M2.4 | axis T/T0 rms err (1-D) | 0 | 0.058066 | +0.0581 | 0.01 | info |  |
| t1_planar_M2.4 | axis rho/rho0 max |err| (1-D) | 0 | 0.36826 | +0.368 | 0.05 | info |  |
| t1_planar_M2.4 | axis rho/rho0 rms err (1-D) | 0 | 0.14544 | +0.145 | 0.04 | info |  |
| t1_planar_M2.4 | axis u/a0 max |err| (1-D) | 0 | 0.16282 | +0.163 | 0.01 | info |  |
| t1_planar_M2.4 | axis u/a0 rms err (1-D) | 0 | 0.043036 | +0.043 | 0.01 | info |  |
| t1_planar_M2.4 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.070526 | +0.0705 | 0.01 | info |  |
| t1_planar_M2.4 | wall Mach rms err | 0 | 0.0087574 | +0.00876 | 0.03 | info | rockmoc wall M |
| t1_prod_mln | mass imbalance in/out (mean last half) | 0 | 2.382e-06 | +2.38e-06 | 0.002 | PASS | steadiness |
| t1_prod_mln | outlet mdot std/mean (last half) | 0 | 0.00031346 | +0.000313 | 0.01 | info |  |
| t1_prod_mln | Isp_vac [s] | 278.55 | 278.5 | -0.02 % | 0.5 % | PASS |  |
| t1_prod_mln | exit Mach (area mean) | 3 | 2.9986 | -0.05 % | 1.0 % | PASS |  |
| t1_prod_mln | exit Mach nonuniformity (std) | 0 | 0.0048238 | +0.00482 | 0.03 | PASS |  |
| t1_prod_mln | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.018187 | +0.0182 | 0.02 | info |  |
| t1_prod_mln | axis p/p0 max |err| (MOC net) | 0 | 0.18041 | +0.18 | 0.06 | info |  |
| t1_prod_mln | axis p/p0 rms err (MOC net) | 0 | 0.028199 | +0.0282 | 0.05 | PASS |  |
| t1_prod_mln | axis T/T0 max |err| (MOC net) | 0 | 0.030958 | +0.031 | 0.01 | info |  |
| t1_prod_mln | axis T/T0 rms err (MOC net) | 0 | 0.0048879 | +0.00489 | 0.01 | PASS |  |
| t1_prod_mln | axis rho/rho0 max |err| (MOC net) | 0 | 0.14496 | +0.145 | 0.05 | info |  |
| t1_prod_mln | axis rho/rho0 rms err (MOC net) | 0 | 0.023072 | +0.0231 | 0.04 | PASS |  |
| t1_prod_mln | axis u/a0 max |err| (MOC net) | 0 | 0.016219 | +0.0162 | 0.01 | info |  |
| t1_prod_mln | axis u/a0 rms err (MOC net) | 0 | 0.0055686 | +0.00557 | 0.01 | PASS |  |
| t1_prod_mln | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0060959 | +0.0061 | 0.01 | PASS |  |
| t1_prod_mln | wall Mach rms err | 0 | 0.0071581 | +0.00716 | 0.03 | PASS | rockmoc wall M |
| t1_prod_mln | MOC field Mach rms err (14905 pts, x>0.5Rt) | 0 | 0.0038696 | +0.00387 | 0.01 | PASS |  |
| t1_prod_mln | MOC field flow-angle rms err [deg] | 0 | 0.2026 | +0.203 | 0.5 | PASS |  |
| t1_prod_mln | MOC field Mach max |err| | 0 | 0.017828 | +0.0178 | 0.05 | info |  |
| t1_prod_mln | MOC field Mach median |err| | 0 | 0.0013328 | +0.00133 | 0.01 | info | 97 % of net inside CFD cell hull |
| t1_rao_100 | mass imbalance in/out (mean last half) | 0 | 8.6324e-06 | +8.63e-06 | 0.002 | PASS | steadiness |
| t1_rao_100 | outlet mdot std/mean (last half) | 0 | 0.00067502 | +0.000675 | 0.01 | info |  |
| t1_rao_100 | Isp_vac [s] | 276.69 | 276.58 | -0.04 % | 1.0 % | PASS |  |
| t1_rao_100 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.21818 | +0.218 | 0.02 | info |  |
| t1_rao_100 | axis p/p0 max |err| (1-D) | 0 | 0.69512 | +0.695 | 0.06 | info |  |
| t1_rao_100 | axis p/p0 rms err (1-D) | 0 | 0.47262 | +0.473 | 0.05 | info |  |
| t1_rao_100 | axis T/T0 max |err| (1-D) | 0 | 0.19171 | +0.192 | 0.01 | info |  |
| t1_rao_100 | axis T/T0 rms err (1-D) | 0 | 0.097954 | +0.098 | 0.01 | info |  |
| t1_rao_100 | axis rho/rho0 max |err| (1-D) | 0 | 0.6228 | +0.623 | 0.05 | info |  |
| t1_rao_100 | axis rho/rho0 rms err (1-D) | 0 | 0.39479 | +0.395 | 0.04 | info |  |
| t1_rao_100 | axis u/a0 max |err| (1-D) | 0 | 0.16435 | +0.164 | 0.01 | info |  |
| t1_rao_100 | axis u/a0 rms err (1-D) | 0 | 0.077996 | +0.078 | 0.01 | info |  |
| t1_rao_100 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.1274 | +0.127 | 0.01 | info |  |
| t1_rao_100 | wall Mach rms err | 0 | 0.11421 | +0.114 | 0.03 | info | rockmoc wall M |
| t1_rao_60 | mass imbalance in/out (mean last half) | 0 | 1.336e-05 | +1.34e-05 | 0.002 | PASS | steadiness |
| t1_rao_60 | outlet mdot std/mean (last half) | 0 | 0.0002858 | +0.000286 | 0.01 | info |  |
| t1_rao_60 | Isp_vac [s] | 263.36 | 263.31 | -0.02 % | 1.0 % | PASS |  |
| t1_rao_60 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.22582 | +0.226 | 0.02 | info |  |
| t1_rao_60 | axis p/p0 max |err| (1-D) | 0 | 1.2622 | +1.26 | 0.06 | info |  |
| t1_rao_60 | axis p/p0 rms err (1-D) | 0 | 0.91091 | +0.911 | 0.05 | info |  |
| t1_rao_60 | axis T/T0 max |err| (1-D) | 0 | 0.15865 | +0.159 | 0.01 | info |  |
| t1_rao_60 | axis T/T0 rms err (1-D) | 0 | 0.1212 | +0.121 | 0.01 | info |  |
| t1_rao_60 | axis rho/rho0 max |err| (1-D) | 0 | 0.95249 | +0.952 | 0.05 | info |  |
| t1_rao_60 | axis rho/rho0 rms err (1-D) | 0 | 0.69595 | +0.696 | 0.04 | info |  |
| t1_rao_60 | axis u/a0 max |err| (1-D) | 0 | 0.17408 | +0.174 | 0.01 | info |  |
| t1_rao_60 | axis u/a0 rms err (1-D) | 0 | 0.11599 | +0.116 | 0.01 | info |  |
| t1_rao_60 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.1621 | +0.162 | 0.01 | info |  |
| t1_rao_60 | wall Mach rms err | 0 | 0.1765 | +0.176 | 0.03 | info | rockmoc wall M |
| t1_rao_80 | mass imbalance in/out (mean last half) | 0 | 1.6888e-06 | +1.69e-06 | 0.002 | PASS | steadiness |
| t1_rao_80 | outlet mdot std/mean (last half) | 0 | 0.00074829 | +0.000748 | 0.01 | info |  |
| t1_rao_80 | Isp_vac [s] | 272.85 | 272.68 | -0.06 % | 1.0 % | PASS |  |
| t1_rao_80 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.20399 | +0.204 | 0.02 | info |  |
| t1_rao_80 | axis p/p0 max |err| (1-D) | 0 | 0.89431 | +0.894 | 0.06 | info |  |
| t1_rao_80 | axis p/p0 rms err (1-D) | 0 | 0.51769 | +0.518 | 0.05 | info |  |
| t1_rao_80 | axis T/T0 max |err| (1-D) | 0 | 0.12212 | +0.122 | 0.01 | info |  |
| t1_rao_80 | axis T/T0 rms err (1-D) | 0 | 0.076967 | +0.077 | 0.01 | info |  |
| t1_rao_80 | axis rho/rho0 max |err| (1-D) | 0 | 0.68814 | +0.688 | 0.05 | info |  |
| t1_rao_80 | axis rho/rho0 rms err (1-D) | 0 | 0.40511 | +0.405 | 0.04 | info |  |
| t1_rao_80 | axis u/a0 max |err| (1-D) | 0 | 0.16763 | +0.168 | 0.01 | info |  |
| t1_rao_80 | axis u/a0 rms err (1-D) | 0 | 0.083955 | +0.084 | 0.01 | info |  |
| t1_rao_80 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.11495 | +0.115 | 0.01 | info |  |
| t1_rao_80 | wall Mach rms err | 0 | 0.13944 | +0.139 | 0.03 | info | rockmoc wall M |
| t1_raoctl_80 | mass imbalance in/out (mean last half) | 0 | 5.3076e-06 | +5.31e-06 | 0.002 | PASS | steadiness |
| t1_raoctl_80 | outlet mdot std/mean (last half) | 0 | 0.00066024 | +0.00066 | 0.01 | info |  |
| t1_raoctl_80 | Isp_vac [s] | 274.67 | 274.33 | -0.12 % | 0.5 % | PASS |  |
| t1_raoctl_80 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.013583 | +0.0136 | 0.02 | PASS |  |
| t1_raoctl_80 | axis p/p0 max |err| (MOC net) | 0 | 0.042826 | +0.0428 | 0.06 | info |  |
| t1_raoctl_80 | axis p/p0 rms err (MOC net) | 0 | 0.018828 | +0.0188 | 0.05 | PASS |  |
| t1_raoctl_80 | axis T/T0 max |err| (MOC net) | 0 | 0.0068881 | +0.00689 | 0.01 | info |  |
| t1_raoctl_80 | axis T/T0 rms err (MOC net) | 0 | 0.0031411 | +0.00314 | 0.01 | PASS |  |
| t1_raoctl_80 | axis rho/rho0 max |err| (MOC net) | 0 | 0.036188 | +0.0362 | 0.05 | info |  |
| t1_raoctl_80 | axis rho/rho0 rms err (MOC net) | 0 | 0.015788 | +0.0158 | 0.04 | PASS |  |
| t1_raoctl_80 | axis u/a0 max |err| (MOC net) | 0 | 0.011107 | +0.0111 | 0.01 | info |  |
| t1_raoctl_80 | axis u/a0 rms err (MOC net) | 0 | 0.004066 | +0.00407 | 0.01 | PASS |  |
| t1_raoctl_80 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0052445 | +0.00524 | 0.01 | PASS |  |
| t1_raoctl_80 | wall Mach rms err | 0 | 0.0042401 | +0.00424 | 0.03 | PASS | rockmoc wall M |
| t1_raoctl_80 | MOC field Mach rms err (6252 pts, x>0.5Rt) | 0 | 0.002574 | +0.00257 | 0.01 | PASS |  |
| t1_raoctl_80 | MOC field flow-angle rms err [deg] | 0 | 0.15498 | +0.155 | 0.5 | PASS |  |
| t1_raoctl_80 | MOC field Mach max |err| | 0 | 0.012275 | +0.0123 | 0.05 | info |  |
| t1_raoctl_80 | MOC field Mach median |err| | 0 | 0.00148 | +0.00148 | 0.01 | info | 98 % of net inside CFD cell hull |
| t1_raotoc_80 | mass imbalance in/out (mean last half) | 0 | 1.6557e-05 | +1.66e-05 | 0.002 | PASS | steadiness |
| t1_raotoc_80 | outlet mdot std/mean (last half) | 0 | 0.0013364 | +0.00134 | 0.01 | info |  |
| t1_raotoc_80 | Isp_vac [s] | 276.29 | 276.21 | -0.03 % | 1.0 % | PASS |  |
| t1_raotoc_80 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.34351 | +0.344 | 0.02 | info |  |
| t1_raotoc_80 | axis p/p0 max |err| (1-D) | 0 | 2.5032 | +2.5 | 0.06 | info |  |
| t1_raotoc_80 | axis p/p0 rms err (1-D) | 0 | 0.54251 | +0.543 | 0.05 | info |  |
| t1_raotoc_80 | axis T/T0 max |err| (1-D) | 0 | 0.32197 | +0.322 | 0.01 | info |  |
| t1_raotoc_80 | axis T/T0 rms err (1-D) | 0 | 0.10821 | +0.108 | 0.01 | info |  |
| t1_raotoc_80 | axis rho/rho0 max |err| (1-D) | 0 | 1.65 | +1.65 | 0.05 | info |  |
| t1_raotoc_80 | axis rho/rho0 rms err (1-D) | 0 | 0.40234 | +0.402 | 0.04 | info |  |
| t1_raotoc_80 | axis u/a0 max |err| (1-D) | 0 | 0.24533 | +0.245 | 0.01 | info |  |
| t1_raotoc_80 | axis u/a0 rms err (1-D) | 0 | 0.081242 | +0.0812 | 0.01 | info |  |
| t1_raotoc_80 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.13217 | +0.132 | 0.01 | info |  |
| t1_raotoc_80 | wall Mach rms err | 0 | 0.086075 | +0.0861 | 0.03 | info | rockmoc wall M |
| t1_tic_60 | mass imbalance in/out (mean last half) | 0 | 4.5394e-06 | +4.54e-06 | 0.002 | PASS | steadiness |
| t1_tic_60 | outlet mdot std/mean (last half) | 0 | 0.00041627 | +0.000416 | 0.01 | info |  |
| t1_tic_60 | Isp_vac [s] | 275.64 | 275.26 | -0.14 % | 0.5 % | PASS |  |
| t1_tic_60 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.016969 | +0.017 | 0.02 | PASS |  |
| t1_tic_60 | axis p/p0 max |err| (MOC net) | 0 | 0.10902 | +0.109 | 0.06 | info |  |
| t1_tic_60 | axis p/p0 rms err (MOC net) | 0 | 0.034847 | +0.0348 | 0.05 | PASS |  |
| t1_tic_60 | axis T/T0 max |err| (MOC net) | 0 | 0.019126 | +0.0191 | 0.01 | info |  |
| t1_tic_60 | axis T/T0 rms err (MOC net) | 0 | 0.0062529 | +0.00625 | 0.01 | PASS |  |
| t1_tic_60 | axis rho/rho0 max |err| (MOC net) | 0 | 0.088205 | +0.0882 | 0.05 | info |  |
| t1_tic_60 | axis rho/rho0 rms err (MOC net) | 0 | 0.028377 | +0.0284 | 0.04 | PASS |  |
| t1_tic_60 | axis u/a0 max |err| (MOC net) | 0 | 0.014261 | +0.0143 | 0.01 | info |  |
| t1_tic_60 | axis u/a0 rms err (MOC net) | 0 | 0.0053867 | +0.00539 | 0.01 | PASS |  |
| t1_tic_60 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0073844 | +0.00738 | 0.01 | PASS |  |
| t1_tic_60 | wall Mach rms err | 0 | 0.0050988 | +0.0051 | 0.03 | PASS | rockmoc wall M |
| t1_tic_60 | MOC field Mach rms err (3667 pts, x>0.5Rt) | 0 | 0.00496 | +0.00496 | 0.01 | PASS |  |
| t1_tic_60 | MOC field flow-angle rms err [deg] | 0 | 0.2308 | +0.231 | 0.5 | PASS |  |
| t1_tic_60 | MOC field Mach max |err| | 0 | 0.015924 | +0.0159 | 0.05 | info |  |
| t1_tic_60 | MOC field Mach median |err| | 0 | 0.0035558 | +0.00356 | 0.01 | info | 99 % of net inside CFD cell hull |
| t1_tic_80 | mass imbalance in/out (mean last half) | 0 | 1.1819e-06 | +1.18e-06 | 0.002 | PASS | steadiness |
| t1_tic_80 | outlet mdot std/mean (last half) | 0 | 0.00045709 | +0.000457 | 0.01 | info |  |
| t1_tic_80 | Isp_vac [s] | 278.03 | 278.01 | -0.01 % | 0.5 % | PASS |  |
| t1_tic_80 | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.019781 | +0.0198 | 0.02 | PASS |  |
| t1_tic_80 | axis p/p0 max |err| (MOC net) | 0 | 0.082937 | +0.0829 | 0.06 | info |  |
| t1_tic_80 | axis p/p0 rms err (MOC net) | 0 | 0.032135 | +0.0321 | 0.05 | PASS |  |
| t1_tic_80 | axis T/T0 max |err| (MOC net) | 0 | 0.014901 | +0.0149 | 0.01 | info |  |
| t1_tic_80 | axis T/T0 rms err (MOC net) | 0 | 0.0057784 | +0.00578 | 0.01 | PASS |  |
| t1_tic_80 | axis rho/rho0 max |err| (MOC net) | 0 | 0.067036 | +0.067 | 0.05 | info |  |
| t1_tic_80 | axis rho/rho0 rms err (MOC net) | 0 | 0.02619 | +0.0262 | 0.04 | PASS |  |
| t1_tic_80 | axis u/a0 max |err| (MOC net) | 0 | 0.016331 | +0.0163 | 0.01 | info |  |
| t1_tic_80 | axis u/a0 rms err (MOC net) | 0 | 0.0053922 | +0.00539 | 0.01 | PASS |  |
| t1_tic_80 | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0075997 | +0.0076 | 0.01 | PASS |  |
| t1_tic_80 | wall Mach rms err | 0 | 0.0048768 | +0.00488 | 0.03 | PASS | rockmoc wall M |
| t1_tic_80 | MOC field Mach rms err (3832 pts, x>0.5Rt) | 0 | 0.0051852 | +0.00519 | 0.01 | PASS |  |
| t1_tic_80 | MOC field flow-angle rms err [deg] | 0 | 0.22948 | +0.229 | 0.5 | PASS |  |
| t1_tic_80 | MOC field Mach max |err| | 0 | 0.014816 | +0.0148 | 0.05 | info |  |
| t1_tic_80 | MOC field Mach median |err| | 0 | 0.0037777 | +0.00378 | 0.01 | info | 99 % of net inside CFD cell hull |

## GCI

Mesh independence (coarse / medium / fine, refinement sqrt(2) per direction); Celik et al. GCI on the fine mesh.

| case | quantity | rockmoc / ref | CFD | error | tol | status | note |
|---|---|---|---|---|---|---|---|
| t1_cone_15_coarse | mass imbalance in/out (mean last half) | 0 | 9.2614e-07 | +9.26e-07 | 0.002 | PASS | steadiness |
| t1_cone_15_coarse | outlet mdot std/mean (last half) | 0 | 0.00020891 | +0.000209 | 0.01 | info |  |
| t1_cone_15_coarse | Isp_vac [s] | 273.8 | 274.43 | +0.23 % | 1.0 % | PASS |  |
| t1_cone_15_coarse | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.2283 | +0.228 | 0.02 | info |  |
| t1_cone_15_coarse | axis p/p0 max |err| (1-D) | 0 | 0.677 | +0.677 | 0.06 | info |  |
| t1_cone_15_coarse | axis p/p0 rms err (1-D) | 0 | 0.36136 | +0.361 | 0.05 | info |  |
| t1_cone_15_coarse | axis T/T0 max |err| (1-D) | 0 | 0.10594 | +0.106 | 0.01 | info |  |
| t1_cone_15_coarse | axis T/T0 rms err (1-D) | 0 | 0.064755 | +0.0648 | 0.01 | info |  |
| t1_cone_15_coarse | axis rho/rho0 max |err| (1-D) | 0 | 0.52772 | +0.528 | 0.05 | info |  |
| t1_cone_15_coarse | axis rho/rho0 rms err (1-D) | 0 | 0.29321 | +0.293 | 0.04 | info |  |
| t1_cone_15_coarse | axis u/a0 max |err| (1-D) | 0 | 0.19148 | +0.191 | 0.01 | info |  |
| t1_cone_15_coarse | axis u/a0 rms err (1-D) | 0 | 0.061255 | +0.0613 | 0.01 | info |  |
| t1_cone_15_coarse | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.091851 | +0.0919 | 0.01 | info |  |
| t1_cone_15_coarse | wall Mach rms err | 0 | 0.035756 | +0.0358 | 0.03 | info | rockmoc wall M |
| t1_cone_15_fine | mass imbalance in/out (mean last half) | 0 | 3.1677e-07 | +3.17e-07 | 0.002 | PASS | steadiness |
| t1_cone_15_fine | outlet mdot std/mean (last half) | 0 | 0.00042398 | +0.000424 | 0.01 | info |  |
| t1_cone_15_fine | Isp_vac [s] | 273.8 | 274.43 | +0.23 % | 1.0 % | PASS |  |
| t1_cone_15_fine | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.22892 | +0.229 | 0.02 | info |  |
| t1_cone_15_fine | axis p/p0 max |err| (1-D) | 0 | 0.68347 | +0.683 | 0.06 | info |  |
| t1_cone_15_fine | axis p/p0 rms err (1-D) | 0 | 0.37512 | +0.375 | 0.05 | info |  |
| t1_cone_15_fine | axis T/T0 max |err| (1-D) | 0 | 0.12213 | +0.122 | 0.01 | info |  |
| t1_cone_15_fine | axis T/T0 rms err (1-D) | 0 | 0.06809 | +0.0681 | 0.01 | info |  |
| t1_cone_15_fine | axis rho/rho0 max |err| (1-D) | 0 | 0.53255 | +0.533 | 0.05 | info |  |
| t1_cone_15_fine | axis rho/rho0 rms err (1-D) | 0 | 0.30497 | +0.305 | 0.04 | info |  |
| t1_cone_15_fine | axis u/a0 max |err| (1-D) | 0 | 0.19184 | +0.192 | 0.01 | info |  |
| t1_cone_15_fine | axis u/a0 rms err (1-D) | 0 | 0.063255 | +0.0633 | 0.01 | info |  |
| t1_cone_15_fine | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.09585 | +0.0958 | 0.01 | info |  |
| t1_cone_15_fine | wall Mach rms err | 0 | 0.035962 | +0.036 | 0.03 | info | rockmoc wall M |
| t1_mln_M3_coarse | mass imbalance in/out (mean last half) | 0 | 2.5854e-07 | +2.59e-07 | 0.002 | PASS | steadiness |
| t1_mln_M3_coarse | outlet mdot std/mean (last half) | 0 | 0.00018061 | +0.000181 | 0.01 | info |  |
| t1_mln_M3_coarse | Isp_vac [s] | 278.55 | 278.5 | -0.02 % | 0.5 % | PASS |  |
| t1_mln_M3_coarse | exit Mach (area mean) | 3 | 2.9983 | -0.06 % | 1.0 % | PASS |  |
| t1_mln_M3_coarse | exit Mach nonuniformity (std) | 0 | 0.0046528 | +0.00465 | 0.03 | PASS |  |
| t1_mln_M3_coarse | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.02166 | +0.0217 | 0.02 | info |  |
| t1_mln_M3_coarse | axis p/p0 max |err| (MOC net) | 0 | 0.11635 | +0.116 | 0.06 | info |  |
| t1_mln_M3_coarse | axis p/p0 rms err (MOC net) | 0 | 0.025831 | +0.0258 | 0.05 | PASS |  |
| t1_mln_M3_coarse | axis T/T0 max |err| (MOC net) | 0 | 0.021032 | +0.021 | 0.01 | info |  |
| t1_mln_M3_coarse | axis T/T0 rms err (MOC net) | 0 | 0.0045505 | +0.00455 | 0.01 | PASS |  |
| t1_mln_M3_coarse | axis rho/rho0 max |err| (MOC net) | 0 | 0.093353 | +0.0934 | 0.05 | info |  |
| t1_mln_M3_coarse | axis rho/rho0 rms err (MOC net) | 0 | 0.02121 | +0.0212 | 0.04 | PASS |  |
| t1_mln_M3_coarse | axis u/a0 max |err| (MOC net) | 0 | 0.014151 | +0.0142 | 0.01 | info |  |
| t1_mln_M3_coarse | axis u/a0 rms err (MOC net) | 0 | 0.0052415 | +0.00524 | 0.01 | PASS |  |
| t1_mln_M3_coarse | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0066315 | +0.00663 | 0.01 | PASS |  |
| t1_mln_M3_coarse | wall Mach rms err | 0 | 0.0053096 | +0.00531 | 0.03 | PASS | rockmoc wall M |
| t1_mln_M3_coarse | MOC field Mach rms err (2470 pts, x>0.5Rt) | 0 | 0.0045338 | +0.00453 | 0.01 | PASS |  |
| t1_mln_M3_coarse | MOC field flow-angle rms err [deg] | 0 | 0.22913 | +0.229 | 0.5 | PASS |  |
| t1_mln_M3_coarse | MOC field Mach max |err| | 0 | 0.022819 | +0.0228 | 0.05 | info |  |
| t1_mln_M3_coarse | MOC field Mach median |err| | 0 | 0.0018729 | +0.00187 | 0.01 | info | 96 % of net inside CFD cell hull |
| t1_mln_M3_fine | mass imbalance in/out (mean last half) | 0 | 7.8362e-07 | +7.84e-07 | 0.002 | PASS | steadiness |
| t1_mln_M3_fine | outlet mdot std/mean (last half) | 0 | 0.00018165 | +0.000182 | 0.01 | info |  |
| t1_mln_M3_fine | Isp_vac [s] | 278.55 | 278.5 | -0.01 % | 0.5 % | PASS |  |
| t1_mln_M3_fine | exit Mach (area mean) | 3 | 2.999 | -0.03 % | 1.0 % | PASS |  |
| t1_mln_M3_fine | exit Mach nonuniformity (std) | 0 | 0.0025412 | +0.00254 | 0.03 | PASS |  |
| t1_mln_M3_fine | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.023739 | +0.0237 | 0.02 | info |  |
| t1_mln_M3_fine | axis p/p0 max |err| (MOC net) | 0 | 0.10065 | +0.101 | 0.06 | info |  |
| t1_mln_M3_fine | axis p/p0 rms err (MOC net) | 0 | 0.024693 | +0.0247 | 0.05 | PASS |  |
| t1_mln_M3_fine | axis T/T0 max |err| (MOC net) | 0 | 0.018475 | +0.0185 | 0.01 | info |  |
| t1_mln_M3_fine | axis T/T0 rms err (MOC net) | 0 | 0.0044557 | +0.00446 | 0.01 | PASS |  |
| t1_mln_M3_fine | axis rho/rho0 max |err| (MOC net) | 0 | 0.083727 | +0.0837 | 0.05 | info |  |
| t1_mln_M3_fine | axis rho/rho0 rms err (MOC net) | 0 | 0.020369 | +0.0204 | 0.04 | PASS |  |
| t1_mln_M3_fine | axis u/a0 max |err| (MOC net) | 0 | 0.017748 | +0.0177 | 0.01 | info |  |
| t1_mln_M3_fine | axis u/a0 rms err (MOC net) | 0 | 0.0051045 | +0.0051 | 0.01 | PASS |  |
| t1_mln_M3_fine | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0060313 | +0.00603 | 0.01 | PASS |  |
| t1_mln_M3_fine | wall Mach rms err | 0 | 0.0045842 | +0.00458 | 0.03 | PASS | rockmoc wall M |
| t1_mln_M3_fine | MOC field Mach rms err (2474 pts, x>0.5Rt) | 0 | 0.0031572 | +0.00316 | 0.01 | PASS |  |
| t1_mln_M3_fine | MOC field flow-angle rms err [deg] | 0 | 0.16467 | +0.165 | 0.5 | PASS |  |
| t1_mln_M3_fine | MOC field Mach max |err| | 0 | 0.013604 | +0.0136 | 0.05 | info |  |
| t1_mln_M3_fine | MOC field Mach median |err| | 0 | 0.0012843 | +0.00128 | 0.01 | info | 97 % of net inside CFD cell hull |
| t1_rao_80_coarse | mass imbalance in/out (mean last half) | 0 | 3.3672e-06 | +3.37e-06 | 0.002 | PASS | steadiness |
| t1_rao_80_coarse | outlet mdot std/mean (last half) | 0 | 0.0005255 | +0.000526 | 0.01 | info |  |
| t1_rao_80_coarse | Isp_vac [s] | 272.85 | 272.69 | -0.06 % | 1.0 % | PASS |  |
| t1_rao_80_coarse | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.2059 | +0.206 | 0.02 | info |  |
| t1_rao_80_coarse | axis p/p0 max |err| (1-D) | 0 | 0.87835 | +0.878 | 0.06 | info |  |
| t1_rao_80_coarse | axis p/p0 rms err (1-D) | 0 | 0.51325 | +0.513 | 0.05 | info |  |
| t1_rao_80_coarse | axis T/T0 max |err| (1-D) | 0 | 0.12044 | +0.12 | 0.01 | info |  |
| t1_rao_80_coarse | axis T/T0 rms err (1-D) | 0 | 0.076405 | +0.0764 | 0.01 | info |  |
| t1_rao_80_coarse | axis rho/rho0 max |err| (1-D) | 0 | 0.67643 | +0.676 | 0.05 | info |  |
| t1_rao_80_coarse | axis rho/rho0 rms err (1-D) | 0 | 0.40177 | +0.402 | 0.04 | info |  |
| t1_rao_80_coarse | axis u/a0 max |err| (1-D) | 0 | 0.16774 | +0.168 | 0.01 | info |  |
| t1_rao_80_coarse | axis u/a0 rms err (1-D) | 0 | 0.083867 | +0.0839 | 0.01 | info |  |
| t1_rao_80_coarse | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.11467 | +0.115 | 0.01 | info |  |
| t1_rao_80_coarse | wall Mach rms err | 0 | 0.1407 | +0.141 | 0.03 | info | rockmoc wall M |
| t1_rao_80_fine | mass imbalance in/out (mean last half) | 0 | 7.854e-06 | +7.85e-06 | 0.002 | PASS | steadiness |
| t1_rao_80_fine | outlet mdot std/mean (last half) | 0 | 0.00068668 | +0.000687 | 0.01 | info |  |
| t1_rao_80_fine | Isp_vac [s] | 272.85 | 272.74 | -0.04 % | 1.0 % | PASS |  |
| t1_rao_80_fine | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.20499 | +0.205 | 0.02 | info |  |
| t1_rao_80_fine | axis p/p0 max |err| (1-D) | 0 | 0.89646 | +0.896 | 0.06 | info |  |
| t1_rao_80_fine | axis p/p0 rms err (1-D) | 0 | 0.51922 | +0.519 | 0.05 | info |  |
| t1_rao_80_fine | axis T/T0 max |err| (1-D) | 0 | 0.12234 | +0.122 | 0.01 | info |  |
| t1_rao_80_fine | axis T/T0 rms err (1-D) | 0 | 0.077232 | +0.0772 | 0.01 | info |  |
| t1_rao_80_fine | axis rho/rho0 max |err| (1-D) | 0 | 0.68973 | +0.69 | 0.05 | info |  |
| t1_rao_80_fine | axis rho/rho0 rms err (1-D) | 0 | 0.40631 | +0.406 | 0.04 | info |  |
| t1_rao_80_fine | axis u/a0 max |err| (1-D) | 0 | 0.16987 | +0.17 | 0.01 | info |  |
| t1_rao_80_fine | axis u/a0 rms err (1-D) | 0 | 0.084414 | +0.0844 | 0.01 | info |  |
| t1_rao_80_fine | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.11542 | +0.115 | 0.01 | info |  |
| t1_rao_80_fine | wall Mach rms err | 0 | 0.13908 | +0.139 | 0.03 | info | rockmoc wall M |

## T2

Full nozzles with chamber and converging section (subsonic total-pressure inlet). Tests throat models (Hall / Kliegel-Levine), discharge coefficient, and the MOC start-line assumption; includes two experiments.

| case | quantity | rockmoc / ref | CFD | error | tol | status | note |
|---|---|---|---|---|---|---|---|
| t2_cuffel | mass imbalance in/out (mean last half) | 0 | 1.1669e-05 | +1.17e-05 | 0.002 | PASS | steadiness |
| t2_cuffel | outlet mdot std/mean (last half) | 0 | 0.0015461 | +0.00155 | 0.01 | info |  |
| t2_cuffel | Isp_vac [s] | 69.313 | 69.585 | +0.39 % | 1.0 % | PASS |  |
| t2_cuffel | discharge coefficient Cd | 0.98165 | 0.98106 | -0.06 % | 0.5 % | PASS | rockmoc transonic series |
| t2_cuffel | Cd vs experiment | 0.985 | 0.98106 | -0.40 % | 0.5 % | PASS | Cuffel 1969 measured 0.985 |
| t2_cuffel | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.28254 | +0.283 | 0.02 | info |  |
| t2_cuffel | axis p/p0 max |err| (1-D) | 0 | 2.0916 | +2.09 | 0.06 | info |  |
| t2_cuffel | axis p/p0 rms err (1-D) | 0 | 0.65328 | +0.653 | 0.05 | info |  |
| t2_cuffel | axis T/T0 max |err| (1-D) | 0 | 0.43692 | +0.437 | 0.01 | info |  |
| t2_cuffel | axis T/T0 rms err (1-D) | 0 | 0.19332 | +0.193 | 0.01 | info |  |
| t2_cuffel | axis rho/rho0 max |err| (1-D) | 0 | 1.1509 | +1.15 | 0.05 | info |  |
| t2_cuffel | axis rho/rho0 rms err (1-D) | 0 | 0.4275 | +0.428 | 0.04 | info |  |
| t2_cuffel | axis u/a0 max |err| (1-D) | 0 | 0.18209 | +0.182 | 0.01 | info |  |
| t2_cuffel | axis u/a0 rms err (1-D) | 0 | 0.066898 | +0.0669 | 0.01 | info |  |
| t2_cuffel | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.16436 | +0.164 | 0.01 | info |  |
| t2_cuffel | wall Mach rms err | 0 | 0.051021 | +0.051 | 0.03 | info | rockmoc wall M |
| t2_cuffel | throat-plane axis M (Kliegel-Levine) | 0.78982 | 0.80428 | +1.83 % | 5.0 % | PASS |  |
| t2_cuffel | throat-plane wall M (Kliegel-Levine) | 1.2756 | 1.2812 | +0.44 % | 8.0 % | PASS |  |
| t2_cuffel | throat-plane axis M vs experiment | 0.8 | 0.80428 | +0.53 % | 5.0 % | PASS | Cuffel 1969 |
| t2_cuffel | throat-plane wall M vs experiment | 1.4 | 1.2812 | -8.48 % | 10.0 % | PASS | Cuffel 1969 |
| t2_d5377_inv | mass imbalance in/out (mean last half) | 0 | 1.064e-05 | +1.06e-05 | 0.002 | PASS | steadiness |
| t2_d5377_inv | outlet mdot std/mean (last half) | 0 | 0.0040285 | +0.00403 | 0.01 | info |  |
| t2_d5377_inv | discharge coefficient Cd | 0.99621 | 0.99592 | -0.03 % | 0.5 % | PASS | rockmoc transonic series |
| t2_d5377_inv | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.1563 | +0.156 | 0.02 | info |  |
| t2_d5377_inv | axis p/p0 max |err| (1-D) | 0 | 0.44502 | +0.445 | 0.06 | info |  |
| t2_d5377_inv | axis p/p0 rms err (1-D) | 0 | 0.23542 | +0.235 | 0.05 | info |  |
| t2_d5377_inv | axis T/T0 max |err| (1-D) | 0 | 0.13192 | +0.132 | 0.01 | info |  |
| t2_d5377_inv | axis T/T0 rms err (1-D) | 0 | 0.066066 | +0.0661 | 0.01 | info |  |
| t2_d5377_inv | axis rho/rho0 max |err| (1-D) | 0 | 0.30074 | +0.301 | 0.05 | info |  |
| t2_d5377_inv | axis rho/rho0 rms err (1-D) | 0 | 0.16471 | +0.165 | 0.04 | info |  |
| t2_d5377_inv | axis u/a0 max |err| (1-D) | 0 | 0.1155 | +0.115 | 0.01 | info |  |
| t2_d5377_inv | axis u/a0 rms err (1-D) | 0 | 0.028212 | +0.0282 | 0.01 | info |  |
| t2_d5377_inv | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.056755 | +0.0568 | 0.01 | info |  |
| t2_d5377_inv | wall p/p0 vs TN D-5377 taps (rms log err) | 0 | 0.070484 | +0.0705 | 0.1 | PASS | 20 taps |
| t2_ideal_full | mass imbalance in/out (mean last half) | 0 | 0.00033544 | +0.000335 | 0.002 | PASS | steadiness |
| t2_ideal_full | outlet mdot std/mean (last half) | 0 | 0.0031948 | +0.00319 | 0.01 | info |  |
| t2_ideal_full | Isp_vac [s] | 278.55 | 278.63 | +0.03 % | 1.0 % | PASS |  |
| t2_ideal_full | discharge coefficient Cd | 0.99445 | 0.99419 | -0.03 % | 0.5 % | PASS | rockmoc transonic series |
| t2_ideal_full | exit Mach (area mean) | 3 | 3.0027 | +0.09 % | 1.0 % | PASS |  |
| t2_ideal_full | exit Mach nonuniformity (std) | 0 | 0.0054026 | +0.0054 | 0.03 | PASS |  |
| t2_ideal_full | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.018923 | +0.0189 | 0.02 | info |  |
| t2_ideal_full | axis p/p0 max |err| (MOC net) | 0 | 0.094967 | +0.095 | 0.06 | info |  |
| t2_ideal_full | axis p/p0 rms err (MOC net) | 0 | 0.039933 | +0.0399 | 0.05 | PASS |  |
| t2_ideal_full | axis T/T0 max |err| (MOC net) | 0 | 0.017132 | +0.0171 | 0.01 | info |  |
| t2_ideal_full | axis T/T0 rms err (MOC net) | 0 | 0.0070066 | +0.00701 | 0.01 | PASS |  |
| t2_ideal_full | axis rho/rho0 max |err| (MOC net) | 0 | 0.076259 | +0.0763 | 0.05 | info |  |
| t2_ideal_full | axis rho/rho0 rms err (MOC net) | 0 | 0.033425 | +0.0334 | 0.04 | PASS |  |
| t2_ideal_full | axis u/a0 max |err| (MOC net) | 0 | 0.011524 | +0.0115 | 0.01 | info |  |
| t2_ideal_full | axis u/a0 rms err (MOC net) | 0 | 0.0060605 | +0.00606 | 0.01 | PASS |  |
| t2_ideal_full | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0094683 | +0.00947 | 0.01 | PASS |  |
| t2_ideal_full | wall Mach rms err | 0 | 0.0074294 | +0.00743 | 0.03 | PASS | rockmoc wall M |
| t2_ideal_full | MOC field Mach rms err (3890 pts, x>0.5Rt) | 0 | 0.0048293 | +0.00483 | 0.01 | PASS |  |
| t2_ideal_full | MOC field flow-angle rms err [deg] | 0 | 0.22555 | +0.226 | 0.5 | PASS |  |
| t2_ideal_full | MOC field Mach max |err| | 0 | 0.01601 | +0.016 | 0.05 | info |  |
| t2_ideal_full | MOC field Mach median |err| | 0 | 0.0041745 | +0.00417 | 0.01 | info | 99 % of net inside CFD cell hull |
| t2_ideal_full | throat-plane axis M (Kliegel-Levine) | 0.88187 | 0.88486 | +0.34 % | 5.0 % | PASS |  |
| t2_ideal_full | throat-plane wall M (Kliegel-Levine) | 1.1347 | 1.1366 | +0.17 % | 8.0 % | PASS |  |
| t2_mln_full | mass imbalance in/out (mean last half) | 0 | 0.00039035 | +0.00039 | 0.002 | PASS | steadiness |
| t2_mln_full | outlet mdot std/mean (last half) | 0 | 0.0029292 | +0.00293 | 0.01 | info |  |
| t2_mln_full | Isp_vac [s] | 278.55 | 278.54 | -0.00 % | 1.0 % | PASS |  |
| t2_mln_full | discharge coefficient Cd | 0.99445 | 0.99426 | -0.02 % | 0.5 % | PASS | rockmoc transonic series |
| t2_mln_full | exit Mach (area mean) | 3 | 2.9999 | -0.00 % | 1.0 % | PASS |  |
| t2_mln_full | exit Mach nonuniformity (std) | 0 | 0.0049453 | +0.00495 | 0.03 | PASS |  |
| t2_mln_full | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.090676 | +0.0907 | 0.02 | info |  |
| t2_mln_full | axis p/p0 max |err| (MOC net) | 0 | 0.37281 | +0.373 | 0.06 | info |  |
| t2_mln_full | axis p/p0 rms err (MOC net) | 0 | 0.10895 | +0.109 | 0.05 | info |  |
| t2_mln_full | axis T/T0 max |err| (MOC net) | 0 | 0.079797 | +0.0798 | 0.01 | info |  |
| t2_mln_full | axis T/T0 rms err (MOC net) | 0 | 0.021454 | +0.0215 | 0.01 | info |  |
| t2_mln_full | axis rho/rho0 max |err| (MOC net) | 0 | 0.31853 | +0.319 | 0.05 | info |  |
| t2_mln_full | axis rho/rho0 rms err (MOC net) | 0 | 0.090423 | +0.0904 | 0.04 | info |  |
| t2_mln_full | axis u/a0 max |err| (MOC net) | 0 | 0.046255 | +0.0463 | 0.01 | info |  |
| t2_mln_full | axis u/a0 rms err (MOC net) | 0 | 0.011564 | +0.0116 | 0.01 | info |  |
| t2_mln_full | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.022774 | +0.0228 | 0.01 | info |  |
| t2_mln_full | wall Mach rms err | 0 | 0.0079276 | +0.00793 | 0.03 | PASS | rockmoc wall M |
| t2_mln_full | MOC field Mach rms err (2472 pts, x>0.5Rt) | 0 | 0.0069913 | +0.00699 | 0.01 | PASS |  |
| t2_mln_full | MOC field flow-angle rms err [deg] | 0 | 0.41915 | +0.419 | 0.5 | PASS |  |
| t2_mln_full | MOC field Mach max |err| | 0 | 0.047116 | +0.0471 | 0.05 | info |  |
| t2_mln_full | MOC field Mach median |err| | 0 | 0.0026621 | +0.00266 | 0.01 | info | 97 % of net inside CFD cell hull |
| t2_mln_full | throat-plane axis M (Kliegel-Levine) | 0.88187 | 0.88226 | +0.04 % | 5.0 % | info | MLN sharp-corner throat: series not applicable |
| t2_mln_full | throat-plane wall M (Kliegel-Levine) | 1.1347 | 1.1305 | -0.37 % | 8.0 % | info | MLN sharp-corner throat: series not applicable |
| t2_rao80_rc0.625 | mass imbalance in/out (mean last half) | 0 | 2.4607e-05 | +2.46e-05 | 0.002 | PASS | steadiness |
| t2_rao80_rc0.625 | outlet mdot std/mean (last half) | 0 | 0.0030823 | +0.00308 | 0.01 | info |  |
| t2_rao80_rc0.625 | Isp_vac [s] | 272.85 | 273 | +0.05 % | 1.0 % | PASS |  |
| t2_rao80_rc0.625 | discharge coefficient Cd | 0.98296 | 0.98333 | +0.04 % | 0.5 % | PASS | rockmoc transonic series |
| t2_rao80_rc0.625 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.17709 | +0.177 | 0.02 | info |  |
| t2_rao80_rc0.625 | axis p/p0 max |err| (1-D) | 0 | 0.7923 | +0.792 | 0.06 | info |  |
| t2_rao80_rc0.625 | axis p/p0 rms err (1-D) | 0 | 0.47432 | +0.474 | 0.05 | info |  |
| t2_rao80_rc0.625 | axis T/T0 max |err| (1-D) | 0 | 0.11103 | +0.111 | 0.01 | info |  |
| t2_rao80_rc0.625 | axis T/T0 rms err (1-D) | 0 | 0.072267 | +0.0723 | 0.01 | info |  |
| t2_rao80_rc0.625 | axis rho/rho0 max |err| (1-D) | 0 | 0.61298 | +0.613 | 0.05 | info |  |
| t2_rao80_rc0.625 | axis rho/rho0 rms err (1-D) | 0 | 0.37309 | +0.373 | 0.04 | info |  |
| t2_rao80_rc0.625 | axis u/a0 max |err| (1-D) | 0 | 0.14506 | +0.145 | 0.01 | info |  |
| t2_rao80_rc0.625 | axis u/a0 rms err (1-D) | 0 | 0.075404 | +0.0754 | 0.01 | info |  |
| t2_rao80_rc0.625 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.1053 | +0.105 | 0.01 | info |  |
| t2_rao80_rc0.625 | wall Mach rms err | 0 | 0.14003 | +0.14 | 0.03 | info | rockmoc wall M |
| t2_rao80_rc0.625 | throat-plane axis M (Kliegel-Levine) | 0.80359 | 0.82312 | +2.43 % | 5.0 % | PASS |  |
| t2_rao80_rc0.625 | throat-plane wall M (Kliegel-Levine) | 1.2491 | 1.2582 | +0.73 % | 8.0 % | PASS |  |
| t2_rao80_rc1 | mass imbalance in/out (mean last half) | 0 | 5.3122e-05 | +5.31e-05 | 0.002 | PASS | steadiness |
| t2_rao80_rc1 | outlet mdot std/mean (last half) | 0 | 0.0026916 | +0.00269 | 0.01 | info |  |
| t2_rao80_rc1 | Isp_vac [s] | 272.85 | 272.87 | +0.01 % | 1.0 % | PASS |  |
| t2_rao80_rc1 | discharge coefficient Cd | 0.99022 | 0.99014 | -0.01 % | 0.5 % | PASS | rockmoc transonic series |
| t2_rao80_rc1 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.19216 | +0.192 | 0.02 | info |  |
| t2_rao80_rc1 | axis p/p0 max |err| (1-D) | 0 | 0.83918 | +0.839 | 0.06 | info |  |
| t2_rao80_rc1 | axis p/p0 rms err (1-D) | 0 | 0.49761 | +0.498 | 0.05 | info |  |
| t2_rao80_rc1 | axis T/T0 max |err| (1-D) | 0 | 0.11613 | +0.116 | 0.01 | info |  |
| t2_rao80_rc1 | axis T/T0 rms err (1-D) | 0 | 0.074696 | +0.0747 | 0.01 | info |  |
| t2_rao80_rc1 | axis rho/rho0 max |err| (1-D) | 0 | 0.64768 | +0.648 | 0.05 | info |  |
| t2_rao80_rc1 | axis rho/rho0 rms err (1-D) | 0 | 0.39025 | +0.39 | 0.04 | info |  |
| t2_rao80_rc1 | axis u/a0 max |err| (1-D) | 0 | 0.15297 | +0.153 | 0.01 | info |  |
| t2_rao80_rc1 | axis u/a0 rms err (1-D) | 0 | 0.079769 | +0.0798 | 0.01 | info |  |
| t2_rao80_rc1 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.11026 | +0.11 | 0.01 | info |  |
| t2_rao80_rc1 | wall Mach rms err | 0 | 0.14266 | +0.143 | 0.03 | info | rockmoc wall M |
| t2_rao80_rc1 | throat-plane axis M (Kliegel-Levine) | 0.84739 | 0.85677 | +1.11 % | 5.0 % | PASS |  |
| t2_rao80_rc1 | throat-plane wall M (Kliegel-Levine) | 1.183 | 1.1895 | +0.55 % | 8.0 % | PASS |  |
| t2_rao80_rc2 | mass imbalance in/out (mean last half) | 0 | 0.00012509 | +0.000125 | 0.002 | PASS | steadiness |
| t2_rao80_rc2 | outlet mdot std/mean (last half) | 0 | 0.0029157 | +0.00292 | 0.01 | info |  |
| t2_rao80_rc2 | Isp_vac [s] | 272.85 | 272.75 | -0.04 % | 1.0 % | PASS |  |
| t2_rao80_rc2 | discharge coefficient Cd | 0.99644 | 0.99618 | -0.03 % | 0.5 % | PASS | rockmoc transonic series |
| t2_rao80_rc2 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.20287 | +0.203 | 0.02 | info |  |
| t2_rao80_rc2 | axis p/p0 max |err| (1-D) | 0 | 0.87342 | +0.873 | 0.06 | info |  |
| t2_rao80_rc2 | axis p/p0 rms err (1-D) | 0 | 0.51233 | +0.512 | 0.05 | info |  |
| t2_rao80_rc2 | axis T/T0 max |err| (1-D) | 0 | 0.11988 | +0.12 | 0.01 | info |  |
| t2_rao80_rc2 | axis T/T0 rms err (1-D) | 0 | 0.076337 | +0.0763 | 0.01 | info |  |
| t2_rao80_rc2 | axis rho/rho0 max |err| (1-D) | 0 | 0.67275 | +0.673 | 0.05 | info |  |
| t2_rao80_rc2 | axis rho/rho0 rms err (1-D) | 0 | 0.40106 | +0.401 | 0.04 | info |  |
| t2_rao80_rc2 | axis u/a0 max |err| (1-D) | 0 | 0.16285 | +0.163 | 0.01 | info |  |
| t2_rao80_rc2 | axis u/a0 rms err (1-D) | 0 | 0.082791 | +0.0828 | 0.01 | info |  |
| t2_rao80_rc2 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.11364 | +0.114 | 0.01 | info |  |
| t2_rao80_rc2 | wall Mach rms err | 0 | 0.13787 | +0.138 | 0.03 | info | rockmoc wall M |
| t2_rao80_rc2 | throat-plane axis M (Kliegel-Levine) | 0.90336 | 0.90563 | +0.25 % | 5.0 % | PASS |  |
| t2_rao80_rc2 | throat-plane wall M (Kliegel-Levine) | 1.1064 | 1.1031 | -0.30 % | 8.0 % | PASS |  |
| t2_tic80_full | mass imbalance in/out (mean last half) | 0 | 5.4923e-05 | +5.49e-05 | 0.002 | PASS | steadiness |
| t2_tic80_full | outlet mdot std/mean (last half) | 0 | 0.002999 | +0.003 | 0.01 | info |  |
| t2_tic80_full | Isp_vac [s] | 278.03 | 278.07 | +0.01 % | 1.0 % | PASS |  |
| t2_tic80_full | discharge coefficient Cd | 0.99445 | 0.9942 | -0.03 % | 0.5 % | PASS | rockmoc transonic series |
| t2_tic80_full | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.015661 | +0.0157 | 0.02 | PASS |  |
| t2_tic80_full | axis p/p0 max |err| (MOC net) | 0 | 0.099662 | +0.0997 | 0.06 | info |  |
| t2_tic80_full | axis p/p0 rms err (MOC net) | 0 | 0.031773 | +0.0318 | 0.05 | PASS |  |
| t2_tic80_full | axis T/T0 max |err| (MOC net) | 0 | 0.017826 | +0.0178 | 0.01 | info |  |
| t2_tic80_full | axis T/T0 rms err (MOC net) | 0 | 0.0057614 | +0.00576 | 0.01 | PASS |  |
| t2_tic80_full | axis rho/rho0 max |err| (MOC net) | 0 | 0.080165 | +0.0802 | 0.05 | info |  |
| t2_tic80_full | axis rho/rho0 rms err (MOC net) | 0 | 0.025749 | +0.0257 | 0.04 | PASS |  |
| t2_tic80_full | axis u/a0 max |err| (MOC net) | 0 | 0.0074445 | +0.00744 | 0.01 | info |  |
| t2_tic80_full | axis u/a0 rms err (MOC net) | 0 | 0.0044665 | +0.00447 | 0.01 | PASS |  |
| t2_tic80_full | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0070063 | +0.00701 | 0.01 | PASS |  |
| t2_tic80_full | wall Mach rms err | 0 | 0.0070592 | +0.00706 | 0.03 | PASS | rockmoc wall M |
| t2_tic80_full | MOC field Mach rms err (3832 pts, x>0.5Rt) | 0 | 0.0047777 | +0.00478 | 0.01 | PASS |  |
| t2_tic80_full | MOC field flow-angle rms err [deg] | 0 | 0.22562 | +0.226 | 0.5 | PASS |  |
| t2_tic80_full | MOC field Mach max |err| | 0 | 0.016037 | +0.016 | 0.05 | info |  |
| t2_tic80_full | MOC field Mach median |err| | 0 | 0.0042773 | +0.00428 | 0.01 | info | 99 % of net inside CFD cell hull |
| t2_tic80_full | throat-plane axis M (Kliegel-Levine) | 0.88187 | 0.882 | +0.01 % | 5.0 % | PASS |  |
| t2_tic80_full | throat-plane wall M (Kliegel-Levine) | 1.1347 | 1.1306 | -0.36 % | 8.0 % | PASS |  |

## T3

Real gas: LOX/RP-1 O/F 2.6 at 5 MPa, composition frozen at the throat (RocketCEA). OpenFOAM uses a JANAF cp(T) fitted to the frozen CEA expansion, so the CFD gas equals rockmoc's frozen table.

| case | quantity | rockmoc / ref | CFD | error | tol | status | note |
|---|---|---|---|---|---|---|---|
| t3_equil | mass imbalance in/out (mean last half) | 0 | 3.816e-06 | +3.82e-06 | 0.002 | info | steadiness |
| t3_equil | outlet mdot std/mean (last half) | 0 | 0.00042021 | +0.00042 | 0.01 | info |  |
| t3_equil | Isp_vac [s] | 322.71 | 310.09 | -3.91 % | 0.5 % | info | equilibrium-designed wall in frozen CFD (bound, not a match) |
| t3_equil | exit Mach (area mean) | 3 | 3.2376 | +7.92 % | 1.0 % | info |  |
| t3_equil | exit Mach nonuniformity (std) | 0 | 0.015577 | +0.0156 | 0.03 | info |  |
| t3_equil | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.14099 | +0.141 | 0.02 | info |  |
| t3_equil | axis p/p0 max |err| (MOC net) | 0 | 0.52729 | +0.527 | 0.06 | info |  |
| t3_equil | axis p/p0 rms err (MOC net) | 0 | 0.37959 | +0.38 | 0.05 | info |  |
| t3_equil | axis T/T0 max |err| (MOC net) | 0 | 0.13198 | +0.132 | 0.01 | info |  |
| t3_equil | axis T/T0 rms err (MOC net) | 0 | 0.089192 | +0.0892 | 0.01 | info |  |
| t3_equil | axis rho/rho0 max |err| (MOC net) | 0 | 0.4553 | +0.455 | 0.05 | info |  |
| t3_equil | axis rho/rho0 rms err (MOC net) | 0 | 0.32373 | +0.324 | 0.04 | info |  |
| t3_equil | axis u/a0 max |err| (MOC net) | 0 | 0.069174 | +0.0692 | 0.01 | info |  |
| t3_equil | axis u/a0 rms err (MOC net) | 0 | 0.045139 | +0.0451 | 0.01 | info |  |
| t3_equil | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.093619 | +0.0936 | 0.01 | info |  |
| t3_equil | wall Mach rms err | 0 | 0.042111 | +0.0421 | 0.03 | info | rockmoc wall M |
| t3_equil | MOC field Mach rms err (2439 pts, x>0.5Rt) | 0 | 0.058865 | +0.0589 | 0.01 | info |  |
| t3_equil | MOC field flow-angle rms err [deg] | 0 | 0.57235 | +0.572 | 0.5 | info |  |
| t3_equil | MOC field Mach max |err| | 0 | 0.11038 | +0.11 | 0.05 | info |  |
| t3_equil | MOC field Mach median |err| | 0 | 0.05374 | +0.0537 | 0.01 | info | 97 % of net inside CFD cell hull |
| t3_frozen | mass imbalance in/out (mean last half) | 0 | 1.9007e-06 | +1.9e-06 | 0.002 | PASS | steadiness |
| t3_frozen | outlet mdot std/mean (last half) | 0 | 0.00022177 | +0.000222 | 0.01 | info |  |
| t3_frozen | Isp_vac [s] | 302.68 | 302.61 | -0.03 % | 0.5 % | PASS |  |
| t3_frozen | exit Mach (area mean) | 3 | 2.9979 | -0.07 % | 1.0 % | PASS |  |
| t3_frozen | exit Mach nonuniformity (std) | 0 | 0.0031497 | +0.00315 | 0.03 | PASS |  |
| t3_frozen | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.018716 | +0.0187 | 0.02 | info |  |
| t3_frozen | axis p/p0 max |err| (MOC net) | 0 | 0.11047 | +0.11 | 0.06 | info |  |
| t3_frozen | axis p/p0 rms err (MOC net) | 0 | 0.025169 | +0.0252 | 0.05 | PASS |  |
| t3_frozen | axis T/T0 max |err| (MOC net) | 0 | 0.020955 | +0.021 | 0.01 | info |  |
| t3_frozen | axis T/T0 rms err (MOC net) | 0 | 0.0045858 | +0.00459 | 0.01 | PASS |  |
| t3_frozen | axis rho/rho0 max |err| (MOC net) | 0 | 0.087971 | +0.088 | 0.05 | info |  |
| t3_frozen | axis rho/rho0 rms err (MOC net) | 0 | 0.020506 | +0.0205 | 0.04 | PASS |  |
| t3_frozen | axis u/a0 max |err| (MOC net) | 0 | 0.015805 | +0.0158 | 0.01 | info |  |
| t3_frozen | axis u/a0 rms err (MOC net) | 0 | 0.005557 | +0.00556 | 0.01 | PASS |  |
| t3_frozen | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0065728 | +0.00657 | 0.01 | PASS |  |
| t3_frozen | wall Mach rms err | 0 | 0.0045211 | +0.00452 | 0.03 | PASS | rockmoc wall M |
| t3_frozen | MOC field Mach rms err (2471 pts, x>0.5Rt) | 0 | 0.0044282 | +0.00443 | 0.01 | PASS |  |
| t3_frozen | MOC field flow-angle rms err [deg] | 0 | 0.21396 | +0.214 | 0.5 | PASS |  |
| t3_frozen | MOC field Mach max |err| | 0 | 0.018043 | +0.018 | 0.05 | info |  |
| t3_frozen | MOC field Mach median |err| | 0 | 0.0019663 | +0.00197 | 0.01 | info | 97 % of net inside CFD cell hull |
| t3_perfect_contour | mass imbalance in/out (mean last half) | 0 | 3.1259e-06 | +3.13e-06 | 0.002 | info | steadiness |
| t3_perfect_contour | outlet mdot std/mean (last half) | 0 | 0.00026734 | +0.000267 | 0.01 | info |  |
| t3_perfect_contour | Isp_vac [s] | 297.14 | 303.02 | +1.98 % | 0.5 % | info |  |
| t3_perfect_contour | exit Mach (area mean) | 3 | 3.01 | +0.33 % | 1.0 % | info |  |
| t3_perfect_contour | exit Mach nonuniformity (std) | 0 | 0.0031444 | +0.00314 | 0.03 | info |  |
| t3_perfect_contour | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.028488 | +0.0285 | 0.02 | info |  |
| t3_perfect_contour | axis p/p0 max |err| (MOC net) | 0 | 0.12042 | +0.12 | 0.06 | info |  |
| t3_perfect_contour | axis p/p0 rms err (MOC net) | 0 | 0.037034 | +0.037 | 0.05 | info |  |
| t3_perfect_contour | axis T/T0 max |err| (MOC net) | 0 | 0.022862 | +0.0229 | 0.01 | info |  |
| t3_perfect_contour | axis T/T0 rms err (MOC net) | 0 | 0.0065564 | +0.00656 | 0.01 | info |  |
| t3_perfect_contour | axis rho/rho0 max |err| (MOC net) | 0 | 0.09965 | +0.0996 | 0.05 | info |  |
| t3_perfect_contour | axis rho/rho0 rms err (MOC net) | 0 | 0.03062 | +0.0306 | 0.04 | info |  |
| t3_perfect_contour | axis u/a0 max |err| (MOC net) | 0 | 0.023313 | +0.0233 | 0.01 | info |  |
| t3_perfect_contour | axis u/a0 rms err (MOC net) | 0 | 0.007144 | +0.00714 | 0.01 | info |  |
| t3_perfect_contour | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0092442 | +0.00924 | 0.01 | info |  |
| t3_perfect_contour | wall Mach rms err | 0 | 0.00373 | +0.00373 | 0.03 | info | rockmoc wall M |
| t3_perfect_contour | MOC field Mach rms err (2471 pts, x>0.5Rt) | 0 | 0.0039519 | +0.00395 | 0.01 | info |  |
| t3_perfect_contour | MOC field flow-angle rms err [deg] | 0 | 0.19205 | +0.192 | 0.5 | info |  |
| t3_perfect_contour | MOC field Mach max |err| | 0 | 0.013907 | +0.0139 | 0.05 | info |  |
| t3_perfect_contour | MOC field Mach median |err| | 0 | 0.0027732 | +0.00277 | 0.01 | info | 97 % of net inside CFD cell hull |

## T4

Viscous (k-omega SST, Spalding wall function, Sutherland viscosity): boundary-layer thicknesses, friction loss, BL-corrected contour, and sea-level flow separation with an external plume domain.

| case | quantity | rockmoc / ref | CFD | error | tol | status | note |
|---|---|---|---|---|---|---|---|
| t4_d5377_adiabatic | mass imbalance in/out (mean last half) | 0 | 0.00040951 | +0.00041 | 0.002 | PASS | steadiness |
| t4_d5377_adiabatic | outlet mdot std/mean (last half) | 0 | 0.01129 | +0.0113 | 0.01 | info |  |
| t4_d5377_adiabatic | discharge coefficient Cd | 0.99621 | 0.99284 | -0.34 % | 0.5 % | PASS | rockmoc transonic series |
| t4_d5377_adiabatic | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.15781 | +0.158 | 0.02 | info |  |
| t4_d5377_adiabatic | axis p/p0 max |err| (1-D) | 0 | 0.45623 | +0.456 | 0.06 | info |  |
| t4_d5377_adiabatic | axis p/p0 rms err (1-D) | 0 | 0.24996 | +0.25 | 0.05 | info |  |
| t4_d5377_adiabatic | axis T/T0 max |err| (1-D) | 0 | 0.12708 | +0.127 | 0.01 | info |  |
| t4_d5377_adiabatic | axis T/T0 rms err (1-D) | 0 | 0.069455 | +0.0695 | 0.01 | info |  |
| t4_d5377_adiabatic | axis rho/rho0 max |err| (1-D) | 0 | 0.30755 | +0.308 | 0.05 | info |  |
| t4_d5377_adiabatic | axis rho/rho0 rms err (1-D) | 0 | 0.17362 | +0.174 | 0.04 | info |  |
| t4_d5377_adiabatic | axis u/a0 max |err| (1-D) | 0 | 0.11641 | +0.116 | 0.01 | info |  |
| t4_d5377_adiabatic | axis u/a0 rms err (1-D) | 0 | 0.02893 | +0.0289 | 0.01 | info |  |
| t4_d5377_adiabatic | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.058687 | +0.0587 | 0.01 | info |  |
| t4_d5377_adiabatic | wall p/p0 vs TN D-5377 taps (rms log err) | 0 | 0.04656 | +0.0466 | 0.1 | PASS | 20 taps |
| t4_d5377_adiabatic | momentum thickness theta (mean ratio downstream) | 1 | 0.86839 | -13.16 % | 35.0 % | PASS |  |
| t4_d5377_adiabatic | displacement thickness delta* (mean ratio downstream) | 1 | 1.024 | +2.40 % | 35.0 % | info |  |
| t4_d5377_adiabatic | theta at x/d*=0.818 vs experiment | 5.6e-05 | 5.5624e-05 | -0.67 % | 35.0 % | PASS | TN D-5377 survey |
| t4_d5377_adiabatic | delta* at x/d*=0.818 vs experiment | 9.4e-05 | 9.3544e-05 | -0.48 % | 50.0 % | info | TN D-5377 survey |
| t4_d5377_adiabatic | theta at x/d*=0.818: rockmoc vs experiment | 5.6e-05 | 5.1092e-05 | -8.76 % | 35.0 % | info | library vs data (context) |
| t4_d5377_adiabatic | theta at x/d*=3.665 vs experiment | 0.000135 | 0.00013797 | +2.20 % | 35.0 % | PASS | TN D-5377 survey |
| t4_d5377_adiabatic | delta* at x/d*=3.665 vs experiment | 0.000635 | 0.00072744 | +14.56 % | 50.0 % | PASS | TN D-5377 survey |
| t4_d5377_adiabatic | theta at x/d*=3.665: rockmoc vs experiment | 0.000135 | 0.00016167 | +19.76 % | 35.0 % | info | library vs data (context) |
| t4_d5377_adiabatic | theta at x/d*=6.381 vs experiment | 0.0002395 | 0.00021807 | -8.95 % | 35.0 % | PASS | TN D-5377 survey |
| t4_d5377_adiabatic | delta* at x/d*=6.381 vs experiment | 0.001485 | 0.0017972 | +21.02 % | 50.0 % | PASS | TN D-5377 survey |
| t4_d5377_adiabatic | theta at x/d*=6.381: rockmoc vs experiment | 0.0002395 | 0.00023765 | -0.77 % | 35.0 % | info | library vs data (context) |
| t4_d5377_cooled | mass imbalance in/out (mean last half) | 0 | 0.0042554 | +0.00426 | 0.002 | FAIL | steadiness |
| t4_d5377_cooled | outlet mdot std/mean (last half) | 0 | 0.011326 | +0.0113 | 0.01 | info |  |
| t4_d5377_cooled | discharge coefficient Cd | 0.99621 | 0.99301 | -0.32 % | 0.5 % | PASS | rockmoc transonic series |
| t4_d5377_cooled | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.15779 | +0.158 | 0.02 | info |  |
| t4_d5377_cooled | axis p/p0 max |err| (1-D) | 0 | 0.45586 | +0.456 | 0.06 | info |  |
| t4_d5377_cooled | axis p/p0 rms err (1-D) | 0 | 0.2501 | +0.25 | 0.05 | info |  |
| t4_d5377_cooled | axis T/T0 max |err| (1-D) | 0 | 0.12741 | +0.127 | 0.01 | info |  |
| t4_d5377_cooled | axis T/T0 rms err (1-D) | 0 | 0.069509 | +0.0695 | 0.01 | info |  |
| t4_d5377_cooled | axis rho/rho0 max |err| (1-D) | 0 | 0.30731 | +0.307 | 0.05 | info |  |
| t4_d5377_cooled | axis rho/rho0 rms err (1-D) | 0 | 0.17374 | +0.174 | 0.04 | info |  |
| t4_d5377_cooled | axis u/a0 max |err| (1-D) | 0 | 0.11642 | +0.116 | 0.01 | info |  |
| t4_d5377_cooled | axis u/a0 rms err (1-D) | 0 | 0.028891 | +0.0289 | 0.01 | info |  |
| t4_d5377_cooled | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.058652 | +0.0587 | 0.01 | info |  |
| t4_d5377_cooled | wall p/p0 vs TN D-5377 taps (rms log err) | 0 | 0.04669 | +0.0467 | 0.1 | PASS | 20 taps |
| t4_d5377_cooled | momentum thickness theta (mean ratio downstream) | 1 | 0.55264 | -44.74 % | 35.0 % | FAIL |  |
| t4_d5377_cooled | displacement thickness delta* (mean ratio downstream) | 1 | 1.4594 | +45.94 % | 35.0 % | info |  |
| t4_d5377_cooled | theta at x/d*=0.818 vs experiment | 8e-05 | 5.6295e-05 | -29.63 % | 35.0 % | PASS | TN D-5377 survey |
| t4_d5377_cooled | delta* at x/d*=0.818 vs experiment | 4.45e-05 | 9.0036e-05 | +102.33 % | 50.0 % | info | TN D-5377 survey |
| t4_d5377_cooled | theta at x/d*=0.818: rockmoc vs experiment | 8e-05 | 0.00010042 | +25.53 % | 35.0 % | info | library vs data (context) |
| t4_d5377_cooled | theta at x/d*=3.665 vs experiment | 0.0002325 | 0.00014103 | -39.34 % | 35.0 % | FAIL | TN D-5377 survey |
| t4_d5377_cooled | delta* at x/d*=3.665 vs experiment | 0.000545 | 0.00071792 | +31.73 % | 50.0 % | PASS | TN D-5377 survey |
| t4_d5377_cooled | theta at x/d*=3.665: rockmoc vs experiment | 0.0002325 | 0.00026712 | +14.89 % | 35.0 % | info | library vs data (context) |
| t4_d5377_cooled | theta at x/d*=6.381 vs experiment | 0.000345 | 0.00022578 | -34.56 % | 35.0 % | PASS | TN D-5377 survey |
| t4_d5377_cooled | delta* at x/d*=6.381 vs experiment | 0.00155 | 0.0018065 | +16.55 % | 50.0 % | PASS | TN D-5377 survey |
| t4_d5377_cooled | theta at x/d*=6.381: rockmoc vs experiment | 0.000345 | 0.00036258 | +5.10 % | 35.0 % | info | library vs data (context) |
| t4_mln_inviscid_wall_visc | mass imbalance in/out (mean last half) | 0 | 0.00013267 | +0.000133 | 0.002 | PASS | steadiness |
| t4_mln_inviscid_wall_visc | outlet mdot std/mean (last half) | 0 | 0.00032148 | +0.000321 | 0.01 | info |  |
| t4_mln_inviscid_wall_visc | Isp_vac [s] | 275.17 | 275.55 | +0.14 % | 1.5 % | PASS |  |
| t4_mln_inviscid_wall_visc | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.025331 | +0.0253 | 0.02 | info |  |
| t4_mln_inviscid_wall_visc | axis p/p0 max |err| (MOC net) | 0 | 0.16005 | +0.16 | 0.06 | info |  |
| t4_mln_inviscid_wall_visc | axis p/p0 rms err (MOC net) | 0 | 0.047073 | +0.0471 | 0.05 | info |  |
| t4_mln_inviscid_wall_visc | axis T/T0 max |err| (MOC net) | 0 | 0.027381 | +0.0274 | 0.01 | info |  |
| t4_mln_inviscid_wall_visc | axis T/T0 rms err (MOC net) | 0 | 0.0085554 | +0.00856 | 0.01 | info |  |
| t4_mln_inviscid_wall_visc | axis rho/rho0 max |err| (MOC net) | 0 | 0.12913 | +0.129 | 0.05 | info |  |
| t4_mln_inviscid_wall_visc | axis rho/rho0 rms err (MOC net) | 0 | 0.038056 | +0.0381 | 0.04 | info |  |
| t4_mln_inviscid_wall_visc | axis u/a0 max |err| (MOC net) | 0 | 0.012077 | +0.0121 | 0.01 | info |  |
| t4_mln_inviscid_wall_visc | axis u/a0 rms err (MOC net) | 0 | 0.0036897 | +0.00369 | 0.01 | info |  |
| t4_mln_inviscid_wall_visc | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0078169 | +0.00782 | 0.01 | info |  |
| t4_mln_inviscid_wall_visc | wall Mach rms err | 0 | 1 | +1 | 0.03 | info | rockmoc wall M |
| t4_mln_inviscid_wall_visc | MOC field Mach rms err (14954 pts, x>0.5Rt) | 0 | 0.063178 | +0.0632 | 0.01 | info |  |
| t4_mln_inviscid_wall_visc | MOC field flow-angle rms err [deg] | 0 | 0.19078 | +0.191 | 0.5 | info |  |
| t4_mln_inviscid_wall_visc | MOC field Mach max |err| | 0 | 0.98797 | +0.988 | 0.05 | info |  |
| t4_mln_inviscid_wall_visc | MOC field Mach median |err| | 0 | 0.0057258 | +0.00573 | 0.01 | info | 98 % of net inside CFD cell hull |
| t4_prod_bl | mass imbalance in/out (mean last half) | 0 | 0.0001432 | +0.000143 | 0.002 | PASS | steadiness |
| t4_prod_bl | outlet mdot std/mean (last half) | 0 | 0.0003439 | +0.000344 | 0.01 | info |  |
| t4_prod_bl | Isp_vac [s] | 276.09 | 276.45 | +0.13 % | 1.5 % | PASS |  |
| t4_prod_bl | exit Mach core r<0.85re (BL-corrected wall) | 3 | 2.996 | -0.13 % | 1.5 % | PASS | BL correction recovers design Me in the inviscid core |
| t4_prod_bl | axis Mach max |err| x>0.5Rt (MOC net) | 0 | 0.024774 | +0.0248 | 0.02 | info |  |
| t4_prod_bl | axis p/p0 max |err| (MOC net) | 0 | 0.15349 | +0.153 | 0.06 | info |  |
| t4_prod_bl | axis p/p0 rms err (MOC net) | 0 | 0.026581 | +0.0266 | 0.05 | info |  |
| t4_prod_bl | axis T/T0 max |err| (MOC net) | 0 | 0.026309 | +0.0263 | 0.01 | info |  |
| t4_prod_bl | axis T/T0 rms err (MOC net) | 0 | 0.0047211 | +0.00472 | 0.01 | info |  |
| t4_prod_bl | axis rho/rho0 max |err| (MOC net) | 0 | 0.12392 | +0.124 | 0.05 | info |  |
| t4_prod_bl | axis rho/rho0 rms err (MOC net) | 0 | 0.021534 | +0.0215 | 0.04 | info |  |
| t4_prod_bl | axis u/a0 max |err| (MOC net) | 0 | 0.012028 | +0.012 | 0.01 | info |  |
| t4_prod_bl | axis u/a0 rms err (MOC net) | 0 | 0.0024251 | +0.00243 | 0.01 | info |  |
| t4_prod_bl | axis Mach rms err x>0.5Rt (MOC net) | 0 | 0.0045364 | +0.00454 | 0.01 | info |  |
| t4_prod_bl | wall Mach rms err | 0 | 1 | +1 | 0.03 | info | rockmoc wall M |
| t4_prod_bl | MOC field Mach rms err (14987 pts, x>0.5Rt) | 0 | 0.034079 | +0.0341 | 0.01 | info |  |
| t4_prod_bl | MOC field flow-angle rms err [deg] | 0 | 0.17337 | +0.173 | 0.5 | info |  |
| t4_prod_bl | MOC field Mach max |err| | 0 | 0.29412 | +0.294 | 0.05 | info |  |
| t4_prod_bl | MOC field Mach median |err| | 0 | 0.0027677 | +0.00277 | 0.01 | info | 98 % of net inside CFD cell hull |
| t4_prod_bl | momentum thickness theta (mean ratio downstream) | 1 | 0.89695 | -10.31 % | 35.0 % | PASS |  |
| t4_prod_bl | displacement thickness delta* (mean ratio downstream) | 1 | 0.9055 | -9.45 % | 35.0 % | info |  |
| t4_sep_cone15_pc1 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.24161 | +0.242 | 0.02 | info |  |
| t4_sep_cone15_pc1 | axis p/p0 max |err| (1-D) | 0 | 0.73014 | +0.73 | 0.06 | info |  |
| t4_sep_cone15_pc1 | axis p/p0 rms err (1-D) | 0 | 0.37969 | +0.38 | 0.05 | info |  |
| t4_sep_cone15_pc1 | axis T/T0 max |err| (1-D) | 0 | 0.10699 | +0.107 | 0.01 | info |  |
| t4_sep_cone15_pc1 | axis T/T0 rms err (1-D) | 0 | 0.066215 | +0.0662 | 0.01 | info |  |
| t4_sep_cone15_pc1 | axis rho/rho0 max |err| (1-D) | 0 | 0.56804 | +0.568 | 0.05 | info |  |
| t4_sep_cone15_pc1 | axis rho/rho0 rms err (1-D) | 0 | 0.3071 | +0.307 | 0.04 | info |  |
| t4_sep_cone15_pc1 | axis u/a0 max |err| (1-D) | 0 | 0.20337 | +0.203 | 0.01 | info |  |
| t4_sep_cone15_pc1 | axis u/a0 rms err (1-D) | 0 | 0.063347 | +0.0633 | 0.01 | info |  |
| t4_sep_cone15_pc1 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.094187 | +0.0942 | 0.01 | info |  |
| t4_sep_cone15_pc1 | wall Mach rms err | 0 | 1 | +1 | 0.03 | info | rockmoc wall M |
| t4_sep_cone15_pc1 | separation area ratio eps_sep (Schmucker) | 4.0009 | 3.8971 | -2.59 % | 25.0 % | PASS | CFD separated |
| t4_sep_cone15_pc1 | Cf at sea level (rockmoc: Schmucker on MOC wall p, Kalt-Badal) | 1.1345 | 1.1302 | -0.38 % | 5.0 % | PASS | attached-flow theory 1.001 |
| t4_sep_cone15_pc1 | Cf at sea level vs attached-flow theory | 1.0012 | 1.1302 | +12.89 % | 5.0 % | info |  |
| t4_sep_rao80_pc1 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.21023 | +0.21 | 0.02 | info |  |
| t4_sep_rao80_pc1 | axis p/p0 max |err| (1-D) | 0 | 0.91162 | +0.912 | 0.06 | info |  |
| t4_sep_rao80_pc1 | axis p/p0 rms err (1-D) | 0 | 0.53266 | +0.533 | 0.05 | info |  |
| t4_sep_rao80_pc1 | axis T/T0 max |err| (1-D) | 0 | 0.12337 | +0.123 | 0.01 | info |  |
| t4_sep_rao80_pc1 | axis T/T0 rms err (1-D) | 0 | 0.078243 | +0.0782 | 0.01 | info |  |
| t4_sep_rao80_pc1 | axis rho/rho0 max |err| (1-D) | 0 | 0.70169 | +0.702 | 0.05 | info |  |
| t4_sep_rao80_pc1 | axis rho/rho0 rms err (1-D) | 0 | 0.4167 | +0.417 | 0.04 | info |  |
| t4_sep_rao80_pc1 | axis u/a0 max |err| (1-D) | 0 | 0.1744 | +0.174 | 0.01 | info |  |
| t4_sep_rao80_pc1 | axis u/a0 rms err (1-D) | 0 | 0.08628 | +0.0863 | 0.01 | info |  |
| t4_sep_rao80_pc1 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.11756 | +0.118 | 0.01 | info |  |
| t4_sep_rao80_pc1 | wall Mach rms err | 0 | 1 | +1 | 0.03 | info | rockmoc wall M |
| t4_sep_rao80_pc1 | separation area ratio eps_sep (Schmucker) | 6.3395 | 5.8731 | -7.36 % | 25.0 % | PASS | CFD separated |
| t4_sep_rao80_pc1 | Cf at sea level (rockmoc: Schmucker on MOC wall p, Kalt-Badal) | 0.99546 | 0.99716 | +0.17 % | 5.0 % | PASS | attached-flow theory 0.995 |
| t4_sep_rao80_pc1 | Cf at sea level vs attached-flow theory | 0.99546 | 0.99716 | +0.17 % | 5.0 % | info |  |
| t4_sep_rao80_pc1.5 | axis Mach max |err| x>0.5Rt (1-D) | 0 | 0.21015 | +0.21 | 0.02 | info |  |
| t4_sep_rao80_pc1.5 | axis p/p0 max |err| (1-D) | 0 | 0.90996 | +0.91 | 0.06 | info |  |
| t4_sep_rao80_pc1.5 | axis p/p0 rms err (1-D) | 0 | 0.53202 | +0.532 | 0.05 | info |  |
| t4_sep_rao80_pc1.5 | axis T/T0 max |err| (1-D) | 0 | 0.12319 | +0.123 | 0.01 | info |  |
| t4_sep_rao80_pc1.5 | axis T/T0 rms err (1-D) | 0 | 0.078176 | +0.0782 | 0.01 | info |  |
| t4_sep_rao80_pc1.5 | axis rho/rho0 max |err| (1-D) | 0 | 0.70048 | +0.7 | 0.05 | info |  |
| t4_sep_rao80_pc1.5 | axis rho/rho0 rms err (1-D) | 0 | 0.41624 | +0.416 | 0.04 | info |  |
| t4_sep_rao80_pc1.5 | axis u/a0 max |err| (1-D) | 0 | 0.17463 | +0.175 | 0.01 | info |  |
| t4_sep_rao80_pc1.5 | axis u/a0 rms err (1-D) | 0 | 0.086288 | +0.0863 | 0.01 | info |  |
| t4_sep_rao80_pc1.5 | axis Mach rms err x>0.5Rt (1-D) | 0 | 0.11754 | +0.118 | 0.01 | info |  |
| t4_sep_rao80_pc1.5 | wall Mach rms err | 0 | 1 | +1 | 0.03 | info | rockmoc wall M |
| t4_sep_rao80_pc1.5 | separation area ratio eps_sep (Schmucker) | 6.3395 | 6.3395 | +0.00 % | 25.0 % | PASS | CFD: attached to lip |
| t4_sep_rao80_pc1.5 | Cf at sea level (rockmoc: Schmucker on MOC wall p, Kalt-Badal) | 1.2096 | 1.2016 | -0.66 % | 5.0 % | PASS | attached-flow theory 1.210 |
| t4_sep_rao80_pc1.5 | Cf at sea level vs attached-flow theory | 1.2096 | 1.2016 | -0.66 % | 5.0 % | info |  |

## Figures

![t1_cone_15_coarse](figures/t1_cone_15_coarse.png)
![t1_cone_15_fine](figures/t1_cone_15_fine.png)
![t1_mln_M3_coarse](figures/t1_mln_M3_coarse.png)
![t1_mln_M3_fine](figures/t1_mln_M3_fine.png)
![t1_rao_80_coarse](figures/t1_rao_80_coarse.png)
![t1_rao_80_fine](figures/t1_rao_80_fine.png)
![t1_cone_10](figures/t1_cone_10.png)
![t1_cone_15](figures/t1_cone_15.png)
![t1_ideal_M3](figures/t1_ideal_M3.png)
![t1_mln_M2](figures/t1_mln_M2.png)
![t1_mln_M3](figures/t1_mln_M3.png)
![t1_mln_M4](figures/t1_mln_M4.png)
![t1_mln_M5](figures/t1_mln_M5.png)
![t1_mln_g1.15](figures/t1_mln_g1.15.png)
![t1_mln_g1.4](figures/t1_mln_g1.4.png)
![t1_mln_n10](figures/t1_mln_n10.png)
![t1_mln_n20](figures/t1_mln_n20.png)
![t1_mln_n80](figures/t1_mln_n80.png)
![t1_planar_M2.4](figures/t1_planar_M2.4.png)
![t1_prod_mln](figures/t1_prod_mln.png)
![t1_rao_100](figures/t1_rao_100.png)
![t1_rao_60](figures/t1_rao_60.png)
![t1_rao_80](figures/t1_rao_80.png)
![t1_raoctl_80](figures/t1_raoctl_80.png)
![t1_raotoc_80](figures/t1_raotoc_80.png)
![t1_tic_60](figures/t1_tic_60.png)
![t1_tic_80](figures/t1_tic_80.png)
![t2_cuffel](figures/t2_cuffel.png)
![t2_d5377_inv](figures/t2_d5377_inv.png)
![t2_ideal_full](figures/t2_ideal_full.png)
![t2_mln_full](figures/t2_mln_full.png)
![t2_rao80_rc0.625](figures/t2_rao80_rc0.625.png)
![t2_rao80_rc1](figures/t2_rao80_rc1.png)
![t2_rao80_rc2](figures/t2_rao80_rc2.png)
![t2_tic80_full](figures/t2_tic80_full.png)
![t3_equil](figures/t3_equil.png)
![t3_frozen](figures/t3_frozen.png)
![t3_perfect_contour](figures/t3_perfect_contour.png)
![t4_d5377_adiabatic](figures/t4_d5377_adiabatic.png)
![t4_d5377_cooled](figures/t4_d5377_cooled.png)
![t4_mln_inviscid_wall_visc](figures/t4_mln_inviscid_wall_visc.png)
![t4_prod_bl](figures/t4_prod_bl.png)
![t4_sep_cone15_pc1](figures/t4_sep_cone15_pc1.png)
![t4_sep_rao80_pc1](figures/t4_sep_rao80_pc1.png)
![t4_sep_rao80_pc1.5](figures/t4_sep_rao80_pc1.5.png)