"""Whole thrust-chamber geometry: propellant -> throat -> chamber -> bell -> BL wall -> CAD file.

Run: py -3.12 examples/full_engine_geometry.py   (writes full_engine_wall.csv in the cwd)
"""

import numpy as np

from rockmoc import design_engine

# 1. Requirements
F, pc, pa = 50e3, 7e6, 101_325.0  # thrust [N], chamber pressure [Pa], ambient [Pa] (sea level)
eps = 12.0  # exit area ratio

# 2-3. CEA shifting-equilibrium table (RocketCEA) -> throat from thrust, chamber from L*,
#      Rao 80 % bell, wall friction, energy-integral heat flux, Isp uncertainty budget.
#      chemistry="kinetic" adds Cantera finite-rate losses (built in for O2/H2 and O2/CH4).
e = design_engine(F, pc, propellants=("LOX", "RP-1", 2.3), chemistry="equilibrium", kind="rao",
                  pa=pa, area_ratio=eps, L_star=1.1, contraction=3.0, Tw=800.0,
                  coolant_mdot=4.0, coolant_cp=2100.0, uncertainty=True)
des, perf, ch, u = e["design"], e["performance"], e["chamber"], e["isp_uncertainty"]
Rt = e["throat_radius"]
print(f"Tc {e['Tc']:.0f} K  Rt {Rt * 1e3:.1f} mm  Re {des.contour.r[-1] * 1e3:.1f} mm  "
      f"nozzle L {des.contour.length * 1e3:.0f} mm")
print(f"Isp sl {perf['Isp_amb_s']:.1f} s  vac {perf['Isp_vac_s']:.1f} +/- {u['total_s']:.1f} s "
      f"(chem {u['chemistry_s']:.1f}, friction {u['friction_s']:.1f}, discr {u['discretisation_s']:.2f})")
print(f"thrust {perf['thrust_amb_N'] / 1e3:.1f} kN  mdot {perf['mdot_kg_s']:.2f} kg/s  "
      f"q_max {e['q_max_W_m2'] / 1e6:.1f} MW/m2  separation: {perf['separation']}")

# 4. Wall as designed: the printed Isp already charges its BL loss. e["boundary_layer"].corrected
#    is the displacement-opened alternative (cold walls can give delta* < 0, i.e. a smaller exit).
wall = des.contour
print(f"exit delta* {e['boundary_layer'].delta_star[-1] * 1e3:.3f} mm, friction dCf {e['delta_cf_friction']:.4f}")

# 5. One wall: chamber (x <= 0) + bell, throat at x = 0
x = np.r_[ch["x"][:-1], wall.x - wall.x[0]]
r = np.r_[ch["r"][:-1], wall.r]
np.savetxt("full_engine_wall.csv", np.c_[x, r] * 1e3, delimiter=",", header="x_mm,r_mm", comments="")
print(f"wrote full_engine_wall.csv: {len(x)} points, x {x[0] * 1e3:.0f} .. {x[-1] * 1e3:.0f} mm")

assert x[0] < 0 < x[-1] and abs(r[np.argmin(np.abs(x))] - Rt) / Rt < 0.02  # throat at x = 0
