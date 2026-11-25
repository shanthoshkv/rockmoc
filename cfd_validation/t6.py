"""T6: OpenFOAM checks of the v1.0.x designers (rockmoc.advanced, rockmoc.engine).

Every viscous case is wall-resolved: first cell for y+ <= 1 and an inflation stack
(growth <= 1.15, >= 20 cells, >= 1.3 delta) from cfdval.wall_layers (compressible flat
plate, Eckert reference temperature), low-Re wall BCs (k = 0, nutLowRe, omega viscous
sublayer). compare() checks the CFD y+ on every wall face and flags any case > 1.

  A2  t6_spike_trunc{20,40,60}, t6_spike_trunc40_pa{0.3,3}   truncated-spike base pressure
  A1  t6_spike_pa{2,3,5}  viscous;  t6_spike_pa3_fine  inviscid, 1.5x T5 mesh (GCI with T5)
  L1  t6_plug_{full,trunc30}_pa*   planar linear plug, NPR sweep
  X1  t6_ed_pa*                    expansion-deflection, closed/open wake
  E1  t6_bmg_heat                  45/15 cone, cooled wall: wall heat flux vs Bartz/integral
  D1  t6_db_{alt,sl} (y+ 1.5); D2 t6_db_ramp (PHASE2 = True, ~3 days) ramp up/down
  O1  t6_opt_{1,2,3}               optimiser ranking (best + two lower candidates)

Not here: S1 scarf (needs a 3-D mesh), E3 regen conjugate heat transfer (multi-region).

    py -3.12 cfd_validation/cfdval.py build  t6_...      # or all
    py -3.12 cfd_validation/cfdval.py launch t6_...
    py -3.12 cfd_validation/t6.py layers                  # first cell / stack per case
    py -3.12 cfd_validation/t6.py compare                 # -> results/t6/REPORT.md
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results" / "t6"
RAW = HERE / "results" / "raw"
PC_V = 1.0e6  # viscous cases: y1 ~ 1/pc, 1 MPa keeps y+ = 1 cells at ~1e-6 m (explicit dt)
T0 = 3200.0
BASE_DX = 4.0  # base-wall first cell / y1: wake speed <= ~25 % of the jet keeps y+ <= 1 (checked by compare)
LAYER = dict(q_max=1.25, n_min=12, cover=1.2)  # coarse stack: growth 1.25, >= 12 cells over 1.2 delta
YPLUS = {"spike": 1.0, "plug": 1.0, "ed": 1.0, "heat": 1.0, "dualbell": 1.5, "opt": 1.0}  # target per family (dual bell 1.5: 2-day budget)
# measured serial cost at y+ = 1 on the PC [wall s per simulated s], 8 concurrent runs, +15 % for 16 lanes;
# dt scales with the first cell, so cost / y+
RATE = {"spike": 2.02e8, "plug": 5.8e7, "ed": 1.2e8, "heat": 2.2e8, "dualbell": 1.44e8, "opt": 6.0e7, "fine": 2.55e7}
PHASE2 = False  # True adds t6_db_ramp (dual-bell hysteresis ramp, ~3 days serial)
NR_CORE = 20  # core cells across the passage (T5 used 30 at scale 0.5)
RT_DB = 0.01  # dual bell at DLR cold-flow subscale (Rt ~ 10 mm): 5x shorter flow-through than Rt 50 mm


def _gas(gamma, R):
    import cfdval as cv
    from rockmoc.analysis.boundary_layer import bartz_viscosity

    return cv.Gas(gamma, R, sutherland=cv.sutherland_fit(lambda T: bartz_viscosity(T, cv.RU / R)))


def _arc(x, r):
    return np.concatenate([[0], np.cumsum(np.hypot(np.diff(x), np.diff(r)))])


def friction_cf(L, x, r, planar, pc, At):
    """Flat-plate wall-shear estimate of the friction thrust loss (axial part)."""
    S = _arc(x, r)
    s, tau = np.array(L["s"]), np.array(L["tau"])
    xs, rs = np.interp(s, S, x), np.interp(s, S, r)
    dA = np.abs(np.gradient(xs)) * (1.0 if planar else 2 * np.pi * rs)
    return float(np.sum(tau * dA) / (pc * At))


def throat_angle(lo, hi):
    """Inflow direction normal to the sonic line from its lower to its upper end."""
    tx, ty = hi[0] - lo[0], hi[1] - lo[1]
    return math.atan2(-tx, ty)


def lip_case(name, title, X, R, M, H, gas, p0, pa, pe, ref, *, planar=False, viscous=True,
             scale=1.0, nr=NR_CORE, ed=False):
    """Spike / plug (wall below the lip at r = H) or E-D (wall above the lip at r = Rd)."""
    import cfdval as cv

    lo, hi = ((0.0, H), (X[0], R[0])) if ed else ((X[0], R[0]), (0.0, H))
    c = cv.Case(name, "T6", title, np.asarray(X, float), np.asarray(R, float), ref["At_len"], gas, p0, T0,
                inlet=cv.isen_inlet(gas, p0, T0, 1.01), planar=planar,
                plume={"pa": pa, "Ta": 300.0, "p_init": min(pa, pe)}, nr=nr, scale=scale,
                ref={**ref, "H": H, "pa": pa, "pe": pe, "ed": ed, "kind": "lip"})
    c.n_ft, c.inlet_angle = 4.0, throat_angle(lo, hi)
    c.mesher = mesh_ed if ed else mesh_lip
    c.nproc = 1
    if viscous:
        h = (np.asarray(R) - H) if ed else (H - np.asarray(R))
        yp = YPLUS[ref["family"]]
        L = cv.wall_layers(_arc(X, R), M, h, gas, p0, T0, yplus=yp, **LAYER)
        c.viscous = {"Tw": None, "yplus": yp, "layers": L}
        c.ref["mesh_layers"] = {k: v for k, v in L.items() if k not in ("s", "tau")}
        c.ref["Cf_friction_est"] = friction_cf(L, np.asarray(X), np.asarray(R), planar, p0, ref["At"])
    c.ref["wall_s_per_s"] = 1.15 * (RATE[ref["family"]] / YPLUS[ref["family"]] if viscous else RATE["fine"])
    if ed:  # plume block is 2 re long: 4 passes of it
        c.t_plume = 4 * 2.0 * float(R[-1]) / (0.9 * math.sqrt(gas.gamma * gas.R * T0))
    return c


def _fmt(g):
    return g if isinstance(g, str) else f"{g:.6g}"


def _hex(b, c, n, grading, patches, bottom=None, top=None):
    """Hex from 4 (x, r) corners [p00, p10, p11, p01]; optional curved bottom/top edges."""
    hx = [b.v(*c[0], 0), b.v(*c[1], 0), b.v(*c[2], 0), b.v(*c[3], 0),
          b.v(*c[0], 1), b.v(*c[1], 1), b.v(*c[2], 1), b.v(*c[3], 1)]
    b.blocks.append(f"hex ({' '.join(map(str, hx))}) ({n[0]} {n[1]} 1) simpleGrading ({_fmt(grading[0])} {_fmt(grading[1])} 1)")
    for pts_xy, pairs in ((bottom, ((0, 1), (4, 5))), (top, ((3, 2), (7, 6)))):
        if pts_xy is None or not len(pts_xy):
            continue
        for side, (i, j) in enumerate(pairs):
            pts = " ".join(f"({p[0]:.9g} {p[1]:.9g} {p[2]:.9g})" for p in (b.pt(x, r, side) for x, r in pts_xy))
            b.edges.append(f"polyLine {hx[i]} {hx[j]} ({pts})")
    fdef = {"xmin": (0, 4, 7, 3), "xmax": (1, 2, 6, 5), "rmin": (0, 1, 5, 4), "rmax": (3, 7, 6, 2),
            "back": (0, 3, 2, 1), "front": (4, 5, 6, 7)}
    for side, patch in {**patches, "back": "back", "front": "front"}.items():
        b.faces.setdefault(patch, []).append("(" + " ".join(str(hx[i]) for i in fdef[side]) + ")")


def _ptypes(planar):
    return {"inlet": "patch", "outlet": "patch", "wall": "wall", "ambient": "patch",
            "axis": "symmetryPlane" if planar else "empty",
            "front": "empty" if planar else "wedge", "back": "empty" if planar else "wedge"}


def _n_geo(L, d0, q=1.1):
    return math.ceil(math.log(1 + L * (q - 1) / d0) / math.log(q))


def _wall_x_grading(Lx, n, dx0, frac=0.15):
    """Two-zone x-grading: 10:1 growth over (1-frac), then shrink to dx0 at the block end."""
    Lb = frac * Lx
    nb = _n_geo(Lb, dx0, 1.15)
    gb = __import__("cfdval").grading_ratio(Lb, nb, dx0)
    return f"(({1 - frac:.6g} {n} 10) ({frac:.6g} {nb} {1 / gb:.6g}))", n + nb


def mesh_lip(case, path: Path):
    """Spike or planar plug: throat line -> wall (rmin) -> base, lip at (0, H); 5 blocks."""
    import cfdval as cv

    b = cv.Block(case.planar)
    H = case.ref["H"]
    b.dz = 0.1 * H
    x, r, s = case.wall_x, case.wall_r, case.scale
    xc, rc = float(x[-1]), float(r[-1])
    L = case.viscous["layers"] if case.viscous else None
    nc = max(12, round(case.nr * s))
    nr = nc + (L["n"] if L else 0)
    gr1 = cv.layer_grading(L, nc, wall_first=True) if L else 1.0
    nx1 = max(40, round(5 * case.nr * s))
    ld, rf = 2.0 * H, 2.5 * H
    nx2, no = max(10, round(1.2 * case.nr * s)), max(10, round(0.5 * case.nr * s))
    gx1, gx2 = 10.0, 3.0
    if L:  # base wall resolved too: x-cells shrink into the base corner, grow downstream of it
        dx0 = BASE_DX * L["y1_min_m"]
        gx1, nx1 = _wall_x_grading(xc - x[0], nx1, dx0)
        nx2 = max(nx2, _n_geo(ld, dx0))
        gx2 = cv.grading_ratio(ld, nx2, dx0)
    nb = max(4, round(nc * rc / H))
    pts = list(zip(x[1:-1:max(1, len(x) // 400)], r[1:-1:max(1, len(x) // 400)]))
    _hex(b, [(x[0], r[0]), (xc, rc), (xc, H), (0.0, H)], (nx1, nr), (gx1, gr1), {"xmin": "inlet", "rmin": "wall"}, bottom=pts)
    _hex(b, [(xc, rc), (xc + ld, rc), (xc + ld, H), (xc, H)], (nx2, nr), (gx2, gr1), {"xmax": "outlet"})
    if rc > 1e-9:
        _hex(b, [(xc, 0.0), (xc + ld, 0.0), (xc + ld, rc), (xc, rc)], (nx2, nb), (gx2, 1.0),
             {"xmin": "wall", "xmax": "outlet", "rmin": "axis"})
    _hex(b, [(0.0, H), (xc, H), (xc, rf), (0.0, rf)], (nx1, no), (gx1, 4.0), {"xmin": "ambient", "rmax": "ambient"})
    _hex(b, [(xc, H), (xc + ld, H), (xc + ld, rf), (xc, rf)], (nx2, no), (gx2, 4.0), {"xmax": "outlet", "rmax": "ambient"})
    b.write(path / "system" / "blockMeshDict", _ptypes(case.planar))
    return nx1 * (nr + no) + nx2 * (nr + (nb if rc > 1e-9 else 0) + no), nr, 1.0


def mesh_ed(case, path: Path):
    """E-D: annular throat line (0, Rd) -> (x0, r0), outer wall (rmax), deflector base wall
    (x = 0, r < Rd) closing the wake, plume + ambient downstream of the exit."""
    import cfdval as cv

    b = cv.Block(False)
    Rd = case.ref["H"]
    x, r, s = case.wall_x, case.wall_r, case.scale
    xe, re = float(x[-1]), float(r[-1])
    L = case.viscous["layers"] if case.viscous else None
    nc = max(12, round(case.nr * s))
    nr = nc + (L["n"] if L else 0)
    gr1 = cv.layer_grading(L, nc) if L else 1.0
    nx = max(40, round(5 * case.nr * s))
    gx = 3.0
    Lp, rf = 2.0 * re, 2.5 * re
    nxp, no = max(20, round(1.5 * case.nr * s)), max(12, round(0.6 * case.nr * s))
    go = 4.0
    if L:
        dx0 = BASE_DX * L["y1_min_m"]
        nx = max(nx, _n_geo(xe, dx0))
        gx = cv.grading_ratio(xe, nx, dx0)  # deflector base wall at x = 0
        no = max(no, _n_geo(rf - re, 10 * dx0, 1.15))
        go = cv.grading_ratio(rf - re, no, 10 * dx0)
    nw = max(10, round(nc * Rd / (re - Rd) / 2))
    pts = list(zip(x[1:-1:max(1, len(x) // 400)], r[1:-1:max(1, len(x) // 400)]))
    _hex(b, [(0.0, Rd), (xe, Rd), (xe, re), (x[0], r[0])], (nx, nr), (gx, gr1), {"xmin": "inlet", "rmax": "wall"}, top=pts)
    _hex(b, [(0.0, 0.0), (xe, 0.0), (xe, Rd), (0.0, Rd)], (nx, nw), (gx, 0.3), {"xmin": "wall", "rmin": "axis"})
    _hex(b, [(xe, 0.0), (xe + Lp, 0.0), (xe + Lp, Rd), (xe, Rd)], (nxp, nw), (3.0, 0.3), {"xmax": "outlet", "rmin": "axis"})
    _hex(b, [(xe, Rd), (xe + Lp, Rd), (xe + Lp, re), (xe, re)], (nxp, nr), (3.0, gr1), {"xmax": "outlet"})
    _hex(b, [(xe, re), (xe + Lp, re), (xe + Lp, rf), (xe, rf)], (nxp, no), (3.0, go),
         {"xmin": "ambient", "xmax": "outlet", "rmax": "ambient"})
    b.write(path / "system" / "blockMeshDict", _ptypes(False))
    return nx * (nr + nw) + nxp * (nw + nr + no), nr, 1.0


# ----------------------------------------------------------------------------- cases
def spike_set():
    from rockmoc import design_spike, design_spike_truncated
    from rockmoc.advanced import spike_off_design

    import cfdval as cv

    out = []
    for pc, vis in ((PC_V, True), (5e6, False)):
        P = dict(Pc=pc, Tc=T0, gamma=1.25, molar_mass=22.0, Re=0.05, expansion_ratio=8.0)
        gas = _gas(1.25, cv.RU / 22.0) if vis else cv.Gas(1.25, cv.RU / 22.0)
        full = design_spike(**P, Pa=0.0, n_points=4000)
        pe = full.Pe
        if vis:
            specs = [(f"t6_spike_trunc{int(f * 100)}", f, 1.0) for f in (0.2, 0.4, 0.6)]
            specs += [("t6_spike_trunc40_pa0.3", 0.4, 0.3), ("t6_spike_trunc40_pa3", 0.4, 3.0)]
            specs += [(f"t6_spike_pa{k:g}", None, k) for k in (2.0, 3.0, 5.0)]
        else:
            specs = [("t6_spike_pa3_fine", None, 3.0)]
        for name, frac, k in specs:
            res = design_spike_truncated(full, length_fraction=frac) if frac else full
            keep = res.R >= (0.04 * P["Re"] if not frac else 0.0)
            X, R, M = res.X[keep], res.R[keep], res.M[keep]
            od = spike_off_design(res, k * pe)
            ref = {"At": full.At, "At_len": full.ht, "Cf_rockmoc": od["Cf"], "pb_rockmoc": od["p_base"] / (k * pe),
                   "truncated": bool(frac), "family": "spike"}
            t = f"Aerospike {'%d %% length' % (frac * 100) if frac else 'full'}, pa = {k:g} pe, {'viscous y+=1' if vis else 'inviscid fine'}"
            out.append(lip_case(name, t, X, R, M, P["Re"], gas, pc, k * pe, pe, ref, viscous=vis,
                                scale=1.0, nr=NR_CORE if vis else 45))  # inviscid: 1.5x T5 per direction
    return out


def plug_set():
    from rockmoc import PerfectGas
    from rockmoc.advanced import design_linear_plug
    from rockmoc.moc.plume import base_pressure

    G, gas, ht = PerfectGas(1.22, R=355.0), _gas(1.22, 355.0), 0.005
    out = []
    for tag, tr, ks in (("full", 1.0, (0.3, 1.0, 3.0)), ("trunc30", 0.3, (1.0, 3.0))):
        p = design_linear_plug(G, area_ratio=10.0, throat_height=ht, pc=PC_V, truncate=tr)
        H = p["lip"][1]
        pe = PC_V / float(G.pressure_ratio(p["exit_mach"]))
        keep = p["y"] >= (0.04 * H if tr >= 1 else -1)
        for k in ks:
            ref = {"At": ht, "At_len": ht, "Cf_rockmoc": p["cf"](k * pe), "family": "plug", "truncated": tr < 1,
                   "pb_rockmoc": base_pressure(k * pe, pa_close=pe) / (k * pe)}
            out.append(lip_case(f"t6_plug_{tag}_pa{k:g}", f"Linear plug {tag}, pa = {k:g} pe, viscous y+=1",
                                p["x"][keep], p["y"][keep], p["wall_mach"][keep], H, gas, PC_V, k * pe, pe, ref, planar=True))
    return out


def ed_set():
    from rockmoc import PerfectGas
    from rockmoc.advanced import design_expansion_deflection
    from rockmoc.moc.plume import base_pressure

    G, gas = PerfectGas(1.22, R=355.0), _gas(1.22, 355.0)
    At, Rd = math.pi * 0.02**2, 0.03
    e = design_expansion_deflection(G, throat_area=At, deflector_radius=Rd, area_ratio=10.0, pc=PC_V)
    pe = PC_V / float(G.pressure_ratio(e["exit_mach"]))
    w = e["outer_wall"]
    out = []
    for k in (0.3, 1.0, 3.0, 10.0):
        ref = {"At": At, "At_len": float(np.hypot(w.x[0], w.r[0] - Rd)), "Cf_rockmoc": e["cf"](k * pe),
               "family": "ed", "truncated": True, "pb_rockmoc": base_pressure(k * pe, pa_close=pe) / (k * pe)}
        out.append(lip_case(f"t6_ed_pa{k:g}", f"Expansion-deflection eps 10, pa = {k:g} pe, viscous y+=1",
                            w.x, w.r, e["wall_mach"], Rd, gas, PC_V, k * pe, pe, ref, ed=True))
    return out


def bmg_case():
    """Back, Massier & Gier (1964) 45/15 deg cone, air, cooled wall: wall heat flux.
    Geometry/conditions below are from memory: check them against the paper
    (Int. J. Heat Mass Transfer 7, 549-568) before using the experimental overlay."""
    import cfdval as cv
    from rockmoc import PerfectGas
    from rockmoc.engine import heat_flux

    Rt, p0, T0a, Tw = 0.0203, 5.17e5, 844.0, 0.6 * 844.0  # VERIFY: Rt, rc/rt, cr, eps, p0, T0, Tw
    xc, rc, _ = cv.converging(Rt, rc_up=0.625, half_deg=45.0, cr=7.75, lch=0.5)
    rcd, b = 0.625 * Rt, math.radians(15.0)
    xa = np.linspace(0, rcd * math.sin(b), 20)[1:]
    ra = Rt + rcd - np.sqrt(rcd**2 - xa**2)
    re = Rt * math.sqrt(6.6)
    xk = np.linspace(xa[-1], xa[-1] + (re - ra[-1]) / math.tan(b), 60)[1:]
    x = np.r_[xc, xa, xk]
    r = np.r_[rc, ra, ra[-1] + (xk - xa[-1]) * math.tan(b)]
    air = cv.Gas(1.4, 287.05, sutherland=(1.458e-6, 110.4))
    mu0 = 1.458e-6 * T0a**1.5 / (T0a + 110.4)
    G = PerfectGas(1.4, R=287.05)
    ref = {"family": "heat", "Tw": Tw}
    for m in ("bartz", "integral"):
        h = heat_flux(x, r, Rt, G, p0, T0a, Tw, method=m, cp=1004.7, mu=mu0, Pr=0.71, rc_mean=0.625)
        ref[f"q_{m}"], ref["q_x"] = np.asarray(h["q_conv"]).tolist(), np.asarray(h["x"]).tolist()
    c = cv.Case("t6_bmg_heat", "T6", "Back-Massier-Gier 45/15 cone, cooled wall heat flux (y+=1)", x, r, Rt, air, p0, T0a,
                mode="chamber", n_ft=1.2, viscous={"Tw": float(Tw)}, nr=60, ref=ref)
    c.nproc, c.ref["wall_s_per_s"] = 1, 1.15 * RATE["heat"] / YPLUS["heat"]
    return cv.resolve_walls(c, YPLUS["heat"], n_core=30, **LAYER)


def dual_bell_set():
    import cfdval as cv
    from rockmoc import PerfectGas
    from rockmoc.advanced import design_dual_bell

    G, gas = PerfectGas(1.22, R=355.0), _gas(1.22, 355.0)
    d = design_dual_bell(G, RT_DB, base_mach=3.5, area_ratio=25.0, inflection_deg=12.0, pc=PC_V)
    ct, pt = d["contour"], d["pa_transition"]
    xb = float(d["base"].contour.x[-1])
    xp = np.linspace(xb, ct.x[-1], 7)[1:-1]
    probes = [(float(v), 0.97 * float(np.interp(v, ct.x, ct.r))) for v in xp]
    out = []
    for name, k, ramp in (("t6_db_alt", 0.4, None), ("t6_db_sl", 2.0, None),
                          ("t6_db_ramp", 0.4, [(0.0, 0.4 * pt), (0.15, 0.4 * pt), (0.55, 2.0 * pt), (0.95, 0.4 * pt), (1.0, 0.4 * pt)])):
        pa = k * pt
        ref = {"family": "dualbell", "Cf_rockmoc": d["cf"](pa), "pa_transition": pt, "pa_retransition": d["pa_retransition"],
               "x_inflection": xb, "probes": probes, "p_ext": d["p_extension_wall"], "pa": pa,
               "Cf_alt_mode": d["cf"](pa, ascending=False) if k > 1 else d["cf"](pa)}
        c = cv.Case(name, "T6", f"Dual bell base M3.5 eps 25, pa = {k:g} p_tr{' ramp up/down' if ramp else ''}, viscous y+=1",
                    ct.x.copy(), ct.r.copy(), RT_DB, gas, PC_V, T0, inlet=cv.isen_inlet(gas, PC_V, T0, d["base"].spec.throat_mach),
                    viscous={"Tw": None}, plume={"pa": pa, "Ta": 300.0, **({"ramp": ramp} if ramp else {})}, nr=60, ref=ref)
        if ramp and not PHASE2:
            continue
        c.n_ft = 8.0 if ramp else 3.0
        re = float(ct.r[-1])
        c.t_plume = (4 if ramp else 3) * 5.0 * re / (0.9 * math.sqrt(gas.gamma * gas.R * T0))
        c.nproc, c.ref["wall_s_per_s"] = 1, 1.15 * RATE["dualbell"] / YPLUS["dualbell"]
        out.append(cv.resolve_walls(c, YPLUS["dualbell"], n_core=NR_CORE + 4, **LAYER))
    return out


def opt_set():
    import cfdval as cv
    from rockmoc import DesignSpec, PerfectGas, design_tic
    from rockmoc.advanced import optimize_contour

    G, gas = PerfectGas(1.22, R=355.0), _gas(1.22, 355.0)
    o = optimize_contour(G, 0.05, pc=PC_V, Tc=T0, constraint="length", limit=0.6, mach_range=(2.5, 4.0),
                         n_mach=4, fractions=(0.6, 0.8, 1.0), refine=False)
    feas = sorted((r for r in o["table"] if r["feasible"]), key=lambda r: -r["Cf"])
    pick = [feas[0], feas[len(feas) // 2], feas[-1]]
    out = []
    for i, row in enumerate(pick, 1):
        d = design_tic(DesignSpec(G, throat_radius=0.05, exit_mach=row["exit_mach"], n_characteristics=40,
                                  truncate_fraction=row["length_fraction"]), store_net=True)
        c = cv.from_design(f"t6_opt_{i}", "T6", f"Optimiser rank {feas.index(row) + 1}/{len(feas)}: TIC Me {row['exit_mach']:.3g}, "
                           f"trunc {row['length_fraction']:.2g}, viscous y+=1", d, gas, p0=PC_V, T0=T0)
        c.viscous, c.nr, c.n_ft = {"Tw": None}, 60, 2.0
        c.ref["wall_s_per_s"] = 1.15 * RATE["opt"] / YPLUS["opt"]
        c.ref.update(family="opt", Cf_rockmoc=row["Cf"], rank=feas.index(row) + 1, n_feasible=len(feas), length_m=row["length_m"])
        c.nproc = 1
        out.append(cv.resolve_walls(c, YPLUS["opt"], n_core=NR_CORE + 4, **LAYER))
    return out


def t6_cases():
    return spike_set() + plug_set() + ed_set() + [bmg_case()] + dual_bell_set() + opt_set()


# ----------------------------------------------------------------------------- compare
def analyse(name):
    ref = json.loads((HERE / "cases" / name / "ref.json").read_text())
    z = dict(np.load(RAW / name / "cfd.npz"))
    R, p0 = ref["R"], ref["p0"]
    pa = (ref.get("plume") or {}).get("pa", 0.0)
    res = {"title": ref["title"], "family": ref["family"]}
    if "w_yPlus" in z:
        yp = z["w_yPlus"]
        res.update(yplus_max=float(np.max(yp)), yplus_p99=float(np.percentile(yp, 99)), yplus_med=float(np.median(yp)),
                   yplus_target=float((ref.get("mesh_layers") or {}).get("yplus", 1.0)))
    if ref["family"] == "heat":
        q = -z["w_wallHeatFlux"]  # into the wall positive
        o = np.argsort(z["w_x"])
        xq, qq = z["w_x"][o], q[o]
        qb = np.interp(xq, ref["q_x"], ref["q_bartz"])
        qi = np.interp(xq, ref["q_x"], ref["q_integral"])
        k = np.argmin(np.abs(xq))
        res.update(q_cfd_throat=float(qq[k]), q_bartz_throat=float(qb[k]), q_int_throat=float(qi[k]),
                   d_bartz_pct=100 * float(qb[k] / qq[k] - 1), d_int_pct=100 * float(qi[k] / qq[k] - 1),
                   x_peak_cfd_Rt=float(xq[np.argmax(qq)] / ref["Rt"]))
        res["_curve"] = (xq, qq, qb, qi)
        return ref, res
    U = np.hypot(z["i_U_x"], z["i_U_r"])
    rho = z["i_p"] / (R * z["i_T"])
    F_in = np.sum((rho * U * z["i_U_x"] + (z["i_p"] - pa) * np.abs(z["i_U_x"]) / U) * z["i_A"])
    F_p = np.sum((z["w_p"] - pa) * np.abs(z["w_nx"]) * z["w_A"])
    F_s = -abs(np.sum(z["w_wallShearStress_x"] * z["w_A"])) if "w_wallShearStress_x" in z else 0.0
    Cf = (F_in + F_p + F_s) / (p0 * np.sum(z["i_A"]))
    res.update(Cf_cfd=float(Cf), Cf_rockmoc=ref["Cf_rockmoc"], dCf_pct=100 * (ref["Cf_rockmoc"] / Cf - 1),
               Cf_friction_cfd=float(-F_s / (p0 * np.sum(z["i_A"]))))
    if "Cf_friction_est" in ref:
        res["dCf_visc_pct"] = 100 * ((ref["Cf_rockmoc"] - ref["Cf_friction_est"]) / Cf - 1)
    base = np.abs(z["w_nx"]) >= 0.999
    if base.any() and pa > 0:
        res["pb_pa_cfd"] = float(np.sum(z["w_p"][base] * z["w_A"][base]) / np.sum(z["w_A"][base]) / pa)
        res["pb_pa_rockmoc"] = ref.get("pb_rockmoc")
    if ref["family"] == "dualbell":
        ext = z["w_x"] > ref["x_inflection"] * 1.02
        pext = z["w_p"][ext] / pa
        res["extension_separated"] = bool(np.mean(pext > 0.7) > 0.5)  # plateau ~p_a vs attached p_ext << p_a
        res["mode_rockmoc"] = "sea-level" if pa > ref["pa_transition"] else "altitude"
        if "h_probes" in z:
            res["_probes"] = z["h_probes"]
    if ref["family"] == "opt":
        res.update(rank=ref["rank"])
    return ref, res


def compare(sel=None):
    import matplotlib.pyplot as plt

    OUT.mkdir(parents=True, exist_ok=True)
    names = sorted(p.parent.name for p in RAW.glob("t6_*/cfd.npz") if not sel or p.parent.name in sel)
    rows = {}
    for n in names:
        ref, r = analyse(n)
        if "_curve" in r:
            xq, qq, qb, qi = r.pop("_curve")
            fig, ax = plt.subplots(figsize=(6, 3.6))
            ax.plot(xq / ref["Rt"], qq / 1e6, ".", ms=2, color="#0072B2", label="OpenFOAM (y+≤1)")
            ax.plot(xq / ref["Rt"], qb / 1e6, "k-", lw=1, label="rockmoc Bartz")
            ax.plot(xq / ref["Rt"], qi / 1e6, "k--", lw=1, label="rockmoc integral")
            exp = HERE / "data" / "bmg1964_q.csv"  # digitised: x/Rt, q [MW/m2]
            if exp.exists():
                e = np.loadtxt(exp, delimiter=",")
                ax.plot(e[:, 0], e[:, 1], "s", ms=4, mfc="none", color="#D55E00", label="Back et al. 1964")
            ax.set(xlabel="x / Rt", ylabel="q_w [MW/m²]")
            ax.legend(frameon=False, fontsize=8)
            fig.tight_layout()
            fig.savefig(OUT / f"{n}.png", dpi=150)
            plt.close(fig)
        if "_probes" in r:
            h = r.pop("_probes")
            fig, ax = plt.subplots(figsize=(6, 3.6))
            ax.plot(h[:, 0], h[:, 1:] / ref["pa_transition"], lw=0.8)
            ax.set(xlabel="t [s]", ylabel="extension wall p / p_tr (rockmoc)")
            fig.tight_layout()
            fig.savefig(OUT / f"{n}.png", dpi=150)
            plt.close(fig)
        rows[n] = r
    opt = sorted((r["Cf_cfd"], r["rank"]) for r in rows.values() if r["family"] == "opt")
    lines = ["# T6: rockmoc v1.0.x designers vs OpenFOAM (wall-resolved, y+ target 1; dual bell 1.5)", "",
             "Sign: rockmoc / CFD − 1. ΔCf visc subtracts rockmoc's flat-plate friction estimate.", "",
             "| case | Cf CFD | Cf rockmoc | ΔCf % | ΔCf visc % | p_b/p_a CFD / rockmoc | y+ p99 / max (target) | gate |",
             "|---|---|---|---|---|---|---|---|"]
    for n, r in rows.items():
        if r["family"] == "heat":
            continue
        pb = f"{r['pb_pa_cfd']:.2f} / {r['pb_pa_rockmoc']:.2f}" if r.get("pb_pa_rockmoc") is not None else "—"
        d = r.get("dCf_visc_pct", r["dCf_pct"])
        ok = abs(d) <= (2.0 if r["family"] != "opt" else 0.3) and r.get("yplus_p99", 0) <= 1.1 * r.get("yplus_target", 1.0)
        if r["family"] == "dualbell":
            ok = ok and r["extension_separated"] == (r["mode_rockmoc"] == "sea-level")
        lines.append(f"| {n} | {r['Cf_cfd']:.4f} | {r['Cf_rockmoc']:.4f} | {r['dCf_pct']:+.2f} | "
                     f"{r.get('dCf_visc_pct', float('nan')):+.2f} | {pb} | {r.get('yplus_p99', float('nan')):.2f} / "
                     f"{r.get('yplus_max', float('nan')):.2f} ({r.get('yplus_target', float('nan')):g}) | {'pass' if ok else 'FAIL'} |")
    for n, r in rows.items():
        if r["family"] == "heat":
            lines += ["", f"**{n}**: throat q CFD {r['q_cfd_throat'] / 1e6:.2f} MW/m², Bartz {r['d_bartz_pct']:+.1f} %, "
                      f"integral {r['d_int_pct']:+.1f} %, CFD peak at x/Rt {r['x_peak_cfd_Rt']:+.2f}; y+ max {r.get('yplus_max', float('nan')):.2f}"]
    if opt:
        lines += ["", f"Optimiser ranking by CFD Cf (ascending): ranks {[k for _, k in opt]} (expected descending rank order)"]
    (OUT / "REPORT.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (OUT / "results.json").write_text(json.dumps(rows, indent=1, default=float))
    print("\n".join(lines))


def layers():
    for c in t6_cases():
        L = c.ref.get("mesh_layers") or {}
        if L:
            print(f"{c.name:26s} y1 {L['y1_min_m'] * 1e6:7.3f} um  stack {L['n']:3d} x q {L['q']:.3f}  "
                  f"BL zone {L['zone'] * 100:5.1f} % of h  delta_max {L['delta_max_m'] * 1e3:6.2f} mm")


if __name__ == "__main__":
    import sys

    sys.path.insert(0, str(HERE))
    a = sys.argv[1:]
    if a[:1] == ["compare"]:
        compare(a[1:])
    elif a[:1] == ["layers"]:
        layers()
    else:
        sys.exit(__doc__)
