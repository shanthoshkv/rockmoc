"""T8: mixed-compression inlet unstart / restart (OpenFOAM, planar, inviscid, body-fitted).

Design: rockmoc.inlet.design_inlet(M0 = 3, 2 ramps, M_throat 1.4, start_margin 1.05), h_capture = 0.1 m,
p_inf 20 kPa, T_inf 217 K. Four-block body-fitted mesh (ramps, cowl inner/outer walls exact), impulsive
start from freestream, then one rhoCentralFoam run whose duct-exit pressure steps through LEVELS
(p_b/p_inf) up and back down: unstart and restart/hysteresis in a single transient.
Logged: duct mass flow (surfaceFieldValue), midline pressure probes; fields written at each level end.
Replaces the staircase Euler map (rockmoc.inlet.inlet_map) as the reference inlet field.

CLI: py -3.12 t8.py build | run | post
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))
from cfdval import RU, hdr, wr  # noqa: E402

NAME = "t8_inlet_m3"
WSL_DIR = f"/home/shanthoshkv/cfdval_local/{NAME}"
WIN_DIR = Path(r"\\wsl.localhost\Ubuntu-24.04") / WSL_DIR.lstrip("/")
S, DZ = 0.1, 0.1  # m per design unit (h_capture); planar depth in design units
M0, PINF, TINF, R, G = 3.0, 20e3, 217.0, 287.05, 1.4
LEVELS = [12, 18, 22, 25, 27, 29, 31, 27, 22, 18, 12]  # p_b / p_inf, up then down
START, STEP = 4.0e-3, 3.0e-3  # s: start from rest at LEVELS[0], then per level
LINF = 0.02  # m, waveTransmissive relaxation length
NC = 40  # cells across the throat
NP = 6  # MPI ranks = physical cores


def geom():
    from rockmoc.inlet import design_inlet

    r = design_inlet(M0, n_ext=2, M_throat=1.4, start_margin=1.05)
    lo, cw = r.lower, r.cowl
    tk = np.minimum(np.tan(np.radians(4.0)) * (cw[:, 0] - cw[0, 0]), 0.05)
    co = cw.copy()
    co[:, 1] += tk
    return r, lo, cw, co


def _q(L, n, d0):
    """blockMesh expansion (last/first) for n cells over L with first cell d0."""
    if L / n <= d0:
        return 1.0
    k = brentq(lambda k: d0 * (k**n - 1) / (k - 1) - L, 1 + 1e-9, 2.0)
    return k ** (n - 1)


def _len(P):
    return float(np.hypot(*np.diff(P, axis=0).T).sum())


def ends():
    return [START + i * STEP for i in range(len(LEVELS))]


def build():
    r, lo, cw, co = geom()
    x0, (xl, yl) = -0.2, cw[0]
    ylx = float(np.interp(xl, lo[:, 0], lo[:, 1]))
    Yt = float(co[:, 1].max()) + 1.0
    v = [(x0, 0), (xl, ylx), (xl, yl), (x0, yl), (x0, Yt), (xl, Yt), lo[-1], cw[-1], co[-1], (co[-1, 0], Yt)]
    d = r.h_throat / NC
    nc = int(np.ceil((yl - ylx) / d))
    n1 = int(np.ceil((xl - x0) / d))
    n3 = int(np.ceil(_len(np.vstack([[xl, ylx], lo[lo[:, 0] > xl]])) / d))
    n4 = int(np.ceil(_len(co) / (2 * d)))
    n2 = 120
    q2 = _q(Yt - yl, n2, d)
    verts = "\n".join(f"    ({x:.8g} {y:.8g} {z})" for z in (0, DZ) for x, y in v)

    def pl(a, b, P):
        out = []
        for k in (0, 10):
            pts = " ".join(f"({x:.8g} {y:.8g} {DZ if k else 0})" for x, y in P)
            out.append(f"    polyLine {a + k} {b + k} ({pts})")
        return "\n".join(out)

    edges = "\n".join(
        [
            pl(0, 1, [(0, 0), *lo[(lo[:, 0] > 0) & (lo[:, 0] < xl)]]),
            pl(1, 6, lo[(lo[:, 0] > xl)][:-1]),
            pl(2, 7, cw[1:-1]),
            pl(2, 8, co[1:-1]),
        ]
    )
    hexes = [((0, 1, 2, 3), (n1, nc), 1), ((3, 2, 5, 4), (n1, n2), q2), ((1, 6, 7, 2), (n3, nc), 1), ((2, 8, 9, 5), (n4, n2), q2)]
    blocks = "\n".join(
        f"    hex ({' '.join(map(str, h))} {' '.join(str(i + 10) for i in h)}) ({a} {b} 1) simpleGrading (1 {q:.6g} 1)"
        for h, (a, b), q in hexes
    )

    def F(a, b):
        return f"({a} {b} {b + 10} {a + 10})"

    fb = " ".join(f"({h[0]} {h[3]} {h[2]} {h[1]}) ({h[0] + 10} {h[1] + 10} {h[2] + 10} {h[3] + 10})" for h, _, _ in hexes)
    pat = {
        "inlet": ("patch", F(0, 3) + F(3, 4)),
        "top": ("patch", F(4, 5) + F(5, 9)),
        "ramp": ("wall", F(0, 1) + F(1, 6)),
        "cowlIn": ("wall", F(2, 7)),
        "cowlOut": ("wall", F(2, 8)),
        "outletDuct": ("patch", F(6, 7)),
        "outletExt": ("patch", F(8, 9)),
        "frontAndBack": ("empty", fb),
    }
    bnd = "\n".join(f"    {k} {{ type {t}; faces ({f}); }}" for k, (t, f) in pat.items())
    d_ = HERE / "cases" / NAME
    wr(d_ / "system/blockMeshDict", hdr("dictionary", "blockMeshDict")
       + f"convertToMeters {S};\nvertices\n(\n{verts}\n);\nblocks\n(\n{blocks}\n);\nedges\n(\n{edges}\n);\nboundary\n(\n{bnd}\n);\n")
    # thermo / transport: inviscid perfect air
    wr(d_ / "constant/thermophysicalProperties", hdr("dictionary", "thermophysicalProperties")
       + "thermoType { type hePsiThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; "
       f"specie specie; energy sensibleInternalEnergy; }}\nmixture {{ specie {{ molWeight {RU / R:.10g}; }} "
       f"thermodynamics {{ Cp {G * R / (G - 1):.10g}; Hf 0; }} transport {{ mu 0; Pr 1; }} }}\n")
    for f in ("turbulenceProperties", "momentumTransport"):
        wr(d_ / f"constant/{f}", hdr("dictionary", f) + "simulationType laminar;\n")
    U0 = M0 * np.sqrt(G * R * TINF)
    T0 = TINF * (1 + (G - 1) / 2 * M0**2)
    end = ends()[-1]
    bc = {
        "p": {"inlet": f"type fixedValue; value uniform {PINF};", "outletDuct": f"type waveTransmissive; field p; phi phi; rho rho; psi thermo:psi; gamma {G}; fieldInf {LEVELS[0] * PINF:g}; lInf {LINF}; value uniform {LEVELS[0] * PINF:g};"},
        "U": {"inlet": f"type fixedValue; value uniform ({U0:.8g} 0 0);", "ramp": "type slip;", "cowlIn": "type slip;", "cowlOut": "type slip;"},
        "T": {"inlet": f"type fixedValue; value uniform {TINF};", "outletDuct": f"type inletOutlet; inletValue uniform {T0:.6g}; value uniform {TINF};"},
    }
    init = {"p": PINF, "U": "(0 0 0)", "T": TINF}  # overwritten by init.py (started state)
    sts, th = [(1.0, 1.0, M0, 0.0)], 0.0  # (p/p∞, ρ/ρ∞, M, flow angle) behind each ramp shock
    for sh in r.shocks:
        th += sh["theta"]
        sts.append((sts[-1][0] * sh["p2_p1"], sts[-1][1] * sh["rho2_rho1"], sh["M2"], th))
    wr(d_ / "init.json", json.dumps({"S": S, "pinf": PINF, "Tinf": TINF, "R": R, "g": G, "states": sts,
                                     "corners": r.corners.tolist(), "lip": [xl, yl], "cowl": cw.tolist()}))
    wr(d_ / "init.py", INIT)
    dims = {"p": "[1 -1 -2 0 0 0 0]", "U": "[0 1 -1 0 0 0 0]", "T": "[0 0 0 1 0 0 0]"}
    for f in ("p", "U", "T"):
        e = {k: bc[f].get(k, "type zeroGradient;") for k in pat if k != "frontAndBack"}
        e["frontAndBack"] = "type empty;"
        body = "\n".join(f"    {k} {{ {s} }}" for k, s in e.items())
        cls = "volVectorField" if f == "U" else "volScalarField"
        wr(d_ / f"0/{f}", hdr(cls, f) + f"dimensions {dims[f]};\ninternalField uniform {init[f]};\nboundaryField\n{{\n{body}\n}}\n")
    # midline probes: entry plane mid-point -> duct exit mid-point (along both walls' mean)
    s = np.linspace(0, 1, 80)
    lw = np.vstack([[xl, ylx], lo[lo[:, 0] > xl]])
    a = np.array([np.interp(s * _len(lw), np.r_[0, np.cumsum(np.hypot(*np.diff(lw, axis=0).T))], lw[:, i]) for i in (0, 1)]).T
    b = np.array([np.interp(s * _len(cw), np.r_[0, np.cumsum(np.hypot(*np.diff(cw, axis=0).T))], cw[:, i]) for i in (0, 1)]).T
    mid = 0.5 * (a + b) * S
    probes = " ".join(f"({x:.6g} {y:.6g} {0.5 * DZ * S:.6g})" for x, y in mid)
    fo = (
        "    mOut { type surfaceFieldValue; libs (fieldFunctionObjects); writeControl timeStep; writeInterval 20; log false; "
        "writeFields false; regionType patch; name outletDuct; operation sum; fields (phi); }\n"
        "    mIn { $mOut; name inlet; }\n"
        f"    pMid {{ type probes; libs (sampling); writeControl timeStep; writeInterval 20; fields (p); probeLocations ({probes}); }}\n"
        "    machNo { type MachNo; libs (fieldFunctionObjects); writeControl writeTime; }\n"
    )
    wr(d_ / "system/controlDict", hdr("dictionary", "controlDict")
       + f"application rhoCentralFoam;\nstartFrom latestTime;\nstartTime 0;\nstopAt endTime;\nendTime {START:.6g};\ndeltaT 1e-9;\n"
       f"writeControl adjustable;\nwriteInterval 1e-3;\npurgeWrite 0;\nwriteFormat ascii;\nwritePrecision 7;\n"
       f"timeFormat general;\ntimePrecision 8;\nrunTimeModifiable true;\nadjustTimeStep yes;\nmaxCo 0.3;\nmaxDeltaT 1;\n"
       f"functions\n{{\n{fo}}}\n")
    wr(d_ / "system/fvSchemes", hdr("dictionary", "fvSchemes")
       + "fluxScheme Kurganov;\nddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
       "divSchemes { default none; div(tauMC) Gauss linear; }\nlaplacianSchemes { default Gauss linear corrected; }\n"
       "interpolationSchemes { default linear; reconstruct(rho) vanLeer; reconstruct(U) vanLeerV; reconstruct(T) vanLeer; }\n"
       "snGradSchemes { default corrected; }\n")
    wr(d_ / "system/fvSolution", hdr("dictionary", "fvSolution")
       + 'solvers\n{\n    "(rho|rhoU|rhoE)" { solver diagonal; }\n    U { solver smoothSolver; smoother GaussSeidel; nSweeps 2; '
       "tolerance 1e-09; relTol 0.01; }\n    e { $U; tolerance 1e-10; relTol 0; }\n}\n")
    wr(d_ / "system/decomposeParDict", hdr("dictionary", "decomposeParDict") + f"numberOfSubdomains {NP};\nmethod scotch;\n")
    lv = " ".join(f"{a * PINF:g}:{t:.6g}" for a, t in zip(LEVELS, ends()))
    wr(d_ / "Allrun", ALLRUN.replace("NP", str(NP)).replace("LEVELS", lv))
    meta = {"ncell": n1 * nc + n1 * n2 + n3 * nc + n4 * n2, "endTime": end, "levels": LEVELS, "ends": ends(),
            "mdot_capture": PINF / (R * TINF) * U0 * r.h_capture * S * DZ * S, "mid_s": s.tolist(),
            "mid_xy": mid.tolist(), "lip_x": xl * S, "throat_h": r.h_throat * S, "recovery_design": r.recovery,
            "mr_design": 1.0, "p0_inf": PINF * (T0 / TINF) ** (G / (G - 1))}
    wr(d_ / "meta.json", json.dumps(meta))
    print(NAME, meta["ncell"], "cells, end", end)


INIT = r'''"""Started-inlet initial field: ramp-shock states (shock-on-lip lines), duct = final state."""
import json, re
import numpy as np
c = json.load(open("init.json"))
s = open("0/C").read()
n = int(re.search(r"internalField\s+nonuniform\s+List<vector>\s*(\d+)", s).group(1))
X = np.array(re.findall(r"\(([-\d.eE+]+) ([-\d.eE+]+) [-\d.eE+]+\)", s.split("internalField", 1)[1])[:n], float) / c["S"]
st, cor, lip, cw = np.array(c["states"]), np.array(c["corners"]), np.array(c["lip"]), np.array(c["cowl"])
x, y = X[:, 0], X[:, 1]
k = np.zeros(n, int)
for cx, cy in cor:  # behind (below/right of) the shock from this corner to the lip
    k += ((lip[0] - cx) * (y - cy) - (lip[1] - cy) * (x - cx)) < 0
duct = (x >= lip[0]) & (y <= np.interp(x, cw[:, 0], cw[:, 1]))
k[duct] = len(cor)
k[(x >= lip[0]) & ~duct] = 0  # outside the cowl: freestream
pr, rr, M, th = st[k].T
sub = duct & (x > lip[0] + 0.4 * (cw[-1, 0] - lip[0]))  # downstream duct: behind a normal shock (subsonic exit)
g, Mf = c["g"], st[-1, 2]
pr, rr, M = pr.copy(), rr.copy(), M.copy()
pr[sub] *= 1 + 2 * g / (g + 1) * (Mf**2 - 1)
rr[sub] *= (g + 1) * Mf**2 / ((g - 1) * Mf**2 + 2)
M[sub] = np.sqrt((1 + (g - 1) / 2 * Mf**2) / (g * Mf**2 - (g - 1) / 2))
p, rho = c["pinf"] * pr, c["pinf"] / (c["R"] * c["Tinf"]) * rr
T = p / (rho * c["R"])
V = M * np.sqrt(c["g"] * c["R"] * T)
def put(f, vals):
    t = open(f).read()
    t = re.sub(r"internalField\s+uniform[^;]*;", "internalField nonuniform List<%s> %d\n(\n%s\n);" % (
        "vector" if f.endswith("U") else "scalar", n, "\n".join(vals)), t, count=1)
    open(f, "w").write(t)
put("0/p", ["%.7g" % v for v in p])
put("0/T", ["%.7g" % v for v in T])
put("0/U", ["(%.7g %.7g 0)" % (a, b) for a, b in zip(V * np.cos(th), V * np.sin(th))])
print("init cells per state", np.bincount(k))
'''


ALLRUN = r"""#!/bin/bash
source /usr/lib/openfoam/openfoam2412/etc/bashrc || true
cd "$(dirname "$0")"
set -e
blockMesh > log.blockMesh 2>&1
checkMesh > log.checkMesh 2>&1 || true
postProcess -func writeCellCentres -time 0 > log.cc 2>&1
python3 init.py > log.init 2>&1
rm -f 0/C 0/Cx 0/Cy 0/Cz 0/V
decomposePar -force > log.decompose 2>&1
for lv in LEVELS; do  # back pressure p_b : end time, each a restart
  pb=${lv%%:*}; te=${lv##*:}
  for f in processor*/$(foamListTimes -processor -latestTime -withZero | tail -1)/p; do
    foamDictionary -entry boundaryField.outletDuct.fieldInf -set "$pb" "$f" > /dev/null
  done
  foamDictionary -entry endTime -set "$te" system/controlDict > /dev/null
  echo "$(date +%T) pb=$pb end=$te" >> log.levels
  mpirun -np NP rhoCentralFoam -parallel >> log.solver 2>&1
done
reconstructPar > log.reconstruct 2>&1
rm -rf processor*
touch DONE
"""


def run():
    src = HERE / "cases" / NAME
    win = str(src).replace("\\", "/")
    wsl_src = "/mnt/" + win[0].lower() + win[2:]
    cmd = f"rm -rf {WSL_DIR}; mkdir -p {WSL_DIR}; cp -r {wsl_src}/. {WSL_DIR}/; bash {WSL_DIR}/Allrun"
    subprocess.run(["wsl", "-e", "bash", "-lc", cmd], check=True)  # blocks: WSL kills orphans on exit
    print("done", WSL_DIR)


def _dat(p):
    rows = [ln.split() for ln in p.read_text().splitlines() if ln and not ln.startswith("#")]
    return np.array([[float(c.strip("()")) for c in r] for r in rows])


def post():
    m = json.loads((HERE / "cases" / NAME / "meta.json").read_text())
    pp = WIN_DIR / "postProcessing"
    cat = lambda fo, fn: np.vstack([_dat(d / fn) for d in sorted((pp / fo).iterdir(), key=lambda d: float(d.name))])  # noqa: E731
    mo, pr = cat("mOut", "surfaceFieldValue.dat"), cat("pMid", "p")  # one folder per restart
    t, md = mo[:, 0], mo[:, 1] / m["mdot_capture"]
    xs = np.array(m["mid_s"])
    rows = []
    for lev, t1 in zip(m["levels"], m["ends"]):
        w = (t > t1 - 1e-3) & (t <= t1)  # last 1 ms of each level
        wp = (pr[:, 0] > t1 - 1e-3) & (pr[:, 0] <= t1)
        if not w.any():
            break
        pm = pr[wp, 1:].mean(0) / PINF
        j = int(np.argmax(np.diff(pm)))
        rows.append({"pb": lev, "mass_ratio": float(md[w].mean()), "mass_ratio_std": float(md[w].std()),
                     "shock_s": float(xs[j]), "p_mid": pm.round(3).tolist(),
                     "started": bool(md[w].mean() > 0.95)})
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in rows[-1].items() if k != "p_mid"})
    out = HERE / "results" / "t8"
    out.mkdir(parents=True, exist_ok=True)
    import matplotlib.pyplot as plt

    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.2))
    a.plot(t * 1e3, md, lw=0.6)
    for lev, t1 in zip(m["levels"], m["ends"]):
        a.axvline(t1 * 1e3, color="0.8", lw=0.5)
        a.text(t1 * 1e3 - 1.5, 1.02, str(lev), fontsize=6, ha="center")
    a.set(xlabel="t [ms]", ylabel=r"$\dot m/\dot m_{cap}$", ylim=(0, 1.1), title=r"duct mass flow ($p_b/p_\infty$ on top)")
    pb, mr = [q["pb"] for q in rows], [q["mass_ratio"] for q in rows]
    k = int(np.argmax(pb)) + 1
    b.plot(pb[:k], mr[:k], "o-", label="increasing $p_b$")
    b.plot(pb[k - 1:], mr[k - 1:], "s--", label="decreasing $p_b$")
    b.set(xlabel=r"$p_b/p_\infty$", ylabel=r"$\dot m/\dot m_{cap}$", ylim=(0, 1.1), title="unstart hysteresis")
    b.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(HERE / "results" / "t8" / "hysteresis.png", dpi=200)
    (out / "results.json").write_text(json.dumps({"runs": rows, "t": t.tolist()[::10], "mass_ratio": md.tolist()[::10]}))


if __name__ == "__main__":
    {"build": build, "run": run, "post": post}.get(sys.argv[1] if sys.argv[1:] else "", lambda: print(__doc__))()
