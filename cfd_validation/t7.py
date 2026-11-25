"""T7: shock-cell jets (kOmegaSST, long plume) vs rockmoc.jet estimates and jet_map.

Cold air (T0 = T_a = 300 K, the convention of jet_map). MLN nozzles, Rt = 10 mm.
  t7_me2_npr{4,7.8,12}: Me 2 over / ideal / underexpanded (Norum–Seiner-type Mach 2 jet)
  t7_me15_npr5.5     : Me 1.5 underexpanded (the jet_map check case)
Plume 15 D_e long, 3 D_e radius. Compare: centreline p/p_a, cell lengths, Mach disk.
CLI: py -3.12 t7.py compare
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))
CASES = [(2.0, 4.0), (2.0, 7.82), (2.0, 12.0), (1.5, 5.5)]
P0, T0 = 1.0e6, 300.0


def t7_cases():
    from cfdval import Gas, from_design, sutherland_fit

    from rockmoc import DesignSpec, PerfectGas, design_mln

    def _mu(T):  # Sutherland, air
        return 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)


    air = Gas(1.4, 287.05, sutherland=sutherland_fit(_mu, 200.0, 400.0))
    out = []
    for Me, npr in CASES:
        res = design_mln(
            DesignSpec(
                gas=PerfectGas(1.4, 287.05), throat_radius=0.01, exit_mach=Me, n_characteristics=40
            )
        )
        c = from_design(
            f"t7_me{Me:g}_npr{npr:g}",
            "T7",
            f"Shock-cell jet Me {Me} NPR {npr}",
            res,
            air,
            p0=P0,
            T0=T0,
        )
        c.viscous, c.n_ft, c.nr = {"Tw": None, "dy_wall": 2.0e-6}, 3.0, 60
        c.plume = {"pa": P0 / npr, "Ta": T0, "Lp": 30.0, "Rf": 6.0, "nxp": 300}
        c.ref.update(NPR=npr, Me=Me)
        out.append(c)
    return out


def compare():
    from rockmoc.jet import jet_estimates, jet_map, shock_cells

    rows = []
    for Me, npr in CASES:
        name = f"t7_me{Me:g}_npr{npr:g}"
        f = HERE / "results" / "raw" / name / "cfd.npz"
        if not f.exists():
            print(name, "no result")
            continue
        d = np.load(f)
        m = json.loads((HERE / "cases" / name / "meta.json").read_text())
        xe, Re = m["wall_x"][-1], m["wall_r"][-1]
        ax = (d["c_r"] < 0.02 * Re) & (d["c_x"] > xe)
        o = np.argsort(d["c_x"][ax])
        x = (d["c_x"][ax][o] - xe) / (2 * Re)
        p = d["c_p"][ax][o] / (P0 / npr)
        Mcl = np.hypot(d["c_U_x"][ax][o], d["c_U_r"][ax][o]) / np.sqrt(
            1.4 * 287.05 * d["c_T"][ax][o]
        )
        cfd = shock_cells(x, Mcl, p)
        est = jet_estimates(npr, Me)
        jm = jet_map(npr, Me, nx=300, nr=60, L=15, R=3, n_flow=4)
        rows.append(
            {
                "case": name,
                "Ls_cfd": float(cfd["cell_L"][0]) if cfd["cell_L"].size else None,
                "Ls_map": float(jm["cell_L"][0]) if jm["cell_L"].size else None,
                "Ls_pack": est["Ls_De"],
                "MD_cfd": cfd["mach_disk_x"][:1].tolist(),
                "MD_map": jm["mach_disk_x"][:1].tolist(),
                "MD_crist": est.get("L_MD_De_crist"),
                "n_cells_cfd": int(cfd["cell_x"].size),
                "n_cells_map": int(jm["cell_x"].size),
            }
        )
        print(rows[-1])
    out = HERE / "results" / "t7"
    out.mkdir(parents=True, exist_ok=True)
    (out / "results.json").write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    compare() if sys.argv[1:2] == ["compare"] else print(__doc__)
