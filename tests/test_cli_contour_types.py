"""Every CLI design type writes a wall CSV."""

import numpy as np
import pytest

from rockmoc.cli import main
from rockmoc.spec_io import KINDS

ARGS = {
    "aerospike": ["-e", "8"],
    "dual-bell": ["-e", "16", "--base-mach", "3", "--inflection", "15"],
    "ed": ["-e", "8"],
    "linear-plug": ["-e", "8"],
}


@pytest.mark.parametrize("kind", KINDS)
def test_design_type_exports_csv(kind, tmp_path):
    argv = ["design", "-t", kind, "-g", "1.2", "--pc", "5e6", "-o", str(tmp_path),
            *ARGS.get(kind, ["--Me", "3"])]
    assert main(argv) == 0
    xy = np.loadtxt(tmp_path / "nozzle.csv", delimiter=",", skiprows=1)[:, :2]
    assert len(xy) > 10 and np.isfinite(xy).all()
    assert (tmp_path / "nozzle_cowl.csv").exists() == (kind == "aerospike")
