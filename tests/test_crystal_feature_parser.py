#!/usr/bin/env python3
"""Test parsing of Zeo++ text outputs without optional scientific packages."""

from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path


def main() -> int:
    script = Path(sys.argv[1]).resolve()
    spec = importlib.util.spec_from_file_location("extract_crystal_features", script)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    parsed = module.parse_zeopp_text(
        b"@ x Unitcell_volume: 3189.36 Density: 1.50157 "
        b"ASA_A^2: 1229.19 ASA_m^2/g: inf\n"
        b"Number_of_channels: 1 Number_of_pockets: 0\n"
    )
    assert math.isclose(parsed["Unitcell_volume"], 3189.36)
    assert math.isclose(parsed["Density"], 1.50157)
    assert parsed["ASA_m^2/g"] is None
    assert parsed["Number_of_channels"] == 1.0
    assert parsed["Number_of_pockets"] == 0.0
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
