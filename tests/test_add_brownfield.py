# SPDX-FileCopyrightText: PyPSA-SPICE Developers

# SPDX-License-Identifier: GPL-2.0-or-later

"""Tests for add_brownfield."""

from types import SimpleNamespace

import numpy as np
import pypsa
import pytest
from add_brownfield import add_brownfield  # from scripts/


# ---------------------------------- ASSET RETIREMENT ----------------------------------
@pytest.mark.parametrize(
    ("lifetime", "year", "still_running"),
    [
        (10, 2035, True),  # 5 years old
        (10, 2040, False),  # 10 years old: end of its lifetime
        (np.inf, 2050, True),  # base-year assets never retire by lifetime
    ],
)
def test_asset_retires_at_end_of_lifetime(monkeypatch, lifetime, year, still_running):
    """A solar plant built in 2030 runs until the end of its lifetime.

    - With a 10-year lifetime, it is in the 2035 network, but not in the 2040 one.
    - With an infinite lifetime, as all base-year assets have, it is never removed.
      Base-year assets retire through `decommission_capacity.csv` instead.
    """
    # add_brownfield reads `snakemake.params.country_region`, which only exists when
    # Snakemake runs the script. Give it an empty one so the test can run.
    monkeypatch.setattr(
        "add_brownfield.snakemake",
        SimpleNamespace(params=SimpleNamespace(country_region={})),
        raising=False,
    )
    n = pypsa.Network()
    n.add("Bus", "XY_HVELEC")
    n.add(
        "Generator",
        "solar",
        bus="XY_HVELEC",
        p_nom_opt=50,
        build_year=2030,
        lifetime=lifetime,
    )

    add_brownfield(n, year=year, threshold=0, scenario_configs={})

    assert ("solar" in n.generators.index) == still_running
