# SPDX-FileCopyrightText: PyPSA-SPICE Developers

# SPDX-License-Identifier: GPL-2.0-or-later

"""Tests for the custom constraints in scripts/custom_constraints.py."""

import pandas as pd
import pypsa
import pytest
from custom_constraints import re_pow_generation_constraint  # from scripts/


def base_network(snapshots=4):
    """Return a network in country XY with a 10 MW load and 100 MW of fixed coal."""
    n = pypsa.Network(snapshots=range(snapshots))
    n.add("Bus", "XY_HVELEC")
    n.add(
        "Load",
        "load",
        bus="XY_HVELEC",
        p_set=pd.Series(10.0, n.snapshots),
        carrier="Electricity",
        country="XY",
    )
    n.add(
        "Generator",
        "coal",
        bus="XY_HVELEC",
        p_nom=100,
        marginal_cost=10,
        type="SubC",
        country="XY",
    )
    return n


# ---------------------------------- RENEWABLE SHARE ----------------------------------
def add_solar(n, capital_cost, p_max_pu):
    """Add extendable solar to the network."""
    n.add(
        "Generator",
        "solar",
        bus="XY_HVELEC",
        p_nom_extendable=True,
        capital_cost=capital_cost,
        p_max_pu=p_max_pu,
        type="PHOT",
        country="XY",
    )


@pytest.mark.parametrize(
    ("math_symbol", "solar_capital_cost"),
    [
        (">=", 1000),  # expensive solar, so the model wants less than 30%
        ("<=", 0),  # free solar, so the model wants more than 30%
    ],
)
def test_renewable_share_with_equal_snapshot_weightings(
    math_symbol, solar_capital_cost
):
    """Solar, representing renewables, should be 30% of the load in following cases.

    1. Expensive solar: The model does not want to build any solar, but because of the
    constraint, it will be forced to build enough to meet 30% of the load.

    2. Free solar: The model wants to build as much solar as possible, because it is
    free, but due to the constraint, it will be forced to build only enough to meet
    30% of the load.
    """
    n = base_network()
    add_solar(n, solar_capital_cost, p_max_pu=0.5)

    n.optimize.create_model()
    re_pow_generation_constraint(n, 0.3, "XY", math_symbol=math_symbol)
    n.optimize.solve_model(solver_name="highs")

    assert n.generators_t.p["solar"].sum() == pytest.approx(0.3 * 10 * 4)


def test_renewable_share_with_differing_snapshot_weightings():
    """Solar, representing renewables, should be 30% of the weighted load.

    Snapshot 0: Sunny and represents 3 hours
    snapshot 1: Dark and represents 1 hour

    The weighted load is 3 * 10 + 1 * 10 = 40 MWh, so solar must produce 12 MWh. Solar
    only produces in snapshot 0, so the model builds 12 / 3 = 4 MW of solar.

    If no weightings were applied, the model would build 30% of the unweighted load,
    which is 30% of 10 MW * 2 snapshots = 6 MW of solar.
    """
    n = base_network(snapshots=2)
    n.snapshot_weightings["objective"] = [3, 1]
    add_solar(n, capital_cost=1000, p_max_pu=pd.Series([1, 0], n.snapshots))

    n.optimize.create_model()
    re_pow_generation_constraint(n, 0.3, "XY", math_symbol=">=")
    n.optimize.solve_model(solver_name="highs")

    assert n.generators.p_nom_opt["solar"] == pytest.approx(4)
