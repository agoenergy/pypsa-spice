# SPDX-FileCopyrightText: PyPSA-SPICE Developers

# SPDX-License-Identifier: GPL-2.0-or-later

"""Tests for the custom constraints in scripts/custom_constraints.py."""

import pandas as pd
import pypsa
import pytest
from custom_constraints import (  # from scripts/
    add_capacity_reserve,
    add_energy_independence_constraint,
    add_operational_reserve,
    capacity_factor_constraint,
    re_pow_generation_constraint,
    thermal_must_run_constraint,
)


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


def test_renewable_share_counts_rooftop_pv():
    """Rooftop PV on the low-voltage bus should count as renewable generation.

    - HV bus: 10 MW load, coal, and expensive large-scale solar.
    - LV bus: 10 MW load, supplied from the HV bus, and cheaper rooftop PV.
    - Renewables must cover 30% of the total load: 0.3 * 20 MW * 4 snapshots = 24 MWh.

    Rooftop PV is cheaper, so it should produce all 24 MWh, and solar nothing.
    """
    n = base_network()
    add_solar(n, capital_cost=1000, p_max_pu=0.5)
    n.add("Bus", "XY_LVELEC")
    n.add(
        "Load",
        "load_LV",
        bus="XY_LVELEC",
        p_set=pd.Series(10.0, n.snapshots),
        carrier="Electricity",
        country="XY",
    )
    n.add(
        "Link", "HV_to_LV", bus0="XY_HVELEC", bus1="XY_LVELEC", p_nom=100, country="XY"
    )
    n.add(
        "Generator",
        "rooftop_pv",
        bus="XY_LVELEC",
        p_nom_extendable=True,
        capital_cost=500,
        p_max_pu=0.5,
        type="RTPV",
        country="XY",
    )

    n.optimize.create_model()
    re_pow_generation_constraint(n, 0.3, "XY", math_symbol=">=")
    n.optimize.solve_model(solver_name="highs")

    assert n.generators_t.p["rooftop_pv"].sum() == pytest.approx(0.3 * 20 * 4)


@pytest.mark.parametrize(
    ("technology", "renewable_share"),
    [
        ("BIOT", 1.0),  # biomass: all of its generation is renewable
        ("WSTT", 0.5),  # waste: half of its generation is renewable
    ],
)
def test_renewable_share_counts_only_renewable_part_of_generation(
    technology, renewable_share
):
    """Only the renewable part of a plant's generation counts toward the share.

    - Renewables must cover 30% of the load: 0.3 * 10 MW * 4 snapshots = 12 MWh.
    - Biomass counts fully, so it produces 12 MWh.
    - Only half of waste counts, so it produces 12 / 0.5 = 24 MWh.
    """
    n = base_network()
    n.add(
        "Generator",
        "plant",
        bus="XY_HVELEC",
        p_nom=100,
        marginal_cost=20,  # more expensive than coal, so it only runs if forced
        type=technology,
        country="XY",
    )

    n.optimize.create_model()
    re_pow_generation_constraint(n, 0.3, "XY", math_symbol=">=")
    n.optimize.solve_model(solver_name="highs")

    assert n.generators_t.p["plant"].sum() == pytest.approx(12 / renewable_share)


# -------------------------------- ENERGY INDEPENDENCE ---------------------------------
def add_imported_gas(n):
    """Add cheap imported gas to the network (cheaper than local coal and gas)."""
    n.add(
        "Generator",
        "XY_TGEN_GAS-IMP",
        bus="XY_HVELEC",
        p_nom=100,
        marginal_cost=1,
        type="GAS_SUPPLY",
        carrier="Gas",
        country="XY",
    )


def test_energy_independence_with_local_fuel():
    """Local gas should be 60% of the gas supply.

    Imported gas is cheaper, so without the constraint the model would only import.
    """
    n = base_network()
    add_imported_gas(n)
    n.add(
        "Generator",
        "XY_TGEN_GAS",
        bus="XY_HVELEC",
        p_nom=100,
        marginal_cost=5,
        type="GAS_SUPPLY",
        carrier="Gas",
        country="XY",
    )

    n.optimize.create_model()
    add_energy_independence_constraint(n, "XY", ei_frac=0.6, pe_con_frac={})
    n.optimize.solve_model(solver_name="highs")

    local = n.generators_t.p["XY_TGEN_GAS"].sum()
    imported = n.generators_t.p["XY_TGEN_GAS-IMP"].sum()
    assert local / (local + imported) == pytest.approx(0.6)


def test_energy_independence_with_renewables():
    """Solar counts as local energy, multiplied by its primary energy factor (1.5).

    - The 10 MW load is covered by solar and imported gas: solar + gas = 10.
    - Primary energy: local = 1.5 * solar, imported = gas.
    - Local must be 60% of the total: 1.5 * solar = 0.6 * (1.5 * solar + gas).
    - Together, this gives solar = gas = 5 MW.

    Without the factor, solar would be 60% of the load, so 6 MW.
    """
    n = base_network()
    add_imported_gas(n)
    n.add(
        "Generator",
        "solar",
        bus="XY_HVELEC",
        p_nom_extendable=True,
        capital_cost=20,  # more expensive than imported gas, cheaper than local coal
        type="PHOT",
        carrier="Solar",
        country="XY",
    )

    n.optimize.create_model()
    add_energy_independence_constraint(n, "XY", ei_frac=0.6, pe_con_frac={"Solar": 1.5})
    n.optimize.solve_model(solver_name="highs")

    assert n.generators.p_nom_opt["solar"] == pytest.approx(5)


# ---------------------------------- CAPACITY FACTOR ----------------------------------
@pytest.mark.parametrize("number_of_plants", [1, 2])
def test_capacity_factor_of_extendable_plants(number_of_plants):
    """CCGT plants should run at 50% capacity factor, regardless of how many there are.

    Gas is cheaper than coal, so without the constraint the model builds 10 MW of gas
    and runs it all the time (100%). With the constraint, it builds 20 MW of gas and
    runs it half of the time (50%).
    """
    n = base_network()
    for i in range(number_of_plants):
        n.add(
            "Generator",
            f"gas_{i}",
            bus="XY_HVELEC",
            p_nom_extendable=True,
            capital_cost=1,
            type="CCGT",
            country="XY",
        )

    n.optimize.create_model()
    capacity_factor_constraint(n, "XY", cf_dict={"CCGT": 0.5})
    n.optimize.solve_model(solver_name="highs")

    gas = n.generators.index.str.startswith("gas")
    generation = n.generators_t.p.loc[:, gas].sum().sum()
    capacity = n.generators.p_nom_opt[gas].sum()
    assert generation / (capacity * len(n.snapshots)) == pytest.approx(0.5)


def test_capacity_factor_with_clustered_days():
    """CCGT should run at 50% over the year, weighting each hour by its days.

    Winter (10 MW load) represents 300 days, summer (2 MW) 65 days.
    """
    n = base_network(snapshots=2)
    n.snapshot_weightings.loc[:, :] = [[300] * 3, [65] * 3]
    n.loads_t.p_set["load"] = [10.0, 2.0]
    n.add("Bus", "XY_GASN")
    n.add("Generator", "XY_TGEN_GAS", bus="XY_GASN", p_nom=100, type="GAS_SUPPLY")
    n.add(
        "Link",
        "XY_GASN_to_XY_HVELEC_by_CCGT",
        bus0="XY_GASN",
        bus1="XY_HVELEC",
        p_nom_extendable=True,
        efficiency=0.5,
        capital_cost=1,
        type="CCGT",
        country="XY",
    )

    n.optimize.create_model()
    capacity_factor_constraint(n, "XY", cf_dict={"CCGT": 0.5})
    n.optimize.solve_model(solver_name="highs")

    weights = n.snapshot_weightings.generators
    generation = (n.links_t.p0.iloc[:, 0] * weights).sum()
    capacity = n.links.p_nom_opt.iloc[0] * weights.sum()
    assert generation / capacity == pytest.approx(0.5)


# --------------------------------- THERMAL MUST RUN ----------------------------------
def test_thermal_must_run_uses_load_and_plants_of_its_own_country():
    """Coal in XY should cover 50% of the load in XY only (10 MW), so 5 MW.

    - XY has a 10 MW load, and YZ has a 6 MW load. They are not connected.
    - Both have free hydro (HDAM), so without the constraint coal would not run.
    - The load in YZ should not count. If it did, coal in XY would run at
    50% of (10 + 6) = 8 MW, which is not correct. It should run at 50% of 10 MW = 5 MW.
    - YZ has cheaper coal, which should not count for XY. If it did, the model would
    run coal in YZ instead of XY.
    """
    # The load in XY and coal in XY are defined in base_network(), so we only need to
    # add YZ with its load and coal.
    n = base_network()
    n.add("Bus", "YZ_HVELEC")
    n.add(
        "Load",
        "load_YZ",
        bus="YZ_HVELEC",
        p_set=pd.Series(6.0, n.snapshots),
        carrier="Electricity",
        country="YZ",
    )
    n.add(
        "Generator",
        "coal_YZ",
        bus="YZ_HVELEC",
        p_nom=100,
        marginal_cost=5,  # cheaper than coal in XY (10)
        type="SubC",
        country="YZ",
    )
    for country in ["XY", "YZ"]:
        n.add(
            "Generator",
            f"hydro_{country}",
            bus=f"{country}_HVELEC",
            p_nom=100,
            type="HDAM",
            country=country,
        )

    n.optimize.create_model()
    thermal_must_run_constraint(n, min_must_run_ratio=0.5, country="XY")
    n.optimize.solve_model(solver_name="highs")

    assert n.generators_t.p["coal"].to_numpy() == pytest.approx(5)  # every snapshot
    assert n.generators_t.p["coal_YZ"].to_numpy() == pytest.approx(0)


# -------------------------- CAPACITY AND OPERATIONAL RESERVE --------------------------
def add_gas_turbine(
    n: pypsa.Network, capacity_reserve_factor: float, operational_reserve_factor: float
) -> None:
    """Add an extendable gas turbine that can provide reserve."""
    n.add(
        "Generator",
        "gas_turbine",
        bus="XY_HVELEC",
        p_nom_extendable=True,
        capital_cost=1,
        type="OCGT",
        country="XY",
        capacity_reserve_factor=capacity_reserve_factor,
        operational_reserve_factor=operational_reserve_factor,
    )


@pytest.mark.parametrize("missing_component", ["Generator", "StorageUnit", "Link"])
@pytest.mark.parametrize("reserve", ["capacity_reserve", "operational_reserve"])
def test_reserve_with_a_missing_component_type(reserve, missing_component):
    """Both capacity and operational reserves work when one component type is missing.

    - The network has one reserve asset of each type, unless it is the missing one:
      an extendable gas turbine (Generator), an existing 5 MW battery (StorageUnit)
      and an extendable gas plant (Link). All count fully (factor 1).
    - The load is 10 MW, so with a 50% reserve, 15 MW must count as reserve.
    - So the model builds 15 MW of reserve capacity, although 10 MW would be enough
      for the load.
    """
    n = base_network()
    n.remove("Generator", "coal")  # only the reserve assets below
    if missing_component != "Generator":
        add_gas_turbine(n, capacity_reserve_factor=1.0, operational_reserve_factor=1.0)
    if missing_component != "StorageUnit":
        n.add(
            "StorageUnit",
            "battery",
            bus="XY_HVELEC",
            p_nom=5,
            max_hours=100,
            state_of_charge_initial=500,  # full, so it can always provide reserve
            carrier="Electricity",
            country="XY",
            capacity_reserve_factor=1.0,
            operational_reserve_factor=1.0,
        )
    if missing_component != "Link":
        n.add("Bus", "XY_GAS")
        n.add("Store", "gas_tank", bus="XY_GAS", e_nom=1000, e_initial=1000)
        n.add(
            "Link",
            "gas_plant",
            bus0="XY_GAS",
            bus1="XY_HVELEC",
            p_nom_extendable=True,
            capital_cost=1,
            type="CCGT",
            country="XY",
            capacity_reserve_factor=1.0,
            operational_reserve_factor=1.0,
        )

    n.optimize.create_model()
    if reserve == "capacity_reserve":
        add_capacity_reserve(n, epsilon_load=0.5, country="XY")
    else:
        add_operational_reserve(
            n, epsilon_load=0.5, epsilon_vre=0, contingency=0, country="XY"
        )
    n.optimize.solve_model(solver_name="highs")

    reserve_capacity = sum(
        n.components[c].static.p_nom_opt.sum()
        for c in ["Generator", "StorageUnit", "Link"]
    )
    assert reserve_capacity == pytest.approx(15)


def test_capacity_reserve_uses_capacity_reserve_factor():
    """The capacity reserve counts only half of the gas turbine (factor 0.5).

    - The load peaks at 10 MW (mean 7 MW), so with a 50% margin, 15 MW must be firm.
    - Only half of the turbine counts, so it must be 30 MW.
    - Its operational reserve factor (1) does not matter here.
    """
    n = base_network()
    n.loads_t.p_set["load"] = [4.0, 10.0, 6.0, 8.0]
    add_gas_turbine(n, capacity_reserve_factor=0.5, operational_reserve_factor=1.0)

    n.optimize.create_model()
    add_capacity_reserve(n, epsilon_load=0.5, country="XY")
    n.optimize.solve_model(solver_name="highs")

    assert n.generators.p_nom_opt["gas_turbine"] == pytest.approx(30)


def test_operational_reserve_uses_operational_reserve_factor():
    """The gas turbine must cover its share of the load and keep enough reserve free.

    In every snapshot:
    1. Reserve needed = 5 MW (50% of the 10 MW load).         -- epsilon_load=0.5
                      + 1 MW (20% of the 5 MW solar output)   -- epsilon_vre=0.2
                      + 2 MW (contingency)                    -- contingency=2
                      = 8 MW
    2. Only half of the turbine's free capacity counts as reserve
       (`operational_reserve_factor` = 0.5), so it must keep 16 MW free.
    3. Solar covers 5 MW of the load, so the turbine produces the other 5 MW.
    4. Turbine capacity = 5 MW (production) + 16 MW (free) = 21 MW.

    The turbine's `capacity_reserve_factor` is not used by this constraint.
    """
    n = base_network()
    add_gas_turbine(n, capacity_reserve_factor=1.0, operational_reserve_factor=0.5)
    n.add(
        "Generator",
        "solar",
        bus="XY_HVELEC",
        p_nom=10,
        p_max_pu=pd.Series(0.5, n.snapshots),  # 5 MW in every snapshot
        type="PHOT",
        country="XY",
    )

    n.optimize.create_model()
    add_operational_reserve(
        n, epsilon_load=0.5, epsilon_vre=0.2, contingency=2, country="XY"
    )
    n.optimize.solve_model(solver_name="highs")

    assert n.generators.p_nom_opt["gas_turbine"] == pytest.approx(21)


def test_operational_reserve_with_extendable_solar():
    """New solar saves gas, but also raises the reserve the gas turbine must keep.

    Solar is free and produces 50% of its capacity (p_max_pu=0.5), so 20 MW of solar
    (10 MW output) cover the whole 10 MW load. The model builds exactly that much:
    - Why not less solar? The gas turbine must produce the rest, which costs more gas
      capacity than the extra reserve that more solar would need.
    - Why not more solar? It is not needed for the load, but still raises the reserve,
      which costs more gas capacity than the extra solar would save.

    With 20 MW of solar covering the load, the gas turbine only provides reserve:
    - Reserve needed = 5 MW (50% of the load)                   -- epsilon_load=0.5
                     + 2 MW (20% of the 10 MW solar output)     -- epsilon_vre=0.2
                     + 2 MW (contingency)                       -- contingency=2
                     = 9 MW
    - Only half of the gas turbine counts as reserve, so it must be 18 MW.
    """
    n = base_network()
    add_gas_turbine(n, capacity_reserve_factor=1.0, operational_reserve_factor=0.5)
    add_solar(n, capital_cost=0, p_max_pu=pd.Series(0.5, n.snapshots))

    n.optimize.create_model()
    add_operational_reserve(
        n, epsilon_load=0.5, epsilon_vre=0.2, contingency=2, country="XY"
    )
    n.optimize.solve_model(solver_name="highs")

    assert n.generators.p_nom_opt["solar"] == pytest.approx(20)
    assert n.generators.p_nom_opt["gas_turbine"] == pytest.approx(18)


@pytest.mark.parametrize(
    ("capacity_reserve_factor", "operational_reserve_factor", "expected_mw"),
    [
        (0.5, 1.0, 30),  # capacity reserve binds: 15 MW firm / 0.5
        (1.0, 0.5, 20),  # operational reserve binds: 10 MW load + 5 MW reserve / 0.5
    ],
)
def test_both_reserves_together(
    capacity_reserve_factor: float, operational_reserve_factor: float, expected_mw: int
):
    """The capacity reserve and the operational reserve are both enforced together.

    With a 50% margin on the 10 MW load, the turbine must be the larger of:
    - capacity reserve: 15 MW / `capacity_reserve_factor`
    - operational reserve: 10 MW (it produces the load, cheaper than coal)
      + 5 MW reserve / `operational_reserve_factor`
    Each case makes a different constraint bind, so dropping either one fails.
    """
    n = base_network()
    add_gas_turbine(n, capacity_reserve_factor, operational_reserve_factor)

    n.optimize.create_model()
    add_capacity_reserve(n, epsilon_load=0.5, country="XY")
    add_operational_reserve(
        n, epsilon_load=0.5, epsilon_vre=0, contingency=0, country="XY"
    )
    n.optimize.solve_model(solver_name="highs")

    assert n.generators.p_nom_opt["gas_turbine"] == pytest.approx(expected_mw)
