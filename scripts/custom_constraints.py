# SPDX-FileCopyrightText: PyPSA-SPICE Developers

# SPDX-License-Identifier: GPL-2.0-or-later

"""
Define custom constraints in a PyPSA network.

These constraints include:
- limits on renewable potential,
- storage behavior,
- CO2 emissions,
- capacity factors,
- thermal generation,
- renewable generation share,
- fuel supply,
- energy independence,
- reserve margins,
- ramp costs,
- etc.
"""

import logging

import colorama
import numpy as np
import pandas as pd
import pypsa
import xarray as xr
from _helpers import RENEWABLE_SHARES, FilePath

RAMP_COST_COLUMNS = ["ramp_up_cost", "ramp_down_cost"]

logger = logging.getLogger(__name__)


def renewable_potential_constraint(
    n: pypsa.Network, technical_potential: FilePath, year: int
):
    """Add constraint on installed capacity of renewables.

    How much installed capacity of renewables per optimization year per bus cannot be
    higher than network total technical potential?

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    technical_potential : FilePath
        Path to a CSV file containing the technical potential data.
    year : int
        The year of optimization for which the constraint is applied.

    Raises
    ------
    ValueError
        If existing capacities exceed the technical potential for any asset.
    """
    technical_potential_df = pd.read_csv(technical_potential)

    for c in ["Generator", "StorageUnit", "Link"]:
        comp_potential_df = technical_potential_df[
            technical_potential_df["class"] == c
        ]  # filter technical technical potential sheet by type
        bus = "bus" if c != "Link" else "bus1"
        if not comp_potential_df.empty:
            print(f"Constraining technical potential for {c}")
            comp_potential_df = comp_potential_df.to_dict("records")
            for row in comp_potential_df:
                new_asset_index = (
                    row["name"] + "_" + str(year)
                )  # construct name of current year asset index
                avail_potential = row[
                    "technical_potential__mw"
                ]  # This is the maximum capacity possible per type per carrier
                if new_asset_index in n.components[c].static.index:
                    if c == "Link":
                        avail_potential = (
                            avail_potential
                            / (
                                n.components[c].static.loc[
                                    new_asset_index, "efficiency"
                                ]
                            )
                        )  # if component is link,
                        # converting technical power potential to thermal potential
                    existing_assets = [
                        x for x in n.components[c].static.index if row["name"] in x
                    ]
                    existing = (
                        n.components[c]
                        .static.loc[existing_assets, "p_nom"]
                        .groupby(n.components[c].static[bus])
                        .sum()
                        .sum()
                    )  # group all existing capacity per type per carrier
                    remain_tech_potential = (avail_potential - existing).round()
                    if remain_tech_potential < 0:
                        raise ValueError(
                            "existing capacities are already "
                            + "larger than technical potential "
                            + f"for {existing_assets}. Please check the input again"
                        )
                    if (
                        n.components[c].static.loc[new_asset_index, "p_nom_max"]
                        > remain_tech_potential
                    ):
                        n.components[c].static.loc[new_asset_index, "p_nom_max"] = (
                            remain_tech_potential
                        )
                        # if remaining potential is small than new p_max_pu,
                        # then set the remaining potential as new p_max_pu
        check_assets = (
            n.components[c]
            .static.loc[
                np.where(
                    n.components[c].static["p_nom_min"]
                    > n.components[c].static["p_nom_max"],
                    True,
                    False,
                )
            ]
            .index
        )
        if len(check_assets) > 0:
            print(
                colorama.Fore.RED
                + f"Warning!!! These generators {check_assets} "
                + "have p_nom_min larger than p_nom_max"
            )


def add_storage_constraints(n: pypsa.Network):
    """Add constraint to ensure that charger = discharger for storage links.

    Formulation: 1 * charger_size - efficiency * discharger_size = 0

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    """
    if not n.links.p_nom_extendable.any():
        return

    discharger_bool = n.links.type.str.contains("DISCHARGE")
    charger_bool = n.links.type.str.contains("STORE")

    dischargers_ext = n.links[discharger_bool].query("p_nom_extendable").index
    chargers_ext = n.links[charger_bool].query("p_nom_extendable").index

    eff = n.links.efficiency[dischargers_ext].values
    lhs = (
        n.model["Link-p_nom"].loc[chargers_ext]
        - n.model["Link-p_nom"].loc[dischargers_ext] * eff
    )

    n.model.add_constraints(lhs, "==", 0, name="Link-charger_ratio")


def co2_cap_constraint(n: pypsa.Network, country: str, co2_cap: float):
    """Add constraint on CO2 emissions for a specific country.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    country : str
        Country for which the CO2 cap is applied.
    co2_cap : float
        Limit on CO2 emissions in million tonnes (MtCO2).
    """
    bus_carrier = n.stores.bus.map(n.buses.carrier)
    stores = n.stores[
        (n.stores.bus == f"{country}_ATMP")
        & (bus_carrier.isin(["CO2"]))
        & (~n.stores.e_cyclic)
        & (n.stores.country == country)
    ].index
    rhs = co2_cap * 1e6
    lhs = n.model["Store-e"].loc[n.snapshots[-1], stores]
    print(f"Adding CO2 Cap of {co2_cap}mtCO2 for {country}")
    n.model.add_constraints(lhs, "<=", rhs, name=f"co2_cap_{country}")


def capacity_factor_constraint(n: pypsa.Network, country: str, cf_dict: dict):
    """Add constraint on capacity factor for specific generator types.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    country : str
        Country for which the constraint is applied.
    cf_dict : dict
        Dictionary with generator types as keys and their corresponding capacity
        factor limits as values.
    """
    lhs = 0
    for gen_type in cf_dict:
        print(
            "....adding maximum capacity factor constraint: "
            f"{gen_type} - {(cf_dict[gen_type] * 100):.2f}%"
        )
        for c in ["Generator", "StorageUnit", "Link"]:
            df = n.components[c].static
            p_gen = "p" if c != "StorageUnit" else "p_dispatch"
            bus_name = "bus1" if c == "Link" else "bus"
            # Get p_max_pu
            p_max_pu = n.get_switchable_as_dense(c, "p_max_pu")
            if not df.empty:
                gen = df[
                    (df.type == gen_type)
                    & (df[bus_name].str.contains("HVELEC"))
                    & (df.country == country)
                ].index

                if not gen.empty:
                    ext_i, fix_i = __get_asset_indices(df=df.loc[gen])
                    # Get var and cf
                    cf = cf_dict.get(gen_type)
                    # Weight each snapshot by the hours it represents, so the
                    # constraint limits the annual capacity factor (matters when
                    # snapshots have different weights, e.g. clustered days)
                    weights = n.snapshot_weightings["objective"]
                    dispatch = weights * n.model[f"{c}-{p_gen}"]
                    p_max_pu = p_max_pu.mul(weights, axis=0)
                    if not ext_i.empty:
                        # keep the "name" dimension so it aligns with p_max_pu
                        capacity_variable = n.model[f"{c}-p_nom"].sel(name=ext_i)
                        # LHS
                        if c == "Link":
                            eff = xr.DataArray(df.loc[gen, "efficiency"])
                            lhs = (
                                dispatch.loc[:, ext_i].mul(eff.loc[ext_i]).sum().sum()
                                - capacity_variable.mul(p_max_pu.loc[:, ext_i])
                                .mul(eff.loc[ext_i])
                                .mul(cf)
                                .sum()
                                .sum()
                            )
                        else:
                            lhs = (
                                dispatch.loc[:, ext_i].sum().sum()
                                - capacity_variable.mul(p_max_pu.loc[:, ext_i])
                                .mul(cf)
                                .sum()
                                .sum()
                            )
                        n.model.add_constraints(
                            lhs,
                            "<=",
                            0,
                            name=f"updated_capacity_factor_{gen_type}_{country}"
                            + "_constraint_ext",
                        )
                    if not fix_i.empty:
                        # Get var and cf
                        capacity_fixed = df["p_nom"].loc[fix_i]
                        if c == "Link":
                            eff = xr.DataArray(df.loc[gen, "efficiency"])
                            capacity_fixed = df["p_nom"].loc[fix_i]
                            lhs = dispatch.loc[:, fix_i].mul(eff.loc[fix_i]).sum().sum()
                            rhs = (
                                (
                                    p_max_pu.loc[:, fix_i]
                                    .mul(capacity_fixed)
                                    .mul(eff.loc[fix_i])
                                    .mul(cf)
                                )
                                .sum()
                                .sum()
                            )
                        else:
                            lhs = dispatch.loc[:, fix_i].sum().sum()
                            rhs = (
                                p_max_pu.loc[:, fix_i]
                                .mul(capacity_fixed)
                                .mul(cf)
                                .sum()
                                .sum()
                            )
                        n.model.add_constraints(
                            lhs,
                            "<=",
                            rhs,
                            name=f"updated_capacity_factor_{gen_type}_{country}"
                            + "_constraint_fix",
                        )


def thermal_must_run_constraint(
    n: pypsa.Network, min_must_run_ratio: float, country: str
):
    """Add constraint on minimum thermal generation as a fraction of total load.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    min_must_run_ratio : float
        Share of thermal generation / electricity load of the country per snapshot
    country : str
        Country for which the constraint is applied.
    """
    # RHS (Right Hand Side):
    # min_must_run_ratio * electricity load of the country per snapshot
    load_id = n.loads[
        (n.loads.carrier == "Electricity") & (n.loads.country == country)
    ].index
    rhs = min_must_run_ratio * n.get_switchable_as_dense("Load", "p_set")[load_id].sum(
        axis=1
    )
    # LHS (Left Hand Side):
    # sum of all thermal generation dispatch variables per snapshot
    lhs = 0
    for c in ["Generator", "StorageUnit", "Link"]:
        df = n.components[c].static
        if df.empty:
            continue
        p_gen = "p" if c != "StorageUnit" else "p_dispatch"
        # thermal assets index --------------------------------------------------------
        thermal_asset_index = df[
            (df.country == country)
            & (
                df.type.isin(
                    [
                        "SubC",
                        "SupC",
                        "OILT",
                        "OCGT",
                        "BIOT",
                        "CCGT",
                        "OCHT",
                        "WSTT",
                        "NUCL",
                    ]
                )
            )
        ].index
        if not thermal_asset_index.empty:
            # get dispatch variables
            gen_var = n.model[f"{c}-{p_gen}"].loc[:, thermal_asset_index]
            eff = xr.DataArray(df.loc[thermal_asset_index, "efficiency"])
            if c == "Link":
                gen_var = gen_var.mul(eff)
            # get dispatch variable sum
            lhs += gen_var.sum("name")
    # skip the constraint if the country has no thermal plants (e.g. all phased
    # out), as it cannot be met and linopy cannot build a constraint without variables
    if isinstance(lhs, int):
        logger.warning(
            f"Skipping thermal must run for {country}: no thermal plants found."
        )
        return
    # define constraint ------------------------------------------------------
    print(
        f"....add minimum thermal must run as {round(min_must_run_ratio * 100)}% "
        f"of power load per snapshot for {country}"
    )
    n.model.add_constraints(lhs, ">=", rhs, name=f"thermal_must_run_limit_{country}")


def re_pow_generation_constraint(
    n: pypsa.Network, res_generation_share: float, country: str, math_symbol: str = ">="
):
    """Add renewable generation lower limit as fraction of total electrical load.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    res_generation_share : float
        Share of renewable / total power load
    country : str
        Country for which the constraint is applied.
    math_symbol : str, optional
        Math symbol of the constraint formula, by default ">="
    """
    # LHS (Left Hand Side): objectives of the renewable generation
    lhs = 0
    for c in ["Generator", "StorageUnit", "Link"]:
        df = n.components[c].static
        if not df.empty:
            p_gen = "p" if c != "StorageUnit" else "p_dispatch"
            bus_name = "bus1" if c == "Link" else "bus"
            res_gen = df[
                (df.country == country)
                & (df.type.isin(RENEWABLE_SHARES))
                # high and low voltage, so that rooftop PV on LVELEC bus counts
                & (df[bus_name].str.contains("HVELEC|LVELEC"))
            ].index
            if not res_gen.empty:
                # Get var and weights (weights are per snapshot, not per asset)
                gen_var = n.model[f"{c}-{p_gen}"].loc[:, res_gen]
                weight_gen = n.snapshot_weightings["objective"]
                # renewable part of each asset's generation (e.g. 0.5 for waste)
                share = df.loc[res_gen, "type"].map(RENEWABLE_SHARES)
                if c == "Link":
                    eff = xr.DataArray(df.loc[res_gen, "efficiency"])
                    lhs += (weight_gen * gen_var.mul(eff).mul(share)).sum().sum()
                else:
                    lhs += (weight_gen * gen_var.mul(share)).sum().sum()
    # RHS (Right Hand Side): targeted renewable generation share
    # (get_switchable_as_dense also includes loads with a static p_set)
    load_id = n.loads[
        (n.loads.carrier == "Electricity") & (n.loads.country == country)
    ].index
    rhs = res_generation_share * (
        n.get_switchable_as_dense("Load", "p_set")[load_id]
        .multiply(n.snapshot_weightings.objective, axis=0)
        .sum()
        .sum()
    )
    print(
        "....add minimum renewable generation as: "
        f"{round(res_generation_share * 100)}% of total power load in {country}"
    )

    n.model.add_constraints(
        lhs,
        math_symbol,
        rhs,
        name=f"RE share of {round(res_generation_share * 100)}% in {country}",
    )


def fuel_supply_constraint(n: pypsa.Network, country: str, supply_limits: dict):
    """Add constraint on fuel supply limits for specific carriers in a country.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    country : str
        Country for which the constraint is applied.
    supply_limits : dict
        Dictionary with fuel carriers as keys and their corresponding supply limits.
    """
    for carrier in supply_limits:
        supply_gen = n.generators[
            (n.generators.country == country) & (n.generators.carrier == carrier)
        ].index
        rhs = supply_limits.get(carrier)
        lhs = (
            n.model["Generator-p"]
            .loc[:, supply_gen]
            .mul(n.snapshot_weightings.generators)
            .sum("name")
            .sum()
        )
        print(f"....add a supply limit for {carrier} in {country}")
        n.model.add_constraints(lhs <= rhs, name=f"supply_limit_{carrier}_{country}")


def add_energy_independence_constraint(
    n: pypsa.Network, country: str, ei_frac: float, pe_con_frac: dict
):
    """Add constraint to ensure a certain level of energy independence.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    country : str
        Country for which the constraint is applied.
    ei_frac : float
        Fraction of energy independence to be enforced.
    pe_con_frac : dict
        Dictionary with energy carriers as keys and their corresponding primary energy
        conversion factors.
    """
    print(f"....adding energy independence constraint for {country}: {ei_frac}")

    # Theoretical fuel supply plants (e.g., Oil, Gas, Biomass)
    # Get the indices of generators that have "SUPPLY" in their type
    fs_gen = n.generators[
        (n.generators.type.str.contains("SUPPLY")) & (n.generators.country == country)
    ].index
    # Filter out the import fuel supply generators (those containing "-IMP")
    fs_imp_gen = fs_gen[fs_gen.str.contains("-IMP")]  # Imported fuel generators
    # Get the local generators by excluding the import fuel supply generators
    fs_loc_gen = [ele for ele in fs_gen if ele not in fs_imp_gen]  # local generators

    # Get var and weights (weights are per snapshot, not per asset)
    gen_var = n.model["Generator-p"]
    weight_gen = n.snapshot_weightings["objective"]
    # Primary energy import (for imported fossil generators)
    gen_var_imp = gen_var.loc[:, fs_imp_gen]
    pe_imp = (weight_gen * gen_var_imp).sum().sum()

    # Primary energy local (for local fossil generators)
    gen_var_loc = gen_var.loc[:, fs_loc_gen]
    pe_loc = (weight_gen * gen_var_loc).sum().sum()

    # Fossil-free Generators (e.g., Solar, Wind, Hydro, Geothermal)
    for c in ["Generator", "StorageUnit"]:
        df = n.components[c].static
        if df.empty:
            continue
        p_gen = "p" if c != "StorageUnit" else "p_dispatch"
        # Get var and weights (weights are per snapshot, not per asset)
        gen_var = n.model[f"{c}-{p_gen}"]
        weight_gen = n.snapshot_weightings["objective"]
        for res in ["Solar", "Wind", "Geothermal", "Water"]:
            # Local generators
            res_gen_loc = df[
                (df.country == country)
                & (df.carrier == res)
                & ~(df.index.str.contains("-IMP"))
            ].index
            if not res_gen_loc.empty:
                pe_loc += (
                    (weight_gen * gen_var.loc[:, res_gen_loc] * pe_con_frac[res])
                    .sum()
                    .sum()
                )
            # Imported generators
            res_gen_imp = df[
                (df.country == country)
                & (df.carrier == res)
                & (df.index.str.contains("-IMP"))
            ].index
            if not res_gen_imp.empty:
                pe_imp += (
                    (weight_gen * gen_var.loc[:, res_gen_imp] * pe_con_frac[res])
                    .sum()
                    .sum()
                )
            # Add PE conversion faction to pypsa components
            combined_gen = res_gen_loc.union(res_gen_imp)
            df.loc[combined_gen, "pe_factor"] = pe_con_frac.get(res)

    # Final equation
    lhs = (1 - ei_frac) * pe_loc - ei_frac * pe_imp
    rhs = 0

    n.model.add_constraints(
        lhs,
        ">=",
        rhs,
        f"Energy Independence Constraint of >= {ei_frac} for {country}",
    )


def add_maximum_power_generation_constraint(
    n: pypsa.Network, country: str, year: int, gen_dict: dict
):
    """Add constraint on maximum generation per techology, country and year.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    country : str
        Country for which the constraint is applied.
    year: int
        The year of optimization for which the constraint is applied.
    gen_dict : dictionary
        Maximum generation (TWh) of each technology per each modelling year.
    """
    weight_da = xr.DataArray(
        n.snapshot_weightings["objective"],
        dims="snapshot",
        coords={"snapshot": n.snapshots},
    )

    for gen_type in gen_dict.keys():
        if year in gen_dict[gen_type].keys():
            lhs = 0
            for c in ["Generator", "StorageUnit", "Link"]:
                df = n.components[c].static
                p_gen = "p" if c != "StorageUnit" else "p_dispatch"
                bus_name = "bus1" if c == "Link" else "bus"

                if not df.empty:
                    gen_index = df[
                        (df.country == country)
                        & (df.type == gen_type)
                        & (df[bus_name].str.contains("HVELEC"))
                    ].index

                    if gen_index.empty:
                        continue

                    # Get var and weights
                    gen_var = n.model[f"{c}-{p_gen}"].loc[:, gen_index]

                    if c == "Link":
                        eff = xr.DataArray(
                            df.loc[gen_index, "efficiency"],
                            dims="name",
                            coords={"name": gen_index},
                        )
                        lhs += (gen_var * eff * weight_da).sum("snapshot").sum("name")
                    else:
                        lhs += (gen_var * weight_da).sum("snapshot").sum("name")

            # rhs = maximum generation from gen_dict in converted from TWh to MWh
            total_gen = gen_dict[gen_type][year]
            rhs = total_gen * 1e6

            print(
                "....adding maximum power generation constraint: "
                f"{gen_type} - {total_gen} TWh "
                f"in {country} in {year}"
            )

            n.model.add_constraints(
                lhs, "<=", rhs, name=f"max_generation_{gen_type}_{country}_{year}"
            )


def add_ramp_costs(n: pypsa.Network, country: str, technologies: list):
    """Add ramp-up and ramp-down costs of selected technologies to the objective.

    Ramping of each asset is split into non-negative ramp-up and ramp-down
    variables: ramp_up(t) - ramp_down(t) = P(t) - P(t-1), for t = 1, ..., T-1.
    P is the power output, i.e. p for Generators and p * efficiency (output at bus1)
    for Links. Ramp costs (currency/MW) are the ramp_up_cost and ramp_down_cost
    attributes of the assets (from technologies.csv), weighted by the objective
    snapshot weightings.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the ramp costs will be applied.
    country : str
        Country for which the ramp costs are applied.
    technologies : list
        Technology types (e.g. ["SubC", "SupC", "CCGT"]) to which ramp costs apply.
    """
    # ramping snapshots: t = 1, ..., T-1
    snapshots = n.snapshots[1:]
    weightings = xr.DataArray(
        n.snapshot_weightings["objective"].loc[snapshots],
        dims="snapshot",
        coords={"snapshot": snapshots},
    )

    for c in ["Generator", "Link"]:
        df = n.components[c].static
        missing_cols = set(RAMP_COST_COLUMNS).difference(df.columns)
        if missing_cols:
            raise KeyError(
                f"{c}s have no {sorted(missing_cols)} attributes. Please add them to "
                "technologies.csv and rebuild the network to use ramp costs."
            )
        df = df[
            (df.country == country)
            & (df.type.isin(technologies))
            & ((df.p_nom > 0) | df.p_nom_extendable)
        ]
        costs = df[RAMP_COST_COLUMNS].fillna(0)
        costs = costs[(costs > 0).any(axis=1)].rename_axis("name")
        if costs.empty:
            continue
        assets = costs.index

        # Power output: p for Generators and p * efficiency for Links
        p = n.model[f"{c}-p"].sel(name=assets)
        if c == "Link":
            p = p * xr.DataArray(df.loc[assets, "efficiency"])

        ramp_up = n.model.add_variables(
            lower=0,
            coords=[snapshots, assets],
            name=f"{c}-ramp_up-{country}",
        )
        ramp_down = n.model.add_variables(
            lower=0,
            coords=[snapshots, assets],
            name=f"{c}-ramp_down-{country}",
        )
        # diff keeps the first snapshot, so restrict it to t = 1, ..., T-1
        n.model.add_constraints(
            ramp_up - ramp_down == p.diff("snapshot").sel(snapshot=snapshots),
            name=f"{c}-ramp_definition-{country}",
        )

        n.model.objective += (
            ramp_up * xr.DataArray(costs["ramp_up_cost"]) * weightings
        ).sum() + (ramp_down * xr.DataArray(costs["ramp_down_cost"]) * weightings).sum()
        print(
            f"....adding ramp costs for {len(assets)} {c}s "
            f"of types {sorted(df.loc[assets, 'type'].unique())} in {country}"
        )


def add_capacity_reserve(n: pypsa.Network, epsilon_load: float, country: str):
    """Add a capacity reserve: enough firm capacity for covering the peak load.

    The firm capacity (capacity x `capacity_reserve_factor` of each asset) must be at
    least (1 + `epsilon_load`) times the highest electricity load of the year.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    epsilon_load : float
        Margin above the peak load.
    country : str
        Country for which the constraint is applied.
    """
    # a component type without any asset with these columns would make the code fail
    for c in ["Generator", "StorageUnit", "Link"]:
        n.components[c].static["capacity_reserve_factor"] = n.components[c].static.get(
            "capacity_reserve_factor", 0.0
        )
        n.components[c].static["country"] = n.components[c].static.get("country", "")

    _add_capacity_reserve_constraint(n, epsilon_load, country)


def add_operational_reserve(
    n: pypsa.Network,
    epsilon_load: float,
    epsilon_vre: float,
    contingency: float,
    country: str,
):
    """Add an operational reserve: enough spare capacity in every snapshot.

    In each snapshot, the reserve that assets keep free (up to
    `operational_reserve_factor` of their capacity) must cover a share of the load, a
    share of the renewable output and a fixed contingency.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    epsilon_load : float
        Share of the load that must be covered by reserve.
    epsilon_vre : float
        Share of the variable renewable output that must be covered by reserve.
    contingency : float
        Fixed reserve in MW, e.g. the size of the largest power plant.
    country : str
        Country for which the constraint is applied.
    """
    # a component type without any asset with these columns would make the code fail
    for c in ["Generator", "StorageUnit", "Link"]:
        n.components[c].static["operational_reserve_factor"] = n.components[
            c
        ].static.get("operational_reserve_factor", 0.0)
        n.components[c].static["country"] = n.components[c].static.get("country", "")

    for c in ["Generator", "StorageUnit", "Link"]:
        df = n.components[c].static
        # select index of the components
        reserve_assets = df.query("operational_reserve_factor > 0").index
        # define linopy variables for reserve
        try:
            n.model.add_variables(
                0, np.inf, coords=[n.snapshots, reserve_assets], name=f"{c}-r"
            )
        except ValueError:
            # Skip if component reserve variables are already added
            continue

    # add constraints
    _add_operational_reserve_constraint(
        n, epsilon_load, epsilon_vre, contingency, country
    )
    _update_capacity_constraint_non_link(n, country)
    _update_capacity_constraint_links(n, country)
    _update_storage_reserve_constraint(n, country)


def _add_capacity_reserve_constraint(n: pypsa.Network, ep_load: float, country: str):
    """Add the capacity reserve as a fraction above the peak load.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    ep_load : float
        Fraction of the total load considered as reserve.
    country : str
        Country for which the constraint is applied.
    """
    print(f"....adding capacity reserve for {country}")
    fix_cap = 0
    lhs = 0
    for c in ["Generator", "StorageUnit", "Link"]:
        fix_i = (
            n.components[c]
            .static.query("not p_nom_extendable & capacity_reserve_factor > 0")
            .loc[lambda df: df["country"] == country]
            .index
        )
        ext_i = (
            n.components[c]
            .static.query("p_nom_extendable & capacity_reserve_factor > 0")
            .loc[lambda df: df["country"] == country]
            .index
        )
        capacity_reserve_factor = xr.DataArray(
            n.components[c]
            .static.loc[ext_i, "capacity_reserve_factor"]
            .rename({f"{c}": f"{c}-ext"})
        )
        if not fix_i.empty:
            if c == "Link":
                fix_cap += (
                    n.components[c]
                    .static.loc[
                        fix_i, ["capacity_reserve_factor", "p_nom", "efficiency"]
                    ]
                    .prod(axis=1)
                    .sum()
                )
            else:
                fix_cap += (
                    n.components[c]
                    .static.loc[fix_i, "capacity_reserve_factor"]
                    .mul(n.components[c].static.loc[fix_i, "p_nom"])
                ).sum()

        if not ext_i.empty:
            eff = None
            if c == "Link":
                eff = xr.DataArray(
                    n.components[c].static.loc[ext_i, "efficiency"],
                    coords={"name": ext_i},
                    dims=["name"],
                )
            lhs += (
                n.model.variables[f"{c}-p_nom"].sel(name=ext_i)
                * capacity_reserve_factor
                * (eff if eff is not None else 1)
            ).sum("name")

    # rhs = (1+ep_load) * peak load - fix_cap
    load_id = n.loads[
        (n.loads.carrier == "Electricity") & (n.loads.country == country)
    ].index
    peak_load = (
        n.get_switchable_as_dense("Load", "p_set").loc[:, load_id].sum(axis=1).max()
    )
    rhs = (1 + ep_load) * peak_load - fix_cap

    n.model.add_constraints(lhs, ">=", rhs, name=f"capacity_reserve_{country}")


def _add_operational_reserve_constraint(
    n: pypsa.Network,
    ep_load: float,
    ep_vre: float,
    cont: int,
    country: str,
):
    """Add the operational reserve requirement for each snapshot.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    ep_load : float
        Share of the load that must be covered by reserve.
    ep_vre : float
        Share of the variable renewable output that must be covered by reserve.
    cont : int
        Fixed contingency in MW.
    country : str
        Country for which the constraint is applied.
    """
    print(f"....adding operational reserve for {country}")

    # select index of generators and links
    # ------ LHS----------------------------------------------
    # First get all variable parts of the equation to the left-hand-side (lhs)
    # lhs = reserve * dr factors - ep_vres * sum_g (CF*G)
    # reserve margin of asset g at time t
    lhs = 0
    for c in ["Generator", "StorageUnit", "Link"]:
        df = n.components[c].static
        # select index of the components
        reserve_asset_indexes = (
            df.query("operational_reserve_factor > 0")
            .loc[lambda df: df["country"] == country]
            .index
        )
        assets_reserve = n.model[f"{c}-r"].loc[:, reserve_asset_indexes]
        operational_reserve_factor = xr.DataArray(
            df.loc[reserve_asset_indexes, "operational_reserve_factor"]
        )
        assets_summed_reserve = (assets_reserve * operational_reserve_factor).sum(
            "name"
        )
        # add total reserve of the component to the lhs
        lhs += assets_summed_reserve
    # subtract share of extendable renewable capacities
    ext_i = (
        n.generators[n.generators.country == country].query("p_nom_extendable").index
    )
    vres_i = n.generators[n.generators.country == country].index.intersection(
        n.generators_t.p_max_pu.columns
    )
    if not ext_i.empty and not vres_i.empty:
        # intersection of VRES and extendable generators
        vres_ext = vres_i.intersection(ext_i)

        if not vres_ext.empty:
            # capacity factor CF: DataFrame (snapshots x generators)
            # -> DataArray (snapshot, name)
            cf_df = n.generators_t.p_max_pu[vres_ext]  # pandas DataFrame
            capacity_factor_ext = xr.DataArray(
                cf_df.values,
                coords={"snapshot": cf_df.index, "name": cf_df.columns},
                dims=("snapshot", "name"),
            )

            # capacities of VRES: linopy/xarray variable with dim "name"
            p_nom_vres = n.model["Generator-p_nom"].sel(name=vres_ext)

            # broadcast over snapshot, sum over generators
            lhs += (p_nom_vres * (-ep_vre * capacity_factor_ext)).sum("name")

    # minus the electricity going to storage
    store_links = n.links[
        (n.links.country == country)
        & (n.links.type.str.contains("STORE"))
        & (n.links.carrier == "Electricity")
    ].index
    storageunits_id = n.storage_units[
        (n.storage_units.country == country)
        & (n.storage_units.carrier == "Electricity")
    ].index
    if not store_links.empty:
        storage_load = n.model["Link-p"].loc[:, store_links]
        store_eff = xr.DataArray(n.links.loc[store_links, "efficiency"])
        lhs += (-storage_load.mul(store_eff)).sum("name")
    if not storageunits_id.empty:
        su_store = n.model["StorageUnit-p_store"].loc[:, storageunits_id]
        lhs += (-su_store).sum("name")

    # ------------- RHS -------------------------------------------------
    # ------------- Generators
    # Right-hand-side (rhs) all terms which do not depend on variables

    # Total electricity demand per t summed over all buses
    load_id = n.loads[
        (n.loads.carrier == "Electricity") & (n.loads.country == country)
    ].index
    demand = n.get_switchable_as_dense("Load", "p_set").loc[:, load_id].sum(axis=1)

    # VRES potential of non extendable generators
    capacity_factor_fix = n.generators_t.p_max_pu[vres_i.difference(ext_i)]
    renewable_capacity_fix = n.generators.p_nom[vres_i.difference(ext_i)]
    potential = (capacity_factor_fix * renewable_capacity_fix).sum(axis=1)
    rhs = ep_load * demand + ep_vre * potential + cont
    n.model.add_constraints(lhs, ">=", rhs, name=f"operational_reserve_{country}")


def _update_capacity_constraint_non_link(n: pypsa.Network, country: str):
    """Update capacity constraints for non-link components.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    country : str
        Country for which the constraint is applied.
    """
    for c in ["Generator", "StorageUnit"]:
        print(f"....updating capacity constraint for {c.lower()}s in {country}")
        df = n.components[c].static
        p_gen = "p" if c != "StorageUnit" else "p_dispatch"
        # select index of the components
        reserve_asset_indices, ext_i, fix_i = __get_reserve_asset_indices(df, country)
        if reserve_asset_indices.empty:
            continue
        dispatch = n.model[f"{c}-{p_gen}"].loc[:, reserve_asset_indices]
        reserve = n.model[f"{c}-r"].loc[:, reserve_asset_indices]
        # Get p_max_pu
        p_max_pu = n.get_switchable_as_dense(c, "p_max_pu")

        if not ext_i.empty:
            capacity_variable = n.model[f"{c}-p_nom"].sel(name=ext_i)

            # align everything on axis=1 (asset name)
            lhs = (
                dispatch.loc[:, ext_i]
                + reserve.loc[:, ext_i]
                - (p_max_pu.loc[:, ext_i] * capacity_variable)
            )
            # variable assets constraint
            n.model.add_constraints(
                lhs,
                "<=",
                0,
                name=f"updated_capacity_constraint_{c.lower()}s_ext_{country}",
            )
        if not fix_i.empty:
            # fix assets
            capacity_fixed = df["p_nom"].loc[fix_i]
            lhs = dispatch.loc[:, fix_i] + reserve.loc[:, fix_i]
            rhs = p_max_pu.loc[:, fix_i].mul(capacity_fixed)
            # fix assets constraint
            n.model.add_constraints(
                lhs,
                "<=",
                rhs,
                name=f"updated_capacity_constraint_{c.lower()}s_fix_{country}",
            )


def _update_capacity_constraint_links(n: pypsa.Network, country: str):
    """Update capacity constraints for link components.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    country : str
        Country for which the constraint is applied.
    """
    print(f"....updating capacity constraint for links in {country}")
    df = n.components["Link"].static
    # select index of the components
    reserve_asset_indices, ext_i, fix_i = __get_reserve_asset_indices(df, country)
    if reserve_asset_indices.empty:
        return
    dispatch = n.model["Link-p"].loc[:, reserve_asset_indices]
    reserve = n.model["Link-r"].loc[:, reserve_asset_indices]
    # Get operational_reserve_factor and efficiencies of links
    eff = xr.DataArray(
        df.loc[reserve_asset_indices, "efficiency"],
        coords={"name": reserve_asset_indices},
        dims=["name"],
    )
    # Get p_max_pu
    p_max_pu = n.get_switchable_as_dense("Link", "p_max_pu")
    if not ext_i.empty:
        # variable assets
        capacity_variable = n.model["Link-p_nom"].sel(name=ext_i)
        lhs = (
            dispatch.loc[:, ext_i].mul(eff.loc[ext_i])
            + reserve.loc[:, ext_i]
            - capacity_variable.mul(p_max_pu.loc[:, ext_i]).mul(eff.loc[ext_i])
        )
        # variable assets constraint
        n.model.add_constraints(
            lhs, "<=", 0, name=f"updated_capacity_constraint_links_ext_{country}"
        )
    if not fix_i.empty:  # fix assets
        capacity_fixed = df["p_nom"].loc[fix_i]
        lhs = dispatch.loc[:, fix_i].mul(eff.loc[fix_i]) + reserve.loc[:, fix_i]
        rhs = p_max_pu.loc[:, fix_i].mul(capacity_fixed).mul(eff.loc[fix_i])
        # fix assets constraint
        n.model.add_constraints(
            lhs, "<=", rhs, name=f"updated_capacity_constraint_links_fix_{country}"
        )


def _update_storage_reserve_constraint(n: pypsa.Network, country: str):
    """Update state of charge constraint for storage assets.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object to which the constraint will be applied.
    country : str
        Country for which the constraint is applied.
    """
    print(f"....updating state of charge constraint for storage assets in {country}")
    # constraining soc for StorageUnit components
    df = n.components["StorageUnit"].static
    reserve_asset_indexes = (
        df.query("operational_reserve_factor > 0")
        .loc[lambda df: df["country"] == country]
        .index
    )
    if not reserve_asset_indexes.empty:
        assets_reserve = n.model["StorageUnit-r"].loc[:, reserve_asset_indexes]
        assets_soc = n.model["StorageUnit-state_of_charge"].loc[
            :, reserve_asset_indexes
        ]
        # lhs = (reserve of asset g at time t * operational_reserve_factor)
        # - (0.25 * state of charge of asset g at time t)
        lhs = assets_reserve - assets_soc.mul(0.25)
        n.model.add_constraints(
            lhs, "<=", 0, name=f"updated_soc_constraint_storage_units_{country}"
        )

    # constraining soc for links plus store buses
    df = n.components["Link"].static
    reserve_asset_indexes = (
        df.query('operational_reserve_factor > 0 & carrier == "Electricity"')
        .loc[lambda df: df["country"] == country]
        .index
    )
    if not reserve_asset_indexes.empty:
        assets_reserve = n.model["Link-r"].loc[:, reserve_asset_indexes]
        # Calculate storage bus cumulative reserve variables
        storage_buses = df["bus0"].loc[reserve_asset_indexes]
        bus_reserve = (
            assets_reserve.groupby(storage_buses.to_xarray())
            .sum()
            .rename({"bus0": "bus"})
        )
        # Get state of charge variables
        store_asset_indexes = n.stores[
            (n.stores.bus.isin(storage_buses)) & (n.stores.country == country)
        ].index
        store_asset_soc = (
            n.model["Store-e"]
            .sel(name=store_asset_indexes)
            .groupby(n.stores.loc[store_asset_indexes, "bus"].to_xarray())
            .sum()
        )
        # lhs = (sum_g,h reserve(g,h,t) * operational_reserve_factor of asset g at
        # bus h)
        # - (0.25 * sum_s,h soc(s,h,t) of store s at bus h)
        lhs = bus_reserve - store_asset_soc.mul(0.25)
        n.model.add_constraints(
            lhs, "<=", 0, name=f"updated_soc_constraint_storage_links_{country}"
        )


def __get_reserve_asset_indices(df: pd.DataFrame, country: str) -> pd.Index:
    """Filter reserve assets from n.components[c].static.

    Parameters
    ----------
    df : pd.DataFrame
        n.components[c].static with c is pypsa component
    country : str
        Country for which the constraint is applied.

    Returns
    -------
    pd.Index
        Indices for all reserve assets, the extendable ones and the fixed ones.
    """
    reserve_indices = (
        df.query("operational_reserve_factor > 0")
        .loc[lambda df: df["country"] == country]
        .index
    )
    ext_indices = (
        df.query("p_nom_extendable").loc[lambda df: df["country"] == country].index
    )
    ext_i = reserve_indices.intersection(ext_indices)
    fix_i = reserve_indices.difference(ext_i)
    return reserve_indices, ext_i, fix_i


def __get_asset_indices(df: pd.DataFrame) -> pd.Index:
    """Filter reserve assets from n.components[c].static.

    Parameters
    ----------
    df : pd.DataFrame
        n.components[c].static with c is pypsa component

    Returns
    -------
    pd.Index
        Indices for the extendable ones and the fixed ones.
    """
    ext_i = df.query("p_nom_extendable").index
    fix_i = df.index.difference(ext_i)
    return ext_i, fix_i
