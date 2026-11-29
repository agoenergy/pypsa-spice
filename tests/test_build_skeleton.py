# SPDX-FileCopyrightText: PyPSA-SPICE Developers

# SPDX-License-Identifier: GPL-2.0-or-later

"""Tests for the input files created by build_skeleton."""

from pathlib import Path

import pandas as pd
import pytest
import yaml
from build_skeleton import build_skeleton  # from scripts/, see pyproject.toml

# ------------------------------------- TEST SETUP -------------------------------------
ROOT = Path(__file__).resolve().parents[1]

# Test settings, used in load_test_config() and in the checks
TEST_DATA_FOLDER = "test_data"
TEST_PROJECT = "test_project"
TEST_SCENARIO = "scenario_01"
TEST_YEARS = [2025, 2027, 2033]
TEST_CURRENCY = "EUR"


def input_folder(data_root):
    """Return the input folder of the test project inside data_root."""
    return Path(data_root) / TEST_DATA_FOLDER / TEST_PROJECT / "input"


def load_test_config():
    """Load base_config.yaml and replace the project, regions, years and currency.

    Countries and regions are deliberately not in alphabetical order, so the tests catch
    code that relies on their order.
    """
    with open(ROOT / "base_config.yaml", encoding="utf-8") as file:
        config = yaml.safe_load(file)
    config["path_configs"]["data_folder_name"] = TEST_DATA_FOLDER
    config["path_configs"]["project_name"] = TEST_PROJECT
    config["path_configs"]["input_scenario_name"] = TEST_SCENARIO
    config["base_configs"]["regions"] = {"YZ": ["NR", "CE"], "XY": ["SO", "CE"]}
    config["base_configs"]["years"] = TEST_YEARS
    config["base_configs"]["currency"] = TEST_CURRENCY
    return config


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    """Build one test project and return its input folder.

    Built once and shared by all tests, because building takes a few seconds.
    Only use it in tests that read the files; tests that change files must build their
    own project.
    """
    data_root = tmp_path_factory.mktemp("data")
    build_skeleton(configurations=load_test_config(), data_root=str(data_root))
    return input_folder(data_root)


def scenario_files(project):
    """Return all CSV files of the test scenario; fail if there are none."""
    files = sorted(project.glob(f"{TEST_SCENARIO}/*/*.csv"))
    assert files, "no CSV files found in the test scenario"
    return files


# ------------------------------------ NEW PROJECT -------------------------------------
def test_files_are_consistent(project):
    """Buses are unique and exist, node and country match the bus, names are unique."""
    # Every bus is defined only once, across all buses.csv files
    bus_files = project.glob(f"{TEST_SCENARIO}/*/buses.csv")
    bus_rows = pd.concat(pd.read_csv(file) for file in bus_files)
    duplicates = bus_rows.loc[bus_rows["bus"].duplicated(), "bus"].tolist()
    assert not duplicates, f"buses defined more than once: {duplicates}"

    all_buses = set(bus_rows["bus"])
    for file in scenario_files(project):
        df = pd.read_csv(file)

        # Every bus used in all CSV files is defined in buses.csv
        for column in ["bus", "bus0", "bus1", "bus2", "bus3"]:
            if column in df.columns:
                unknown = set(df[column].dropna()) - all_buses
                message = f"{file.name}: {column} has buses not in buses.csv: {unknown}"
                assert not unknown, message
                # Only bus2 and bus3 are optional; all other buses must be filled
                if column in ["bus", "bus0", "bus1"]:
                    assert df[column].notna().all(), f"{file.name}: empty {column}"

        # The node and the country match the bus name
        for column in ["node", "country"]:
            if column in df.columns and "bus" in df.columns:
                for value, bus in zip(df[column], df["bus"]):
                    message = f"{file.name}: bus {bus} does not belong to {value}"
                    assert bus.startswith(value + "_"), message

        # No name appears twice; files with a year column have one row per year
        for column in ["name", "link", "store"]:
            if column in df.columns:
                keys = [column, "year"] if "year" in df.columns else [column]
                duplicates = df.loc[df.duplicated(keys), column].tolist()
                assert not duplicates, f"{file.name}: duplicate {column} {duplicates}"


def test_scenario_files_use_config_years(project):
    """The years in the scenario files are exactly the years from the config.

    Years are either in column names (like p_nom_max_2025 in power_generators.csv) or
    in a "year" column (like in loads.csv).
    """
    for file in scenario_files(project):
        df = pd.read_csv(file)
        years = {int(column[-4:]) for column in df.columns if column[-4:].isdigit()}
        if "year" in df.columns:
            years |= set(df["year"])
        if not years:
            continue  # file without years, e.g. buses.csv

        # decommission_capacity.csv has no base year: plants are only decommissioned
        # in the years after the base year, so the first year is not expected in that
        # file.
        if file.name == "decommission_capacity.csv":
            expected = set(TEST_YEARS[1:])
        else:
            expected = set(TEST_YEARS)
        message = f"{file.name}: years are {sorted(years)}, expected {sorted(expected)}"
        assert years == expected, message


def test_cost_files_use_config_years_and_currency(project):
    """The cost files use the years and the currency from the config file."""
    for file in ["power_plant_costs.csv", "storage_costs.csv"]:
        df = pd.read_csv(project / "global_input" / file)
        years = sorted(df["year"].unique())
        message = f"{file}: years are {years}, expected {TEST_YEARS} from the config"
        assert years == TEST_YEARS, message

        # CAPEX, FOM and VOM each have one column in the currency, e.g. cap__eur_mw
        currency = TEST_CURRENCY.lower()
        for cost in ["cap", "fom", "vom"]:
            columns = [c for c in df.columns if c.startswith(cost + "__")]
            message = (
                f"{file}: {cost} columns are {columns}, expected unit is {currency}"
            )
            assert len(columns) == 1, message
            assert columns[0].startswith(f"{cost}__{currency}_"), message


# ---------------------------------- EXISTING PROJECT ----------------------------------
def read_all_files(folder):
    """Return the content of all files in folder as a dict {relative_path: content}.

    Example: {"power/buses.csv": "<content of power/buses.csv>", ...}
    """
    return {
        str(file.relative_to(folder)): file.read_text() for file in folder.rglob("*.*")
    }


def spice_up_files(folder):
    """Change all files in folder as if a user had spiced them up with their data."""
    for file in folder.rglob("*.*"):
        text = file.read_text()
        if file.suffix == ".csv":
            columns = len(text.splitlines()[0].split(","))
            added_line = ",".join(["spiced up by the user"] * columns)
        else:
            added_line = "# spiced up by the user"
        file.write_text(text + added_line + "\n")
    spiced_up_files = read_all_files(folder)
    assert spiced_up_files, f"no files found in {folder}"
    return spiced_up_files


def changed_files(before, after):
    """Return the names of the files whose content differs."""
    return [name for name in before if before[name] != after.get(name)]


def test_existing_scenario_is_not_overwritten(tmp_path):
    """Building the same scenario twice raises an error and keeps the files."""
    build_skeleton(configurations=load_test_config(), data_root=str(tmp_path))
    scenario_folder = input_folder(tmp_path) / TEST_SCENARIO
    spiced_up = spice_up_files(scenario_folder)

    # Building the same scenario again raises an error and does not overwrite the files.
    with pytest.raises(FileExistsError):
        build_skeleton(configurations=load_test_config(), data_root=str(tmp_path))

    # The files from the first build are still there and unchanged.
    changed = changed_files(spiced_up, read_all_files(scenario_folder))
    assert not changed, f"files overwritten: {changed}"


def test_new_scenario_keeps_global_files(tmp_path):
    """Adding a scenario to an existing project keeps its global input files."""
    # Build the first scenario and spice up its global input files.
    build_skeleton(configurations=load_test_config(), data_root=str(tmp_path))
    global_folder = input_folder(tmp_path) / "global_input"
    spiced_up = spice_up_files(global_folder)

    # Build a second scenario in the same project.
    config = load_test_config()
    config["path_configs"]["input_scenario_name"] = "scenario_02"
    build_skeleton(configurations=config, data_root=str(tmp_path))

    # The new scenario is created and the global input files are unchanged.
    assert (input_folder(tmp_path) / "scenario_02" / "power" / "buses.csv").exists()
    changed = changed_files(spiced_up, read_all_files(global_folder))
    assert not changed, f"global files overwritten: {changed}"
