# SPDX-FileCopyrightText: PyPSA-SPICE Developers

# SPDX-License-Identifier: GPL-2.0-or-later

"""Tests for build_skeleton and for input_consistency_check on its files."""

from pathlib import Path

import pandas as pd
import pytest
import yaml
from build_skeleton import build_skeleton  # from scripts/, see pyproject.toml
from input_consistency_check import (
    PLACEHOLDER,
    check_inputs,
    find_problems,
    find_skeleton_columns,
    read_input_tables,
)

# ------------------------------------- TEST SETUP -------------------------------------
ROOT = Path(__file__).resolve().parents[1]

# Test settings, used in load_test_config() and in the checks
TEST_DATA_FOLDER = "test_data"
TEST_PROJECT = "test_project"
TEST_SCENARIO = "scenario_01"
TEST_YEARS = [2025, 2027, 2033]
TEST_CURRENCY = "EUR"
# Files that the input_consistency_check tests change
GENERATORS = f"{TEST_SCENARIO}/power/power_generators.csv"
BUSES = f"{TEST_SCENARIO}/power/buses.csv"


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


@pytest.fixture(name="data_root", scope="module")
def fixture_data_root(tmp_path_factory):
    """Build one test project and return the folder that contains it.

    Built once and shared by all tests, because building takes a few seconds.
    Only use it in tests that read the files; tests that change files must build their
    own project, or change the copies from the tables fixture.
    """
    data_root = tmp_path_factory.mktemp("data")
    build_skeleton(configurations=load_test_config(), data_root=str(data_root))
    return str(data_root)


@pytest.fixture(name="skeleton_tables", scope="module")
def fixture_skeleton_tables(data_root):
    """Return the CSV tables of the shared test project, by path in the input folder."""
    return read_input_tables(load_test_config(), data_root)


@pytest.fixture(name="tables")
def fixture_tables(skeleton_tables):
    """Return a copy of the shared test project tables, which a test may change."""
    return {name: df.copy() for name, df in skeleton_tables.items()}


@pytest.fixture(name="skeleton", scope="module")
def fixture_skeleton():
    """Return the columns of each file that build_skeleton creates."""
    return find_skeleton_columns(load_test_config())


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


# ------------------------------- INPUT CONSISTENCY CHECK ------------------------------
def fill_in(tables, skeleton):
    """Replace all "Please fill here" cells with valid values, as a user would."""
    for name, file_columns in skeleton.items():
        df = tables[name]
        # Columns that don't take numbers first, then numbers in all other cells
        for column in file_columns["fill"]:
            if column.endswith("_extendable"):
                df[column] = df[column].replace(PLACEHOLDER, "TRUE")
            elif column == "source":
                df[column] = df[column].replace(PLACEHOLDER, "Agora Energiewende")
        tables[name] = df.replace(PLACEHOLDER, "1.5")
    return tables


def test_new_skeleton_only_needs_filling(data_root, skeleton_tables):
    """A new skeleton has no errors, only cells that are not filled yet.

    The check covers the years, currency, regions, buses and names of the new files.
    """
    errors, unfilled = check_inputs(load_test_config(), data_root=data_root)

    assert not errors, errors
    unfilled_files = {message.split(":")[0] for message in unfilled}
    assert GENERATORS in unfilled_files
    assert "global_input/power_plant_costs.csv" in unfilled_files

    # The check only compares the currency of the cost columns that exist, so check
    # that each cost file has exactly one CAPEX, FOM and VOM column
    for costs in ["power_plant_costs.csv", "storage_costs.csv"]:
        df = skeleton_tables[f"global_input/{costs}"]
        for cost in ["cap", "fom", "vom"]:
            columns = [
                column for column in df.columns if column.startswith(f"{cost}__")
            ]
            assert len(columns) == 1, f"{costs}: {cost} columns are {columns}"


def test_filled_inputs_pass(tables, skeleton):
    """Filled-in inputs pass, also with deleted rows and 1/0 in *_extendable columns."""
    tables = fill_in(tables, skeleton)
    tables[GENERATORS] = tables[GENERATORS].iloc[::2].reset_index(drop=True)
    tables[GENERATORS]["p_nom_extendable"] = "0"

    problems = find_problems(tables, skeleton, load_test_config()["base_configs"])

    assert problems == ([], [])


def test_mistakes_are_errors(tables, skeleton):
    """Each kind of mistake is reported as an error."""
    tables = fill_in(tables, skeleton)
    costs = "global_input/power_plant_costs.csv"
    generators = tables[GENERATORS]
    generators.loc[0, "p_nom"] = "about 100"
    generators.loc[1, "bus"] = "XY_SO_TYPO"
    tables[GENERATORS] = pd.concat([generators, generators.tail(1)]).drop(
        columns="p_nom_max_2027"
    )
    tables[costs] = tables[costs].rename(columns={"cap__eur_mw": "cap__usd_mw"})
    tables[BUSES] = tables[BUSES][tables[BUSES]["node"] != "XY_SO"]
    loads = f"{TEST_SCENARIO}/power/loads.csv"
    tables[loads] = tables[loads].drop(index=0)  # one load misses a year

    errors, _ = find_problems(tables, skeleton, load_test_config()["base_configs"])

    expected = [
        "about 100",  # text in a number column
        "columns missing: ['p_nom_max_2027']",
        "1 entry misses years from base_config.yaml",
        "cap__usd_mw",  # cost column in another currency
        "no buses for node ['XY_SO']",
        "XY_SO_TYPO",  # bus that isn't defined
        "name appears more than once",
    ]
    for text in expected:
        assert any(text in error for error in errors), f"{text!r} not in {errors}"
