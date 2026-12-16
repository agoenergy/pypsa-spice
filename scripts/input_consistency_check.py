# SPDX-FileCopyrightText: PyPSA-SPICE Developers

# SPDX-License-Identifier: GPL-2.0-or-later

"""Check that the input files of a scenario match base_config.yaml and are filled in.

Run it after ``build_skeleton`` and again after filling in the CSV files:

    snakemake -c1 input_consistency_check

It checks the global input files and the files of the scenario set in
``base_config.yaml`` (``path_configs``) and logs two kinds of problems:

- errors: the files don't match ``base_config.yaml`` (years, currency, regions), buses
  are missing, names are duplicated, or a cell that should hold a number holds text.
- not filled yet: cells that still hold "Please fill here" or are empty.

The columns that must be filled are the ones that ``build_skeleton`` fills with
"Please fill here". To find them, a reference skeleton is built from the same
configuration in a temporary folder.
"""

import json
import logging
import re
import tempfile
from pathlib import Path
from typing import Any

import pandas as pd
import yaml
from _helpers import configure_logging, mock_snakemake
from build_skeleton import build_skeleton

logger = logging.getLogger(__name__)

# Repository root, which contains base_config.yaml and the data folder
ROOT = Path(__file__).resolve().parents[1]

# Text that build_skeleton writes into cells the user still has to fill in
PLACEHOLDER = "Please fill here"
# Columns that refer to buses; only bus2 and bus3 may be empty
BUS_COLUMNS = ["bus", "bus0", "bus1", "bus2", "bus3"]
REQUIRED_BUS_COLUMNS = ["bus", "bus0", "bus1"]
# Columns that name a component and must be unique (per year, if there's a year column)
NAME_COLUMNS = ["name", "link", "store"]
# Fill-in columns that hold free text instead of numbers
TEXT_COLUMNS = ["source"]
# Values allowed in *_extendable columns (lower case); PyPSA reads 1/0 as True/False
BOOLEAN_VALUES = ["true", "false", "1", "0"]
# Cost columns include the currency, e.g. cap__eur_mw or fuel_cost__usd_mwh
COST_COLUMN = re.compile(r"^(cap|fom|vom|fuel_cost)__([a-z]+)_")
# Year columns in scenario files, e.g. p_nom_max_2030 or 2030 in decommission files
YEAR_COLUMN = re.compile(r"(?:^|_)(\d{4})$")
# Skeleton columns that the model doesn't read, so they may be missing
OPTIONAL_COLUMNS = {"global_input/renewables_technical_potential.csv": ["node"]}
# Scenario folders of the sectors, by the letter used in base_configs.sector
SECTOR_FOLDERS = {"i": "industry", "t": "transport"}
# Number of rows or cells shown in one message
MAX_EXAMPLES = 5
# Scenario name of the reference skeleton, replaced by the checked scenario's name
REFERENCE_SCENARIO = "reference_scenario"
# Skeleton columns by regions, years and currency, filled by find_skeleton_columns()
_SKELETON_CACHE: dict[str, dict[str, dict[str, list[str]]]] = {}


def input_folder(configurations: dict, data_root: str) -> Path:
    """Return the input folder of the project set in configurations."""
    paths = configurations["path_configs"]
    return Path(data_root) / paths["data_folder_name"] / paths["project_name"] / "input"


def read_input_tables(configurations: dict, data_root: str) -> dict[str, pd.DataFrame]:
    """Read the global input CSVs and the scenario CSVs as text.

    Parameters
    ----------
    configurations : dict
        Content of base_config.yaml.
    data_root : str
        Folder that contains the data sub-folders, e.g. "data".

    Returns
    -------
    dict[str, pd.DataFrame]
        Tables by path relative to the input folder, e.g. "scenario_01/power/buses.csv".
        All cells are strings; empty cells are "". Empty files give a table without
        columns.
    """
    folder = input_folder(configurations, data_root)
    scenario = configurations["path_configs"]["input_scenario_name"]
    files = sorted(folder.glob("global_input/*.csv")) + sorted(
        folder.glob(f"{scenario}/*/*.csv")
    )
    tables = {}
    for file in files:
        try:
            table = pd.read_csv(file, dtype=str, keep_default_na=False)
        except pd.errors.EmptyDataError:
            table = pd.DataFrame()  # reported by check_columns
        tables[file.relative_to(folder).as_posix()] = table
    return tables


def find_skeleton_columns(configurations: dict) -> dict[str, dict[str, list[str]]]:
    """Return the columns of each file that build_skeleton creates.

    Builds a reference skeleton from configurations in a temporary folder. The
    skeleton only depends on the regions, years and currency, so the result is kept
    for the rest of the process: the apps check again in about a second.

    Parameters
    ----------
    configurations : dict
        Content of base_config.yaml.

    Returns
    -------
    dict[str, dict[str, list[str]]]
        By path relative to the input folder: "columns" (all columns) and "fill"
        (the columns that hold "Please fill here", which users must fill).
    """
    base = configurations["base_configs"]
    key = json.dumps([base["regions"], base["years"], base["currency"]])
    if key not in _SKELETON_CACHE:
        # Build under fixed names, so the result fits any project and scenario
        # build_skeleton only reads path_configs and base_configs. A plain copy, as
        # Snakemake's config object can't be deep-copied.
        reference_config = {
            "path_configs": {
                **configurations["path_configs"],
                "data_folder_name": "reference",
                "project_name": "reference",
                "input_scenario_name": REFERENCE_SCENARIO,
            },
            "base_configs": json.loads(json.dumps(base)),
        }
        with tempfile.TemporaryDirectory() as reference_root:
            build_skeleton(configurations=reference_config, data_root=reference_root)
            reference = read_input_tables(reference_config, reference_root)
        _SKELETON_CACHE[key] = {
            name: {
                "columns": list(df.columns),
                "fill": list(df.columns[(df == PLACEHOLDER).any()]),
            }
            for name, df in reference.items()
        }

    # Name the scenario files after the checked scenario
    scenario = configurations["path_configs"]["input_scenario_name"]
    prefix = f"{REFERENCE_SCENARIO}/"
    return {
        (f"{scenario}/{name[len(prefix) :]}" if name.startswith(prefix) else name): {
            kind: list(columns) for kind, columns in file_columns.items()
        }
        for name, file_columns in _SKELETON_CACHE[key].items()
    }


def describe_rows(mask: pd.Series) -> str:
    """Return the CSV line numbers where mask is True, e.g. "rows 2, 5 and 3 more"."""
    # +2: one line for the header, and pandas counts from 0
    lines = [str(index + 2) for index in mask[mask].index]
    text = ", ".join(lines[:MAX_EXAMPLES])
    if len(lines) > MAX_EXAMPLES:
        text += f" and {len(lines) - MAX_EXAMPLES} more"
    return f"rows {text}"


def check_files_exist(
    tables: dict[str, pd.DataFrame], skeleton: dict[str, dict[str, list[str]]]
) -> list[str]:
    """Return an error for each file that build_skeleton creates but is missing."""
    return [f"{name}: file is missing" for name in skeleton if name not in tables]


def check_columns(
    tables: dict[str, pd.DataFrame], skeleton: dict[str, dict[str, list[str]]]
) -> list[str]:
    """Check that files keep the columns that build_skeleton creates.

    Extra columns are allowed, e.g. a base-year column in decommission_capacity.csv.
    """
    errors = []
    for name, df in tables.items():
        if df.columns.empty:
            errors.append(f"{name}: file is empty")
            continue
        optional = OPTIONAL_COLUMNS.get(name, [])
        missing = [
            column
            for column in skeleton[name]["columns"]
            if column not in df.columns and column not in optional
        ]
        if missing:
            errors.append(f"{name}: columns missing: {missing}")
    return errors


def check_years(
    tables: dict[str, pd.DataFrame],
    skeleton: dict[str, dict[str, list[str]]],
    years: list[int],
) -> list[str]:
    """Check that the years in the files are the years from base_config.yaml.

    In files with a "year" column (e.g. loads.csv, power_plant_costs.csv), every
    entry must have a row for each year; an entry is identified by the columns that
    build_skeleton doesn't ask to fill, e.g. country and powerplant_type. In all
    files, years in the year column and, in scenario files, at the end of column
    names (e.g. p_nom_max_2030) must be modelled years. Missing year columns are
    reported by check_columns().

    Parameters
    ----------
    tables : dict[str, pd.DataFrame]
        Tables from read_input_tables().
    skeleton : dict[str, dict[str, list[str]]]
        Columns by file, from find_skeleton_columns().
    years : list[int]
        Modelled years from base_config.yaml, e.g. [2025, 2030, 2035].

    Returns
    -------
    list[str]
        Error messages for entries with missing years and for unexpected years.
    """
    errors = []
    expected = {str(year) for year in years}
    for name, df in tables.items():
        found = set(df["year"]) if "year" in df.columns else set()
        # Hourly profiles in global_input have columns 0-8759, which aren't years
        if not name.startswith("global_input/"):
            found |= {
                match.group(1) for match in map(YEAR_COLUMN.search, df.columns) if match
            }
        unexpected = sorted(found - expected)
        if unexpected:
            errors.append(f"{name}: years not in base_config.yaml: {unexpected}")

        # Every entry has all years, e.g. each load or each technology's costs
        if "year" not in df.columns or df.empty:
            continue
        key_columns = [
            column
            for column in skeleton[name]["columns"]
            if column in df.columns
            and column != "year"
            and column not in skeleton[name]["fill"]
        ]
        if not key_columns:
            continue
        years_by_entry = df.groupby(key_columns)["year"].agg(set)
        incomplete = [
            f"{' / '.join(entry) if isinstance(entry, tuple) else entry}: "
            f"{sorted(expected - entry_years)}"
            for entry, entry_years in years_by_entry.items()
            if expected - entry_years
        ]
        if incomplete:
            more = len(incomplete) - MAX_EXAMPLES
            entries = (
                "1 entry misses"
                if len(incomplete) == 1
                else f"{len(incomplete)} entries miss"
            )
            errors.append(
                f"{name}: {entries} years from base_config.yaml, e.g. "
                f"{incomplete[:MAX_EXAMPLES]}"
                + (f" and {more} more" if more > 0 else "")
            )
    return errors


def check_currency(tables: dict[str, pd.DataFrame], currency: str) -> list[str]:
    """Check that all cost columns use the currency from base_config.yaml.

    Cost columns are cap__, fom__, vom__ and fuel_cost__ columns, e.g. cap__eur_mw.
    """
    errors = []
    for name, df in tables.items():
        for column in df.columns:
            match = COST_COLUMN.match(column)
            if match and match.group(2) != currency.lower():
                errors.append(
                    f"{name}: column {column} is not in {currency}, the currency in "
                    "base_config.yaml"
                )
    return errors


def check_regions(tables: dict[str, pd.DataFrame], regions: dict) -> list[str]:
    """Check that every country and node from base_config.yaml has buses.

    Parameters
    ----------
    tables : dict[str, pd.DataFrame]
        Tables from read_input_tables().
    regions : dict
        base_configs.regions from base_config.yaml, e.g. {"XY": ["NR", "CE"]}.

    Returns
    -------
    list[str]
        One error message per buses.csv file with missing countries or nodes.
    """
    errors = []
    expected = {
        "country": set(regions),
        "node": {
            f"{country}_{region}" for country in regions for region in regions[country]
        },
    }
    for name, df in tables.items():
        if not name.endswith("/buses.csv"):
            continue
        # Missing columns are reported by check_columns
        for column, values in expected.items():
            if column in df.columns:
                missing = sorted(values - set(df[column]))
                if missing:
                    errors.append(f"{name}: no buses for {column} {missing}")
    return errors


def check_buses(tables: dict[str, pd.DataFrame]) -> list[str]:
    """Check that buses are defined once and that every bus used is defined.

    Also checks that the required bus columns are filled, and that the node and
    country of each row match its bus (bus XY_NR_HVELEC belongs to XY and XY_NR).
    """
    errors = []
    # Every bus is defined only once, across all buses.csv files of the scenario
    defined = [
        df["bus"]
        for name, df in tables.items()
        if name.endswith("/buses.csv") and "bus" in df.columns
    ]
    all_buses = pd.concat(defined) if defined else pd.Series(dtype=str)
    duplicated = sorted(set(all_buses[all_buses.duplicated()]))
    if duplicated:
        errors.append(f"buses defined more than once in buses.csv: {duplicated}")
    all_buses = set(all_buses)

    for name, df in tables.items():
        # Every bus used is defined in a buses.csv file
        for column in BUS_COLUMNS:
            if column not in df.columns:
                continue
            empty = df[column] == ""
            if column in REQUIRED_BUS_COLUMNS and empty.any():
                errors.append(f"{name}: {column} is empty in {describe_rows(empty)}")
            unknown = sorted(set(df.loc[~empty, column]) - all_buses)
            if unknown:
                errors.append(f"{name}: {column} has buses not in buses.csv: {unknown}")

        # The node and the country match the bus name (empty buses reported above)
        if "bus" not in df.columns:
            continue
        for column in ["node", "country"]:
            if column in df.columns:
                mismatch = pd.Series(
                    [
                        bus != "" and not bus.startswith(f"{value}_")
                        for value, bus in zip(df[column], df["bus"])
                    ],
                    index=df.index,
                    dtype=bool,
                )
                if mismatch.any():
                    errors.append(
                        f"{name}: {column} doesn't match the bus in "
                        f"{describe_rows(mismatch)}"
                    )
    return errors


def check_unique_names(tables: dict[str, pd.DataFrame]) -> list[str]:
    """Check that names are unique; files with a year column have one row per year."""
    errors = []
    for name, df in tables.items():
        for column in NAME_COLUMNS:
            if column in df.columns:
                keys = [column, "year"] if "year" in df.columns else [column]
                duplicated = df.duplicated(keys)
                if duplicated.any():
                    names = sorted(set(df.loc[duplicated, column]))
                    errors.append(f"{name}: {column} appears more than once: {names}")
    return errors


def find_wrong_types(cells: pd.Series) -> pd.Series:
    """Return the filled cells whose value doesn't fit their column.

    Parameters
    ----------
    cells : pd.Series
        Filled cell values as strings, indexed by (row, column).

    Returns
    -------
    pd.Series
        The cells that aren't numbers, except TRUE/FALSE/1/0 in *_extendable columns
        and any text in TEXT_COLUMNS.
    """
    column_names = pd.Series(cells.index.get_level_values(1), index=cells.index)
    is_text = column_names.isin(TEXT_COLUMNS)
    is_boolean = column_names.str.endswith("_extendable")
    is_number = pd.to_numeric(cells, errors="coerce").notna()
    valid = (
        is_text
        | (is_boolean & cells.str.strip().str.lower().isin(BOOLEAN_VALUES))
        | (~is_text & ~is_boolean & is_number)
    )
    return cells[~valid]


def check_filled_values(
    tables: dict[str, pd.DataFrame], skeleton: dict[str, dict[str, list[str]]]
) -> tuple[list[str], list[str]]:
    """Check the values in the columns that build_skeleton asks users to fill.

    Values must be numbers, except TRUE/FALSE/1/0 in *_extendable columns and free
    text in the source column. Cells with "Please fill here" or empty cells are not
    filled yet. Other columns aren't checked.

    Parameters
    ----------
    tables : dict[str, pd.DataFrame]
        Tables from read_input_tables().
    skeleton : dict[str, dict[str, list[str]]]
        Columns by file, from find_skeleton_columns().

    Returns
    -------
    tuple[list[str], list[str]]
        Errors (values of the wrong type) and not filled yet messages, one per file.
    """
    errors, unfilled = [], []
    for name, df in tables.items():
        # Missing columns are reported by check_columns
        columns = [column for column in skeleton[name]["fill"] if column in df.columns]
        if not columns or df.empty:
            continue

        # One value per cell, indexed by (row, column)
        cells = df[columns].stack()
        is_unfilled = cells.str.strip().isin(["", PLACEHOLDER])
        if is_unfilled.any():
            unfilled_columns = cells[is_unfilled].index.get_level_values(1).unique()
            unfilled.append(
                f"{name}: {is_unfilled.sum()} cells not filled yet in "
                f"{len(unfilled_columns)} columns, e.g. "
                f"{list(unfilled_columns[:MAX_EXAMPLES])}"
            )

        # Check the type of the filled cells, based on the column name
        wrong = find_wrong_types(cells[~is_unfilled])
        if not wrong.empty:
            examples = [
                f"row {row + 2}, {column}: '{value}'"
                for (row, column), value in wrong.head(MAX_EXAMPLES).items()
            ]
            errors.append(
                f"{name}: {len(wrong)} cells should be numbers (or TRUE/FALSE/1/0 "
                f"in *_extendable columns), e.g. {examples}"
            )
    return errors, unfilled


def is_used_sector(name: str, sectors: list[str]) -> bool:
    """Return whether a file belongs to the power sector or a sector in sectors.

    sectors is base_configs.sector, e.g. ["p-i-t"] or ["p", "p-t"].
    """
    letters = "".join(sectors)
    return not any(
        f"/{folder}/" in name
        for letter, folder in SECTOR_FOLDERS.items()
        if letter not in letters
    )


def run_checks(
    tables: dict[str, pd.DataFrame],
    skeleton: dict[str, dict[str, list[str]]],
    base_configs: dict,
) -> list[dict[str, Any]]:
    """Run all checks on the tables and describe what each one checked.

    Only the files that build_skeleton creates are checked; other CSV files, e.g.
    backups, aren't read by the model. Files of sectors that aren't in
    base_configs.sector must exist and keep their buses consistent, but aren't
    checked otherwise.

    Parameters
    ----------
    tables : dict[str, pd.DataFrame]
        Tables from read_input_tables().
    skeleton : dict[str, dict[str, list[str]]]
        Columns by file, from find_skeleton_columns().
    base_configs : dict
        base_configs from base_config.yaml, with years, currency, regions and sector.

    Returns
    -------
    list[dict[str, Any]]
        One dict per check: "title", "detail" (what it checks, with the values from
        base_config.yaml), "level" ("error", or "unfilled" for the last check) and
        "problems" (messages; empty if the check passed).
    """
    tables = {name: df for name, df in tables.items() if name in skeleton}
    used = {
        name: df
        for name, df in tables.items()
        if is_used_sector(name, base_configs["sector"])
    }
    years = ", ".join(str(year) for year in base_configs["years"])
    currency = base_configs["currency"]
    regions = base_configs["regions"]
    node_count = sum(len(country_regions) for country_regions in regions.values())
    filled_errors, unfilled = check_filled_values(used, skeleton)
    return [
        {
            "title": "Files",
            "detail": f"All {len(skeleton)} files that build_skeleton creates exist.",
            "level": "error",
            "problems": check_files_exist(tables, skeleton),
        },
        {
            "title": "Columns",
            "detail": "No file is empty or misses a column that build_skeleton "
            "creates, including the year columns.",
            "level": "error",
            "problems": check_columns(used, skeleton),
        },
        {
            "title": "Years",
            "detail": f"Every entry has a row for each modelled year ({years}), and no "
            "file has other years.",
            "level": "error",
            "problems": check_years(used, skeleton, base_configs["years"]),
        },
        {
            "title": "Currency",
            "detail": f"All cost columns (cap, fom, vom, fuel_cost) are in {currency}.",
            "level": "error",
            "problems": check_currency(used, currency),
        },
        {
            "title": "Regions",
            "detail": f"All {len(regions)} countries ({', '.join(regions)}) and their "
            f"{node_count} nodes have buses in every buses.csv.",
            "level": "error",
            "problems": check_regions(used, regions),
        },
        {
            "title": "Buses",
            "detail": "Every bus used is defined once in a buses.csv, required bus "
            "columns are filled, and node and country match the bus.",
            "level": "error",
            "problems": check_buses(tables),
        },
        {
            "title": "Unique names",
            "detail": "No component name appears twice (per year in files with a "
            "year column).",
            "level": "error",
            "problems": check_unique_names(used),
        },
        {
            "title": "Values",
            "detail": "Filled cells in the columns marked 'Please fill here' hold "
            "numbers (TRUE/FALSE/1/0 in *_extendable columns, any text in source).",
            "level": "error",
            "problems": filled_errors,
        },
        {
            "title": "Filled in",
            "detail": "No cell in those columns still holds 'Please fill here' or is "
            "empty.",
            "level": "unfilled",
            "problems": unfilled,
        },
    ]


def find_problems(
    tables: dict[str, pd.DataFrame],
    skeleton: dict[str, dict[str, list[str]]],
    base_configs: dict,
) -> tuple[list[str], list[str]]:
    """Run all checks on the tables and return their problems.

    Parameters
    ----------
    tables : dict[str, pd.DataFrame]
        Tables from read_input_tables().
    skeleton : dict[str, dict[str, list[str]]]
        Columns by file, from find_skeleton_columns().
    base_configs : dict
        base_configs from base_config.yaml, with years, currency, regions and sector.

    Returns
    -------
    tuple[list[str], list[str]]
        Errors and not filled yet messages; both empty if the inputs are complete.
    """
    errors, unfilled = [], []
    for check in run_checks(tables, skeleton, base_configs):
        if check["level"] == "error":
            errors += check["problems"]
        else:
            unfilled += check["problems"]
    return errors, unfilled


def check_inputs(
    configurations: dict, data_root: str = "data"
) -> tuple[list[str], list[str]]:
    """Run all checks on the scenario set in configurations.

    It doesn't log the problems; main() does that for the Snakemake rule, and the apps
    show them in their own interface.

    Parameters
    ----------
    configurations : dict
        Content of base_config.yaml.
    data_root : str
        Folder that contains the data sub-folders, by default "data".

    Returns
    -------
    tuple[list[str], list[str]]
        Errors and not filled yet messages; both empty if the inputs are complete.

    Examples
    --------
    >>> errors, unfilled = check_inputs(configurations)
    >>> if not errors and not unfilled:
    ...     logger.info("Inputs are ready")
    """
    tables = read_input_tables(configurations, data_root)
    return find_problems(
        tables, find_skeleton_columns(configurations), configurations["base_configs"]
    )


def split_file(message: str) -> dict[str, str]:
    """Split a message into the file it is about and the problem.

    Example: "scenario_01/power/buses.csv: no buses for nodes ['XY_SO']" gives
    {"file": "scenario_01/power/buses.csv", "message": "no buses for nodes ['XY_SO']"}.
    Messages about several files have an empty "file".
    """
    file, separator, problem = message.partition(": ")
    if separator and file.endswith(".csv"):
        return {"file": file, "message": problem}
    return {"file": "", "message": message}


def check_scenario(
    data_folder_name: str,
    project_name: str,
    input_scenario_name: str,
    base_config_path: Path = ROOT / "base_config.yaml",
) -> dict[str, Any]:
    """Check one scenario with the base_configs from base_config.yaml, for the apps.

    The apps let users pick any project and scenario in the data folder; the years,
    currency and regions come from base_config.yaml, as in a model run.

    Parameters
    ----------
    data_folder_name : str
        Folder in data/ that contains the project, e.g. "example".
    project_name : str
        Project folder, e.g. "project_01".
    input_scenario_name : str
        Scenario folder in the project's input folder, e.g. "scenario_01".
    base_config_path : Path
        base_config.yaml to take the base_configs from, by default the repository's.

    Returns
    -------
    dict[str, Any]
        - "files_checked": number of files checked, i.e. files that build_skeleton
          creates and that exist.
        - "checks": one {"title", "detail", "level", "problem_count"} per check, in
          the order they run; a check passed if its problem_count is 0.
        - "errors" and "unfilled": the problems, each a list of
          {"file": ..., "message": ...}.

    Examples
    --------
    >>> result = check_scenario("example", "project_01", "scenario_01")
    >>> result["errors"]
    []
    """
    with open(base_config_path, encoding="utf-8") as file:
        configurations = yaml.safe_load(file)
    configurations["path_configs"].update(
        {
            "data_folder_name": data_folder_name,
            "project_name": project_name,
            "input_scenario_name": input_scenario_name,
        }
    )
    data_root = str(ROOT / "data")
    tables = read_input_tables(configurations, data_root)
    skeleton = find_skeleton_columns(configurations)
    checks = run_checks(tables, skeleton, configurations["base_configs"])
    return {
        "files_checked": len(set(tables) & set(skeleton)),
        # What each check covered and whether it passed, to show in the apps
        "checks": [
            {
                "title": check["title"],
                "detail": check["detail"],
                "level": check["level"],
                "problem_count": len(check["problems"]),
            }
            for check in checks
        ],
        "errors": [
            split_file(message)
            for check in checks
            if check["level"] == "error"
            for message in check["problems"]
        ],
        "unfilled": [
            split_file(message)
            for check in checks
            if check["level"] == "unfilled"
            for message in check["problems"]
        ],
    }


def main():
    """Check the inputs of the scenario set in base_config.yaml."""
    snakemake: Any = globals().get("snakemake")
    if snakemake is None:
        snakemake = mock_snakemake("input_consistency_check")
    configure_logging(snakemake)
    configurations = snakemake.params.config
    errors, unfilled = check_inputs(configurations)

    # Log every problem, as the log is the only output of the rule
    for message in errors:
        logger.error(message)
    for message in unfilled:
        logger.warning(message)
    summary = (
        f"Checked {input_folder(configurations, 'data')}: {len(errors)} errors, "
        f"{len(unfilled)} files not filled in completely."
    )
    logger.info(summary)


if __name__ == "__main__":
    main()
