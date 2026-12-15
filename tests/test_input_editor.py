# SPDX-FileCopyrightText: PyPSA-SPICE Developers

# SPDX-License-Identifier: GPL-2.0-or-later

"""Regression tests for direct model-input editing."""

from __future__ import annotations

import csv
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from app import ROOT, app
from fastapi import HTTPException
from fastapi.testclient import TestClient
from input_editor import (
    CellChange,
    ConfigSectionsUpdate,
    ConfigSectionUpdate,
    TableUpdate,
    compare_scenarios,
    read_scenario_config,
    read_table,
    update_scenario_section,
    update_scenario_sections,
    update_table,
)


class InputEditorTests(unittest.TestCase):
    """Exercise writes only against temporary file copies."""

    def setUp(self) -> None:
        """Create a temporary workspace for each test."""
        # pylint: disable-next=consider-using-with
        self.temp_dir = tempfile.TemporaryDirectory()
        self.temp_path = Path(self.temp_dir.name)

    def tearDown(self) -> None:
        """Remove the temporary workspace."""
        self.temp_dir.cleanup()

    def test_input_catalog_endpoint_discovers_projects(self) -> None:
        """The input catalog lists projects with their technologies."""
        response = TestClient(app).get("/api/input/catalog")
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.json()["table_query_version"], 2)
        self.assertTrue(response.json()["datasets"])
        project = response.json()["datasets"][0]["projects"][0]
        self.assertTrue(project["technologies"])
        technology = project["technologies"][0]
        self.assertTrue(
            {"id", "label", "sector", "classes", "carriers"}.issubset(technology)
        )

    def test_csv_update_is_typed_atomic_and_conflict_checked(self) -> None:
        """CSV edits are typed, written atomically and rejected on stale revisions."""
        source = (
            ROOT
            / "data/example/project_01/input/scenario_01/power/power_generators.csv"
        )
        target = self.temp_path / source.name
        shutil.copy2(source, target)
        config = {"timeseries": False, "filter_col": "type", "with_charts": False}
        before = read_table(target, config, limit=3)

        after = update_table(
            target,
            config,
            TableUpdate(
                revision=before["revision"],
                changes=[CellChange(row=0, column="p_nom", value=12.5)],
            ),
        )
        self.assertNotEqual(before["revision"], after["revision"])
        with target.open(encoding="utf-8", newline="") as handle:
            self.assertEqual(next(csv.DictReader(handle))["p_nom"], "12.5")

        with self.assertRaises(HTTPException) as context:
            update_table(
                target,
                config,
                TableUpdate(
                    revision=before["revision"],
                    changes=[CellChange(row=0, column="p_nom", value=9)],
                ),
            )
        self.assertEqual(context.exception.status_code, 409)

    def test_placeholder_columns_are_editable_and_key_columns_locked(self) -> None:
        """Fresh skeleton value columns are editable, row identifiers are not."""
        target = self.temp_path / "power_plant_costs.csv"
        target.write_text(
            "powerplant_type,cap__usd_mw,country,year,source\n"
            "BIOT,Please fill here,XY,2025,Please fill here\n"
            "BIOT,Please fill here,XY,2030,Please fill here\n",
            encoding="utf-8",
        )
        config = {"timeseries": False, "filter_col": "powerplant_type"}
        before = read_table(target, config, table="Power_plant_costs")

        editable = {
            column["name"] for column in before["columns"] if column["editable"]
        }
        self.assertEqual(editable, {"cap__usd_mw", "source"})
        self.assertEqual(before["rows"][0]["cap__usd_mw"], "Please fill here")

        after = update_table(
            target,
            config,
            TableUpdate(
                revision=before["revision"],
                changes=[CellChange(row=0, column="cap__usd_mw", value="1500")],
            ),
            table="Power_plant_costs",
        )
        kinds = {column["name"]: column["kind"] for column in after["columns"]}
        self.assertEqual(kinds["cap__usd_mw"], "number")
        self.assertEqual(after["rows"][0]["cap__usd_mw"], 1500)
        self.assertEqual(after["rows"][1]["cap__usd_mw"], "Please fill here")

        with self.assertRaises(HTTPException) as context:
            update_table(
                target,
                config,
                TableUpdate(
                    revision=after["revision"],
                    changes=[CellChange(row=0, column="year", value=2040)],
                ),
                table="Power_plant_costs",
            )
        self.assertEqual(context.exception.status_code, 422)

    def test_filled_csv_keeps_only_skeleton_fill_columns_editable(self) -> None:
        """Filled CSVs allow editing the same columns as their fresh skeleton."""
        source = (
            ROOT
            / "data/example/project_01/input/scenario_01/power/power_generators.csv"
        )
        config = {"timeseries": False, "filter_col": "type"}
        table = read_table(source, config, table="Power_generators", limit=1)

        editable = {column["name"] for column in table["columns"] if column["editable"]}
        self.assertIn("p_nom", editable)
        self.assertIn("p_nom_extendable", editable)
        self.assertIn("p_nom_max_2030", editable)
        self.assertIn("p_nom_min_2050", editable)
        self.assertFalse(
            editable & {"country", "node", "type", "carrier", "bus", "name"}
        )

    def test_tables_without_placeholders_keep_numeric_columns_editable(self) -> None:
        """Technologies keeps numeric columns editable and identifiers locked."""
        target = self.temp_path / "technologies.csv"
        target.write_text(
            "country,technology,carrier,efficiency,p_max_pu\n" "XY,PHOT,Solar,1,0.9\n",
            encoding="utf-8",
        )
        config = {"timeseries": False, "filter_col": "technology"}
        table = read_table(target, config, table="Technologies")

        editable = {column["name"] for column in table["columns"] if column["editable"]}
        self.assertEqual(editable, {"efficiency", "p_max_pu"})

    def test_table_filtering_happens_before_server_pagination(self) -> None:
        """Filters apply to the whole table before a page is cut."""
        target = self.temp_path / "power_generators.csv"
        target.write_text(
            "country,technology,p_nom\nDE,solar,1\nFR,wind,2\nFR,solar,3\n",
            encoding="utf-8",
        )
        config = {
            "timeseries": False,
            "filter_col": "technology",
            "with_charts": False,
        }

        page = read_table(
            target,
            config,
            table="Power_generators",
            technology="solar",
            country="FR",
            offset=0,
            limit=1,
        )

        self.assertEqual(page["total_rows"], 3)
        self.assertEqual(page["total_filtered_rows"], 1)
        self.assertEqual(page["country_options"], ["DE", "FR"])
        self.assertEqual(page["rows"][0]["__row_id"], 2)
        self.assertEqual(page["rows"][0]["p_nom"], 3)

    def test_yaml_section_update_preserves_inline_comments(self) -> None:
        """Saving a YAML section keeps its inline comments."""
        source = ROOT / "data/example/project_01/input/scenario_01/scenario_config.yaml"
        target = self.temp_path / source.name
        shutil.copy2(source, target)
        before = read_scenario_config(target)
        section = dict(before["sections"]["scenario_configs"])
        section["remove_threshold"] = 0.42

        after = update_scenario_section(
            target,
            "scenario_configs",
            ConfigSectionUpdate(revision=before["revision"], value=section),
        )
        self.assertEqual(
            after["sections"]["scenario_configs"]["remove_threshold"], 0.42
        )
        contents = target.read_text(encoding="utf-8")
        self.assertIn("# unit: MW", contents)
        self.assertIn("remove_threshold: 0.42", contents)

    def test_yaml_multi_section_update_is_atomic(self) -> None:
        """Several YAML sections save together and stale revisions are rejected."""
        source = ROOT / "data/example/project_01/input/scenario_01/scenario_config.yaml"
        target = self.temp_path / source.name
        shutil.copy2(source, target)
        before = read_scenario_config(target)
        co2_management = dict(before["sections"]["co2_management"])
        custom_constraints = dict(before["sections"]["custom_constraints"])
        co2_management["combined_test"] = {
            "option": "co2_price",
            "value": {"2030": 12},
        }
        custom_constraints["combined_test"] = {"enabled": True}

        after = update_scenario_sections(
            target,
            ConfigSectionsUpdate(
                revision=before["revision"],
                sections={
                    "co2_management": co2_management,
                    "custom_constraints": custom_constraints,
                },
            ),
        )

        self.assertEqual(
            after["sections"]["co2_management"]["combined_test"]["value"]["2030"],
            12,
        )
        self.assertTrue(
            after["sections"]["custom_constraints"]["combined_test"]["enabled"]
        )

        with self.assertRaises(HTTPException) as context:
            update_scenario_sections(
                target,
                ConfigSectionsUpdate(
                    revision=before["revision"],
                    sections={"co2_management": co2_management},
                ),
            )
        self.assertEqual(context.exception.status_code, 409)

    def test_direct_write_endpoints_target_the_selected_project(self) -> None:
        """Write endpoints modify files only in the selected project."""
        # pylint: disable=too-many-locals
        data_root = self.temp_path / "data"
        input_root = data_root / "example" / "project_01" / "input"
        global_root = input_root / "global_input"
        scenario_root = input_root / "scenario_01"
        global_root.mkdir(parents=True)
        scenario_root.mkdir()
        csv_target = global_root / "technologies.csv"
        yaml_target = scenario_root / "scenario_config.yaml"
        shutil.copy2(
            ROOT / "data/example/project_01/input/global_input/technologies.csv",
            csv_target,
        )
        shutil.copy2(
            ROOT / "data/example/project_01/input/scenario_01/scenario_config.yaml",
            yaml_target,
        )
        table_params = {
            "dataset": "example",
            "project": "project_01",
            "scenario": "scenario_01",
            "scope": "global",
            "sector": "power",
            "table": "Technologies",
        }
        config_params = {
            "dataset": "example",
            "project": "project_01",
            "scenario": "scenario_01",
        }

        with patch("app.DATA_DIR", data_root):
            client = TestClient(app)
            table = client.get("/api/input/table", params=table_params)
            self.assertEqual(table.status_code, 200)
            saved_table = client.put(
                "/api/input/table",
                params=table_params,
                json={
                    "revision": table.json()["revision"],
                    "changes": [{"row": 0, "column": "efficiency", "value": 0.987}],
                },
            )
            self.assertEqual(saved_table.status_code, 200)

            config = client.get("/api/input/scenario-config", params=config_params)
            self.assertEqual(config.status_code, 200)
            section = config.json()["sections"]["scenario_configs"]
            section["remove_threshold"] = 0.321
            saved_config = client.put(
                "/api/input/scenario-config/scenario_configs",
                params=config_params,
                json={"revision": config.json()["revision"], "value": section},
            )
            self.assertEqual(saved_config.status_code, 200)
            co2_management = saved_config.json()["sections"]["co2_management"]
            custom_constraints = saved_config.json()["sections"]["custom_constraints"]
            co2_management["endpoint_test"] = {
                "option": "co2_cap",
                "value": {"2030": 99},
            }
            custom_constraints["endpoint_test"] = {"enabled": True}
            saved_combined = client.put(
                "/api/input/scenario-config",
                params=config_params,
                json={
                    "revision": saved_config.json()["revision"],
                    "sections": {
                        "co2_management": co2_management,
                        "custom_constraints": custom_constraints,
                    },
                },
            )
            self.assertEqual(saved_combined.status_code, 200)
            self.assertIn(
                "endpoint_test", saved_combined.json()["sections"]["co2_management"]
            )
            self.assertIn(
                "endpoint_test",
                saved_combined.json()["sections"]["custom_constraints"],
            )

        with csv_target.open(encoding="utf-8", newline="") as handle:
            self.assertEqual(next(csv.DictReader(handle))["efficiency"], "0.987")
        self.assertIn(
            "remove_threshold: 0.321", yaml_target.read_text(encoding="utf-8")
        )
        self.assertIn("endpoint_test:", yaml_target.read_text(encoding="utf-8"))

    def test_scenario_comparison_shows_only_effective_differences(self) -> None:
        """Scenario comparison ignores differences with no effect on the model."""
        data_root = self.temp_path / "data"
        input_root = data_root / "dataset" / "project" / "input"
        reference_root = input_root / "reference"
        comparison_root = input_root / "comparison"
        (reference_root / "power").mkdir(parents=True)
        (comparison_root / "power").mkdir(parents=True)
        reference_root.joinpath("scenario_config.yaml").write_text(
            "scenario_configs:\n"
            "  remove_threshold: 0.1\n"
            "co2_management:\n"
            "  DE:\n"
            "    option: co2_cap\n"
            "    value:\n"
            "      2030: 10\n"
            "custom_constraints: {}\n",
            encoding="utf-8",
        )
        comparison_root.joinpath("scenario_config.yaml").write_text(
            "scenario_configs:\n"
            "  remove_threshold: 0.10\n"
            "co2_management:\n"
            "  DE:\n"
            "    option: co2_price\n"
            "    value:\n"
            "      2030: 10.0\n"
            "custom_constraints:\n"
            "  DE:\n"
            "    capacity_reserve:\n"
            "      activate: false\n",
            encoding="utf-8",
        )
        reference_root.joinpath("power/power_generators.csv").write_text(
            "country,name,type,p_nom\nDE,solar-a,Solar,1\nDE,wind-a,Wind,2\n",
            encoding="utf-8",
        )
        comparison_root.joinpath("power/power_generators.csv").write_text(
            "country,name,type,p_nom\nDE,wind-a,Wind,2.0\nDE,solar-a,Solar,3\n",
            encoding="utf-8",
        )

        result = compare_scenarios(
            data_root,
            ROOT / "pypsa-spice-vis/setting/input_settings.yaml",
            "dataset",
            "project",
            "reference",
            "comparison",
        )

        self.assertEqual(result["summary"]["groups"], 2)
        self.assertEqual(result["summary"]["changes"], 2)
        section_ids = {section["id"] for section in result["sections"]}
        self.assertEqual(
            section_ids,
            {"config:co2-management", "input:power:Power_generators"},
        )
        generator = next(
            section
            for section in result["sections"]
            if section["id"] == "input:power:Power_generators"
        )
        self.assertEqual(generator["changes"][0]["item"], "solar-a")
        self.assertEqual(generator["changes"][0]["parameter"], "p_nom")
        self.assertEqual(generator["changes"][0]["delta"], 2)

    def test_scenario_comparison_endpoint_rejects_same_scenario(self) -> None:
        """Comparing a scenario with itself is rejected."""
        response = TestClient(app).get(
            "/api/input/compare",
            params={
                "dataset": "example",
                "project": "project_01",
                "reference": "scenario_01",
                "comparison": "scenario_01",
            },
        )

        self.assertEqual(response.status_code, 400)
        self.assertEqual(response.json()["detail"], "Choose two different scenarios")


if __name__ == "__main__":
    unittest.main()
