!!! info
    The features and bugfixes listed under **Upcoming** aren't released yet but will be included in the next version. If you'd like to try them early, you can switch to the `develop` branch. Just keep in mind that it's not stable and may contain issues. All previous releases are already available on the `main` branch.

## Upcoming
- Add legend ordering control for stacked column charts in PyPSA-SPICE-Vis.
- Add minimum curtailment support with curtailment penalty in the optimization objective.
- Support piecewise linear efficiency and rate curves for thermal power units.
- Add an "Ask AI" assistant to the documentation site, powered by [Gurubase](https://gurubase.io/). It answers questions from the documentation and the code in this repository, and cites its sources. ([:material-source-pull:165](https://github.com/agoenergy/pypsa-spice/pull/165) by @fatihbaltaci)

### Fixed
- Fix the `reserve_margin` custom constraint failing when the network has no generators, storage units or links, for both the static and the dynamic method. ([:material-source-pull:162](https://github.com/agoenergy/pypsa-spice/pull/162) by @sasa821)
- Fix the `res_generation` constraint and the output tables using different lists of renewable technologies. Both now use `RENEWABLE_SHARES` in `scripts/_helpers.py`: rooftop PV and biomass CHP now count, waste counts 50%, and storage and hydrogen turbines no longer count. ([:material-source-pull:156](https://github.com/agoenergy/pypsa-spice/pull/156) by @sasa821)
- Fix `add_brownfield` keeping assets in the network one model year after their lifetime ends. ([:material-source-pull:155](https://github.com/agoenergy/pypsa-spice/pull/155) by @sasa821)
- Fix the `thermal_must_run` custom constraint using the load of all countries instead of its own, and skip it with a warning for a country without thermal plants instead of stopping the run. ([:material-source-pull:153](https://github.com/agoenergy/pypsa-spice/pull/153) by @sasa821 and @nhlong2701)
- Fix the `capacity_factor_constraint` custom constraint being too loose when a country has more than one extendable plant of the same type, and make it weight each snapshot by the hours it represents, so the limit also holds with clustered days. ([:material-source-pull:151](https://github.com/agoenergy/pypsa-spice/pull/151) by @sasa821 and @nhlong2701)
- Fix the `energy_independence` custom constraint having no effect in the optimization. ([:material-source-pull:148](https://github.com/agoenergy/pypsa-spice/pull/148) by @sasa821)
- Fix the `res_generation` custom constraint having no effect in the optimization. ([:material-source-pull:146](https://github.com/agoenergy/pypsa-spice/pull/146) by @sasa821)
- Fix `build_skeleton` and PyPSA-SPICE-Vis only working when started from the repository root. ([:material-source-pull:144](https://github.com/agoenergy/pypsa-spice/pull/144) by @nhlong2701)
- Fix config key mismatches: the `capacity_factor_constraint` template and docs now use `value` (as read by `solve_network`) instead of `values`, and `add_baseyear` now reads `number_of_days` from `scenario_configs.resolution` when `method: clustered`. ([:material-source-pull:142](https://github.com/agoenergy/pypsa-spice/pull/142) by @nhlong2701)
- Fix the web input editor locking value columns that still hold `Please fill here` (e.g. costs in a fresh skeleton) while leaving row key columns such as `year` editable. Only the columns that `build_skeleton` asks users to fill are now editable, in fresh and filled CSVs alike. ([:material-source-pull:141](https://github.com/agoenergy/pypsa-spice/pull/141) by @nhlong2701)
- Fix `build_skeleton` creating `storage_capacity.csv` files with a `node` that doesn't match the `bus` when the regions in `base_config.yaml` aren't in alphabetical order. ([:material-source-pull:139](https://github.com/agoenergy/pypsa-spice/pull/139) by @sasa821)
- Fix `build_skeleton` creating the global cost files (`power_plant_costs.csv` and `storage_costs.csv`) with the template years and USD columns instead of the years and currency from `base_config.yaml`. ([:material-source-pull:129](https://github.com/agoenergy/pypsa-spice/pull/129) by @sasa821)
- Fix `solve_network` checking the model status of the global network instead of the solved one, and raise an error when the model is infeasible. ([:material-source-pull:124](https://github.com/agoenergy/pypsa-spice/pull/124) by @nhlong2701)

### Changed
- Split the reserve margin into two constraints that can be used together: `capacity_reserve` (previously `method: static`) and `operational_reserve` (previously `method: dynamic`). ([:material-source-pull:163](https://github.com/agoenergy/pypsa-spice/pull/163) by @sasa821)
- Add ramp-up and ramp-down costs for thermal power units modelled as generators or links, activated per country via the new `ramp_costs` custom constraint. Ramp costs are included in the OPEX output tables and reported separately in `pow_ramp_cost_by_type_yearly`. ([:material-source-pull:124](https://github.com/agoenergy/pypsa-spice/pull/124) by @nhlong2701).
- Add load dumping generators to all buses (except CO~2~ buses) to avoid infeasibility when must-run generation exceeds the load, and report the buses with load shedding or load dumping in the post-analysis. ([:material-source-pull:126](https://github.com/agoenergy/pypsa-spice/pull/126) by @nhlong2701).
- Add the PyPSA-SPICE web workspace (beta) in `pypsa-spice-web/`, a React and FastAPI interface to edit model inputs, compare scenario inputs, edit scenario configurations and solver settings, run the Snakemake workflow, and explore results and custom dashboards for a local project. ([:material-source-pull:127](https://github.com/agoenergy/pypsa-spice/pull/127) by @samarthiith and @nhlong2701).
- Add pytest tests for `build_skeleton`, run in CI. `build_skeleton` can now be called as a function without Snakemake. ([:material-source-pull:144](https://github.com/agoenergy/pypsa-spice/pull/144) by @sasa821)
- Add the `input_consistency_check` rule, which checks a scenario's input files against `base_config.yaml`. Run it with `snakemake -c1 input_consistency_check`, or from PyPSA-SPICE-Vis and the web workspace. See [Check your input files](../getting-started/input-data/new-model.md#check-your-input-files). ([:material-source-pull:144](https://github.com/agoenergy/pypsa-spice/pull/144) by @nhlong2701)
- Switch from conda/mamba to [pixi](https://pixi.sh). Replace black, isort, flake8 and pyupgrade with [ruff](https://docs.astral.sh/ruff/), and update pylint to 4.1.5. Add [Renovate](https://docs.renovatebot.com) to open pull requests for new versions of the GitHub Actions, pre-commit hooks and web frontend packages. ([:material-source-pull:159](https://github.com/agoenergy/pypsa-spice/pull/159) by @sasa821)
- Replace the PyPSA calls that are deprecated since PyPSA 1.0 and will be removed in 2.0 (`n.df`, `n.static` and `get_switchable_as_dense` from `pypsa.descriptors`) in the custom constraints and the post-analysis. Results do not change. ([:material-source-pull:167](https://github.com/agoenergy/pypsa-spice/pull/167) by @nhlong2701)

### Notes

- **New reserve constraints and columns:** The `reserve_margin` constraint and the `r_rating` column have been replaced, so existing projects need two changes before their next run:
    - In `technologies.csv`, rename `r_rating` to `operational_reserve_factor`, and add a `capacity_reserve_factor` column.
    - In `scenario_config.yaml`, replace `reserve_margin` with `capacity_reserve` (with `epsilon_load`) if you used `method: static`, or with `operational_reserve` (with `epsilon_load`, `epsilon_vre` and `contingency`) if you used `method: dynamic`. Remove `method`.

    Until then, building the networks stops with an error that names the missing columns, and solving stops with an error if `reserve_margin` is still activated. An inactive `reserve_margin` is ignored with a warning. Results of the capacity reserve change because of the new capacity reserve factor. See [Custom constraints](../getting-started/input-data/model-builder-configuration.md#scenario_configyaml-custom-constraints) for details.

- **New ramp cost columns in `technologies.csv`:** We have added the `ramp_up_cost` and `ramp_down_cost` columns (currency/MW) to `technologies.csv`. Existing files without these columns still work, with ramp costs set to 0. To use ramp costs, add the columns to your `technologies.csv`, rebuild the networks, and activate `ramp_costs` in the `custom_constraints` section of `scenario_config.yaml`.

- **Load dumping generators:** Load dumping generators (`DUMPLOAD - <bus>`, type `LDMP`, carrier `EXS`) are added to the base year network next to the load shedding generators. Please rebuild the base year network to include them. The `test_energy_not_served_warning` function in the post-analysis has been renamed to `report_load_shedding_and_dumping`.

- **Web workspace (beta):** The web workspace is under active development and is not a fully released product, so features and layouts may change. It saves edits directly to your input files, so keep your data under version control. To try it, start it with `pixi run web`, which also installs Node.js. See the [web workspace documentation](../visualisation-tool/web-workspace.md) for details.

- **Tests:** Run the tests from the root of the repository with `pixi run test`. See [Tests](../contributing/contributing.md#tests) in the contributing guide.

- **Install with pixi instead of conda:** PyPSA-SPICE now uses [pixi](https://pixi.sh) instead of conda/mamba. Install pixi once, then run `pixi install` in the `pypsa-spice` folder, and run commands with `pixi run` instead of activating the `hotpot` environment, e.g. `pixi run solve` instead of `snakemake -call`. Contributors set up the git hooks once with `pixi run -e dev pre-commit install`. See [Installation](../getting-started/installation.md) for the environments and tasks.

- **Check `math_symbol` if you use the `res_generation` constraint:** The `res_generation` constraint now works again, so projects with `activate: true` will get different results. `math_symbol: ">="` makes `res_generation_share` a **minimum** renewable share and `"<="` makes it a **maximum**. Earlier templates set `"<="` by default, so check that your `scenario_config.yaml` uses the one you mean. New projects now use `">="` by default.

--8<-- "releases/v2.1.0.md"
--8<-- "releases/v2.0.0.md"
--8<-- "releases/v1.1.1.md"
--8<-- "releases/v1.1.0.md"
--8<-- "releases/v1.0.0.md"
