<!--
-*- coding: utf-8 -*-
SPDX-FileCopyrightText: PyPSA-SPICE Developers
SPDX-License-Identifier: GPL-2.0-or-later
-->

# PyPSA-SPICE web workspace (beta)

!!! warning "Beta version"
    The web workspace is under active development and is **not a fully released product**.
    Features, page layouts, and the API may change between versions, and some workflows are still incomplete.
    The workspace saves edits **directly to your input CSV and YAML files**, so keep your data under version
    control (for example Git) and check model results before using them.

    Please report bugs and ideas in the [GitHub issues](https://github.com/agoenergy/pypsa-spice/issues).

The web workspace is a browser interface for a local PyPSA-SPICE project. It runs on your own machine and works
directly on the files in the `data/` folder. It follows the modelling workflow:

- **Inputs & configuration**
    - **Input data**: view and edit the scenario's CSV inputs, grouped by technology.
    - **Compare inputs**: see configuration and input-data differences between two scenarios.
    - **Scenario configuration**: edit general settings, CO₂ management, and custom constraints in
      `scenario_config.yaml`.
- **Review & run**: check the input files, check the run, choose the solver and its settings, and start the
  Snakemake workflow.
- **Results & analysis**: explore Power, Industry, Transport, Emissions, and Costs results, and compare two runs.
- **Dashboard builder**: combine result charts into custom dashboards, stored in your browser.

The existing [PyPSA-SPICE-Vis](pypsa-spice-vis.md) Streamlit tool remains available while the web workspace is in beta.

## How to start it

The web workspace needs the `hotpot` Conda environment and [Node.js](https://nodejs.org/) with `npm`.
From the repository root, update the environment once:

```bash
conda env update -n hotpot -f envs/environment.yaml
```

Then start the workspace:

```bash
conda activate hotpot
python pypsa-spice-web/app.py
```

Open <http://127.0.0.1:8000/ui/> in your browser. Press `Ctrl+C` in the terminal to stop it.

The first start installs the frontend packages and builds the interface, which takes a minute.
Later starts rebuild the interface only when it has changed, for example after `git pull`.

## Check the inputs of a scenario (beta)

Before you run the model, open **Review & run** and select **Check inputs** in the **Input check** panel.
The check runs the same tests as `snakemake -c1 input_consistency_check` on the scenario selected in the
workspace bar and the global inputs, using the years, currency, and regions from `base_config.yaml`.
It takes a few seconds.

The panel lists all checks with what each one covers, using the values from `base_config.yaml`, and marks each as
passed or with the number of problems it found: files, columns, years, currency, regions, buses, unique names, values, and
filled-in cells.

- If everything is fine, a green message says how many checks passed on how many files.
- Otherwise, below the list of checks, the panel lists the problems file by file:
    - **Errors**: mistakes to fix, for example wrong years or currency, regions without buses, undefined buses,
      duplicate names, or text where a number belongs.
    - **Not filled yet**: files with cells that are empty or still hold "Please fill here".

File paths are relative to the project's `input` folder. Fix the files, then select **Check again**.

Developer documentation for the web workspace is in `pypsa-spice-web/docs/overview.md`.
