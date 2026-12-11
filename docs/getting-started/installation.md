<!--
-*- coding: utf-8 -*-
SPDX-FileCopyrightText: PyPSA-SPICE Developers
SPDX-License-Identifier: GPL-2.0-or-later
-->

# Installation

## Clone the repository

First, clone the [PyPSA-SPICE repository](https://github.com/agoenergy/pypsa-spice){:target="_blank"} using the **Git** version control system. **Important:** the path to the directory where the repository is cloned **must not contain any spaces**.

If Git is not installed on your system, please follow the [Git installation instructions](https://git-scm.com/book/en/v2/Getting-Started-Installing-Git){:target="_blank"}.

```shell title="Cloning the repository"
git clone https://github.com/agoenergy/pypsa-spice.git
cd pypsa-spice
```

## Install the dependencies

PyPSA-SPICE uses [pixi](https://pixi.sh){:target="_blank"} to install Python and all the packages it needs. Pixi installs exactly the versions listed in `pixi.lock`, so everyone works with the same packages, on Linux, macOS and Windows.

First, install pixi (once per computer):

=== "on Mac or Linux"

    ```bash
    curl -fsSL https://pixi.sh/install.sh | sh
    ```

=== "on Mac with Homebrew"

    ```bash
    brew install pixi
    ```

=== "on Windows"

    ```powershell
    powershell -ExecutionPolicy ByPass -c "irm -useb https://pixi.sh/install.ps1 | iex"
    ```

Then open a new terminal, go to the `pypsa-spice` folder, and install the environment:

```bash title="Installing the environment"
pixi install
```

There is no environment to activate: run every command with `pixi run`, which always uses the right environment. For example, `pixi run solve` runs the model. If you prefer an activated shell, use `pixi shell`.

PyPSA-SPICE has several environments for different uses:

| Environment | For | Install |
| ----------- | --- | ------- |
| `default` | running the model, PyPSA-SPICE-Vis and the web workspace | `pixi install` |
| `dev` | contributing: everything in `default`, plus tests, linting and notebooks | `pixi install -e dev` |
| `server` | only building and solving the model, e.g. on a server | `pixi install -e server --locked` |
| `docs` | building this documentation | installed automatically by `pixi run docs` |

The most common commands are available as tasks:

| Command | What it does |
| ------- | ------------ |
| `pixi run build-skeleton` | creates the input data structure from `base_config.yaml` |
| `pixi run check-inputs` | checks the input files of a scenario |
| `pixi run solve` | runs the whole model builder workflow |
| `pixi run vis` | starts [PyPSA-SPICE-Vis](../visualisation-tool/pypsa-spice-vis.md) |
| `pixi run web` | starts the [web workspace](../visualisation-tool/web-workspace.md) |
| `pixi run docs` | serves this documentation at <http://127.0.0.1:8001> |

Run `pixi task list` to see all tasks.

## Install a solver

The network model created in PyPSA-SPICE model builder is passed to an external solver to perform total annual system cost minimisation and obtain optimal power flows. PyPSA-SPICE is compatible with several solvers that can be installed via Python. The `default`, `dev` and `server` environments include the HiGHS and Gurobi solvers (the packages, not a Gurobi licence). Below is a list of supported solvers along with links to their official installation guides for different operating systems:

| Solver              | License type         | Installation guide |
| ------------------- | -------------------- | ------------------ |
| Ipopt               | Free and open-source   | [Ipopt](https://coin-or.github.io/Ipopt/INSTALL.html){:target="_blank"} |
| Cbc                 | Free and open-source   | [Cbc](https://github.com/coin-or/Cbc?tab=readme-ov-file#download){:target="_blank"} |
| GLPK                | Free and open-source   | [GLPK](https://www.gnu.org/software/glpk/){:target="_blank"} /[WinGLPK](http://winglpk.sourceforge.net/){:target="_blank"} |
| HiGHs               | Free and open-source   | [highspy](https://ergo-code.github.io/HiGHS/dev/interfaces/python/#Install){:target="_blank"} |
| Gurobi              | commercial | [gurobipy](https://support.gurobi.com/hc/en-us/articles/360044290292-How-do-I-install-Gurobi-for-Python){:target="_blank"} |
| CPLEX               | commercial | [CPLEX](https://www.ibm.com/products/ilog-cplex-optimization-studio){:target="_blank"} |
| FICO® Xpress Solver | commercial | [FICO® Xpress Solver](https://www.fico.com/de/products/fico-xpress-solver){:target="_blank"} |

Commercial solvers such as Gurobi currently significantly outperform open-source solvers for large-scale problems. In some cases, using a commercial solver may be necessary to obtain a feasible solution. However, open-source solvers are being improved recently, and some of them already perform very well for small to medium-sized problems. Please check the [solver benchmarking results](https://openenergybenchmark.org/dashboard/main-results){:target="_blank"} to compare their performance.

To use another open-source solver, add it to your local environment with `pixi add`:

=== "on Mac or Linux"

    ```bash
    pixi add ipopt coincbc
    ```

=== "on Windows"

    ```bash
    pixi add ipopt glpk
    ```

This changes `pixi.toml` and `pixi.lock`. Do not commit these changes, unless the solver should be added for everyone.

On Windows, new versions of ``ipopt`` have caused problems. Consider downgrading to version 3.11.1, e.g. with `pixi add ipopt==3.11.1`.

To use Gurobi, you also need a valid Gurobi licence file (`gurobi.lic`) on your computer. Without a licence, use HiGHS.

## Set up the default configuration

PyPSA-SPICE requires two configuration files:

1. **`base_config.yaml`**: Located in the project root directory, this file contains general configurations needed to set up the initial input data structure.

2. **`scenario_config.yaml`**: Located inside each scenario folder, this file contains scenario-specific configurations. It is only used after the input data structure has been created.

To get started, configure `base_config.yaml` first, then run the data setup process. Once complete, you can configure individual scenarios using their respective `scenario_config.yaml` files. For detailed configuration options, refer to [model-builder-configuration](input-data/model-builder-configuration.md).

## Quick execution of the model builder using template data

To have a first glance of how the model builder works, template data in `data/example` folder can be used. You can run the entire workflow with the following command:

```bash title="Running the entire workflow"
pixi run solve
```

This runs `snakemake -call`, which uses all available CPU cores. To choose the number of jobs and threads, run Snakemake through pixi directly:

```bash title="Running the entire workflow with 1 job and 4 threads"
pixi run snakemake -j1 -c4 solve_all_networks # (1)!
```

1. `-j1` means running only 1 job in parallel at a time and `-c4` means allowing each job to use up to 4 CPU threads.

For more information, please refer to the [Snakemake documentation](https://snakemake.readthedocs.io/en/stable/index.html){:target="_blank"} to adjust the cores and threads to use.
