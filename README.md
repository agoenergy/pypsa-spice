<!--
-*- coding: utf-8 -*-
SPDX-FileCopyrightText: PyPSA-SPICE Developers
SPDX-License-Identifier: GPL-2.0-or-later
-->
<picture align="center">
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/images/pypsa-logo_rgb_dark.svg">
  <img alt="PyPSA-spice banner" src="docs/assets/images/pypsa-logo_rgb.svg">
</picture>

# PyPSA-SPICE: PyPSA-based Scenario Planning and Integrated Capacity Expansion

<!-- badges-begin -->
[![License][license badge]][license]
[![Release][Release badge]][Release]
[![Docs][Docs badge]][Docs]
[![PyPSA version][PyPSA version badge]][PyPSA version]
[![Python version][Python version badge]][Python version]
[![Snakemake][Snakemake badge]][Snakemake]
[![Pixi][Pixi badge]][Pixi]
[![Code style][Code style badge]][Code style]
[![Lint][Lint badge]][Lint]
[![Pylint][Pylint badge]][Pylint]

[license badge]: https://img.shields.io/badge/license-GPL--2.0--or--later-blue?logo=gnu&logoColor=white
[license]: https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html

[Release badge]: https://img.shields.io/github/v/release/agoenergy/pypsa-spice?logo=github
[Release]: https://github.com/agoenergy/pypsa-spice/releases

[Docs badge]: https://img.shields.io/badge/docs-online-blue?logo=materialformkdocs&logoColor=white
[Docs]: https://agoenergy.github.io/pypsa-spice/

[PyPSA version badge]: https://img.shields.io/badge/dynamic/toml?url=https://raw.githubusercontent.com/agoenergy/pypsa-spice/feature/pixi/pixi.toml&query=%24.dependencies.pypsa&label=pypsa
[PyPSA version]: https://pypi.org/project/pypsa/

[Python version badge]: https://img.shields.io/badge/dynamic/toml?url=https://raw.githubusercontent.com/agoenergy/pypsa-spice/feature/pixi/pixi.toml&query=%24.dependencies.python&label=python&logo=python&logoColor=white
[Python version]: https://www.python.org/

[Snakemake badge]: https://img.shields.io/badge/dynamic/toml?url=https://raw.githubusercontent.com/agoenergy/pypsa-spice/feature/pixi/pixi.toml&query=%24.dependencies%5B%27snakemake-minimal%27%5D&label=snakemake&color=brightgreen
[Snakemake]: https://snakemake.readthedocs.io

[Pixi badge]: https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/prefix-dev/pixi/main/assets/badge/v0.json
[Pixi]: https://pixi.sh

[Code style badge]: https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json
[Code style]: https://github.com/astral-sh/ruff

[Lint badge]: https://img.shields.io/github/actions/workflow/status/agoenergy/pypsa-spice/pre-commit.yml?branch=develop&label=lint&logo=githubactions&logoColor=white
[Lint]: https://github.com/agoenergy/pypsa-spice/actions/workflows/pre-commit.yml

[Pylint badge]: https://img.shields.io/badge/dynamic/toml?url=https://raw.githubusercontent.com/agoenergy/pypsa-spice/develop/pyproject.toml&query=%24.tool.pylint.main%5B%27fail-under%27%5D&label=pylint&prefix=%E2%89%A5%20&color=brightgreen&logo=python&logoColor=white
[Pylint]: https://pylint.readthedocs.io

<!-- badges-end -->

> [!TIP]
> If you are considering using this model builder, please reach out to us at [modelling@agora-thinktanks.org](mailto:modelling@agora-thinktanks.org). We would be happy to help you get started.
> If you encounter a bug, please create a [new issue](https://github.com/agoenergy/pypsa-spice/issues). For new ideas or feature requests, you can start a conversation in the [discussions](https://github.com/agoenergy/pypsa-spice/discussions) section of the repository.

[PyPSA-SPICE](https://agoenergy.github.io/pypsa-spice/) is an open-source model builder for assessing national mid-/long-term energy scenarios using a least-cost, multi-sectoral optimisation approach based on the [PyPSA](https://pypsa.org/) framework. It can be used to build models that represent one or more countries across multiple interconnected nodes linked by electricity transmission. Within each region, it models the integration of the power, heat, and transport sectors.

The model workflow has been designed to be more accessible compared to other PyPSA-based models, though basic Python coding knowledge is required.

<!-- markdownlint-disable MD033 -->
<a href="docs/assets/images/pypsa-spice_intro.jpg">
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/images/pypsa-spice_intro.jpg">
  <img alt="PyPSA-SPICE_single_node_energy_flow" width="1000px" src="docs/assets/images/pypsa-spice_intro.jpg">
</picture>
</a>
<!-- markdownlint-disable MD033 -->

## Quick installation

In order to install the application, first make sure you have _git_, _conda_ and optionally _mamba_ installed.

Then, clone the source code from GitHub onto your local machine and navigate into the `pypsa-spice` directory. Finally, use the provided `environment.yaml` file to create the _conda_ environment.

```bash
git clone https://github.com/agoenergy/pypsa-spice.git
cd pypsa-spice
conda env create -f envs/environment.yaml
```

> **Note:** _mamba_ is a faster replacement for _conda_, but its installation is not mandatory. You can use _conda_ instead if you prefer. For installation of _mamba_, please refer to the [installation Guide](docs/getting-started/installation.md#install-python-dependencies)

Once _mamba_ is installed, you can also create the environment more quickly using:

```bash
mamba env create -f envs/environment.yaml
```

## Execution of the model builder using template data

To have a first glance of how the model builder works, template data in [example](data/example/) folder can be used. The following command can be executed to run the whole workflow at once. The command will use 1 core (`-j1`) and 1 thread (`-c4`) to execute. For more information, please refer to the [snakemake documentation](https://snakemake.readthedocs.io/en/stable/executing/cli.html) to adjust the cores and threads to use.

```bash
snakemake -j1 -c4 solve_all_networks
```

or

```bash
snakemake -call
```

For more information, please follow the guidance in this documentation website.

## Web workspace (beta)

> [!WARNING]
> The web workspace in [`pypsa-spice-web/`](pypsa-spice-web/) is a **beta version**. It is under active development and is not a fully released product: features, layouts, and the API may change, and some workflows are still incomplete. It saves edits directly to your input files, so keep your data under version control and check results before using them.

The web workspace is a browser interface to edit model inputs, configure scenarios, run the model, and explore results for a local PyPSA-SPICE project. It needs [Node.js](https://nodejs.org/) with `npm`. From the repository root, update the environment and start it:

```bash
conda env update -n hotpot -f envs/environment.yaml
conda activate hotpot
python pypsa-spice-web/app.py
```

Then open <http://127.0.0.1:8000/ui/>. See the [web workspace documentation](docs/visualisation-tool/web-workspace.md) for details.

## Citing PyPSA-SPICE

Please use the citation below:

- Agora Think Tanks (2025): PyPSA-SPICE: PyPSA-based Scenario Planning and Integrated Capacity Expansion

## Contributions

We welcome any contributions and additional spice to this project; please have a look
at [contributing guide](docs/contributing/contributing.md) and our [code of conduct](docs/contributing/code_of_conduct.md).
If you have any ideas, suggestions or encounter problems, feel free to file issues
or make pull requests on GitHub.

## Maintained by

<!-- markdownlint-disable MD033 -->
<a href="https://www.agora-energiewende.org/">
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/images/Agora_EW.png">
  <img alt="Agora Energiewende" width="200px" src="docs/assets/images/Agora_EW.png">
</picture>
</a>
<!-- markdownlint-disable MD033 -->

## Supported by

<!-- markdownlint-disable MD033 -->
<table>
  <tr>
    <td align="center">
      <a href="https://caseforsea.org/">
        <picture>
          <source media="(prefers-color-scheme: dark)" srcset="docs/assets/images/CASE.png">
          <img alt="CASE" width="200px" src="docs/assets/images/CASE.png">
        </picture>
      </a>
    </td>
    <td align="center">
      <a href="https://www.inettt.org/">
        <picture>
          <source media="(prefers-color-scheme: dark)" srcset="docs/assets/images/INETTT.png">
          <img alt="INETTT" width="200px" src="docs/assets/images/INETTT.png">
        </picture>
      </a>
    </td>
  </tr>
</table>
<!-- markdownlint-disable MD033 -->

## License

Copyright &copy; [PyPSA-SPICE developers](docs/references/developers.md)

PyPSA-SPICE is licensed under the open source [GNU General Public License v2.0 or later](https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html)
with the following information:

The documentation is licensed under [CC-BY-4.0](https://interoperable-europe.ec.europa.eu/licence/creative-commons-attribution-40-international-cc-40).

The repository uses [REUSE](https://reuse.software/) to expose the licenses of its files.
