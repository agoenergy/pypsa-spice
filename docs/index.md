<!--
-*- coding: utf-8 -*-
SPDX-FileCopyrightText: PyPSA-SPICE Developers
SPDX-License-Identifier: GPL-2.0-or-later
-->

# PyPSA-SPICE: PyPSA-based Scenario Planning and Integrated Capacity Expansion

<!-- badges-begin -->
[![License][license badge]][license]{:target="_blank"}
[![Release][Release badge]][Release]{:target="_blank"}
[![PyPSA version][PyPSA version badge]][PyPSA version]{:target="_blank"}
[![Python version][Python version badge]][Python version]{:target="_blank"}
[![Snakemake][Snakemake badge]][Snakemake]{:target="_blank"}
[![Pixi][Pixi badge]][Pixi]{:target="_blank"}
[![Code style][Code style badge]][Code style]{:target="_blank"}
[![Lint][Lint badge]][Lint]{:target="_blank"}
[![Pylint][Pylint badge]][Pylint]{:target="_blank"}

[license badge]: https://img.shields.io/badge/license-GPL--2.0--or--later-blue?logo=gnu&logoColor=white
[license]: https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html

[Release badge]: https://img.shields.io/github/v/release/agoenergy/pypsa-spice?logo=github
[Release]: https://github.com/agoenergy/pypsa-spice/releases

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

!!! info
    If you are considering using this model builder, please reach out to us at [modelling@agora-thinktanks.org](mailto:modelling@agora-thinktanks.org){:target="_blank"}. We would be happy to help you get started.
    If you encounter a bug, please create a [new issue](https://github.com/agoenergy/pypsa-spice/issues){:target="_blank"}. For new ideas or feature requests, you can start a conversation in the [discussions](https://github.com/agoenergy/pypsa-spice/discussions){:target="_blank"} section of the repository.

[PyPSA-SPICE](https://agoenergy.github.io/pypsa-spice/) is an open-source model builder for assessing national mid-/long-term energy scenarios using a least-cost, multi-sectoral optimisation approach based on the [PyPSA](https://pypsa.org/){:target="_blank"} framework. It can be used to build models that represent one or more countries across multiple interconnected nodes linked by electricity transmission. Within each region, it models the integration of the power, heat, and transport sectors.

The model workflow has been designed to be more accessible compared to other PyPSA-based models, though basic Python coding knowledge is required.

![PyPSA-SPICE_single_node_energy_flow](assets/images/pypsa-spice_intro.jpg)

## Key Features of PyPSA-SPICE

- Assessment of national or regional mid-/long-term energy scenarios using a least-cost optimisation approach based on the [PyPSA](https://pypsa.org/){:target="_blank"} framework.
- Co-optimisation of generation, capacity, and interconnector expansion at hourly resolution.
- Power plants are represented at technology resolution, with user-defined clustering within technologies as needed.
- Straightforward model creation for new countries and/or regions defined by the user.
- Easy integration of custom data into the model.
- Several pre-defined custom constraints including energy independence, reserve margin, and must-run constraints on thermal generators.
- Flexible sectoral coverage: base power sector model can be complemented with industry and transport sectors for full energy system investigation.
- [PyPSA-SPICE-Vis](visualisation-tool/pypsa-spice-vis.md) as a visual tool for easy visualisation of model outputs.
- Extensive documentation to facilitate working with the model.

## Types of models outside the scope of PyPSA-SPICE

PyPSA-SPICE is not designed for modelling power or energy systems with very high geographic resolution, such as load flow modelling. Instead, it prioritizes ease of building country- or region-level models using manually provided custom data. For this reason, it is best suited for models with a maximum of 10–15 regional nodes.

- For higher geographic detail other open-source PyPSA-based frameworks can be used:
  - [PyPSA-Eur](https://github.com/pypsa/pypsa-eur){:target="_blank"}
  - [PyPSA-meets-Earth](https://github.com/pypsa-meets-earth/pypsa-earth){:target="_blank"}

- PyPSA-SPICE requires total energy demand as an input and does not optimize total demand, modal shifts, or other demand-side dynamics.  

## Studies conducted using PyPSA-SPICE

Please refer to [publication](tutorials-and-examples/publication.md) to see the publications or studies
using the PyPSA-SPICE model builder.

## Visualisation of PyPSA-SPICE Results

To make it easy to visualise and compare scenario outputs, we provide an open-source
library [PyPSA-SPICE-Vis](visualisation-tool/pypsa-spice-vis.md) within the model builder.

## Citing PyPSA-SPICE

Please use the citation below:

- Agora Think Tanks (2025): PyPSA-SPICE: PyPSA-based Scenario Planning and Integrated Capacity Expansion

## Contributing

We welcome contributions from anyone interested in improving this project. Please take a moment to review our [contributing guide](contributing/contributing.md) and [code of conduct](contributing/code_of_conduct.md).
If you have ideas, suggestions, or encounter any issues, feel free to open an issue or submit a pull request on GitHub.

## Maintained by

[![AgoraEW](assets/images/Agora_EW.png)](https://www.agora-energiewende.org/)

## Supported by

[![CASE](assets/images/CASE.png)](https://caseforsea.org/) [![INETTT](assets/images/INETTT.png)](https://www.inettt.org/)

## License

Copyright &copy; [PyPSA-SPICE developers](references/developers.md)

PyPSA-SPICE is licensed under the open source [GNU General Public License v2.0 or later](https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html)
with the following information:

The documentation is licensed under [CC-BY-4.0](https://interoperable-europe.ec.europa.eu/licence/creative-commons-attribution-40-international-cc-40).

The repository uses [REUSE](https://reuse.software/) to expose the licenses of its files.
