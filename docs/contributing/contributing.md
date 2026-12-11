<!--
-*- coding: utf-8 -*-
SPDX-FileCopyrightText: PyPSA-SPICE Developers
SPDX-License-Identifier: GPL-2.0-or-later
-->

# How to contribute

PyPSA-SPICE is an open-source repository and thus your contributions are welcome and appreciated!

If you are considering using this model builder, please reach out to us at [modelling@agora-thinktanks.org](mailto:modelling@agora-thinktanks.org){:target="_blank"}. We would be happy to help you get started.

If you encounter a bug, please create a [new issue](https://github.com/agoenergy/pypsa-spice/issues){:target="_blank"}. For new ideas or feature requests, you can start a conversation in the [discussions](https://github.com/agoenergy/pypsa-spice/discussions){:target="_blank"} section of the repository. For troubleshooting, please check the [troubleshooting](../user-guide/troubleshooting.md) guide for more information.

## Code style

If your contributions involve code changes, please follow the steps below to format your code before creating a pull request. This will help us review your changes more efficiently!

1. Fork the repository on GitHub
2. Clone your fork: `git clone https://github.com/<your-username>/pypsa-spice.git`
3. Fetch the upstream tags `git fetch --tags https://github.com/agoenergy/pypsa-spice/pypsa-spice.git`
4. Install the development environment with [pixi](https://pixi.sh): `pixi install -e dev` (see [Installation](../getting-started/installation.md))
5. Set up the linter and formatter: `pixi run -e dev pre-commit install` (see [Pre-commit](#pre-commit))
6. Open a new branch and write your code
7. Push your changes to your fork and create a pull request on GitHub

## Pre-commit

We use [pre-commit](https://pre-commit.com/) to maintain consistent code style and catch common errors before commits. It runs [ruff](https://docs.astral.sh/ruff/) for linting and formatting, and [pylint](https://pylint.readthedocs.io/). Their versions are set in `.pre-commit-config.yaml`, and the ruff rules in `pyproject.toml`. To check and format your changes automatically before each commit (recommended), run this command once:

```bash title="Initialize pre-commit"
pixi run -e dev pre-commit install
```

This will automatically check the changes which are staged before you commit them. To check all files at once, run `pixi run lint`. The same checks run on GitHub for every pull request.

## Tests

The tests are in the `tests/` folder and use [pytest](https://docs.pytest.org/). Run them from the root of the repository:

```bash title="Run all tests"
pixi run test
```

To run only the tests of one file, add its path, e.g. `pixi run test tests/test_build_skeleton.py`.

When you change `build_skeleton`, `input_consistency_check`, the custom constraints or the files they use, their tests also run automatically on GitHub for your pull request. Please make sure they pass, and add a test when you fix a bug, so it cannot come back unnoticed.

## Documentation

The documentation is in the `docs/` folder and is built with [Material for MkDocs](https://squidfunk.github.io/mkdocs-material/). To preview your changes while you edit, run:

```bash title="Preview the documentation"
pixi run docs
```

Then open <http://127.0.0.1:8001>. The page reloads every time you save a file. To also create the PDF version, run `pixi run docs-pdf`.
