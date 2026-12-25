# SPDX-FileCopyrightText: PyPSA-SPICE Developers

# SPDX-License-Identifier: GPL-2.0-or-later

"""Tests for the output tables in scripts/_post_analysis.py."""

import pandas as pd
from _post_analysis import get_model_year_snapshots  # from scripts/

from tests.test_custom_constraints import base_network


def test_model_year_snapshots_with_uneven_steps():
    """Hourly outputs keep the real time of each snapshot.

    1. Use the snapshots of a 5-hour step plus an extra peak hour at 07:00.
    2. Get the hourly snapshots for model year 2030.
    3. Each snapshot keeps its time, and only the year changes to 2030.
    """
    n = base_network()
    real = pd.to_datetime(
        ["2025-01-01 00:00", "2025-01-01 05:00", "2025-01-01 07:00", "2025-01-01 10:00"]
    )
    n.set_snapshots(real)

    snapshots = get_model_year_snapshots(n, year=2030)

    expected = pd.to_datetime(
        ["2030-01-01 00:00", "2030-01-01 05:00", "2030-01-01 07:00", "2030-01-01 10:00"]
    )
    pd.testing.assert_index_equal(snapshots, expected, check_names=False)


def test_model_year_snapshots_with_leap_weather_year():
    """A leap weather year still gives valid model-year snapshots.

    1. Use snapshots around 29 Feb 2024 (a leap year).
    2. Get the hourly snapshots for model year 2030 (not a leap year).
    3. Each snapshot keeps its hour of the year, so 29 Feb moves to 1 Mar.
    """
    n = base_network()
    real = pd.to_datetime(["2024-02-28 12:00", "2024-02-29 12:00", "2024-03-01 12:00"])
    n.set_snapshots(real)

    snapshots = get_model_year_snapshots(n, year=2030)

    expected = pd.to_datetime(
        ["2030-02-28 12:00", "2030-03-01 12:00", "2030-03-02 12:00"]
    )
    pd.testing.assert_index_equal(snapshots, expected, check_names=False)
