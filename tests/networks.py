# SPDX-FileCopyrightText: PyPSA-SPICE Developers

# SPDX-License-Identifier: GPL-2.0-or-later

"""Small test networks shared by the tests."""

import pandas as pd
import pypsa


def base_network(snapshots=4):
    """Return a network in country XY with a 10 MW load and 100 MW of fixed coal."""
    n = pypsa.Network(snapshots=range(snapshots))
    n.add("Bus", "XY_HVELEC")
    n.add(
        "Load",
        "load",
        bus="XY_HVELEC",
        p_set=pd.Series(10.0, n.snapshots),
        carrier="Electricity",
        country="XY",
    )
    n.add(
        "Generator",
        "coal",
        bus="XY_HVELEC",
        p_nom=100,
        marginal_cost=10,
        type="SubC",
        country="XY",
    )
    return n
