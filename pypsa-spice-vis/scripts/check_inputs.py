# SPDX-FileCopyrightText: PyPSA-SPICE Developers
#
# SPDX-License-Identifier: GPL-2.0-or-later

"""
Create the input check page.

Page runs the input consistency check of PyPSA-SPICE on the selected input scenario
and lists the errors and unfilled cells file by file.
"""

# pylint: disable=wrong-import-position
import sys
from pathlib import Path

import streamlit as st

# The repository's scripts/ folder, found from this file so the app works from any
# working directory. It is added as a folder, not imported as the "scripts" package,
# because "scripts" is already this app's own package.
REPO_SCRIPTS_DIR = str(Path(__file__).resolve().parents[2] / "scripts")
if REPO_SCRIPTS_DIR not in sys.path:
    sys.path.append(REPO_SCRIPTS_DIR)

from input_consistency_check import check_scenario  # noqa: E402


def render_problems_by_file(problems: list[dict[str, str]], is_error: bool) -> None:
    """Render one expander per file listing its problems.

    Parameters
    ----------
    problems : list[dict[str, str]]
        Problems from check_scenario, each a {"file": ..., "message": ...} dict.
    is_error : bool
        True to show the messages as errors, False to show them as warnings.
    """
    # Group the messages by file, keeping the order of the check.
    messages_by_file: dict[str, list[str]] = {}
    for problem in problems:
        messages_by_file.setdefault(problem["file"], []).append(problem["message"])

    for file_name, messages in messages_by_file.items():
        label = file_name or "Several files"
        with st.expander(f"{label} ({len(messages)})", expanded=is_error):
            for message in messages:
                if is_error:
                    st.error(message, icon=":material/error:")
                else:
                    st.warning(message, icon=":material/edit_note:")


def main() -> None:
    """Render the input check page for the scenario selected in the sidebar."""
    st.title(":material/fact_check: Check inputs")

    selection = (
        st.session_state.data_folder_name,
        st.session_state.project,
        st.session_state.input_sce1,
    )
    st.markdown(
        f"Check the input data of `data/{'/'.join(selection[:2])}/input/"
        f"{selection[2]}` against the years, currency and regions in "
        "`base_config.yaml`, as done before a model run."
    )

    # The check builds a reference skeleton and takes a few seconds, so it only
    # runs on a button press. The result is kept for the checked scenario.
    if st.button("Check inputs", icon=":material/play_arrow:", type="primary"):
        with st.spinner(f"Checking {selection[2]}..."):
            st.session_state.check_inputs_result = {
                "selection": selection,
                "result": check_scenario(*selection),
            }

    stored = st.session_state.get("check_inputs_result")
    if stored is None or stored["selection"] != selection:
        st.info("Press **Check inputs** to check the selected scenario.")
        return

    errors = stored["result"]["errors"]
    unfilled = stored["result"]["unfilled"]
    if not errors and not unfilled:
        st.success(
            f"All input data of {selection[2]} passed the check.",
            icon=":material/check_circle:",
        )
        return

    if errors:
        st.subheader(f":red[:material/error: Errors ({len(errors)})]")
        st.markdown("Fix these before running the model.")
        render_problems_by_file(errors, is_error=True)
    else:
        st.success("No errors found.", icon=":material/check_circle:")

    if unfilled:
        st.subheader(f":orange[:material/edit_note: Unfilled files ({len(unfilled)})]")
        st.markdown(
            'These files still have cells with "Please fill here" or empty cells.'
        )
        render_problems_by_file(unfilled, is_error=False)


if __name__ == "__main__":
    main()
