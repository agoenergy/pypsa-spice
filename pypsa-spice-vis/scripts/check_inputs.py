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


def render_checks(checks: list[dict]) -> None:
    """Render every check with what it covers, and whether it passed.

    Parameters
    ----------
    checks : list[dict]
        Checks from check_scenario, each with "title", "detail", "level" and
        "problem_count".
    """
    for check in checks:
        count = check["problem_count"]
        if count == 0:
            status = ":green[:material/check_circle:]"
            title = f"**{check['title']}**"
        else:
            color = "red" if check["level"] == "error" else "orange"
            status = f":{color}[:material/cancel:]"
            title = f"**{check['title']}** · {count} problem{'s' if count > 1 else ''}"
        st.markdown(f"{status} {title}  \n{check['detail']}")


def main() -> None:
    """Render the input check page for the scenario selected in the sidebar."""
    st.title(":material/fact_check: Check inputs")
    if not st.session_state.input_sce1:
        st.info("The selected project has no input scenario to check.")
        return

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

    result = stored["result"]
    errors = result["errors"]
    unfilled = result["unfilled"]
    if not errors and not unfilled:
        st.success(
            f"All {len(result['checks'])} checks passed on {result['files_checked']} "
            f"files of {selection[2]}: the inputs match `base_config.yaml` and are "
            "filled in.",
            icon=":material/check_circle:",
        )
        render_checks(result["checks"])
        return

    # Overview of all checks first, then the problems file by file
    render_checks(result["checks"])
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
