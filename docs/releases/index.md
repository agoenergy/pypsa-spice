!!! info
    The features and bugfixes listed under **Upcoming** aren't released yet but will be included in the next version. If you'd like to try them early, you can switch to the `develop` branch. Just keep in mind that it's not stable and may contain issues. All previous releases are already available on the `main` branch.

## Upcoming
- Add demand side management options (load shedding and load shifting).
- Add operational runs to check system adequacy (LOLE and EENS).
- Add a curtailment penalty to the optimization objective to keep curtailment low.
- Support piecewise linear efficiency and rate curves for thermal power units.
- Add a control to set the legend order of stacked column charts in PyPSA-SPICE-Vis.
- Upgrade to a newer PyPSA version to use its latest features.
- Replace all `StorageUnit` components with `Store` components, as PyPSA will deprecate `StorageUnit`.

### Fixed
- Fix wrong timestamps in hourly output tables. They now use the real snapshots, so values after the peak hour added by `nth_hour` are no longer labelled too late, and `clustered` runs show the real dates of the representative days. ([:material-source-pull:172](https://github.com/agoenergy/pypsa-spice/pull/172) by @sasa821)

### Changed


### Notes

--8<-- "releases/v3.0.0.md"
--8<-- "releases/v2.1.0.md"
--8<-- "releases/v2.0.0.md"
--8<-- "releases/v1.1.1.md"
--8<-- "releases/v1.1.0.md"
--8<-- "releases/v1.0.0.md"
