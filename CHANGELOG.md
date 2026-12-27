# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Template:
```
## [0.0.0] - Name of Release - 20YY-MM-DD

### Added
- [(#)]()
### Changed
- [(#)]()
### Removed
- [(#)]()
```

## [Unreleased]

### Added
- SpiceEV strategy oemof_solph as `strategy_deps`: charging of the whole simulated period optimized by a linear optimization in SpiceEV (needs SpiceEV with oemof_solph objective)
- config option `oemof_objective_path`: objective file of oemof_solph (cost components selected and weighted per station), passed to SpiceEV and copied to the input data of the output directory
- capex rates of grid connection (EUR/kW/a) and stationary storage (EUR/kWh/a) per station computed from `cost_params.json` and passed to SpiceEV as strategy option `oemof_objective_rates` in every simulation run; rates that can't be computed are logged per station (only if oemof_solph is used)
- price components (procurement, commodity) contained in the price time series per station passed to SpiceEV as strategy option `oemof_price_components`
- storage capacity optimized by oemof_solph written to the station's battery and used by cost calculation, report and later runs
- row "stationary storage capacity" in summary_vehicles_costs.csv (capacity per station and cumulated), only if a storage capacity was optimized by oemof_solph
- example config `data/examples/configs/oemof_strategy.cfg` with `oemof_objective.json`, `electrified_stations_depot.json` and `rotation_filter_oemof.csv`
- documentation of oemof_solph in SimBA: config option, oemof objective file, cost parameters used by the objective, interplay with distributed, optimization vs. cost calculation method, optimized storage capacity
- config option `data_dir`: base directory for relative input and output paths ([#242](https://github.com/rl-institut/SimBA/pull/242))
- config option `plot_language`: extended plots in English or German ([#239](https://github.com/rl-institut/SimBA/pull/239))
- this changelog
- charging curves as C-rate (kW per kWh capacity): `charging_curve_c_rate` / `discharge_curve_c_rate` for vehicle types and stationary batteries, and `charging_curve_c_rate` in the station optimizer config; absolute curves are converted on input (needs SpiceEV with C-rate charging curves)
### Changed
- **Breaking:** all energy prices are in ct/kWh, including `price_csv` values after `factor` (requires SpiceEV `dev` with ct/kWh price series); capex per kWh stays in €/kWh
- example price time series scaled to ct/kWh, `price_csv` `factor` set to 1 in all examples
- **Breaking:** `price_csv` with only `virtual_column` is read correctly (before: last column read as commodity); without any column name the last column is read as procurement price (before: commodity), with a warning. Example `price_csv` entries now name `procurement_column`. The cost calculation method `balanced_market` bills only a commodity series, so a price series read as procurement falls back to fixed prices there; name `commodity_column` to keep it billed
- random price signals and default grid connector cost in ct/kWh
- extended GC power plot shows the price of every station with a `price_csv` (sum of its columns), for all strategies; pseudo-random prices (no `price_csv`) are no longer plotted, also not for balanced_market
- extended GC power plot: price and battery axes are scaled so that their ticks lie on the grid lines of the power axis (zero lines aligned, no clipping); the power axis keeps its own limits; with price and stationary battery, the legend is placed right of the battery axis instead of on top of it
- `variable_*` cost calculation without price series falls back to the matching `fixed_*` method with a warning (previously electricity costs were reported as 0)
- absolute `charging_curve` / `discharge_curve` (kW) of vehicle types stay a regular input: converted to C-rate once on input with the given capacity, so the power scales with later capacity changes; giving both forms aborts
- absolute `charging_curve` / `discharge_curve` (kW) of stationary batteries deprecated: converted once on input with the given capacity, with a warning showing the converted curve. The example station battery uses a C-rate curve (rounded: 0.17 C = 51 kW instead of 50 kW), the example vehicle types stay in kW (same results as before)
- station optimizer `battery_capacity` keeps the C-rate of the charging curves: the charging power now scales with the overwritten capacity (before: same kW, other C-rate)
- storage sizing re-runs start from the last optimized capacity instead of the given storage; later runs without sizing simulate the optimized storage
- stationary storage with capacity 0 (input or optimized) means no storage: no storage costs (no `capex_fix`) and no storage in later runs
- default `peak_load_window_power_deps` and `peak_load_window_power_opps` increased to 100000 kW ([#247](https://github.com/rl-institut/SimBA/pull/247))
- fixed legend z-order for multiple axes in extended plots ([#235](https://github.com/rl-institut/SimBA/pull/235))
- tests: matplotlib Agg backend, pandas fix, updated test requirements ([#240](https://github.com/rl-institut/SimBA/pull/240), [#241](https://github.com/rl-institut/SimBA/pull/241), [#245](https://github.com/rl-institut/SimBA/pull/245))
- `.gitignore`: local agent workflow files ([#251](https://github.com/rl-institut/SimBA/pull/251))
### Removed
- fallback from station price series to SpiceEV's price column in the cost calculation

## [2.0.0] - 2025-05-14

### Added
- SpiceEV sub-strategies per station type and cost calculation per strategy and station type
- modes `split_negative_depb` (split and recombine rotations), `load_pickle` and `create_pickle_in_report`
- extended output plots, report of maximum number of charging stations and peak load window power
- cost calculation extended: annual costs per km, PV investment, costs per grid connector, grid operator
- multiple price time series per grid connector, idle consumption, new vehicle assignment
- `scenario_name`, `create_trips_in_report`, separate log levels for console and file, option to disable output
### Changed
- SpiceEV cost calculation refactored, various fixes in station optimization and cost calculation

## [1.0.0] - Initial Release SimBA - 2023-08-10

### Added
- first release
