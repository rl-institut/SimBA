
.. _simba_features:

Features of SimBA
=================

.. _consumption_analysis:

Consumption analysis
--------------------

The consumption can be calculated in two ways: Either with a constant average specific consumption or with a trip specific consumption, where the consumption depends on the temperature, the incline, the level of loading and the average speed.

To use a constant consumption, this value can be defined in the :ref:`vehicle_types` as "mileage" in the unit of [kWh/km]. To use the trip specific consumption, a consumption table needs to be created with data for each vehicle type. The path to the consumption table is assigned to the variable "mileage" in :ref:`vehicle_types`. The consumption table should have the columns "vehicle_type", "level_of_loading", "incline" ,"mean_speed_kmh", "t_amb", "consumption_kwh_per_km" and its creation is at ths point of development not part of SimBA. The consumption for each trip is then calculated by interpolation of the datapoints provided in the table.

The level_of_loading describes the share between an empty vehicle (0) and a fully loaded vehicle (1) and can be handed over in two ways: Either directly as a column in :ref:`schedule` with specific values for each individual trip or as an input file "default_level_of_loading.csv" (path defined in :ref:`config`) containing values for each hour of the day. SimBA will first look into schedule and take this value and if it is not defined take the one from the .csv file. The temperature information is obtained in the same way as the level of loading and should be given in °C. In order to calculate the consumption based on the incline, an extra "all_stations.csv" file (path defined in :ref:`config`) has to be provided containing information on the elevation in m of each station. The incline is then calculated as the average incline between start and stop of the trip, which is an assumption that creates good results for vehicles with recuperation technology, as most electric vehicles have. The mean speed is calculated using the information provided in :ref:`schedule` about duration and length of each trip.


.. _vehicle_dispatch:

Vehicle Dispatch
----------------

To allocate the rotations to vehicles, vehicles of the needed type to fulfil the rotation are used. If no suitable vehicle is available, a new vehicle is created. The suitability depends on the chosen value of assign_strategy. Possible options are "adaptive" and "fixed_recharge". If no value is provided "adaptive" is used.


adaptive
###############
A vehicle is defined as "available" if it is currently not serving another rotation, is of the same vehicle type, is at the same depot and if it had approximately enough time after return to the depot to be charged to service the next rotation. If multiple vehicles can service the same rotation, the vehicle with a lower expected SoC after charging and before leaving is used. The dispatch differs between opportunity and depot rotations. A vehicle is only assigned to a depot rotation if its expected SoC at time of departure is equal or greater than a) the SoC needed for this rotation or b) the desired_soc from :refconfig. A vehicle can be assigned to an opportunity rotation if its SoC is less than the needed SoC, if the charge during the last standing time is enough to service the rotation or if the expected SoC is equal or greater than the desired_soc from :refconfig. This can happen when the previous rotation ended with a negative SoC. This design decision is made to simplify the expected mode chain of.

["sim", "neg_depb_to_oppb", "station_optimization", "report"]

This way depot rotations can not be negative because of their previous rotation and therefore not wrongly switched to opportunity rotations. Opportunity rotations can be negative because of their previous rotation, but this is handled during station_optimization. In these cases the rotation will not be negative when the previous rotation can be made positive by adding electrified stations.

The strategy considers the maximum available power of the current depot charging station, the default_buffer_time_deps and the charging curve of the vehicle. Since SoCs are calculated numerically which is different from SpiceEV the vehicle dispatch can lead to slightly negative rotations. The error is not expected to exceed -1%.


fixed recharge
###############
A vehicle is defined as "available" if it is currently not serving another rotation, has the same depot and if it had approximately enough time after return to the depot to be charged to a fixed value defined by min_recharge_deps_oppb or min_recharge_deps_depb from the :ref`config` together with the respective battery capacity of the vehicle and assuming the maximum available power of the current depot charging station. The minimum standing time is calculated along the numeric charging curve of the vehicle type (limited by the power of the depot charging station, including the battery efficiency), the same curves that are used by the "adaptive" strategy. This matters especially for rotations that use most of the battery capacity, since charging power usually decreases at high SoC. It is assumed that the rotation started at desired_soc_deps, so the vehicle arrives with desired_soc_deps minus the consumption of the rotation. The standing time is the time needed to recharge the consumption, at most min_recharge_deps_oppb or min_recharge_deps_depb of the capacity. Below a SoC of 0, the charging power at SoC 0 is used. The default_buffer_time_deps and the time discretization of the simulation (a vehicle can only start charging at the next simulation time step) are not considered, so vehicles may still be dispatched with slightly less than the min_recharge values.



Charging simulation
-------------------

The charging simulation is carried out in the open source software `SpiceEV <https://github.com/rl-institut/spice_ev>`_, that is included in SimBA as a package. SimBA therefore uses SpiceEVs charging strategy "distributed", that allows to separate the charging strategy depending on the station type. The station types can be either depot charging station (deps) or opportunity charging station (opps). The charging strategy that is applied at depot and opportunity charging stations can be chosen in the config as "strategy_deps" respectively "strategy_opps", together with the strategy options. See the SpiceEV documentation for the description of all possible `strategies <https://spice-ev.readthedocs.io/en/latest/charging_strategies_incentives.html>`_ and  `options <https://spice-ev.readthedocs.io/en/latest/simulating_with_spiceev.html#strategy-options>`_.

.. _oemof_solph_simba:

Optimized charging with oemof_solph
###################################

With ``strategy_deps = oemof_solph``, SpiceEV plans the charging of the whole simulated period with a linear
optimization that minimizes the annual costs the charging can influence, as selected and weighted in the
:ref:`oemof_objective` file (``oemof_objective_path`` in the :ref:`config`). The optimization and its objective are
described in the `SpiceEV documentation <https://spice-ev.readthedocs.io/en/latest/charging_strategies_incentives.html#oemof-solph>`_.
An example is given in ``data/examples/configs/oemof_strategy.cfg``.

**Interplay with distributed.** SimBA runs SpiceEV's strategy distributed, oemof_solph is its depot strategy.
It only knows the depots, and all :ref:`electrified_stations` must be depots (type "deps"): oemof_solph can't plan
charging at opportunity stations, SpiceEV aborts otherwise. oemof_solph aborts as well if a vehicle would reach a
negative SoC even when charging with full power at every depot stay, so rotations with negative SoC have to be removed
or changed beforehand (e.g. with a rotation filter). SimBA passes the cost parameters, the time windows, and per
station the information SpiceEV can't derive itself: the capex rates of grid connection and stationary storage (see
:ref:`cost_params`) and which components (procurement, commodity) the price time series of the station contains. This
is done for every simulation run, including the runs of later modes.

**Optimization vs. cost calculation.** ``electricity_costs_method`` in the :ref:`oemof_objective` file defines the
energy prices and the relevant peak of the optimization, ``cost_calculation_method_deps`` in the :ref:`config` the
method of the :ref:`cost_calculation` after the simulation. Both are independent, e.g. optimizing with variable_w_plw
and evaluating with fixed_w_plw is possible. Both are logged per station. Differences between objective value and
calculated costs also result from weights other than 1, virtual costs (only in the optimization), the value added tax
(not in the optimization) and the billing assumptions made before the optimization.

**Optimized storage capacity.** If ``stationary_storage_sizing`` is active at a station, the optimized capacity is
written to the station's battery after the simulation. The :ref:`cost_calculation` (stationary storage costs) and the
report use it. Later modes that simulate again start from the battery given in the :ref:`electrified_stations` and
either optimize it again or, without sizing, use the given capacity. An optimized capacity of 0 kWh means no storage
for good: the cost calculation treats the station as without storage (no ``capex_fix``) and later runs create no
storage there. A battery with capacity 0 in the :ref:`electrified_stations` is treated the same way.

.. _generate_report:

Generate report
---------------

The generation of the report is implemented as a mode, that can be activated with the keyword "report" in modes (:ref:`report`). The report generates most of the output files. The report can be called any number of times e.g. mode = ["sim", "report", "neg_depb_to_oppb", "report", "service_optimization", "report"]. For each report, a sub-folder is created in the output directory (as defined in the :ref:`config`)  named "report_[nr]" with the respective number.

The generation of the report can be modified using flags in :ref:`config`.

1. If ``cost_calculation`` is set, each report will also generate the file "summary_vehicles_costs.csv".
2. If ``extended_output_plots`` is set, more plots will be saved to "extended_plots" in the report directory. These plots include the number of active rotations over time, a distribution of charge types, histograms of rotation consumption and distance as well as station-specific power levels.

Default outputs
###############

| **Grid Connector Overview (gc_overview.csv)**
| Contains information about charging stations, including their names, types, maximum power, maximum number of charging stations, total energy usage, and use factors for the least, second least, and third least utilized charging stations.

| **Grid Connector Time Series (gc_power_overview_timeseries.csv)**
| Time series of power flow in kW for every grid connector

| **Rotation SoC Data (rotation_SoCs.csv)**
| Time series of SoC for each rotation.

| **Vehicle SoC Data (vehicle_SoCs.csv)**
| Time series of SoC for each vehicle.

| **Rotation Summary (rotation_summary.csv)**
| Contains data related to the rotation of vehicles, including the start and end times of each rotation, the type and ID of the vehicle, the depot name, the lines the vehicle traveled, total energy consumption in kWh, distance traveled in m, and various charging-related metrics such as charging type and SoC at arrival, minimum SoC and if the rotation had negative SoC values.

| **Overview Plots (run_overview.pdf and run_overview.png)**
| Contains plots for SoCs for every vehicle, power at each charging station, batteries, external loads and feed-ins as well as price time series for each station.

| **Station Data Summary (simulation_station_xy.json)**
| Contains information about the simulation interval, grid connector, photovoltaics, charging strategy, average flexible power range per time window, total drawn energy from the grid, average duration of standing events, maximum drawn power, total energy fed into the grid, maximum stored energy in each battery, number of load cycles for stationary batteries and vehicles, and number of times vehicle SoC was below the desired SoC on departure.

| **Station Data Time Series (simulation_timeseries_station_xy.csv)**
| Contains station specific time series including price of electricity, grid supply, fixed loads, battery power, energy stored in battery, flex band boundaries, battery feed, charging station power use, occupied charging stations and charging stations in use as well as vehicles which are at the station.

| **Overview on costs and vehicles (summary_vehicles_costs.csv)**
| If cost_calculation is activated, this file contains the cost report as described below in :ref:`cost_calculation`.

| **Used modes (used_modes.txt)**
| This text file lists all modes executed until the report is created.

.. _cost_calculation:

Cost calculation
################
| **Cost calculation (summary_vehicles_costs.csv)**
| This is an optional output which calculates investment and maintenance costs of the infrastructure as well as energy costs in the scenario. The costs are calculated based on the price sheet, given as input in the :ref:`cost_params`.
| The energy costs and the grid connector costs are specific for each grid operator, as given by the :ref:`cost_params`.
| The following costs are calculated as both total and annual, depending on the lifetime of each component. See `SpiceEV documentation <https://spice-ev.readthedocs.io/en/latest/charging_strategies_incentives.html#incentive-scheme>`_ for the calculation of electricity costs.

* Investment
    * **Buses**: Costs for all buses used in the simulation. Costs include battery swaps, depending on the lifetime of both buses and batteries.
    * **Charging infrastructure**: Costs for all depot and opportunity charging stations, depending on the number of actually used charging stations at each grid connector.
    * **Grid connectors**: Costs for grid connectors and transformers, depending on the voltage level and the distance to the grid.
    * **Garages**: Costs for workstations and charging infrastructure at garages.
    * **Stationary storages**: Costs for stationary batteries at depot and opportunity stations, depending on its capacity [kWh].
    * **Feed-in**: Costs for feed-in (power generation plant such as PV modules) at depot and opportunity stations, depending on its capacity [kW].
* Maintenance
    * Depending on the lifetime of each component maintenance costs are calculated for buses, charging infrastructure, grid connectors,  stationary storages and feed-in.
* Electricity
    * **Power procurement**: Costs for the procurement of energy.
    * **Grid fees**: Costs for power and energy price, depending on the voltage level and the utilization time per year.
    * **Taxes**: Taxes like electricity taxes, depending on given taxes by price sheet.
    * **Feed-in remuneration**: Remuneration for electricity fed into the grid.

As result the following table is saved as CSV. The first two columns of the csv file are "parameter" and "unit" as descibed below. The third column "cumulated" returns the results for the whole scenario. In the consecutive columns, the results for each electrified station are displayed separately. Be aware that:

* Busses, that start or stop at more then one depot are displayed in each column of the respective electrified station, but only once in the column "cumulated", so the sum of all depots in not necessarily equal to the sum of all electrified stations. This is valid for both number of vehicles and investment costs.
* Costs are only calculated for :ref:`electrified_stations`. Vehicles for rotations starting at non electrified stations get added to the column "Non_elctrified_station".


+-------------------------------------+----------+-----------------------------------------------------------------------+
|**parameter**                        | **unit** | **description**                                                       |
+=====================================+==========+=======================================================================+
|c_vehicles                           | EUR      | Investment costs of all buses                                         |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_gcs                                | EUR      | Investment costs of all grid connectors                               |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_cs                                 | EUR      | Investment costs of all charging stations                             |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_garage_cs                          | EUR      | Investment costs of charging stations at garages                      |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_garage                             | EUR      | Investment costs of garages itself                                    |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_garage_workstations                | EUR      | Investment costs of working stations at garages                       |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_stat_storage                       | EUR      | Investment costs of stationary storages                               |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_feed_in                            | EUR      | Investment costs of feed in (power generation plant)                  |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_invest                             | EUR      | Sum of all investment costs                                           |
+-------------------------------------+----------+-----------------------------------------------------------------------+
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_vehicles_annual                    | EUR/year | Annual investment costs of all buses                                  |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_gcs_annual                         | EUR/year | Annual investment costs of all grid connectors                        |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_cs_annual                          | EUR/year | Annual investment costs of all charging stations                      |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_garage_annual                      | EUR/year | Sum of annual investment costs of garages                             |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_stat_storage_annual                | EUR/year | Annual investment costs of all stationary storages                    |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_feed_in                            | EUR/year | Annual investment costs of all feed-ins                               |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_invest_annual                      | EUR/year | Sum of all annual investment costs                                    |
+-------------------------------------+----------+-----------------------------------------------------------------------+
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_maint_gc_annual                    | EUR/year | Annual maintenance costs of grid connectors                           |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_maint_infrastructure_annual        | EUR/year | Annual maintenance costs of charging stations and stationary storages |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_maint_vehicles_annual              | EUR/year | Annual maintenance costs of buses                                     |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_maint_stat_storage_annual          | EUR/year | Annual maintenance costs of stationary storages                       |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_maint_feed_in_annual               | EUR/year | Annual maintenance costs of feed-in                                   |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_maint_annual                       | EUR/year | Sum of annual maintenance costs                                       |
+-------------------------------------+----------+-----------------------------------------------------------------------+
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_el_procurement_annual              | EUR/year | Annual costs of power procurement                                     |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_el_power_price_annual              | EUR/year | Annual grid fee for highest load peak                                 |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_el_energy_price_annual             | EUR/year | Annual grid fee for drawn energy                                      |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_el_taxes_annual                    | EUR/year | Annual costs for all electricity related taxes                        |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_el_feed_in_remuneration_annual     | EUR/year | Annual feed-in remuneration                                           |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_el_storage_level_correction_annual | EUR/year | Storage level cost correction, see below. 0 if not activated          |
+-------------------------------------+----------+-----------------------------------------------------------------------+
|c_el_annual                          | EUR/year | Sum of all annual electricity costs, including the correction above   |
+-------------------------------------+----------+-----------------------------------------------------------------------+

.. _storage_level_cost_correction:

Storage level cost correction
##############################

Electricity costs are annualized based on the simulated period (see above). If a stationary
battery or a vehicle battery ends the simulation with a different amount of stored energy than
it started with, that one-off difference is scaled up (or down) as if it recurred every such
period over the whole year, distorting the annual cost figure. This is most noticeable for short
simulated periods and large stationary batteries, e.g. a battery starting empty that is charged
once during the simulation: without correction, that single charging event would be counted as if
it happened repeatedly throughout the year.

Setting the flag ``clean_costs_storage_level`` in the config activates a correction for this: for
every stationary battery and every vehicle battery, the difference between the energy stored at
the end and at the start of the simulation is priced and added to (or subtracted from) the
electricity costs, so that scenarios with different storage end states stay comparable. Only the
energy-proportional part of the electricity costs is corrected (grid fees and taxes that scale
with kWh, not with peak power); investment and maintenance costs are unaffected.

The price per kWh used for the correction is derived from the electricity costs actually billed
at each grid connector: power procurement, commodity charge, levies, fees and taxes, but without
the value added tax on capacity costs. For the ``variable_*`` cost calculation methods, the
procurement and commodity series given in the station's price CSV make the price vary over
time; parts not given in the CSV (static values from the cost parameters), as well as levies,
fees and taxes, are added as a constant. For all other methods the price is constant over the
simulation. In both cases, the price weighted by the energy drawn from the grid equals the billed
energy-proportional costs. If no electricity costs could be calculated for a grid connector, no
correction is applied there.

* If a device ends up with **more** stored energy than at the start, that surplus is priced with a
  moving average of the device's own charging history (similar to weighted-average inventory
  costing), so that historically cheap charging that has since been consumed again does not count
  towards the value of what is still stored at the end. The corresponding cost is then subtracted,
  since that energy was bought but not (yet) used for driving.
* If a device ends up with **less** stored energy than at the start, the plain volume-weighted
  average price of the device's own charging events is used to estimate what it would typically
  cost this device to recharge. The corresponding cost is then added.

A vehicle's correction is booked to the grid connector of its last started rotation, regardless of
where it charged in between. Stationary batteries are booked to their own grid connector. The
correction for each grid connector is logged (and written to the log file) when it is applied,
showing the electricity costs before and after the correction and the size of the adjustment. The
correction amount itself (the delta only) is listed separately as
``c_el_storage_level_correction_annual`` in ``summary_vehicles_costs.csv``, in addition to being
folded into ``c_el_annual``.

Negative vehicle SoC (from rotations that are not feasible) is treated as 0 kWh for the
correction. Energy charged to bring a vehicle back up from a negative SoC to 0 has paid for
driving that already happened, so it is not counted as stored surplus. Likewise, a vehicle ending
the simulation below 0 is only corrected for the energy missing down to 0; the remainder was
never bought during the simulation and is not storage drift.

PV attribution for stationary batteries
****************************************

If a grid connector has local PV generation (``energy_feed_in``), part of a stationary battery's
charging may physically come from that PV instead of the grid. Since PV, bus charging and battery
charging all draw from the same grid connector, there is no way to measure which kWh came from
which source - any split is a bookkeeping convention, not a measurement. The storage level
correction uses the following convention, in order of priority:

1. PV generation first covers the grid connector's "other" load (fixed loads and bus charging).
2. Any remaining PV surplus is available to charge the stationary battery.
3. PV surplus beyond what the battery can use is fed into the grid.
4. Battery charging not covered by PV surplus comes from the grid.

For each timestep in which the battery charges, the share of that charging covered by PV surplus
is valued at the feed-in remuneration for this grid connector's PV plant (the opportunity cost of
using it for self-consumption instead of feeding it into the grid) instead of the grid price; the
remaining, grid-covered share of that same timestep keeps the ordinary grid price. A timestep is
only valued entirely at the feed-in remuneration if the PV surplus covers its entire charging
need; otherwise the two prices are blended in proportion to how much of that timestep's charging
came from each source. Vehicle charging is not split this way: under the priority order above,
buses are already served before the battery, so their charging is always priced at the regular
grid price. If the PV plant's nominal power exceeds the highest kWp tier of the price sheet, a
warning is logged and its feed-in remuneration is taken as 0 ct/kWh.

Optimization
------------

There are several options for optimizations that are implemented as :ref:`sim_modes`. These options are currently:

* :ref:`neg_depb_to_oppb`
* :ref:`neg_oppb_to_depb`
* :ref:`Service Optimization`
* :ref:`Station Optimization`

.. _consistency_check:

Consistency check
-----------------

SimBA makes certain assumption, that have to be valid to trust the results. these are:

* The trips inside a rotation are chronologically sorted
* The trip time is not negative, so the arrival of the trip is later or equal to its departure.
* The break time between trips is not negative, so the departure of the consecutive trip is later or equal to the arrival of the preceding trip.
* Each rotation has a defined and fixed depot, so the rotation starts and ends at the same station
* Every trip within a rotation starts where the previous trip ended

In order to test these assumptions, the flag "check_rotation_consistency" can be activated in the :ref:`config`, which will result in the display of cases where assumptions are broken in the console and in the log file. Additionally, the inconsistent rotations can be filtered out of the simulation by setting the "skip_inconsistent_rotations" flag to true.


.. _rotation_filter:

Rotation filter
---------------

Before all rotations specified in the :ref:`schedule` are simulated, there is the option to filter only the ones relevant to for the actual analysis. This is activated by setting the "rotation_filter_variable" in the :ref:`config` to either "include" to consider only certain rotations from the schedule, or to "exclude" to exclude certain rotations from the analysis. The list of rotations for both options is specified as "rotation_filter" in the Path paragraph of the :ref:`config`.

Logging
-------

SimBA uses the "logging" package for logging. All logging messages are both displayed in the console and written to a log file. The filepath and the loglevel can be defined in the :ref:`config`. Four log levels are available in the following order: DEBUG, INFO, WARN and ERROR. INFO includes INFO, WARN and ERROR but excludes DEBUG. Console and file can have a different log level.
