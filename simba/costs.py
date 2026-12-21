import logging
import traceback
import warnings

import simba.schedule

import spice_ev.costs
import spice_ev.report
import spice_ev.scenario
import spice_ev.util


def calculate_costs(c_params, scenario, schedule, args):
    """ Calculates annual costs of all necessary vehicles and infrastructure.

    :param c_params: Infrastructure component costs and specific grid operator costs
    :type c_params: dict
    :param scenario: Information about the simulated scenario and all used parameters
    :type scenario: Scenario
    :param schedule: Information about the whole bus schedule and all used parameters
    :type schedule: Schedule
    :param args: Configuration arguments specified in config files contained in configs directory
    :type args: argparse.Namespace
    :return: cost object
    """
    cost_object = Costs(schedule, scenario, args, c_params)

    # Split the rotations to their home depots as a dict
    cost_object.set_gc_rotations()

    # Count the number of vehicles per gc
    cost_object.set_vehicles_per_gc()

    # Calculate the cost these vehicles
    cost_object.set_vehicle_costs_per_gc()

    # Calculate the cost of the grid connections including stationary and feed in costs
    cost_object.set_grid_connection_costs()

    # costs for charging stations
    cost_object.set_charging_infrastructure_costs()

    cost_object.set_garage_costs()

    # Get electricity costs from SpiceEV
    cost_object.set_electricity_costs()

    # Correct electricity costs for storage level drift between start and end of simulation
    cost_object.set_storage_level_cost_correction()

    # Calculate total annual costs
    cost_object.set_total_annual_costs()

    # Calculate the costs per kilometer
    cost_object.set_invest_per_total_km()

    # Set KPIs like total_energy per station, km of rotations per station, station type and more
    cost_object.set_various_kpis()

    # Cumulate the costs of all gcs
    cost_object.cumulate()

    logging.info(cost_object.info())

    return cost_object


def get_oemof_objective_rates(c_params, grid_connectors, log_missing=True):
    """ Get capex rates per grid connector for the objective of SpiceEV strategy oemof_solph.

    Rates that can't be computed from the cost parameters are left out.

    :param c_params: Infrastructure component costs and specific grid operator costs
    :type c_params: dict
    :param grid_connectors: grid connectors of SpiceEV scenario by ID
    :type grid_connectors: dict
    :param log_missing: log left out rates per grid connector
    :type log_missing: bool
    :return: grid_connection in €/kW·a and stationary_storage_sizing in €/kWh·a per GC ID
    :rtype: dict
    """
    rates = dict()
    for gc_id, gc in grid_connectors.items():
        rates[gc_id] = dict()
        missing = []
        # power dependent capex of grid connection and transformer per year, transformer
        # maintenance (as in Costs.set_grid_connection_costs)
        try:
            c_params_gc = c_params[gc.grid_operator]["gc"]
            c_params_vl = c_params_gc[gc.voltage_level]
            rates[gc_id]["grid_connection"] = (
                c_params_vl["capex_gc_per_kW"] / c_params_gc["lifetime_gc"]
                + c_params_vl["capex_transformer_per_kW"] * (
                    1 / c_params_gc["lifetime_transformer"]
                    + c_params_gc["c_maint_transformer_per_year"]))
        except KeyError as e:
            missing.append(f"grid_connection (grid operator {gc.grid_operator}, gc, voltage "
                           f"level {gc.voltage_level}: entry {e} missing)")
        # capex per kWh of stationary storage per year, maintenance
        try:
            c_params_storage = c_params["stationary_storage"]
            rates[gc_id]["stationary_storage_sizing"] = c_params_storage["capex_per_kWh"] * (
                1 / c_params_storage["lifetime_stat_storage"]
                + c_params_storage["c_maint_stat_storage_per_year"])
        except KeyError as e:
            missing.append(f"stationary_storage_sizing (stationary_storage: entry {e} missing)")
        if missing and log_missing:
            logging.info(f"oemof_objective_rates: {gc_id}: rates left out, not computable from "
                         f"cost parameters: {', '.join(missing)}")
    return rates


class Costs:
    """ Class representing costs associated with vehicles and infrastructure.

    :param schedule: Simulation schedule
    :type schedule: simba.schedule.Schedule
    :param scenario: Scenario for the simulation
    :type scenario: spice_ev.scenario.Scenario
    :param args: Arguments for the simulation
    :param c_params: Parameters for the simulation costs.
    :type c_params: Dict
    """
    CUMULATED = "cumulated"
    GARAGE = "garage"
    NOT_ELECTRIFIED = "Non_electrified_station"

    DAYS_PER_YEAR = 365

    def __init__(self, schedule: simba.schedule.Schedule, scenario: spice_ev.scenario.Scenario,
                 args, c_params: dict):
        """ Initialize the Costs instance.

        :param schedule: Simulation schedule
        :type schedule: simba.schedule.Schedule
        :param scenario: Scenario for the simulation
        :type scenario: spice_ev.scenario.Scenario
        :param args: Arguments for the simulation
        :type args: Namespace
        :param c_params: Parameters for the simulation costs
        :type c_params: dict
        """

        self.gcs = scenario.components.grid_connectors

        # Make sure station names are not reserved keywords
        for reserved in [self.CUMULATED, self.GARAGE, self.NOT_ELECTRIFIED]:
            assert reserved not in self.gcs, f"{reserved} must not be part of station names"

        self.gcs_and_garage = [self.GARAGE, self.NOT_ELECTRIFIED] + list(self.gcs)
        self.costs_per_gc = {gc: {key: 0 for key in self.get_gc_cost_variables()} for gc in
                             self.gcs_and_garage + [self.CUMULATED]}
        self.units: dict = None
        self.vehicles_per_gc: dict = None
        self.gc_rotations: dict = None
        # cost calculation method and prices handed to SpiceEV per gc
        self.el_cost_inputs = {}
        self.schedule = schedule
        self.scenario = scenario
        self.args = args
        self.params = c_params
        self.rounding_precision = 2

    def info(self):
        """ Provide information about the total costs.

        :return: Formatted string containing information about total costs
        :rtype: str
        """
        cumulated = self.costs_per_gc[self.CUMULATED]

        return ("\nTotal costs:\n"
                f"Investment cost: {cumulated['c_invest']} €. \n"
                f"Annual investment costs: {cumulated['c_invest_annual']} €/a. \n"
                f"Annual maintenance costs: {cumulated['c_maint_annual']} €/a. \n"
                f"Annual costs for electricity: {cumulated['c_el_annual']} €/a.\n"
                f"Costs per km: {cumulated['c_total_per_km']} €/km. \n"
                f"Total kilometers per year: {self.get_total_annual_km()} km. \n")

    def get_unit(self, key):
        """ Get the unit for annual or non-annual costs.

        :param key: Key to get the unit for
        :type key: str
        :return: Unit associated with the key
        :rtype: str
        """
        if "annual" in key:
            return "€/year"
        elif "station_type" == key:
            return "[-]"
        elif "maximum Nr charging stations" == key:
            return "[-]"
        elif "total_km_per_year" == key:
            return "km/year"
        elif "power" in key:
            return "kW"
        elif "per_km" in key:
            return "€/km"
        elif "kWh" in key:
            return "kWh/year"
        else:
            return "€"

    def get_columns(self):
        """ Get the sorted columns for cost calculations.

        :return: List of columns
        :rtype: list
        """
        first_columns = [self.CUMULATED, self.GARAGE, self.NOT_ELECTRIFIED]

        # Use sorting of electrified_stations.json. Return all stations, even if they have no gc
        # in the scenario to allow for consistent output generation
        middle_columns = list(self.schedule.stations.keys())

        # if there are gcs that are not a station, add them at the end
        trailing_columns = [s for s in self.gcs if s not in self.schedule.stations]
        return first_columns + middle_columns + trailing_columns

    def set_gc_rotations(self):
        """ Set grid connector rotations.

        :return: Updated instance
        :rtype: Costs
        """
        self.gc_rotations = {
            gc: [rot for rot in self.schedule.rotations.values() if rot.departure_name == gc]
            for gc in self.gcs}
        return self

    def get_gc_cost_variables(self):
        """ Get the list of variables representing different cost types.

         :return: List of cost variables
         :rtype: list
         """
        return [
            # various kpis and attributes
            "station_type", "maximum_gc_power", "max_power_in_plw", "maximum Nr charging stations",
            "total_km_per_year", "annual_kWh_from_grid", "annual_kWh_from_feed_in",

            # investment costs
            "c_vehicles", "c_gcs", "c_cs", "c_garage_cs",
            "c_garage_workstations",
            "c_stat_storage", "c_feed_in", "c_invest",
            # annual investment costs
            "c_vehicles_annual", "c_gcs_annual", "c_cs_annual",
            "c_stat_storage_annual", "c_feed_in_annual", "c_invest_annual",
            # annual maintenance costs
            "c_maint_vehicles_annual", "c_maint_gc_annual", "c_maint_cs_annual",
            "c_maint_stat_storage_annual", "c_maint_feed_in_annual",
            "c_maint_infrastructure_annual",
            "c_maint_annual",
            # annual electricity costs
            "c_el_procurement_annual", "c_el_power_price_annual",
            "c_el_energy_price_annual",
            "c_el_taxes_annual", "c_el_feed_in_remuneration_annual",
            "c_el_storage_level_correction_annual", "c_el_annual",
            # total annual costs
            "c_total_annual",
            # costs per kilometer
            "c_vehicles_per_km", "c_invest_per_km", "c_maint_vehicles_per_km",
            "c_maint_infrastructure_per_km",
            "c_maint_per_km", "c_el_per_km", "c_total_per_km"]

    def get_vehicle_types(self):
        """ Get the types of vehicles used.

         :return: Vehicle types
         :rtype: list
         """
        return [k for k, v in self.schedule.vehicle_type_counts.items() if v > 0]

    def set_charging_infrastructure_costs(self):
        """ Calculate the costs associated with charging infrastructure at each grid connector.

        :return: self
        :rtype: Costs
        """

        all_stations = self.schedule.scenario["components"]["charging_stations"]
        # find all stations from the schedule which are grid connectors
        used_stations = {gcId: station for gcId, station in self.schedule.stations.items()
                         if gcId in self.gcs}

        for gcID, station in used_stations.items():
            # depot charging station - each charging bus generates one CS
            if station["type"] == "deps":
                cs_at_station = [cs for cs in all_stations.values() if cs["parent"] == gcID]
                if station["n_charging_stations"] is not None:
                    # get nr of CS in use at station
                    n_cs = min(len(cs_at_station), station["n_charging_stations"])
                    # get max. defined power for deps or else max. power at deps in general
                    defined_max_power = max(
                        station.get("cs_power_deps_depb", vars(self.args)["cs_power_deps_depb"]),
                        station.get("cs_power_deps_oppb", vars(self.args)["cs_power_deps_oppb"])
                    )
                    # calculate costs with nr of CS at electrified station and its defined max power
                    c_cs = self.params["cs"]["capex_deps_per_kW"] * n_cs * defined_max_power
                else:
                    # get sum of installed power at electrified stations without predefined nr of CS
                    sum_power_at_station = sum(cs["max_power"] for cs in cs_at_station)
                    # calculate costs with sum of installed power at electrified station
                    c_cs = self.params["cs"]["capex_deps_per_kW"] * sum_power_at_station

            # opportunity charging station - nr of CS depend on max nr of simultaneously occupied CS
            elif station["type"] == "opps":
                gc_timeseries = getattr(self.scenario, f"{gcID}_timeseries")
                # get nr of CS in use at station
                n_cs = max(gc_timeseries["# CS in use [-]"])
                # get max. defined power for opps or else max. power at opps in general
                defined_max_power = station.get("cs_power_opps", vars(self.args)["cs_power_opps"])
                # calculate costs with nr of CS at electrified station and its defined max power
                c_cs = self.params["cs"]["capex_opps_per_kW"] * n_cs * defined_max_power
            else:
                warnings.warn(f"Electrified station {station} must be deps or opps. "
                              "Unable to calculate investment costs for this station.")
                c_cs = 0
            self.costs_per_gc[gcID]["c_cs"] = c_cs

            # calculate annual cost of charging stations, depending on their lifetime
            self.costs_per_gc[gcID]["c_cs_annual"] = c_cs / self.params["cs"]["lifetime_cs"]
            self.costs_per_gc[gcID]["c_maint_cs_annual"] = c_cs * self.params["cs"][
                "c_maint_cs_per_year"]

            # TOTAL COSTS
            # Note: Grid Connectors do share the costs of the garage.
            self.costs_per_gc[gcID]["c_invest"] = (
                    self.costs_per_gc[gcID]["c_vehicles"]
                    + self.costs_per_gc[gcID]["c_cs"]
                    + self.costs_per_gc[gcID]["c_gcs"]
                    + self.costs_per_gc[gcID]["c_stat_storage"]
                    + self.costs_per_gc[gcID]["c_feed_in"])
            self.costs_per_gc[gcID]["c_invest_annual"] = (
                    self.costs_per_gc[gcID]["c_vehicles_annual"]
                    + self.costs_per_gc[gcID]["c_cs_annual"]
                    + self.costs_per_gc[gcID]["c_gcs_annual"]
                    + self.costs_per_gc[gcID]["c_stat_storage_annual"]
                    + self.costs_per_gc[gcID]["c_feed_in_annual"])

            # MAINTENANCE COSTS #
            self.costs_per_gc[gcID]["c_maint_infrastructure_annual"] = (
                    self.costs_per_gc[gcID]["c_maint_cs_annual"] +
                    self.costs_per_gc[gcID]["c_maint_gc_annual"] +
                    self.costs_per_gc[gcID]["c_maint_stat_storage_annual"] +
                    self.costs_per_gc[gcID]["c_maint_feed_in_annual"])

            # calculate (ceil) number of days in scenario
            scenario_duration = self.scenario.stop_time - self.scenario.start_time
            drive_days = -(-scenario_duration.total_seconds() // (60*60*24))
            for rot in self.gc_rotations[gcID]:
                v_type_rot = f"{rot.vehicle_type}_{rot.charging_type}"
                try:
                    c_maint = ((rot.distance / 1000 / drive_days * 365) *
                               self.params["vehicles"][v_type_rot]["c_maint_per_km"])
                    self.costs_per_gc[gcID]["c_maint_vehicles_annual"] += c_maint
                except KeyError:
                    warnings.warn("No maintenance costs defined for vehicle type " +
                                  self.params["vehicles"][v_type_rot] +
                                  ". Unable to calculate maintenance costs for this vehicle type.")
            self.costs_per_gc[gcID]["c_maint_annual"] = (
                        self.costs_per_gc[gcID]["c_maint_infrastructure_annual"] +
                        self.costs_per_gc[gcID]["c_maint_vehicles_annual"])
        return self

    def set_electricity_costs(self):
        """ Calculate the electricity costs at each grid connector.

        :return: self
        :rtype: Costs
        """
        for gcID, gc in self.gcs.items():
            station = self.schedule.stations[gcID]
            pv = sum([pv.nominal_power for pv in self.scenario.components.photovoltaics.values()
                      if pv.parent == gcID])
            timeseries = vars(self.scenario).get(f"{gcID}_timeseries")

            # procurement and commodity prices only come from a price CSV, never from signals
            prices = station.get("prices")

            # Get the calculation method from args.
            cost_calculation_name = "cost_calculation_method_" + station.get("type")
            cost_calculation_method = vars(self.args).get(cost_calculation_name)
            if cost_calculation_method is None:
                # not given in config: use the same method as the charging strategy
                default_strategy = vars(self.args)["strategy_" + station.get("type")]
                cost_calculation_method = spice_ev.costs.DEFAULT_COST_CALCULATION[default_strategy]

            # variable costs without any price series: use fixed charges from price sheet
            no_price_series = prices is None or all(p is None for p in prices.values())
            if cost_calculation_method.startswith("variable") and no_price_series:
                logging.warning(f"{gcID}: {cost_calculation_method} without price series, "
                                "using fixed charges from price sheet")
                cost_calculation_method = cost_calculation_method.replace("variable", "fixed")
            self.el_cost_inputs[gcID] = {"method": cost_calculation_method, "prices": prices}

            # calculate costs for electricity
            try:
                is_peak_load_window = cost_calculation_method.endswith("w_plw")
                if is_peak_load_window and timeseries.get("window signal [-]") is None:
                    logging.info("Generating peak load window signal for cost calculation")
                    timeseries["window signal [-]"] = spice_ev.util.get_time_windows_from_json(
                        self.args.time_windows, gc.grid_operator, gc.voltage_level, self.scenario)
                costs_electricity = spice_ev.costs.calculate_costs(
                    cc_type=cost_calculation_method,
                    voltage_level=gc.voltage_level,
                    interval=self.scenario.interval,
                    timestamps_list=timeseries.get("time"),
                    power_grid_supply_list=timeseries.get("grid supply [kW]"),
                    price_list=prices,
                    power_fix_load_list=timeseries.get("fixed load [kW]"),
                    power_generation_feed_in_list=timeseries.get("generation feed-in [kW]"),
                    power_v2g_feed_in_list=timeseries.get("V2G feed-in [kW]"),
                    power_battery_feed_in_list=timeseries.get("battery feed-in [kW]"),
                    window_signal_list=timeseries.get("window signal [-]"),
                    price_sheet_path=self.args.cost_parameters_path,
                    grid_operator=gc.grid_operator,
                    fee_type=None,  # "RLM" or "SLP" or None (based on energy consumption)
                    power_pv_nominal=pv,
                )
            except Exception:
                costs_electricity = dict()
                logging.warning(f"SpiceEV calculation of costs for {gcID} failed due to "
                                f"{traceback.format_exc()}.")
            error_value = 0
            self.costs_per_gc[gcID]["c_el_procurement_annual"] = costs_electricity.get(
                'power_procurement_costs_per_year', error_value)
            self.costs_per_gc[gcID]["c_el_power_price_annual"] = costs_electricity.get(
                'capacity_costs_eur', error_value)
            self.costs_per_gc[gcID]["c_el_energy_price_annual"] = costs_electricity.get(
                'commodity_costs_eur_per_year', error_value)
            self.costs_per_gc[gcID]["c_el_taxes_annual"] = costs_electricity.get(
                'levies_fees_and_taxes_per_year', error_value)
            self.costs_per_gc[gcID]["c_el_feed_in_remuneration_annual"] = costs_electricity.get(
                'feed_in_remuneration_per_year', error_value)
            self.costs_per_gc[gcID]["c_el_annual"] = costs_electricity.get(
                'total_costs_per_year', error_value)
            self.costs_per_gc[gcID]["max_power_in_plw"] = costs_electricity.get(
                'peak_power_in_windows', error_value)

        return self

    def set_storage_level_cost_correction(self):
        """ Correct energy-proportional electricity costs for storage level drift between the
        start and end of the simulation, see docs/source/simba_features.rst, "Storage level cost
        correction". Only has an effect if ``args.clean_costs_storage_level`` is set.

        :return: self
        :rtype: Costs
        """
        if not vars(self.args).get("clean_costs_storage_level"):
            return self

        scenario = self.scenario
        scenario_duration_s = scenario.n_intervals * scenario.interval.total_seconds()
        if scenario_duration_s <= 0:
            return self
        # scaling factor from the simulated period to a full year
        annual_factor = (self.DAYS_PER_YEAR * 24 * 60 * 60) / scenario_duration_s

        if not hasattr(scenario, "vehicle_socs"):
            # vehicle SoC timeseries, otherwise only generated later by the report
            spice_ev.report.generate_soc_timeseries(scenario)

        price_series = {gc_id: self._gc_price_series(gc_id, annual_factor) for gc_id in self.gcs}
        correction_per_gc = {gc_id: 0 for gc_id in list(self.gcs) + [self.NOT_ELECTRIFIED]}

        # stationary batteries: fixed to a single gc, blend in PV surplus pricing (see
        # docs/source/simba_features.rst, "PV attribution for stationary batteries")
        for bat_id, battery in scenario.components.batteries.items():
            gc_id = battery.parent
            if gc_id not in self.gcs:
                continue
            grid_prices = price_series[gc_id]
            soc_kwh = scenario.batteryLevels.get(bat_id)
            if not soc_kwh:
                continue
            prices = self._battery_prices_with_pv(
                gc_id, soc_kwh, grid_prices, battery.efficiency)
            correction = self._storage_correction_eur(soc_kwh, prices, battery.efficiency)
            if correction:
                correction_per_gc[gc_id] += correction

        # vehicle batteries: attributed to the gc of the vehicle's last started rotation
        last_rotation_gc = self._last_rotation_gc_per_vehicle()
        for v_id, vehicle in scenario.components.vehicles.items():
            soc_fractions = scenario.vehicle_socs.get(v_id)
            if not soc_fractions:
                continue
            capacity = vehicle.battery.capacity
            # clamp negative soc (infeasible rotation) to 0: it is not stored energy and would
            # divide by zero in the moving average
            soc_kwh = [None if s is None else max(s, 0) * capacity for s in soc_fractions]
            prices = self._vehicle_price_series(v_id, price_series)
            correction = self._storage_correction_eur(soc_kwh, prices, vehicle.battery.efficiency)
            if correction:
                correction_per_gc[last_rotation_gc.get(v_id, self.NOT_ELECTRIFIED)] += correction

        # apply, annualize and log the correction per gc and in total
        cumulated_correction_annual = 0
        total_before = 0
        for gc_id, correction in correction_per_gc.items():
            if not correction or gc_id not in self.costs_per_gc:
                continue
            correction_annual = correction * annual_factor
            before = self.costs_per_gc[gc_id]["c_el_annual"]
            after = before + correction_annual
            self.costs_per_gc[gc_id]["c_el_storage_level_correction_annual"] = correction_annual
            self.costs_per_gc[gc_id]["c_el_annual"] = after
            cumulated_correction_annual += correction_annual
            total_before += before
            logging.info(
                f"{gc_id}: electricity costs corrected for storage level drift: "
                f"{before:.2f} €/a -> {after:.2f} €/a (correction: {correction_annual:+.2f} €/a)")

        if cumulated_correction_annual:
            total_after = total_before + cumulated_correction_annual
            logging.info(
                "Cumulated electricity costs corrected for storage level drift: "
                f"{total_before:.2f} €/a -> {total_after:.2f} €/a "
                f"(correction: {cumulated_correction_annual:+.2f} €/a)")

        return self

    def _gc_price_series(self, gc_id, annual_factor):
        """ Price (EUR/kWh) at each timestep for a gc, calibrated to its billed energy-proportional
        electricity costs, see docs/source/simba_features.rst, "Storage level cost correction".

        :param gc_id: grid connector id
        :type gc_id: str
        :param annual_factor: scaling factor from the simulated period to a full year
        :type annual_factor: float
        :return: price (EUR/kWh) at each timestep, 0 everywhere if no energy costs were billed
        :rtype: list
        """
        n = self.scenario.n_intervals
        # billed grid energy (kWh) per timestep, clipped like in spice_ev.costs.calculate_costs
        grid_supply = getattr(self.scenario, f"{gc_id}_timeseries")["grid supply [kW]"]
        energy = [max(-p, 0) / self.scenario.stepsPerHour for p in grid_supply[:n]]
        total_energy = sum(energy)

        # energy-proportional costs of the simulated period, without VAT on capacity costs
        costs = self.costs_per_gc[gc_id]
        vat = self.params.get(self.gcs[gc_id].grid_operator, {}).get(
            "taxes", {}).get("value_added_tax", 0) / 100
        energy_costs = (costs["c_el_procurement_annual"] + costs["c_el_energy_price_annual"]
                        + costs["c_el_taxes_annual"]
                        - vat * costs["c_el_power_price_annual"]) / annual_factor
        if energy_costs <= 0 or total_energy <= 0:
            # cost calculation failed or nothing billed: no price information
            return [0] * n

        # time-varying part: procurement/commodity series (ct/kWh) of variable_* methods
        variable = [0] * n
        cost_inputs = self.el_cost_inputs.get(gc_id, {})
        prices = cost_inputs.get("prices")
        if cost_inputs.get("method", "").startswith("variable") and isinstance(prices, dict):
            for series in (prices.get("procurement"), prices.get("commodity")):
                if not series:
                    # not given in price CSV: static price sheet value, part of the flat rest
                    continue
                # series may be longer than the scenario, pad if shorter
                series = list(series[:n]) + [series[-1]] * (n - len(series))
                variable = [v + p / 100 * (1 + vat) for v, p in zip(variable, series)]

        # flat rest (levies, taxes, static charges): energy-weighted mean matches billed costs
        flat = (energy_costs - sum(v * e for v, e in zip(variable, energy))) / total_energy
        return [v + flat for v in variable]

    def _last_rotation_gc_per_vehicle(self):
        """ Find the grid connector each vehicle's last started rotation departs from.

        Used to attribute a vehicle's storage level correction to a single grid connector,
        ignoring any intermediate opportunity charging elsewhere.

        :return: mapping of vehicle_id to grid connector id (or NOT_ELECTRIFIED)
        :rtype: dict
        """
        last_departure = {}
        last_gc = {}
        for rot in self.schedule.rotations.values():
            if rot.vehicle_id is None:
                continue
            if (rot.vehicle_id not in last_departure
                    or rot.departure_time > last_departure[rot.vehicle_id]):
                last_departure[rot.vehicle_id] = rot.departure_time
                gc_id = rot.departure_name if rot.departure_name in self.gcs \
                    else self.NOT_ELECTRIFIED
                last_gc[rot.vehicle_id] = gc_id
        return last_gc

    def _vehicle_price_series(self, v_id, price_series):
        """ Build a per-timestep price series (EUR/kWh) for whichever gc a vehicle is
        connected to at each timestep.

        :param v_id: vehicle id
        :type v_id: str
        :param price_series: price series (EUR/kWh) per gc id
        :type price_series: dict
        :return: price at each timestep, None where the vehicle is not connected or the price
            is unknown
        :rtype: list
        """
        scenario = self.scenario
        charging_stations = scenario.components.charging_stations
        n_intervals = scenario.n_intervals
        prices = [None] * n_intervals

        # walk through contiguous runs of the same charging station
        start = 0
        while start < n_intervals:
            cur_cs = scenario.connected[start].get(v_id)
            end = start + 1
            while end < n_intervals and scenario.connected[end].get(v_id) == cur_cs:
                end += 1
            if cur_cs is not None:
                gc_id = charging_stations[cur_cs].parent
                gc_prices = price_series.get(gc_id)
                if gc_prices is not None:
                    prices[start:end] = gc_prices[start:end]
            start = end
        return prices

    def _feed_in_remuneration_price(self, gc_id):
        """ Feed-in remuneration (EUR/kWh) for the PV plant at a gc, i.e. the opportunity cost of
        using its generation to charge a stationary battery instead of feeding it into the grid.

        :param gc_id: grid connector id
        :type gc_id: str
        :return: feed-in remuneration in EUR/kWh, 0 if there is no PV plant at this gc or its
            nominal power exceeds every configured kWp tier
        :rtype: float
        """
        pv_nominal = sum(
            pv.nominal_power for pv in self.scenario.components.photovoltaics.values()
            if pv.parent == gc_id)
        if pv_nominal == 0:
            return 0.0
        grid_operator = self.gcs[gc_id].grid_operator
        pv_params = self.params.get(grid_operator, {}).get("feed-in_remuneration", {}).get("PV")
        if not pv_params:
            return 0.0
        # mirrors the kWp-tier lookup in spice_ev.costs.calculate_costs
        for threshold, rate in zip(pv_params["kWp"], pv_params["remuneration"]):
            if pv_nominal <= threshold:
                return rate / 100  # ct/kWh -> EUR/kWh
        logging.warning(
            f"{gc_id}: no feed-in remuneration defined for PV nominal power {pv_nominal} kWp "
            f"(highest configured tier: {pv_params['kWp'][-1]} kWp), using 0 ct/kWh")
        return 0.0

    def _battery_prices_with_pv(self, gc_id, soc_kwh, grid_prices, efficiency):
        """ Price series for a stationary battery that values the share of its charging covered
        by local PV surplus at the feed-in remuneration and the rest at the grid price, see
        docs/source/simba_features.rst, "PV attribution for stationary batteries".

        :param gc_id: grid connector id of the battery
        :type gc_id: str
        :param soc_kwh: energy content of the battery at each timestep (kWh)
        :type soc_kwh: list
        :param grid_prices: grid price (EUR/kWh) at each timestep, same length as soc_kwh
        :type grid_prices: list
        :param efficiency: charging efficiency of the battery
        :type efficiency: float
        :return: blended price (EUR/kWh) at each timestep, aligned with soc_kwh
        :rtype: list
        """
        scenario = self.scenario
        n = len(soc_kwh)
        assert len(grid_prices) == n, "grid_prices must cover every timestep of soc_kwh"
        blended = list(grid_prices)
        pv = scenario.localGenerationPower.get(gc_id)
        if not pv or not any(pv):
            return blended
        price_pv = self._feed_in_remuneration_price(gc_id)
        fixed = scenario.fixedLoads.get(gc_id, [{}] * n)
        cs = scenario.connChargeByTS.get(gc_id, [{}] * n)
        for t in range(n - 1):
            delta = soc_kwh[t + 1] - soc_kwh[t]
            if delta <= 0:
                # battery does not charge at this timestep: keep plain grid price
                continue
            # grid-equivalent energy needed to realize this charging step
            grid_energy = delta / efficiency
            # PV surplus (kWh) left after the gc's other load (fixed loads + bus charging)
            other_load = sum(fixed[t].values()) + sum(cs[t].values())
            pv_to_bat = min(max(pv[t] - other_load, 0) / scenario.stepsPerHour, grid_energy)
            if pv_to_bat <= 0:
                continue
            # value the PV-covered share at the feed-in price, the rest at the grid price
            blended[t] = ((grid_energy - pv_to_bat) * grid_prices[t]
                          + pv_to_bat * price_pv) / grid_energy
        return blended

    @staticmethod
    def _storage_correction_eur(soc_kwh, prices, efficiency):
        """ Electricity-cost correction (EUR, simulated period, not annualized) for one storage
        device's change in stored energy between the start and end of the simulation.

        :param soc_kwh: energy content of the device at each timestep (kWh), None where unknown
            (e.g. leading/trailing timesteps of a vehicle not yet or no longer tracked)
        :type soc_kwh: list
        :param prices: price (EUR/kWh) at each timestep, aligned with soc_kwh
        :type prices: list
        :param efficiency: charging efficiency of the device
        :type efficiency: float
        :return: correction in EUR for the simulated period (positive: cost increase, negative:
            cost decrease), or None if it could not be determined (e.g. device never charged)
        :rtype: float or None
        """
        # find first and last time index where soc is known
        known_idx = [i for i, v in enumerate(soc_kwh) if v is not None]
        if len(known_idx) < 2:
            return None
        start_idx, end_idx = known_idx[0], known_idx[-1]
        assert end_idx - start_idx == len(known_idx) - 1, (
            "soc_kwh must not have gaps between its first and last known values")

        # device's own volume-weighted average price of its charging events (used directly for
        # a deficit, and as the seed value of the moving average for a surplus)
        charged_energy = 0
        charged_cost = 0
        for t in range(start_idx, end_idx):
            delta = soc_kwh[t + 1] - soc_kwh[t]
            if delta > 0 and prices[t] is not None:
                grid_energy = delta / efficiency
                charged_energy += grid_energy
                charged_cost += grid_energy * prices[t]
        if charged_energy <= 0:
            # device never charged during the simulation: no price information available
            return None
        own_avg_price = charged_cost / charged_energy

        delta_e = soc_kwh[end_idx] - soc_kwh[start_idx]
        if delta_e == 0:
            return 0

        if delta_e < 0:
            # deficit: estimate cost of recharging at the device's own average price
            return (-delta_e / efficiency) * own_avg_price

        # surplus: moving average price per kWh actually stored in the device, seeded with the
        # device's own average price
        avg_price = own_avg_price / efficiency
        for t in range(start_idx, end_idx):
            delta = soc_kwh[t + 1] - soc_kwh[t]
            if delta > 0:
                # price_per_stored_kwh already prices in efficiency; do not divide by it again
                price = prices[t] if prices[t] is not None else own_avg_price
                price_per_stored_kwh = price / efficiency
                avg_price = (soc_kwh[t] * avg_price
                             + delta * price_per_stored_kwh) / soc_kwh[t + 1]
            # withdrawal or no change: avg_price unchanged
        return -delta_e * avg_price

    def set_garage_costs(self):
        """ Calculate the costs associated with the garage.

        Note that although a garage can have charging stations, electricity costs are not used.

        :return: self
        :rtype: Costs
        """
        c_garage_cs = (
                self.params["garage"]["n_charging_stations"]
                * self.params["garage"]["power_cs"] * self.params["cs"]["capex_deps_per_kW"])
        self.costs_per_gc[self.GARAGE]["c_garage_cs"] = c_garage_cs

        c_garage_workstations = -(
                -sum(self.schedule.vehicle_type_counts.values())
                // self.params["garage"]["vehicles_per_workstation"]
                * self.params["garage"]["cost_per_workstation"])
        self.costs_per_gc[self.GARAGE]["c_garage_workstations"] = c_garage_workstations

        self.costs_per_gc[self.GARAGE]["c_invest"] = c_garage_cs + c_garage_workstations
        self.costs_per_gc[self.GARAGE]["c_invest_annual"] = (
                c_garage_cs / self.params["cs"]["lifetime_cs"]
                + c_garage_workstations / self.params["garage"][
                    "lifetime_workstations"])

        return self

    def set_grid_connection_costs(self):
        """ Calculate the costs of each grid connection.

        :raises Exception: If grid operator of grid connector cannot be found in cost params
        :return: self
        :rtype: Costs
        """
        # get dict with costs for specific grid operator
        for gcID, gc in self.gcs.items():
            try:
                c_params_go = self.params[gc.grid_operator]
            except KeyError:
                raise Exception(f"{gcID}: Unknown grid operator {gc.grid_operator}, "
                                "might have to set in electrified stations or cost params")
            # get max. power of grid connector

            gc_timeseries = getattr(self.scenario, f"{gcID}_timeseries")
            gc_max_power = -min(gc_timeseries["grid supply [kW]"])
            # skip grid connector, if not actually used
            if gc_max_power == 0:
                continue
            # get voltage_level
            voltage_level = self.schedule.stations[gcID].get("voltage_level",
                                                             self.args.default_voltage_level)
            # get distance between grid and grid connector
            distance_to_grid = self.schedule.stations[gcID].get(
                "distance_to_grid", c_params_go["gc"][voltage_level]["default_distance"])
            # calculate grid connection costs, typically building costs and building cost subsidy
            c_gc = (c_params_go["gc"][voltage_level]["capex_gc_fix"] +
                    c_params_go["gc"][voltage_level]["capex_gc_per_kW"] * gc_max_power +
                    c_params_go["gc"][voltage_level]["capex_gc_per_meter"] * distance_to_grid)
            # calculate transformer costs
            c_transformer = (
                    c_params_go["gc"][voltage_level]["capex_transformer_fix"] +
                    c_params_go["gc"][voltage_level]["capex_transformer_per_kW"] * gc_max_power)
            # calculate total cost of grid connection
            # calculate annual costs of grid connection, depending on lifetime of gc and transformer
            c_gc_annual = (c_gc / c_params_go["gc"]["lifetime_gc"] +
                           c_transformer / c_params_go["gc"]["lifetime_transformer"])
            # calculate maintenance cost of grid connection
            c_maint_gc_annual = (c_transformer * c_params_go["gc"]["c_maint_transformer_per_year"])
            # Store the individual costs of the GC as well
            self.costs_per_gc[gcID]["c_gcs"] = c_gc + c_transformer
            self.costs_per_gc[gcID]["c_gcs_annual"] = c_gc_annual
            self.costs_per_gc[gcID]["c_maint_gc_annual"] = c_maint_gc_annual

            # STATIONARY STORAGE
            # assume there is a stationary storage
            try:
                capacity = self.schedule.stations[gcID]["battery"]["capacity"]
                # capacity 0 (input or storage sizing result) means no storage: cost is 0
                if capacity != 0:
                    # calculate costs of stationary storage
                    c_stat_storage = (
                            self.params["stationary_storage"]["capex_fix"] +
                            self.params["stationary_storage"]["capex_per_kWh"] * capacity)
                    self.costs_per_gc[gcID]["c_stat_storage"] = c_stat_storage

                    self.costs_per_gc[gcID]["c_stat_storage_annual"] = c_stat_storage / (
                        self.params["stationary_storage"]["lifetime_stat_storage"])
                    self.costs_per_gc[gcID]["c_maint_stat_storage_annual"] = (
                            c_stat_storage * self.params["stationary_storage"][
                                "c_maint_stat_storage_per_year"])
            except KeyError:
                # if no stationary storage at grid connector: cost is 0
                pass

            # FEED IN (local renewables)
            # assume there is a feed in
            try:
                # calculate costs of feed in
                c_feed_in = (self.params["feed_in"]["capex_fix"] +
                             self.params["feed_in"]["capex_per_kW"] *
                             self.schedule.stations[gcID]["energy_feed_in"]["nominal_power"])
                self.costs_per_gc[gcID]["c_feed_in"] = c_feed_in
                self.costs_per_gc[gcID]["c_feed_in_annual"] = (
                        c_feed_in / self.params["feed_in"]["lifetime_feed_in"])
                self.costs_per_gc[gcID]["c_maint_feed_in_annual"] = (
                        c_feed_in * self.params["feed_in"]["c_maint_feed_in_per_year"])
            except KeyError:
                # if no feed in at grid connector: cost is 0
                pass
        return self

    def set_various_kpis(self):
        """ Set several kpis.

        :return: self
        :rtype: Costs
        """
        stepsPerHour = self.scenario.stepsPerHour
        # factor for scaling to a year
        scenario_duration_s = self.scenario.n_intervals * self.scenario.interval.total_seconds()
        if scenario_duration_s > 0:
            annual_factor = (self.DAYS_PER_YEAR * 24 * 60 * 60) / scenario_duration_s
        else:
            annual_factor = 0
        # get dict with costs for specific grid operator
        for gcID, gc in self.gcs.items():
            station = self.schedule.stations[gcID]
            self.costs_per_gc[gcID]["station_type"] = station["type"]
            timeseries = getattr(self.scenario, f"{gcID}_timeseries")
            self.costs_per_gc[gcID]["maximum_gc_power"] = abs(min(timeseries["grid supply [kW]"]))
            self.costs_per_gc[gcID]["annual_kWh_from_grid"] = \
                (sum(timeseries["grid supply [kW]"]) / stepsPerHour) * annual_factor
            self.costs_per_gc[gcID]["annual_kWh_from_feed_in"] = \
                -sum(timeseries.get("local generation [kW]", [0])) / stepsPerHour * annual_factor
            cs_at_station = max(getattr(self.scenario, f"{gcID}_timeseries")["# CS in use [-]"])
            self.costs_per_gc[gcID]["maximum Nr charging stations"] = cs_at_station

        # total_km_per_year
        rotations_per_station = {gcid: [] for gcid in self.gcs_and_garage}
        for rotation in self.schedule.rotations.values():
            try:
                rotations_per_station[rotation.departure_name].append(rotation)
            except KeyError:
                # rotation starts at a non electrified station
                rotations_per_station[self.NOT_ELECTRIFIED].append(rotation)
        for gcID, rotations in rotations_per_station.items():
            self.costs_per_gc[gcID]["total_km_per_year"] = \
                (sum([r.distance for r in rotations]) * annual_factor) / 1000

        return self

    def set_vehicles_per_gc(self):
        """ Calculate the number of vehicles at each grid connector.

        Calculate vehicle numbers and set vehicles_per_gc before vehicle costs can be calculated.

        :return: self
        :rtype: Costs
        """
        v_types = self.schedule.scenario["components"]["vehicle_types"]
        vehicles_per_gc = {gc: {v_type_name: set() for v_type_name in v_types
                                if self.schedule.vehicle_type_counts[v_type_name] > 0}
                           for gc in self.gcs_and_garage}
        for rot in self.schedule.rotations.values():
            # Get the vehicle_type_name including charging type by removing the number of the id
            vehicle_type_name = "_".join(rot.vehicle_id.split("_")[:-1])
            try:
                vehicles_per_gc[rot.departure_name][vehicle_type_name].add(rot.vehicle_id)
            except KeyError:
                # rotation might start at non-electrified station, therefore not found in gc keys.
                vehicles_per_gc[self.NOT_ELECTRIFIED][vehicle_type_name].add(rot.vehicle_id)

        self.vehicles_per_gc = {
            gc: {v_type_name: len(s) for v_type_name, s in vehicles_dict.items()} for
            gc, vehicles_dict in vehicles_per_gc.items()}

        self.vehicles_per_gc[self.CUMULATED] = dict()
        for v_type in v_types:
            self.vehicles_per_gc[self.CUMULATED][v_type] = self.schedule.vehicle_type_counts[v_type]

        return self

    def set_vehicle_costs_per_gc(self):
        """ Calculate and set the costs associated with vehicles at each grid connector.

        :return: self
        :rtype: Costs
        """
        # Iterate over GCs and use the vehicles which start and end at this gc for cost calculation
        for gc, vehicle_types in self.vehicles_per_gc.items():
            for v_type, vehicle_number in vehicle_types.items():
                try:
                    costs_vehicle = self.params["vehicles"][v_type]["capex"]
                except KeyError:
                    warnings.warn("No capex defined for vehicle type " + v_type +
                                  ". Unable to calculate investment costs for this vehicle type.")
                    continue

                vehicle_lifetime = self.params["vehicles"][v_type]["lifetime"]
                battery_lifetime = self.params["batteries"]["lifetime_battery"]
                capacity = self.schedule.scenario["components"]["vehicle_types"][v_type]["capacity"]
                cost_per_kWh = self.params["batteries"]["cost_per_kWh"]
                c_vehicles_vt = (vehicle_number * (costs_vehicle + (
                        vehicle_lifetime // battery_lifetime) * capacity * cost_per_kWh))
                c_vehicles_annual = c_vehicles_vt / vehicle_lifetime

                self.costs_per_gc[gc]["c_vehicles"] += c_vehicles_vt
                self.costs_per_gc[gc]["c_vehicles_annual"] += c_vehicles_annual

        return self

    def set_total_annual_costs(self):
        """ Calculate the total annual investment.

        :return: self
        :rtype: Costs
        """
        attributes = [
            "c_invest_annual", "c_maint_annual", "c_el_annual"
        ]
        for gcID in self.gcs:
            for key in attributes:
                self.costs_per_gc[gcID]["c_total_annual"] += self.costs_per_gc[gcID][key]
        for key in attributes:
            self.costs_per_gc[self.GARAGE]["c_total_annual"] += self.costs_per_gc[self.GARAGE][key]
        return self

    def set_invest_per_total_km(self):
        """ Calculate the annual investment costs per total driven distance.

        :return: self
        :rtype: Costs
        """
        total_annual_km = self.get_total_annual_km()
        if total_annual_km:
            attributes = [
                "c_vehicles", "c_invest", "c_maint_vehicles", "c_maint_infrastructure",
                "c_maint", "c_el", "c_total"
            ]
            for gcID in self.gcs:
                for key in attributes:
                    self.costs_per_gc[gcID][f"{key}_per_km"] = (
                            self.costs_per_gc[gcID][f"{key}_annual"] / total_annual_km)
            self.costs_per_gc[self.GARAGE]["c_invest_per_km"] = (
                    self.costs_per_gc[self.GARAGE]["c_invest_annual"] /
                    total_annual_km)
            self.costs_per_gc[self.GARAGE]["c_total_per_km"] = (
                    self.costs_per_gc[self.GARAGE]["c_total_annual"] /
                    total_annual_km)
        return self

    def cumulate(self):
        """ Cumulate the costs of vehicles and infrastructure.

        :return: Updated instance
        :rtype: Costs
        """
        # Cumulate gcs variables
        for key in self.get_gc_cost_variables():
            # skip special attributes
            if key in ["station_type", "maximum_gc_power", "max_power_in_plw"]:
                continue
            # Vehicle costs cannot be cumulated since they might be double counted for vehicles
            # with multiple depots. Instead, the vehicle costs were previously calculated in
            # set_vehicle_costs_per_gc()
            if key in ["c_vehicles", "c_vehicles_annual"]:
                continue
            self.costs_per_gc[self.CUMULATED][key] = 0
            for gc in self.costs_per_gc.keys() - [self.CUMULATED]:
                self.costs_per_gc[self.CUMULATED][key] += self.costs_per_gc[gc][key]

        # Since c_vehicles and c_vehicles_annual might have double counting over the other gcs,
        # total invest for the cumulated gc is calculated separately
        # Garage costs are added separately, since their costs come from the garage_workstation
        # and garage_cs which are different to "normal" stations
        self.costs_per_gc[self.CUMULATED]["c_invest"] = (
                self.costs_per_gc[self.CUMULATED]["c_vehicles"]
                + self.costs_per_gc[self.CUMULATED]["c_cs"]
                + self.costs_per_gc[self.CUMULATED]["c_gcs"]
                + self.costs_per_gc[self.CUMULATED]["c_stat_storage"]
                + self.costs_per_gc[self.CUMULATED]["c_feed_in"]
                + self.costs_per_gc[self.GARAGE]["c_invest"]
        )

        self.costs_per_gc[self.CUMULATED]["c_invest_annual"] = (
                self.costs_per_gc[self.CUMULATED]["c_vehicles_annual"]
                + self.costs_per_gc[self.CUMULATED]["c_cs_annual"]
                + self.costs_per_gc[self.CUMULATED]["c_gcs_annual"]
                + self.costs_per_gc[self.CUMULATED]["c_stat_storage_annual"]
                + self.costs_per_gc[self.CUMULATED]["c_feed_in_annual"]
                + self.costs_per_gc[self.GARAGE]["c_invest_annual"]
        )

        total_annual_km = self.get_total_annual_km()
        if total_annual_km:
            self.costs_per_gc[self.CUMULATED]["c_invest_per_km"] = \
                self.costs_per_gc[self.CUMULATED]["c_invest_annual"] / total_annual_km
        return self

    def get_total_annual_km(self):
        """ Calculate total annual kilometers driven, linearly extrapolated from schedule distance.

        :return: Total annual kilometers driven
        :rtype: float
        """
        # calculate yearly driven kilometers
        total_km = self.schedule.get_total_distance() / 1000
        # use full days to caclulate yearly km, since schedules can overlap with ones from next day
        simulated_days = max(
            round(self.scenario.n_intervals / self.scenario.stepsPerHour / 24, 0),
            1)
        return self.DAYS_PER_YEAR / simulated_days * total_km

    def to_csv_lists(self):
        """ Convert costs to a list of lists easily convertible to a CSV.

        :return: List of lists of parameters, units and costs per gc
        :rtype: list
        """
        output = [["parameter", "unit"] + self.get_columns()]
        for key in self.get_vehicle_types():
            # The first two columns contain the parameter and unit 'vehicles'
            row = [key, "vehicles"]

            for col in self.get_columns():
                # Get the number of vehicles at this gc. Stations which have no gc get 0
                row.append(self.vehicles_per_gc.get(col, {}).get(key, 0))
            output.append(row)

        # capacity of stationary storage, only if optimized by oemof_solph at any gc
        storage_row = None
        if getattr(self.schedule, "storage_sizing_gcs", None):
            storage_row = ["stationary storage capacity", "kWh"]
            capacities = {gc: self.schedule.stations.get(gc, {}).get("battery", {}).get("capacity")
                          for gc in self.gcs}
            # no storage (or 0 kWh, i.e. not simulated): empty field
            capacities = {gc: c for gc, c in capacities.items() if c}
            for col in self.get_columns():
                value = (sum(capacities.values()) if col == self.CUMULATED
                         else capacities.get(col))
                storage_row.append(
                    "" if value is None else round(value, self.rounding_precision))

        # Take a single station and take the cost parameters
        cost_parameters = self.get_gc_cost_variables()
        for key in cost_parameters:
            # The first two columns contain the parameter and unit
            row = [key, self.get_unit(key)]
            for col in self.get_columns():
                # Get the cost at this gc. Stations which have no gc get 0
                num = self.costs_per_gc.get(col, {}).get(key, 0)
                try:
                    row.append(round(num, self.rounding_precision))
                except TypeError:
                    row.append(num)
            output.append(row)
            if key == "max_power_in_plw" and storage_row is not None:
                output.append(storage_row)
        return output
