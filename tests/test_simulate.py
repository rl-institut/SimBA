from argparse import Namespace
from csv import DictReader
import json
import logging
from pathlib import Path
import pytest
import sys
import warnings

from matplotlib.backends.backend_agg import FigureCanvasAgg
from spice_ev.report import aggregate_timeseries

from simba import report, util
from simba.costs import calculate_costs
from simba.data_container import DataContainer
from simba.simulate import simulate, modes_simulation
from tests.helpers import record_strategy_options
from tests.test_example import adjust_paths

root_path = Path(__file__).parent.parent
example_path = root_path / "data/examples"


class TestSimulate:
    # Add propagate_mode_errors as developer setting to raise Exceptions.
    NON_DEFAULT_VALUES = {
        "vehicle_types_path": example_path / "vehicle_types/vehicle_types.json",
        "electrified_stations_path":
            example_path / "electrified_stations/electrified_stations.json",
        "station_data_path": example_path / "consumption/all_stations.csv",
        "cost_parameters_path": example_path / "costs/cost_params.json",
        "outside_temperature_over_day_path": example_path / "consumption/default_temp_summer.csv",
        "level_of_loading_over_day_path":
            example_path / "consumption/default_level_of_loading_over_day.csv",
        "schedule_path": example_path / "trips/trips_example.csv",
        "mode": [],
        "interval": 15,
        "propagate_mode_errors": True,
        "preferred_charging_type": "oppb"
    }

    def get_args(self):
        # try to run a mode that does not exist
        # Get the parser from util. This way the test is directly coupled to the parser arguments
        parser = util.get_parser()
        # Set the parser defaults to the specified non default values
        parser.set_defaults(**self.NON_DEFAULT_VALUES)
        # get all args with default values
        args, _ = parser.parse_known_args()
        util.mutate_args_for_spiceev(args)
        args = util.replace_deprecated_arguments(args)

        return args

    def test_basic(self):
        # Get the parser from util. This way the test is directly coupled to the parser arguments
        args = self.get_args()
        simulate(args)

    def test_oemof_objective(self, caplog, tmp_path, monkeypatch):
        # example config: oemof_solph uses the objective file and rates from cost_params.json
        pytest.importorskip("oemof.solph")
        cfg_path = tmp_path / "simba.cfg"
        cfg_path.write_text(adjust_paths(
            (example_path / "configs/oemof_strategy.cfg").read_text(), tmp_path))
        monkeypatch.setattr(sys, "argv", ["foo", "--config", str(cfg_path)])
        args = util.get_args()
        args.output_directory_input = tmp_path
        with caplog.at_level(logging.INFO), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            simulate(args)
        messages = [r.getMessage() for r in caplog.records]
        # effective settings of depot from objective file
        assert any(m.startswith("oemof_objective: GC Station-0 settings") for m in messages)
        # RLM, MV: 7.7 procurement + 2.32 commodity + 1.237 levies + 1.32 concession fee
        # + 2.05 electricity tax = 14.627 ct/kWh
        assert any(m.startswith("oemof: GC Station-0:") and "energy price 0.1463 €/kWh" in m
                   for m in messages)
        # grid connection rate computed by SimBA (MV: 158.3 €/kW / 50 a)
        assert any(m.startswith("oemof: GC Station-0:") and "grid connection 3.17 €/kW·a" in m
                   for m in messages)
        # objective file saved with input files
        assert (tmp_path / "oemof_objective.json").exists()

    def test_oemof_variable_prices(self, caplog, tmp_path, monkeypatch):
        # variable_*: price CSV of the depot drives the optimization
        pytest.importorskip("oemof.solph")
        with open(example_path / "electrified_stations/electrified_stations_depot.json") as f:
            stations = util.uncomment_json_file(f)
        stations["Station-0"]["price_csv"] = {
            "csv_file": str(example_path / "costs/price_timeseries_extended.csv"),
            "procurement_column": "procurement", "virtual_column": "virtual"}
        stations_path = tmp_path / "electrified_stations.json"
        stations_path.write_text(json.dumps(stations))
        objective = json.loads((example_path / "configs/oemof_objective.json").read_text())
        objective["electricity_costs_method"]["value"] = "variable_wo_plw"
        objective.pop("gc_overrides", None)
        objective_path = tmp_path / "objective.json"
        objective_path.write_text(json.dumps(objective))
        cfg_path = tmp_path / "simba.cfg"
        cfg_path.write_text(adjust_paths(
            (example_path / "configs/oemof_strategy.cfg").read_text(), tmp_path))
        monkeypatch.setattr(sys, "argv", ["foo", "--config", str(cfg_path)])
        args = util.get_args()
        args.output_directory_input = tmp_path
        args.electrified_stations_path = stations_path
        args.oemof_objective_path = objective_path
        args.mode = []
        with caplog.at_level(logging.INFO), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            simulate(args)
        messages = [r.getMessage() for r in caplog.records]
        # optimization and cost calculation methods, commodity filled from cost params
        assert any(m.startswith("oemof: GC Station-0:")
                   and "variable_wo_plw (cost calculation fixed_w_plw)" in m
                   and "price series with procurement, fixed commodity" in m for m in messages)

    def get_storage_sizing_args(self, tmp_path, monkeypatch, capacity=100, sizing=None):
        # oemof config with storage sizing (weight 1) and a battery at depot Station-0
        pytest.importorskip("oemof.solph")
        with open(example_path / "electrified_stations/electrified_stations_depot.json") as f:
            stations = util.uncomment_json_file(f)
        stations["Station-0"]["battery"] = {
            "charging_curve_c_rate": [[0, 0.5], [1, 0.5]], "capacity": capacity, "soc": 0}
        stations_path = tmp_path / "electrified_stations.json"
        stations_path.write_text(json.dumps(stations))
        objective = json.loads((example_path / "configs/oemof_objective.json").read_text())
        objective["stationary_storage_sizing"].update(
            dict({"weight": 1, "max_capacity_kWh": 1000}, **(sizing or dict())))
        objective.pop("gc_overrides", None)
        objective_path = tmp_path / "objective.json"
        objective_path.write_text(json.dumps(objective))
        cfg_path = tmp_path / "simba.cfg"
        cfg_path.write_text(adjust_paths(
            (example_path / "configs/oemof_strategy.cfg").read_text(), tmp_path))
        monkeypatch.setattr(sys, "argv", ["foo", "--config", str(cfg_path)])
        args = util.get_args()
        args.output_directory_input = tmp_path
        args.electrified_stations_path = stations_path
        args.oemof_objective_path = objective_path
        args.mode = []
        return args

    def test_oemof_storage_sizing(self, tmp_path, monkeypatch):
        # optimized storage capacity is written to the station, costs use it
        args = self.get_storage_sizing_args(tmp_path, monkeypatch)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            schedule, scenario = simulate(args)
        capacity = scenario.strat.strat_deps.storage_capacities["Station-0 storage"]
        assert capacity != pytest.approx(100)
        assert schedule.stations["Station-0"]["battery"]["capacity"] == pytest.approx(capacity)
        # cost calculation: capex_fix + capex_per_kWh * optimized capacity
        cost_params = json.loads((example_path / "costs/cost_params.json").read_text())
        costs = calculate_costs(cost_params, scenario, schedule, args)
        assert costs.costs_per_gc["Station-0"]["c_stat_storage"] == pytest.approx(1 + capacity)
        # re-run (later modes): sized again from last result (same C-rate), same result
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            scenario = schedule.run(args)
        first_capacity, capacity = (
            capacity, scenario.strat.strat_deps.storage_capacities["Station-0 storage"])
        assert capacity == pytest.approx(first_capacity, rel=1e-3)
        assert schedule.stations["Station-0"]["battery"]["capacity"] == pytest.approx(capacity)
        # re-run without sizing: optimized storage simulated, C-rate kept
        scenario = schedule.run(args, mode="greedy")
        battery = scenario.components.batteries["Station-0 storage"]
        assert battery.capacity == pytest.approx(capacity)
        assert battery.loading_curve.max_power == pytest.approx(0.5 * capacity)
        assert schedule.stations["Station-0"]["battery"]["capacity"] == pytest.approx(capacity)

    def test_storage_capacity_in_cost_report(self, tmp_path, monkeypatch):
        # depots: storage sized at Station-0, fixed at Station-3, no storage at Station-10
        args = self.get_storage_sizing_args(tmp_path, monkeypatch)
        with open(example_path / "electrified_stations/electrified_stations.json") as f:
            stations = util.uncomment_json_file(f)
        for station in stations.values():
            station["type"] = "deps"
        stations["Station-0"]["battery"] = {
            "charging_curve_c_rate": [[0, 0.5], [1, 0.5]], "capacity": 100, "soc": 0}
        stations["Station-3"]["battery"] = {
            "charging_curve_c_rate": [[0, 0.5], [1, 0.5]], "capacity": 50, "soc": 0}
        assert "battery" not in stations["Station-10"]
        args.electrified_stations_path.write_text(json.dumps(stations))
        objective = json.loads(args.oemof_objective_path.read_text())
        objective["gc_overrides"] = [
            {"gcs": ["Station-3"], "stationary_storage_sizing": {"weight": 0}}]
        args.oemof_objective_path.write_text(json.dumps(objective))
        cost_params = json.loads((example_path / "costs/cost_params.json").read_text())

        def storage_rows():
            costs = calculate_costs(cost_params, scenario, schedule, args)
            output = costs.to_csv_lists()
            parameters = [row[0] for row in output]
            rows = [row for row in output if row[0] == "stationary storage capacity"]
            return output[0], parameters, rows

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            schedule, scenario = simulate(args)
        assert schedule.storage_sizing_gcs == ["Station-0"]
        capacity = schedule.stations["Station-0"]["battery"]["capacity"]
        header, parameters, rows = storage_rows()
        assert len(rows) == 1
        # between max_power_in_plw and maximum Nr charging stations
        i = parameters.index("stationary storage capacity")
        assert parameters[i - 1:i + 2] == [
            "max_power_in_plw", "stationary storage capacity", "maximum Nr charging stations"]
        row = dict(zip(header, rows[0]))
        assert row["unit"] == "kWh"
        assert row["Station-0"] == round(capacity, 2)
        # not optimized at this gc, but storage: value given
        assert row["Station-3"] == 50
        # no storage at gc, no gc: empty
        assert row["Station-10"] == row["garage"] == row["Non_electrified_station"] == ""
        assert row["cumulated"] == round(capacity + 50, 2)

        # run without sizing: no row
        scenario = schedule.run(args, mode="greedy")
        assert schedule.storage_sizing_gcs == []
        assert storage_rows()[2] == []

    @staticmethod
    def assert_no_storage_costs(schedule, scenario, args):
        cost_params = json.loads((example_path / "costs/cost_params.json").read_text())
        costs = calculate_costs(cost_params, scenario, schedule, args)
        for key in ["c_stat_storage", "c_stat_storage_annual", "c_maint_stat_storage_annual"]:
            assert costs.costs_per_gc["Station-0"][key] == 0

    def test_oemof_storage_sizing_zero_is_final(self, tmp_path, monkeypatch, caplog):
        # sizing result 0 kWh: no storage costs, later runs without storage
        args = self.get_storage_sizing_args(tmp_path, monkeypatch, sizing={"max_capacity_kWh": 0})
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            schedule, scenario = simulate(args)
        assert schedule.stations["Station-0"]["battery"]["capacity"] == 0
        self.assert_no_storage_costs(schedule, scenario, args)
        # reports of the sizing run: no battery columns (plots and timeseries without storage)
        header = aggregate_timeseries(scenario, "Station-0")["header"]
        assert not [h for h in header if "bat" in h]
        # sizing again: GC without storage (SpiceEV warnings only passed on at log level debug)
        caplog.set_level(logging.DEBUG)
        caplog.clear()
        with pytest.warns(UserWarning, match="Station-0.*no stationary storage"):
            scenario = schedule.run(args)
        assert scenario.components.batteries == dict()
        assert len([r for r in caplog.records if r.levelno == logging.INFO
                    and "Station-0" in r.getMessage() and "capacity 0" in r.getMessage()]) == 1
        # run without sizing: still no storage
        scenario = schedule.run(args, mode="greedy")
        assert scenario.components.batteries == dict()
        assert schedule.stations["Station-0"]["battery"]["capacity"] == 0
        self.assert_no_storage_costs(schedule, scenario, args)

    def test_zero_capacity_storage_in_input(self, tmp_path, monkeypatch, caplog):
        # battery with capacity 0 in electrified stations: no storage
        args = self.get_storage_sizing_args(tmp_path, monkeypatch, capacity=0)
        caplog.set_level(logging.DEBUG)
        with pytest.warns(UserWarning, match="Station-0.*no stationary storage"):
            schedule, scenario = simulate(args)
        assert scenario.components.batteries == dict()
        assert any(r.levelno == logging.INFO and "Station-0" in r.getMessage()
                   and "capacity 0" in r.getMessage() for r in caplog.records)
        assert schedule.stations["Station-0"]["battery"]["capacity"] == 0
        self.assert_no_storage_costs(schedule, scenario, args)

    def test_oemof_objective_rates_missing_logged(self, caplog, tmp_path, monkeypatch):
        # strategy oemof_solph: rates missing in cost params are logged per station
        pytest.importorskip("oemof.solph")
        cost_params = json.loads((example_path / "costs/cost_params.json").read_text())
        del cost_params["stationary_storage"]
        cost_params["default_grid_operator"]["gc"]["MV"].pop("capex_gc_per_kW")
        cost_params_path = tmp_path / "cost_params.json"
        cost_params_path.write_text(json.dumps(cost_params))
        cfg_path = tmp_path / "simba.cfg"
        cfg_path.write_text(adjust_paths(
            (example_path / "configs/oemof_strategy.cfg").read_text(), tmp_path))
        monkeypatch.setattr(sys, "argv", ["foo", "--config", str(cfg_path)])
        args = util.get_args()
        args.output_directory_input = tmp_path
        args.cost_parameters_path = cost_params_path
        args.mode = []
        # objective file weights grid connection: missing rate aborts in SpiceEV
        with caplog.at_level(logging.INFO), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with pytest.raises(Exception, match="Station-0.*grid_connection"):
                args.propagate_mode_errors = True
                simulate(args)
        messages = [r.getMessage() for r in caplog.records]
        assert any("Station-0" in m and "rates left out" in m and "stationary_storage" in m
                   and "capex_gc_per_kW" in m for m in messages)

    def test_oemof_objective_rates_in_later_modes(self, monkeypatch):
        # every SpiceEV run gets the capex rates, also re-runs of later modes
        options = record_strategy_options(monkeypatch)
        args = self.get_args()
        args.mode = ["sim_greedy"]
        simulate(args)
        assert len(options) == 2
        for opts in options:
            assert opts["oemof_objective_rates"]["Station-0"]["grid_connection"] == (
                pytest.approx(158.3 / 50))

    def test_mandatory_missing(self):
        mandatory_args = {
            "vehicle_types_path": example_path / "vehicle_types/vehicle_types.json",
            "electrified_stations_path":
                example_path / "electrified_stations/electrified_stations.json",
            "cost_parameters_path": example_path / "costs/cost_params.json",
            "outside_temperature_over_day_path":
                example_path / "consumption/default_temp_summer.csv",
            "level_of_loading_over_day_path":
                example_path / "consumption/default_level_of_loading_over_day.csv",
            "schedule_path": example_path / "trips/trips_example.csv",
            "mode": [],
            "min_recharge_deps_oppb": 1,
            "min_recharge_deps_depb": 1,
            "gc_power_opps": 100000,
            "gc_power_deps": 100000,
            "cs_power_opps": 300,
            "cs_power_deps_depb": 150,
            "cs_power_deps_oppb": 150,
            "interval": 15,
            "days": None,
            "signal_time_dif": 10,
            "include_price_csv": None,
            "rotation_filter_variable": None,
            "seed": 1,
            "default_buffer_time_opps": 0,
            "default_buffer_time_deps": 0,
            "desired_soc_opps": 1,
            "desired_soc_deps": 1,
            "min_charging_time": 0,
            "default_voltage_level": "MV",
        }

        values = mandatory_args.copy()
        for k, v in mandatory_args.items():
            del values[k]
            with pytest.raises(Exception):
                simulate(Namespace(**values))
            # reset
            values[k] = v

        # required file missing
        for fpath in ["vehicle_types_path", "electrified_stations_path", "cost_parameters_path"]:
            values[fpath] = ""
            with pytest.raises(Exception):
                simulate(Namespace(**values))
            # reset
            values[fpath] = mandatory_args[fpath]

    def test_unknown_mode(self, caplog):
        # try to run a mode that does not exist
        # Get the parser from util. This way the test is directly coupled to the parser arguments
        args = self.get_args()
        args.mode = ["foo"]
        with caplog.at_level(logging.ERROR):
            simulate(args)
        assert caplog.record_tuples == [('root', logging.ERROR, 'Unknown mode foo ignored')]

    def test_late_sim(self, caplog):
        # sim mode has no function, just produces a log info later
        # Get the parser from util. This way the test is directly coupled to the parser arguments
        args = self.get_args()
        args.mode = ["sim", "sim"]
        with caplog.at_level(logging.INFO):
            simulate(args)
        # also captures INFO about running SpiceEV, so only compare last element
        assert caplog.record_tuples[-1] == ('root', logging.INFO, 'Intermediate sim ignored')

    def test_error_handling_in_modes(self, caplog):
        args = self.get_args()
        args.mode = "station_optimization"
        args.propagate_mode_errors = False
        del args.optimizer_config_path
        with caplog.at_level(logging.ERROR):
            simulate(args)
        assert len(caplog.record_tuples) > 0

    def test_modes(self, caplog, tmp_path):
        args = self.get_args()
        args.output_path = tmp_path
        args.propagate_mode_errors = True
        schedule, scenario = simulate(args)
        with caplog.at_level(logging.ERROR):
            args.mode = ["sim"]
            modes_simulation(schedule, scenario, args)

            args.mode = ["sim_greedy"]
            modes_simulation(schedule, scenario, args)

            args.mode = ["neg_depb_to_oppb"]
            modes_simulation(schedule, scenario, args)

            args.mode = ["split_negative_depb"]
            modes_simulation(schedule, scenario, args)

            args.mode = ["station_optimization_single_step"]
            modes_simulation(schedule, scenario, args)

            args.mode = ["station_optimization"]
            modes_simulation(schedule, scenario, args)

        # warning: no column for Station-3 price CSV
        assert len(caplog.record_tuples) == 1

    def test_mode_service_opt(self):
        # basic run
        # Get the parser from util. This way the test is directly coupled to the parser arguments
        args = self.get_args()
        args.mode = ["service_optimization"]
        simulate(args)
        # all rotations remain negative
        args.desired_soc_deps = 0
        args.desired_soc_opps = 0
        simulate(args)

    def test_mode_change_charge_type(self):
        # all rotations remain negative
        args = self.get_args()
        args.mode = ["neg_oppb_to_depb"]
        args.desired_soc_deps = 0
        args.desired_soc_opps = 0
        simulate(args)

    def test_mode_remove_negative(self):
        args = self.get_args()
        args.mode = ["remove_negative"]
        args.desired_soc_deps = 0
        simulate(args)

    def test_mode_report(self, tmp_path):
        # report with cost calculation, write to tmp
        args = self.get_args()
        args.mode = ["report"]
        args.cost_calculation = True
        args.output_path = tmp_path
        args.strategy_deps = "balanced"
        args.strategy_opps = "greedy"
        args.show_plots = False

        # tuned so that some rotations don't complete
        args.days = .33
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            simulate(args)

        # get power procurement price from price sheet
        with open(args.cost_parameters_path) as file:
            cost_params = json.load(file)
            procurement_price = cost_params["default_grid_operator"]["power_procurement"]["charge"]
            # given in ct/kWh, convert to €/kWh with sign change (direction of grid power)
            procurement_price = -procurement_price / 100
        # read out vehicle costs, procurement price must match
        with (tmp_path / "report_1/summary_vehicles_costs.csv").open() as csvfile:
            reader = DictReader(csvfile)
            # save procurement costs and annual energy for each Station
            station_data = {s: {"energy_costs": None, "energy_amount": None}
                            for s in reader.fieldnames if s.startswith("Station")}
            for row in reader:
                if row["parameter"] == "c_el_procurement_annual":
                    for name in station_data:
                        station_data[name]["energy_costs"] = float(row[name])
                if row["parameter"] == "annual_kWh_from_grid":
                    for name in station_data:
                        station_data[name]["energy_amount"] = float(row[name])
            # check quotient: no energy must mean no cost, otherwise procurement price
            for name in station_data:
                energy = station_data[name]["energy_amount"]
                cost = station_data[name]["energy_costs"]
                if energy == 0:
                    assert cost == 0, f"{name} has costs without energy"
                else:
                    assert pytest.approx(cost/energy) == procurement_price, f"{name}: procurement"

    def test_empty_report(self, tmp_path):
        # report with no rotations
        args = self.get_args()
        args.mode = ["remove_negative", "report"]
        args.desired_soc_deps = 0
        args.cost_calculation = True
        args.output_path = tmp_path
        args.show_plots = False
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            simulate(args)

    def test_extended_plot(self, tmp_path):
        args = self.get_args()
        args.mode = ["report"]
        args.output_path = tmp_path
        args.show_plots = False
        args.extended_output_plots = True
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            simulate(args)
            for expected_file in [
                    "active_rotations.png", "charge_types.png", "Station-0_power_overview.png",
                    "distribution_consumption.png", "distribution_distance.png"
            ]:
                assert (tmp_path / f"report_1/extended_plots/{expected_file}").exists(), (
                    f"{expected_file} not found in extended plots")

    def get_power_figures(self, tmp_path, monkeypatch, stations, strategy_deps="greedy"):
        # simulate with extended plots, return GC power plot figures per GC
        stations_path = tmp_path / "electrified_stations.json"
        stations_path.write_text(json.dumps(stations))
        args = self.get_args()
        args.mode = ["report"]
        args.output_path = tmp_path
        args.show_plots = False
        args.cost_calculation = False
        args.extended_output_plots = True
        args.electrified_stations_path = stations_path
        args.strategy_deps = strategy_deps
        args.strategy_opps = "greedy"
        figures = []
        close = report.plt.close

        def capture_close(fig=None):
            # keep closed figures for inspection
            if isinstance(fig, report.plt.Figure):
                figures.append(fig)
            close(fig)
        monkeypatch.setattr(report.plt, "close", capture_close)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            simulate(args)
        power_figures = dict()
        for fig in figures:
            title = fig.axes[0].get_title()
            if title.startswith("Power: "):
                power_figures[title[len("Power: "):]] = fig
        return power_figures

    def get_price_axes(self, fig):
        return [a for a in fig.axes if a.get_ylabel() == "price [ct/kWh]"]

    def get_stations(self):
        with open(example_path / "electrified_stations/electrified_stations.json") as f:
            return util.uncomment_json_file(f)

    def test_extended_plot_price_any_strategy(self, tmp_path, monkeypatch):
        # price CSV: price plotted with greedy, no price CSV: random prices not plotted
        stations = self.get_stations()
        stations["Station-0"]["price_csv"]["csv_file"] = str(
            example_path / "costs/price_timeseries_extended.csv")
        figures = self.get_power_figures(tmp_path, monkeypatch, stations)
        assert len(self.get_price_axes(figures["Station-0"])) == 1
        assert self.get_price_axes(figures["Station-10"]) == []

    def test_extended_plot_no_price_series(self, tmp_path, monkeypatch, caplog):
        # balanced_market without price CSV, missing price CSV: no price plotted
        stations = self.get_stations()
        del stations["Station-0"]["price_csv"]
        stations["Station-3"]["price_csv"]["csv_file"] = str(tmp_path / "missing.csv")
        with caplog.at_level(logging.WARNING):
            figures = self.get_power_figures(
                tmp_path, monkeypatch, stations, strategy_deps="balanced_market")
        assert self.get_price_axes(figures["Station-0"]) == []
        assert self.get_price_axes(figures["Station-3"]) == []
        assert not any("all prices are 0" in r.getMessage() for r in caplog.records)

    def test_extended_plot_zero_prices(self, tmp_path, monkeypatch, caplog):
        # price series with all prices 0: warning, no price plotted
        csv_path = tmp_path / "zero_prices.csv"
        csv_path.write_text("time,procurement\n2022-03-07 00:00:00,0\n2022-03-09 00:00:00,0\n")
        stations = self.get_stations()
        stations["Station-0"]["price_csv"] = {
            "csv_file": str(csv_path), "procurement_column": "procurement"}
        with caplog.at_level(logging.WARNING):
            figures = self.get_power_figures(tmp_path, monkeypatch, stations)
        assert self.get_price_axes(figures["Station-0"]) == []
        assert any(r.getMessage().startswith("Plot GC power: Station-0 has a price series, but")
                   for r in caplog.records)

    def get_tick_fractions(self, ax):
        # positions of y ticks as fraction of axis height
        bottom, top = ax.get_ylim()
        return [(t - bottom) / (top - bottom) for t in ax.get_yticks()]

    def assert_twin_on_power_grid(self, ax, twin):
        # twin ticks on power ticks, nice tick step, data not clipped
        power_fractions = self.get_tick_fractions(ax)
        twin_fractions = self.get_tick_fractions(twin)
        assert len(twin_fractions) >= 2
        for fraction in twin_fractions:
            assert any(fraction == pytest.approx(p, abs=1e-6) for p in power_fractions)
        ticks = twin.get_yticks()
        mantissa = float(f"{ticks[1] - ticks[0]:.6e}".split("e")[0])
        assert mantissa in (1, 2, 5)
        assert twin.get_ylim()[0] <= twin.dataLim.y0
        assert twin.get_ylim()[1] >= twin.dataLim.y1

    def set_price_csv(self, tmp_path, stations, prices):
        # set daily procurement prices of Station-0
        csv_path = tmp_path / "prices.csv"
        csv_path.write_text("time,procurement\n" + "".join(
            f"2022-03-{7 + i:02} 00:00:00,{price}\n" for i, price in enumerate(prices)))
        stations["Station-0"]["price_csv"] = {
            "csv_file": str(csv_path), "procurement_column": "procurement"}

    def patch_timeseries(self, monkeypatch, change_value):
        # change plotted values by function of column header and value
        aggregate = report.aggregate_timeseries

        def aggregate_changed(scenario, gc_id):
            agg_ts = aggregate(scenario, gc_id)
            agg_ts["timeseries"] = [
                [change_value(h, v) for h, v in zip(agg_ts["header"], row)]
                for row in agg_ts["timeseries"]]
            return agg_ts
        monkeypatch.setattr(report, "aggregate_timeseries", aggregate_changed)

    def test_extended_plot_twin_ticks_on_power_grid(self, tmp_path, monkeypatch):
        stations = self.get_stations()
        stations["Station-0"]["price_csv"]["csv_file"] = str(
            example_path / "costs/price_timeseries_extended.csv")
        fig = self.get_power_figures(tmp_path, monkeypatch, stations)["Station-0"]
        # power, price and battery axis
        ax, *twins = fig.axes
        assert len(twins) == 2
        for twin in twins:
            self.assert_twin_on_power_grid(ax, twin)
            # no negative data: no negative ticks, although power axis reaches below 0
            assert ax.get_ylim()[0] < 0
            assert twin.dataLim.y0 >= 0
            assert min(twin.get_yticks()) == 0

    def test_extended_plot_negative_prices_aligned(self, tmp_path, monkeypatch):
        # price axis with larger negative share than power axis: not clipped, zero lines aligned
        stations = self.get_stations()
        self.set_price_csv(tmp_path, stations, [-100, 5, -50])
        fig = self.get_power_figures(tmp_path, monkeypatch, stations)["Station-0"]
        ax = fig.axes[0]
        price_ax, = self.get_price_axes(fig)
        assert price_ax.get_ylim()[0] <= -100
        assert len(fig.axes) == 3
        ratios = [a.get_ylim()[0] / a.get_ylim()[1] for a in fig.axes]
        assert ratios == pytest.approx([ratios[0]] * 3)
        self.assert_twin_on_power_grid(ax, price_ax)

        # power axis is the same as in a plot of only the power curves
        fig_ref, ax_ref = report.plt.subplots(figsize=fig.get_size_inches())
        for line in ax.get_lines():
            if len(line.get_xdata()) > 0:
                ax_ref.plot(line.get_xdata(), line.get_ydata())
        bottom, top = ax_ref.get_ylim()
        assert ax.get_ylim() == pytest.approx((bottom, top))
        ticks = [t for t in ax_ref.get_yticks() if bottom <= t <= top]
        assert list(ax.get_yticks()) == pytest.approx(ticks)
        report.plt.close(fig_ref)

    def test_extended_plot_all_negative_prices(self, tmp_path, monkeypatch):
        # price axis not inverted
        stations = self.get_stations()
        self.set_price_csv(tmp_path, stations, [-100, -20, -50])
        fig = self.get_power_figures(tmp_path, monkeypatch, stations)["Station-0"]
        price_ax, = self.get_price_axes(fig)
        assert price_ax.get_ylim()[0] <= -100
        assert price_ax.get_ylim()[1] > 0
        self.assert_twin_on_power_grid(fig.axes[0], price_ax)

    def test_extended_plot_negative_prices_positive_power(self, tmp_path, monkeypatch):
        # power axis without negative range: price axis keeps its own limits
        monkeypatch.setitem(report.plt.rcParams, "axes.ymargin", 0)
        self.patch_timeseries(
            monkeypatch, lambda header, value: abs(value) if "[kW]" in header else value)
        stations = self.get_stations()
        self.set_price_csv(tmp_path, stations, [-100, 5, -50])
        fig = self.get_power_figures(tmp_path, monkeypatch, stations)["Station-0"]
        price_ax, = self.get_price_axes(fig)
        assert fig.axes[0].get_ylim()[0] == 0
        assert price_ax.get_ylim() == pytest.approx((-100, 5))

    def test_extended_plot_empty_battery(self, tmp_path, monkeypatch):
        # stored energy always 0: nothing to scale, battery axis keeps its own ticks
        self.patch_timeseries(
            monkeypatch, lambda header, value: 0 if header == "bat. stored energy [kWh]" else value)
        fig = self.get_power_figures(tmp_path, monkeypatch, self.get_stations())["Station-0"]
        bat_ax, = [a for a in fig.axes if a.get_ylabel() == "stored battery energy [kWh]"]
        assert bat_ax.get_ylim()[0] < 0 < bat_ax.get_ylim()[1]
        assert len(bat_ax.get_yticks()) >= 2

    def test_extended_plot_legend_right_of_battery_axis(self, tmp_path, monkeypatch):
        # price and battery: legend right of offset battery axis (incl. labels) and inside figure
        stations = self.get_stations()
        stations["Station-0"]["price_csv"]["csv_file"] = str(
            example_path / "costs/price_timeseries_extended.csv")
        figures = self.get_power_figures(tmp_path, monkeypatch, stations)
        fig = figures["Station-0"]
        # closed figure has no renderer: attach a new canvas
        renderer = FigureCanvasAgg(fig).get_renderer()
        bat_ax, = [a for a in fig.axes if a.get_ylabel() == "stored battery energy [kWh]"]
        legend = fig.axes[0].get_legend().get_window_extent(renderer)
        assert legend.x0 >= bat_ax.get_tightbbox(renderer).x1
        assert legend.x1 <= fig.bbox.x1
        # price without battery: legend position unchanged
        ax = figures["Station-3"].axes[0]
        anchor = ax.get_legend().get_bbox_to_anchor().transformed(ax.transAxes.inverted())
        assert anchor.x0 == pytest.approx(1.2)

    def test_create_trips_in_report(self, tmp_path):
        # create_trips_in_report option: must generate valid input trips.csv
        args = self.get_args()
        args.mode = ["report"]
        args.desired_soc_deps = 0
        args.cost_calculation = False
        args.output_path = tmp_path
        args.show_plots = False
        args.create_trips_in_report = True
        # vehicle types with idle consumption
        vehicle_types = DataContainer.get_json_from_file(args.vehicle_types_path, "vehicle types")
        for v_type in vehicle_types.values():
            for v_info in v_type.values():
                v_info["idle_consumption"] = 2
        vehicle_types_path = tmp_path / "vehicle_types.json"
        vehicle_types_path.write_text(json.dumps(vehicle_types), encoding="utf-8")
        args.vehicle_types_path = vehicle_types_path

        # simulate base scenario, report generates new trips.csv in (tmp) output
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            schedule_1, _ = simulate(args)
        trips_path = tmp_path / "report_1/trips.csv"
        with open(trips_path, encoding="utf-8") as f:
            header = DictReader(f).fieldnames
        assert "consumption_driving" in header and "consumption_idle" in header
        assert "consumption" not in header

        # new simulation with generated trips.csv: same consumption for every trip
        args = self.get_args()
        args.input_schedule = trips_path
        args.vehicle_types_path = vehicle_types_path
        schedule_2, _ = simulate(args)
        assert schedule_1.rotations.keys() == schedule_2.rotations.keys()
        for rot_id, rot_1 in schedule_1.rotations.items():
            rot_2 = schedule_2.rotations[rot_id]
            assert rot_2.consumption == pytest.approx(rot_1.consumption)
            assert [t.consumption for t in rot_2.trips] == [t.consumption for t in rot_1.trips]

    def test_pickle(self, tmp_path):
        # create pickle in report
        args = self.get_args()
        args.mode = ["report"]
        args.show_plots = False
        args.cost_calculation = False
        args.output_path = tmp_path
        args.create_pickle_in_report = True
        simulate(args)
        pickle_path = tmp_path / "report_1/scenario.pkl"
        assert pickle_path.exists()

        # read in pickle for new simulation. load_pickle can't be only mode, add dummy sim
        args.mode = ["load_pickle", "sim"]
        args.output_path = None
        args.load_pickle_path = pickle_path
        args.cost_parameters_path = None  # keep original cost parameters
        schedule, _ = simulate(args)
        assert "foo" not in schedule.data_container.cost_parameters_data

        # replace cost parameters after loading pickle
        args.mode = ["load_pickle", "sim"]
        args.cost_parameters_path = tmp_path / "cost_params.json"
        with open(args.cost_parameters_path, "w") as f:
            f.write('{"foo": 1}')
        schedule, _ = simulate(args)
        assert schedule.data_container.cost_parameters_data["foo"] == 1

    def test_mode_recombination(self):
        args = self.get_args()
        args.mode = ["recombination"]
        simulate(args)
