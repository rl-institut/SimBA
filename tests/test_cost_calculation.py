import logging
from datetime import datetime, timedelta
from types import SimpleNamespace

import pytest
from spice_ev.costs import find_prices

from tests.test_schedule import BasicSchedule
from simba.util import uncomment_json_file
from simba.costs import Costs, calculate_costs


class TestCostCalculation:
    def test_cost_calculation(self):
        schedule, scenario, args = BasicSchedule().basic_run()
        file = args.cost_parameters_path
        with open(file, "r") as file:
            cost_params = uncomment_json_file(file)

        assert args.strategy_deps == "balanced"
        assert args.strategy_opps == "greedy"
        assert args.cost_calculation

        args.cost_calculation_method_deps = None
        args.cost_calculation_method_opps = None

        costs_vanilla = calculate_costs(cost_params, scenario, schedule, args)

        assert args.strategy_deps == "balanced"
        assert args.strategy_opps == "greedy"

        args.cost_calculation_method_deps = "fixed_wo_plw"
        args.cost_calculation_method_opps = "fixed_wo_plw"
        costs_with_same_strat = calculate_costs(cost_params, scenario, schedule, args)

        # assert all costs are the same
        for station in costs_vanilla.costs_per_gc:
            for key in costs_vanilla.costs_per_gc[station]:
                assert (costs_vanilla.costs_per_gc[station][key] ==
                        costs_with_same_strat.costs_per_gc[station][key]), station

        # test with different method (balanced_market costs for balanced strategy)
        args.cost_calculation_method_deps = "balanced_market"
        args.cost_calculation_method_opps = "balanced_market"
        costs_with_other_strat = calculate_costs(cost_params, scenario, schedule, args)
        station = "cumulated"
        cost_vanilla = costs_vanilla.costs_per_gc[station]
        cost_other = costs_with_other_strat.costs_per_gc[station]
        assert cost_vanilla["c_el_power_price_annual"] != cost_other["c_el_power_price_annual"], (
            "electric power costs should differ")

        # PLW: will create window time series before cost calculation
        args.cost_calculation_method_deps = "fixed_w_plw"
        args.cost_calculation_method_opps = "fixed_w_plw"
        costs_with_other_strat = calculate_costs(cost_params, scenario, schedule, args)
        """
        station = "cumulated"
        for key in costs_vanilla.costs_per_gc[station]:
            if "el_energy" not in key:
                continue
            assert (costs_vanilla.costs_per_gc[station][key] !=
                costs_with_other_strat.costs_per_gc[station][key]), key
        """

    def test_variable_without_price_series_uses_fixed(self, caplog):
        schedule, scenario, args = BasicSchedule().basic_run()
        with open(args.cost_parameters_path, "r") as file:
            cost_params = uncomment_json_file(file)
        args.cost_calculation_method_deps = "fixed_wo_plw"
        args.cost_calculation_method_opps = "fixed_wo_plw"
        # no price_csv: no price series at any station
        for station in schedule.stations.values():
            station.pop("prices", None)
        costs_fixed = calculate_costs(cost_params, scenario, schedule, args)

        args.cost_calculation_method_deps = "variable_wo_plw"
        args.cost_calculation_method_opps = "variable_wo_plw"
        caplog.clear()
        with caplog.at_level(logging.WARNING):
            costs_fallback = calculate_costs(cost_params, scenario, schedule, args)
        fallback_warnings = [r for r in caplog.records if "without price series" in r.message]
        assert len(fallback_warnings) == len(costs_fixed.gcs)
        assert costs_fallback.costs_per_gc["cumulated"]["c_el_annual"] > 0

        # both series set to the price-sheet constants (commodity lookup as in SpiceEV)
        interval_h = scenario.interval.total_seconds() / 3600
        for gc_id, gc in costs_fixed.gcs.items():
            timeseries = vars(scenario)[f"{gc_id}_timeseries"]
            supply = [max(-p, 0) for p in timeseries["grid supply [kW]"]]
            n = len(supply)
            fraction_year = n * scenario.interval / timedelta(days=365)
            energy_pa = sum(supply) * interval_h / fraction_year
            utilization = energy_pa / max(supply) if max(supply) > 0 else 0
            sheet = cost_params[gc.grid_operator]
            commodity, _, _ = find_prices(sheet, None, gc.voltage_level, utilization, energy_pa)
            schedule.stations[gc_id]["prices"] = {
                "procurement": [sheet["power_procurement"]["charge"]] * n,
                "commodity": [commodity] * n,
            }
        costs_constant = calculate_costs(cost_params, scenario, schedule, args)

        for gc_id in costs_fixed.gcs:
            for key in ["c_el_procurement_annual", "c_el_energy_price_annual", "c_el_annual"]:
                fixed = costs_fixed.costs_per_gc[gc_id][key]
                assert costs_fallback.costs_per_gc[gc_id][key] == pytest.approx(fixed), key
                assert costs_constant.costs_per_gc[gc_id][key] == pytest.approx(fixed), key


class TestStorageCorrectionUnit:
    """ Pure unit tests for Costs._storage_correction_eur, independent of any simulation. """

    def test_never_charged_returns_none(self):
        # SoC only ever decreases: no charging event, no price information available
        assert Costs._storage_correction_eur([100, 80, 60], [0.2, 0.2], 1.0) is None

    def test_zero_net_delta_returns_zero(self):
        # charges up, then fully discharges back to the starting level: no net drift
        assert Costs._storage_correction_eur([0, 500, 0], [0.2, None], 0.9) == 0

    def test_surplus_single_charge_counts_efficiency_once(self):
        # charging 5000 kWh from empty at a constant price costs (5000 / efficiency) * price
        efficiency = 0.95
        price = 0.20
        correction = Costs._storage_correction_eur([0, 5000], [price], efficiency)
        assert correction == pytest.approx(-(5000 / efficiency) * price)

    def test_deficit_uses_own_average_charging_price(self):
        # two charging events at different prices, ending below the starting level
        soc_kwh = [1000, 1300, 700, 900]
        prices = [0.10, None, 0.40]
        efficiency = 0.8
        correction = Costs._storage_correction_eur(soc_kwh, prices, efficiency)
        # own_avg_price = (300/eff*0.10 + 200/eff*0.40) / (300/eff + 200/eff) = 0.22
        own_avg_price = (300 / efficiency * 0.10 + 200 / efficiency * 0.40) / (
            300 / efficiency + 200 / efficiency)
        expected = (100 / efficiency) * own_avg_price
        assert correction == pytest.approx(expected)
        assert correction > 0  # deficit increases cost

    def test_surplus_moving_average_discounts_already_consumed_cheap_charge(self):
        # charge cheap, discharge most of it, then charge expensive: the remaining surplus
        # should be valued closer to the expensive price, not a blend of both
        soc_kwh = [0, 1000, 400, 1500]
        prices = [0.10, None, 0.30]
        efficiency = 0.9
        correction = Costs._storage_correction_eur(soc_kwh, prices, efficiency)
        assert correction == pytest.approx(-411.11111111111114)

        # a naive average over the whole charging history would have given a different
        # (too optimistic, less negative) result - the moving average must not match it
        own_avg_price = (1000 / efficiency * 0.10 + 1100 / efficiency * 0.30) / (
            1000 / efficiency + 1100 / efficiency)
        naive = -(1500 / efficiency) * own_avg_price
        assert correction != pytest.approx(naive)
        assert correction < naive  # moving average must value the surplus higher

    def test_leading_and_trailing_unknown_socs_are_ignored(self):
        # None at the edges (e.g. a vehicle not yet or no longer tracked) must be trimmed
        # before computing delta_e, not treated as part of the known range
        with_none = Costs._storage_correction_eur([None, 0, 5000, None], [None, 0.2], 0.95)
        without_none = Costs._storage_correction_eur([0, 5000], [0.2], 0.95)
        assert with_none == pytest.approx(without_none)

    def test_missing_price_at_a_charging_step_falls_back_to_own_average(self):
        # three charging steps, the middle one has no price information
        soc_kwh = [0, 100, 300, 400]
        prices = [0.20, None, 0.40]
        efficiency = 1.0
        correction = Costs._storage_correction_eur(soc_kwh, prices, efficiency)
        assert correction == pytest.approx(-120.0)

    def test_interior_gap_in_soc_kwh_raises(self):
        # a None strictly between the first and last known soc (not merely at the edges) would
        # silently be skipped by soc_kwh[t + 1] - soc_kwh[t] otherwise - must fail loudly instead
        soc_kwh = [0, 100, None, 300]
        prices = [0.20, 0.20, 0.20]
        with pytest.raises(AssertionError):
            Costs._storage_correction_eur(soc_kwh, prices, 1.0)


class TestStorageCorrectionHelpers:
    """ Unit tests for the attribution/price-lookup helpers, using lightweight stand-ins
    instead of a full simulation. """

    def test_last_rotation_gc_per_vehicle(self):
        early = datetime(2024, 1, 1, 8, 0)
        late = datetime(2024, 1, 1, 14, 0)
        rotations = {
            "r1": SimpleNamespace(vehicle_id="v1", departure_time=early, departure_name="A"),
            "r2": SimpleNamespace(vehicle_id="v1", departure_time=late, departure_name="B"),
            "r3": SimpleNamespace(vehicle_id="v2", departure_time=early, departure_name="Z"),
            "r4": SimpleNamespace(vehicle_id=None, departure_time=early, departure_name="A"),
        }
        costs = Costs.__new__(Costs)
        costs.schedule = SimpleNamespace(rotations=rotations)
        costs.gcs = {"A": None, "B": None}

        result = costs._last_rotation_gc_per_vehicle()

        # v1's later rotation (departing at B) wins over the earlier one (departing at A)
        assert result["v1"] == "B"
        # v2's only rotation departs at a non-electrified station
        assert result["v2"] == Costs.NOT_ELECTRIFIED
        # rotations without a vehicle_id are ignored
        assert "v3" not in result

    def test_vehicle_price_series_follows_connected_gc(self):
        costs = Costs.__new__(Costs)
        connected = [{"v1": "cs_A"}, {}, {"v1": "cs_B"}]
        costs.scenario = SimpleNamespace(
            connected=connected,
            n_intervals=len(connected),
            components=SimpleNamespace(charging_stations={
                "cs_A": SimpleNamespace(parent="A"),
                "cs_B": SimpleNamespace(parent="B"),
            })
        )
        price_series = {"A": [10, 20, 30], "B": [1, 2, 3]}

        result = costs._vehicle_price_series("v1", price_series)

        # connected to cs_A (gc A) at t=0, disconnected at t=1, connected to cs_B (gc B) at t=2
        assert result == [10, None, 3]

    def test_vehicle_price_series_batches_multiple_runs(self):
        # several contiguous runs: two timesteps at cs_A, a disconnect, three timesteps at cs_B,
        # then a run at cs_C up to the very last timestep
        costs = Costs.__new__(Costs)
        connected = [
            {"v1": "cs_A"}, {"v1": "cs_A"}, {}, {"v1": "cs_B"}, {"v1": "cs_B"},
            {"v1": "cs_B"}, {"v1": "cs_C"},
        ]
        costs.scenario = SimpleNamespace(
            connected=connected,
            n_intervals=len(connected),
            components=SimpleNamespace(charging_stations={
                "cs_A": SimpleNamespace(parent="A"),
                "cs_B": SimpleNamespace(parent="B"),
                "cs_C": SimpleNamespace(parent="C"),
            })
        )
        price_series = {
            "A": [10, 11, 12, 13, 14, 15, 16],
            "B": [20, 21, 22, 23, 24, 25, 26],
            # "C" deliberately has no price series, to check the "gc_prices is None" guard
        }

        result = costs._vehicle_price_series("v1", price_series)

        assert result == [10, 11, None, 23, 24, 25, None]


class TestStorageCorrectionIntegration:
    """ Integration tests wiring set_storage_level_cost_correction into calculate_costs, using
    a real (schedule, scenario) pair. Exact correction amounts are already covered by
    TestStorageCorrectionUnit; these tests check that the flag/logging/CSV plumbing works. """

    @staticmethod
    def _basic_setup():
        schedule, scenario, args = BasicSchedule().basic_run()
        with open(args.cost_parameters_path, "r") as f:
            cost_params = uncomment_json_file(f)
        return schedule, scenario, args, cost_params

    def test_flag_off_leaves_correction_at_zero(self):
        schedule, scenario, args, cost_params = self._basic_setup()
        args.clean_costs_storage_level = False

        costs = calculate_costs(cost_params, scenario, schedule, args)

        for gc, values in costs.costs_per_gc.items():
            assert values["c_el_storage_level_correction_annual"] == 0, gc

    def test_flag_on_wires_correction_into_totals_and_csv(self):
        schedule, scenario, args, cost_params = self._basic_setup()

        args.clean_costs_storage_level = False
        costs_off = calculate_costs(cost_params, scenario, schedule, args)

        # basic.cfg never cycles the battery: inject drift
        bat_id = "Station-0 storage"
        n = scenario.n_intervals
        scenario.batteryLevels[bat_id] = [0.0] * (n - 1) + [123.0]

        args.clean_costs_storage_level = True
        costs_on = calculate_costs(cost_params, scenario, schedule, args)

        gc_id = "Station-0"
        correction = costs_on.costs_per_gc[gc_id]["c_el_storage_level_correction_annual"]
        assert correction != 0

        # wiring: corrected c_el_annual must equal the uncorrected value plus the correction
        assert costs_on.costs_per_gc[gc_id]["c_el_annual"] == pytest.approx(
            costs_off.costs_per_gc[gc_id]["c_el_annual"] + correction)
        # totals: annual costs of the gc and the cumulated column include the correction
        assert costs_on.costs_per_gc[gc_id]["c_total_annual"] == pytest.approx(
            costs_off.costs_per_gc[gc_id]["c_total_annual"] + correction)
        cumulated = costs_on.costs_per_gc[Costs.CUMULATED]
        assert cumulated["c_el_storage_level_correction_annual"] == pytest.approx(sum(
            values["c_el_storage_level_correction_annual"]
            for gc, values in costs_on.costs_per_gc.items() if gc != Costs.CUMULATED))

        # a gc without any storage drift stays untouched
        assert costs_on.costs_per_gc["Station-3"]["c_el_storage_level_correction_annual"] == 0

        # the correction is listed as its own row in the CSV output
        csv_rows = costs_on.to_csv_lists()
        keys = [row[0] for row in csv_rows]
        assert "c_el_storage_level_correction_annual" in keys

    def test_negative_vehicle_soc_is_clamped_to_zero(self, monkeypatch):
        schedule, scenario, args, cost_params = self._basic_setup()
        args.clean_costs_storage_level = True
        n = scenario.n_intervals
        v_id, vehicle = next(iter(scenario.components.vehicles.items()))
        capacity = vehicle.battery.capacity
        efficiency = vehicle.battery.efficiency

        # only this vehicle drifts: charges -100 kWh -> 0 at 0.20 EUR/kWh, then 0 -> 50 kWh at
        # 0.40 EUR/kWh (without clamping, the moving average would divide by zero)
        scenario.vehicle_socs = {
            v_id: [-100 / capacity] * (n - 2) + [0, 50 / capacity]}
        prices = [0.20] * (n - 2) + [0.40, 0.40]
        monkeypatch.setattr(Costs, "_vehicle_price_series", lambda self, v, f: prices)

        costs = calculate_costs(cost_params, scenario, schedule, args)

        # only the 50 kWh stored above 0 count as surplus, valued at the price they were bought
        annual_factor = (Costs.DAYS_PER_YEAR * 24 * 3600) / (
            n * scenario.interval.total_seconds())
        expected = -(50 / efficiency) * 0.40 * annual_factor
        # booked to the gc of the vehicle's last rotation only
        last_gc = costs._last_rotation_gc_per_vehicle()[v_id]
        for gc, values in costs.costs_per_gc.items():
            if gc == Costs.CUMULATED:
                continue
            assert values["c_el_storage_level_correction_annual"] == pytest.approx(
                expected if gc == last_gc else 0), gc

    def test_variable_and_market_methods_with_price_csv(self):
        # Station-0 has a price CSV with procurement and commodity, Station-3 only procurement
        schedule, scenario, args, cost_params = self._basic_setup()
        bat_id = "Station-0 storage"
        n = scenario.n_intervals
        args.clean_costs_storage_level = True

        for method in ["variable_wo_plw", "balanced_market"]:
            args.cost_calculation_method_deps = method
            args.cost_calculation_method_opps = method
            # vehicles also book corrections to Station-0: compare with and without battery drift
            corrections = []
            for battery_levels in ([0.0] * n, [0.0] * (n - 1) + [123.0]):
                scenario.batteryLevels[bat_id] = battery_levels
                costs = calculate_costs(cost_params, scenario, schedule, args)
                corrections.append(
                    costs.costs_per_gc["Station-0"]["c_el_storage_level_correction_annual"])
            # surplus at the end of the simulation lowers the costs
            assert corrections[1] < corrections[0], method

    def test_pv_surplus_is_wired_into_the_battery_correction(self, monkeypatch):
        # vehicles also book corrections to Station-0: compare two runs differing only in PV
        schedule, scenario, args, cost_params = self._basic_setup()
        bat_id = "Station-0 storage"
        gc_id = "Station-0"
        n = scenario.n_intervals
        # battery charges from 0 to 123 kWh in the last step (index n - 2 -> n - 1)
        scenario.batteryLevels[bat_id] = [0.0] * (n - 1) + [123.0]
        args.clean_costs_storage_level = True
        monkeypatch.setattr(Costs, "_feed_in_remuneration_price", lambda self, gc: 0.05)

        scenario.localGenerationPower[gc_id] = [0.0] * n
        costs_no_pv = calculate_costs(cost_params, scenario, schedule, args)
        correction_no_pv = costs_no_pv.costs_per_gc[gc_id]["c_el_storage_level_correction_annual"]

        # abundant PV exactly when the battery charges
        scenario.localGenerationPower[gc_id] = [0.0] * (n - 2) + [1e6, 0.0]
        costs_with_pv = calculate_costs(cost_params, scenario, schedule, args)
        correction_with_pv = (
            costs_with_pv.costs_per_gc[gc_id]["c_el_storage_level_correction_annual"])

        # charging covered by (cheaper) PV shrinks the cost reduction of the surplus
        assert correction_with_pv > correction_no_pv

    def test_logging_reports_before_after_and_delta(self, caplog):
        schedule, scenario, args, cost_params = self._basic_setup()

        bat_id = "Station-0 storage"
        n = scenario.n_intervals
        scenario.batteryLevels[bat_id] = [0.0] * (n - 1) + [123.0]
        args.clean_costs_storage_level = True

        with caplog.at_level(logging.INFO):
            costs = calculate_costs(cost_params, scenario, schedule, args)

        correction = costs.costs_per_gc["Station-0"]["c_el_storage_level_correction_annual"]
        assert correction != 0
        assert any(
            "Station-0: electricity costs corrected for storage level drift" in r.message
            for r in caplog.records)
        assert any(
            "Cumulated electricity costs corrected for storage level drift" in r.message
            for r in caplog.records)


class TestGcPriceSeries:
    """ Unit tests for Costs._gc_price_series, using lightweight stand-ins. """

    # grid supply is negative for import; 5 kW export at t=2 is not billed
    GRID_SUPPLY = [-10, -20, 5, -30]
    BILLED_KWH = [10, 20, 0, 30]

    @staticmethod
    def _costs(method, prices=None, procurement=30):
        costs = Costs.__new__(Costs)
        costs.scenario = SimpleNamespace(n_intervals=4, stepsPerHour=1)
        setattr(costs.scenario, "A_timeseries",
                {"grid supply [kW]": TestGcPriceSeries.GRID_SUPPLY})
        costs.gcs = {"A": SimpleNamespace(grid_operator="op")}
        costs.params = {"op": {"taxes": {"value_added_tax": 20}}}
        # energy costs: 30 + 20 + 12 - 20 % VAT on 10 capacity costs = 60 EUR for 60 kWh
        costs.costs_per_gc = {"A": {
            "c_el_procurement_annual": procurement, "c_el_energy_price_annual": 20,
            "c_el_taxes_annual": 12, "c_el_power_price_annual": 10}}
        costs.el_cost_inputs = {"A": {"method": method, "prices": prices}}
        return costs

    def test_fixed_method_gives_flat_price_of_billed_energy_costs(self):
        costs = self._costs("fixed_wo_plw")
        assert costs._gc_price_series("A", annual_factor=1) == pytest.approx([1.0] * 4)

    def test_variable_method_follows_price_series_and_matches_billed_costs(self):
        # procurement and commodity in ct/kWh, longer than the scenario (truncated)
        prices = {"procurement": [10, 20, 10, 20, 99], "commodity": [5, 5, 5, 5, 99]}
        costs = self._costs("variable_wo_plw", prices)
        result = costs._gc_price_series("A", annual_factor=1)
        assert len(result) == 4
        # price differences follow the series, incl. VAT
        assert result[1] - result[0] == pytest.approx(0.10 * 1.2)
        # energy-weighted mean price matches the billed energy costs
        assert sum(p * e for p, e in zip(result, self.BILLED_KWH)) == pytest.approx(60)

    def test_variable_method_with_static_commodity(self):
        prices = {"procurement": [10, 20, 10, 20], "commodity": None}
        costs = self._costs("variable_wo_plw", prices)
        result = costs._gc_price_series("A", annual_factor=1)
        assert result[1] - result[0] == pytest.approx(0.10 * 1.2)
        assert sum(p * e for p, e in zip(result, self.BILLED_KWH)) == pytest.approx(60)

    def test_non_variable_method_ignores_price_series(self):
        prices = {"procurement": None, "commodity": [10, 30, 10, 30]}
        costs = self._costs("balanced_market", prices)
        assert costs._gc_price_series("A", annual_factor=1) == pytest.approx([1.0] * 4)

    def test_failed_cost_calculation_gives_zero_prices(self):
        costs = self._costs("variable_wo_plw", procurement=0)
        costs.costs_per_gc["A"] = {key: 0 for key in costs.costs_per_gc["A"]}
        assert costs._gc_price_series("A", annual_factor=1) == [0] * 4


class TestPvAttributionUnit:
    """ Pure unit tests for the PV/grid merit-order split used for stationary batteries (see
    docs/source/simba_features.rst, "PV attribution for stationary batteries"), independent of
    any simulation. """

    @staticmethod
    def _costs(pv, fixed_loads, cs_loads, steps_per_hour=1):
        costs = Costs.__new__(Costs)
        costs.scenario = SimpleNamespace(
            stepsPerHour=steps_per_hour,
            localGenerationPower={"A": pv},
            fixedLoads={"A": fixed_loads},
            connChargeByTS={"A": cs_loads},
        )
        costs._feed_in_remuneration_price = lambda gc_id: 0.05
        return costs

    def test_battery_prices_with_pv_splits_charging_by_merit_order(self):
        # charge 0 -> 50 (step 0), idle (step 1), charge 50 -> 150 (step 2)
        soc_kwh = [0, 50, 50, 150]
        # PV surplus after fixed loads and bus charging: 30 kWh (step 0), 40 kWh (step 2)
        costs = self._costs(
            pv=[50, 0, 140, 0],
            fixed_loads=[{"x": 15}, {}, {"x": 50}, {}],
            cs_loads=[{"cs1": 5}, {}, {"cs1": 50}, {}])

        blended = costs._battery_prices_with_pv("A", soc_kwh, [0.30] * 4, 1.0)

        # step 0: 30 of 50 kWh from PV -> (20*0.30 + 30*0.05) / 50 = 0.15
        # step 2: 40 of 100 kWh from PV -> (60*0.30 + 40*0.05) / 100 = 0.20
        assert blended == pytest.approx([0.15, 0.30, 0.20, 0.30])

    def test_battery_prices_with_pv_converts_power_to_energy(self):
        # 90 kW surplus at 60 steps per hour = 1.5 kWh of a 3 kWh charging step
        costs = self._costs(pv=[120, 0], fixed_loads=[{"x": 20}, {}],
                            cs_loads=[{"cs1": 10}, {}], steps_per_hour=60)
        blended = costs._battery_prices_with_pv("A", [0, 3], [0.30, 0.30], 1.0)
        assert blended[0] == pytest.approx((1.5 * 0.30 + 1.5 * 0.05) / 3)

    def test_battery_prices_with_pv_is_a_no_op_without_pv(self):
        costs = self._costs(pv=[0, 0, 0], fixed_loads=[{}] * 3, cs_loads=[{}] * 3)
        grid_prices = [0.30, 0.30, 0.30]
        assert costs._battery_prices_with_pv("A", [0, 50, 150], grid_prices, 1.0) == grid_prices

    def test_feed_in_remuneration_price_picks_matching_kwp_tier(self):
        costs = Costs.__new__(Costs)
        costs.scenario = SimpleNamespace(components=SimpleNamespace(
            photovoltaics={"pv1": SimpleNamespace(parent="A", nominal_power=50)}))
        costs.gcs = {"A": SimpleNamespace(grid_operator="abc-netz")}
        costs.params = {"abc-netz": {"feed-in_remuneration": {
            "PV": {"kWp": [10, 100, 1000], "remuneration": [8, 5, 3]}}}}

        # 50 kWp falls into the second tier (<= 100 kWp) -> 5 ct/kWh -> 0.05 EUR/kWh
        assert costs._feed_in_remuneration_price("A") == pytest.approx(0.05)

    def test_feed_in_remuneration_price_is_zero_without_pv_plant(self):
        costs = Costs.__new__(Costs)
        costs.scenario = SimpleNamespace(components=SimpleNamespace(photovoltaics={}))
        costs.gcs = {"A": SimpleNamespace(grid_operator="abc-netz")}
        costs.params = {}
        assert costs._feed_in_remuneration_price("A") == 0.0

    def test_feed_in_remuneration_price_warns_and_is_zero_above_highest_tier(self, caplog):
        costs = Costs.__new__(Costs)
        costs.scenario = SimpleNamespace(components=SimpleNamespace(
            photovoltaics={"pv1": SimpleNamespace(parent="A", nominal_power=5000)}))
        costs.gcs = {"A": SimpleNamespace(grid_operator="abc-netz")}
        costs.params = {"abc-netz": {"feed-in_remuneration": {
            "PV": {"kWp": [10, 100, 1000], "remuneration": [8, 5, 3]}}}}
        with caplog.at_level(logging.WARNING):
            assert costs._feed_in_remuneration_price("A") == 0.0
        assert any("no feed-in remuneration defined" in r.message for r in caplog.records)
