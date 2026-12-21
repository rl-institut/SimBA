import logging
from datetime import timedelta

import pytest
from spice_ev.costs import find_prices

from tests.test_schedule import BasicSchedule
from simba.util import uncomment_json_file
from simba.costs import calculate_costs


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
