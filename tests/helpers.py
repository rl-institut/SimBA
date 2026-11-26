""" Reusable functions that support tests
"""
import sys
from spice_ev.scenario import Scenario
from simba import util
from simba.data_container import DataContainer
from simba.simulate import pre_simulation
from tests.conftest import example_root


MANDATORY_ARGS = {
    "min_recharge_deps_oppb": 0,
    "min_recharge_deps_depb": 0,
    "gc_power_opps": 1000,
    "gc_power_deps": 1000,
    "cs_power_opps": 100,
    "cs_power_deps_depb": 50,
    "cs_power_deps_oppb": 150,
}


def generate_basic_schedule():
    sys.argv = ["foo", "--config", str(example_root / "configs/basic.cfg")]
    args = util.get_args()
    args.preferred_charging_type = "oppb"
    vars(args).update(MANDATORY_ARGS)
    data_container = DataContainer().fill_with_args(args)
    generated_schedule, args = pre_simulation(args, data_container)
    return generated_schedule, args


def record_strategy_options(monkeypatch):
    """ Record the strategy options of every SpiceEV run.

    :param monkeypatch: pytest monkeypatch fixture
    :return: list of strategy options, one per run
    :rtype: list
    """
    options = []
    run = Scenario.run

    def record_run(scen, strategy_name, strategy_options):
        options.append(strategy_options)
        return run(scen, strategy_name, strategy_options)
    monkeypatch.setattr(Scenario, "run", record_run)
    return options
