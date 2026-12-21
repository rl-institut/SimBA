from argparse import Namespace
from copy import deepcopy
from datetime import timedelta, datetime # noqa
import logging
import math
import numpy as np
import pytest
import sys
import warnings

from spice_ev.events import VehicleEvent
from spice_ev.report import generate_soc_timeseries
import spice_ev.scenario as scenario

from simba import optimizer_util, rotation, schedule, util
from simba.data_container import DataContainer
from simba.simulate import pre_simulation
from tests.conftest import example_root, file_root
from tests.helpers import generate_basic_schedule, MANDATORY_ARGS, record_strategy_options


def two_depot_rotations_args(tmp_path, departure):
    """ Get args for two depot rotations, the second one departing at the given time.

    :param tmp_path: directory for the trips file
    :type tmp_path: pathlib.Path
    :param departure: departure of the second rotation (hh:mm)
    :type departure: str
    :return: arguments for adaptive dispatch
    :rtype: Namespace
    """
    dep_2 = datetime.fromisoformat(f"2022-03-07 {departure}")
    mid_2 = dep_2 + timedelta(minutes=20)
    arr_2 = dep_2 + timedelta(minutes=40)
    header = ("rotation_id,line,departure_name,departure_time,arrival_time,arrival_name,"
              "distance,vehicle_type,temperature,level_of_loading,charging_type")
    # vehicle type SB: 1.2 kWh/km, 250 kWh, 120 kW at Station-0
    # first rotation arrives at 13:56 and consumes 50 %, second one 51 % of the capacity
    trips = [
        "1,L,Station-0,2022-03-07 13:04:00,2022-03-07 13:30:00,Station-1,52084,SB,20,0,depb",
        "1,L,Station-1,2022-03-07 13:30:00,2022-03-07 13:56:00,Station-0,52083,SB,20,0,depb",
        f"2,L,Station-0,{dep_2},{mid_2},Station-1,53125,SB,20,0,depb",
        f"2,L,Station-1,{mid_2},{arr_2},Station-0,53125,SB,20,0,depb",
    ]
    schedule_path = tmp_path / "trips.csv"
    schedule_path.write_text("\n".join([header] + trips))

    sys.argv = ["foo", "--config", str(example_root / "configs/basic.cfg")]
    args = util.get_args()
    args.schedule_path = schedule_path
    args.assign_strategy = "adaptive"
    # time steps start at full 5 minutes (13:00, 13:05, ...)
    args.interval = 5
    args.signal_time_dif = 4
    args.default_buffer_time_deps = 0
    args.min_charging_time = 0
    args.desired_soc_deps = 1
    return args


class BasicSchedule:
    temperature_path = example_root / 'consumption/default_temp_winter.csv'
    lol_path = example_root / 'consumption/default_level_of_loading_over_day.csv'
    vehicle_types_path = example_root / "vehicle_types/vehicle_types.json"
    electrified_stations_path = example_root / "electrified_stations/electrified_stations.json"
    path_to_all_station_data = example_root / "consumption/all_stations.csv"

    @pytest.fixture
    def default_schedule_arguments(self):
        arguments = {
            "vehicle_types_path": self.vehicle_types_path,
            "electrified_stations_path": self.electrified_stations_path,
            "station_data_path": self.path_to_all_station_data,
            "outside_temperature_over_day_path": self.temperature_path,
            "level_of_loading_over_day_path": self.lol_path
        }
        return arguments

    def basic_run(self):
        """Returns a schedule, scenario and args after running SimBA from config.
        :return: schedule, scenario, args
        """
        # set the system variables to imitate the console call with the config argument.
        # first element has to be set to something or error is thrown
        sys.argv = ["foo", "--config", str(example_root / "configs/basic.cfg")]
        args = util.get_args()

        data_container = DataContainer().fill_with_args(args)
        first_trip = min([t["arrival_time"] for t in data_container.trip_data])
        data_container.trip_data = [t for t in data_container.trip_data
                                    if t["arrival_time"] - first_trip < timedelta(hours=10)]
        sched, args = pre_simulation(args, data_container)
        scen = sched.run(args)
        return sched, scen, args


class TestSchedule(BasicSchedule):
    def test_c_rate_and_absolute_curves_same_results(self):
        # example data (vehicle types in kW, station battery in C-rate): no curve warnings
        with warnings.catch_warnings(record=True) as record:
            warnings.simplefilter("always")
            sched, scen, args = self.basic_run()
        assert not [w for w in record if "curve" in str(w.message)]
        battery = scen.components.batteries["Station-0 storage"]
        assert battery.loading_curve.max_power == pytest.approx(0.17 * 300)
        assert "charging_curve" not in sched.vehicle_types["AB"]["oppb"]

        # same results with C-rate vehicle types and absolute (deprecated) station battery curve
        args.vehicle_types_path = file_root / "vehicle_types_c_rate.json"
        with open(args.electrified_stations_path, encoding="utf-8") as f:
            stations = util.uncomment_json_file(f)
        del stations["Station-0"]["battery"]["charging_curve_c_rate"]
        stations["Station-0"]["battery"]["charging_curve"] = [[0, 51], [1, 51]]
        with pytest.warns(FutureWarning, match="stationary battery at Station-0.*deprecated"):
            data_container = DataContainer().fill_with_args(args)
            util.resolve_csv_files(stations, args.data_dir)
            data_container.add_stations(stations)
        first_trip = min([t["arrival_time"] for t in data_container.trip_data])
        data_container.trip_data = [t for t in data_container.trip_data
                                    if t["arrival_time"] - first_trip < timedelta(hours=10)]
        sched_c, args = pre_simulation(args, data_container)
        scen_c = sched_c.run(args)
        for vt, charging_types in sched.vehicle_types.items():
            for ct, v_info in charging_types.items():
                curve_c = sched_c.vehicle_types[vt][ct]["charging_curve_c_rate"]
                assert sum(curve_c, []) == pytest.approx(sum(v_info["charging_curve_c_rate"], []))
        assert scen_c.components.batteries["Station-0 storage"].loading_curve.max_power == (
            pytest.approx(battery.loading_curve.max_power))
        for socs_c, socs in zip(scen_c.socs, scen.socs):
            assert socs_c == pytest.approx(socs)
        for gc_name, load in scen.totalLoad.items():
            assert scen_c.totalLoad[gc_name] == pytest.approx(load)
        for b_id, levels in scen.batteryLevels.items():
            assert scen_c.batteryLevels[b_id] == pytest.approx(levels)

    def test_allow_opp_charging(self):
        # test if the schedule properly skips charging events if the rotation is not allowed
        # to opportunity charge
        sched, scen, args = BasicSchedule().basic_run()
        oppb_rotations = [rot for rot in sched.rotations.values() if rot.charging_type == "oppb"]
        assert len(oppb_rotations) >= 1
        oppb_rotation = oppb_rotations[0]
        vehicle = oppb_rotation.vehicle_id
        assert oppb_rotation.allow_opp_charging_for_oppb is True
        index = list(scen.components.vehicles.keys()).index(vehicle)
        min_soc = min(s[index] for s in scen.socs if s[index] is not None)
        vehicle_event = [e for e in scen.events.vehicle_events if e.vehicle_id == vehicle]
        charge_events = 0
        for e in vehicle_event:
            if vars(e).get("update", {}).get("connected_charging_station") is not None:
                charge_events += 1

        assert charge_events > 0, \
            "Rotation has no charge events to check if allow_opp_charging_for_oppb works"
        for rot in oppb_rotations:
            rot.allow_opp_charging_for_oppb = False
        scen2 = sched.run(args)

        index = list(scen2.components.vehicles.keys()).index(vehicle)
        min_soc_charging_not_allowed = min(s[index] for s in scen2.socs if s[index] is not None)
        assert min_soc_charging_not_allowed < min_soc

    def test_optional_timeseries(self):
        # Test if simulation runs if level of loading and temperature timeseries is not given
        sys.argv = ["foo", "--config", str(example_root / "configs/minimal.cfg")]
        args = util.get_args()
        data_container = DataContainer().fill_with_args(args)
        vehicle_mileage_path = None
        found = False
        for vt in data_container.vehicle_types_data.values():
            for ct in vt.values():
                if isinstance(ct["mileage"], str):
                    vehicle_mileage_path = ct["mileage"]
                    found = True
                    break
            if found:
                break

        sched, args = pre_simulation(args, data_container)

        # Make sure at least a single used vehicle type has mileage lookup.
        some_used_vehicle_type = next(iter(sched.rotations.values())).vehicle_type
        data_container.vehicle_types_data[some_used_vehicle_type][
            "oppb"]["mileage"] = vehicle_mileage_path
        data_container.vehicle_types_data[some_used_vehicle_type][
            "depb"]["mileage"] = vehicle_mileage_path

        # Delete the lol and temp data sources -> pre-simulation should fail,
        # since consumption cannot be calculated
        data_container.level_of_loading_data = {}
        data_container.temperature_data = {}
        for trip in data_container.trip_data:
            print(trip)
        with pytest.raises(Exception):
            sched, args = pre_simulation(args, data_container)

        # if all vehicle types have constant consumption, pre-simulation should work
        for vt in data_container.vehicle_types_data.values():
            for ct in vt.values():
                ct["mileage"] = 1
        _, _ = pre_simulation(args, data_container)

    def test_timestep(self):
        # Get the parser from util. This way the test is directly coupled to the parser arguments
        sys.argv = ["foo", "--config", str(example_root / "configs/minimal.cfg")]
        args = util.get_args()
        data_container = DataContainer().fill_with_args(args)

        assert args.interval == 1

        # Reduce rotations to increase simulation / test speed
        some_rotation = data_container.trip_data[0]["rotation_id"]
        data_container.trip_data = [trip_dict for trip_dict in data_container.trip_data
                                    if trip_dict["rotation_id"] == some_rotation]

        first_trip = None
        last_trip = None
        for trip in data_container.trip_data:
            if first_trip is None or trip["departure_time"] < first_trip["departure_time"]:
                first_trip = trip
            if last_trip is None or trip["arrival_time"] > last_trip["arrival_time"]:
                last_trip = trip

        # Make sure the duration is not an integer multiple of interval
        first_trip["departure_time"] -= timedelta(minutes=1)
        first_trip["departure_time"] = first_trip["departure_time"].replace(second=0)
        last_trip["arrival_time"] += timedelta(minutes=1)
        last_trip["arrival_time"] = last_trip["arrival_time"].replace(second=30)
        duration_in_s = (last_trip["arrival_time"] - first_trip["departure_time"]).total_seconds()
        assert duration_in_s % (args.interval * 60) != 0

        n_steps = math.ceil((duration_in_s + args.signal_time_dif * 60) / (args.interval * 60)) + 1
        sched, args = pre_simulation(args, data_container)
        scenario = sched.generate_scenario(args)
        assert n_steps == scenario.n_intervals
        scenario.run("distributed", vars(args).copy())
        assert scenario.strat.current_time >= last_trip["arrival_time"]
        assert all(
            not isinstance(e, VehicleEvent) for e in scenario.strat.world_state.future_events)

        # Make sure that if the last step would not have been simulated,
        # a vehicle_event would still be up for simulation
        scenario = sched.generate_scenario(args)
        scenario.n_intervals -= 1
        scenario.run("distributed", vars(args).copy())
        assert scenario.strat.current_time < last_trip["arrival_time"]
        assert any(isinstance(e, VehicleEvent) for e in scenario.strat.world_state.future_events)

    def test_mandatory_options_exit(self):
        """
        Check if the schedule creation properly throws an error in case of missing mandatory options
        """
        sys.argv = ["foo", "--config", str(example_root / "configs/minimal.cfg")]
        args = util.get_args()
        data_container = DataContainer().fill_with_args(args)

        for key in MANDATORY_ARGS.keys():
            args = util.get_args()
            args.__delattr__(key)
            with pytest.raises(Exception):
                # schedule creation without mandatory arg
                schedule.Schedule.from_datacontainer(data_container, args)

    def test_station_data_reading(self, caplog):
        """ Test if the reading of the geo station data works and outputs warnings in
        case the data was problematic, e.g. not numeric or not existent

        :param caplog: pytest fixture to capture logging
        """
        sys.argv = ["foo", "--config", str(example_root / "configs/minimal.cfg")]
        args = util.get_args()
        data_container = DataContainer().fill_with_args(args)

        generated_schedule, args = pre_simulation(args, data_container)
        assert generated_schedule.station_data is not None

        # check if reading a non valid station.csv throws warnings
        args.station_data_path = file_root / "not_existent_file"
        with pytest.raises(FileNotFoundError):
            data_container = DataContainer().fill_with_args(args)

        args.station_data_path = file_root / "not_numeric_stations.csv"
        with pytest.raises(ValueError):
            data_container = DataContainer().fill_with_args(args)

    def test_basic_run(self):
        """ Check if running a basic example works and if a scenario object is returned
        """
        sched, scen, args = self.basic_run()
        assert type(scen) is scenario.Scenario

    def test_assign_vehicles_fixed_recharge(self):
        """ Test if assigning vehicles works as intended using the fixed_recharge strategy
        """

        sys.argv = ["foo", "--config", str(example_root / "configs/basic.cfg")]
        args = util.get_args()
        args.min_recharge_deps_oppb = 1
        args.min_recharge_deps_depb = 1
        args.schedule_path = file_root / "trips_assign_vehicles_extended.csv"
        data_container = DataContainer().fill_with_args(args)

        generated_schedule, args = pre_simulation(args, data_container)

        all_rotations = [r for r in generated_schedule.rotations]
        args.assign_strategy = "fixed_recharge"
        generated_schedule.assign_vehicles(args)
        gen_rotations = generated_schedule.rotations
        vehicle_ids = {rot.vehicle_id for key, rot in gen_rotations.items()}
        assert len(vehicle_ids) == 6

        # only check the first day
        for r in all_rotations:
            if "_2" in r or "_3" in r:
                del generated_schedule.rotations[r]

        args.assign_strategy = "fixed_recharge"
        generated_schedule.assign_vehicles(args)
        gen_rotations = generated_schedule.rotations
        vehicle_ids = {rot.vehicle_id for key, rot in gen_rotations.items()}

        assert len(vehicle_ids) == 5

        # Assertions based on the following output  / graphic
        # day 1
        # two opp rotations which would match but min recharge does not allow same vehicle
        # assignment
        assert gen_rotations["1_1"].vehicle_id != gen_rotations["2_1"].vehicle_id
        # longer rotation which cant be serviced by the previous
        assert gen_rotations["3_1a"].vehicle_id != gen_rotations["1_1"].vehicle_id
        assert gen_rotations["3_1a"].vehicle_id != gen_rotations["2_1"].vehicle_id

        assert gen_rotations["3_1b"].vehicle_id == gen_rotations["2_1"].vehicle_id
        assert gen_rotations["3_1c"].vehicle_id == gen_rotations["1_1"].vehicle_id
        assert gen_rotations["3_1d"].vehicle_id == gen_rotations["3_1a"].vehicle_id
        # depot rotations: recharging 94% of capacity takes longer than standing time
        # due to decreasing charging power at high SoC (charging curve)
        assert gen_rotations["4_1"].vehicle_id != gen_rotations["5_1"].vehicle_id

    def test_assign_vehicles_adaptive(self):
        """ Test if assigning vehicles works as intended using the adaptive strategy
        """
        sys.argv = ["foo", "--config", str(example_root / "configs/extensive.cfg")]
        args = util.get_args()
        args.schedule_path = file_root / "trips_assign_vehicles_extended.csv"
        data_container = DataContainer().fill_with_args(args)

        generated_schedule, args = pre_simulation(args, data_container)

        args.desired_soc_deps = 1
        args.assign_strategy = None
        generated_schedule.assign_vehicles(args)
        gen_rotations = generated_schedule.rotations
        vehicle_ids = {rot.vehicle_id for key, rot in gen_rotations.items()}
        assert len(vehicle_ids) == 4

        # Assertions based on the following output  / graphic
        # https://github.com/rl-institut/SimBA/pull/177#issuecomment-2066447393
        # day 1
        # two opp rotations which match
        assert gen_rotations["1_1"].vehicle_id == gen_rotations["2_1"].vehicle_id
        # longer rotation which cant be serviced by the previous
        assert gen_rotations["3_1a"].vehicle_id != gen_rotations["1_1"].vehicle_id
        assert gen_rotations["3_1b"].vehicle_id == gen_rotations["1_1"].vehicle_id
        assert gen_rotations["3_1c"].vehicle_id == gen_rotations["1_1"].vehicle_id
        # first vehicle charged enough
        assert gen_rotations["3_1d"].vehicle_id == gen_rotations["3_1a"].vehicle_id
        # depot Rotation
        assert gen_rotations["4_1"].vehicle_id == gen_rotations["5_1"].vehicle_id
        # day 2
        # Identical rotation to 1_1 and 1_2 --> same assignments
        assert gen_rotations["1_2"].vehicle_id == gen_rotations["1_1"].vehicle_id
        assert gen_rotations["2_2"].vehicle_id == gen_rotations["1_1"].vehicle_id
        # 3_2a starts a little after 2_2 ended. But soc does not allow for the same vehicle
        assert gen_rotations["3_2a"].vehicle_id != gen_rotations["1_1"].vehicle_id
        # depot rotations which barely allow for the same vehicle with the final soc at almost 0%
        assert gen_rotations["4_2"].vehicle_id == gen_rotations["5_2"].vehicle_id
        # day 3
        # vehicle of 6_3 ends with enough soc and can also charge soc enough for 7_3a
        assert gen_rotations["6_3a"].vehicle_id == gen_rotations["7_3a"].vehicle_id
        # opportunity 6_3b ends in negative soc. The extra charge is bigger than the consumption of
        # 7_3b therefore it is used again. In this case this leads to a negative rotation 7_3b.
        # This is allowed since fixing 6_3b will also fix 7_3b.
        assert gen_rotations["6_3b"].vehicle_id == gen_rotations["7_3b"].vehicle_id

        # depot rotations are not assigned when their charged energy is above the next rotations
        # energy consumption, but only when they reach a soc which is enough or full
        assert gen_rotations["6_3c"].vehicle_id != gen_rotations["7_3c"].vehicle_id
        assert gen_rotations["6_3c"].vehicle_id == gen_rotations["8_3c"].vehicle_id

    @pytest.mark.parametrize("arrival, departure, min_charging_time, deps, expected_soc", [
        # standing time within one time step: no charge
        ("13:56", "13:59", 0, "D", 0.2),
        # standing time across one step boundary: exactly one step (5 min at 1 %/min)
        ("13:58", "14:01", 0, "D", 0.25),
        # across two step boundaries: two steps
        ("13:56", "14:06", 0, "D", 0.3),
        # standing time shorter than min_charging_time: no charge
        ("13:56", "14:05", 10, "D", 0.2),
        # non-electrified depot: no charge
        ("13:56", "14:06", 0, "not_electrified", 0.2),
    ])
    def test_soc_at_departure_time_on_grid(
            self, arrival, departure, min_charging_time, deps, expected_soc):
        """ The charge estimate uses the time steps that SpiceEV simulates

        :param arrival: effective arrival time (hh:mm)
        :type arrival: str
        :param departure: departure time (hh:mm)
        :type departure: str
        :param min_charging_time: minimum standing time to connect [min]
        :type min_charging_time: int
        :param deps: depot name
        :type deps: str
        :param expected_soc: expected soc at departure
        :type expected_soc: float
        """
        # linear charge curve: 1 % soc per minute
        charge_curves = {"SB": {"depb": {150: np.array([[t, t / 100] for t in range(101)])}}}
        stations = {"D": {"type": "deps"}}
        args = Namespace(interval=5, min_charging_time=min_charging_time,
                         cs_power_deps_depb=150, desired_soc_deps=1)
        vehicle_data = {"SB_depb_1": {
            "soc": 0.2, "arrival_time": datetime.fromisoformat(f"2022-03-07 {arrival}")}}
        # time steps start at full 5 minutes (13:00, 13:05, ...)
        simulation_start = datetime(2022, 3, 7, 13, 0)
        soc = schedule.soc_at_departure_time(
            "SB_depb_1", deps, datetime.fromisoformat(f"2022-03-07 {departure}"),
            vehicle_data, stations, charge_curves, simulation_start, args)
        assert soc == pytest.approx(expected_soc)

    @pytest.mark.parametrize("departure, buffer_time, min_charging_time, n_vehicles", [
        # 3 min standing time within one time step: enough charge if minute-exact, none on grid
        ("13:59", None, 0, 2),
        # 9 min standing time across one step boundary: one step is enough
        ("14:05", None, 0, 1),
        # buffer time (time of day) shifts the effective arrival into the departure step
        ("14:05", {"13-14": 8, "else": 0}, 0, 2),
        # standing time shorter than min_charging_time
        ("14:05", None, 10, 2),
    ])
    def test_assign_vehicles_adaptive_on_grid(
            self, tmp_path, departure, buffer_time, min_charging_time, n_vehicles):
        """ adaptive dispatch only reuses a vehicle if the charge on the time grid suffices

        :param tmp_path: pytest fixture for a temporary directory
        :param departure: departure of the second rotation (hh:mm)
        :type departure: str
        :param buffer_time: buffer time of the depot, None for no buffer time
        :type buffer_time: dict
        :param min_charging_time: minimum standing time to connect [min]
        :type min_charging_time: int
        :param n_vehicles: expected number of vehicles
        :type n_vehicles: int
        """
        args = two_depot_rotations_args(tmp_path, departure)
        args.min_charging_time = min_charging_time
        data_container = DataContainer().fill_with_args(args)
        sched, args = pre_simulation(args, data_container)
        if buffer_time is not None:
            sched.stations["Station-0"]["buffer_time"] = buffer_time
        sched.assign_vehicles(args)

        vehicle_ids = {rot.vehicle_id for rot in sched.rotations.values()}
        assert len(vehicle_ids) == n_vehicles

    @pytest.mark.parametrize("departure, min_end_soc_adaptive, electrified, n_vehicles", [
        # one charging step: reused vehicle ends between 2 % and 3 %
        ("14:05", 0.0, True, 1),
        ("14:05", 0.02, True, 1),
        ("14:05", 0.03, True, 2),
        # new vehicle is used even though it ends below reserve itself (49 %)
        ("14:05", 0.5, True, 2),
        # vehicle fully charged: reused, even though it ends below reserve
        ("18:00", 0.5, True, 1),
        # non-electrified departure station: reused, even though it ends below reserve
        ("14:05", 0.5, False, 1),
    ])
    def test_assign_vehicles_adaptive_reserve(
            self, tmp_path, departure, min_end_soc_adaptive, electrified, n_vehicles):
        """ adaptive dispatch only reuses a standing vehicle if it ends above the reserve

        :param tmp_path: pytest fixture for a temporary directory
        :param departure: departure of the second rotation (hh:mm)
        :type departure: str
        :param min_end_soc_adaptive: soc reserve
        :type min_end_soc_adaptive: float
        :param electrified: whether the departure station of the rotations is electrified
        :type electrified: bool
        :param n_vehicles: expected number of vehicles
        :type n_vehicles: int
        """
        args = two_depot_rotations_args(tmp_path, departure)
        args.min_end_soc_adaptive = min_end_soc_adaptive
        data_container = DataContainer().fill_with_args(args)
        sched, args = pre_simulation(args, data_container)
        if not electrified:
            del sched.stations["Station-0"]
        sched.assign_vehicles(args)

        vehicle_ids = {rot.vehicle_id for rot in sched.rotations.values()}
        assert len(vehicle_ids) == n_vehicles

    @pytest.mark.parametrize("trips", ["example", "short_standing_time"])
    def test_adaptive_no_negative_depot_rotation_from_predecessor(self, tmp_path, trips):
        """ With adaptive dispatch, no depot rotation goes negative because of its predecessor

        :param tmp_path: pytest fixture for a temporary directory
        :param trips: example schedule or two depot rotations with 3 min standing time
        :type trips: str
        """
        args = two_depot_rotations_args(tmp_path, "13:59")
        if trips == "example":
            args.schedule_path = example_root / "trips/trips_example.csv"
        args.strategy_deps = "greedy"
        data_container = DataContainer().fill_with_args(args)
        sched, args = pre_simulation(args, data_container)
        scen = sched.run(args)
        generate_soc_timeseries(scen)

        # negative depot rotations whose vehicle did not start fully charged
        caused_by_predecessor = []
        for rot_id in sched.get_negative_rotations(scen):
            rot = sched.rotations[rot_id]
            soc_ts, start_idx, _ = optimizer_util.get_rotation_soc(rot_id, sched, scen)
            if rot.charging_type == "depb" and soc_ts[start_idx] < args.desired_soc_deps - 1e-6:
                caused_by_predecessor.append(rot_id)
        assert caused_by_predecessor == []

    @pytest.mark.parametrize("assign_strategy", ["adaptive", "fixed_recharge"])
    def test_simulation_start_frozen_at_dispatch(self, assign_strategy):
        """ Dropping rotations after dispatch keeps the scenario start, re-dispatch recomputes it

        :param assign_strategy: vehicle assignment strategy to test
        :type assign_strategy: str
        """
        sys.argv = ["foo", "--config", str(example_root / "configs/basic.cfg")]
        args = util.get_args()
        args.assign_strategy = assign_strategy
        data_container = DataContainer().fill_with_args(args)
        sched, args = pre_simulation(args, data_container)
        signal_time_dif = timedelta(minutes=args.signal_time_dif)

        rotations_by_departure = sorted(sched.rotations.values(), key=lambda r: r.departure_time)
        first_rot, second_rot = rotations_by_departure[:2]
        assert first_rot.departure_time < second_rot.departure_time
        start = first_rot.departure_time - signal_time_dif
        assert sched.generate_scenario(args).start_time == start

        # drop earliest rotation without re-dispatch (as in remove_negative): start is kept
        del sched.rotations[first_rot.id]
        assert sched.generate_scenario(args).start_time == start

        # re-dispatch recomputes the start from the remaining rotations
        sched.assign_vehicles(args)
        start = second_rot.departure_time - signal_time_dif
        assert sched.generate_scenario(args).start_time == start

    @pytest.mark.parametrize("unfreeze", ["custom_assignment", "old_pickle"])
    def test_simulation_start_not_frozen(self, unfreeze):
        """ Custom assignment and old pickles compute the start from the current rotations

        :param unfreeze: how the schedule ends up without a frozen start
        :type unfreeze: str
        """
        sys.argv = ["foo", "--config", str(example_root / "configs/basic.cfg")]
        args = util.get_args()
        data_container = DataContainer().fill_with_args(args)
        sched, args = pre_simulation(args, data_container)

        if unfreeze == "custom_assignment":
            sched.assign_vehicles_custom([
                {"rot": rot.id, "v_id": rot.vehicle_id, "soc": 1}
                for rot in sched.rotations.values()])
        else:
            # schedules pickled by older versions lack the attribute
            del sched.simulation_start

        rotations_by_departure = sorted(sched.rotations.values(), key=lambda r: r.departure_time)
        del sched.rotations[rotations_by_departure[0].id]
        expected = rotations_by_departure[1].departure_time - timedelta(
            minutes=args.signal_time_dif)
        assert sched.generate_scenario(args).start_time == expected

    @pytest.mark.parametrize("assign_strategy", ["adaptive", "fixed_recharge"])
    def test_assign_vehicles_type_name_is_suffix(self, assign_strategy):
        """ Vehicles must only be reused for rotations of exactly the same vehicle type,
        even if one type name ends with another (e.g. "5" and "15").

        :param assign_strategy: vehicle assignment strategy to test
        :type assign_strategy: str
        """
        sys.argv = ["foo", "--config", str(example_root / "configs/basic.cfg")]
        args = util.get_args()
        args.schedule_path = file_root / "trips_assign_vehicles_extended.csv"
        args.assign_strategy = assign_strategy
        data_container = DataContainer().fill_with_args(args)
        schedule, args = pre_simulation(args, data_container)

        # two depot rotations that share a vehicle if their types are identical
        schedule.rotations = {r: schedule.rotations[r] for r in ["4_1", "5_1"]}
        schedule.vehicle_types["15"] = schedule.vehicle_types["AB"]
        schedule.vehicle_types["5"] = schedule.vehicle_types["AB"]
        schedule.rotations["4_1"].vehicle_type = "15"
        schedule.rotations["5_1"].vehicle_type = "5"

        schedule.assign_vehicles(args)
        assert schedule.rotations["4_1"].vehicle_id == "15_depb_1"
        assert schedule.rotations["5_1"].vehicle_id == "5_depb_1"

    def test_calculate_consumption(self, default_schedule_arguments):
        """ Test if calling the consumption calculation works
        :param default_schedule_arguments: basic arguments the schedule needs for creation
        """
        sys.argv = ["foo", "--config", str(example_root / "configs/minimal.cfg")]
        args = util.get_args()
        args.schedule_path = file_root / "trips_assign_vehicles.csv"
        data_container = DataContainer().fill_with_args(args)

        generated_schedule, args = pre_simulation(args, data_container)

        # set mileage to a constant
        mileage = 10
        for v_typ in generated_schedule.vehicle_types.values():
            for charge_typ in v_typ.values():
                charge_typ['mileage'] = mileage
        calc_consumption = generated_schedule.calculate_consumption()
        # set mileage to half of the previous constant
        for v_typ in generated_schedule.vehicle_types.values():
            for charge_typ in v_typ.values():
                charge_typ['mileage'] = mileage / 2
        assert calc_consumption == generated_schedule.calculate_consumption() * 2

    def test_get_common_stations(self, default_schedule_arguments):
        """Test if getting common_stations works. Rotation 1 is on the first day, rotation 2 and 3
        on the second day. rotation 1 should not share any stations with other rotations and
        2 and 3 are almost simultaneous.

        :param default_schedule_arguments: basic arguments the schedule needs for creation
        """
        sys.argv = ["foo", "--config", str(example_root / "configs/minimal.cfg")]
        args = util.get_args()
        args.schedule_path = file_root / "trips_assign_vehicles.csv"
        data_container = DataContainer().fill_with_args(args)
        generated_schedule, args = pre_simulation(args, data_container)

        common_stations = generated_schedule.get_common_stations(only_opps=False)
        assert len(common_stations["1"]) == 0
        assert len(common_stations["2"]) == 1
        assert len(common_stations["3"]) == 1
        assert '3' in (common_stations["2"])
        assert '2' in (common_stations["3"])

    def test_get_negative_rotations(self):
        """Check if rotation '11' with negative SOCs is found """
        # make use of the test_run() which has to return schedule and scenario object
        sched, scen, args = self.basic_run()
        for rot in sched.rotations.values():
            for t in rot.trips:
                t.distance = 0.01
        sched.rotations["1"].trips[-1].distance = 99_999
        sched.calculate_consumption()
        scen = sched.run(args)
        neg_rots = sched.get_negative_rotations(scen)
        assert ['1'] == neg_rots

    def test_rotation_filter(self, tmp_path):
        sys.argv = ["foo", "--config", str(example_root / "configs/minimal.cfg")]
        args = util.get_args()
        args.schedule_path = file_root / "trips_assign_vehicles.csv"
        data_container = DataContainer().fill_with_args(args)

        s, args = pre_simulation(args, data_container)

        args = Namespace(**{
            "rotation_filter_variable": None,
            "rotation_filter_path": None,
        })
        # add dummy rotations
        s.rotations = {
            str(i): rotation.Rotation(id=str(i), vehicle_type="", schedule=None)
            for i in range(6)
        }
        s.original_rotations = deepcopy(s.rotations)
        # filtering disabled
        args.rotation_filter_variable = None
        s.rotation_filter(args)
        assert s.rotations.keys() == s.original_rotations.keys()

        # filtering not disabled, but neither file nor list given -> warning
        args.rotation_filter_variable = "include"
        args.rotation_filter_path = None
        with pytest.warns(UserWarning):
            s.rotation_filter(args)
        assert s.rotations.keys() == s.original_rotations.keys()

        # filter file not found -> warning
        args.rotation_filter_path = tmp_path / "filter.txt"
        with pytest.warns(UserWarning):
            s.rotation_filter(args)
        assert s.rotations.keys() == s.original_rotations.keys()

        # filter (include) from JSON file
        args.rotation_filter_path.write_text("3 \n 4\n16")
        s.rotation_filter(args)
        assert sorted(s.rotations.keys()) == ['3', '4']

        # filter (exclude) from given list
        args.rotation_filter_variable = "exclude"
        args.rotation_filter_path = None
        s.rotations = deepcopy(s.original_rotations)
        s.rotation_filter(args, rf_list=['3', '4'])
        assert sorted(s.rotations.keys()) == ['0', '1', '2', '5']

        # filter (include) from integer list
        s.rotations = deepcopy(s.original_rotations)
        args.rotation_filter_variable = "include"
        s.rotation_filter(args, rf_list=[3, 4])
        assert sorted(s.rotations.keys()) == ['3', '4']

        # filter nothing
        s.rotations = deepcopy(s.original_rotations)
        args.rotation_filter_path = tmp_path / "filter.txt"
        args.rotation_filter_path.write_text('')
        args.rotation_filter_variable = "exclude"
        s.rotation_filter(args, rf_list=[])
        assert s.rotations.keys() == s.original_rotations.keys()

        # filter all (is this intended?)
        args.rotation_filter_variable = "include"
        s.rotation_filter(args, rf_list=[])
        assert not s.rotations

    def test_scenario_with_feed_in(self):
        """ Check if running a example with an extended electrified stations file
         with feed in, external load and battery works and if a scenario object is returned
        """
        sys.argv = ["foo", "--config", str(example_root / "configs/basic.cfg")]
        args = util.get_args()
        data_container = DataContainer().fill_with_args(args)
        generated_schedule, args = pre_simulation(args, data_container)

        scen = generated_schedule.generate_scenario(args)
        assert "Station-0" in scen.components.photovoltaics
        assert "Station-3" in scen.components.photovoltaics
        assert "Station-0 storage" in scen.components.batteries
        assert scen.components.batteries["Station-0 storage"].capacity == 300
        assert scen.components.batteries["Station-0 storage"].efficiency == 0.95
        assert scen.components.batteries["Station-0 storage"].min_charging_power == 0

        scen = generated_schedule.run(args)
        assert type(scen) is scenario.Scenario

        # Change a station
        station = data_container.stations_data["Station-0"]
        station["energy_feed_in"]["csv_file"] = file_root / "notafile"
        station["external_load"]["csv_file"] = file_root / "notafile"

        generated_schedule, args = pre_simulation(args, data_container)

        # check that 2 user warnings are put out for missing files and an error is thrown
        with pytest.warns(Warning) as record:
            try:
                scen = generated_schedule.generate_scenario(args)
            except FileNotFoundError:
                user_warning_count = sum([1 for warning in record.list
                                          if warning.category == UserWarning])
                assert user_warning_count == 2
            else:
                assert 0, "No error despite wrong file paths"

    def test_schedule_from_datacontainer(self):
        generated_schedule, _ = generate_basic_schedule()
        assert len(generated_schedule.rotations) == 8
        assert type(generated_schedule) is schedule.Schedule

    def test_consistency(self):
        sched, _ = generate_basic_schedule()
        # check if no error is thrown in the basic case
        assert len(schedule.Schedule.check_consistency(sched)) == 0

        error = "Trip time is negative"
        sched, _ = generate_basic_schedule()
        faulty_rot = list(sched.rotations.values())[0]
        faulty_trip = faulty_rot.trips[0]
        # create error through moving trip arrival 1 day before departure
        faulty_trip.arrival_time = faulty_trip.departure_time - timedelta(days=1)
        assert schedule.Schedule.check_consistency(sched)["1"] == error

        error = "Break time is negative"
        sched, _ = generate_basic_schedule()
        faulty_rot = list(sched.rotations.values())[0]
        faulty_trip = faulty_rot.trips[1]
        # create error through moving trip departure before last arrival
        faulty_trip.departure_time = faulty_rot.trips[0].arrival_time-timedelta(minutes=1)
        assert schedule.Schedule.check_consistency(sched)["1"] == error

        error = "Trips are not sequential"
        sched, _ = generate_basic_schedule()
        faulty_rot = list(sched.rotations.values())[0]
        faulty_rot.trips[1].arrival_name = "foo"
        faulty_rot.trips[0].departure_name = "bar"
        assert schedule.Schedule.check_consistency(sched)["1"] == error

        error = "Start and end of rotation differ"
        sched, _ = generate_basic_schedule()
        faulty_rot = list(sched.rotations.values())[0]
        departure_trip = list(faulty_rot.trips)[0]
        departure_trip.departure_name = "foo"
        faulty_rot.trips[-1].arrival_name = "bar"
        assert schedule.Schedule.check_consistency(sched)["1"] == error

        error = "Rotation data differs from trips data"

        # check arrival data in rotation
        sched, _ = generate_basic_schedule()
        faulty_rot = list(sched.rotations.values())[0]
        faulty_rot.trips[-1].arrival_name = "foo"
        faulty_rot.trips[0].departure_name = "foo"
        faulty_rot.arrival_name = "bar"
        assert schedule.Schedule.check_consistency(sched)["1"] == error

        sched, _ = generate_basic_schedule()
        faulty_rot = list(sched.rotations.values())[0]
        arrival_trip = faulty_rot.trips[-1]
        faulty_rot.arrival_time = arrival_trip.arrival_time - timedelta(minutes=1)
        assert schedule.Schedule.check_consistency(sched)["1"] == error

        # check departure data in rotation
        sched, _ = generate_basic_schedule()
        faulty_rot = list(sched.rotations.values())[0]
        faulty_rot.trips[-1].arrival_name = "foo"
        faulty_rot.trips[0].departure_name = "foo"
        faulty_rot.departure_name = "bar"
        assert schedule.Schedule.check_consistency(sched)["1"] == error

        sched, _ = generate_basic_schedule()
        faulty_rot = list(sched.rotations.values())[0]
        departure_trip = faulty_rot.trips[0]
        faulty_rot.departure_time = departure_trip.departure_time - timedelta(minutes=1)
        assert schedule.Schedule.check_consistency(sched)["1"] == error

    def test_peak_load_window(self):
        # generate events to lower GC max power during peak load windows
        # setup basic schedule (reuse during test)
        generated_schedule, args = generate_basic_schedule()
        generated_schedule.init_soc_dispatcher(args)
        # needed for timeseries, but default is false
        args.cost_calculation = True
        for station in generated_schedule.stations.values():
            station["gc_power"] = 1000
            station.pop("peak_load_window_power", None)

        def count_max_power_events(scenario):
            # count how many grid operator events (re)set GC max_power
            return sum([e.max_power is not None for e in scenario.events.grid_operator_signals])

        # no time windows
        args.time_windows = None
        scenario = generated_schedule.generate_scenario(args)
        assert count_max_power_events(scenario) == 0

        # wrong time windows file
        args.time_windows = "does-not-exist"
        with pytest.warns(UserWarning):
            generated_schedule.generate_scenario(args)  # warning, no events

        # example time windows, but no corresponding grid operators
        args.time_windows = example_root / "time_windows.json"
        for station in generated_schedule.stations.values():
            station["grid_operator"] = "wrong-operator"
        with pytest.warns(UserWarning):
            scenario = generated_schedule.generate_scenario(args)
        # reset grid operator
        for station in generated_schedule.stations.values():
            station["grid_operator"] = "default_grid_operator"
        assert count_max_power_events(scenario) == 0

        # reduced power too high
        args.peak_load_window_power_deps = 10000
        args.peak_load_window_power_opps = 10000
        with pytest.warns(UserWarning):
            scenario = generated_schedule.generate_scenario(args)
        assert count_max_power_events(scenario) == 0

        # test reduced power events
        args.peak_load_window_power_deps = 10
        args.peak_load_window_power_opps = 10
        scenario = generated_schedule.generate_scenario(args)
        assert count_max_power_events(scenario) == 8

        # test that max_power is actually reduced during simulation
        args.time_windows = None
        basic_run = generated_schedule.run(args)
        args.time_windows = example_root / "time_windows.json"
        args.peak_load_window_power_deps = 75
        args.peak_load_window_power_opps = 75
        reduced_run = generated_schedule.run(args)

        window_start = datetime(year=2022, month=3, day=8, hour=3, minute=0)
        window_end = datetime(year=2022, month=3, day=8, hour=4, minute=55)
        start_index = (window_start - scenario.start_time) // scenario.interval
        end_index = (window_end - scenario.start_time) // scenario.interval
        idx_slice = slice(start_index, end_index, 1)
        timeseries_no_reduction = getattr(basic_run, "Station-0_timeseries")
        sum_grid_power_no_red = -sum(timeseries_no_reduction["grid supply [kW]"][idx_slice])
        timeseries_with_reduction = getattr(reduced_run, "Station-0_timeseries")
        sum_grid_power_with_red = -sum(timeseries_with_reduction["grid supply [kW]"][idx_slice])
        assert sum_grid_power_no_red > sum_grid_power_with_red

    def test_get_price_list_from_csv(self, tmp_path, caplog):
        # wrong file given
        assert len(schedule.get_price_list_from_csv({'csv_file': 'does-not-exist'})) == 0

        # generate tmp csv file
        with open(tmp_path / 'price.csv', 'w') as f:
            f.write('\n'.join([
                'date,price',
                '2022-03-07 00:00:00, 1',
                '2022-03-07 01:00:00, 2',
                '2022-03-07 02:00:00, 3']))

        # just file given: warning, last column read as procurement
        caplog.clear()
        prices = schedule.get_price_list_from_csv({'csv_file': tmp_path / 'price.csv'})
        assert len(prices) == 3
        assert prices[0] == ['2022-03-07 00:00:00', (1.0, None, None)]
        assert any("last column read as procurement" in r.message for r in caplog.records)

        # change column
        with pytest.raises(KeyError):
            schedule.get_price_list_from_csv({
                'csv_file': tmp_path / 'price.csv',
                'column': 'does-not-exist'
            })
        assert len(schedule.get_price_list_from_csv({
            'csv_file': tmp_path / 'price.csv',
            'column': 'price'
        })) == 3

        # change factor
        prices = schedule.get_price_list_from_csv({
            'csv_file': tmp_path / 'price.csv',
            'factor': 1.5
        })
        assert prices[0][1] == (1.5, None, None)

    def test_get_price_list_from_csv_virtual_only(self, tmp_path, caplog):
        with open(tmp_path / 'price.csv', 'w') as f:
            f.write('date,virtual,other\n2022-03-07 00:00:00,4,9\n2022-03-07 01:00:00,-2,9\n')
        caplog.clear()
        prices = schedule.get_price_list_from_csv({
            'csv_file': tmp_path / 'price.csv', 'virtual_column': 'virtual'})
        assert [p[1] for p in prices] == [(None, None, 4.0), (None, None, -2.0)]
        # neither the "last column" fallback nor the "only one of" warning
        assert not any("last column" in r.message or "only one of" in r.message
                       for r in caplog.records)

    def test_generate_event_list_from_prices(self):
        prices = [
            ['2022-03-07 00:00:00', (1,)],
            ['2022-03-07 01:00:00', (2,)],
            ['2022-03-07 02:00:00', (3,)]]
        start = datetime.fromisoformat('2022-03-07')
        stop = datetime.fromisoformat('2022-03-08')

        # no prices: no events
        assert len(schedule.generate_event_list_from_prices([], 'GC', start, stop)) == 0

        # basic functionality: all events
        events = schedule.generate_event_list_from_prices(deepcopy(prices), 'GC', start, stop)
        assert len(events) == 3

        # change list start time
        # in-between: all events, different time
        events = schedule.generate_event_list_from_prices(
            deepcopy(prices), 'GC', start, stop,
            start_events='2022-03-07 01:30:00',
            price_interval_s=60
        )
        assert len(events) == 3
        assert events[-1]["start_time"] == '2022-03-07T01:32:00'

        # before: only last event
        events = schedule.generate_event_list_from_prices(
            deepcopy(prices), 'GC', start, stop,
            start_events='1970-01-01',
            price_interval_s=3600
        )
        assert len(events) == 1 and events[0]["cost"]["value"] == 3
        # change start date after price list: only last event
        start = datetime.fromisoformat('2022-03-07 12:00:00')
        events = schedule.generate_event_list_from_prices(deepcopy(prices), 'GC', start, stop)
        assert len(events) == 1 and events[0]["cost"]["value"] == 3

        # after: no events
        events = schedule.generate_event_list_from_prices(
            deepcopy(prices), 'GC', start, stop,
            start_events='3000-01-01',
            price_interval_s=3600
        )
        assert len(events) == 0

    def test_rotation_consumption_calc(self):
        s, args = generate_basic_schedule()
        rot_iter = iter(s.rotations.values())
        r = next(rot_iter)
        r.trips = []
        assert s.calculate_rotation_consumption(r) == 0

        some_rot = next(rot_iter)
        first_trip = some_rot.trips[0]
        first_trip.rotation = r
        r.add_trip(first_trip)
        r.trips[0].consumption = None
        s.calculate_rotation_consumption(r)
        assert r.trips[0].consumption is not None
        second_trip = some_rot.trips[1]
        second_trip.rotation = r
        r.add_trip(second_trip)
        for trip in r.trips:
            trip.consumption = None
        s.calculate_rotation_consumption(r)
        for trip in r.trips:
            assert trip.consumption is not None

    def test_oemof_objective_rates(self, monkeypatch):
        options = record_strategy_options(monkeypatch)
        sched, scen, args = self.basic_run()
        rates = options[-1]["oemof_objective_rates"]
        # €/kW·a from example cost params: capex_gc_per_kW / lifetime_gc
        # + capex_transformer_per_kW · (1 / lifetime_transformer + c_maint_transformer_per_year)
        grid_connection = {"MV": 158.3 / 50, "LV": 24.14 / 50}
        assert set(rates) == set(scen.components.grid_connectors)
        for gc_id, gc in scen.components.grid_connectors.items():
            assert rates[gc_id]["grid_connection"] == pytest.approx(
                grid_connection[gc.voltage_level])
            # €/kWh·a: capex_per_kWh · (1 / lifetime_stat_storage + c_maint_stat_storage_per_year)
            assert rates[gc_id]["stationary_storage_sizing"] == pytest.approx(0.07)
        # passed to the strategy only, not saved with the config
        assert "oemof_objective_rates" not in vars(args)

    def test_oemof_price_components(self, monkeypatch, tmp_path):
        options = record_strategy_options(monkeypatch)
        sched, scen, args = self.basic_run()
        components = options[-1]["oemof_price_components"]
        # Station-0: procurement, commodity and virtual columns; Station-3: procurement column;
        # other stations: no price CSV (random prices)
        expected = {"Station-0": ["procurement", "commodity"], "Station-3": ["procurement"]}
        assert set(components) == set(scen.components.grid_connectors)
        for gc_id, gc_components in components.items():
            assert gc_components == expected.get(gc_id)
        # procurement only, commodity only
        with open(tmp_path / "prices.csv", "w") as f:
            f.write("time,procurement,commodity\n2022-03-07 00:00:00,0.1,0.05\n")
        sched.stations["Station-0"]["price_csv"] = {
            "csv_file": tmp_path / "prices.csv", "procurement_column": "procurement"}
        sched.stations["Station-3"]["price_csv"] = {
            "csv_file": tmp_path / "prices.csv", "commodity_column": "commodity"}
        sched.run(args)
        components = options[-1]["oemof_price_components"]
        assert components["Station-0"] == ["procurement"]
        assert components["Station-3"] == ["commodity"]
        # virtual only: no components, but plotted (not None); price signal is the virtual column
        with open(tmp_path / "virtual.csv", "w") as f:
            f.write("virtual,other\n7,99\n")
        sched.stations["Station-0"]["price_csv"] = {
            "csv_file": tmp_path / "virtual.csv", "virtual_column": "virtual",
            # one price step covering the whole simulation
            "start_time": scen.start_time.isoformat(), "step_duration_s": 10 ** 7}
        scen = sched.run(args)
        assert options[-1]["oemof_price_components"]["Station-0"] == []
        assert set(scen.prices["Station-0"]) == {7}
        # price CSV not found
        sched.stations["Station-3"]["price_csv"] = {"csv_file": tmp_path / "missing.csv"}
        sched.run(args)
        assert options[-1]["oemof_price_components"]["Station-3"] is None
        # passed to the strategy only, not saved with the config
        assert "oemof_price_components" not in vars(args)

    def test_oemof_objective_rates_missing_cost_params(self, monkeypatch, caplog):
        sched, scen, args = self.basic_run()
        gc_operator, gc_voltage = sorted(scen.components.grid_connectors)
        cost_params = sched.data_container.cost_parameters_data
        del cost_params["stationary_storage"]
        # one station with unknown grid operator, one with voltage level missing in gc
        sched.stations[gc_operator]["grid_operator"] = "unknown_operator"
        sched.stations[gc_voltage]["voltage_level"] = "LV"
        del cost_params["default_grid_operator"]["gc"]["LV"]
        options = record_strategy_options(monkeypatch)
        with caplog.at_level(logging.INFO):
            sched.run(args)
        rates = options[-1]["oemof_objective_rates"]
        # rates left out
        for gc_id in [gc_operator, gc_voltage]:
            assert rates.get(gc_id, dict()) == dict()
        # strategy is not oemof_solph: not logged
        assert args.strategy_deps != "oemof_solph"
        assert not any("rates left out" in r.getMessage() for r in caplog.records)

    def test_given_consumption(self):
        """ Consumption given per trip in the input is used instead of the calculation """
        def build_schedule(given):
            # given: {trip index of rotation 1: (consumption_driving, consumption_idle)}
            sys.argv = ["foo", "--config", str(example_root / "configs/basic.cfg")]
            args = util.get_args()
            args.preferred_charging_type = "oppb"
            vars(args).update(MANDATORY_ARGS)
            data_container = DataContainer().fill_with_args(args)
            for v_type in data_container.vehicle_types_data.values():
                for v_info in v_type.values():
                    v_info["idle_consumption"] = 2
            rot_trips = [t for t in data_container.trip_data if t["rotation_id"] == "1"]
            rot_trips = sorted(rot_trips, key=lambda t: t["arrival_time"])
            for i, (driving, idle) in given.items():
                rot_trips[i]["consumption_driving"] = driving
                rot_trips[i]["consumption_idle"] = idle
            sched, _ = pre_simulation(args, data_container)
            return sched.rotations["1"]

        ref = build_schedule({})
        ref_trips = ref.trips
        assert ref_trips[1].consumption_idle > 0
        rot = build_schedule({1: (7.5, None), 2: (None, 0.25), 3: (4, 1), -1: (3, 9)})
        trips = rot.trips
        capacity = rot.schedule.vehicle_types[rot.vehicle_type][rot.charging_type]["capacity"]
        # driving given, idle calculated from vehicle type
        assert trips[1].consumption_driving == 7.5
        assert trips[1].consumption_idle == pytest.approx(ref_trips[1].consumption_idle)
        # idle given, driving calculated
        assert trips[2].consumption_driving == pytest.approx(ref_trips[2].consumption_driving)
        assert trips[2].consumption_idle == 0.25
        # both given
        assert trips[3].consumption == 5
        assert trips[3].delta_soc == pytest.approx(-5 / capacity)
        # idle given for last trip of rotation: ignored
        assert trips[-1].consumption_driving == 3
        assert trips[-1].consumption_idle == 0
        assert trips[-1].consumption == 3
        # other trips unchanged
        assert trips[4].consumption == pytest.approx(ref_trips[4].consumption)

        # switch charging type: given consumption kept, delta_soc scales with new capacity
        new_ct = "depb" if rot.charging_type == "oppb" else "oppb"
        rot.set_charging_type(new_ct)
        new_capacity = rot.schedule.vehicle_types[rot.vehicle_type][new_ct]["capacity"]
        assert new_capacity != capacity
        assert rot.trips[1].consumption_driving == 7.5
        assert rot.trips[2].consumption_idle == 0.25
        assert rot.trips[3].consumption == 5
        assert rot.trips[3].delta_soc == pytest.approx(-5 / new_capacity)
