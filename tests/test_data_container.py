from argparse import Namespace
import logging
import sys
import warnings

import pytest

import simba.data_container
from simba import util
from tests.conftest import example_root


class TestDataContainer:
    def test_get_values_from_nested_key(self):
        nested_dict = {"foo": {"bar": "baz1"}, "bob": {"bar": "baz2"}}
        gen = simba.data_container.get_values_from_nested_key("bar", nested_dict)
        assert next(gen) == "baz1"
        assert next(gen) == "baz2"

    def test_data_container(self):
        data_container = simba.data_container.DataContainer()
        sys.argv = ["foo", "--config", str(example_root / "configs/minimal.cfg")]
        args = util.get_args()
        data_container.fill_with_args(args)

    def test_resolve_csv_files(self, tmp_path):
        stations = {"Station-1": {
            "fixed_load": {"load_1": {"csv_file": "loads/load.csv"}},
            "price_csv": {"csv_file": str(tmp_path / "prices.csv")},
            "other": [{"csv_file": "pv.csv"}],
        }}
        simba.util.resolve_csv_files(stations, tmp_path)
        station = stations["Station-1"]
        assert station["fixed_load"]["load_1"]["csv_file"] == str(tmp_path / "loads/load.csv")
        assert station["price_csv"]["csv_file"] == str(tmp_path / "prices.csv")
        assert station["other"][0]["csv_file"] == str(tmp_path / "pv.csv")
        # no data_dir: unchanged
        stations = {"Station-1": {"price_csv": {"csv_file": "prices.csv"}}}
        simba.util.resolve_csv_files(stations, None)
        assert stations["Station-1"]["price_csv"]["csv_file"] == "prices.csv"

    def test_add_trip_data_from_csv_given_consumption(self, tmp_path, caplog):
        header = ("rotation_id,departure_name,departure_time,arrival_name,arrival_time,"
                  "distance,vehicle_type,consumption_driving,consumption_idle")
        rows = [
            "1,A,2022-03-07 21:31:00,B,2022-03-07 22:04:00,1000,AB,,",
            "1,B,2022-03-07 22:10:00,A,2022-03-07 22:30:00,1000,AB,  , ",
            "1,A,2022-03-07 22:40:00,B,2022-03-07 23:00:00,1000,AB,12.5,0.8",
            "1,B,2022-03-07 23:10:00,A,2022-03-07 23:30:00,1000,AB,-3,0",
        ]
        trips_path = tmp_path / "trips.csv"
        trips_path.write_text("\n".join([header] + rows), encoding="utf-8")
        data_container = simba.data_container.DataContainer()
        data_container.args = Namespace()
        data_container.add_trip_data_from_csv(trips_path)
        trips = data_container.trip_data
        # empty or whitespace-only: calculated later
        assert trips[0]["consumption_driving"] is None and trips[0]["consumption_idle"] is None
        assert trips[1]["consumption_driving"] is None and trips[1]["consumption_idle"] is None
        assert trips[2]["consumption_driving"] == 12.5 and trips[2]["consumption_idle"] == 0.8
        # negative driving consumption is allowed (recuperation)
        assert trips[3]["consumption_driving"] == -3

        # invalid values raise an error
        invalid = [("abc", ""), ("nan", ""), ("inf", ""), ("", "-0.5"), ("", "abc")]
        for driving, idle in invalid:
            row = f"1,A,2022-03-07 21:31:00,B,2022-03-07 22:04:00,1000,AB,{driving},{idle}"
            trips_path.write_text("\n".join([header, row]), encoding="utf-8")
            with pytest.raises(ValueError):
                data_container.add_trip_data_from_csv(trips_path)

        # column "consumption" is ignored with a warning
        header_old = ("rotation_id,departure_name,departure_time,arrival_name,arrival_time,"
                      "distance,vehicle_type,consumption")
        row = "1,A,2022-03-07 21:31:00,B,2022-03-07 22:04:00,1000,AB,5"
        trips_path.write_text("\n".join([header_old, row, row]), encoding="utf-8")
        caplog.clear()
        with caplog.at_level(logging.WARNING):
            data_container.add_trip_data_from_csv(trips_path)
        warnings = [r for r in caplog.records if "consumption" in r.getMessage()]
        assert len(warnings) == 1
        assert data_container.trip_data[0]["consumption_driving"] is None

    def test_add_vehicle_types_requires_mileage(self):
        def get_vehicle_types(depb_mileage):
            # fresh dict each time: add_vehicle_types converts curves in place
            depb = {"capacity": 250, "charging_curve": [[0, 150], [1, 150]]}
            if depb_mileage != "missing":
                depb["mileage"] = depb_mileage
            return {"AB": {
                "oppb": {"capacity": 150, "mileage": 1.2, "charging_curve": [[0, 150], [1, 150]]},
                "depb": depb}}

        data_container = simba.data_container.DataContainer()
        data_container.add_vehicle_types(get_vehicle_types("consumption.csv"))
        assert data_container.vehicle_types_data["AB"]["oppb"]["mileage"] == 1.2
        assert data_container.vehicle_types_data["AB"]["depb"]["mileage"] == "consumption.csv"
        # missing mileage: error names vehicle type and charging type
        for depb_mileage in ["missing", None]:
            with pytest.raises(ValueError, match="AB.*depb"):
                data_container.add_vehicle_types(get_vehicle_types(depb_mileage))

    def test_vehicle_type_curves_converted_to_c_rate(self):
        vehicle_types = {"5": {"depb": {
            "capacity": 300,
            "mileage": 1,
            "charging_curve": [[0, 150], [0.8, 150], [1, 30]],
            "discharge_curve": [[0, 60], [1, 60]]}}}
        # absolute vehicle type curves: regular input, no warning
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            data_container = simba.data_container.DataContainer()
            data_container.add_vehicle_types(vehicle_types)
        v_info = data_container.vehicle_types_data["5"]["depb"]
        assert v_info["charging_curve_c_rate"] == [[0, 0.5], [0.8, 0.5], [1, 0.1]]
        assert v_info["discharge_curve_c_rate"] == [[0, 0.2], [1, 0.2]]
        assert "charging_curve" not in v_info and "discharge_curve" not in v_info

        # C-rate given: used as is, no discharge curve
        c_rate = [[0, 0.5], [1, 0.5]]
        vehicle_types = {"5": {"oppb": {
            "capacity": 100, "mileage": 1, "charging_curve_c_rate": c_rate}}}
        data_container.add_vehicle_types(vehicle_types)
        assert data_container.vehicle_types_data["5"]["oppb"] == {
            "capacity": 100, "mileage": 1, "charging_curve_c_rate": c_rate}

        # both given: abort
        vehicle_types["5"]["oppb"]["charging_curve"] = [[0, 50], [1, 50]]
        with pytest.raises(ValueError, match="either"):
            data_container.add_vehicle_types(vehicle_types)

    def test_station_battery_curves_converted_to_c_rate(self):
        stations = {
            # no battery, unknown and 0 capacity: kept as given, no warning
            "B": {"type": "deps"},
            "C": {"battery": {"charging_curve": [[0, 50], [1, 50]]}},
            "D": {"battery": {"capacity": 0, "charging_curve": [[0, 50], [1, 50]]}},
        }
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            simba.data_container.DataContainer().add_stations(stations)
        # absolute curve: deprecated, warning shows the converted curve
        stations["A"] = {"battery": {"capacity": 100, "charging_curve": [[0, 50], [1, 50]],
                                     "discharge_curve": None}}
        match = r"battery at A.*deprecated.*\[\[0, 0\.5\], \[1, 0\.5\]\]"
        with pytest.warns(FutureWarning, match=match):
            data_container = simba.data_container.DataContainer().add_stations(stations)
        stations = data_container.stations_data
        assert stations["A"]["battery"] == {
            "capacity": 100, "charging_curve_c_rate": [[0, 0.5], [1, 0.5]]}
        assert stations["B"] == {"type": "deps"}
        assert stations["C"]["battery"] == {"charging_curve": [[0, 50], [1, 50]]}
        assert stations["D"]["battery"]["charging_curve"] == [[0, 50], [1, 50]]

        # both given: abort
        stations = {"A": {"battery": {"capacity": 100, "charging_curve": [[0, 50], [1, 50]],
                                      "charging_curve_c_rate": [[0, 0.5], [1, 0.5]]}}}
        with pytest.raises(ValueError, match="either"):
            simba.data_container.DataContainer().add_stations(stations)
