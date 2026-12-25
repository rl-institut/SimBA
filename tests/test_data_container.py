from argparse import Namespace
import logging
import sys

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
        data_container = simba.data_container.DataContainer()
        vehicle_types = {"AB": {"oppb": {"capacity": 150, "mileage": 1.2},
                                "depb": {"capacity": 250, "mileage": "consumption.csv"}}}
        data_container.add_vehicle_types(vehicle_types)
        assert data_container.vehicle_types_data == vehicle_types
        # missing mileage: error names vehicle type and charging type
        vehicle_types["AB"]["depb"].pop("mileage")
        with pytest.raises(ValueError, match="AB.*depb"):
            data_container.add_vehicle_types(vehicle_types)
        vehicle_types["AB"]["depb"]["mileage"] = None
        with pytest.raises(ValueError, match="AB.*depb"):
            data_container.add_vehicle_types(vehicle_types)
