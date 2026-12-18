"""Tests for core damage and risk calculation functionality in DamageScanner."""

import pathlib

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import shapely
from pyproj import Geod

from damagescanner import DamageScanner

# Use the same path pattern as conftest.py
data_path = pathlib.Path(__file__).parent.parent / "data"
output_folder = pathlib.Path(__file__).parent / "output"
output_folder.mkdir(exist_ok=True)

KAMPEN = data_path / "kampen"
JAMAICA = data_path / "jamaica"
HAZARDS = data_path / "hazard"


@pytest.fixture
def raster_inputs() -> dict:
    """Fixture for raster-based damage calculation inputs.

    Returns:
        A dictionary containing paths to hazard, exposure, curves, and maxdam files for raster testing
    """
    return {
        "hazard": KAMPEN / "hazard" / "1in100_inundation_map.tif",
        "exposure": KAMPEN / "exposure" / "landuse_map.tif",
        "curves": KAMPEN / "vulnerability" / "curves.csv",
        "maxdam": KAMPEN / "vulnerability" / "maxdam.csv",
    }


@pytest.fixture
def vector_inputs() -> dict:
    """Fixture for vector-based damage calculation inputs.

    Returns:
        A dictionary containing paths to hazard, exposure, curves, and maxdam files for vector testing
    """
    return {
        "hazard": KAMPEN / "hazard" / "1in100_inundation_map.tif",
        "exposure": KAMPEN / "exposure" / "landuse.gpkg",
        "curves": KAMPEN / "vulnerability" / "curves_landuse.csv",
        "maxdam": KAMPEN / "vulnerability" / "maxdam_landuse.csv",
    }


@pytest.fixture
def hazard_dict() -> dict:
    """Fixture for risk calculation with multiple return periods.

    Returns:
        A dictionary mapping return periods to hazard file paths for risk testing.
    """
    return {
        10: KAMPEN / "hazard" / "1in10_inundation_map.tif",
        50: KAMPEN / "hazard" / "1in50_inundation_map.tif",
        100: KAMPEN / "hazard" / "1in100_inundation_map.tif",
        500: KAMPEN / "hazard" / "1in500_inundation_map.tif",
        1000: KAMPEN / "hazard" / "1in1000_inundation_map.tif",
    }


@pytest.fixture
def osm_inputs() -> dict:
    """Fixture for OSM-based damage calculation inputs.

    Returns:
        A dictionary containing paths to hazard, OSM exposure, curves, and maxdam files for
    """
    osm_file = JAMAICA / "exposure" / "jamaica-latest.osm.pbf"
    if not osm_file.exists():
        pytest.skip("Jamaica OSM test data not available")

    return {
        "hazard": JAMAICA / "hazard" / "FD_1in1000.tif",
        "exposure": osm_file,
        "curves": JAMAICA / "vulnerability" / "curves_osm.csv",
        "maxdam": JAMAICA / "vulnerability" / "maxdam_osm.csv",
    }


class TestDamageScannerInit:
    """Tests for DamageScanner initialization."""

    def test_init_raster_from_path(self, raster_inputs: dict) -> None:
        """Test initialization with raster exposure data."""
        ds = DamageScanner(
            hazard_data=raster_inputs["hazard"],
            feature_data=raster_inputs["exposure"],
            curves=raster_inputs["curves"],
            maxdam=raster_inputs["maxdam"],
        )
        assert ds.assessment_type == "raster"

    def test_init_vector_from_path(self, vector_inputs: dict) -> None:
        """Test initialization with vector exposure data."""
        ds = DamageScanner(
            hazard_data=vector_inputs["hazard"],
            feature_data=vector_inputs["exposure"],
            curves=vector_inputs["curves"],
            maxdam=vector_inputs["maxdam"],
        )
        assert ds.assessment_type == "vector"

    def test_init_osm_from_path(self, osm_inputs: dict) -> None:
        """Test initialization with OSM .pbf exposure data."""
        ds = DamageScanner(
            hazard_data=osm_inputs["hazard"],
            feature_data=osm_inputs["exposure"],
            curves=osm_inputs["curves"],
            maxdam=osm_inputs["maxdam"],
        )
        assert ds.assessment_type == "vector"
        assert ds.osm


class TestRasterCalculation:
    """Tests for raster-based damage calculations."""

    def test_calculate_returns_correct_outputs(self, raster_inputs: dict) -> None:
        """Test that raster calculation returns damage df, damage map, landuse, and hazard."""
        ds = DamageScanner(
            hazard_data=raster_inputs["hazard"],
            feature_data=raster_inputs["exposure"],
            curves=raster_inputs["curves"],
            maxdam=raster_inputs["maxdam"],
        )
        result = ds.calculate()

        assert isinstance(result, tuple)
        assert len(result) == 4

        damage_df, damage_map, landuse, hazard = result
        assert isinstance(damage_df, pd.DataFrame)
        assert damage_map is not None
        assert landuse is not None
        assert hazard is not None
        assert len(damage_df) > 0

    def test_damages_are_non_negative(self, raster_inputs: dict) -> None:
        """Test that calculated damages are non-negative."""
        ds = DamageScanner(
            hazard_data=raster_inputs["hazard"],
            feature_data=raster_inputs["exposure"],
            curves=raster_inputs["curves"],
            maxdam=raster_inputs["maxdam"],
        )
        damage_df, damage_map, _, _ = ds.calculate()

        assert (damage_df["damage"] >= 0).all()
        assert (damage_map >= 0).all()


class TestVectorCalculation:
    """Tests for vector-based damage calculations."""

    def test_calculate_returns_dataframe(self, vector_inputs: dict) -> None:
        """Test that vector calculation returns a dataframe."""
        ds = DamageScanner(
            hazard_data=vector_inputs["hazard"],
            feature_data=vector_inputs["exposure"],
            curves=vector_inputs["curves"],
            maxdam=vector_inputs["maxdam"],
        )
        result = ds.calculate(object_col="landuse")

        assert isinstance(result, pd.DataFrame)

    def test_damage_column_exists(self, vector_inputs: dict) -> None:
        """Test that result contains damage column."""
        ds = DamageScanner(
            hazard_data=vector_inputs["hazard"],
            feature_data=vector_inputs["exposure"],
            curves=vector_inputs["curves"],
            maxdam=vector_inputs["maxdam"],
        )
        result = ds.calculate(object_col="landuse")
        assert isinstance(result, pd.DataFrame)

        if len(result) > 0:
            assert "damage" in result.columns


class TestRiskCalculation:
    """Tests for risk assessment across multiple return periods."""

    def test_risk_raster(self, raster_inputs: dict, hazard_dict: dict) -> None:
        """Test risk calculation with raster data."""
        ds = DamageScanner(
            hazard_data=raster_inputs["hazard"],
            feature_data=raster_inputs["exposure"],
            curves=raster_inputs["curves"],
            maxdam=raster_inputs["maxdam"],
        )
        result = ds.risk(hazard_dict)

        # Result could be None if no damages, or a DataFrame
        assert result is None or isinstance(result, pd.DataFrame)

    def test_risk_vector_columns_with_custom_object_col(
        self, vector_inputs: dict, hazard_dict: dict
    ) -> None:
        """Test that custom object col is correctly used in risk calculation."""
        ds = DamageScanner(
            hazard_data=vector_inputs["hazard"],
            feature_data=vector_inputs["exposure"],
            curves=vector_inputs["curves"],
            maxdam=vector_inputs["maxdam"],
        )

        result = ds.risk(hazard_dict, object_col="landuse")

        assert isinstance(result, pd.DataFrame)
        assert "object_type" not in result.columns
        assert "landuse" in result.columns

    @staticmethod
    def _plant_on_uniform_flood(depths: dict) -> tuple[DamageScanner, dict]:
        """A 200 x 200 m plant on uniform floods, with one depth per return period.

        Args:
            depths: Water depth in m per return period.

        Returns:
            A DamageScanner for the plant and the hazard rasters per return period.
        """
        import numpy as np
        import rioxarray  # noqa: F401
        import xarray as xr

        res, n, x0, y0 = 100.0, 50, 500_000.0, 5_600_000.0

        def flood(depth: float) -> xr.DataArray:
            return xr.DataArray(
                np.full((n, n), depth, dtype="float32"),
                coords={
                    "y": (y0 + res / 2 + np.arange(n) * res)[::-1],
                    "x": x0 + res / 2 + np.arange(n) * res,
                },
                dims=("y", "x"),
            ).rio.write_crs("EPSG:32632")

        hazards = {rp: flood(depth) for rp, depth in depths.items()}
        features = gpd.GeoDataFrame(
            {"osm_id": [1], "object_type": ["plant"]},
            geometry=[shapely.box(x0 + 1000, y0 + 1000, x0 + 1200, y0 + 1200)],
            crs="EPSG:32632",
        )
        curves = pd.DataFrame({"plant": [0, 0.2, 0.4, 0.6]}, index=[0, 1, 2, 3])
        maxdam = pd.DataFrame({"object_type": ["plant"], "damage": [1000]})
        first = next(iter(hazards.values()))
        return DamageScanner(first, features, curves, maxdam), hazards

    @pytest.mark.parametrize(
        "order", [[10, 100, 1000], [1000, 100, 10], [100, 10, 1000]]
    )
    def test_risk_does_not_depend_on_return_period_order(self, order: list) -> None:
        """The order of the hazard maps does not change the risk.

        Reversed or shuffled return periods gave a negative or too low risk.
        """
        depths = {10: 0.5, 100: 1.5, 1000: 2.5}
        ds, hazards = self._plant_on_uniform_flood(depths)
        risk = ds.risk({rp: hazards[rp] for rp in order})

        # damage 0.1, 0.3 and 0.5 x 40,000 m2 x 1000, integrated over the
        # exceedance probabilities 0.001, 0.01 and 0.1 with the trapezoid rule
        damage = [0.5 * 4e7, 0.3 * 4e7, 0.1 * 4e7]
        expected = (damage[0] + damage[1]) / 2 * 0.009 + (
            damage[1] + damage[2]
        ) / 2 * 0.09
        assert risk["risk"].iloc[0] == pytest.approx(expected)

    @pytest.mark.parametrize(
        "depths", [{100: 1.0}, {0: 1.0, 100: 2.0}, {"10": 1.0, 100: 2.0}]
    )
    def test_risk_needs_two_positive_return_periods(self, depths: dict) -> None:
        """Risk needs at least two hazard maps, with positive return periods."""
        ds, hazards = self._plant_on_uniform_flood(depths)
        with pytest.raises(ValueError, match="(?i)return period"):
            ds.risk(hazards)

    def test_kampen_damage_increases_with_return_period(
        self, vector_inputs: dict, hazard_dict: dict
    ) -> None:
        """The example flood maps give more damage for rarer events.

        The repository once held five identical copies of one map, which made
        the risk example meaningless without any test failing.
        """
        damage = []
        for return_period in sorted(hazard_dict):
            ds = DamageScanner(
                hazard_data=hazard_dict[return_period],
                feature_data=vector_inputs["exposure"],
                curves=vector_inputs["curves"],
                maxdam=vector_inputs["maxdam"],
            )
            result = ds.calculate(object_col="landuse", disable_progress=True)
            damage.append(result["damage"].sum())
        assert all(a < b for a, b in zip(damage, damage[1:]))


class TestOSMExposure:
    """Tests for OSM-based exposure analysis."""

    def test_exposure_returns_geodataframe(self, osm_inputs: dict) -> None:
        """Test that exposure() returns a GeoDataFrame for OSM data."""
        ds = DamageScanner(
            hazard_data=osm_inputs["hazard"],
            feature_data=osm_inputs["exposure"],
            curves=osm_inputs["curves"],
            maxdam=osm_inputs["maxdam"],
        )
        result = ds.exposure(asset_type="main_roads")

        assert isinstance(result, gpd.GeoDataFrame)

    def test_exposure_has_required_columns(self, osm_inputs: dict) -> None:
        """Test that exposure result has required columns."""
        ds = DamageScanner(
            hazard_data=osm_inputs["hazard"],
            feature_data=osm_inputs["exposure"],
            curves=osm_inputs["curves"],
            maxdam=osm_inputs["maxdam"],
        )
        result = ds.exposure(asset_type="main_roads")

        if len(result) > 0:
            assert "object_type" in result.columns
            assert "coverage" in result.columns
            assert "values" in result.columns
            assert "geometry" in result.columns

    @pytest.mark.parametrize(
        "asset_type",
        [
            "main_roads",
            "buildings",
            "education",
        ],
    )
    def test_exposure_various_asset_types(
        self, osm_inputs: dict, asset_type: str
    ) -> None:
        """Test exposure analysis for various asset types."""
        ds = DamageScanner(
            hazard_data=osm_inputs["hazard"],
            feature_data=osm_inputs["exposure"],
            curves=osm_inputs["curves"],
            maxdam=osm_inputs["maxdam"],
        )
        result = ds.exposure(asset_type=asset_type)

        assert isinstance(result, gpd.GeoDataFrame)


class TestOSMCalculation:
    """Tests for OSM-based damage calculations."""

    def test_calculate_returns_dataframe(self, osm_inputs: dict) -> None:
        """Test that calculate() returns a DataFrame for OSM data."""
        ds = DamageScanner(
            hazard_data=osm_inputs["hazard"],
            feature_data=osm_inputs["exposure"],
            curves=osm_inputs["curves"],
            maxdam=osm_inputs["maxdam"],
        )
        result = ds.calculate(asset_type="main_roads")

        assert isinstance(result, (pd.DataFrame, gpd.GeoDataFrame))

    def test_calculate_has_damage_column(self, osm_inputs: dict) -> None:
        """Test that OSM calculation result has damage column."""
        ds = DamageScanner(
            hazard_data=osm_inputs["hazard"],
            feature_data=osm_inputs["exposure"],
            curves=osm_inputs["curves"],
            maxdam=osm_inputs["maxdam"],
        )
        result = ds.calculate(asset_type="main_roads")
        assert isinstance(result, pd.DataFrame)

        if len(result) > 0:
            assert "damage" in result.columns

    def test_calculate_damages_non_negative(self, osm_inputs: dict) -> None:
        """Test that OSM damages are non-negative."""
        ds = DamageScanner(
            hazard_data=osm_inputs["hazard"],
            feature_data=osm_inputs["exposure"],
            curves=osm_inputs["curves"],
            maxdam=osm_inputs["maxdam"],
        )
        result = ds.calculate(asset_type="main_roads")

        if len(result) > 0:
            assert (result["damage"] >= 0).all()

    def test_calculate_total_damage_positive(self, osm_inputs: dict) -> None:
        """Test that total damage is positive for main_roads."""
        ds = DamageScanner(
            hazard_data=osm_inputs["hazard"],
            feature_data=osm_inputs["exposure"],
            curves=osm_inputs["curves"],
            maxdam=osm_inputs["maxdam"],
        )
        result = ds.calculate(asset_type="main_roads")

        if len(result) > 0:
            total_damage = result["damage"].sum()
            assert total_damage > 0

    @pytest.mark.parametrize(
        "asset_type",
        [
            "main_roads",
            #        "buildings",
        ],
    )
    def test_calculate_various_asset_types(
        self, osm_inputs: dict, asset_type: str
    ) -> None:
        """Test damage calculation for various asset types.

        Args:
            osm_inputs: Dictionary of OSM input data paths.
            asset_type: The type of asset to test (e.g., "main_roads", "buildings").

        """
        ds = DamageScanner(
            hazard_data=osm_inputs["hazard"],
            feature_data=osm_inputs["exposure"],
            curves=osm_inputs["curves"],
            maxdam=osm_inputs["maxdam"],
        )
        result = ds.calculate(asset_type=asset_type)

        assert isinstance(result, (pd.DataFrame, gpd.GeoDataFrame))
        if len(result) > 0:
            assert "damage" in result.columns


@pytest.fixture
def netcdf_inputs() -> dict:
    """Fixture for NetCDF windstorm hazard inputs.

    Returns:
        A dictionary containing paths to hazard, exposure, curves, and maxdam files for NetCDF testing.
    """
    nc_file = KAMPEN / "hazard" / "windstorm.nc"
    if not nc_file.exists():
        pytest.skip("NetCDF windstorm test data not available")

    # Kampen OSM data
    osm_file = KAMPEN / "exposure" / "kampen.osm.pbf"
    if not osm_file.exists():
        pytest.skip("Kampen OSM test data not available")

    return {
        "hazard": nc_file,
        "exposure": osm_file,
        "curves": KAMPEN / "vulnerability" / "curves_osm.csv",
        "maxdam": KAMPEN / "vulnerability" / "maxdam_osm.csv",
    }


class TestNetCDFExposure:
    """Tests for NetCDF hazard data handling."""

    def test_init_with_netcdf_hazard(self, netcdf_inputs: dict) -> None:
        """Test initialization with NetCDF hazard file."""
        ds = DamageScanner(
            hazard_data=netcdf_inputs["hazard"],
            feature_data=netcdf_inputs["exposure"],
            curves=netcdf_inputs["curves"],
            maxdam=netcdf_inputs["maxdam"],
        )
        assert ds.assessment_type == "vector"
        assert ds.osm

    def test_exposure_with_netcdf_buildings(self, netcdf_inputs: dict) -> None:
        """Test exposure calculation with NetCDF hazard and OSM buildings."""
        ds = DamageScanner(
            hazard_data=netcdf_inputs["hazard"],
            feature_data=netcdf_inputs["exposure"],
            curves=netcdf_inputs["curves"],
            maxdam=netcdf_inputs["maxdam"],
        )
        result = ds.exposure(asset_type="buildings")

        assert isinstance(result, gpd.GeoDataFrame)
        print("--- NetCDF + Buildings Exposure ---")
        print(f"Features exposed: {len(result)}")

        if len(result) > 0:
            assert "coverage" in result.columns
            assert "values" in result.columns
            assert "object_type" in result.columns
            print(f"Building types: {result['object_type'].value_counts().to_dict()}")

    def test_netcdf_hazard_loads_as_xarray(self, netcdf_inputs: dict) -> None:
        """Test that NetCDF hazard is loaded correctly as xarray."""
        import xarray as xr

        hazard = xr.open_dataset(netcdf_inputs["hazard"])

        print("--- NetCDF Structure ---")
        print(f"Variables: {list(hazard.data_vars)}")
        print(f"Dimensions: {dict(hazard.sizes)}")

        assert hazard is not None
        hazard.close()

    def test_netcdf_building_exposure_matches_footprint(
        self, netcdf_inputs: dict
    ) -> None:
        """Exposed polygon area on a geographic raster equals the footprint area.

        The old cell area overstated building exposure in Kampen (52.5 N) by
        about 64 %.
        """
        from pyproj import Geod

        ds = DamageScanner(
            hazard_data=netcdf_inputs["hazard"],
            feature_data=netcdf_inputs["exposure"],
            curves=netcdf_inputs["curves"],
            maxdam=netcdf_inputs["maxdam"],
        )
        result = ds.exposure(asset_type="buildings", disable_progress=True)
        poly = result[result.geom_type.isin(["Polygon", "MultiPolygon"])]
        poly = poly[poly["coverage"].apply(len) > 0]
        assert len(poly) > 0

        geod = Geod(ellps="WGS84")
        exposed = poly["coverage"].apply(sum).sum()

        def footprint(g: shapely.Geometry) -> float:
            # sum parts separately: pyproj areas are signed by ring orientation,
            # so parts of an OSM multipolygon wound in opposite directions cancel
            parts = g.geoms if g.geom_type == "MultiPolygon" else [g]
            return sum(abs(geod.geometry_area_perimeter(p)[0]) for p in parts)

        true = poly.to_crs(4326).geometry.apply(footprint).sum()
        assert exposed / true == pytest.approx(1, abs=0.005)


class TestRiskMultiCurves:
    """Risk keeps NaN where a curve set does not apply."""

    def test_risk_with_partial_curve_sets(self) -> None:
        """Risk per curve set matches hand calculation; NaN where not applicable."""
        from tests.test_vector import _multi_curve_case

        haz_10, features, flood, collapse, maxdam = _multi_curve_case(1.0)
        haz_100 = _multi_curve_case(2.0)[0]
        maxdam_df = pd.DataFrame(
            {"object_type": list(maxdam), "damage": list(maxdam.values())}
        )

        ds = DamageScanner(haz_10, features, flood, maxdam_df)
        out = ds.risk(
            {10: haz_10, 100: haz_100},
            multi_curves={"flood": flood, "collapse": collapse},
        )

        # trapezoid between exceedance probabilities 0.1 and 0.01
        def ead(d10: float, d100: float) -> float:
            return (d10 + d100) / 2 * (0.1 - 0.01)

        assert out.loc[0, "flood"] == pytest.approx(ead(8_000_000, 16_000_000))
        assert out.loc[1, "flood"] == pytest.approx(ead(10, 20))
        assert out.loc[1, "collapse"] == pytest.approx(ead(50, 100))
        assert pd.isna(out.loc[0, "collapse"])


class TestRiskWithoutOsmId:
    """risk() works for exposure data without an osm_id column."""

    @staticmethod
    def _case() -> tuple:
        from tests.test_vector import _multi_curve_case

        haz_10, features, flood, collapse, maxdam = _multi_curve_case(1.0)
        haz_100 = _multi_curve_case(2.0)[0]
        # shapefile style: own identifier, type column name within 10 characters
        features = features.drop(columns="osm_id").rename(
            columns={"object_type": "obj_type"}
        )
        features.insert(0, "asset_id", ["P1", "T1", "T2"])
        maxdam_df = pd.DataFrame(
            {"obj_type": list(maxdam), "damage": list(maxdam.values())}
        )
        return {10: haz_10, 100: haz_100}, features, flood, collapse, maxdam_df

    def test_single_curve(self) -> None:
        """Single curve risk on data without osm_id keeps the input's columns."""
        hazards, features, flood, _, maxdam = self._case()
        ds = DamageScanner(hazards[10], features, flood, maxdam)
        out = ds.risk(hazards, object_col="obj_type")

        assert list(out.columns) == ["asset_id", "obj_type", "geometry", "risk"]
        # plant: damage 8,000,000 at 1/10 and 16,000,000 at 1/100, trapezoid over 0.09
        assert out.loc[0, "risk"] == pytest.approx((8_000_000 + 16_000_000) / 2 * 0.09)

    def test_multi_curves(self) -> None:
        """Multi curve risk on data without osm_id keeps the input's columns."""
        hazards, features, flood, collapse, maxdam = self._case()
        ds = DamageScanner(hazards[10], features, flood, maxdam)
        out = ds.risk(
            hazards,
            object_col="obj_type",
            multi_curves={"flood": flood, "collapse": collapse},
        )

        assert list(out.columns) == [
            "asset_id",
            "obj_type",
            "geometry",
            "flood",
            "collapse",
        ]
        assert out.loc[1, "collapse"] == pytest.approx((50 + 100) / 2 * 0.09)


class TestExampleNotebookTotals:
    """The results of the risk example, as listed in examples/README.md.

    The 1 in 100 damage is also the total of the raster example (notebook 01),
    which uses the same inputs. If a change moves these numbers, update the
    README table and the saved notebook outputs together with the test.
    """

    def test_raster_damage_per_return_period(
        self, raster_inputs: dict, hazard_dict: dict
    ) -> None:
        """The land use map gives the listed damage for each return period."""
        expected = {
            10: 635_127_399,
            50: 1_197_714_071,
            100: 2_235_699_598,
            500: 2_754_038_624,
            1000: 3_112_913_712,
        }
        for return_period, total in expected.items():
            ds = DamageScanner(
                hazard_data=hazard_dict[return_period],
                feature_data=raster_inputs["exposure"],
                curves=raster_inputs["curves"],
                maxdam=raster_inputs["maxdam"],
            )
            damage = ds.calculate(disable_progress=True)[0]["damage"].sum()
            assert damage == pytest.approx(total, rel=1e-4), return_period

    def test_raster_expected_annual_damage(
        self, raster_inputs: dict, hazard_dict: dict
    ) -> None:
        """The five return periods give the listed expected annual damage."""
        ds = DamageScanner(
            hazard_data=hazard_dict[100],
            feature_data=raster_inputs["exposure"],
            curves=raster_inputs["curves"],
            maxdam=raster_inputs["maxdam"],
        )
        risk = ds.risk(hazard_dict)
        assert risk["risk"].sum() == pytest.approx(113_373_156, rel=1e-4)


class TestKampenReference:
    """Real-data checks on the Kampen example against independent references.

    The damage totals pin the results of the example data. They have been checked
    by hand against true footprint areas. If a change moves them by more than
    0.01 %, the test fails; update the number only when the change is intended.
    """

    def test_flood_landuse_damage_total(self, vector_inputs: dict) -> None:
        """Land use on the projected 1 in 100 flood map gives the known total."""
        ds = DamageScanner(
            hazard_data=vector_inputs["hazard"],
            feature_data=vector_inputs["exposure"],
            curves=vector_inputs["curves"],
            maxdam=vector_inputs["maxdam"],
        )
        result = ds.calculate(object_col="landuse", disable_progress=True)
        assert result["damage"].sum() == pytest.approx(1_165_487_934, rel=1e-4)

    def test_windstorm_building_damage_total(self, netcdf_inputs: dict) -> None:
        """OSM buildings on the lon/lat windstorm map give the known total."""
        ds = DamageScanner(
            hazard_data=netcdf_inputs["hazard"],
            feature_data=netcdf_inputs["exposure"],
            curves=netcdf_inputs["curves"],
            maxdam=netcdf_inputs["maxdam"],
        )
        result = ds.calculate(asset_type="buildings", disable_progress=True)
        assert result["damage"].sum() == pytest.approx(1_054_909_673, rel=1e-4)

    def test_windstorm_roads_match_their_geodesic_length(
        self, netcdf_inputs: dict
    ) -> None:
        """Every OSM road on the lon/lat windstorm map is exposed for its own length.

        The roads lie at 52.5 degrees north and include closed loops such as
        roundabouts, which must not come out as 0 m. Roads with a part that is
        exactly horizontal or vertical are left out, because exactextract returns
        no cells for those.
        """
        ds = DamageScanner(
            hazard_data=netcdf_inputs["hazard"],
            feature_data=netcdf_inputs["exposure"],
            curves=netcdf_inputs["curves"],
            maxdam=netcdf_inputs["maxdam"],
        )
        roads = ds.exposure(asset_type="roads", disable_progress=True)
        roads = roads[roads.geom_type.isin(["LineString", "MultiLineString"])]
        roads = roads.to_crs("EPSG:4326")

        def has_flat_part(geometry: shapely.Geometry) -> bool:
            bounds = shapely.bounds(shapely.get_parts(geometry))
            return bool(
                ((bounds[:, 0] == bounds[:, 2]) | (bounds[:, 1] == bounds[:, 3])).any()
            )

        roads = roads[~roads.geometry.map(has_flat_part)]
        assert len(roads) > 2000
        assert roads.geometry.map(lambda g: g.is_closed).sum() > 0  # roundabouts

        geod = Geod(ellps="WGS84")
        exposed = roads["coverage"].map(np.sum).to_numpy()
        true_length = roads.geometry.map(geod.geometry_length).to_numpy()
        np.testing.assert_allclose(exposed, true_length, rtol=1e-5)


# class TestOSMAllAssetTypes:
#     """Tests for all OSM asset types (slower, comprehensive tests)."""

#     @pytest.mark.slow
#     @pytest.mark.parametrize("asset_type", [
#         "main_roads",
#         "rail",
#         "air",
#         "telecom",
#         "water_supply",
#         "waste_solid",
#         "waste_water",
#         "education",
#         "healthcare",
#         "power",
#         "gas",
#         "oil",
#         "buildings",
#     ])
#     def test_exposure_all_asset_types(self, osm_inputs, asset_type):
#         """Test exposure analysis for all supported asset types."""
#         ds = DamageScanner(
#             hazard_data=osm_inputs["hazard"],
#             feature_data=osm_inputs["exposure"],
#             curves=osm_inputs["curves"],
#             maxdam=osm_inputs["maxdam"],
#         )
#         result = ds.exposure(asset_type=asset_type)

#         assert isinstance(result, gpd.GeoDataFrame)
#         # Some asset types might have no features in the test area
#         if len(result) > 0:
#             assert "object_type" in result.columns
#             assert "coverage" in result.columns
#             assert "values" in result.columns
