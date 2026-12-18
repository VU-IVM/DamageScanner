"""Tests for vector-based damage assessment functionality in DamageScanner."""

from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pyproj
import pytest
import rasterio
import rasterio.vrt
import rioxarray  # noqa: F401
import shapely
import xarray as xr

from damagescanner import vector
from damagescanner.osm import read_osm_data
from damagescanner.vector import (
    VectorExposure,
    VectorScanner,
    _is_geographic,
    _metres_per_unit,
    _overlay_raster_vector,
    _overlay_vector_vector,
    _remove_duplicates,
    _sample_points,
)

from .helpers import data_path

# Define test data paths
KAMPEN = data_path / "kampen"
JAMAICA = data_path / "jamaica"


@pytest.fixture
def vector_files() -> dict:
    """Fixture for vector file paths.

    Returns:
        A dictionary with paths to hazard, exposure, curves, and maxdam files for vector tests
    """
    return {
        "hazard": KAMPEN / "hazard" / "1in100_inundation_map.tif",
        "exposure": KAMPEN / "exposure" / "landuse.gpkg",
        "curves": KAMPEN / "vulnerability" / "curves_landuse.csv",
        "maxdam": KAMPEN / "vulnerability" / "maxdam_landuse.csv",
    }


@pytest.fixture
def sample_geodataframe() -> gpd.GeoDataFrame:
    """Create a simple GeoDataFrame for testing.

    Returns:
        A GeoDataFrame with sample points and landuse values.
    """
    return gpd.GeoDataFrame(
        {
            "id": [1, 2, 3],
            "landuse": [111, 112, 120],
            "geometry": [
                shapely.Point(5.9, 52.5),
                shapely.Point(5.91, 52.51),
                shapely.Point(5.92, 52.52),
            ],
        },
        crs="EPSG:4326",
    )


class TestRemoveDuplicates:
    """Tests for _remove_duplicates function."""

    def test_remove_duplicates_no_duplicates(self) -> None:
        """Test with no duplicate indices."""
        df = pd.DataFrame(
            {
                "coverage": [[0.5, 0.3], [0.2, 0.4]],
                "values": [[1.0, 2.0], [3.0, 4.0]],
            },
            index=[0, 1],
        )

        result = _remove_duplicates(df)

        assert len(result) == 2
        assert list(result.index) == [0, 1]

    def test_remove_duplicates_with_duplicates(self) -> None:
        """Test with duplicate indices - should concatenate lists."""
        df = pd.DataFrame(
            {
                "coverage": [[0.5], [0.3], [0.2]],
                "values": [[1.0], [2.0], [3.0]],
            },
            index=[0, 0, 1],
        )

        result = _remove_duplicates(df)

        assert len(result) == 2
        # Index 0 should have concatenated lists
        assert result.loc[0, "coverage"] == [0.5, 0.3]
        assert result.loc[0, "values"] == [1.0, 2.0]


class TestVectorExposure:
    """Tests for VectorExposure function."""

    def test_vector_exposure_returns_tuple(self, vector_files: dict) -> None:
        """Test that VectorExposure returns correct tuple structure."""
        result = VectorExposure(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
        )

        assert isinstance(result, tuple)
        assert len(result) == 3

    def test_vector_exposure_returns_geodataframe(self, vector_files: dict) -> None:
        """Test that features are returned as GeoDataFrame."""
        features, _, _ = VectorExposure(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
        )

        assert isinstance(features, gpd.GeoDataFrame)

    def test_vector_exposure_adds_coverage_and_values(self, vector_files: dict) -> None:
        """Test that coverage and values columns are added."""
        features, _, _ = VectorExposure(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
        )

        if len(features) > 0:
            assert "coverage" in features.columns
            assert "values" in features.columns

    def test_vector_exposure_polygon_coverage_in_m2(self, vector_files: dict) -> None:
        """Polygon coverage is the exposed area in m², at most the polygon's area."""
        features, _, _ = VectorExposure(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
            disable_progress=True,
        )
        exposed = features["coverage"].map(np.sum)
        assert (exposed > 0).sum() > 100
        assert (exposed <= features.geometry.area * (1 + 1e-6)).all()


class TestVectorScanner:
    """Tests for VectorScanner function."""

    def test_vector_scanner_returns_geodataframe(self, vector_files: dict) -> None:
        """Test that VectorScanner returns a GeoDataFrame."""
        result = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
        )

        assert isinstance(result, (gpd.GeoDataFrame, pd.DataFrame))

    def test_vector_scanner_has_damage_column(self, vector_files: dict) -> None:
        """Test that result contains damage column."""
        result = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
        )

        if len(result) > 0:
            assert "damage" in result.columns

    def test_vector_scanner_damages_non_negative(self, vector_files: dict) -> None:
        """Test that all damage values are non-negative."""
        result = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
        )

        if len(result) > 0:
            assert ((result["damage"] >= 0) | result["damage"].isnull()).all()

        result = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
            return_full=False,
        )

        if len(result) > 0:
            assert (result["damage"] >= 0).all()

    def test_vector_scanner_preserves_geometry(self, vector_files: dict) -> None:
        """Test that geometry column is preserved."""
        result = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
        )

        if len(result) > 0:
            assert "geometry" in result.columns

    def test_vector_scanner_with_dataframe_inputs(self, vector_files: dict) -> None:
        """Test VectorScanner with DataFrame inputs for curves and maxdam."""
        curves = pd.read_csv(vector_files["curves"], index_col=0)
        maxdam = pd.read_csv(vector_files["maxdam"])

        result = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
            curve_path=curves,
            maxdam_path=maxdam,
            object_col="landuse",
        )

        assert isinstance(result, (gpd.GeoDataFrame, pd.DataFrame))

    def test_vector_scanner_with_geodataframe_input(self, vector_files: dict) -> None:
        """Test VectorScanner with GeoDataFrame input for features."""
        features = gpd.read_file(vector_files["exposure"])

        result = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=features,
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
        )

        assert isinstance(result, (gpd.GeoDataFrame, pd.DataFrame))

    def test_vector_scanner_gridded_vs_non_gridded(self, vector_files: dict) -> None:
        """Test that gridded and non-gridded produce similar results."""
        result_gridded = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
            gridded=True,
        )

        result_non_gridded = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
            gridded=False,
        )

        # Both should return similar total damage (within tolerance due to edge effects)
        if len(result_gridded) > 0 and len(result_non_gridded) > 0:
            total_gridded = result_gridded["damage"].sum()
            total_non_gridded = result_non_gridded["damage"].sum()

            assert (
                abs(total_gridded - total_non_gridded)
                / max(total_gridded, total_non_gridded)
                < 0.05
            )

    def test_vector_scanner_total_damage_positive(self, vector_files: dict) -> None:
        """Test that total damage is positive."""
        result = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
        )

        if len(result) > 0:
            assert result["damage"].sum() > 0

    def test_vector_scanner_empty_features(self, vector_files: dict) -> None:
        """Test VectorScanner handles empty features gracefully."""
        # Create empty GeoDataFrame
        empty_features = gpd.GeoDataFrame(
            {"landuse": [], "geometry": []},
            crs="EPSG:28992",
        )

        result = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=empty_features,
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
        )

        assert len(result) == 0

    def test_vector_scanner_return_full_on(self, vector_files: dict) -> None:
        """Test that return_full=True returns all features."""
        # Get total count of features first
        features = gpd.read_file(vector_files["exposure"])

        result = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
            return_full=True,
        )

        assert len(result) == len(features)

    def test_vector_scanner_return_full_off(self, vector_files: dict) -> None:
        """Test that return_full=False returns only features with hazard intersection."""
        # Get total count of features first
        features_all = gpd.read_file(vector_files["exposure"])

        result = VectorScanner(
            hazard_file=vector_files["hazard"],
            feature_file=vector_files["exposure"],
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
            return_full=False,
        )

        # Features with no hazard intersection should be removed
        assert len(result) < len(features_all)
        # All returned features should have non-empty values
        assert result["values"].apply(lambda x: len(x) > 0).all()

    def test_vector_scanner_nodata_hazard(
        self, vector_files: dict, tmp_path: Path
    ) -> None:
        """Test VectorScanner with hazard that has no overlapping data."""
        # Create a hazard raster that is far away from the exposure
        with rasterio.open(vector_files["hazard"]) as src:
            data = src.read()
            profile = src.profile.copy()

            # Move the hazard far away
            profile.update(
                {"transform": rasterio.Affine(1, 0, 1000000, 0, -1, 1000000)}
            )

            nodata_hazard = tmp_path / "nodata_hazard.tif"
            with rasterio.open(nodata_hazard, "w", **profile) as dst:
                dst.write(np.zeros_like(data))

        # Test with return_full=True
        result_full = VectorScanner(
            hazard_file=nodata_hazard,
            feature_file=vector_files["exposure"],
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
            return_full=True,
        )
        assert len(result_full) > 0
        assert (result_full["damage"] == 0).all()

        # Test with return_full=False
        result_none = VectorScanner(
            hazard_file=nodata_hazard,
            feature_file=vector_files["exposure"],
            curve_path=vector_files["curves"],
            maxdam_path=vector_files["maxdam"],
            object_col="landuse",
            return_full=False,
        )
        assert len(result_none) == 0


@pytest.fixture
def vector_hazard_files() -> dict:
    """Fixture for vector-vector overlay test files.

    Returns:
        A dictionary with paths to hazard, exposure, curves, and maxdam files for vector hazard tests.
    """
    vector_hazard = KAMPEN / "hazard" / "1in100_inundation_map_vector.parquet"
    if not vector_hazard.exists():
        pytest.skip(
            "Vector hazard test data not available - run examples/create_vector_hazard.py first"
        )

    return {
        "hazard": vector_hazard,
        "exposure": KAMPEN / "exposure" / "landuse.gpkg",
        "curves": KAMPEN / "vulnerability" / "curves_landuse.csv",
        "maxdam": KAMPEN / "vulnerability" / "maxdam_landuse.csv",
    }


class TestVectorVectorOverlay:
    """Tests for vector-vector overlay functionality."""

    def test_overlay_vector_vector_returns_geodataframe(
        self, vector_hazard_files: dict
    ) -> None:
        """Test that vector-vector overlay returns a GeoDataFrame."""
        hazard = gpd.read_parquet(vector_hazard_files["hazard"])
        features = gpd.read_file(vector_hazard_files["exposure"])

        result = _overlay_vector_vector(
            hazard=hazard,
            features=features,
            hazard_value_col="band_data",
            disable_progress=False,
        )

        assert isinstance(result, gpd.GeoDataFrame)
        print(f"\nFeatures with exposure: {len(result)}")

    def test_overlay_vector_vector_has_required_columns(
        self, vector_hazard_files: dict
    ) -> None:
        """Test that result has coverage and values columns."""
        hazard = gpd.read_parquet(vector_hazard_files["hazard"])
        features = gpd.read_file(vector_hazard_files["exposure"])

        result = _overlay_vector_vector(
            hazard=hazard,
            features=features,
            hazard_value_col="band_data",
            disable_progress=False,
        )

        assert "coverage" in result.columns
        assert "values" in result.columns

    def test_overlay_vector_vector_values_are_lists(
        self, vector_hazard_files: dict
    ) -> None:
        """Test that values and coverage are lists."""
        hazard = gpd.read_parquet(vector_hazard_files["hazard"])
        features = gpd.read_file(vector_hazard_files["exposure"])

        result = _overlay_vector_vector(
            hazard=hazard,
            features=features,
            hazard_value_col="band_data",
            disable_progress=False,
        )

        if len(result) > 0:
            assert all(isinstance(v, list) for v in result["values"])
            assert all(isinstance(c, list) for c in result["coverage"])

    def test_overlay_vector_vector_coverage_positive(
        self, vector_hazard_files: dict
    ) -> None:
        """Test that coverage values are positive."""
        hazard = gpd.read_parquet(vector_hazard_files["hazard"])
        features = gpd.read_file(vector_hazard_files["exposure"])

        result = _overlay_vector_vector(
            hazard=hazard,
            features=features,
            hazard_value_col="band_data",
            disable_progress=False,
        )

        if len(result) > 0:
            for coverage_list in result["coverage"]:
                assert all(c > 0 for c in coverage_list)

    def test_vector_exposure_with_vector_hazard(
        self, vector_hazard_files: dict
    ) -> None:
        """Test VectorExposure with vector hazard input."""
        features, object_col, hazard_crs = VectorExposure(
            hazard_file=vector_hazard_files["hazard"],
            feature_file=vector_hazard_files["exposure"],
            object_col="landuse",
            hazard_value_col="band_data",
        )

        assert isinstance(features, gpd.GeoDataFrame)
        print(f"\nExposed features: {len(features)}")

    def test_vector_scanner_with_vector_hazard(self, vector_hazard_files: dict) -> None:
        """Test VectorScanner with vector hazard input."""
        result = VectorScanner(
            hazard_file=vector_hazard_files["hazard"],
            feature_file=vector_hazard_files["exposure"],
            curve_path=vector_hazard_files["curves"],
            maxdam_path=vector_hazard_files["maxdam"],
            object_col="landuse",
            hazard_value_col="band_data",
        )

        assert isinstance(result, gpd.GeoDataFrame)
        print(f"\nFeatures with damage: {len(result)}")

        if len(result) > 0:
            assert "damage" in result.columns
            print(f"Total damage: {result['damage'].sum():,.2f}")

    def test_vector_scanner_with_vector_hazard_damages_non_negative(
        self, vector_hazard_files: dict
    ) -> None:
        """Test that damages are non-negative."""
        result = VectorScanner(
            hazard_file=vector_hazard_files["hazard"],
            feature_file=vector_hazard_files["exposure"],
            curve_path=vector_hazard_files["curves"],
            maxdam_path=vector_hazard_files["maxdam"],
            object_col="landuse",
            hazard_value_col="band_data",
        )

        if len(result) > 0:
            assert (result["damage"] >= 0).all()


@pytest.fixture
def osm_files() -> dict:
    """Fixture for Jamaica OSM test files.

    Returns:
        A dictionary with paths to hazard, exposure, curves, and maxdam files for Jamaica.
    """
    osm_path = JAMAICA / "exposure" / "jamaica-latest.osm.pbf"
    hazard_path = JAMAICA / "hazard" / "FD_1in1000.tif"

    if not osm_path.exists() or not hazard_path.exists():
        pytest.skip("Jamaica OSM/hazard test data not available")

    return {
        "hazard": hazard_path,
        "exposure": osm_path,
        "curves": JAMAICA / "vulnerability" / "curves_osm.csv",
        "maxdam": JAMAICA / "vulnerability" / "maxdam_osm.csv",
    }


class TestExtractStrategy:
    """Tests for exactextract strategy comparison."""

    def test_gridded_feature_vs_raster_sequential_jamaica_roads(
        self, osm_files: dict
    ) -> None:
        """Test that feature-sequential and raster-sequential produce same results for gridded."""
        # Run with feature-sequential
        result_feature = VectorScanner(
            hazard_file=osm_files["hazard"],
            feature_file=osm_files["exposure"],
            curve_path=osm_files["curves"],
            maxdam_path=osm_files["maxdam"],
            asset_type="roads",
            gridded=True,
            extract_strategy="feature-sequential",
        )

        # Run with raster-sequential
        result_raster = VectorScanner(
            hazard_file=osm_files["hazard"],
            feature_file=osm_files["exposure"],
            curve_path=osm_files["curves"],
            maxdam_path=osm_files["maxdam"],
            asset_type="roads",
            gridded=True,
            extract_strategy="raster-sequential",
        )

        assert len(result_feature) > 0, "Feature-sequential returned no results"
        assert len(result_raster) > 0, "Raster-sequential returned no results"

        total_feature = result_feature["damage"].sum()
        total_raster = result_raster["damage"].sum()

        print("\n--- Extract Strategy Comparison (Gridded) ---")
        print(f"Feature-sequential total damage: {total_feature:,.2f}")
        print(f"Raster-sequential total damage: {total_raster:,.2f}")
        print(f"Difference: {abs(total_feature - total_raster):,.2f}")

        assert total_feature == pytest.approx(total_raster, rel=0.01), (
            f"Feature-sequential ({total_feature:,.2f}) and raster-sequential ({total_raster:,.2f}) "
            "should produce equal results"
        )


class TestExposedAreaInvariant:
    """Exposed polygon area must equal the polygon's own area."""

    @staticmethod
    def _raster(x0: float, y0: float, res: float, n: int, crs: str) -> xr.DataArray:

        xs = x0 + res / 2 + np.arange(n) * res
        ys = y0 + n * res - res / 2 - np.arange(n) * res
        return xr.DataArray(
            np.ones((n, n), dtype="float32"), coords={"y": ys, "x": xs}, dims=("y", "x")
        ).rio.write_crs(crs)

    @pytest.mark.parametrize("gridded", [True, False])
    def test_projected_tiles_not_aligned_with_cells(self, gridded: bool) -> None:
        """90 m cells do not divide the 50 km tiles; boundary cells must count once."""
        res, x0, y0 = 90.0, 3_000_000.0, 2_000_000.0
        hazard = self._raster(x0, y0, res, 1300, "EPSG:3035")
        polys = [
            shapely.box(x0 + 45_000, y0 + 10_000, x0 + 55_000, y0 + 20_000),
            shapely.box(x0 + 49_900, y0 + 1_000, x0 + 50_100, y0 + 110_000),
        ]
        feats = gpd.GeoDataFrame(geometry=polys, crs="EPSG:3035")
        out = _overlay_raster_vector(
            hazard, feats, pyproj.CRS(3035), gridded=gridded, disable_progress=True
        )
        for cov, poly in zip(out["coverage"], polys):
            assert np.sum(cov) / poly.area == pytest.approx(1, abs=0.002)

    @pytest.mark.parametrize("lat0", [-60, -40, 0, 40, 60])
    def test_geographic_polygon_area_in_m2(self, lat0: float) -> None:
        """Polygon coverage on a geographic raster is in m².

        exactextract uses spherical cell areas, which differ from the WGS84
        ellipsoid by less than 1 %.
        """
        from pyproj import Geod

        res = 1 / 120
        hazard = self._raster(10.0, lat0, res, 400, "EPSG:4326")
        poly = shapely.box(10.5, lat0 + 0.5, 12.6, lat0 + 2.9)
        feats = gpd.GeoDataFrame(geometry=[poly], crs="EPSG:4326")
        out = _overlay_raster_vector(
            hazard, feats, pyproj.CRS(4326), gridded=True, disable_progress=True
        )
        true_area = abs(Geod(ellps="WGS84").geometry_area_perimeter(poly)[0])
        assert np.sum(out["coverage"].iloc[0]) / true_area == pytest.approx(1, abs=0.01)


def _multi_curve_case(hazard_value: float = 2.0) -> tuple:
    """A 200 x 200 m power plant and two power tower points on a uniform hazard.

    Values are chosen so every damage can be checked by hand.

    Args:
        hazard_value: Uniform hazard intensity over the whole raster.

    Returns:
        Tuple of hazard raster, features, flood curves, tower only collapse
        curves and maximum damage per object type.
    """
    res, n, x0, y0 = 100.0, 50, 500_000.0, 5_600_000.0
    xs = x0 + res / 2 + np.arange(n) * res
    ys = (y0 + res / 2 + np.arange(n) * res)[::-1]
    hazard = xr.DataArray(
        np.full((n, n), hazard_value, dtype="float32"),
        coords={"y": ys, "x": xs},
        dims=("y", "x"),
    ).rio.write_crs("EPSG:32632")
    features = gpd.GeoDataFrame(
        {"osm_id": [1, 2, 3], "object_type": ["plant", "tower", "tower"]},
        geometry=[
            shapely.box(x0 + 1000, y0 + 1000, x0 + 1200, y0 + 1200),
            shapely.Point(x0 + 2050, y0 + 2050),
            shapely.Point(x0 + 3050, y0 + 3050),
        ],
        crs="EPSG:32632",
    )
    depth = [0, 1, 2, 3]
    flood = pd.DataFrame(
        {"plant": [0, 0.2, 0.4, 0.6], "tower": [0, 0.1, 0.2, 0.3]}, index=depth
    )
    collapse = pd.DataFrame({"tower": [0, 0.5, 1.0, 1.0]}, index=depth)  # towers only
    maxdam = {"plant": 1000, "tower": 100}
    return hazard, features, flood, collapse, maxdam


class TestMultiCurves:
    """A curve set only needs curves for the object types it applies to."""

    def test_partial_curve_sets(self) -> None:
        """Damage per curve set matches hand calculation; NaN where not applicable."""
        hazard, features, flood, collapse, maxdam = _multi_curve_case()
        out = VectorScanner(
            hazard,
            features,
            flood,
            maxdam,
            multi_curves={"flood": flood, "collapse": collapse},
            disable_progress=True,
        )
        # plant: 0.4 damage fraction x 40,000 m2 x 1000 per m2
        assert out.loc[0, "flood"] == pytest.approx(16_000_000)
        # towers: 0.2 x 100 for flood, 1.0 x 100 for collapse
        assert list(out.loc[[1, 2], "flood"]) == pytest.approx([20, 20])
        assert list(out.loc[[1, 2], "collapse"]) == pytest.approx([100, 100])
        # collapse does not apply to the plant: NaN, not 0
        assert np.isnan(out.loc[0, "collapse"])

    def test_object_type_in_no_curve_set_warns(self) -> None:
        """An object type covered by no curve set gives a warning naming it."""
        hazard, features, flood, collapse, maxdam = _multi_curve_case()
        with pytest.warns(UserWarning, match="plant"):
            out = VectorScanner(
                hazard,
                features,
                flood,
                maxdam,
                multi_curves={"collapse": collapse},
                disable_progress=True,
            )
        assert np.isnan(out.loc[0, "collapse"])

    def test_single_curve_missing_object_type_raises(self) -> None:
        """With a single curve set, a missing object type raises a clear KeyError."""
        hazard, features, _, collapse, maxdam = _multi_curve_case()
        with pytest.raises(KeyError, match="plant"):
            VectorScanner(hazard, features, collapse, maxdam, disable_progress=True)


@pytest.mark.parametrize("ascending_y", [False, True])
def test_sample_points_matches_nearest_cell(ascending_y: bool) -> None:
    """Block-wise point sampling gives the value of the cell that holds each point."""
    rng = np.random.default_rng(0)
    res, n = 30.0, 300
    x = 1000 + res / 2 + np.arange(n) * res
    y = 9000 - res / 2 - np.arange(n) * res
    hazard = xr.DataArray(
        rng.random((n, n)), coords={"y": y, "x": x}, dims=("y", "x")
    ).rio.write_crs("EPSG:3035")
    if ascending_y:
        hazard = hazard.sortby("y")
    px = rng.uniform(1000, 1000 + n * res, 5000)
    py = rng.uniform(9000 - n * res, 9000, 5000)
    points = gpd.GeoSeries(shapely.points(px, py), crs="EPSG:3035")

    expected = hazard.sel(
        x=xr.DataArray(px), y=xr.DataArray(py), method="nearest"
    ).values
    # small blocks, so that many points fall in different blocks
    np.testing.assert_array_equal(
        _sample_points(hazard, points, block_size=64), expected
    )


def test_sample_points_outside_raster_is_nan() -> None:
    """Points outside the raster get no hazard value."""
    hazard = xr.DataArray(
        np.ones((4, 4)),
        coords={"y": [3.5, 2.5, 1.5, 0.5], "x": [0.5, 1.5, 2.5, 3.5]},
        dims=("y", "x"),
    ).rio.write_crs("EPSG:3035")
    points = gpd.GeoSeries(shapely.points([-1, 5, 2], [2, 2, 2]), crs="EPSG:3035")
    np.testing.assert_array_equal(_sample_points(hazard, points), [np.nan, np.nan, 1.0])


@pytest.mark.parametrize("gridded", [True, False])
def test_overlay_after_sortby_on_file_raster(tmp_path: Path, gridded: bool) -> None:
    """A raster read from file still works after its y axis is sorted.

    The file's transform is cached by rioxarray and no longer fits the
    coordinates after sortby, so the overlay must use the coordinates.
    """
    res, n = 30.0, 200
    x = 1000 + res / 2 + np.arange(n) * res
    y = 9000 - res / 2 - np.arange(n) * res
    xr.DataArray(
        np.ones((n, n), dtype="float32"), coords={"y": y, "x": x}, dims=("y", "x")
    ).rio.write_crs("EPSG:3035").rio.to_raster(tmp_path / "hazard.tif")
    hazard = xr.open_dataset(tmp_path / "hazard.tif", engine="rasterio")[
        "band_data"
    ].sel(band=1)
    hazard = hazard.sortby("y")

    polygon = shapely.box(2000, 5000, 2500, 5600)
    point = shapely.Point(3000, 6000)
    features = gpd.GeoDataFrame(geometry=[polygon, point], crs="EPSG:3035")
    out = _overlay_raster_vector(
        hazard, features, pyproj.CRS(3035), gridded=gridded, disable_progress=True
    )
    assert np.sum(out["coverage"].iloc[0]) == pytest.approx(polygon.area)
    assert list(out["values"].iloc[1]) == [1.0]


def _geodesic_area(geometry: shapely.Geometry) -> float:
    """Area of a lon/lat polygon on the WGS84 ellipsoid, in m².

    Edges are densified so they follow the straight lon/lat edges of the
    polygon, and parts are summed separately because pyproj areas are signed.

    Args:
        geometry: Polygon or MultiPolygon in lon/lat.

    Returns:
        Area in m², holes subtracted.
    """
    geod = pyproj.Geod(ellps="WGS84")

    def ring_area(ring: shapely.LinearRing) -> float:
        dense = shapely.segmentize(shapely.Polygon(ring), 0.005)
        return abs(geod.geometry_area_perimeter(dense)[0])

    return sum(
        ring_area(part.exterior) - sum(ring_area(hole) for hole in part.interiors)
        for part in shapely.get_parts(geometry)
    )


@pytest.mark.parametrize("gridded", [True, False])
def test_geographic_features_across_tiles_match_their_own_size(gridded: bool) -> None:
    """Per feature, exposure on a lon/lat raster equals the feature's own size.

    The features do not line up with the cells and cross the 0.5 degree tile
    borders. Polygons are compared with their area on the ellipsoid and lines
    with their geodesic length, which also bounds the invariant of issues #82
    and #83: no feature is exposed for more than its own size.
    """
    res, lat0 = 1 / 120, 50.0
    n = 240
    hazard = xr.DataArray(
        np.ones((n, n), dtype="float32"),
        coords={
            "y": lat0 + n * res - res / 2 - np.arange(n) * res,
            "x": 10.0 + res / 2 + np.arange(n) * res,
        },
        dims=("y", "x"),
    ).rio.write_crs("EPSG:4326")
    polygons = [
        shapely.box(10.403, lat0 + 0.407, 10.611, lat0 + 0.593),
        shapely.Point(11.0, lat0 + 1.0).buffer(0.3),
        shapely.MultiPolygon(
            [
                shapely.box(10.103, lat0 + 0.101, 10.207, lat0 + 0.203),
                shapely.box(11.503, lat0 + 1.501, 11.707, lat0 + 1.903),
            ]
        ),
        shapely.box(10.203, lat0 + 1.201, 10.901, lat0 + 1.903).difference(
            shapely.box(10.401, lat0 + 1.403, 10.703, lat0 + 1.701)
        ),
    ]
    lines = [
        shapely.LineString([(10.1031, lat0 + 0.3031), (11.9031, lat0 + 0.3231)]),
        shapely.LineString([(10.3031, lat0 + 0.1031), (10.3231, lat0 + 1.9031)]),
    ]
    features = gpd.GeoDataFrame(geometry=polygons + lines, crs="EPSG:4326")
    out = _overlay_raster_vector(
        hazard, features, pyproj.CRS(4326), gridded=gridded, disable_progress=True
    )
    exposed = out["coverage"].apply(np.sum).to_numpy()
    geod = pyproj.Geod(ellps="WGS84")
    own_size = [_geodesic_area(p) for p in polygons] + [
        geod.geometry_length(line) for line in lines
    ]
    # spherical cell areas differ from the ellipsoid by 0.2 % at this latitude
    np.testing.assert_allclose(exposed / own_size, 1, atol=0.004)


@pytest.mark.parametrize("gridded", [True, False])
def test_projected_lines_across_tiles_have_their_own_length(gridded: bool) -> None:
    """Lines that cross tile borders are exposed for exactly their length.

    90 m cells do not divide the 50 km tiles, so a cell on a tile border used
    to be counted in both tiles (issue #83), also for lines.
    """
    res, x0, y0, n = 90.0, 3_000_000.0, 2_000_000.0, 1300
    hazard = xr.DataArray(
        np.ones((n, n), dtype="float32"),
        coords={
            "y": y0 + n * res - res / 2 - np.arange(n) * res,
            "x": x0 + res / 2 + np.arange(n) * res,
        },
        dims=("y", "x"),
    ).rio.write_crs("EPSG:3035")
    lines = [
        # along a tile border, and across both borders
        shapely.LineString([(x0 + 1_000, y0 + 49_990), (x0 + 110_000, y0 + 50_020)]),
        shapely.LineString([(x0 + 49_990, y0 + 1_000), (x0 + 50_030, y0 + 110_000)]),
        shapely.LineString([(x0 + 20_000, y0 + 30_000), (x0 + 90_000, y0 + 80_000)]),
    ]
    features = gpd.GeoDataFrame(geometry=lines, crs="EPSG:3035")
    out = _overlay_raster_vector(
        hazard, features, pyproj.CRS(3035), gridded=gridded, disable_progress=True
    )
    for coverage, line in zip(out["coverage"], lines):
        assert np.sum(coverage) == pytest.approx(line.length, rel=1e-4)


def test_points_outside_raster_get_no_value() -> None:
    """Points outside the raster are not exposed, also not to the nearest cell."""
    hazard = xr.DataArray(
        np.arange(1, 17, dtype="float32").reshape(4, 4),
        coords={"y": [350.0, 250.0, 150.0, 50.0], "x": [50.0, 150.0, 250.0, 350.0]},
        dims=("y", "x"),
    ).rio.write_crs("EPSG:3035")
    points = [
        shapely.Point(-10, 200),
        shapely.Point(9000, 9000),
        shapely.Point(120, 330),
    ]
    features = gpd.GeoDataFrame(geometry=points, crs="EPSG:3035")
    out = _overlay_raster_vector(
        hazard, features, pyproj.CRS(3035), disable_progress=True
    )
    assert [list(v) for v in out["values"]] == [[], [], [2.0]]
    assert [list(c) for c in out["coverage"]] == [[], [], [1]]


class _CountingArray(xr.backends.BackendArray):
    """Lazy raster of ones that records how many cells each read returns."""

    cells_read: list[int] = []

    def __init__(self, shape: tuple[int, int]) -> None:
        self.shape = shape
        self.dtype = np.dtype("float32")

    def __getitem__(self, key: xr.core.indexing.ExplicitIndexer) -> np.ndarray:
        return xr.core.indexing.explicit_indexing_adapter(
            key, self.shape, xr.core.indexing.IndexingSupport.BASIC, self._read
        )

    def _read(self, key: tuple) -> np.ndarray:
        shape = [
            len(range(*k.indices(size)))
            for k, size in zip(key, self.shape)
            if isinstance(k, slice)
        ]
        _CountingArray.cells_read.append(int(np.prod(shape)))
        return np.ones(shape, self.dtype)


@pytest.mark.parametrize("gridded", [True, False])
@pytest.mark.parametrize("crs,res,x0,y0", [(3035, 30.0, 3e6, 2e6), (4326, 5e-4, 5, 50)])
def test_overlay_reads_raster_in_windows(
    gridded: bool, crs: int, res: float, x0: float, y0: float
) -> None:
    """The hazard raster is read window by window, never as a whole.

    The raster is lazy and would take 1.6 GB in memory. A polygon, a line and
    a point in one corner may only cause reads of the cells around them.
    """
    n = 20_000
    data = xr.core.indexing.LazilyIndexedArray(_CountingArray((n, n)))
    hazard = xr.DataArray(
        xr.Variable(("y", "x"), data),
        coords={
            "y": y0 + n * res - res / 2 - np.arange(n) * res,
            "x": x0 + res / 2 + np.arange(n) * res,
        },
    ).rio.write_crs(crs)
    features = gpd.GeoDataFrame(
        geometry=[
            shapely.box(
                x0 + 1600.3 * res,
                y0 + 1600.2 * res,
                x0 + 1720.7 * res,
                y0 + 1700.9 * res,
            ),
            shapely.LineString(
                [
                    (x0 + 100.5 * res, y0 + 200.5 * res),
                    (x0 + 1900.2 * res, y0 + 260.1 * res),
                ]
            ),
            shapely.Point(x0 + 500.5 * res, y0 + 500.5 * res),
        ],
        crs=crs,
    )
    _CountingArray.cells_read.clear()
    out = VectorExposure(
        hazard,
        features,
        disable_progress=True,
        gridded=gridded,
        extract_strategy="feature-sequential",
    )[0]

    assert all(len(values) > 0 for values in out["values"])
    assert len(_CountingArray.cells_read) > 0
    # the largest read is one 2048 x 2048 block of the point sampling
    assert max(_CountingArray.cells_read) <= 2048 * 2048
    assert sum(_CountingArray.cells_read) < 0.02 * n * n


def _one_row_raster() -> xr.DataArray:
    """A raster of one row of five 100 m cells, without a stored transform.

    Returns:
        The raster.
    """
    return xr.DataArray(
        np.ones((1, 5), dtype="float32"),
        coords={"y": [50.0], "x": 50.0 + np.arange(5) * 100},
        dims=("y", "x"),
    ).rio.write_crs("EPSG:3035")


@pytest.mark.parametrize("gridded", [True, False])
def test_one_row_raster_without_transform_raises(gridded: bool) -> None:
    """One row gives no resolution, so an in-memory raster cannot be placed."""
    features = gpd.GeoDataFrame(
        geometry=[shapely.box(10, 10, 250, 100)], crs="EPSG:3035"
    )
    with pytest.raises(rioxarray.exceptions.OneDimensionalRaster):
        _overlay_raster_vector(
            _one_row_raster(),
            features,
            pyproj.CRS(3035),
            gridded=gridded,
            disable_progress=True,
        )


@pytest.mark.parametrize(
    "regrid",
    [
        lambda h: h.coarsen(x=2, y=2).mean(),
        lambda h: h.isel(x=slice(None, None, 2), y=slice(None, None, 2)),
    ],
    ids=["coarsened", "every-second-cell"],
)
def test_grid_changed_after_reading(tmp_path: Path, regrid: callable) -> None:
    """A raster regridded after reading is measured on its new grid, not the file's.

    The transform stored from the file still has 100 m cells, while the raster has
    200 m cells.
    """
    _small_raster("EPSG:28992").rio.to_raster(tmp_path / "hazard.tif")
    hazard = regrid(
        xr.open_dataset(tmp_path / "hazard.tif", engine="rasterio")["band_data"].sel(
            band=1
        )
    )
    polygon = shapely.box(1010, 1010, 2990, 2990)
    features = gpd.GeoDataFrame(
        {"object_type": ["house"]}, geometry=[polygon], crs="EPSG:28992"
    )
    out = VectorExposure(hazard, features, disable_progress=True)[0]
    assert np.sum(out["coverage"].iloc[0]) == pytest.approx(polygon.area)

    curves = pd.DataFrame({"house": [1.0, 1.0]}, index=[0.0, 10.0])
    damage = VectorScanner(
        hazard, features, curves, maxdam_path={"house": 2.0}, disable_progress=True
    )["damage"].iloc[0]
    assert damage == pytest.approx(2.0 * polygon.area)


@pytest.mark.parametrize("gridded", [True, False])
def test_one_row_raster_from_file(tmp_path: Path, gridded: bool) -> None:
    """A one-row raster read from file uses the transform stored in the file."""
    _one_row_raster().rio.write_transform(
        rasterio.Affine(100, 0, 0, 0, -100, 100)
    ).rio.to_raster(tmp_path / "hazard.tif")
    polygon = shapely.box(10, 10, 250, 100)
    features = gpd.GeoDataFrame(
        {"object_type": ["house"]}, geometry=[polygon], crs="EPSG:3035"
    )
    with rasterio.open(tmp_path / "hazard.tif") as src:
        for hazard in [tmp_path / "hazard.tif", src]:
            out, _, _ = VectorExposure(
                hazard, features, gridded=gridded, disable_progress=True
            )
            assert np.sum(out["coverage"].iloc[0]) == pytest.approx(polygon.area)


@pytest.mark.parametrize("band", [False, True])
@pytest.mark.parametrize("gridded", [True, False])
def test_custom_spatial_dimension_names(gridded: bool, band: bool) -> None:
    """Spatial dimensions with other names, set with rio.set_spatial_dims."""
    n = 50
    hazard = (
        xr.DataArray(
            np.ones((n, n), dtype="float32"),
            coords={
                "northing": 4950 - np.arange(n) * 100.0,
                "easting": 50 + np.arange(n) * 100.0,
            },
            dims=("northing", "easting"),
        )
        .rio.set_spatial_dims(x_dim="easting", y_dim="northing")
        .rio.write_crs("EPSG:3035")
    )
    if band:
        hazard = hazard.expand_dims(band=[1]).rio.set_spatial_dims(
            x_dim="easting", y_dim="northing"
        )
    features = gpd.GeoDataFrame(
        {"object_type": ["house", "house"]},
        geometry=[shapely.box(1000, 1000, 1300, 1200), shapely.Point(2050, 2050)],
        crs="EPSG:3035",
    )
    out, _, _ = VectorExposure(hazard, features, gridded=gridded, disable_progress=True)
    assert np.sum(out["coverage"].iloc[0]) == pytest.approx(300 * 200)
    assert list(out["values"].iloc[1]) == [1.0]


def test_metric_crs_without_epsg_code() -> None:
    """A projected CRS in metres without an EPSG code is not taken as lon/lat."""
    crs = rasterio.crs.CRS.from_proj4("+proj=laea +lat_0=52 +lon_0=10 +units=m")
    n = 50
    hazard = xr.DataArray(
        np.ones((n, n), dtype="float32"),
        coords={"y": 4950 - np.arange(n) * 100.0, "x": 50 + np.arange(n) * 100.0},
        dims=("y", "x"),
    ).rio.write_crs(crs)
    features = gpd.GeoDataFrame(
        geometry=[shapely.box(1000, 1000, 1300, 1200)], crs=hazard.rio.crs
    )
    out = _overlay_raster_vector(
        hazard, features, hazard.rio.crs, disable_progress=True
    )
    # covered area in m², not taken as lon/lat
    assert np.sum(out["coverage"].iloc[0]) == pytest.approx(300 * 200)


US_FOOT = 1200 / 3937  # metres per US survey foot


@pytest.mark.parametrize(
    "crs,expected",
    [
        ("EPSG:3035", 1.0),
        ("+proj=laea +lat_0=52 +lon_0=10 +units=m", 1.0),
        ("EPSG:2263", US_FOOT),  # New York Long Island, US survey feet
        ("+proj=tmerc +units=ft", 0.3048),
        ("+proj=tmerc +units=km", 1000.0),
        ("EPSG:7415", 1.0),  # compound: RD New + NAP height
    ],
)
def test_metres_per_unit(crs: str, expected: float) -> None:
    """Projected CRSs give metres per unit, also in feet and kilometres."""
    assert not _is_geographic(pyproj.CRS.from_user_input(crs))
    assert _metres_per_unit(pyproj.CRS.from_user_input(crs)) == pytest.approx(expected)


@pytest.mark.parametrize("crs", ["EPSG:4326", "OGC:CRS84", "EPSG:9518"])
def test_geographic_crs_has_no_metres_per_unit(crs: str) -> None:
    """Geographic CRSs, also 3D, are recognised; asking their unit length raises."""
    assert _is_geographic(pyproj.CRS.from_user_input(crs))
    with pytest.raises(ValueError, match="geographic"):
        _metres_per_unit(pyproj.CRS.from_user_input(crs))


def test_is_geographic_without_crs_raises() -> None:
    """A missing hazard CRS raises."""
    with pytest.raises(ValueError, match="no CRS"):
        _is_geographic(None)


def test_raster_hazard_in_feet() -> None:
    """On a raster in US survey feet, areas and lengths come out in m² and m."""
    hazard = _small_raster("EPSG:2263")  # 100 ft cells
    line = shapely.LineString([(1010, 1020), (1810, 1620)])  # 1000 ft
    features = gpd.GeoDataFrame(
        {"object_type": ["house", "road"]},
        geometry=[shapely.box(1030, 1040, 1330, 1240), line],  # 300 x 200 ft
        crs="EPSG:2263",
    )
    out, _, _ = VectorExposure(hazard, features, disable_progress=True)
    assert np.sum(out["coverage"].iloc[0]) == pytest.approx(300 * 200 * US_FOOT**2)
    assert np.sum(out["coverage"].iloc[1]) == pytest.approx(1000 * US_FOOT)


def test_vector_hazard_in_feet() -> None:
    """A vector hazard in US survey feet gives areas and lengths in m² and m."""
    x0, y0 = 985_000, 200_000  # Manhattan, in EPSG:2263 feet
    hazard = gpd.GeoDataFrame(
        {"band_data": [1.0]},
        geometry=[shapely.box(x0, y0, x0 + 5000, y0 + 5000)],
        crs="EPSG:2263",
    )
    line = shapely.LineString([(x0 + 1010, y0 + 1020), (x0 + 1810, y0 + 1620)])
    features = gpd.GeoDataFrame(
        geometry=[shapely.box(x0 + 1030, y0 + 1040, x0 + 1330, y0 + 1240), line],
        crs="EPSG:2263",
    )
    out = _overlay_vector_vector(hazard, features, disable_progress=True)
    # reprojected to UTM, whose scale differs from the state plane by < 0.1 %
    assert np.sum(out["coverage"].iloc[0]) == pytest.approx(
        300 * 200 * US_FOOT**2, rel=2e-3
    )
    assert np.sum(out["coverage"].iloc[1]) == pytest.approx(1000 * US_FOOT, rel=1e-3)


def test_hazard_without_crs_raises() -> None:
    """Hazard data without a CRS raises instead of assuming one."""
    hazard = xr.DataArray(
        np.ones((10, 10), dtype="float32"),
        coords={"y": 9.5 - np.arange(10.0), "x": 0.5 + np.arange(10.0)},
        dims=("y", "x"),
    )
    features = gpd.GeoDataFrame(geometry=[shapely.box(2, 2, 4, 4)], crs="EPSG:3035")
    with pytest.raises(ValueError, match="no CRS"):
        _overlay_raster_vector(hazard, features, hazard.rio.crs, disable_progress=True)

    hazard_vector = gpd.GeoDataFrame(
        {"band_data": [1.0]}, geometry=[shapely.box(0, 0, 10, 10)]
    )
    with pytest.raises(ValueError, match="no CRS"):
        _overlay_vector_vector(hazard_vector, features, disable_progress=True)


def _small_raster(crs: str | rasterio.crs.CRS = "EPSG:3035") -> xr.DataArray:
    """A 50 x 50 raster of ones with 100 m cells.

    Args:
        crs: CRS to write.

    Returns:
        The raster.
    """
    n = 50
    return xr.DataArray(
        np.ones((n, n), dtype="float32"),
        coords={"y": 4950 - np.arange(n) * 100.0, "x": 50 + np.arange(n) * 100.0},
        dims=("y", "x"),
    ).rio.write_crs(crs)


def test_exposure_without_crs_raises() -> None:
    """Exposure data without a CRS raises instead of being taken as the hazard CRS."""
    features = gpd.GeoDataFrame(geometry=[shapely.box(1000, 1000, 1300, 1200)])
    with pytest.raises(ValueError, match="Exposure data has no CRS"):
        _overlay_raster_vector(
            _small_raster(), features, pyproj.CRS(3035), disable_progress=True
        )


def test_exposure_in_other_custom_crs_is_reprojected() -> None:
    """Two custom CRSs without EPSG code are compared as CRSs, not by EPSG code."""
    hazard_crs = rasterio.crs.CRS.from_proj4("+proj=laea +lat_0=52 +lon_0=10 +units=m")
    exposure_crs = pyproj.CRS.from_proj4("+proj=laea +lat_0=52 +lon_0=10.01 +units=m")
    hazard = _small_raster(hazard_crs)
    polygon = gpd.GeoSeries([shapely.box(1000, 1000, 1300, 1200)], crs=hazard_crs)
    features = gpd.GeoDataFrame(geometry=polygon.to_crs(exposure_crs))
    out = _overlay_raster_vector(
        hazard, features, hazard.rio.crs, disable_progress=True
    )
    assert np.sum(out["coverage"].iloc[0]) == pytest.approx(300 * 200, rel=1e-3)


def test_unsupported_geometry_type_raises() -> None:
    """Geometry types that cannot be assessed are named in the error."""
    features = gpd.GeoDataFrame(
        geometry=[shapely.MultiPoint([(1000, 1000), (2000, 2000)])], crs="EPSG:3035"
    )
    with pytest.raises(ValueError, match="MultiPoint"):
        _overlay_raster_vector(
            _small_raster(), features, pyproj.CRS(3035), disable_progress=True
        )


def test_dataset_with_several_variables_raises() -> None:
    """The hazard variable must be chosen by the user, not guessed."""
    hazard = xr.Dataset({"depth": _small_raster(), "velocity": _small_raster()})
    features = gpd.GeoDataFrame(
        geometry=[shapely.box(1000, 1000, 1300, 1200)], crs="EPSG:3035"
    )
    with pytest.raises(ValueError, match="exactly one variable"):
        _overlay_raster_vector(
            hazard, features, pyproj.CRS(3035), disable_progress=True
        )


def test_raster_with_extra_dimension_raises() -> None:
    """A raster with several bands or time steps raises; one band is fine."""
    features = gpd.GeoDataFrame(
        geometry=[shapely.box(1000, 1000, 1300, 1200), shapely.Point(2050, 2050)],
        crs="EPSG:3035",
    )
    one_band = _small_raster().expand_dims(band=[1])
    out = _overlay_raster_vector(
        one_band, features, pyproj.CRS(3035), disable_progress=True
    )
    assert np.sum(out["coverage"].iloc[0]) == pytest.approx(300 * 200)
    assert list(out["values"].iloc[1]) == [1.0]

    two_bands = xr.concat([_small_raster(), _small_raster()], dim="band")
    with pytest.raises(ValueError, match="two-dimensional"):
        _overlay_raster_vector(
            two_bands, features, pyproj.CRS(3035), disable_progress=True
        )


def test_multiband_geotiff_raises(tmp_path: Path) -> None:
    """A GeoTIFF with several bands raises instead of using the first one."""
    xr.concat([_small_raster(), _small_raster()], dim="band").rio.to_raster(
        tmp_path / "hazard.tif"
    )
    features = gpd.GeoDataFrame(
        {"object_type": ["house"]},
        geometry=[shapely.box(1000, 1000, 1300, 1200)],
        crs="EPSG:3035",
    )
    with pytest.raises(ValueError, match="2 bands"):
        VectorExposure(tmp_path / "hazard.tif", features, disable_progress=True)


@pytest.mark.parametrize("source", ["reader", "warped_vrt"])
def test_open_rasterio_dataset_as_hazard(source: str) -> None:
    """An open rasterio dataset gives the same exposure as the file path.

    A WarpedVRT without a target CRS reads the same cells as the file.
    """
    hazard_path = KAMPEN / "hazard" / "1in100_inundation_map.tif"
    landuse = gpd.read_file(KAMPEN / "exposure" / "landuse.gpkg")
    area = shapely.box(189000, 507000, 191000, 509000)
    polygons = landuse[landuse.intersects(area)]
    features = gpd.GeoDataFrame(
        geometry=pd.concat(
            [polygons.geometry, polygons.representative_point()], ignore_index=True
        ),
        crs=landuse.crs,
    )
    features["object_type"] = "house"
    expected = VectorExposure(hazard_path, features, disable_progress=True)[0]
    assert expected["values"].map(len).sum() > 100

    with rasterio.open(hazard_path) as src:
        if source == "reader":
            out = VectorExposure(src, features, disable_progress=True)[0]
        else:
            with rasterio.vrt.WarpedVRT(src) as vrt:
                out = VectorExposure(vrt, features, disable_progress=True)[0]

    for column in ["values", "coverage"]:
        for got, want in zip(out[column], expected[column]):
            np.testing.assert_allclose(got, want, rtol=1e-12)


def test_rasterio_dataset_masks_nodata(tmp_path: Path) -> None:
    """Nodata cells of an open rasterio dataset are masked, as for the file path."""
    hazard = _small_raster()
    hazard[:, :25] = -9999  # left half is nodata
    hazard.rio.write_nodata(-9999, encoded=True, inplace=True)
    hazard.rio.to_raster(tmp_path / "hazard.tif")
    features = gpd.GeoDataFrame(
        {"object_type": ["house", "house"]},
        # a polygon across the nodata border, and a point in the nodata half
        geometry=[shapely.box(2000, 1000, 3000, 1200), shapely.Point(1050, 1050)],
        crs="EPSG:3035",
    )
    expected = VectorExposure(tmp_path / "hazard.tif", features, disable_progress=True)[
        0
    ]
    with rasterio.open(tmp_path / "hazard.tif") as src:
        assert src.nodata == -9999
        out = VectorExposure(src, features, disable_progress=True)[0]
    for column in ["values", "coverage"]:
        for got, want in zip(out[column], expected[column]):
            np.testing.assert_allclose(got, want)
    assert -9999 not in out["values"].iloc[0]
    assert out["values"].iloc[1] == []


def test_rasterio_dataset_scale_and_offset(tmp_path: Path) -> None:
    """Scale and offset of an open rasterio dataset are applied, as for the file path."""
    hazard = xr.DataArray(
        np.full((20, 20), 250, dtype="int16"),
        coords={"y": 1950 - np.arange(20) * 100.0, "x": 50 + np.arange(20) * 100.0},
        dims=("y", "x"),
    ).rio.write_crs("EPSG:3035")
    hazard.attrs.update(scale_factor=0.01, add_offset=0.5)
    hazard.rio.to_raster(tmp_path / "hazard.tif")
    features = gpd.GeoDataFrame(
        {"object_type": ["house", "house"]},
        geometry=[shapely.box(1000, 1000, 1300, 1200), shapely.Point(550, 550)],
        crs="EPSG:3035",
    )
    expected = VectorExposure(tmp_path / "hazard.tif", features, disable_progress=True)[
        0
    ]
    with rasterio.open(tmp_path / "hazard.tif") as src:
        assert (src.scales, src.offsets) == ((0.01,), (0.5,))
        out = VectorExposure(src, features, disable_progress=True)[0]
    for got, want in [(out, expected)]:
        assert np.allclose(got["values"].iloc[0], 3.0)
        assert np.allclose(want["values"].iloc[0], 3.0)
        assert got["values"].iloc[1] == pytest.approx([3.0])


def test_rasterio_dataset_is_read_as_opened(tmp_path: Path) -> None:
    """The dataset is read as opened: an overview level and a MemoryFile work."""
    _small_raster().rio.to_raster(tmp_path / "hazard.tif")
    with rasterio.open(tmp_path / "hazard.tif", "r+") as dst:
        dst.build_overviews([2])
    features = gpd.GeoDataFrame(
        {"object_type": ["house"]},
        geometry=[shapely.box(1000, 1000, 1400, 1200)],
        crs="EPSG:3035",
    )
    # overview level 0 has 200 m cells
    with rasterio.open(tmp_path / "hazard.tif", OVERVIEW_LEVEL=0) as src:
        out, _, _ = VectorExposure(src, features, disable_progress=True)
    assert len(out["coverage"].iloc[0]) == 2  # two 200 m cells
    assert np.sum(out["coverage"].iloc[0]) == pytest.approx(400 * 200)

    # a raster that only exists in memory
    with (
        rasterio.io.MemoryFile((tmp_path / "hazard.tif").read_bytes()) as memfile,
        memfile.open() as src,
    ):
        out, _, _ = VectorExposure(src, features, disable_progress=True)
    assert len(out["coverage"].iloc[0]) == 8  # eight 100 m cells
    assert np.sum(out["coverage"].iloc[0]) == pytest.approx(400 * 200)


def test_warped_vrt_reprojects() -> None:
    """A WarpedVRT to another CRS gives that CRS and the same exposed area."""
    hazard_path = KAMPEN / "hazard" / "1in100_inundation_map.tif"
    landuse = gpd.read_file(KAMPEN / "exposure" / "landuse.gpkg")
    polygons = landuse[landuse.intersects(shapely.box(189000, 507000, 191000, 509000))]
    features = gpd.GeoDataFrame(geometry=polygons.geometry.values, crs=landuse.crs)
    features["object_type"] = "house"

    def exposed_area(hazard: Path | rasterio.vrt.WarpedVRT) -> tuple:
        out, _, crs = VectorExposure(hazard, features, disable_progress=True)
        return crs, out["coverage"].map(np.sum).sum()

    _, expected = exposed_area(hazard_path)
    with (
        rasterio.open(hazard_path) as src,
        rasterio.vrt.WarpedVRT(src, crs="EPSG:32631") as vrt,
    ):
        crs, area = exposed_area(vrt)
    assert crs == rasterio.crs.CRS.from_epsg(32631)
    assert area == pytest.approx(expected, rel=1e-3)


def test_rasterio_dataset_is_read_lazily(monkeypatch: pytest.MonkeyPatch) -> None:
    """The DataArray around an open dataset reads only the cells that are indexed."""
    cells_read = []
    read = vector._RasterioBandArray._read

    def counting_read(self: vector._RasterioBandArray, key: tuple) -> np.ndarray:
        values = read(self, key)
        cells_read.append(values.size)
        return values

    monkeypatch.setattr(vector._RasterioBandArray, "_read", counting_read)
    with rasterio.open(KAMPEN / "hazard" / "1in100_inundation_map.tif") as src:
        full = src.read(1).astype("float32")
        hazard = vector._lazy_data_array(src)
        assert cells_read == []
        window = hazard.isel(x=slice(1000, 1010), y=slice(500, 505)).values
        assert cells_read == [50]
        np.testing.assert_array_equal(window, full[500:505, 1000:1010])
        # reversed, stepped and integer indexing
        np.testing.assert_array_equal(
            hazard.isel(x=slice(2000, 1000, -7), y=600).values,
            full[600, 2000:1000:-7],
        )
        np.testing.assert_array_equal(
            hazard.isel(x=1500, y=slice(None, None, 50)).values, full[::50, 1500]
        )


def test_multiband_rasterio_dataset_raises(tmp_path: Path) -> None:
    """An open rasterio dataset with several bands raises."""
    xr.concat([_small_raster(), _small_raster()], dim="band").rio.to_raster(
        tmp_path / "hazard.tif"
    )
    features = gpd.GeoDataFrame(
        {"object_type": ["house"]},
        geometry=[shapely.box(1000, 1000, 1300, 1200)],
        crs="EPSG:3035",
    )
    with (
        rasterio.open(tmp_path / "hazard.tif") as src,
        pytest.raises(ValueError, match="2 bands"),
    ):
        VectorExposure(src, features, disable_progress=True)


def test_missing_maximum_damage_raises() -> None:
    """Without maximum damage as argument or column, VectorScanner raises."""
    features = gpd.GeoDataFrame(
        {"object_type": ["house"]},
        geometry=[shapely.box(1000, 1000, 1300, 1200)],
        crs="EPSG:3035",
    )
    curves = pd.DataFrame({"house": [0.0, 1.0]}, index=[0.0, 2.0])
    with pytest.raises(ValueError, match="maximum damage"):
        VectorScanner(_small_raster(), features, curves, disable_progress=True)


def _cells_per_feature(out: gpd.GeoDataFrame) -> list[np.ndarray]:
    """Per feature, its (value, coverage) pairs in a fixed order.

    Args:
        out: Result of the overlay.

    Returns:
        One array of shape (cells, 2) per feature, sorted by value and coverage.
    """
    pairs = []
    for values, coverage in zip(out["values"], out["coverage"]):
        cells = np.column_stack([values, coverage]) if len(values) else np.empty((0, 2))
        pairs.append(cells[np.lexsort((cells[:, 1], cells[:, 0]))])
    return pairs


@pytest.mark.parametrize(
    "grid,x0,y0,nx,ny,cells_per_tile",
    [
        # Kampen flood, 5 m cells: 211 = 30 x 7 + 1 and 155 = 22 x 7 + 1, so the
        # last tile along each axis is one cell wide and one cell high
        ("flood", 1700, 1000, 211, 155, 7),
        # one cell per tile, in a part of Kampen with many features
        ("flood", 1680, 1240, 41, 31, 1),
        # Kampen windstorm, lon/lat cells of about 1.8 km: 41 and 31 cells
        ("windstorm", None, None, 41, 31, 2),
    ],
)
def test_small_tiles_give_the_same_result(
    grid: str, x0: int | None, y0: int | None, nx: int, ny: int, cells_per_tile: int
) -> None:
    """The test grids give the same result per feature in any tiling.

    The overlay is run without tiles, with the default tiles and with tiles of
    a few cells, for polygons, lines and points.
    """
    if grid == "flood":
        hazard = xr.open_dataset(
            KAMPEN / "hazard" / "1in100_inundation_map.tif", engine="rasterio"
        )["band_data"].sel(band=1)
    else:
        hazard = xr.open_dataset(KAMPEN / "hazard" / "windstorm.nc", engine="rasterio")
        # window around Kampen
        col = int(np.abs(hazard.x.values - 5.9).argmin()) - nx // 2
        row = int(np.abs(hazard.y.values - 52.55).argmin()) - ny // 2
        x0, y0 = col, row
    hazard = hazard.isel(x=slice(x0, x0 + nx), y=slice(y0, y0 + ny))
    bounds = gpd.GeoSeries([shapely.box(*hazard.rio.bounds())], crs=hazard.rio.crs)

    landuse = gpd.read_file(KAMPEN / "exposure" / "landuse.gpkg")
    roads = read_osm_data(KAMPEN / "exposure" / "kampen.osm.pbf", "roads")
    polygons = landuse[landuse.intersects(bounds.to_crs(landuse.crs).iloc[0])]
    lines = roads[roads.intersects(bounds.to_crs(roads.crs).iloc[0])].to_crs(
        landuse.crs
    )
    points = polygons.representative_point()
    features = gpd.GeoDataFrame(
        geometry=pd.concat(
            [polygons.geometry, lines.geometry, points], ignore_index=True
        ),
        crs=landuse.crs,
    )
    assert (features.geom_type == "MultiPolygon").sum() > 10
    assert (features.geom_type == "LineString").sum() > 10

    # the last tile along each axis is one cell wide and one cell high
    assert nx % cells_per_tile in (0, 1) and ny % cells_per_tile in (0, 1)
    assert cells_per_tile == 1 or (nx % cells_per_tile, ny % cells_per_tile) == (1, 1)

    resolution = abs(hazard.rio.resolution()[0])
    results = {
        name: _cells_per_feature(
            _overlay_raster_vector(
                hazard,
                features.copy(),
                hazard.rio.crs,
                disable_progress=True,
                **kwargs,
            )
        )
        for name, kwargs in {
            "no tiles": {"gridded": False},
            "default tiles": {"gridded": True},
            "small tiles": {"gridded": True, "tile_size": cells_per_tile * resolution},
        }.items()
    }
    reference = results.pop("no tiles")
    assert sum(len(cells) for cells in reference) > 100
    for name, result in results.items():
        for feature, (expected, got) in enumerate(zip(reference, result)):
            assert got.shape == expected.shape, (name, feature)
            np.testing.assert_allclose(got, expected, rtol=1e-9, err_msg=name)


def _lonlat_raster(
    lon0: float, lat0: float, n: int, res: float = 1 / 120, crs: str = "EPSG:4326"
) -> xr.DataArray:
    """A raster of ones with square cells of ``res`` degrees.

    Args:
        lon0: Western edge.
        lat0: Southern edge.
        n: Number of cells along each axis.
        res: Cell size in degrees.
        crs: CRS to write.

    Returns:
        The raster.
    """
    return xr.DataArray(
        np.ones((n, n), dtype="float32"),
        coords={
            "y": lat0 + n * res - res / 2 - np.arange(n) * res,
            "x": lon0 + res / 2 + np.arange(n) * res,
        },
        dims=("y", "x"),
    ).rio.write_crs(crs)


@pytest.mark.parametrize("gridded", [True, False])
@pytest.mark.parametrize("lat0", [-60.0, 52.5])
def test_bending_lines_match_their_geodesic_length(gridded: bool, lat0: float) -> None:
    """Lines that change direction are exposed for their geodesic length.

    Converting each cell with the direction of the first segment made an L-shaped
    line 38 % too long or 17 % too short at 52.5 degrees north, and a
    MultiLineString was converted with its first part only.
    """
    a = lat0 + 0.21
    lines = [
        shapely.LineString([(10.2, a), (10.2 + 1e-6, a + 1), (11.8, a + 1.001)]),
        shapely.LineString([(10.2, a), (11.8, a + 1e-6), (11.8 + 1e-6, a + 1)]),
        shapely.LineString(
            [(10.2 + 0.1 * i, a + 0.5 + 0.4 * np.sin(i / 2)) for i in range(17)]
        ),
        shapely.MultiLineString(
            [[(10.2, a), (10.25, a + 0.4)], [(10.6, a + 1.0), (11.8, a + 1.3)]]
        ),
    ]
    features = gpd.GeoDataFrame(geometry=lines, crs="EPSG:4326")
    out = _overlay_raster_vector(
        _lonlat_raster(10.0, lat0, 240),
        features,
        pyproj.CRS(4326),
        gridded=gridded,
        disable_progress=True,
    )
    geod = pyproj.Geod(ellps="WGS84")
    exposed = out["coverage"].apply(np.sum).to_numpy()
    expected = [geod.geometry_length(line) for line in lines]
    np.testing.assert_allclose(exposed, expected, rtol=1e-3)


def test_line_length_per_cell_is_geodesic() -> None:
    """Each cell gets the length of the line inside it, not an average.

    An east-west stretch of a line that starts going north gets the geodesic
    width of one cell in each cell it crosses.
    """
    res, lat0 = 1 / 120, 52.5
    y = lat0 + 0.5 + res / 3  # inside a row of cells, not on a border
    line = shapely.LineString([(10.2, lat0 + 0.1), (10.2 + 1e-6, y), (11.0, y + 1e-6)])
    out = _overlay_raster_vector(
        _lonlat_raster(10.0, lat0, 120),
        gpd.GeoDataFrame(geometry=[line], crs="EPSG:4326"),
        pyproj.CRS(4326),
        disable_progress=True,
    )
    cell_width = pyproj.Geod(ellps="WGS84").line_length([10.0, 10.0 + res], [y, y])
    lengths = np.asarray(out["coverage"].iloc[0])
    east_west = lengths[np.isclose(lengths, cell_width, rtol=0.01)]
    assert len(east_west) >= 90  # 0.8 degrees of 1/120 degree cells
    np.testing.assert_allclose(east_west, cell_width, rtol=1e-3)


def test_line_along_cell_border_is_counted_once() -> None:
    """A line on the border between two cells is exposed for its length once."""
    res, lat0 = 1 / 120, 52.5
    x = 10.0 + 60 * res  # a cell border
    line = shapely.LineString([(x, lat0 + 0.1), (x + 1e-9, lat0 + 0.8)])
    out = _overlay_raster_vector(
        _lonlat_raster(10.0, lat0, 120),
        gpd.GeoDataFrame(geometry=[line], crs="EPSG:4326"),
        pyproj.CRS(4326),
        disable_progress=True,
    )
    expected = pyproj.Geod(ellps="WGS84").geometry_length(line)
    assert np.sum(out["coverage"].iloc[0]) == pytest.approx(expected, rel=1e-4)


def test_lines_on_rotated_pole_grid_are_measured_in_real_lonlat() -> None:
    """On a rotated pole grid, line lengths are measured in real lon/lat."""
    rotated = pyproj.CRS.from_proj4(
        "+proj=ob_tran +o_proj=longlat +o_lon_p=0 +o_lat_p=39.25 +lon_0=18 "
        "+datum=WGS84 +no_defs"
    )
    line = shapely.LineString([(5.6, 52.3), (5.6, 52.8), (6.4, 52.8)])
    centre = gpd.GeoSeries([line], crs="EPSG:4326").to_crs(rotated).iloc[0].centroid
    hazard = _lonlat_raster(centre.x - 3, centre.y - 3, 55, res=0.11, crs=rotated)
    out, _, _ = VectorExposure(
        hazard,
        gpd.GeoDataFrame(geometry=[line], crs="EPSG:4326"),
        disable_progress=True,
    )
    expected = pyproj.Geod(ellps="WGS84").geometry_length(line)
    assert np.sum(out["coverage"].iloc[0]) == pytest.approx(expected, rel=1e-3)
