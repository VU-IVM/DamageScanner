"""Vector-based damage estimation functions for DamageScanner."""

import itertools
import warnings
from collections.abc import Iterator
from pathlib import Path, PurePath

import geopandas as gpd
import numpy as np
import pandas as pd
import pyproj
import rasterio
import rasterio.sample
import shapely
import xarray as xr
from exactextract import exact_extract
from pyproj import Geod
from shapely.geometry import LineString, Point
from tqdm import tqdm

from damagescanner.osm import read_osm_data


def _crs_is_meters(crs: pyproj.CRS) -> bool:
    """Check if a CRS uses meters as its unit.

    Returns:
        True if the CRS uses meters, False otherwise.
    """
    try:
        epsg_code = crs.to_epsg()
        if epsg_code is not None:
            return pyproj.CRS.from_epsg(epsg_code).axis_info[0].unit_name == "metre"
        else:
            # Fallback: check directly from the CRS axis info
            if crs.axis_info:
                return crs.axis_info[0].unit_name == "metre"
            return False
    except Exception:
        return False


def _ensure_list(x: None | float | np.ndarray | list) -> list:
    """
    Ensure a value is a Python list.

    Converts numpy arrays to lists, handles None and NaN values.

    Args:
        x: Input value (can be list, np.ndarray, None, float, or NaN).

    Returns:
        A Python list (empty if input was None/NaN).
    """
    if x is None:
        return []
    if isinstance(x, float) and np.isnan(x):
        return []
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, list):
        return x
    return []


def _convert_to_meters(feature: pd.Series) -> list[float]:
    """
    Convert coverage length to meters for each row with LineString geometries.

    Args:
        feature: A GeoSeries row containing geometry and coverage fields.

    Returns:
        Coverage values in meters.
    """
    line_string = feature.geometry

    # only continue if geometry is a line
    if line_string.geom_type not in ["LineString", "MultiLineString"]:
        return feature.coverage

    if line_string.geom_type == "MultiLineString":
        line_string = line_string.geoms[0]

    geod = Geod(ellps="WGS84")
    coverage_meters = []
    for cover in feature.coverage:
        new_for_length = LineString(
            [Point(line_string.coords[0]), line_string.interpolate(cover)]
        )
        coverage_meters.append(geod.geometry_length(new_for_length))

    return coverage_meters


def _get_cell_area_m2(
    features: gpd.GeoDataFrame, hazard_crs: pyproj.CRS, hazard_resolution: float
) -> float:
    """
    Estimate the area (m²) of a raster grid cell using the feature centroid and resolution.

    Args:
        features: Feature set used to center the buffer.
        hazard_crs: Hazard raster CRS.
        hazard_resolution: Hazard raster resolution (in degrees).

    Returns:
        Grid cell area in square meters.
    """
    geod = Geod(ellps="WGS84")

    asset_point = features.geometry.iloc[0]
    if features.crs is not None and features.crs != hazard_crs:
        asset_point = (
            gpd.GeoSeries([asset_point], crs=features.crs).to_crs(hazard_crs).iloc[0]
        )

    # geodesic area of one cell centred on the asset
    cell = asset_point.centroid.buffer(hazard_resolution / 2, cap_style="square")
    return abs(geod.geometry_area_perimeter(cell)[0])


def _iter_raster_tiles(
    hazard: xr.Dataset | xr.DataArray, tile_size: float
) -> Iterator[xr.Dataset | xr.DataArray]:
    """Yield tiles of about ``tile_size`` that together hold every cell once.

    Tiles are cut by array index, so neighbouring tiles share no cells. Tiles
    are at least two cells wide, because rioxarray needs two coordinates to
    derive the resolution.

    Args:
        hazard: Hazard raster.
        tile_size: Tile edge length in the units of the hazard CRS.

    Yields:
        Subsets of the hazard raster, one per tile.
    """

    def index_slices(dim: str, resolution: float) -> list[slice]:
        n_cells = hazard.sizes[dim]
        cells_per_tile = max(2, round(tile_size / abs(resolution)))
        chunks = np.array_split(np.arange(n_cells), max(1, n_cells // cells_per_tile))
        return [slice(chunk[0], chunk[-1] + 1) for chunk in chunks]

    res_x, res_y = hazard.rio.resolution()
    x_dim, y_dim = hazard.rio.x_dim, hazard.rio.y_dim
    for xs in index_slices(x_dim, res_x):
        for ys in index_slices(y_dim, res_y):
            # isel drops spatial dimension names set with rio.set_spatial_dims
            yield hazard.isel({x_dim: xs, y_dim: ys}).rio.set_spatial_dims(
                x_dim=x_dim, y_dim=y_dim
            )


def _remove_duplicates(df: pd.DataFrame) -> pd.DataFrame:
    """
    Merge the results of features that span several tiles.

    Tiles do not share cells, so the cell lists of one feature can be concatenated.

    Args:
        df: DataFrame of list columns, possibly with repeated index entries.

    Returns:
        DataFrame with one row per feature.
    """
    duplicated = df.index.duplicated(keep=False)
    merged = (
        df[duplicated]
        .groupby(level=0)
        .agg(lambda cells: list(itertools.chain.from_iterable(cells)))
    )
    return pd.concat([df[~duplicated], merged]).sort_index()


def _reproject(
    hazard: xr.Dataset | xr.DataArray,
    features: gpd.GeoDataFrame,
    hazard_crs: pyproj.CRS,
) -> tuple[xr.Dataset | xr.DataArray, gpd.GeoDataFrame, str]:
    """
    Reproject features to match hazard CRS. Also infers a suitable UTM CRS.

    Args:
        hazard: Hazard dataset.
        features: Exposure features.
        hazard_crs: Coordinate system of hazard layer.

    Returns:
        tuple: (hazard, reprojected_features, approximate_crs)
    """
    bounds = features.total_bounds

    bbox = shapely.box(bounds[0], bounds[1], bounds[2], bounds[3])

    centre_point = bbox.centroid
    lat = shapely.get_y(centre_point)
    lon = shapely.get_x(centre_point)

    # formula below based on :https://gis.stackexchange.com/a/190209/80697

    approximate_crs = "EPSG:" + str(
        int(32700 - np.round((45 + lat) / 90, 0) * 100 + np.round((183 + lon) / 6, 0))
    )

    # reproject if needed

    if hazard_crs.to_epsg() == features.crs.to_epsg():
        return hazard, features, approximate_crs

    else:
        features = features.to_crs(hazard_crs)
        return hazard, features, approximate_crs


def _sample_points(
    hazard: xr.Dataset | xr.DataArray, points: gpd.GeoSeries, block_size: int = 2048
) -> np.ndarray:
    """
    Get the hazard value of the cell that holds each point.

    The raster is read one block at a time, so it does not have to fit in memory.

    Args:
        hazard: Hazard raster with one variable.
        points: Point geometries in the hazard CRS.
        block_size: Edge length of the blocks that are read, in cells.

    Returns:
        Hazard value per point, NaN for points outside the raster.
    """
    if isinstance(hazard, xr.Dataset):
        (hazard,) = hazard.data_vars.values()
    x_dim, y_dim = hazard.rio.x_dim, hazard.rio.y_dim
    hazard = hazard.squeeze([d for d in hazard.dims if d not in (x_dim, y_dim)])

    cols, rows = ~hazard.rio.transform() * (points.x.values, points.y.values)
    cols, rows = np.floor(cols).astype(int), np.floor(rows).astype(int)
    values = np.full(len(points), np.nan)
    inside = np.flatnonzero(
        (cols >= 0)
        & (cols < hazard.sizes[x_dim])
        & (rows >= 0)
        & (rows < hazard.sizes[y_dim])
    )

    block = (rows[inside] // block_size) * (hazard.sizes[x_dim] // block_size + 1) + (
        cols[inside] // block_size
    )
    order = np.argsort(block)
    for points_in_block in np.split(
        inside[order], np.flatnonzero(np.diff(block[order])) + 1
    ):
        if len(points_in_block) == 0:
            continue
        row0 = rows[points_in_block[0]] // block_size * block_size
        col0 = cols[points_in_block[0]] // block_size * block_size
        window = (
            hazard.isel(
                {
                    y_dim: slice(row0, row0 + block_size),
                    x_dim: slice(col0, col0 + block_size),
                }
            )
            .transpose(y_dim, x_dim)
            .values
        )
        values[points_in_block] = window[
            rows[points_in_block] - row0, cols[points_in_block] - col0
        ]
    return values


def _extract(
    hazard: xr.Dataset | xr.DataArray,
    features: gpd.GeoDataFrame,
    geographic: bool,
    strategy: str,
) -> pd.DataFrame:
    """
    Extract the cells covered by each feature with exactextract.

    On geographic rasters the coverage of polygons is the covered area in m²
    (spherical cell area). For lines, coverage is the length in each cell.

    Args:
        hazard: Hazard raster.
        features: Polygon and line features.
        geographic: Whether the hazard CRS is geographic.
        strategy: exactextract strategy.

    Returns:
        DataFrame with `coverage` and `values` lists, indexed like `features`.
    """
    ops = ["coverage", "values"]
    if geographic:
        ops.append("area_m2=coverage(coverage_weight=area_spherical_m2)")
    result = exact_extract(
        hazard, features[["geometry"]], ops, output="pandas", strategy=strategy
    )
    result.index = features.index
    if geographic:
        is_polygon = features.geom_type.isin(["Polygon", "MultiPolygon"])
        result.loc[is_polygon, "coverage"] = result.loc[is_polygon, "area_m2"]
        result = result.drop(columns="area_m2")
    return result


def _overlay_raster_vector(
    hazard: xr.Dataset | xr.DataArray | rasterio.DatasetReader,
    features: gpd.GeoDataFrame,
    hazard_crs: pyproj.CRS,
    gridded: bool = True,
    disable_progress: bool = False,
    extract_strategy: str = "raster-sequential",
    return_full: bool = True,
) -> gpd.GeoDataFrame:
    """
    Overlay raster hazard data on vector exposure features.

    Args:
        hazard: Raster hazard layer.
        features: Vector exposure features.
        hazard_crs: CRS of hazard data.
        gridded: Whether to process in spatial chunks.
        disable_progress: Disable tqdm progress bar.
        extract_strategy: exactextract strategy - "feature-sequential" or "raster-sequential".
        return_full: Whether to return all features, even those with no hazard intersection.

    Returns:
        Exposure features with added `coverage` and `values`.
    """
    # make sure the hazard data has a crs
    if hazard_crs.to_epsg() is None:
        RuntimeWarning(
            "Hazard crs is not correctly defined. We will now assume it is EPSG:4326"
        )
        hazard = hazard.rio.write_crs("EPSG:4326")
        hazard_crs = pyproj.CRS.from_epsg(4326)

    # rioxarray keeps the transform of the file it was read from, which no longer
    # fits the coordinates after operations such as sortby
    if isinstance(hazard, (xr.Dataset, xr.DataArray)):
        if min(hazard.sizes[hazard.rio.x_dim], hazard.sizes[hazard.rio.y_dim]) > 1:
            hazard = hazard.rio.write_transform(hazard.rio.transform(recalc=True))
        else:
            # one coordinate gives no resolution: this raises unless the raster
            # has a stored transform
            hazard.rio.resolution()

    area_and_line_objects = features.geom_type.isin(
        ["Polygon", "MultiPolygon", "LineString", "MultiLineString"]
    )

    point_objects = features.geom_type == "Point"

    # make sure they are both in the same coordinate system
    hazard, features, approximate_crs = _reproject(hazard, features, hazard_crs)

    # Check if the exposure data contains any area or line objects
    assert area_and_line_objects.sum() + point_objects.sum() == len(features)

    if point_objects.sum() > 0:
        # if hazard data is a rasterio object:
        if isinstance(hazard, rasterio.io.DatasetReader):
            values = np.array(
                [
                    value[0]
                    for value in rasterio.sample.sample_gen(
                        hazard,
                        [
                            (point.x, point.y)
                            for point in features[point_objects].geometry
                        ],
                    )
                ]
            )

        else:
            values = _sample_points(hazard, features[point_objects].geometry)

        # Convert values to lists directly (to match polygon/line format)
        values_as_lists = [[v] if v > 0 else [] for v in values]
        coverage_as_lists = [[1] if v > 0 else [] for v in values]

        # Initialize columns as object dtype if they don't exist
        if "values" not in features.columns:
            features["values"] = pd.Series(
                [None] * len(features), index=features.index, dtype=object
            )
        if "coverage" not in features.columns:
            features["coverage"] = pd.Series(
                [None] * len(features), index=features.index, dtype=object
            )

        # Convert to object dtype to hold lists
        features["values"] = features["values"].astype(object)
        features["coverage"] = features["coverage"].astype(object)

        # Assign using a temporary Series with matching index
        point_idx = features.index[point_objects]
        features.loc[point_idx, "values"] = pd.Series(
            values_as_lists, index=point_idx
        ).values
        features.loc[point_idx, "coverage"] = pd.Series(
            coverage_as_lists, index=point_idx
        ).values

    geographic = not _crs_is_meters(hazard_crs)

    if not gridded:
        if area_and_line_objects.sum() > 0:
            values_and_coverage_per_area_and_line_object = _extract(
                hazard,
                features[area_and_line_objects],
                geographic,
                extract_strategy,
            )

            # Initialize columns as object dtype if they don't exist
            if "values" not in features.columns:
                features["values"] = pd.Series(
                    [None] * len(features), index=features.index, dtype=object
                )
            if "coverage" not in features.columns:
                features["coverage"] = pd.Series(
                    [None] * len(features), index=features.index, dtype=object
                )

            features.loc[area_and_line_objects, "coverage"] = (
                values_and_coverage_per_area_and_line_object["coverage"]
            )
            features.loc[area_and_line_objects, "values"] = (
                values_and_coverage_per_area_and_line_object["values"]
            )

    elif gridded:
        if area_and_line_objects.sum() > 0:
            if _crs_is_meters(hazard_crs):
                grid_cell_size = 50000  # in meters
            else:
                grid_cell_size = 0.5  # in degrees

            collect_overlay = []
            tiles = list(_iter_raster_tiles(hazard, grid_cell_size))
            for subset_hazard in tqdm(
                tiles,
                desc="Overlay raster with vector",
                disable=disable_progress,
            ):
                sub_bbox = shapely.box(*subset_hazard.rio.bounds())

                candidate_idx = features.sindex.query(sub_bbox, predicate="intersects")
                subset_features = features.iloc[candidate_idx]
                subset_features = subset_features[
                    subset_features.geom_type.isin(
                        ["Polygon", "MultiPolygon", "LineString", "MultiLineString"]
                    )
                ]
                if len(subset_features) == 0:
                    continue

                collect_overlay.append(
                    _extract(
                        subset_hazard, subset_features, geographic, extract_strategy
                    )
                )

            if len(collect_overlay) == 0:
                df: pd.DataFrame = pd.DataFrame(
                    columns=["coverage", "values"], dtype=object
                )
            else:
                df: pd.DataFrame = pd.concat(collect_overlay).sort_index()

            # remove duplicates
            df_no_duplicates = _remove_duplicates(df)

            ## add features to the original features
            features.loc[df_no_duplicates.index, "coverage"] = df_no_duplicates[
                "coverage"
            ]

            features.loc[df_no_duplicates.index, "values"] = df_no_duplicates["values"]

    # Sometimes, with large datasets, a feature may have been excluded from the bbox
    # this has resulted in a null value for the coverage and values. We remove these features.
    if not return_full:
        features = features[~features["values"].isnull()]

        # only keep features with values
        features = features[features["values"].apply(lambda x: len(x) > 0)]

    else:
        # If we return all features, ensure values and coverage are at least empty lists
        features["values"] = features["values"].apply(_ensure_list)
        features["coverage"] = features["coverage"].apply(_ensure_list)

    # convert line coverage to meters, only do this if the crs is not in meters
    if geographic:
        tqdm.pandas(desc="convert coverage to meters", disable=disable_progress)

        features.loc[:, "coverage"] = features.progress_apply(
            lambda feature: _convert_to_meters(feature), axis=1
        )

    return features


def _overlay_vector_vector(
    hazard: gpd.GeoDataFrame,
    features: gpd.GeoDataFrame,
    hazard_value_col: str = "band_data",
    gridded: bool = False,
    disable_progress: bool = False,
    return_full: bool = True,
) -> gpd.GeoDataFrame:
    """
    Overlay a vector hazard layer onto vector exposure features.

    Args:
        hazard: Hazard vector features with geometry and value column.
        features: Exposure vector features.
        hazard_value_col: Column name in hazard containing intensity values.
        gridded: Chunk processing toggle (not yet implemented).
        disable_progress: Disable tqdm progress bar.
        return_full: Whether to return all features, even those with no hazard intersection.

    Returns:
        Features with added `coverage` and `values` columns.
    """
    # Store original CRS for later conversion
    original_crs = features.crs

    # Make sure the hazard data has a crs
    if hazard.crs is None or hazard.crs.to_epsg() is None:
        warnings.warn(
            "Hazard CRS is not correctly defined. We will now assume it is EPSG:4326"
        )
        hazard = hazard.set_crs("EPSG:4326")  # ty:ignore[invalid-assignment]

    hazard_crs = hazard.crs

    # Reproject features to match hazard CRS if needed
    if features.crs != hazard_crs:
        features = features.to_crs(hazard_crs)

    # Reproject both to a metric CRS for accurate area/length calculations
    if not _crs_is_meters(hazard_crs):
        # Use a common metric CRS (EPSG:3035 for Europe, or estimate from centroid)
        centroid = features.geometry.union_all().centroid
        utm_zone = int((centroid.x + 180) / 6) + 1
        hemisphere = "north" if centroid.y >= 0 else "south"
        metric_crs = (
            f"EPSG:{32600 + utm_zone if hemisphere == 'north' else 32700 + utm_zone}"
        )

        hazard_metric = hazard.to_crs(metric_crs)
        features_metric = features.to_crs(metric_crs)
    else:
        hazard_metric = hazard
        features_metric = features
        metric_crs = hazard_crs

    # Identify geometry types
    area_objects = features_metric.geom_type.isin(["Polygon", "MultiPolygon"])
    line_objects = features_metric.geom_type.isin(["LineString", "MultiLineString"])
    point_objects = features_metric.geom_type == "Point"

    area_and_line_objects = area_objects | line_objects

    # Initialize columns as object dtype to hold lists
    features["values"] = pd.Series(
        [None] * len(features), index=features.index, dtype=object
    )
    features["coverage"] = pd.Series(
        [None] * len(features), index=features.index, dtype=object
    )

    # Build spatial index for hazard
    hazard_tree = shapely.STRtree(hazard_metric.geometry.values)

    # Handle point objects
    if point_objects.sum() > 0:
        point_indices = features_metric[point_objects].index

        for idx in tqdm(
            point_indices,
            desc="Overlay points with vector hazard",
            disable=disable_progress,
        ):
            point_geom = features_metric.loc[idx, "geometry"]

            # Find hazard features containing this point
            candidate_idx = hazard_tree.query(point_geom, predicate="intersects")

            if len(candidate_idx) > 0:
                # Get the hazard values at this point
                hazard_values = hazard_metric.iloc[candidate_idx][
                    hazard_value_col
                ].values
                # Filter out NaN and zero values
                valid_mask = ~np.isnan(hazard_values) & (hazard_values > 0)
                hazard_values = hazard_values[valid_mask].tolist()

                if len(hazard_values) > 0:
                    features.at[idx, "values"] = hazard_values
                    features.at[idx, "coverage"] = [1.0] * len(hazard_values)
                else:
                    features.at[idx, "values"] = []
                    features.at[idx, "coverage"] = []
            else:
                features.at[idx, "values"] = []
                features.at[idx, "coverage"] = []

    # Handle area and line objects
    if area_and_line_objects.sum() > 0:
        area_line_indices = features_metric[area_and_line_objects].index

        for idx in tqdm(
            area_line_indices,
            desc="Overlay areas/lines with vector hazard",
            disable=disable_progress,
        ):
            feature_geom = features_metric.loc[idx, "geometry"]
            is_line = features_metric.loc[idx, "geometry"].geom_type in [
                "LineString",
                "MultiLineString",
            ]

            # Find candidate hazard features
            candidate_idx = hazard_tree.query(feature_geom, predicate="intersects")

            if len(candidate_idx) == 0:
                features.at[idx, "values"] = []
                features.at[idx, "coverage"] = []
                continue

            # Get intersecting hazard features
            candidate_hazards = hazard_metric.iloc[candidate_idx]

            values_list = []
            coverage_list = []

            for h_idx in candidate_hazards.index:
                h_geom = candidate_hazards.loc[h_idx, "geometry"]
                h_value = candidate_hazards.loc[h_idx, hazard_value_col]

                # Skip NaN or zero hazard values
                if pd.isna(h_value) or h_value <= 0:
                    continue

                # Calculate actual intersection
                try:
                    intersection = shapely.intersection(feature_geom, h_geom)
                except Exception:
                    continue

                if intersection.is_empty:
                    continue

                # Calculate coverage (length for lines, area for polygons) in meters
                if is_line:
                    coverage = shapely.length(intersection)
                else:
                    coverage = shapely.area(intersection)

                if coverage > 0:
                    values_list.append(float(h_value))
                    coverage_list.append(float(coverage))

            features.at[idx, "values"] = values_list
            features.at[idx, "coverage"] = coverage_list

    # Remove features with no values
    if not return_full:
        features = features[~features["values"].isnull()]
        features = features[features["values"].apply(lambda x: len(x) > 0)]
    else:
        # If we return all features, ensure values and coverage are at least empty lists
        features["values"] = features["values"].apply(
            lambda x: x if x is not None else []
        )
        features["coverage"] = features["coverage"].apply(
            lambda x: x if x is not None else []
        )

    # Restore original CRS
    if features.crs != original_crs:
        features = features.to_crs(original_crs)

    return features


def _estimate_damage(
    features: gpd.GeoDataFrame,
    curves: pd.DataFrame,
    object_col: str,
    cell_area_m2: float,
) -> gpd.GeoDataFrame:
    """
    Estimate total damage per asset using vulnerability curves.

    Args:
        features: Exposure with hazard info.
        curves: Vulnerability curve per asset type.
        object_col: Name of the object type column.
        cell_area_m2: Area per grid cell in m² (for polygons).

    Features whose object type has no curve in ``curves`` get NaN damage,
    not 0, which is the damage of an asset that is exposed but undamaged.

    Returns:
        Exposure data with added `damage` column.
    """
    applicable = features[object_col].isin(curves.columns)
    damage = pd.Series(np.nan, index=features.index, dtype=float)
    if applicable.any():
        damage[applicable] = features[applicable].progress_apply(
            lambda _object: _get_damage_per_object(
                _object, curves, object_col, cell_area_m2
            ),
            axis=1,
        )
    features["damage"] = damage

    return features


def _get_damage_per_object(
    asset: pd.Series, curves: pd.DataFrame, object_col: str, cell_area_m2: float
) -> float:
    """
    Compute damage for a single asset using interpolated vulnerability.

    Args:
        asset: Single feature with geometry, values, object_type.
        curves: Vulnerability curves.
        object_col: Name of the object type column in asset and curves.
        cell_area_m2: Cell area in square meters.

    Returns:
        Estimated damage value.

    Raises:
        ValueError: If geometry type is unsupported or if object type is not in curves.
    """
    if asset.geometry.geom_type in ("Polygon", "MultiPolygon"):
        coverage = np.array(asset["coverage"]) * cell_area_m2
    elif asset.geometry.geom_type in ("LineString", "MultiLineString"):
        coverage = asset["coverage"]
    elif asset.geometry.geom_type in ("Point"):
        coverage = 1
    else:
        raise ValueError(f"Geometry type {asset.geometry.geom_type} not supported")

    return (
        np.sum(
            np.interp(asset["values"], curves.index, curves[asset[object_col]].values)
            * coverage
        )
        * asset["maximum_damage"]
    )


def VectorExposure(
    hazard_file: Path
    | xr.Dataset
    | xr.DataArray
    | rasterio.DatasetReader
    | gpd.GeoDataFrame,
    feature_file: Path | gpd.GeoDataFrame | pd.DataFrame | str,
    asset_type: str | None = "roads",
    object_col: str = "object_type",
    hazard_value_col: str = "band_data",
    disable_progress: bool = False,
    gridded: bool = True,
    extract_strategy: str = "raster-sequential",
    return_full: bool = True,
) -> tuple[gpd.GeoDataFrame, str, pyproj.CRS | None, float | None]:
    """
    Load and overlay vector or raster hazard with vector exposure data.

    Args:
        hazard_file: Hazard input.
        feature_file: Exposure input.
        asset_type: Infrastructure category (only for OSM).
        object_col: Name of the object type column.
        hazard_value_col: Column name in vector hazard containing intensity values.
        disable_progress: Whether to suppress progress bars.
        gridded: Whether to process in spatial chunks.
        extract_strategy: exactextract strategy - "feature-sequential" or "raster-sequential".
        return_full: Whether to return all features, even those with no hazard intersection.

    Returns:
        tuple: (features, object_col, hazard_crs, cell_area_m2)

    Raises:
        ValueError: If input files are not in expected formats or if geometry types are unsupported.
    """
    # load exposure data
    if isinstance(feature_file, Path):
        # if exposure_file is a shapefile, geopackage or parquet file
        if feature_file.suffix in [".shp", ".gpkg"]:
            features = gpd.read_file(feature_file)
        elif feature_file.suffix == ".parquet":
            features = gpd.read_parquet(feature_file)
        # if exposure_file is an osm.pbf file
        elif feature_file.suffix == ".pbf":
            if asset_type is None:
                raise ValueError(
                    "When using an OSM file as exposure, you need to specify the asset type (e.g. 'roads' or 'buildings')"
                )
            features = read_osm_data(feature_file, asset_type)
        else:
            raise ValueError(
                "exposure data should either be a shapefile, geopackage, parquet or osm.pbf file"
            )

    elif isinstance(feature_file, (gpd.GeoDataFrame, pd.DataFrame)):
        features = gpd.GeoDataFrame(feature_file.copy())

    else:
        raise ValueError(
            "exposure data should either be a shapefile, geopackage, parquet or osm.pbf file"
        )

    if len(features) == 0:
        hazard_crs = None
        cell_area_m2 = None
        return features, object_col, hazard_crs, cell_area_m2

    # load hazard data
    if isinstance(hazard_file, PurePath):
        if hazard_file.suffix in [".tif", ".tiff", ".nc"]:
            hazard = xr.open_dataset(hazard_file, engine="rasterio")
            if hazard_file.suffix in (".tif", ".tiff"):
                assert hazard.band.size == 1, (
                    "Hazard data should only contain one band. If you have multiple bands, please select one band using the `band` argument."
                )
                hazard = hazard["band_data"].sel(band=1)
            hazard_crs = hazard.rio.crs

            # check if crs is already in meters
            if _crs_is_meters(hazard_crs):
                cell_area_m2: int | float = abs(
                    (hazard.x[1].values - hazard.x[0].values)
                    * (hazard.y[0].values - hazard.y[1].values)
                )
            else:
                cell_area_m2 = 1  # polygon coverage is already in m²

        elif hazard_file.suffix in [".shp", ".gpkg"]:
            hazard = gpd.read_file(hazard_file)
            hazard_crs = hazard.crs
            cell_area_m2 = 1  # For vector hazards, coverage is already in meters
        elif hazard_file.suffix == ".parquet":
            hazard = gpd.read_parquet(hazard_file)
            hazard_crs = hazard.crs
            cell_area_m2 = 1  # For vector hazards, coverage is already in meters
        else:
            raise ValueError(
                "hazard data should either be a geotiff, netcdf, shapefile, geopackage or parquet file"
            )
    elif isinstance(hazard_file, rasterio.io.DatasetReader):
        hazard = hazard_file.copy()
        hazard_crs = hazard.crs
        cell_area_m2 = _get_cell_area_m2(
            features, hazard_crs, abs(hazard.rio.resolution()[0])
        )
    elif isinstance(hazard_file, (xr.Dataset, xr.DataArray)):
        hazard = hazard_file.copy()
        hazard_crs = hazard.rio.crs

        # check if crs is already in meters
        if _crs_is_meters(hazard_crs):
            cell_area_m2: float | int = abs(
                (hazard.x[1].values - hazard.x[0].values)
                * (hazard.y[0].values - hazard.y[1].values)
            )
        else:
            cell_area_m2 = 1  # polygon coverage is already in m²

    elif isinstance(hazard_file, gpd.GeoDataFrame):
        hazard = hazard_file.copy()
        hazard_crs = hazard.crs
        cell_area_m2 = 1  # For vector hazards, coverage is already in meters
    else:
        raise ValueError(
            f"Hazard should be a raster or GeoDataFrame object, {type(hazard_file)} given"
        )

    # Run exposure overlay
    if isinstance(hazard, (rasterio.io.DatasetReader, xr.Dataset, xr.DataArray)):
        features = _overlay_raster_vector(
            hazard,
            features,
            hazard_crs,
            disable_progress=disable_progress,
            gridded=gridded,
            extract_strategy=extract_strategy,
            return_full=return_full,
        )

    elif isinstance(hazard, gpd.GeoDataFrame):
        features = _overlay_vector_vector(
            hazard,
            features,
            hazard_value_col=hazard_value_col,
            gridded=gridded,
            disable_progress=disable_progress,
            return_full=return_full,
        )

    return features, object_col, hazard_crs, cell_area_m2


def VectorScanner(
    hazard_file: Path | xr.Dataset | xr.DataArray | gpd.GeoDataFrame | str,
    feature_file: Path | gpd.GeoDataFrame | str,
    curve_path: Path | pd.DataFrame | str,
    maxdam_path: Path | pd.DataFrame | dict | None = None,
    asset_type: str | None = None,
    multi_curves: dict = dict(),
    object_col: str = "object_type",
    hazard_value_col: str = "band_data",
    disable_progress: bool = False,
    gridded: bool = True,
    extract_strategy: str = "raster-sequential",
    return_full: bool = True,
) -> gpd.GeoDataFrame:
    """
    Perform vector-based direct damage assessment using hazard and exposure layers.

    Args:
        hazard_file: Hazard input.
        feature_file: Exposure input.
        curve_path: Vulnerability curve(s).
        maxdam_path: Maximum damage values.
        asset_type: Infrastructure class (only for OSM).
        multi_curves: Multiple curve sets, as {curve_id: DataFrame}. Each DataFrame
            only needs columns for the object types that curve set applies to;
            other object types get NaN in that curve set's damage column.
        object_col: Column name with object type.
        hazard_value_col: Column name in vector hazard containing intensity values.
        disable_progress: Whether to suppress progress bars.
        gridded: Whether to process in spatial chunks.
        extract_strategy: exactextract strategy - "feature-sequential" or "raster-sequential".
        return_full: Whether to return all features, even those with no hazard intersection.

    Returns:
        Exposure data with calculated damages.

    Raises:
        ValueError: If input files are of unsupported formats or if geometry types are not supported.
        KeyError: If object types in exposure are not covered by maximum damage data.
    """
    if isinstance(feature_file, str):
        feature_file = Path(feature_file)
    if isinstance(hazard_file, str):
        hazard_file = Path(hazard_file)
    if isinstance(curve_path, str):
        curve_path = Path(curve_path)
    if isinstance(maxdam_path, str):
        maxdam_path = Path(maxdam_path)

    # Load hazard and exposure data, and perform the overlay
    features: gpd.GeoDataFrame
    features, object_col, hazard_crs, cell_area_m2 = VectorExposure(
        hazard_file=hazard_file,
        feature_file=feature_file,
        asset_type=asset_type,
        object_col=object_col,
        hazard_value_col=hazard_value_col,
        disable_progress=disable_progress,
        gridded=gridded,
        extract_strategy=extract_strategy,
        return_full=return_full,
    )

    if len(features) == 0:
        return features

    # Load curves
    if isinstance(curve_path, pd.DataFrame):
        curves = curve_path.copy()
    elif isinstance(curve_path, np.ndarray):
        raise ValueError(
            "For the vector-based approach we use a pandas DataFrame, not a Numpy Array"
        )
    elif curve_path.parts[-1].endswith(".csv"):
        curves = pd.read_csv(curve_path, index_col=[0])

    # Load maximum damages
    if isinstance(maxdam_path, PurePath) and maxdam_path.parts[-1].endswith(".csv"):
        maxdam = pd.read_csv(maxdam_path)
        maxdam = dict(zip(maxdam[object_col], maxdam["damage"]))
    elif isinstance(maxdam_path, pd.DataFrame):
        maxdam = dict(zip(maxdam_path[object_col], maxdam_path["damage"]))
    elif isinstance(maxdam_path, np.ndarray):
        if not isinstance(maxdam_path, np.ndarray) or maxdam_path.shape[1] != 2:
            raise ValueError(
                "If maximum damage is provided as a numpy array, it should be a 2D array with two columns: object type and damage value."
            )
        maxdam = dict(zip(maxdam_path[:, 0], maxdam_path[:, 1]))  # ty:ignore[invalid-argument-type]
    elif isinstance(maxdam_path, dict):
        maxdam = maxdam_path

    # remove features that are not part of this object type
    # Only filter by asset_type when using OSM data
    # is_osm_data = isinstance(feature_file, PurePath) and feature_file.suffix == ".pbf"

    # if is_osm_data and asset_type is not None and asset_type in DICT_CIS_VULNERABILITY_FLOOD.keys():
    #     unique_objects_in_asset_type = list(
    #         DICT_CIS_VULNERABILITY_FLOOD[asset_type].keys()
    #     )
    #     features = features[features[object_col].isin(unique_objects_in_asset_type)]

    # connect maxdam to exposure
    if maxdam_path is None:
        assert "maximum_damage" in features.columns, (
            "If maximum_damage is not provided as argument, maximum damage must be provided in the exposure data."
        )
    else:
        try:
            features["maximum_damage"] = features.apply(
                lambda x: maxdam[x[object_col]], axis=1
            )
        except KeyError:
            missing_object_types = [
                i for i in features[object_col].unique() if i not in maxdam.keys()
            ]
            raise KeyError(
                f"Not all object types in the exposure are included in the maximum damage file: {missing_object_types}"
            )

    tqdm.pandas(desc="Calculating damage", disable=disable_progress)

    # Check curve coverage of the object types in the exposure
    object_types = set(features[object_col].dropna().unique())
    if not multi_curves:
        missing = sorted(object_types - set(curves.columns), key=str)
        if missing:
            raise KeyError(
                f"Not all object types in the exposure have a vulnerability curve: {missing}"
            )
    else:
        # a curve set only needs curves for the object types it applies to
        covered = set().union(*(set(c.columns) for c in multi_curves.values()))
        uncovered = sorted(object_types - covered, key=str)
        if uncovered:
            warnings.warn(
                f"These object types have no curve in any curve set and get NaN damage: {uncovered}"
            )

    # Calculate damage
    if not multi_curves:
        features: gpd.GeoDataFrame = _estimate_damage(
            features, curves, object_col, cell_area_m2
        )
    else:
        collect_sub_outcomes = []
        for curve_id in multi_curves:
            curves = multi_curves[curve_id]
            collect_sub_outcomes.append(
                _estimate_damage(features, curves, object_col, cell_area_m2)["damage"]
            )

        all_curve_damages = pd.concat(collect_sub_outcomes, axis=1)
        all_curve_damages.columns = multi_curves.keys()

        # add all curve damages to the features dataframe
        features.loc[:, all_curve_damages.columns] = all_curve_damages

        if "damage" in features.columns:
            features: gpd.GeoDataFrame = features.drop(columns="damage")  # ty: ignore[invalid-assignment]

    return features
