"""Vector-based damage estimation functions for DamageScanner."""

import itertools
import warnings
from collections.abc import Iterator
from pathlib import Path, PurePath

import geopandas as gpd
import numpy as np
import pandas as pd
import pyproj
import rasterio.io
import rasterio.vrt
import rioxarray  # noqa: F401  (registers the .rio accessor)
import shapely
import xarray as xr
from exactextract import exact_extract
from rasterio.windows import Window
from tqdm import tqdm
from xarray.core import indexing

from damagescanner.osm import read_osm_data


def _is_geographic(crs: pyproj.CRS | None) -> bool:
    """Whether the hazard CRS is geographic (lon/lat).

    Args:
        crs: CRS of the hazard data, as pyproj or rasterio CRS.

    Returns:
        True for a geographic CRS, False for a projected one.

    Raises:
        ValueError: If the hazard data has no CRS.
    """
    if crs is None:
        raise ValueError("Hazard data has no CRS. Set one, e.g. with rio.write_crs.")
    return pyproj.CRS.from_user_input(crs).is_geographic


def _metres_per_unit(crs: pyproj.CRS) -> float:
    """Metres per coordinate unit of a projected CRS.

    Projected CRSs can be in metres, feet, US survey feet or other linear units.

    Args:
        crs: Projected CRS, as pyproj or rasterio CRS.

    Returns:
        Metres per unit.

    Raises:
        ValueError: If the CRS is geographic or has no axis units.
    """
    crs = pyproj.CRS.from_user_input(crs)
    if crs.is_geographic:
        raise ValueError(f"{crs.name} is geographic; its units are not lengths.")
    if not crs.axis_info:
        raise ValueError(f"Hazard CRS {crs.name} has no axis units.")
    return crs.axis_info[0].unit_conversion_factor


def _empty_lists(index: pd.Index) -> pd.Series:
    """An object Series with a new empty list for each index entry.

    Args:
        index: Index of the Series.

    Returns:
        Series of empty lists.
    """
    return pd.Series([[] for _ in index], index=index, dtype=object)


def _iter_raster_tiles(
    hazard: xr.Dataset | xr.DataArray, tile_size: float
) -> Iterator[xr.Dataset | xr.DataArray]:
    """Yield tiles of ``tile_size`` that together hold every cell once.

    Tiles are cut by array index, so neighbouring tiles share no cells. The last
    tile along an axis holds the remaining cells and can be one cell wide; its
    resolution then comes from the transform stored on the raster.

    Args:
        hazard: Hazard raster with a stored transform.
        tile_size: Tile edge length in the units of the hazard CRS.

    Yields:
        Subsets of the hazard raster, one per tile.
    """
    res_x, res_y = hazard.rio.resolution()
    x_dim, y_dim = hazard.rio.x_dim, hazard.rio.y_dim

    def index_slices(dim: str, resolution: float) -> list[slice]:
        n_cells = hazard.sizes[dim]
        cells_per_tile = max(1, round(tile_size / abs(resolution)))
        return [
            slice(start, start + cells_per_tile)
            for start in range(0, n_cells, cells_per_tile)
        ]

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


def _sample_points(
    hazard: xr.DataArray, points: gpd.GeoSeries, block_size: int = 2048
) -> np.ndarray:
    """
    Get the hazard value of the cell that holds each point.

    The raster is read one block at a time, so it does not have to fit in memory.

    Args:
        hazard: Two-dimensional hazard raster.
        points: Point geometries in the hazard CRS.
        block_size: Edge length of the blocks that are read, in cells.

    Returns:
        Hazard value per point, NaN for points outside the raster.
    """
    x_dim, y_dim = hazard.rio.x_dim, hazard.rio.y_dim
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


def _geodesic_and_planar_lengths(
    lines: np.ndarray, crs: pyproj.CRS
) -> tuple[np.ndarray, np.ndarray]:
    """Geodesic length (m) and planar length (degrees) of lon/lat line geometries.

    Every segment between two vertices is measured on the ellipsoid of the CRS.
    Parts of multi-part geometries are measured separately, and geometries that
    are not lines (such as points where a line touches a cell) count as zero.

    Args:
        lines: Line geometries in the coordinates of ``crs``.
        crs: Geographic CRS of the coordinates, possibly rotated.

    Returns:
        Geodesic length in metres and planar length in CRS units, per geometry.
    """
    crs = pyproj.CRS.from_user_input(crs)
    parts, geometry_of_part = shapely.get_parts(lines, return_index=True)
    is_line = np.isin(shapely.get_type_id(parts), [1, 2])  # LineString, LinearRing
    parts, geometry_of_part = parts[is_line], geometry_of_part[is_line]
    coords, part_of_coord = shapely.get_coordinates(parts, return_index=True)
    same_part = part_of_coord[1:] == part_of_coord[:-1]
    start, end = coords[:-1][same_part], coords[1:][same_part]
    geometry_of_segment = geometry_of_part[part_of_coord[:-1][same_part]]

    planar = np.hypot(*(end - start).T)
    if crs.is_derived and crs.source_crs is not None:
        # e.g. a rotated pole grid: measure in the real lon/lat of its base CRS
        to_lonlat = pyproj.Transformer.from_crs(crs, crs.source_crs, always_xy=True)
        start = np.column_stack(to_lonlat.transform(*start.T))
        end = np.column_stack(to_lonlat.transform(*end.T))
    _, _, geodesic = crs.get_geod().inv(*start.T, *end.T)

    n = len(lines)
    return (
        np.bincount(geometry_of_segment, weights=geodesic, minlength=n),
        np.bincount(geometry_of_segment, weights=planar, minlength=n),
    )


def _line_lengths_in_metres(
    lines: np.ndarray,
    coverage: list[np.ndarray],
    center_x: list[np.ndarray],
    center_y: list[np.ndarray],
    resolution: tuple[float, float],
    crs: pyproj.CRS,
) -> list[np.ndarray]:
    """Convert the length of lines in each cell of a lon/lat raster to metres.

    exactextract gives the length of a line in each cell in degrees. A degree to
    the east is shorter than a degree to the north away from the equator, so the
    length in each cell is scaled by the ratio of the geodesic length to the
    length in degrees of the part of the line inside that cell. Scaling the
    length from exactextract, rather than replacing it, keeps a line that runs
    along a cell border in only the cell where exactextract counted it.

    Args:
        lines: One line geometry per feature.
        coverage: Length in degrees in each cell, per feature.
        center_x: Longitude of the centre of each cell, per feature.
        center_y: Latitude of the centre of each cell, per feature.
        resolution: Cell size in degrees, as (x, y).
        crs: Geographic CRS of the raster.

    Returns:
        Length in metres in each cell, per feature.
    """
    cells_per_line = np.array([len(c) for c in coverage])
    if cells_per_line.sum() == 0:
        return [np.asarray(c, dtype=float) for c in coverage]

    line_of_cell = np.repeat(np.arange(len(lines)), cells_per_line)
    half_x, half_y = abs(resolution[0]) / 2, abs(resolution[1]) / 2
    cx, cy = np.concatenate(center_x), np.concatenate(center_y)
    cells = shapely.box(cx - half_x, cy - half_y, cx + half_x, cy + half_y)
    pieces = shapely.intersection(lines[line_of_cell], cells)

    geodesic, planar = _geodesic_and_planar_lengths(pieces, crs)
    ratio = np.divide(
        geodesic, planar, out=np.full(len(pieces), np.nan), where=planar > 0
    )

    # a cell where clipping finds no length, e.g. a line touching its corner,
    # gets the ratio of the whole line
    missing = np.isnan(ratio)
    if missing.any():
        needed = np.unique(line_of_cell[missing])
        line_geodesic, line_planar = _geodesic_and_planar_lengths(lines[needed], crs)
        line_ratio = np.zeros(len(lines))
        line_ratio[needed] = np.divide(
            line_geodesic,
            line_planar,
            out=np.zeros(len(needed)),
            where=line_planar > 0,
        )
        ratio[missing] = line_ratio[line_of_cell[missing]]

    metres = np.concatenate(coverage).astype(float) * ratio
    return np.split(metres, np.cumsum(cells_per_line)[:-1])


def _extract(
    hazard: xr.Dataset | xr.DataArray,
    features: gpd.GeoDataFrame,
    geographic: bool,
    strategy: str,
) -> pd.DataFrame:
    """
    Extract the cells covered by each feature with exactextract.

    On geographic rasters the coverage of polygons is the covered area in m²
    (spherical cell area) and the coverage of lines the length in metres in each
    cell. On projected rasters, coverage is a fraction of a cell for polygons and
    a length in CRS units for lines.

    Args:
        hazard: Hazard raster.
        features: Polygon and line features.
        geographic: Whether the hazard CRS is geographic.
        strategy: exactextract strategy.

    Returns:
        DataFrame with `coverage` and `values` lists, indexed like `features`.
    """
    ops = ["coverage", "values"]
    is_line = features.geom_type.isin(["LineString", "MultiLineString"])
    if geographic:
        ops.append("area_m2=coverage(coverage_weight=area_spherical_m2)")
        if is_line.any():
            ops += ["center_x", "center_y"]
    result = exact_extract(
        hazard, features[["geometry"]], ops, output="pandas", strategy=strategy
    )
    result.index = features.index
    if geographic:
        is_polygon = features.geom_type.isin(["Polygon", "MultiPolygon"])
        result.loc[is_polygon, "coverage"] = result.loc[is_polygon, "area_m2"]
        if is_line.any():
            lines = result.loc[is_line]
            result.loc[is_line, "coverage"] = pd.Series(
                _line_lengths_in_metres(
                    features.geometry.values[is_line.to_numpy()],
                    list(lines["coverage"]),
                    list(lines["center_x"]),
                    list(lines["center_y"]),
                    hazard.rio.resolution(),
                    hazard.rio.crs,
                ),
                index=lines.index,
            )
            result = result.drop(columns=["center_x", "center_y"])
        result = result.drop(columns="area_m2")
    return result.map(np.ndarray.tolist)


def _overlay_raster_vector(
    hazard: xr.Dataset | xr.DataArray,
    features: gpd.GeoDataFrame,
    hazard_crs: pyproj.CRS,
    gridded: bool = True,
    disable_progress: bool = False,
    extract_strategy: str = "raster-sequential",
    return_full: bool = True,
    tile_size: float | None = None,
) -> gpd.GeoDataFrame:
    """
    Overlay raster hazard data on vector exposure features.

    Args:
        hazard: Raster hazard layer.
        features: Vector exposure features.
        hazard_crs: CRS of hazard data.
        gridded: Whether to process raster hazards in tiles.
        disable_progress: Disable tqdm progress bar.
        extract_strategy: exactextract strategy - "feature-sequential" or "raster-sequential".
        return_full: Whether to return all features, even those with no hazard intersection.
        tile_size: Tile edge length in the units of the hazard CRS, when gridded.
            Defaults to 50 km for projected and 0.5 degrees for geographic rasters.

    Returns:
        Exposure features with added `coverage` and `values`.

    Raises:
        ValueError: If the hazard data has no CRS.
    """
    if hazard_crs is None:
        raise ValueError("Hazard data has no CRS. Set one, e.g. with rio.write_crs.")

    if isinstance(hazard, xr.Dataset):
        if len(hazard.data_vars) != 1:
            raise ValueError(
                "Hazard dataset must have exactly one variable, found "
                f"{list(hazard.data_vars)}. Select one, e.g. hazard['name']."
            )
        (hazard,) = hazard.data_vars.values()
    if isinstance(hazard, xr.DataArray):
        x_dim, y_dim = hazard.rio.x_dim, hazard.rio.y_dim
        other_dims = [d for d in hazard.dims if d not in (x_dim, y_dim)]
        if any(hazard.sizes[d] > 1 for d in other_dims):
            raise ValueError(
                f"Hazard raster must be two-dimensional, found dimensions {dict(hazard.sizes)}. "
                "Select one value along the other dimensions, e.g. with .isel."
            )
        # squeeze drops spatial dimension names set with rio.set_spatial_dims
        hazard = hazard.squeeze(other_dims).rio.set_spatial_dims(
            x_dim=x_dim, y_dim=y_dim
        )

    # rioxarray keeps the transform of the file it was read from, which no longer
    # fits the coordinates after operations such as sortby
    if isinstance(hazard, xr.DataArray):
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

    if features.crs is None:
        raise ValueError("Exposure data has no CRS. Set one, e.g. with set_crs.")
    if features.crs != hazard_crs:
        features = features.to_crs(hazard_crs)

    if not (area_and_line_objects | point_objects).all():
        unsupported = sorted(
            set(features.geom_type[~(area_and_line_objects | point_objects)])
        )
        raise ValueError(
            f"Unsupported geometry types in the exposure data: {unsupported}. "
            "Use Point, LineString, MultiLineString, Polygon or MultiPolygon."
        )

    features["values"] = _empty_lists(features.index)
    features["coverage"] = _empty_lists(features.index)

    if point_objects.sum() > 0:
        values = _sample_points(hazard, features[point_objects].geometry)

        # Convert values to lists directly (to match polygon/line format)
        values_as_lists = [[v] if v > 0 else [] for v in values]
        coverage_as_lists = [[1] if v > 0 else [] for v in values]

        point_idx = features.index[point_objects]
        features.loc[point_idx, "values"] = pd.Series(
            values_as_lists, index=point_idx
        ).values
        features.loc[point_idx, "coverage"] = pd.Series(
            coverage_as_lists, index=point_idx
        ).values

    geographic = _is_geographic(hazard_crs)

    if not gridded:
        if area_and_line_objects.sum() > 0:
            values_and_coverage_per_area_and_line_object = _extract(
                hazard,
                features[area_and_line_objects],
                geographic,
                extract_strategy,
            )
            features.loc[area_and_line_objects, "coverage"] = (
                values_and_coverage_per_area_and_line_object["coverage"]
            )
            features.loc[area_and_line_objects, "values"] = (
                values_and_coverage_per_area_and_line_object["values"]
            )

    elif gridded:
        if area_and_line_objects.sum() > 0:
            if tile_size is None:
                tile_size = 0.5 if geographic else 50_000 / _metres_per_unit(hazard_crs)
            collect_overlay = []
            tiles = list(_iter_raster_tiles(hazard, tile_size))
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

            if collect_overlay:
                merged = _remove_duplicates(pd.concat(collect_overlay))
                features.loc[merged.index, "coverage"] = merged["coverage"]
                features.loc[merged.index, "values"] = merged["values"]

    if not return_full:
        features = features[features["values"].map(len) > 0]

    # on projected rasters line coverage is a length in CRS units; convert it to
    # metres (on geographic rasters _extract already gives metres)
    if not geographic and (metres_per_unit := _metres_per_unit(hazard_crs)) != 1:
        is_line = features.geom_type.isin(["LineString", "MultiLineString"])
        features["coverage"] = [
            [length * metres_per_unit for length in coverage] if line else coverage
            for coverage, line in zip(features["coverage"], is_line)
        ]

    return features


def _overlay_vector_vector(
    hazard: gpd.GeoDataFrame,
    features: gpd.GeoDataFrame,
    hazard_value_col: str = "band_data",
    disable_progress: bool = False,
    return_full: bool = True,
) -> gpd.GeoDataFrame:
    """
    Overlay a vector hazard layer onto vector exposure features.

    Args:
        hazard: Hazard vector features with geometry and value column.
        features: Exposure vector features.
        hazard_value_col: Column name in hazard containing intensity values.
        disable_progress: Disable tqdm progress bar.
        return_full: Whether to return all features, even those with no hazard intersection.

    Returns:
        Features with added `coverage` and `values` columns.

    Raises:
        ValueError: If the hazard data has no CRS.
    """
    # Store original CRS for later conversion
    original_crs = features.crs

    # Make sure the hazard data has a crs
    if hazard.crs is None:
        raise ValueError("Hazard data has no CRS. Set one, e.g. with set_crs.")

    hazard_crs = hazard.crs

    # Reproject features to match hazard CRS if needed
    if features.crs != hazard_crs:
        features = features.to_crs(hazard_crs)

    # areas and lengths in metres: reproject unless the CRS is projected in metres
    if not _is_geographic(hazard_crs) and _metres_per_unit(hazard_crs) == 1:
        hazard_metric = hazard
        features_metric = features
    else:
        metric_crs = features.estimate_utm_crs()
        hazard_metric = hazard.to_crs(metric_crs)
        features_metric = features.to_crs(metric_crs)

    # Identify geometry types
    area_objects = features_metric.geom_type.isin(["Polygon", "MultiPolygon"])
    line_objects = features_metric.geom_type.isin(["LineString", "MultiLineString"])
    point_objects = features_metric.geom_type == "Point"

    area_and_line_objects = area_objects | line_objects

    features["values"] = _empty_lists(features.index)
    features["coverage"] = _empty_lists(features.index)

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

                features.at[idx, "values"] = hazard_values
                features.at[idx, "coverage"] = [1.0] * len(hazard_values)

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

                intersection = shapely.intersection(feature_geom, h_geom)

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

    if not return_full:
        features = features[features["values"].map(len) > 0]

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


class _RasterioBandArray(xr.backends.BackendArray):
    """Lazy view of band 1 of an open rasterio dataset.

    Reads only the window that is indexed, from the dataset as it was opened,
    with nodata (and masked cells) as NaN and scale and offset applied, like
    ``xr.open_dataset(engine="rasterio")`` does for a file.
    """

    def __init__(
        self, dataset: rasterio.io.DatasetReader | rasterio.vrt.WarpedVRT
    ) -> None:
        self.dataset = dataset
        self.shape = (dataset.height, dataset.width)
        self.dtype = np.result_type(np.dtype(dataset.dtypes[0]), np.float32)
        self.scale = dataset.scales[0]
        self.offset = dataset.offsets[0]

    def __deepcopy__(self, memo: dict) -> "_RasterioBandArray":
        # a read-only view of the open dataset, which cannot be copied
        return self

    def __getitem__(self, key: indexing.ExplicitIndexer) -> np.ndarray:
        return indexing.explicit_indexing_adapter(
            key, self.shape, indexing.IndexingSupport.BASIC, self._read
        )

    def _read(self, key: tuple) -> np.ndarray:
        rows, cols = (range(n)[k] for n, k in zip(self.shape, key))
        r, c = np.atleast_1d(rows), np.atleast_1d(cols)
        if r.size and c.size:
            window = Window(
                c.min(), r.min(), c.max() - c.min() + 1, r.max() - r.min() + 1
            )
            data = self.dataset.read(1, window=window, masked=True)
            data = data.astype(self.dtype).filled(np.nan) * self.scale + self.offset
            values = data[np.ix_(r - r.min(), c - c.min())]
        else:
            values = np.empty((r.size, c.size), self.dtype)
        # an integer index drops its dimension
        return values[
            tuple(0 if np.ndim(k) == 0 else slice(None) for k in (rows, cols))
        ]


def _lazy_data_array(
    dataset: rasterio.io.DatasetReader | rasterio.vrt.WarpedVRT,
) -> xr.DataArray:
    """Wrap band 1 of an open rasterio dataset in a lazy DataArray.

    The dataset is read as it was opened (open options, overview level,
    MemoryFile, warping). It must stay open while the hazard is used.

    Args:
        dataset: Open rasterio dataset or WarpedVRT.

    Returns:
        DataArray with x and y cell-centre coordinates, CRS and transform.

    Raises:
        ValueError: If the raster is rotated or sheared.
    """
    transform = dataset.transform
    if transform.b != 0 or transform.d != 0:
        raise ValueError("Rotated or sheared hazard rasters are not supported.")
    x = transform.c + transform.a * (np.arange(dataset.width) + 0.5)
    y = transform.f + transform.e * (np.arange(dataset.height) + 0.5)
    variable = xr.Variable(
        ("y", "x"), indexing.LazilyIndexedArray(_RasterioBandArray(dataset))
    )
    hazard = xr.DataArray(variable, coords={"y": y, "x": x})
    if dataset.crs is not None:
        hazard = hazard.rio.write_crs(dataset.crs)
    return hazard.rio.write_transform(transform)


def _check_one_band(n_bands: int) -> None:
    """Raise if a hazard raster does not have exactly one band.

    Args:
        n_bands: Number of bands of the hazard raster.

    Raises:
        ValueError: If the raster has more than one band.
    """
    if n_bands != 1:
        raise ValueError(
            f"Hazard file has {n_bands} bands; DamageScanner needs one. "
            "Open the file yourself, select a band and pass the DataArray."
        )


def VectorExposure(
    hazard_file: Path
    | xr.Dataset
    | xr.DataArray
    | rasterio.io.DatasetReader
    | rasterio.vrt.WarpedVRT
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
        hazard_file: Hazard input: a raster or vector file, an xarray object, an
            open rasterio dataset (also a WarpedVRT), or a GeoDataFrame.
        feature_file: Exposure input.
        asset_type: Infrastructure category (only for OSM).
        object_col: Name of the object type column.
        hazard_value_col: Column name in vector hazard containing intensity values.
        disable_progress: Whether to suppress progress bars.
        gridded: Whether to process raster hazards in tiles.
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
                _check_one_band(hazard.band.size)
                hazard = hazard["band_data"].sel(band=1)
        elif hazard_file.suffix in [".shp", ".gpkg"]:
            hazard = gpd.read_file(hazard_file)
        elif hazard_file.suffix == ".parquet":
            hazard = gpd.read_parquet(hazard_file)
        else:
            raise ValueError(
                "hazard data should either be a geotiff, netcdf, shapefile, geopackage or parquet file"
            )
    elif isinstance(hazard_file, (rasterio.io.DatasetReader, rasterio.vrt.WarpedVRT)):
        _check_one_band(hazard_file.count)
        hazard = _lazy_data_array(hazard_file)
    elif isinstance(hazard_file, (xr.Dataset, xr.DataArray, gpd.GeoDataFrame)):
        # not copied: the overlay does not change the hazard
        hazard = hazard_file
    else:
        raise ValueError(
            f"Hazard should be a raster or GeoDataFrame object, {type(hazard_file)} given"
        )

    if isinstance(hazard, gpd.GeoDataFrame):
        hazard_crs = hazard.crs
        cell_area_m2: float = 1  # vector hazard coverage is already in m² or m
    else:
        hazard_crs = hazard.rio.crs
        if _is_geographic(hazard_crs):
            cell_area_m2 = 1  # polygon coverage is already in m²
        else:
            res_x, res_y = hazard.rio.resolution()
            cell_area_m2 = abs(res_x * res_y) * _metres_per_unit(hazard_crs) ** 2

    # Run exposure overlay
    if isinstance(hazard, (xr.Dataset, xr.DataArray)):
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
            disable_progress=disable_progress,
            return_full=return_full,
        )

    return features, object_col, hazard_crs, cell_area_m2


def VectorScanner(
    hazard_file: Path
    | xr.Dataset
    | xr.DataArray
    | rasterio.io.DatasetReader
    | rasterio.vrt.WarpedVRT
    | gpd.GeoDataFrame
    | str,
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
        hazard_file: Hazard input, as for VectorExposure.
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
        gridded: Whether to process raster hazards in tiles.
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

    # connect maxdam to exposure
    if maxdam_path is None:
        if "maximum_damage" not in features.columns:
            raise ValueError(
                "Give the maximum damage as argument, or as a maximum_damage column in the exposure data."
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
