# Kampen hazard data

Example hazard maps for Kampen, the Netherlands. They are meant to demonstrate
DamageScanner, not to describe the real flood risk of Kampen.

## Flood maps per return period (synthetic)

| File | Return period | Water level vs. the 1 in 100 map |
|---|---|---|
| `1in10_inundation_map.tif` | 10 years | 2 m lower |
| `1in50_inundation_map.tif` | 50 years | 1 m lower |
| `1in100_inundation_map.tif` | 100 years | the original map |
| `1in500_inundation_map.tif` | 500 years | 1 m higher |
| `1in1000_inundation_map.tif` | 1000 years | 2 m higher |

Only `1in100_inundation_map.tif` is an original flood map. The other four are
**synthetic**: they are derived from it by lowering or raising the water depth
in every flooded cell by whole metres, so that rarer events flood deeper and
more frequent events flood shallower and less widely. Cells that are dry in
the 1 in 100 map stay dry, and depths never go below 0. The maps are only there
to make the risk example (`examples/05_risk_assessment.ipynb`) meaningful: with
five different maps, damage rises with the return period and the expected annual
damage can be computed. Earlier versions of the repository contained five
identical copies of the 1 in 100 map.

All maps are GeoTIFFs in EPSG:28992 (Amersfoort / RD New) with 5 m cells and
water depth in whole metres (`int8`).

The four synthetic maps were made with:

````python
import numpy as np
import rasterio

with rasterio.open("1in100_inundation_map.tif") as src:
    profile, depth, tags, band_tags = src.profile, src.read(1), src.tags(), src.tags(1)

for return_period, shift in {10: -2, 50: -1, 500: 1, 1000: 2}.items():
    shifted = np.where(depth > 0, np.clip(depth.astype(np.int16) + shift, 0, 127), 0)
    with rasterio.open(f"1in{return_period}_inundation_map.tif", "w", **profile) as dst:
        dst.write(shifted.astype(np.int8), 1)
        dst.update_tags(**tags)
        dst.update_tags(1, **band_tags)
````

## Other files

* `1in100_inundation_map_vector.parquet`: the 1 in 100 map as polygons
  (column `band_data` holds the depth), for the vector hazard examples and tests.
* `windstorm.nc`: wind gust estimates in m/s over Europe in lon/lat (NetCDF),
  from the Copernicus Climate Change Service (C3S) operational windstorm product
  by KNMI, for the NetCDF example. Licence to use Copernicus products applies.