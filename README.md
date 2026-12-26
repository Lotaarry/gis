# Moving Valmeyer — GIS Analysis & Quiz Outputs

Processed GIS outputs and summary statistics for the **Moving Valmeyer (Monroe County, Illinois)** assignment, generated with **ArcGIS Pro 3.8 (`arcpy` + Spatial Analyst)**.

## Files Included

| Path | Description |
| --- | --- |
| `output/new_parcels_attributes.csv` | Quiz lookup table for all `480` `new_valmeyer_parcels` (`PARCEL_NUM` + 7 computed fields) |
| `output/new_parcels.zip` | Zipped shapefile of `new_parcels` (`480` polygons, `EPSG:5070`, `0` nulls) ready for ArcGIS Online |
| `output/old_parcels.zip` | Zipped shapefile of `old_parcels` (`161` polygons, `EPSG:5070`) ready for ArcGIS Online |
| `output/new_roads.zip` | Empty polyline shapefile (`EPSG:5070`) ready for road digitizing in ArcGIS Online |
| `output/rasters/valmeyer_slope_deg.tif` | Slope raster in degrees (from `arcpy.sa.Slope`) |
| `output/rasters/valmeyer_dist_m.tif` | Euclidean Distance raster in meters (`max_distance = 5000`, `cell_size = 10 m`, Snap Raster & Extent = DEM) |
| `process_valmeyer_arcpy.py` | Official ArcGIS Pro 3.8 `arcpy` + Spatial Analyst script |
| `process_valmeyer.py` | Alternative open-source GDAL/OGR + NumPy + SciPy script |

## Processing Parameters

- **Coordinate Reference System:** `NAD_1983_Contiguous_USA_Albers` (`EPSG:5070`)
- **DEM Raster:** `valmeyer_dem_10m` (`1189 × 1244`, cell size `9.686294 m × 9.686294 m`)
- **Slope:** `arcpy.sa.Slope(dem, output_measurement="DEGREE")`
- **Euclidean Distance:** `arcpy.sa.EucDistance(old_parcels, maximum_distance=5000, cell_size=10)` with `snapRaster` and `extent` set to `valmeyer_dem_10m` (output extent: `486404.1046, 1705150.4411` to `497934.1046, 1717200.4411`)
- **Zonal Statistics:** `ZonalStatisticsAsTable(..., zone_field="PARCEL_NUM", statistics_type="MIN_MAX_MEAN")`
  - Narrow sliver parcel `09-02-133-800-000` missed default `9.686 m` cell centers and was filled using single-feature `ZonalStatisticsAsTable` at `cellSize = 1 m` (`min_elev = 238.4001`, `max_elev = 242.5997`, `mean_elev = 241.1134`, `min_slope = 1.6001`, `max_slope = 8.6057`, `mean_slope = 4.7286`).

## Summary Statistics — `new_parcels` (`n = 480`)

| Field | Min | Max | Mean | Nulls |
| --- | ---: | ---: | ---: | ---: |
| `min_elev` (m) | `190.5249` | `241.3344` | `222.7243` | `0` |
| `max_elev` (m) | `212.8431` | `244.8742` | `227.9206` | `0` |
| `mean_elev` (m) | `202.3294` | `243.8193` | `225.7304` | `0` |
| `min_slope` (°) | `0.0213` | `13.9637` | `2.8907` | `0` |
| `max_slope` (°) | `0.6435` | `37.7812` | `11.0780` | `0` |
| `mean_slope` (°) | `0.4474` | `18.1315` | `6.6780` | `0` |
| `move_dist` (m) | `1714.0688` | `3471.3137` | `2614.9363` | `0` |

## Reference Comparison — `old_parcels` (`n = 161`)

| Field | Min | Max | Mean |
| --- | ---: | ---: | ---: |
| `min_elev` (m) | `116.8844` | `130.2771` | `120.9219` |
| `max_elev` (m) | `119.5120` | `142.5267` | `122.4770` |
| `mean_elev` (m) | `119.3493` | `134.8204` | `121.7310` |
| `min_slope` (°) | `0.0000` | `1.0247` | `0.2060` |
| `max_slope` (°) | `0.1857` | `21.3184` | `3.7890` |
| `mean_slope` (°) | `0.1237` | `6.9370` | `1.1156` |
