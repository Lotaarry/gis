"""Automated GIS processing for the Moving Valmeyer assignment.

Uses GDAL/OGR (osgeo), NumPy, and SciPy (from ArcGIS Pro's Python environment)
to process Valmeyer_IL.gdb without requiring an active arcpy license:
  1. Inspect layers and CRS inside Valmeyer_IL.gdb.
  2. Compute Slope raster (degrees, Horn's 3x3 method) from valmeyer_dem_10m.
  3. Compute Euclidean Distance raster (meters) from old_valmeyer_parcels
     with max distance = 5000 m, cell size = 10 m, extent and snap alignment
     matching valmeyer_dem_10m (lower-left corner snap, ArcGIS convention).
  4. Compute Zonal Statistics (min, max, mean) on new_valmeyer_parcels for
     DEM, Slope, and Distance rasters (using per-cell center inclusion).
  5. Attach shapefile-safe attributes:
       min_elev, max_elev, mean_elev
       min_slope, max_slope, mean_slope
       move_dist
  6. Export new_parcels, old_parcels, and an empty new_roads polyline shapefile
     into output/, and zip each shapefile separately for ArcGIS Online upload.
  7. Print summary statistics and save a CSV lookup table for quiz verification.
"""

from __future__ import annotations

import csv
import os
import zipfile
from pathlib import Path

import numpy as np
from osgeo import gdal, ogr
from scipy.ndimage import distance_transform_edt

gdal.UseExceptions()
ogr.UseExceptions()

# Paths
WORKSPACE = Path(__file__).resolve().parent
GDB_PATH = WORKSPACE / "_4ef8997e358f846c807c8b3c90af0b8f_Valmeyer_IL.gdb_2" / "Valmeyer_IL.gdb"
OUTPUT_DIR = WORKSPACE / "output"
RASTER_DIR = OUTPUT_DIR / "rasters"

OLD_LAYER_NAME = "old_valmeyer_parcels"
NEW_LAYER_NAME = "new_valmeyer_parcels"

MAX_DIST_M = 5000.0
DIST_CELL_SIZE_M = 10.0
OUTPUT_NODATA = -9999.0


def inspect_gdb(gdb_path: Path) -> None:
    print("=" * 72)
    print(f"1. INSPECTING GEODATABASE: {gdb_path}")
    print("=" * 72)
    ds = gdal.OpenEx(str(gdb_path))
    if ds is None:
        raise RuntimeError(f"Could not open geodatabase: {gdb_path}")
    print(f"Driver: {ds.GetDriver().ShortName}")
    print(f"Tables / Vector Layers ({ds.GetLayerCount()}):")
    for i in range(ds.GetLayerCount()):
        lyr = ds.GetLayerByIndex(i)
        srs = lyr.GetSpatialRef()
        srs_label = srs.GetName() if srs else "None"
        auth = ""
        if srs and srs.GetAuthorityName(None):
            auth = f" ({srs.GetAuthorityName(None)}:{srs.GetAuthorityCode(None)})"
        print(
            f"  [{i}] {lyr.GetName():<28} | geom={ogr.GeometryTypeToName(lyr.GetGeomType()):<14} "
            f"| count={lyr.GetFeatureCount():<5} | CRS={srs_label}{auth}"
        )

    rds = gdal.Open(str(gdb_path))
    if rds is None or rds.RasterCount == 0:
        raise RuntimeError(f"Could not open DEM raster inside {gdb_path}")
    gt = rds.GetGeoTransform()
    band = rds.GetRasterBand(1)
    minx = gt[0]
    maxx = gt[0] + gt[1] * rds.RasterXSize
    maxy = gt[3]
    miny = gt[3] + gt[5] * rds.RasterYSize
    print("\nDEM Raster (valmeyer_dem_10m):")
    print(f"  Size       : {rds.RasterXSize} cols x {rds.RasterYSize} rows")
    print(f"  Cell size  : {abs(gt[1]):.6f} m x {abs(gt[5]):.6f} m")
    print(f"  Extent     : ({minx:.4f}, {miny:.4f}) to ({maxx:.4f}, {maxy:.4f})")
    print(f"  Data type  : {gdal.GetDataTypeName(band.DataType)} | NoData={band.GetNoDataValue()}")
    srs_r = rds.GetSpatialRef()
    if srs_r:
        auth = (
            f" ({srs_r.GetAuthorityName(None)}:{srs_r.GetAuthorityCode(None)})"
            if srs_r.GetAuthorityName(None)
            else ""
        )
        print(f"  CRS        : {srs_r.GetName()}{auth}")


def write_geotiff(
    out_path: Path,
    array: np.ndarray,
    geotransform: tuple[float, ...],
    projection: str,
    nodata: float = OUTPUT_NODATA,
) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    ny, nx = array.shape
    drv = gdal.GetDriverByName("GTiff")
    ds = drv.Create(
        str(out_path),
        nx,
        ny,
        1,
        gdal.GDT_Float32,
        options=["COMPRESS=LZW", "TILED=YES"],
    )
    ds.SetGeoTransform(geotransform)
    ds.SetProjection(projection)
    out = np.where(np.isnan(array), nodata, array).astype(np.float32)
    band = ds.GetRasterBand(1)
    band.WriteArray(out)
    band.SetNoDataValue(nodata)
    band.ComputeStatistics(False)
    ds.FlushCache()
    ds = None


def compute_slope_horn_degrees(dem: np.ndarray, dx: float, dy: float) -> np.ndarray:
    """Compute slope in degrees using Horn's 3x3 method (matching ArcGIS Slope)."""
    a = dem[:-2, :-2]
    b = dem[:-2, 1:-1]
    c = dem[:-2, 2:]
    d = dem[1:-1, :-2]
    f = dem[1:-1, 2:]
    g = dem[2:, :-2]
    h = dem[2:, 1:-1]
    i = dem[2:, 2:]

    dz_dx = ((c + 2.0 * f + i) - (a + 2.0 * d + g)) / (8.0 * dx)
    dz_dy = ((g + 2.0 * h + i) - (a + 2.0 * b + c)) / (8.0 * dy)
    slope = np.full_like(dem, np.nan, dtype=np.float64)
    slope[1:-1, 1:-1] = np.degrees(np.arctan(np.sqrt(dz_dx * dz_dx + dz_dy * dz_dy)))
    return slope


def compute_euclidean_distance(
    old_lyr: ogr.Layer,
    dem_gt: tuple[float, ...],
    dem_nx: int,
    dem_ny: int,
    projection: str,
    cell_size: float = DIST_CELL_SIZE_M,
    max_dist: float = MAX_DIST_M,
) -> tuple[np.ndarray, tuple[float, ...]]:
    """Compute Euclidean Distance (m) from old parcels on a 10 m grid snapped to DEM."""
    dem_minx = dem_gt[0]
    dem_maxx = dem_gt[0] + dem_gt[1] * dem_nx
    dem_maxy = dem_gt[3]
    dem_miny = dem_gt[3] + dem_gt[5] * dem_ny

    # ArcGIS Snap Raster aligns to lower-left corner of snap raster
    dist_nx = int(np.ceil((dem_maxx - dem_minx) / cell_size))
    dist_ny = int(np.ceil((dem_maxy - dem_miny) / cell_size))
    dist_top = dem_miny + dist_ny * cell_size
    dist_gt = (dem_minx, cell_size, 0.0, dist_top, 0.0, -cell_size)

    src_ds = gdal.GetDriverByName("MEM").Create("", dist_nx, dist_ny, 1, gdal.GDT_Byte)
    src_ds.SetGeoTransform(dist_gt)
    src_ds.SetProjection(projection)
    src_ds.GetRasterBand(1).Fill(0)
    old_lyr.ResetReading()
    gdal.RasterizeLayer(src_ds, [1], old_lyr, burn_values=[1], options=["ALL_TOUCHED=FALSE"])
    src_arr = src_ds.GetRasterBand(1).ReadAsArray()

    dist = distance_transform_edt(src_arr == 0, sampling=(cell_size, cell_size))
    dist = dist.astype(np.float64)
    dist[dist > max_dist] = np.nan
    return dist, dist_gt


def zonal_stats_per_feature(
    layer: ogr.Layer,
    rasters: dict[str, np.ndarray],
    geotransform: tuple[float, ...],
    projection: str,
) -> dict[int, dict[str, dict[str, float]]]:
    """Compute min, max, mean per polygon using cell-center rasterization.

    Combines layer rasterization for speed, with per-feature fallback
    (individual rasterization, then ALL_TOUCHED, then centroid pixel) so
    no sliver or overlapping parcel ever ends up missing values.
    """
    sample_arr = next(iter(rasters.values()))
    ny, nx = sample_arr.shape

    mem_drv = ogr.GetDriverByName("MEM")
    mem_ds = mem_drv.CreateDataSource("zones_mem")
    ml = mem_ds.CopyLayer(layer, "zones_mem", ["OVERWRITE=YES"])
    ml.CreateField(ogr.FieldDefn("ZID", ogr.OFTInteger))

    fids: list[tuple[int, int]] = []
    for zid, feat in enumerate(ml, start=1):
        feat.SetField("ZID", zid)
        ml.SetFeature(feat)
        fids.append((zid, feat.GetFID()))

    zds = gdal.GetDriverByName("MEM").Create("", nx, ny, 1, gdal.GDT_Int32)
    zds.SetGeoTransform(geotransform)
    zds.SetProjection(projection)
    zds.GetRasterBand(1).Fill(0)
    gdal.RasterizeLayer(zds, [1], ml, options=["ATTRIBUTE=ZID"])
    zones = zds.GetRasterBand(1).ReadAsArray()

    results: dict[int, dict[str, dict[str, float]]] = {}
    fallbacks = 0

    for zid, orig_fid in fids:
        mask = zones == zid
        entry: dict[str, dict[str, float]] = {}
        needs_fallback = not np.any(mask)
        if not needs_fallback:
            for rname, arr in rasters.items():
                vals = arr[mask]
                vals = vals[~np.isnan(vals)]
                if vals.size == 0:
                    needs_fallback = True
                    break
                entry[rname] = {
                    "min": float(np.min(vals)),
                    "max": float(np.max(vals)),
                    "mean": float(np.mean(vals)),
                }

        if needs_fallback:
            fallbacks += 1
            feat = layer.GetFeature(orig_fid)
            geom = feat.GetGeometryRef()
            env = geom.GetEnvelope()
            c0 = max(0, int(np.floor((env[0] - geotransform[0]) / geotransform[1])) - 1)
            c1 = min(nx, int(np.ceil((env[1] - geotransform[0]) / geotransform[1])) + 1)
            r0 = max(0, int(np.floor((env[3] - geotransform[3]) / geotransform[5])) - 1)
            r1 = min(ny, int(np.ceil((env[2] - geotransform[3]) / geotransform[5])) + 1)
            sub_nx = max(1, c1 - c0)
            sub_ny = max(1, r1 - r0)
            sub_gt = (
                geotransform[0] + c0 * geotransform[1],
                geotransform[1],
                0.0,
                geotransform[3] + r0 * geotransform[5],
                0.0,
                geotransform[5],
            )
            single_ds = mem_drv.CreateDataSource("single_mem")
            sl = single_ds.CreateLayer("single", srs=layer.GetSpatialRef(), geom_type=geom.GetGeometryType())
            sf = ogr.Feature(sl.GetLayerDefn())
            sf.SetGeometry(geom.Clone())
            sl.CreateFeature(sf)

            entry = {}
            for touched_opt in ("ALL_TOUCHED=FALSE", "ALL_TOUCHED=TRUE"):
                sds = gdal.GetDriverByName("MEM").Create("", sub_nx, sub_ny, 1, gdal.GDT_Byte)
                sds.SetGeoTransform(sub_gt)
                sds.SetProjection(projection)
                sds.GetRasterBand(1).Fill(0)
                gdal.RasterizeLayer(sds, [1], sl, burn_values=[1], options=[touched_opt])
                smask = sds.GetRasterBand(1).ReadAsArray() == 1
                if not np.any(smask):
                    continue
                ok = True
                temp_entry: dict[str, dict[str, float]] = {}
                for rname, arr in rasters.items():
                    vals = arr[r0:r1, c0:c1][smask]
                    vals = vals[~np.isnan(vals)]
                    if vals.size == 0:
                        ok = False
                        break
                    temp_entry[rname] = {
                        "min": float(np.min(vals)),
                        "max": float(np.max(vals)),
                        "mean": float(np.mean(vals)),
                    }
                if ok:
                    entry = temp_entry
                    print(
                        f"    [fallback] FID={orig_fid} PARCEL={feat.GetField('PARCEL_NUM')} "
                        f"resolved via individual rasterization ({touched_opt})"
                    )
                    break

            if not entry:
                pt = geom.PointOnSurface()
                col = int(np.clip((pt.GetX() - geotransform[0]) / geotransform[1], 0, nx - 1))
                row = int(np.clip((pt.GetY() - geotransform[3]) / geotransform[5], 0, ny - 1))
                for rname, arr in rasters.items():
                    v = float(arr[row, col])
                    if np.isnan(v):
                        raise RuntimeError(
                            f"No valid raster cell for FID={orig_fid} ({feat.GetField('PARCEL_NUM')}) in {rname}"
                        )
                    entry[rname] = {"min": v, "max": v, "mean": v}
                print(
                    f"    [fallback] FID={orig_fid} PARCEL={feat.GetField('PARCEL_NUM')} "
                    f"resolved via PointOnSurface pixel ({row}, {col})"
                )

        results[orig_fid] = entry

    if fallbacks:
        print(f"  Total fallback features handled: {fallbacks}")
    return results


def create_shapefile_copy(
    src_layer: ogr.Layer,
    out_shp: Path,
    extra_fields: list[tuple[str, int]] | None = None,
    extra_values: dict[int, dict[str, float]] | None = None,
    skip_fields: set[str] | None = None,
) -> None:
    """Export an OGR layer to an ESRI Shapefile with clean DBF-safe field names."""
    skip_fields = skip_fields or set()
    shp_drv = ogr.GetDriverByName("ESRI Shapefile")
    if out_shp.exists():
        shp_drv.DeleteDataSource(str(out_shp))

    out_ds = shp_drv.CreateDataSource(str(out_shp))
    srs = src_layer.GetSpatialRef()
    out_lyr = out_ds.CreateLayer(
        out_shp.stem,
        srs=srs,
        geom_type=src_layer.GetGeomType(),
        options=["ENCODING=UTF-8"],
    )

    src_defn = src_layer.GetLayerDefn()
    copied_fields: list[str] = []
    for i in range(src_defn.GetFieldCount()):
        fdef = src_defn.GetFieldDefn(i)
        fname = fdef.GetName()
        if fname in skip_fields:
            continue
        if len(fname) > 10:
            raise ValueError(f"Field name exceeds 10-char DBF limit: {fname}")
        new_fdef = ogr.FieldDefn(fname, fdef.GetType())
        new_fdef.SetWidth(fdef.GetWidth())
        new_fdef.SetPrecision(fdef.GetPrecision())
        out_lyr.CreateField(new_fdef)
        copied_fields.append(fname)

    if extra_fields:
        for fname, ftype in extra_fields:
            if len(fname) > 10:
                raise ValueError(f"New field name exceeds 10-char DBF limit: {fname}")
            fdef = ogr.FieldDefn(fname, ftype)
            if ftype == ogr.OFTReal:
                fdef.SetWidth(18)
                fdef.SetPrecision(6)
            out_lyr.CreateField(fdef)

    out_defn = out_lyr.GetLayerDefn()
    src_layer.ResetReading()
    for feat in src_layer:
        fid = feat.GetFID()
        out_feat = ogr.Feature(out_defn)
        geom = feat.GetGeometryRef()
        if geom is not None:
            out_feat.SetGeometry(geom.Clone())
        for fname in copied_fields:
            val = feat.GetField(fname)
            if val is not None:
                out_feat.SetField(fname, val)
        if extra_values and fid in extra_values:
            for fname, val in extra_values[fid].items():
                out_feat.SetField(fname, round(float(val), 6))
        out_lyr.CreateFeature(out_feat)
        out_feat = None

    out_ds.FlushCache()
    out_ds = None


def create_empty_roads_shapefile(out_shp: Path, srs) -> None:
    """Create an empty polyline shapefile matching the parcels' CRS."""
    shp_drv = ogr.GetDriverByName("ESRI Shapefile")
    if out_shp.exists():
        shp_drv.DeleteDataSource(str(out_shp))
    out_ds = shp_drv.CreateDataSource(str(out_shp))
    out_lyr = out_ds.CreateLayer(
        out_shp.stem,
        srs=srs,
        geom_type=ogr.wkbLineString,
        options=["ENCODING=UTF-8"],
    )
    id_field = ogr.FieldDefn("Id", ogr.OFTInteger)
    id_field.SetWidth(6)
    out_lyr.CreateField(id_field)
    out_ds.FlushCache()
    out_ds = None


def zip_shapefile(shp_path: Path, zip_path: Path) -> list[str]:
    """Zip a shapefile and all its sidecar files into a flat archive."""
    stem = shp_path.stem
    sidecars = sorted(
        p for p in shp_path.parent.iterdir()
        if p.is_file() and p.stem == stem and p.suffix.lower() != ".zip"
    )
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for f in sidecars:
            zf.write(f, arcname=f.name)
    return [p.name for p in sidecars]


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    RASTER_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Inspect GDB
    inspect_gdb(GDB_PATH)

    # Open DEM
    rds = gdal.Open(str(GDB_PATH))
    dem_gt = rds.GetGeoTransform()
    dem_proj = rds.GetProjection()
    dem_nx, dem_ny = rds.RasterXSize, rds.RasterYSize
    dem_band = rds.GetRasterBand(1)
    dem_nodata = dem_band.GetNoDataValue()
    dem = dem_band.ReadAsArray().astype(np.float64)
    if dem_nodata is not None:
        dem[dem == dem_nodata] = np.nan
    dem[np.abs(dem) > 1e20] = np.nan

    # Open vectors
    vds = ogr.Open(str(GDB_PATH))
    old_lyr = vds.GetLayerByName(OLD_LAYER_NAME)
    new_lyr = vds.GetLayerByName(NEW_LAYER_NAME)
    parcels_srs = new_lyr.GetSpatialRef()

    # 2. Slope raster (degrees)
    print("\n" + "=" * 72)
    print("2. COMPUTING SLOPE RASTER (DEGREES, HORN'S 3x3 METHOD)")
    print("=" * 72)
    slope = compute_slope_horn_degrees(dem, abs(dem_gt[1]), abs(dem_gt[5]))
    slope_tif = RASTER_DIR / "valmeyer_slope_deg.tif"
    write_geotiff(slope_tif, slope, dem_gt, dem_proj)
    valid_slope = slope[~np.isnan(slope)]
    print(f"  Saved: {slope_tif}")
    print(
        f"  Slope range: min={valid_slope.min():.4f}°, "
        f"max={valid_slope.max():.4f}°, mean={valid_slope.mean():.4f}°"
    )

    # 3. Euclidean Distance raster (meters)
    print("\n" + "=" * 72)
    print("3. COMPUTING EUCLIDEAN DISTANCE RASTER (METERS)")
    print("=" * 72)
    dist, dist_gt = compute_euclidean_distance(
        old_lyr,
        dem_gt,
        dem_nx,
        dem_ny,
        dem_proj,
        cell_size=DIST_CELL_SIZE_M,
        max_dist=MAX_DIST_M,
    )
    dist_tif = RASTER_DIR / "valmeyer_dist_m.tif"
    write_geotiff(dist_tif, dist, dist_gt, dem_proj)
    valid_dist = dist[~np.isnan(dist)]
    print(f"  Saved: {dist_tif}")
    print(
        f"  Grid: {dist.shape[1]} cols x {dist.shape[0]} rows | "
        f"cell={DIST_CELL_SIZE_M:.1f} m | max_dist={MAX_DIST_M:.0f} m"
    )
    print(
        f"  Snap lower-left: ({dist_gt[0]:.4f}, {dist_gt[3] + dist_gt[5] * dist.shape[0]:.4f}) "
        f"(matches DEM lower-left)"
    )
    print(
        f"  Distance range (<= {MAX_DIST_M:.0f} m): min={valid_dist.min():.2f} m, "
        f"max={valid_dist.max():.2f} m, mean={valid_dist.mean():.2f} m"
    )

    # 4. Zonal Statistics on new_valmeyer_parcels
    print("\n" + "=" * 72)
    print("4. RUNNING ZONAL STATISTICS ON new_valmeyer_parcels")
    print("=" * 72)
    print("  Computing DEM & Slope zonal stats on native DEM grid...")
    zs_terrain = zonal_stats_per_feature(
        new_lyr,
        {"elev": dem, "slope": slope},
        dem_gt,
        dem_proj,
    )
    print("  Computing Distance zonal stats on 10 m DEM-snapped grid...")
    zs_dist = zonal_stats_per_feature(
        new_lyr,
        {"dist": dist},
        dist_gt,
        dem_proj,
    )

    # 5. Assemble attributes
    new_fields = [
        ("min_elev", ogr.OFTReal),
        ("max_elev", ogr.OFTReal),
        ("mean_elev", ogr.OFTReal),
        ("min_slope", ogr.OFTReal),
        ("max_slope", ogr.OFTReal),
        ("mean_slope", ogr.OFTReal),
        ("move_dist", ogr.OFTReal),
    ]
    extra_values: dict[int, dict[str, float]] = {}
    new_lyr.ResetReading()
    csv_rows = []
    for feat in new_lyr:
        fid = feat.GetFID()
        row_vals = {
            "min_elev": zs_terrain[fid]["elev"]["min"],
            "max_elev": zs_terrain[fid]["elev"]["max"],
            "mean_elev": zs_terrain[fid]["elev"]["mean"],
            "min_slope": zs_terrain[fid]["slope"]["min"],
            "max_slope": zs_terrain[fid]["slope"]["max"],
            "mean_slope": zs_terrain[fid]["slope"]["mean"],
            "move_dist": zs_dist[fid]["dist"]["mean"],
        }
        extra_values[fid] = row_vals
        csv_rows.append({"PARCEL_NUM": feat.GetField("PARCEL_NUM"), **row_vals})

    # 6. Export shapefiles and zip each separately
    print("\n" + "=" * 72)
    print("5. EXPORTING SHAPEFILES AND ZIP ARCHIVES")
    print("=" * 72)
    # Skip auto-generated GDB 'Shape_Length' because 'Shape_Leng' already exists (DBF 10-char limit)
    new_shp = OUTPUT_DIR / "new_parcels.shp"
    old_shp = OUTPUT_DIR / "old_parcels.shp"
    roads_shp = OUTPUT_DIR / "new_roads.shp"

    create_shapefile_copy(
        new_lyr,
        new_shp,
        extra_fields=new_fields,
        extra_values=extra_values,
        skip_fields={"Shape_Length"},
    )
    create_shapefile_copy(
        old_lyr,
        old_shp,
        skip_fields={"Shape_Length"},
    )
    create_empty_roads_shapefile(roads_shp, parcels_srs)

    for shp in (new_shp, old_shp, roads_shp):
        zpath = OUTPUT_DIR / f"{shp.stem}.zip"
        members = zip_shapefile(shp, zpath)
        size_kb = zpath.stat().st_size / 1024.0
        print(f"  {zpath.name:<18} ({size_kb:6.1f} KB) <- {members}")

    # Save CSV lookup table for easy quiz checking
    csv_path = OUTPUT_DIR / "new_parcels_attributes.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=["PARCEL_NUM"] + [f[0] for f in new_fields])
        writer.writeheader()
        for r in csv_rows:
            writer.writerow({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()})
    print(f"  Saved quiz lookup CSV: {csv_path}")

    # 7. Print summary statistics
    print("\n" + "=" * 72)
    print("6. SUMMARY STATISTICS — new_parcels (n = {})".format(len(extra_values)))
    print("=" * 72)
    print(f"{'Field':<12} {'Min':>14} {'Max':>14} {'Mean':>14} {'Nulls':>8}")
    print("-" * 66)
    for fname, _ in new_fields:
        vals = np.array([v[fname] for v in extra_values.values()], dtype=np.float64)
        n_null = int(np.isnan(vals).sum())
        print(f"{fname:<12} {np.nanmin(vals):>14.4f} {np.nanmax(vals):>14.4f} {np.nanmean(vals):>14.4f} {n_null:>8}")

    # Also show old_parcels reference stats for comparison
    print("\n" + "=" * 72)
    print(f"REFERENCE COMPARISON — old_parcels (n = {old_lyr.GetFeatureCount()})")
    print("=" * 72)
    print(f"{'Field':<12} {'Min':>14} {'Max':>14} {'Mean':>14}")
    print("-" * 56)
    for fname in ("min_elev", "max_elev", "mean_elev", "min_slope", "max_slope", "mean_slope"):
        old_lyr.ResetReading()
        vals = np.array([f.GetField(fname) for f in old_lyr], dtype=np.float64)
        print(f"{fname:<12} {np.nanmin(vals):>14.4f} {np.nanmax(vals):>14.4f} {np.nanmean(vals):>14.4f}")

    print("\nDONE! All outputs are ready in:", OUTPUT_DIR)


if __name__ == "__main__":
    main()
