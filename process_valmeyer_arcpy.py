"""Automated GIS processing for the Moving Valmeyer assignment using ArcGIS Pro arcpy.

Runs official ArcGIS Pro 3.8 Spatial Analyst tools to guarantee exact parity with
the Coursera assignment instructions and quiz:
  1. Copy source data into output/Valmeyer_Processed.gdb (leaving source untouched).
  2. Set Snap Raster and Extent environment variables to valmeyer_dem_10m.
  3. Compute Slope raster (DEGREE) from valmeyer_dem_10m.
  4. Compute Euclidean Distance raster (max distance = 5000 m, cell size = 10 m)
     from old_valmeyer_parcels with Snap Raster and Extent = valmeyer_dem_10m.
  5. Run ZonalStatisticsAsTable (MIN_MAX_MEAN) on new_valmeyer_parcels using
     PARCEL_NUM as the zone field for DEM, Slope, and Distance rasters.
  6. Attach exact shapefile-safe fields:
       min_elev, max_elev, mean_elev
       min_slope, max_slope, mean_slope
       move_dist
  7. Export new_parcels, old_parcels, and an empty new_roads polyline shapefile
     (matching CRS) into output/, and zip each shapefile separately for ArcGIS Online.
  8. Report summary statistics and any null/missing parcels, and save CSV lookup.
"""

from __future__ import annotations

import csv
import shutil
import zipfile
from pathlib import Path

import arcpy
from arcpy.sa import EucDistance, Slope, ZonalStatisticsAsTable

WORKSPACE = Path(__file__).resolve().parent
SRC_GDB = WORKSPACE / "Valmeyer_IL.gdb"
OUTPUT_DIR = WORKSPACE / "output"
OUT_GDB = OUTPUT_DIR / "Valmeyer_Processed.gdb"
RASTER_DIR = OUTPUT_DIR / "rasters"

OLD_NAME = "old_valmeyer_parcels"
NEW_NAME = "new_valmeyer_parcels"
DEM_NAME = "valmeyer_dem_10m"

ZONE_FIELD = "PARCEL_NUM"
NEW_FIELDS = [
    "min_elev",
    "max_elev",
    "mean_elev",
    "min_slope",
    "max_slope",
    "mean_slope",
    "move_dist",
]


def remove_shapefile_family(shp_path: Path) -> None:
    stem = shp_path.stem
    if not shp_path.parent.exists():
        return
    for p in shp_path.parent.iterdir():
        if p.is_file() and p.stem == stem and p.suffix.lower() != ".zip":
            p.unlink()


def zip_shapefile(shp_path: Path, zip_path: Path) -> list[str]:
    stem = shp_path.stem
    sidecars = sorted(
        p
        for p in shp_path.parent.iterdir()
        if p.is_file() and p.stem == stem and p.suffix.lower() != ".zip" and p.suffix.lower() != ".lock"
    )
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for f in sidecars:
            zf.write(f, arcname=f.name)
    return [p.name for p in sidecars]


def read_zonal_dict(table_path: str, zone_field: str) -> dict[str, dict[str, float]]:
    out: dict[str, dict[str, float]] = {}
    fields = [zone_field, "MIN", "MAX", "MEAN"]
    with arcpy.da.SearchCursor(table_path, fields) as cur:
        for row in cur:
            out[str(row[0])] = {
                "MIN": float(row[1]) if row[1] is not None else None,
                "MAX": float(row[2]) if row[2] is not None else None,
                "MEAN": float(row[3]) if row[3] is not None else None,
            }
    return out


def export_clean_shapefile(in_fc: str, out_shp: Path, skip_fields: set[str] | None = None) -> None:
    """Export FC to shapefile, dropping duplicate/auto fields cleanly."""
    skip_fields = {s.lower() for s in (skip_fields or set())}
    remove_shapefile_family(out_shp)

    fms = arcpy.FieldMappings()
    for fld in arcpy.ListFields(in_fc):
        if fld.type in ("OID", "Geometry") or fld.name.lower() in skip_fields:
            continue
        fm = arcpy.FieldMap()
        fm.addInputField(in_fc, fld.name)
        out_fld = fm.outputField
        out_fld.name = fld.name[:10]
        out_fld.aliasName = fld.name[:10]
        fm.outputField = out_fld
        fms.addFieldMap(fm)

    arcpy.conversion.ExportFeatures(
        in_features=in_fc,
        out_features=str(out_shp),
        field_mapping=fms,
    )


def main() -> None:
    arcpy.env.overwriteOutput = True
    if arcpy.CheckExtension("Spatial") != "Available":
        raise RuntimeError("ArcGIS Spatial Analyst extension is not available.")
    arcpy.CheckOutExtension("Spatial")

    try:
        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        RASTER_DIR.mkdir(parents=True, exist_ok=True)

        # Recreate working geodatabase cleanly
        if OUT_GDB.exists():
            shutil.rmtree(OUT_GDB)
        arcpy.management.CreateFileGDB(str(OUTPUT_DIR), OUT_GDB.name)

        src_old = str(SRC_GDB / OLD_NAME)
        src_new = str(SRC_GDB / NEW_NAME)
        src_dem = str(SRC_GDB / DEM_NAME)

        out_old = str(OUT_GDB / "old_parcels")
        out_new = str(OUT_GDB / "new_parcels")
        out_dem = str(OUT_GDB / DEM_NAME)
        out_roads = str(OUT_GDB / "new_roads")

        print("=" * 72)
        print("1. INSPECTING SOURCE GDB & COPYING TO Valmeyer_Processed.gdb")
        print("=" * 72)
        arcpy.env.workspace = str(SRC_GDB)
        print("Feature classes:", arcpy.ListFeatureClasses())
        print("Rasters        :", arcpy.ListRasters())
        dem_desc = arcpy.Describe(src_dem)
        sr = dem_desc.spatialReference
        print(f"DEM CRS        : {sr.name} (WKID: {sr.factoryCode})")
        print(f"DEM cell size  : {dem_desc.meanCellWidth:.6f} x {dem_desc.meanCellHeight:.6f}")
        print(f"DEM extent     : {dem_desc.extent}")

        arcpy.management.CopyFeatures(src_old, out_old)
        arcpy.management.CopyFeatures(src_new, out_new)
        arcpy.management.CopyRaster(src_dem, out_dem)

        # Empty roads polyline FC in same CRS (ready for ArcGIS Pro / AGOL digitizing)
        arcpy.management.CreateFeatureclass(
            out_path=str(OUT_GDB),
            out_name="new_roads",
            geometry_type="POLYLINE",
            spatial_reference=sr,
        )

        # Environment settings matching assignment PDF
        arcpy.env.snapRaster = out_dem
        arcpy.env.extent = out_dem

        print("\n" + "=" * 72)
        print("2. COMPUTING SLOPE (DEGREES) — arcpy.sa.Slope")
        print("=" * 72)
        slope_ras = Slope(out_dem, output_measurement="DEGREE")
        out_slope_gdb = str(OUT_GDB / "valmeyer_slope_deg")
        slope_ras.save(out_slope_gdb)
        out_slope_tif = RASTER_DIR / "valmeyer_slope_deg.tif"
        arcpy.management.CopyRaster(out_slope_gdb, str(out_slope_tif))
        print(f"  Saved: {out_slope_gdb}")
        print(f"  Saved: {out_slope_tif}")

        print("\n" + "=" * 72)
        print("3. COMPUTING EUCLIDEAN DISTANCE (max=5000 m, cell=10 m, snap/extent=DEM)")
        print("=" * 72)
        dist_ras = EucDistance(
            in_source_data=out_old,
            maximum_distance=5000,
            cell_size=10,
        )
        out_dist_gdb = str(OUT_GDB / "valmeyer_dist_m")
        dist_ras.save(out_dist_gdb)
        out_dist_tif = RASTER_DIR / "valmeyer_dist_m.tif"
        arcpy.management.CopyRaster(out_dist_gdb, str(out_dist_tif))
        dd = arcpy.Describe(out_dist_gdb)
        print(f"  Saved: {out_dist_gdb}")
        print(f"  Saved: {out_dist_tif}")
        print(f"  Cell size: {dd.meanCellWidth} x {dd.meanCellHeight} | Extent: {dd.extent}")

        print("\n" + "=" * 72)
        print("4. RUNNING ZONAL STATISTICS AS TABLE (MIN_MAX_MEAN)")
        print("=" * 72)
        zs_elev_tbl = str(OUT_GDB / "zs_elev")
        zs_slope_tbl = str(OUT_GDB / "zs_slope")
        zs_dist_tbl = str(OUT_GDB / "zs_dist")

        ZonalStatisticsAsTable(
            in_zone_data=out_new,
            zone_field=ZONE_FIELD,
            in_value_raster=out_dem,
            out_table=zs_elev_tbl,
            ignore_nodata="DATA",
            statistics_type="MIN_MAX_MEAN",
        )
        ZonalStatisticsAsTable(
            in_zone_data=out_new,
            zone_field=ZONE_FIELD,
            in_value_raster=out_slope_gdb,
            out_table=zs_slope_tbl,
            ignore_nodata="DATA",
            statistics_type="MIN_MAX_MEAN",
        )
        ZonalStatisticsAsTable(
            in_zone_data=out_new,
            zone_field=ZONE_FIELD,
            in_value_raster=out_dist_gdb,
            out_table=zs_dist_tbl,
            ignore_nodata="DATA",
            statistics_type="MIN_MAX_MEAN",
        )

        elev_map = read_zonal_dict(zs_elev_tbl, ZONE_FIELD)
        slope_map = read_zonal_dict(zs_slope_tbl, ZONE_FIELD)
        dist_map = read_zonal_dict(zs_dist_tbl, ZONE_FIELD)
        print(f"  Rows: zs_elev={len(elev_map)}, zs_slope={len(slope_map)}, zs_dist={len(dist_map)}")

        # Fill any narrow/sliver parcel missed by raster cell centers using native ArcPy
        all_pnums = [str(r[0]) for r in arcpy.da.SearchCursor(out_new, [ZONE_FIELD])]
        for label, rpath, zmap in [
            ("elev", out_dem, elev_map),
            ("slope", out_slope_gdb, slope_map),
            ("dist", out_dist_gdb, dist_map),
        ]:
            missed = [p for p in all_pnums if p not in zmap]
            if not missed:
                continue
            print(f"  Filling {len(missed)} missed parcel(s) in {label} via single-feature ZonalStats (cellSize=1m)...")
            prev_cs = arcpy.env.cellSize
            prev_ext = arcpy.env.extent
            prev_snap = arcpy.env.snapRaster
            try:
                arcpy.env.cellSize = 1
                arcpy.env.snapRaster = None
                for pnum in missed:
                    where = f"{arcpy.AddFieldDelimiters(out_new, ZONE_FIELD)} = '{pnum}'"
                    lyr_name = f"tmp_lyr_{label}"
                    arcpy.management.MakeFeatureLayer(out_new, lyr_name, where)
                    arcpy.env.extent = arcpy.Describe(lyr_name).extent
                    tmp_tbl = str(OUT_GDB / f"tmp_zs_{label}")
                    ZonalStatisticsAsTable(
                        in_zone_data=lyr_name,
                        zone_field=ZONE_FIELD,
                        in_value_raster=rpath,
                        out_table=tmp_tbl,
                        ignore_nodata="DATA",
                        statistics_type="MIN_MAX_MEAN",
                    )
                    single = read_zonal_dict(tmp_tbl, ZONE_FIELD)
                    if pnum in single:
                        zmap[pnum] = single[pnum]
                        print(f"    Filled {label} for {pnum}: {single[pnum]}")
                    arcpy.management.Delete(lyr_name)
                    arcpy.management.Delete(tmp_tbl)
            finally:
                arcpy.env.cellSize = prev_cs
                arcpy.env.extent = prev_ext
                arcpy.env.snapRaster = prev_snap

        # 5. Add exact shapefile-safe fields & populate
        print("\n" + "=" * 72)
        print("5. ATTACHING ATTRIBUTES TO new_parcels")
        print("=" * 72)
        existing_names = {f.name for f in arcpy.ListFields(out_new)}
        for fname in NEW_FIELDS:
            if fname not in existing_names:
                arcpy.management.AddField(out_new, fname, "DOUBLE")

        stats_vals: dict[str, list[float]] = {f: [] for f in NEW_FIELDS}
        null_counts: dict[str, int] = {f: 0 for f in NEW_FIELDS}
        missing_parcels: list[str] = []
        csv_rows: list[dict] = []

        cursor_fields = [ZONE_FIELD] + NEW_FIELDS
        with arcpy.da.UpdateCursor(out_new, cursor_fields) as cur:
            for row in cur:
                pnum = str(row[0])
                e = elev_map.get(pnum)
                s = slope_map.get(pnum)
                d = dist_map.get(pnum)

                vals = {
                    "min_elev": e["MIN"] if e else None,
                    "max_elev": e["MAX"] if e else None,
                    "mean_elev": e["MEAN"] if e else None,
                    "min_slope": s["MIN"] if s else None,
                    "max_slope": s["MAX"] if s else None,
                    "mean_slope": s["MEAN"] if s else None,
                    "move_dist": d["MEAN"] if d else None,
                }
                if any(v is None for v in vals.values()):
                    missing_parcels.append(pnum)
                for i, fname in enumerate(NEW_FIELDS, start=1):
                    v = vals[fname]
                    row[i] = v
                    if v is None:
                        null_counts[fname] += 1
                    else:
                        stats_vals[fname].append(v)
                cur.updateRow(row)
                csv_rows.append({"PARCEL_NUM": pnum, **vals})

        if missing_parcels:
            print(f"  WARNING: {len(missing_parcels)} parcel(s) missing zonal stats: {missing_parcels[:10]}")
        else:
            print("  All parcels populated with zero nulls!")

        # 6. Export shapefiles & zip separately
        print("\n" + "=" * 72)
        print("6. EXPORTING SHAPEFILES & ZIP ARCHIVES")
        print("=" * 72)
        new_shp = OUTPUT_DIR / "new_parcels.shp"
        old_shp = OUTPUT_DIR / "old_parcels.shp"
        roads_shp = OUTPUT_DIR / "new_roads.shp"

        export_clean_shapefile(out_new, new_shp, skip_fields={"Shape_Length"})
        export_clean_shapefile(out_old, old_shp, skip_fields={"Shape_Length"})
        export_clean_shapefile(out_roads, roads_shp, skip_fields={"Shape_Length"})

        for shp in (new_shp, old_shp, roads_shp):
            zp = OUTPUT_DIR / f"{shp.stem}.zip"
            members = zip_shapefile(shp, zp)
            print(f"  {zp.name:<18} ({zp.stat().st_size / 1024.0:6.1f} KB) <- {members}")

        csv_path = OUTPUT_DIR / "new_parcels_attributes.csv"
        with csv_path.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=["PARCEL_NUM"] + NEW_FIELDS)
            writer.writeheader()
            for r in csv_rows:
                writer.writerow(
                    {k: (round(v, 6) if isinstance(v, float) else ("" if v is None else v)) for k, v in r.items()}
                )
        print(f"  Saved quiz lookup CSV: {csv_path}")

        # 7. Summary stats
        total = int(arcpy.management.GetCount(out_new)[0])
        print("\n" + "=" * 72)
        print(f"7. SUMMARY STATISTICS (ArcGIS Pro 3.8 arcpy) — new_parcels (n = {total})")
        print("=" * 72)
        print(f"{'Field':<12} {'Min':>14} {'Max':>14} {'Mean':>14} {'Nulls':>8}")
        print("-" * 66)
        for fname in NEW_FIELDS:
            vs = stats_vals[fname]
            if vs:
                print(
                    f"{fname:<12} {min(vs):>14.4f} {max(vs):>14.4f} {sum(vs)/len(vs):>14.4f} {null_counts[fname]:>8}"
                )
            else:
                print(f"{fname:<12} {'N/A':>14} {'N/A':>14} {'N/A':>14} {null_counts[fname]:>8}")

        print("\nDONE! Official ArcGIS Pro outputs saved in:")
        print(f"  GDB : {OUT_GDB}")
        print(f"  ZIPs: {OUTPUT_DIR}")
    finally:
        arcpy.CheckInExtension("Spatial")


if __name__ == "__main__":
    main()
