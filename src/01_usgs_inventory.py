"""01 · USGS monitoring inventory, Point Conception to Malibu.

Every USGS monitoring location in the five coastal watersheds, what each one records, and for how long.

    python src/01_usgs_inventory.py

Writes to results/01_usgs_inventory/:
    region_watersheds.geojson            the region's watershed units (edge watersheds trimmed at HU12)
    table_watershed_edge_decisions.csv   which edge units were kept or dropped, and why
    table_monitoring_locations.csv       one row per location: type, watershed, coordinates, record spans
    table_time_series.csv                one row per data series: parameter, daily/continuous/field, dates
    table_gauges_by_year.csv             daily-flow gauges on record every five years, by watershed
    region_summary.json                  headline counts, the five-year counts, gauge and well points
    QC_report.md                         what came back, what was set aside, anything odd
"""
import datetime as dt
import json

import numpy as np
import pandas as pd

import hydro_engine as he

OUT = he.results_dir("01_usgs_inventory")
YEARS = list(range(1915, he.current_water_year(), 5))   # every five years through the last complete water year


def tidy(df, data_type=None):
    """One tidy row per series, whichever metadata collection it came from."""
    col = he.col
    out = pd.DataFrame({
        "monitoring_location_id": col(df, "monitoring_location_id").astype(str),
        "parameter_code": col(df, "parameter_code").astype(str).str.zfill(5),
        "parameter_name": col(df, "parameter_name"),
        "statistic_id": col(df, "statistic_id"),
        "data_type": data_type if data_type else col(df, "data_type"),
        "computation_period": col(df, "computation_period_identifier"),
        "unit": col(df, "unit_of_measure"),
        "begin": pd.to_datetime(col(df, "begin"), errors="coerce", utc=True).dt.tz_localize(None),
        "end": pd.to_datetime(col(df, "end"), errors="coerce", utc=True).dt.tz_localize(None),
    })
    if out["data_type"].isna().all():         # some responses carry only the computation period
        daily = out["computation_period"].astype(str).str.lower().str.startswith("daily")
        out["data_type"] = np.where(daily, "Daily values", "Continuous values")
    return out


def span(series, mask, label):
    g = series[mask].groupby("monitoring_location_id").agg(**{
        f"{label}_begin": ("begin", "min"), f"{label}_end": ("end", "max")})
    g[f"{label}_years"] = ((g[f"{label}_end"] - g[f"{label}_begin"]).dt.days / 365.25).round(1)
    return g


def main():
    wd = he.waterdata()
    col = he.col

    # 1 · The region: five coastal HUC8s, with the two edge watersheds trimmed at HU12.
    units, decisions, wbd_source = he.fetch_watersheds()
    bbox = he.region_bbox(units)
    print(f"{len(units)} watershed units from {wbd_source}")

    # 2 · Every monitoring location in the box, then only those inside the region.
    raw = he.fetch_region(wd.get_monitoring_locations, "monitoring locations", bbox)
    he.need(len(raw), "No monitoring locations came back for the region.")
    lon, lat = he.xy_from(raw)
    huc8, huc12, unit_name = he.assign_watersheds(lon, lat, units)
    sites = pd.DataFrame({
        "monitoring_location_id": col(raw, "monitoring_location_id").astype(str),
        "name": col(raw, "monitoring_location_name"),
        "agency": col(raw, "agency_code"),
        "site_type_code": col(raw, "site_type_code"),
        "site_type": col(raw, "site_type"),
        "lon": lon, "lat": lat,
        "huc8": huc8, "huc12": huc12, "subwatershed": unit_name,
        "drainage_area_mi2": pd.to_numeric(col(raw, "drainage_area"), errors="coerce"),
        "well_depth_ft": pd.to_numeric(col(raw, "well_constructed_depth"), errors="coerce"),
    })
    sites["watershed"] = sites["huc8"].map(he.HUC8).fillna("")
    sites["family"] = sites["site_type_code"].map(he.family_of)
    n_box, n_nocoord = len(sites), int((~np.isfinite(sites.lon)).sum())
    dupes = int(sites.monitoring_location_id.duplicated().sum())
    sites = (sites[sites.huc8 != ""].drop_duplicates("monitoring_location_id")
             .sort_values("lon").reset_index(drop=True))
    print(f"{n_box:,} locations in the box → {len(sites):,} inside the region")

    # 3 · What each location records: daily and continuous series, plus field measurements.
    try:
        ts_raw = he.fetch_region(wd.get_combined_metadata, "daily and continuous series", bbox, skip_geometry=True)
    except he.EngineError as e:
        print(f"  {e}\n  Using the time-series catalog instead.")
        ts_raw = he.fetch_region(wd.get_time_series_metadata, "daily and continuous series", bbox, skip_geometry=True)
    try:
        fm_raw = he.fetch_region(wd.get_field_measurements_metadata, "field-measurement series", bbox,
                                 skip_geometry=True)
    except he.EngineError as e:
        print(f"  {e}\n  Continuing without field measurements (most groundwater levels); rerun later to add them.")
        fm_raw = pd.DataFrame()

    series = pd.concat([tidy(ts_raw), tidy(fm_raw, "Field measurements")], ignore_index=True)
    in_region = series.monitoring_location_id.isin(sites.monitoring_location_id)
    n_outside = int((~in_region).sum())
    series = series[in_region].drop_duplicates(
        ["monitoring_location_id", "parameter_code", "statistic_id", "data_type", "begin", "end"])
    series["theme"] = series.parameter_code.map(he.theme_of)
    series["years"] = ((series.end - series.begin).dt.days / 365.25).round(1)
    series = series.merge(sites[["monitoring_location_id", "name", "watershed", "huc8", "family", "lon", "lat"]],
                          on="monitoring_location_id", how="left").sort_values(["lon", "parameter_code"])
    print(f"{len(series):,} series at {series.monitoring_location_id.nunique():,} locations")

    # 4 · One row per location: themes, record spans and whether it still reports.
    is_daily_q = (series.theme == "discharge") & series.data_type.str.contains("Daily", na=False) & \
                 (series.statistic_id.astype(str) == "00003")
    is_gw = series.theme == "groundwater level"
    is_wq = series.theme.isin(["turbidity and sediment", "water-quality sensors"]) & \
            series.data_type.str.contains("Continuous", na=False)
    themes = series.groupby("monitoring_location_id").theme.agg(lambda t: "; ".join(sorted(set(t))))
    summary = (sites.set_index("monitoring_location_id")
               .join(themes.rename("themes"))
               .join(span(series, is_daily_q, "discharge_daily"))
               .join(span(series, is_gw, "groundwater"))
               .join(span(series, is_wq, "wq_sensor"))
               .join(series.groupby("monitoring_location_id").size().rename("n_series"))
               .reset_index())
    summary["n_series"] = summary["n_series"].fillna(0).astype(int)
    since = he.last_complete_water_year_start()
    summary["active"] = (series.groupby("monitoring_location_id").end.max()
                         .reindex(summary.monitoring_location_id).ge(since).to_numpy())

    # 5 · Regional counts: gauges = locations with a daily-flow record; wells = locations with
    #     groundwater levels. "Reporting" = a record that reaches the start of the last complete water year.
    gauges = summary[summary.discharge_daily_years.notna()]
    wells = summary[summary.groundwater_years.notna()]
    by_year = pd.DataFrame({ws: [int(((g.discharge_daily_begin.dt.year <= y) & (g.discharge_daily_end.dt.year >= y)).sum())
                                 for y in YEARS]
                            for ws, g in ((w, gauges[gauges.watershed == w]) for w in he.HUC8.values())},
                           index=pd.Index(YEARS, name="year"))
    counts = {
        "locations": len(summary), "series": len(series),
        "gauges": len(gauges), "gauges_reporting": int((gauges.discharge_daily_end >= since).sum()),
        "wells": len(wells), "wells_reporting": int((wells.groundwater_end >= since).sum()),
        "reporting_since": since.date().isoformat(),
    }
    print(f"{counts['gauges']} daily-flow gauges ({counts['gauges_reporting']} reporting); "
          f"{counts['wells']:,} wells ({counts['wells_reporting']} reporting)")

    # 6 · Save.
    def iso(v):
        return None if pd.isna(v) else pd.Timestamp(v).date().isoformat()

    summary.to_csv(OUT / "table_monitoring_locations.csv", index=False)
    series.to_csv(OUT / "table_time_series.csv", index=False)
    decisions.to_csv(OUT / "table_watershed_edge_decisions.csv", index=False)
    by_year.to_csv(OUT / "table_gauges_by_year.csv")
    with open(OUT / "region_watersheds.geojson", "w") as f:
        json.dump(he.watersheds_geojson(units), f)
    with open(OUT / "region_summary.json", "w") as f:
        json.dump({
            "generated": he.today().isoformat(), "region": he.REGION_NAME, "boundaries": wbd_source,
            "counts": counts, "years": YEARS, "order": list(he.HUC8.values()),
            "gauges_by_year": {ws: by_year[ws].tolist() for ws in by_year.columns},
            "gauges": [[round(r.lon, 4), round(r.lat, 4), int(r.discharge_daily_end >= since), r.name,
                        iso(r.discharge_daily_begin), iso(r.discharge_daily_end), r.watershed]
                       for r in gauges.itertuples()],
            "wells": [[round(r.lon, 4), round(r.lat, 4), int(r.groundwater_end >= since)] for r in wells.itertuples()],
        }, f, separators=(",", ":"))

    table = pd.crosstab(summary.watershed, summary.family, margins=True, margins_name="Total")
    qc = [
        "# Inventory QC report", "",
        f"- Retrieved {dt.datetime.now():%Y-%m-%d %H:%M}; engine {he.ENGINE_VERSION}; boundaries: {wbd_source}",
        f"- The bounding box returned {n_box:,} locations; {len(summary):,} fall inside the region",
        f"- {n_nocoord} locations had no coordinates; {dupes} duplicate ids were removed",
        f"- {len(series):,} series kept; {n_outside:,} series belonged to locations outside the region",
        f"- Series missing a first or last date: {int(series.begin.isna().sum() + series.end.isna().sum())}",
        f"- Series whose last date precedes their first: {int((series.end < series.begin).sum())}",
        f"- 'Reporting' means the record reaches {counts['reporting_since']}, the start of the last complete water year",
        "", "## Locations by watershed and type", "", "```", table.to_string(), "```",
    ]
    (OUT / "QC_report.md").write_text("\n".join(qc))
    print(f"Saved to {OUT}/")


if __name__ == "__main__":
    main()
