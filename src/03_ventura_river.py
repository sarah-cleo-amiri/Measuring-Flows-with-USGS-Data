"""03 · Ventura River: flow, floods and sediment.

Every USGS daily-flow record in the Ventura River watershed (14 gauges), centered on the Ventura River
near Ventura at Foster Park (USGS-11118500), gauged since 1929. Pulls daily flow, annual peaks, daily
suspended sediment and 15-minute storm flow, then computes the statistics the dashboard reports.
Nothing is estimated or gap-filled; USGS approval status and qualifiers are kept.

    python src/03_ventura_river.py

Writes to results/03_ventura_river/:
    table_gauges.csv                       each gauge: location, first and last day, coverage, share provisional
    table_gauge_years.csv                  days on record per gauge and water year
    table_daily_flow_all_gauges.csv        every daily value, with approval status and qualifiers
    table_annual_peaks_all_gauges.csv      annual peak flows at every gauge
    table_foster_park_peaks.csv            Foster Park peaks with Weibull and log-Pearson III return periods
    table_flood_frequency_exploratory.csv  log-Pearson III return levels (exploratory, see below)
    table_water_years_foster_park.csv      runoff, wet/dry ratio, flowing days and flashiness per water year
    table_sediment_daily.csv               daily sediment concentration and discharge, paired with flow
    table_sediment_rating.csv              the two-segment sediment rating (and the one-line fit for comparison)
    table_sediment_loads.csv               yearly suspended-sediment load, complete years only
    table_storms.csv                       the biggest storms since 1988
    table_storms_15min.csv                 their 15-minute flows, hours from the peak, and screening flags
    summary.json                           the headline numbers
    QC_report.md                           what came back, what was left out, and the caveats

Flood frequency is exploratory: log-Pearson III with station skew only. Official design values come from
USGS Bulletin 17C (PeakFQ: regional skew, expected-moments fitting, low-outlier tests).
"""
import datetime as dt
import json

import numpy as np
import pandas as pd
from scipy import stats

import hydro_engine as he

OUT = he.results_dir("03_ventura_river")
TODAY = he.today().isoformat()

ANCHOR = "USGS-11118500"                     # Ventura River near Ventura (Foster Park), since 1929
GAUGES = {                                   # every USGS daily-flow gauge in the Ventura River watershed
    "USGS-11114495": "Matilija Cr below the reservoir",
    "USGS-11114500": "Matilija Cr above the reservoir",
    "USGS-11115500": "Matilija Cr at Matilija Hot Springs",
    "USGS-11116000": "North Fork Matilija Cr",
    "USGS-11116500": "Ventura R near Ojai",
    "USGS-11116550": "Ventura R near Meiners Oaks",
    "USGS-11117000": "San Antonio Cr near Ojai",
    "USGS-11117500": "San Antonio Cr at Casitas Springs",
    "USGS-11117600": "Coyote Cr near Oak View",
    "USGS-11117800": "Santa Ana Cr near Oak View",
    "USGS-11118000": "Coyote Cr near Ventura",
    "USGS-11118400": "Ventura R diversion near Ventura",
    "USGS-11118500": "Ventura R at Foster Park",
    "USGS-11118501": "Ventura R plus diversion (computed)",
}
PEAK_ONLY = {"USGS-11118700": "Casitas Cr tributary near Sea Cliff"}
SED_SITES = ["USGS-11118500", "USGS-11117500"]

MIN_DAYS = 330              # a water year needs this many days on record to be summed
MIN_FLOWING_DAYS = 30       # below this, the Richards-Baker index measures a dry bed, so it is left unscored
RETURN_PERIODS = [1.5, 2, 5, 10, 25, 50, 100, 200]
N_STORMS, STORMS_SINCE = 8, "1988-10-01"
CFS_DAY_TO_ACRE_FT = 1.98347

# USGS peak-flow qualifiers used as flags. The legacy peak file used numeric codes; the v1 API returns text labels
# (seen at Foster Park in November 2026: MAXDAILYMEAN, REGULATED, UNKNOWNREGULATION). Both forms are matched, and
# the QC report lists every qualifier seen so the match can be checked.
#   1 / MAXDAILYMEAN        discharge is a maximum daily average, not an instantaneous peak
#   6 / REGULATED           discharge affected by regulation or diversion
#   5 / UNKNOWNREGULATION   discharge affected to an unknown degree by regulation or diversion


def peak_flags(qualifier):
    """(daily_mean, regulated, regulation_unknown_degree) from one peak's qualifier string."""
    parts = [p.strip().upper().replace("_", "").replace(" ", "") for p in str(qualifier).split(",") if p.strip()]
    daily_mean = any(p == "1" or ("DAILY" in p and ("MEAN" in p or "AVERAGE" in p)) for p in parts)
    unknown = any(p == "5" or (("REGULAT" in p or "DIVERSION" in p) and "UNKNOWN" in p) for p in parts)
    regulated = any(p == "6" or (("REGULAT" in p or "DIVERSION" in p) and "UNKNOWN" not in p) for p in parts)
    return daily_mean, regulated, unknown


def leap(y):
    return y % 4 == 0 and (y % 100 != 0 or y % 400 == 0)


# ---- 1 · daily flow -------------------------------------------------------------------------------

def daily_flow(wd):
    meta = he.fetch(wd.get_monitoring_locations, "gauge locations", keep_geometry=True,
                    monitoring_location_id=list(GAUGES) + list(PEAK_ONLY))
    lonlat = {}
    if len(meta) and "geometry" in meta.columns:
        lon, lat = he.xy_from(meta)
        lonlat = dict(zip(meta["monitoring_location_id"].astype(str), zip(lon, lat)))

    frames, problems = [], []
    for sid, label in GAUGES.items():
        d = he.fetch(wd.get_daily, f"{label} daily flow", monitoring_location_id=sid, parameter_code="00060",
                     statistic_id="00003", time=f"1900-01-01/{TODAY}", skip_geometry=True)
        if d.empty:
            problems.append(f"{sid} {label}: no daily flow returned")
            continue
        units = set(he.col(d, "unit_of_measure").dropna().astype(str))
        if units - {"ft^3/s", "ft3/s", "cfs"}:
            problems.append(f"{sid} {label}: unexpected units {units}; skipped")
            continue
        frames.append(pd.DataFrame({
            "site": sid, "gauge": label, "date": he.naive(he.col(d, "time")).dt.normalize(),
            "cfs": pd.to_numeric(he.col(d, "value"), errors="coerce"),
            "approval": he.col(d, "approval_status").astype(str),
            "qualifier": he.col(d, "qualifier").map(he.qual)}))
        print(f"  {label}: {len(d):,} days")
    he.need(frames, "No daily flow came back from USGS. Wait a few minutes and run again.")

    daily = (pd.concat(frames, ignore_index=True).dropna(subset=["date"])
             .drop_duplicates(["site", "date"]).sort_values(["site", "date"]).reset_index(drop=True))
    daily["wy"] = he.water_year(daily.date)

    gauges = (daily.groupby(["site", "gauge"])
              .agg(first=("date", "min"), last=("date", "max"), days=("cfs", "count"),
                   provisional=("approval", lambda a: float(a.str.contains("Provisional", case=False).mean())),
                   zero_days=("cfs", lambda q: int((q == 0).sum())))
              .reset_index())
    gauges["span_days"] = (gauges["last"] - gauges["first"]).dt.days + 1
    gauges["coverage"] = (gauges.days / gauges.span_days).round(3)
    gauges["lon"] = gauges.site.map(lambda s: lonlat.get(s, (np.nan, np.nan))[0])
    gauges["lat"] = gauges.site.map(lambda s: lonlat.get(s, (np.nan, np.nan))[1])
    gauges["still_reporting"] = gauges["last"] >= pd.Timestamp(TODAY) - pd.Timedelta(days=60)
    gauges = gauges.sort_values(["lat", "first"], ascending=[False, True], na_position="last")   # upstream first

    years = (daily.dropna(subset=["cfs"]).groupby(["site", "wy"]).size().rename("days").reset_index())
    years["days_in_year"] = years.wy.map(lambda y: 366 if leap(y) else 365)
    return daily, gauges, years, problems


# ---- 2 · annual peaks and flood frequency ------------------------------------------------------------

def peak_flows(wd):
    raw = he.fetch(wd.get_peaks, "annual peaks", monitoring_location_id=list(GAUGES) + list(PEAK_ONLY),
                   parameter_code="00060", skip_geometry=True)
    he.need(not raw.empty, "No annual peaks came back from USGS. Wait a few minutes and run again.")
    peaks = pd.DataFrame({
        "site": he.col(raw, "monitoring_location_id").astype(str),
        "time": he.naive(he.col(raw, "time")),
        "cfs": pd.to_numeric(he.col(raw, "value"), errors="coerce"),
        "water_year": pd.to_numeric(he.col(raw, "water_year"), errors="coerce"),
        "qualifier": he.col(raw, "qualifier").map(he.qual)})
    peaks["water_year"] = peaks.water_year.fillna(he.water_year(peaks.time))
    peaks["gauge"] = peaks.site.map({**GAUGES, **PEAK_ONLY})
    peaks = peaks.dropna(subset=["water_year"]).sort_values(["site", "water_year"]).reset_index(drop=True)
    peaks["water_year"] = peaks.water_year.astype(int)
    flags = peaks.qualifier.map(peak_flags)
    peaks["daily_mean"] = flags.str[0]
    peaks["regulated"] = flags.str[1]
    peaks["regulation_unknown_degree"] = flags.str[2]
    return peaks


def flood_frequency(peaks):
    """Foster Park: Weibull plotting positions, and an exploratory log-Pearson III fit with station skew.
    The water year still in progress is left out, as are zero or missing peaks."""
    cwy = he.current_water_year()
    fp = peaks[(peaks.site == ANCHOR) & (peaks.cfs > 0) & (peaks.water_year < cwy)].copy()
    n_left_out = int(((peaks.site == ANCHOR) & ~(peaks.cfs > 0)).sum())
    x = np.log10(fp.cfs.values)
    m, sd, g = x.mean(), x.std(ddof=1), stats.skew(x, bias=False)
    fp["rank"] = fp.cfs.rank(ascending=False, method="first").astype(int)
    fp["T_weibull"] = (len(fp) + 1) / fp["rank"]
    fp["T_lp3"] = 1 / np.clip(1 - stats.pearson3.cdf(x, g, loc=m, scale=sd), 1e-6, None)
    levels = 10 ** stats.pearson3.ppf(1 - 1 / np.asarray(RETURN_PERIODS, float), g, loc=m, scale=sd)
    ffa = pd.DataFrame({"return_period_yr": RETURN_PERIODS, "annual_chance": [1 / t for t in RETURN_PERIODS],
                        "flow_cfs": np.round(levels, -1)})
    fit = {"n": len(fp), "first_wy": int(fp.water_year.min()), "last_wy": int(fp.water_year.max()),
           "mean_log10": round(float(m), 4), "sd_log10": round(float(sd), 4), "station_skew": round(float(g), 3),
           "zero_or_missing_left_out": n_left_out}
    return fp.reset_index(drop=True), ffa, fit


# ---- 3 · water years and flashiness -------------------------------------------------------------------

def water_years(daily):
    """Per water year at Foster Park: runoff, wet/dry against the median year, and the Richards-Baker index."""
    cwy = he.current_water_year()
    a = daily[daily.site == ANCHOR].sort_values("date")
    rows = []
    for wy, g in a.groupby("wy"):
        q = g.set_index("date").cfs.dropna()
        if wy >= cwy or len(q) < MIN_DAYS:
            continue
        consecutive = q.index.to_series().diff().dt.days.eq(1)
        dq = q.diff().abs()[consecutive]
        rb = float(dq.sum() / q.sum()) if q.sum() > 0 else np.nan
        flowing = int((q > 0).sum())
        rows.append({"wy": wy, "days": len(q), "flowing_days": flowing, "mean_cfs": q.mean(),
                     "runoff_acre_ft": q.mean() * (366 if leap(wy) else 365) * CFS_DAY_TO_ACRE_FT,
                     "richards_baker_raw": rb,
                     "richards_baker": rb if flowing >= MIN_FLOWING_DAYS else np.nan})
    yr = pd.DataFrame(rows)
    he.need(len(yr), f"Foster Park has no water year with at least {MIN_DAYS} days of flow in this download.")
    median = yr.runoff_acre_ft.median()
    yr["wet_dry_log10"] = np.log10(yr.runoff_acre_ft.where(yr.runoff_acre_ft > 0) / median)
    return yr, median


# ---- 4 · sediment ------------------------------------------------------------------------------------

def sediment(wd, daily):
    frames = []
    for sid in SED_SITES:
        for pc, name in (("80154", "ssc_mg_l"), ("80155", "sed_tons_day")):
            d = he.fetch(wd.get_daily, f"{GAUGES[sid]} {name}", monitoring_location_id=sid, parameter_code=pc,
                         statistic_id="00003", time=f"1900-01-01/{TODAY}", skip_geometry=True)
            if len(d):
                frames.append(pd.DataFrame({"site": sid, "date": he.naive(he.col(d, "time")).dt.normalize(),
                                            "variable": name,
                                            "value": pd.to_numeric(he.col(d, "value"), errors="coerce")}))
    if not frames:
        return pd.DataFrame(columns=["site", "date", "ssc_mg_l", "sed_tons_day", "cfs", "wy"])
    sed = (pd.concat(frames).dropna(subset=["date"]).drop_duplicates(["site", "date", "variable"])
           .pivot_table(index=["site", "date"], columns="variable", values="value").reset_index())
    sed.columns.name = None
    sed = sed.merge(daily[["site", "date", "cfs"]], on=["site", "date"], how="left")
    sed["wy"] = he.water_year(sed.date)
    return sed


def sediment_rating(sed):
    """Two-segment rating in log space at Foster Park: log10(SSC) = a + b1·log10(Q) + b2·max(log10(Q) − log10(Qb), 0),
    continuous at the break Qb, which is chosen by least squares on a 0.01 log-unit grid. The one-line fit is
    reported for comparison. Prediction band: fit ± 1.96 × residual standard deviation. Duan smearing factor
    for back-transforming to mg/L."""
    s0 = sed[sed.site == ANCHOR]
    if "ssc_mg_l" not in s0.columns:
        return None
    s0 = s0[(s0.ssc_mg_l > 0) & (s0.cfs > 0)]
    if len(s0) < 20:
        return None
    lx, ly = np.log10(s0.cfs.values), np.log10(s0.ssc_mg_l.values)
    sst = ((ly - ly.mean()) ** 2).sum()

    b_lin, a_lin = np.polyfit(lx, ly, 1)
    r2_lin = 1 - ((ly - (a_lin + b_lin * lx)) ** 2).sum() / sst

    lo, hi = np.percentile(lx, [5, 95])
    best = None
    for brk in np.arange(np.floor(lo * 100) / 100, hi, 0.01):
        X = np.column_stack([np.ones_like(lx), lx, np.maximum(lx - brk, 0)])
        coef, *_ = np.linalg.lstsq(X, ly, rcond=None)
        sse = ((ly - X @ coef) ** 2).sum()
        if best is None or sse < best[0]:
            best = (sse, brk, coef)
    sse, brk, (a0, b1, b2) = best
    resid = ly - (a0 + b1 * lx + b2 * np.maximum(lx - brk, 0))
    sigma = float(np.sqrt(sse / (len(lx) - 3)))
    return {
        "site": ANCHOR, "n_days": int(len(lx)), "water_years": f"{int(s0.wy.min())}–{int(s0.wy.max())}",
        "break_cfs": round(float(10 ** brk), 1), "intercept_log10": round(float(a0), 4),
        "slope_below_break": round(float(b1), 3), "slope_above_break": round(float(b1 + b2), 3),
        "r2_two_segment": round(float(1 - sse / sst), 3),
        "prediction_band_log10": round(1.96 * sigma, 3), "duan_smearing": round(float(np.mean(10 ** resid)), 3),
        "slope_one_line": round(float(b_lin), 3), "r2_one_line": round(float(r2_lin), 3),
    }


def sediment_loads(sed):
    if "sed_tons_day" not in sed:
        return pd.DataFrame(columns=["wy", "days", "tons"])
    t0 = sed[(sed.site == ANCHOR) & sed.sed_tons_day.notna()]
    loads = t0.groupby("wy").agg(days=("sed_tons_day", "count"), tons=("sed_tons_day", "sum")).reset_index()
    return loads[loads.days >= MIN_DAYS].reset_index(drop=True)


# ---- 5 · storms at 15-minute resolution ------------------------------------------------------------

REVIEWED = {   # windows flagged by inspection, in hours from the peak, with the reason
    "1995-01-10": (23.5, 37.5, "step jumps, flat runs and zero readings in mid-flood"),
}


def span_text(years):
    years = sorted(int(y) for y in years)
    if not years:
        return "none"
    return f"{years[0]}–{years[-1]}" if years == list(range(years[0], years[-1] + 1)) else ", ".join(map(str, years))


def screen(s, storm):
    """Screening flags for one storm (readings are flagged, never removed):
    'zero'     a zero reading within 72 h after a peak above 100 ft³/s;
    'flat'     part of a run of at least 8 identical readings (2 h) above 2% of the peak;
    'reviewed' inside a window flagged by inspection (REVIEWED), where the automatic screens catch only part."""
    peak = s.cfs.max()
    run_id = s.cfs.ne(s.cfs.shift()).cumsum()
    run_len = s.groupby(run_id).cfs.transform("size")
    flat = (run_len >= 8) & (s.cfs > 0.02 * peak)
    zero = (s.cfs == 0) & s.hours.between(0, 72) & (peak > 100)
    flag = np.where(zero, "zero", np.where(flat, "flat", ""))
    if storm in REVIEWED:
        lo, hi, _ = REVIEWED[storm]
        flag = np.where((flag == "") & s.hours.between(lo, hi), "reviewed", flag)
    return flag


def storms(wd, fp):
    """The biggest annual peaks at Foster Park since STORMS_SINCE, from two days before to four days after,
    screened by screen()."""
    cands = fp[fp.time >= STORMS_SINCE].nlargest(N_STORMS, "cfs")
    table, ribbons = [], []
    for _, r in cands.iterrows():
        t0 = r.time.normalize() - pd.Timedelta(days=2)
        t1 = r.time.normalize() + pd.Timedelta(days=4)
        d = he.fetch(wd.get_continuous, f"storm {r.time:%Y-%m-%d}", monitoring_location_id=ANCHOR,
                     parameter_code="00060", time=f"{t0:%Y-%m-%dT%H:%M:%SZ}/{t1:%Y-%m-%dT%H:%M:%SZ}")
        if d.empty:
            print(f"  storm {r.time:%Y-%m-%d}: no 15-minute data returned")
            continue
        s = pd.DataFrame({"time_utc": he.naive(he.col(d, "time")),
                          "cfs": pd.to_numeric(he.col(d, "value"), errors="coerce"),
                          "qualifier": he.col(d, "qualifier").map(he.qual)}).dropna(subset=["time_utc", "cfs"])
        if s.empty:
            continue
        s = s.sort_values("time_utc").reset_index(drop=True)
        peak = s.cfs.max()
        tpk = s.loc[s.cfs.idxmax(), "time_utc"]
        s["hours"] = (s.time_utc - tpk).dt.total_seconds() / 3600
        s["storm"] = f"{tpk:%Y-%m-%d}"
        s["flag"] = screen(s, s.storm.iloc[0])
        table.append({"storm": f"{tpk:%Y-%m-%d}", "peak_time_utc": tpk, "peak_15min_cfs": peak,
                      "annual_peak_cfs": r.cfs, "readings": len(s), "flagged_readings": int((s.flag != "").sum()),
                      "hours_recorded_after_peak": round(float(s.hours.max()), 2)})
        ribbons.append(s)
    storm_table = pd.DataFrame(table)
    rib = (pd.concat(ribbons, ignore_index=True) if ribbons
           else pd.DataFrame(columns=["time_utc", "cfs", "qualifier", "hours", "flag", "storm"]))
    return storm_table, rib, len(cands)


# ---- run ---------------------------------------------------------------------------------------------

def main():
    wd = he.waterdata()
    qc = []

    print("Daily flow")
    daily, gauges, gauge_years, problems = daily_flow(wd)
    a = daily[(daily.site == ANCHOR) & daily.cfs.notna()]
    he.need(len(a), "Foster Park returned no daily flow, so the remaining steps cannot run. Try again later.")
    q = np.sort(a.cfs.values)[::-1]
    half_days = int(np.searchsorted(np.cumsum(q) / q.sum(), 0.5) + 1)
    qc += ["## Daily flow", f"- {len(daily):,} daily values at {daily.site.nunique()} of {len(GAUGES)} gauges"] + \
          [f"- {p}" for p in problems]

    print("Annual peaks")
    peaks = peak_flows(wd)
    fp, ffa, fit = flood_frequency(peaks)
    qc += ["## Annual peaks", f"- {len(peaks)} peaks at {peaks.site.nunique()} gauges",
           f"- Foster Park: {fit['n']} peaks used (water years {fit['first_wy']}–{fit['last_wy']}); "
           f"{fit['zero_or_missing_left_out']} zero or missing left out; the water year in progress is left out",
           f"- Reported as daily means: {', '.join(map(str, fp[fp.daily_mean].water_year)) or 'none'}; "
           f"affected by regulation or diversion: {int(fp.regulated.sum())} of {len(fp)}; "
           f"affected to an unknown degree: {int(fp.regulation_unknown_degree.sum())} "
           f"({span_text(fp[fp.regulation_unknown_degree].water_year)}); "
           f"unaffected: {int((~fp.regulated & ~fp.regulation_unknown_degree).sum())} "
           f"({span_text(fp[~fp.regulated & ~fp.regulation_unknown_degree].water_year)})",
           "- Qualifiers seen on Foster Park peaks (check the two flags above against these): " +
           ("; ".join(f"{q or '(none)'} ×{n}" for q, n in fp.qualifier.value_counts(dropna=False).items()) or "none"),
           "- Flood frequency is exploratory: log-Pearson III with station skew only. Bulletin 17C (USGS PeakFQ, with "
           "regional skew, expected-moments fitting and low-outlier tests) is the standard for design values."]

    print("Water years")
    yr, median = water_years(daily)
    qc += ["## Water years", f"- {len(yr)} water years with at least {MIN_DAYS} days at Foster Park; "
           f"{int(yr.richards_baker.isna().sum())} left unscored for flashiness (fewer than {MIN_FLOWING_DAYS} flowing days)"]

    print("Sediment")
    sed = sediment(wd, daily)
    rating = sediment_rating(sed)
    loads = sediment_loads(sed)
    qc += ["## Sediment", f"- {len(sed):,} sediment days at {sed.site.nunique()} gauges; "
           f"complete load years at Foster Park: {len(loads)}"]
    if rating:
        qc.append(f"- Two-segment rating: break {rating['break_cfs']} ft³/s, slopes {rating['slope_below_break']} / "
                  f"{rating['slope_above_break']}, R² {rating['r2_two_segment']} (one line: {rating['r2_one_line']})")

    print("Storms")
    storm_table, rib, n_cands = storms(wd, fp)
    qc += ["## Storms", f"- {len(storm_table)} of {n_cands} storms returned 15-minute data"] + \
          [f"- {r.storm}: {r.flagged_readings} flagged readings; record ends {r.hours_recorded_after_peak} h after the peak"
           for r in storm_table.itertuples() if r.flagged_readings or r.hours_recorded_after_peak < 90]

    # Save.
    gauges.to_csv(OUT / "table_gauges.csv", index=False)
    gauge_years.to_csv(OUT / "table_gauge_years.csv", index=False)
    daily.to_csv(OUT / "table_daily_flow_all_gauges.csv", index=False)
    peaks.to_csv(OUT / "table_annual_peaks_all_gauges.csv", index=False)
    fp.to_csv(OUT / "table_foster_park_peaks.csv", index=False)
    ffa.to_csv(OUT / "table_flood_frequency_exploratory.csv", index=False)
    yr.to_csv(OUT / "table_water_years_foster_park.csv", index=False)
    sed.to_csv(OUT / "table_sediment_daily.csv", index=False)
    pd.DataFrame([rating] if rating else []).to_csv(OUT / "table_sediment_rating.csv", index=False)
    loads.to_csv(OUT / "table_sediment_loads.csv", index=False)
    storm_table.to_csv(OUT / "table_storms.csv", index=False)
    rib.to_csv(OUT / "table_storms_15min.csv", index=False)

    top = fp.loc[fp.cfs.idxmax()]
    biggest_load = loads.loc[loads.tons.idxmax()] if len(loads) else None
    summary = {
        "generated": TODAY, "anchor": ANCHOR, "source": "USGS Water Data APIs v1 via dataretrieval",
        "foster_park": {
            "first_day": a.date.min().date().isoformat(), "last_day": a.date.max().date().isoformat(),
            "days_on_record": int(len(a)), "dry_day_share": round(float((a.cfs == 0).mean()), 3),
            "share_of_days_carrying_half_the_flow": round(half_days / len(a), 4),
            "record_peak_cfs": float(top.cfs), "record_peak_date": None if pd.isna(top.time) else top.time.date().isoformat(),
            "median_year_acre_ft": round(float(median), 1),
        },
        "flood_frequency_exploratory": {**fit, "levels_cfs": dict(zip(map(str, RETURN_PERIODS), ffa.flow_cfs.tolist()))},
        "sediment_rating": rating,
        "largest_sediment_year": None if biggest_load is None else
            {"wy": int(biggest_load.wy), "tons": round(float(biggest_load.tons)), "days": int(biggest_load.days)},
    }
    with open(OUT / "summary.json", "w") as f:
        json.dump(summary, f, indent=1)
    (OUT / "QC_report.md").write_text("\n".join(
        ["# Ventura River QC report", "", f"Retrieved {dt.datetime.now():%Y-%m-%d %H:%M}.",
         "Nothing was estimated or gap-filled; USGS approval status and qualifiers are kept in the tables.", ""] + qc))
    print(f"Saved to {OUT}/")


if __name__ == "__main__":
    main()
