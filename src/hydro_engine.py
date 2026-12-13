"""Hydro Engine: shared settings and helpers for "Measuring Flows at the Land-Sea Interface".

Every script in src/ imports this one file, so the region, the watershed rules and the way the
USGS services are called stay identical everywhere. Edit the SETTINGS block; leave the helpers alone.

Data come from the USGS Water Data APIs (v1) through the `dataretrieval` package, and watershed
boundaries come from the USGS Watershed Boundary Dataset (The National Map). No logins are needed.
"""

ENGINE_VERSION = "0.3.0"

# ============================================================================================
# SETTINGS (edit here)
# ============================================================================================

REGION_NAME = "Point Conception to Malibu"

# Coastal 8-digit watersheds (HUC8) that drain to the coast between Point Conception and Malibu.
HUC8 = {
    "18060013": "Santa Barbara Coastal",
    "18070101": "Ventura",
    "18070102": "Santa Clara",
    "18070103": "Calleguas",
    "18070104": "Santa Monica Bay",
}

POINT_CONCEPTION = (-120.4713, 34.4486)      # (lon, lat)
MALIBU_LAGOON = (-118.6825, 34.0325)

# Two of the HUC8s run past the region's ends, so they are trimmed at the 12-digit (HU12) level.
#   Santa Barbara Coastal also covers the west-facing coast north of Point Conception.
#   Santa Monica Bay also covers the coast east of Malibu.
EDGE_RULES = {
    "18060013": {"drop_west_of": POINT_CONCEPTION[0], "drop_name_keywords": ["Jalama"]},
    "18070104": {"keep_huc10": ["1807010401"],          # Malibu Creek, all of it
                 "keep_west_of": MALIBU_LAGOON[0]},      # plus coastal units west of Malibu Lagoon
}

# Parameter codes grouped into themes.
THEMES = {
    "discharge": ["00060"],
    "stage": ["00065"],
    "groundwater level": ["72019", "62610", "62611", "72150"],
    "turbidity and sediment": ["63680", "63676", "63675", "80154", "99409"],
    "water-quality sensors": ["00010", "00095", "00300", "00301", "00400", "99133"],
    "precipitation": ["00045"],
}

# USGS site types grouped into families (by the leading part of site_type_code).
FAMILIES = {
    "ST": "Streams", "GW": "Wells", "SP": "Springs", "LK": "Lakes and reservoirs",
    "ES": "Coast and estuary", "OC": "Coast and estuary", "AT": "Atmosphere",
    "FA": "Facilities and outfalls",
}

# ============================================================================================
# HELPERS
# ============================================================================================

import datetime as dt
import math
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "data"
TNM_WBD = "https://hydro.nationalmap.gov/arcgis/rest/services/wbd/MapServer"
GEOCONNEX_HU08 = "https://reference.geoconnex.us/collections/hu08/items/{}"
HEADERS = {"User-Agent": f"HydroEngine/{ENGINE_VERSION} (research scripts)"}


class EngineError(RuntimeError):
    """A clear, stop-here error."""


def need(condition, message):
    """Stop with a plain message when a prerequisite is missing."""
    if not condition:
        raise EngineError(message)


def results_dir(name):
    """results/<name>/ under the folder you run from; created if needed."""
    path = Path("results") / name
    path.mkdir(parents=True, exist_ok=True)
    return path


def waterdata():
    """The dataretrieval `waterdata` module, after checking it speaks the v1 Water Data APIs."""
    try:
        from dataretrieval import waterdata as wd
        from dataretrieval.waterdata.endpoints import OGC_API_VERSION
    except ImportError as e:
        raise EngineError("dataretrieval is missing or too old. Install the current release:\n"
                          "  pip install -U dataretrieval\n"
                          "and if that one predates the v1 API:\n"
                          "  pip install -U git+https://github.com/DOI-USGS/dataretrieval-python") from e
    need(OGC_API_VERSION == "v1",
         f"dataretrieval requests API {OGC_API_VERSION}; these scripts expect v1. Update it:\n"
         "  pip install -U git+https://github.com/DOI-USGS/dataretrieval-python")
    return wd


# ---- dates -------------------------------------------------------------------------------------------

def today():
    return dt.date.today()


def water_year(dates):
    """USGS water year (October through September, named for the year it ends) of a datetime Series."""
    return dates.dt.year + (dates.dt.month >= 10).astype(int)


def current_water_year(on=None):
    on = on or today()
    return on.year + (1 if on.month >= 10 else 0)


def last_complete_water_year_start(on=None):
    """October 1 that began the most recent complete water year (used as 'still reporting')."""
    return pd.Timestamp(current_water_year(on) - 2, 10, 1)


def naive(values):
    """Datetimes as tz-naive UTC (daily dates stay the same calendar day)."""
    return pd.to_datetime(values, errors="coerce", utc=True).dt.tz_convert(None)


# ---- tables ------------------------------------------------------------------------------------------

def col(df, name, default=None):
    """A column if USGS returned it, else blanks (column sets can change between API releases)."""
    return df[name] if name in df.columns else pd.Series([default] * len(df), index=df.index)


def qual(v):
    """Qualifier codes as one comma-separated string, whatever shape the service returned."""
    if isinstance(v, (list, tuple, np.ndarray)):
        return ",".join(map(str, v))
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    return str(v).strip("[]").replace("'", "").replace('"', "")


# ---- web -----------------------------------------------------------------------------------------------

def http_json(url, params=None, tries=3):
    last = None
    for attempt in range(tries):
        try:
            r = requests.get(url, params=params, headers=HEADERS, timeout=120)
            r.raise_for_status()
            js = r.json()
            if isinstance(js, dict) and "error" in js:          # ArcGIS reports errors inside a 200
                raise EngineError(f"service error: {str(js['error'])[:200]}")
            return js
        except Exception as e:                                  # retried, then reported
            last = e
            time.sleep(2 * (attempt + 1))
    raise EngineError(f"Could not reach {url}: {last}")


def fetch(fn, label, tries=3, keep_geometry=False, **kw):
    """Call one dataretrieval getter with retries. Returns a DataFrame (empty if it never succeeded)."""
    for k in range(tries):
        try:
            res = fn(**kw)
            df = res[0] if isinstance(res, tuple) else res
            return df if keep_geometry else pd.DataFrame(df).drop(columns=["geometry"], errors="ignore")
        except Exception as e:
            print(f"  {label}: {type(e).__name__}: {str(e)[:160]} (try {k + 1} of {tries})")
            time.sleep(4 * (k + 1))
    return pd.DataFrame()


def fetch_region(fn, label, bbox, **kw):
    """Call a getter over the whole region; if it keeps failing, split the box into quarters
    (rows are de-duplicated afterwards by the caller). Raises EngineError if even that fails."""
    def call(box):
        out = fn(bbox=box, **kw)
        return out[0] if isinstance(out, tuple) else out

    last = None
    for attempt in range(2):
        try:
            df = call(bbox)
            print(f"  {label}: {len(df):,} rows")
            return df
        except Exception as e:
            last = e
            print(f"  {label} failed ({type(e).__name__}: {str(e)[:200]}); retrying…")
            time.sleep(5 * (attempt + 1))
    w, s, e, n = bbox
    mx, my = (w + e) / 2, (s + n) / 2
    print(f"  {label}: trying the search box in quarters ({last})")
    parts = []
    for box in ([w, s, mx, my], [mx, s, e, my], [w, my, mx, n], [mx, my, e, n]):
        try:
            parts.append(call(box))
        except Exception as err:
            raise EngineError(f"{label} failed even in quarters: {type(err).__name__}: {str(err)[:300]}")
    df = pd.concat(parts, ignore_index=True)
    print(f"  {label}: {len(df):,} rows from four quarters")
    return df


# ---- geometry (plain numpy; matplotlib.path only for point-in-polygon tests) ------------------

def polygons_from_geometry(geom):
    """GeoJSON Polygon/MultiPolygon -> list of polygons, each [exterior, hole, ...] as Nx2 arrays."""
    if not geom:
        return []
    if geom["type"] == "Polygon":
        return [[np.asarray(r, float)[:, :2] for r in geom["coordinates"]]]
    if geom["type"] == "MultiPolygon":
        return [[np.asarray(r, float)[:, :2] for r in poly] for poly in geom["coordinates"]]
    return []


def _ring_area_centroid(ring):
    x, y = ring[:, 0], ring[:, 1]
    x1, y1 = np.roll(x, -1), np.roll(y, -1)
    cross = x * y1 - x1 * y
    a = cross.sum() / 2
    if abs(a) < 1e-12:
        return 0.0, (float(x.mean()), float(y.mean()))
    return abs(a), (float(((x + x1) * cross).sum() / (6 * a)), float(((y + y1) * cross).sum() / (6 * a)))


def centroid(polys):
    """Area-weighted centroid of the exterior rings."""
    parts = [_ring_area_centroid(p[0]) for p in polys]
    total = sum(a for a, _ in parts)
    if total == 0:
        return parts[0][1]
    return (sum(a * c[0] for a, c in parts) / total, sum(a * c[1] for a, c in parts) / total)


def points_in_polygons(lon, lat, polys):
    """Boolean mask: which points fall inside any polygon (holes respected)."""
    from matplotlib.path import Path as MplPath
    pts = np.column_stack([lon, lat])
    inside = np.zeros(len(pts), bool)
    for poly in polys:
        ext = poly[0]
        box = ((pts[:, 0] >= ext[:, 0].min()) & (pts[:, 0] <= ext[:, 0].max()) &
               (pts[:, 1] >= ext[:, 1].min()) & (pts[:, 1] <= ext[:, 1].max()) & ~inside)
        if not box.any():
            continue
        hit = MplPath(ext).contains_points(pts[box])
        for hole in poly[1:]:
            hit &= ~MplPath(hole).contains_points(pts[box])
        inside[np.flatnonzero(box)[hit]] = True
    return inside


def xy_from(df):
    """Longitude and latitude arrays from a dataretrieval result (GeoDataFrame or plain DataFrame)."""
    if "geometry" in df.columns:
        lon, lat = [], []
        for g in df["geometry"]:
            if g is None or (isinstance(g, float) and math.isnan(g)):
                lon.append(np.nan); lat.append(np.nan)
            elif hasattr(g, "x"):
                try:
                    x, y = g.x, g.y
                except Exception:                     # empty point
                    x, y = np.nan, np.nan
                lon.append(x); lat.append(y)
            elif isinstance(g, dict):
                lon.append(g["coordinates"][0]); lat.append(g["coordinates"][1])
            else:
                lon.append(np.nan); lat.append(np.nan)
        return np.asarray(lon, float), np.asarray(lat, float)
    for a, b in (("longitude", "latitude"), ("lon", "lat")):
        if a in df.columns and b in df.columns:
            return df[a].to_numpy(float), df[b].to_numpy(float)
    raise EngineError("No coordinates in this table (no geometry or longitude/latitude columns).")


# ---- watersheds ------------------------------------------------------------------------------------

def _tnm_layer_ids():
    info = http_json(TNM_WBD, {"f": "json"})
    ids = {}
    for layer in info.get("layers", []):
        name = layer.get("name", "").lower()
        for digits in ("8", "10", "12"):
            if name.startswith(f"{digits}-digit"):
                ids[digits] = layer["id"]
    need({"8", "12"} <= set(ids), f"Watershed service layers not found: {ids}")
    return ids


def _tnm_query(layer, where, fields):
    """One query (the region needs well under the service's record limit); pages only if told to."""
    base = {"where": where, "outFields": fields, "returnGeometry": "true", "outSR": "4326",
            "f": "geojson", "maxAllowableOffset": 0.0003}
    js = http_json(f"{TNM_WBD}/{layer}/query", base)
    feats = js.get("features", [])
    more = js.get("exceededTransferLimit") or js.get("properties", {}).get("exceededTransferLimit")
    while more and feats:
        js = http_json(f"{TNM_WBD}/{layer}/query", {**base, "resultOffset": len(feats)})
        got = js.get("features", [])
        feats += got
        more = got and (js.get("exceededTransferLimit") or js.get("properties", {}).get("exceededTransferLimit"))
    return feats


def _edge_decision(code, huc12, name, cx):
    rule = EDGE_RULES[code]
    if "drop_west_of" in rule:
        if cx < rule["drop_west_of"]:
            return False, "west of Point Conception"
        if any(k.lower() in name.lower() for k in rule.get("drop_name_keywords", [])):
            return False, "drains the west-facing coast"
        return True, "south-facing coast"
    if huc12[:10] in rule.get("keep_huc10", []):
        return True, "Malibu Creek watershed"
    if cx <= rule.get("keep_west_of", -999):
        return True, "coast west of Malibu"
    return False, "east of Malibu"


def fetch_watersheds():
    """Region units: whole HUC8s, plus the two edge HUC8s trimmed at HU12.

    Returns (units, decisions, source): the kept units, a table of every edge decision, and
    which service supplied the boundaries.
    """
    units, decisions = [], []
    try:
        ids = _tnm_layer_ids()
        middle = [c for c in HUC8 if c not in EDGE_RULES]
        for f in _tnm_query(ids["8"], "huc8 IN ({})".format(",".join(f"'{c}'" for c in middle)), "huc8,name"):
            polys = polygons_from_geometry(f["geometry"])
            code = f["properties"]["huc8"]
            units.append({"huc8": code, "huc12": None, "name": f["properties"].get("name") or HUC8[code],
                          "polys": polys, "centroid": centroid(polys)})
        where = " OR ".join(f"huc12 LIKE '{c}%'" for c in EDGE_RULES)
        for f in _tnm_query(ids["12"], where, "huc12,name"):
            polys = polygons_from_geometry(f["geometry"])
            h12, name = f["properties"]["huc12"], f["properties"].get("name", "")
            cx, cy = centroid(polys)
            keep, why = _edge_decision(h12[:8], h12, name, cx)
            decisions.append({"huc8": h12[:8], "huc12": h12, "name": name, "centroid_lon": round(cx, 4),
                              "centroid_lat": round(cy, 4), "kept": keep, "why": why})
            if keep:
                units.append({"huc8": h12[:8], "huc12": h12, "name": name, "polys": polys, "centroid": (cx, cy)})
        got = {u["huc8"] for u in units}
        need(got == set(HUC8), f"the service returned only {sorted(got)}")
        source = "USGS Watershed Boundary Dataset (The National Map)"
    except Exception as e:                          # outage, error page, odd response: use the backup
        print(f"Watershed service problem ({str(e)[:200]}).\nFalling back to whole HUC8 outlines from "
              "geoconnex; the two edge watersheds are then trimmed at the site level by longitude only.")
        units, decisions = [], []
        for code, label in HUC8.items():
            js = http_json(GEOCONNEX_HU08.format(code), {"f": "json"})
            polys = polygons_from_geometry(js["geometry"])
            units.append({"huc8": code, "huc12": None, "name": label, "polys": polys, "centroid": centroid(polys)})
        source = "geoconnex reference HU08 (fallback)"
    need(units, "No watershed boundaries were returned.")
    missing = set(HUC8) - {u["huc8"] for u in units}
    need(not missing, f"Missing watersheds: {sorted(missing)}")
    return units, pd.DataFrame(decisions), source


def assign_watersheds(lon, lat, units):
    """For each point: (huc8, huc12 or '', unit name). Points outside the region get ''."""
    huc8 = np.full(len(lon), "", dtype=object)
    huc12 = np.full(len(lon), "", dtype=object)
    name = np.full(len(lon), "", dtype=object)
    ok = np.isfinite(lon) & np.isfinite(lat)
    for u in units:
        todo = ok & (huc8 == "")
        if not todo.any():
            break
        hit = np.zeros(len(lon), bool)
        hit[todo] = points_in_polygons(lon[todo], lat[todo], u["polys"])
        huc8[hit], huc12[hit], name[hit] = u["huc8"], u["huc12"] or "", u["name"]
    if not any(u["huc12"] for u in units):              # fallback mode: trim edges by longitude
        sb = (huc8 == "18060013") & (lon < POINT_CONCEPTION[0])
        smb = (huc8 == "18070104") & (lon > MALIBU_LAGOON[0])
        huc8[sb | smb] = ""; name[sb | smb] = ""
    return huc8, huc12, name


def region_bbox(units, pad=0.02):
    xs = np.concatenate([p[0][:, 0] for u in units for p in u["polys"]])
    ys = np.concatenate([p[0][:, 1] for u in units for p in u["polys"]])
    return [float(xs.min() - pad), float(ys.min() - pad), float(xs.max() + pad), float(ys.max() + pad)]


def watersheds_geojson(units):
    feats = []
    for u in units:
        coords = [[r.round(5).tolist() for r in p] for p in u["polys"]]
        feats.append({"type": "Feature",
                      "properties": {"huc8": u["huc8"], "huc8_name": HUC8[u["huc8"]],
                                     "huc12": u["huc12"], "name": u["name"]},
                      "geometry": {"type": "MultiPolygon", "coordinates": coords}})
    return {"type": "FeatureCollection", "features": feats}


# ---- classification ------------------------------------------------------------------------------

def family_of(site_type_code):
    if not isinstance(site_type_code, str) or not site_type_code:
        return "Other"
    return FAMILIES.get(site_type_code.split("-")[0], "Other")


_THEME_BY_CODE = {code: theme for theme, codes in THEMES.items() for code in codes}


def theme_of(parameter_code):
    return _THEME_BY_CODE.get(str(parameter_code), "other")
