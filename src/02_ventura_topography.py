"""02 · Ventura River topography and the skylines behind the paper-cut landing page.

Downloads about 30 m elevation for the Ventura River area, the watershed outline, and cuts the
terrain into nine bands by distance from the sea. The highest point along the coast in each band
becomes one paper layer's skyline.

    python src/02_ventura_topography.py

Writes to results/02_ventura_topography/:
    ventura_elevation.tif            elevation GeoTIFF (meters, 1 arc-second, EPSG:4326)
    ventura_elevation.npz            the same grid for Python (elevation_m, lons, lats)
    ventura_elevation_info.json      grid size, bounds and source
    ventura_watershed.geojson        Ventura River watershed outline (if the service answered)
    skyline_profiles.json            nine skylines, front (coast) to back (40 km inland)
"""
import io
import json
import math
import time

import numpy as np
import requests
from PIL import Image
from scipy.ndimage import distance_transform_edt, gaussian_filter1d, map_coordinates

import hydro_engine as he

OUT = he.results_dir("02_ventura_topography")
COAST_FILE = he.DATA_DIR / "sbc_coast_wide.geojson"

BBOX = (-119.62, 34.25, -119.05, 34.70)            # W, S, E, N: Ventura coast to Pine Mountain
RES = 1 / 3600                                      # 1 arc-second, about 30 m
NX, NY = round((BBOX[2] - BBOX[0]) / RES), round((BBOX[3] - BBOX[1]) / RES)
LONS = BBOX[0] + (np.arange(NX) + 0.5) * RES
LATS = BBOX[3] - (np.arange(NY) + 0.5) * RES        # north to south, like an image

# Skyline bands, in km from the sea, and the number of points along the coast.
BAND_EDGES_KM = [0, 1.5, 3, 5, 8, 12, 17, 23, 30, 40]
N_ALONG = 160


def get(url, params=None, tries=4):
    for k in range(tries):
        try:
            r = requests.get(url, params=params, headers=he.HEADERS, timeout=120)
            if r.status_code == 200:
                return r
            print(f"  HTTP {r.status_code}, retrying…")
        except requests.RequestException as e:
            print(f"  {type(e).__name__}, retrying…")
        time.sleep(3 * (k + 1))
    return None


def dem_3dep(n=4):
    """USGS 3DEP at 1 arc-second, requested as n × n tiles (one big request tends to fail)."""
    from rasterio.io import MemoryFile
    url = "https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer/exportImage"
    grid = np.full((NY, NX), np.nan, "float32")
    xs, ys = np.linspace(0, NX, n + 1).astype(int), np.linspace(0, NY, n + 1).astype(int)
    for i in range(n):
        for j in range(n):
            w, e = BBOX[0] + xs[j] * RES, BBOX[0] + xs[j + 1] * RES
            north, south = BBOX[3] - ys[i] * RES, BBOX[3] - ys[i + 1] * RES
            r = get(url, {"bbox": f"{w},{south},{e},{north}", "bboxSR": 4326, "imageSR": 4326,
                          "size": f"{xs[j+1]-xs[j]},{ys[i+1]-ys[i]}", "format": "tiff", "pixelType": "F32",
                          "interpolation": "RSP_BilinearInterpolation", "f": "image"})
            if r is None or "tiff" not in r.headers.get("Content-Type", ""):
                print(f"  3DEP tile {i * n + j + 1}/{n * n} failed")
                return None
            with MemoryFile(r.content) as mem, mem.open() as src:
                grid[ys[i]:ys[i + 1], xs[j]:xs[j + 1]] = src.read(1)
            print(f"  3DEP tile {i * n + j + 1}/{n * n} ok")
    return grid


def dem_terrain_tiles(z=12):
    """Backup: AWS Terrain Tiles (terrarium PNGs), resampled to the same grid."""
    n = 2 ** z
    tx = lambda lon: (lon + 180) / 360 * n
    ty = lambda lat: (1 - math.asinh(math.tan(math.radians(lat))) / math.pi) / 2 * n
    x0, x1 = int(tx(BBOX[0])), int(tx(BBOX[2]))
    y0, y1 = int(ty(BBOX[3])), int(ty(BBOX[1]))
    mosaic = np.zeros(((y1 - y0 + 1) * 256, (x1 - x0 + 1) * 256), "float32")
    for x in range(x0, x1 + 1):
        for y in range(y0, y1 + 1):
            r = get(f"https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png")
            he.need(r is not None, "Both elevation sources are unreachable right now. Try again in an hour.")
            px = np.asarray(Image.open(io.BytesIO(r.content)).convert("RGB"), "float32")
            mosaic[(y - y0) * 256:(y - y0 + 1) * 256, (x - x0) * 256:(x - x0 + 1) * 256] = \
                px[..., 0] * 256 + px[..., 1] + px[..., 2] / 256 - 32768
    colc = (np.array([tx(v) for v in LONS]) - x0) * 256 - 0.5
    rowc = (np.array([ty(v) for v in LATS]) - y0) * 256 - 0.5
    rr, cc = np.meshgrid(rowc, colc, indexing="ij")
    return map_coordinates(mosaic, [rr, cc], order=1).astype("float32")


def watershed_outline():
    r = get(f"{he.TNM_WBD}/4/query", {"where": "huc8='18070101'", "outFields": "huc8,name", "outSR": 4326,
                                      "f": "geojson"}, tries=2)
    if r is not None:
        try:
            js = r.json()
            if js.get("features"):
                return js, "USGS Watershed Boundary Dataset"
        except ValueError:
            pass
    r = get(he.GEOCONNEX_HU08.format("18070101"), {"f": "json"}, tries=2)
    if r is not None:
        js = r.json()
        return ({"type": "FeatureCollection", "features": [{"type": "Feature", "geometry": js["geometry"],
                 "properties": {"huc8": "18070101", "name": "Ventura"}}]}, "geoconnex reference (backup)")
    return None, None


def skylines(meters):
    """Nine skylines: the highest land along the coast within each distance-from-sea band."""
    from matplotlib.path import Path as MplPath
    elev = meters.astype(float)
    elev[meters == -32768] = np.nan
    lon2, lat2 = np.meshgrid(LONS, LATS)
    pts = np.column_stack([lon2.ravel(), lat2.ravel()])
    land = np.zeros(len(pts), bool)
    with open(COAST_FILE) as f:
        coast = json.load(f)
    for ft in coast["features"]:
        for poly in he.polygons_from_geometry(ft["geometry"]):
            ring = poly[0]
            if ring[:, 0].max() < LONS.min() or ring[:, 0].min() > LONS.max():
                continue
            land |= MplPath(ring).contains_points(pts)
    land = land.reshape(elev.shape)

    lat0 = 34.47                                                            # mid-latitude of the box
    dy, dx = 30.87, 30.87 * np.cos(np.radians(lat0))                       # cell size in meters
    dist_km = distance_transform_edt(land, sampling=(dy, dx)) / 1000.0
    height = np.where(land, np.nan_to_num(elev, nan=0).clip(min=0), np.nan)

    # Along-shore axis: a straight line fitted through land cells within 300 m of the sea.
    cy, cx = np.nonzero(land & (dist_km < 0.3))
    X = (lon2 - LONS.min()) * 111.32 * np.cos(np.radians(lat0))
    Y = (lat2 - LATS.min()) * 110.95
    slope = np.polyfit(X[cy, cx], Y[cy, cx], 1)[0]
    ang = np.arctan(slope)
    U = X * np.cos(ang) + Y * np.sin(ang)
    u_coast = U[cy, cx]
    u0, u1 = np.percentile(u_coast, 0.5), np.percentile(u_coast, 99.5)
    edges = np.linspace(u0, u1, N_ALONG + 1)
    bin_i = np.clip(np.digitize(U, edges) - 1, -1, N_ALONG)

    layers = []
    for k in range(len(BAND_EDGES_KM) - 1):
        m = land & (dist_km >= BAND_EDGES_KM[k]) & (dist_km < BAND_EDGES_KM[k + 1]) & (bin_i >= 0) & (bin_i < N_ALONG)
        s = np.full(N_ALONG, -1.0)
        np.maximum.at(s, bin_i[m], height[m])
        s[s < 0] = np.nan
        ok = ~np.isnan(s)
        if ok.sum() > 2:
            s = np.interp(np.arange(N_ALONG), np.flatnonzero(ok), s[ok])
        s = gaussian_filter1d(s, 1.2)
        layers.append({"from_km": BAND_EDGES_KM[k], "to_km": BAND_EDGES_KM[k + 1], "coverage": round(float(ok.mean()), 2),
                       "max_m": round(float(np.nanmax(s)), 0), "elev": [round(float(v), 1) for v in s]})
    return {"coast_azimuth_deg_from_east": round(float(np.degrees(ang)), 1), "span_km": round(float(u1 - u0), 1),
            "layers": layers,
            "web": [[int(round(v)) for v in L["elev"][::2]] for L in layers]}   # the 80-point copy the landing page draws


def main():
    import rasterio
    from rasterio.transform import from_origin

    he.need(COAST_FILE.exists(), f"Coastline file not found at {COAST_FILE}; it ships in the repo's data/ folder.")
    print(f"Grid {NX} × {NY} at 1 arc-second (about 30 m)")
    dem, source = dem_3dep(), "USGS 3DEP 1 arc-second"
    if dem is None:
        print("3DEP is unavailable; using the AWS Terrain Tiles (zoom 12) instead.")
        dem, source = dem_terrain_tiles(), "AWS Terrain Tiles (terrarium, zoom 12)"
    dem[dem < -100] = np.nan                            # 3DEP marks the sea as no-data
    print(f"Elevation from {source}: highest point {np.nanmax(dem):,.0f} m")

    meters = np.where(np.isnan(dem), -32768, np.round(dem)).astype("int16")
    with rasterio.open(OUT / "ventura_elevation.tif", "w", driver="GTiff", width=NX, height=NY, count=1,
                       dtype="int16", crs="EPSG:4326", transform=from_origin(BBOX[0], BBOX[3], RES, RES),
                       nodata=-32768, compress="deflate") as dst:
        dst.write(meters, 1)
    np.savez_compressed(OUT / "ventura_elevation.npz", elevation_m=meters, lons=LONS, lats=LATS)
    with open(OUT / "ventura_elevation_info.json", "w") as f:
        json.dump({"bounds_wsen": BBOX, "resolution_deg": RES, "rows": "north to south", "crs": "EPSG:4326",
                   "units": "meters (rounded)", "nodata": -32768, "source": source}, f, indent=1)

    outline, outline_source = watershed_outline()
    if outline is None:
        print("Watershed outline unavailable right now; continuing without it.")
    else:
        with open(OUT / "ventura_watershed.geojson", "w") as f:
            json.dump(outline, f)
        print("Watershed outline from", outline_source)

    sky = skylines(meters)
    sky["source"] = source
    with open(OUT / "skyline_profiles.json", "w") as f:
        json.dump(sky, f, separators=(",", ":"))
    for L in sky["layers"]:
        print(f"  skyline {L['from_km']:>4}–{L['to_km']:<4} km from the sea: highest {L['max_m']:,.0f} m")
    print(f"Saved to {OUT}/")


if __name__ == "__main__":
    main()
