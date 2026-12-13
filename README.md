<p align="center">
  <a href="https://sarah-cleo-amiri.github.io/Measuring-Flows-with-USGS-Data/"><img src="assets/banner.png" width="100%" alt="Measuring Flows at the Land-Sea Interface. Paper-cut layers of the real Ventura River terrain under a lavender sky, with the sun rising over the ridge."></a>
</p>

<p align="center">
  <a href="https://sarah-cleo-amiri.github.io/Measuring-Flows-with-USGS-Data/dashboard/"><img src="assets/button-dashboard.svg" height="52" alt="Open the live dashboard"></a>
  &nbsp;
  <a href="src/"><img src="assets/button-code.svg" height="52" alt="Read the code"></a>
</p>

<p align="center"><b>Author:</b> Sarah Cleo Amiri · <a href="https://orcid.org/0009-0004-6469-5494">ORCID 0009-0004-6469-5494</a></p>

<p align="center"><sub>USGS hydrology from Point Conception to Malibu · an interactive dashboard · Python data scripts and Colab notebooks</sub></p>

---

How water and sediment move from the Transverse Ranges to the Santa Barbara Channel, told through a century of
public USGS records from Point Conception to Malibu.

This repository holds three things:

- **The website** (`docs/`): a landing page with an animated paper-cut skyline of the Ventura River watershed,
  and the interactive dashboard behind its **Dashboard** button.
- **The data scripts** (`src/`): plain Python that pulls every number on the dashboard from public USGS services.
  They do the queries and the statistics only; there is no plotting code here.
- **The Colab notebooks** (`notebooks/`): the original notebooks the dashboard was built from, with their figures,
  and a test notebook that checks the scripts against the live USGS services.

```
Measuring-Flows-with-USGS-Data/
├── README.md
├── LICENSE
├── requirements.txt
├── assets/                         the banner and buttons on this page
├── data/
│   └── sbc_coast_wide.geojson      coastline, used to measure distance from the sea
├── docs/                           the website (GitHub Pages serves this folder)
│   ├── index.html                  landing page
│   ├── dashboard/index.html        the dashboard (all its data are inside the page)
│   └── .nojekyll
├── notebooks/                      the Colab notebooks (see notebooks/README.md)
│   ├── 01_USGS_Inventory.ipynb
│   ├── 02_Topography_PaperArt.ipynb
│   ├── 03_Ventura_River.ipynb
│   └── Test_GitHub_Scripts.ipynb
└── src/
    ├── hydro_engine.py             shared settings and helpers
    ├── 01_usgs_inventory.py        every USGS monitoring location in the region
    ├── 02_ventura_topography.py    elevation and the skylines behind the landing page
    └── 03_ventura_river.py         flow, floods, sediment and storms on the Ventura River
```

## Run the data scripts

Python 3.10 or newer. No logins or keys: every service used here is public.

```bash
pip install -r requirements.txt
python src/01_usgs_inventory.py        # about 3–5 minutes
python src/02_ventura_topography.py    # about 1–3 minutes
python src/03_ventura_river.py         # about 3–6 minutes
```

Each script writes to `results/<script name>/` in the folder you run it from, and ends with a `QC_report.md`
that says what came back, what was set aside, and any caveats. Nothing is estimated or gap-filled; USGS approval
status and qualifier codes are kept in every table.

The scripts call the **USGS Water Data APIs (v1)** through
[`dataretrieval`](https://github.com/DOI-USGS/dataretrieval-python). If the release on PyPI predates v1, the
scripts say so and give the one-line fix:
`pip install -U git+https://github.com/DOI-USGS/dataretrieval-python`.

Each service call is retried. If a whole-region request fails, it is split into quarters. Two services have backups:
the watershed outlines fall back to geoconnex, and the elevation falls back to AWS Terrain Tiles.

### 01 · USGS inventory

The region is the five coastal 8-digit watersheds (HUC8) that reach the sea between Point Conception and Malibu:
Santa Barbara Coastal, Ventura, Santa Clara, Calleguas and Santa Monica Bay. The two edge watersheds are trimmed
at the 12-digit level. West of Point Conception and the Jalama coast are dropped, and so is everything east of
Malibu except Malibu Creek. `table_watershed_edge_decisions.csv` records every one of those calls.

| Output | What it holds |
|---|---|
| `table_monitoring_locations.csv` | One row per location: type, watershed, coordinates, record spans, still reporting |
| `table_time_series.csv` | One row per data series: parameter, daily, continuous or field, first and last date |
| `table_gauges_by_year.csv` | Daily-flow gauges on record every five years since 1915, by watershed |
| `region_summary.json` | Headline counts, plus the gauge and well points used by the dashboard's regional tile |
| `region_watersheds.geojson` | The region's watershed units |

A **gauge** is a location with a daily-flow record (parameter 00060, daily mean), and a **well** is a location with groundwater
levels. **Reporting** means the record reaches October 1 of the last complete water year.

### 02 · Ventura River topography

USGS 3DEP elevation at 1 arc-second (about 30 m), from the Ventura coast to Pine Mountain, plus the watershed outline.
The skylines on the landing page come from this grid: land is split into nine bands by distance from the sea
(0–1.5, 1.5–3, 3–5, 5–8, 8–12, 12–17, 17–23, 23–30 and 30–40 km). Within each band, the highest point is taken at
160 positions along the coast and lightly smoothed. `skyline_profiles.json` holds all nine. Its `web` copy is the
80-point version the landing page draws.

### 03 · Ventura River

Daily flow at all 14 USGS daily-flow gauges in the watershed. Annual peaks. Daily suspended sediment at Foster Park
and San Antonio Creek. 15-minute flow for the biggest storms since 1988. The center of the module is the Ventura River
near Ventura at Foster Park (`USGS-11118500`), gauged since October 1929.

| Statistic | How it is computed |
|---|---|
| Flood rarity | Weibull plotting position, T = (n + 1) / rank, over Foster Park's annual peaks. The water year in progress and zero peaks are left out |
| Flood frequency | Log-Pearson III on log10 peaks with **station skew only**. This is **exploratory**: design values come from USGS Bulletin 17C (PeakFQ: regional skew, expected-moments fitting, low-outlier tests) |
| Peak flags | Three flags from USGS qualifiers, matched as legacy codes or as the v1 API's text labels: maximum daily average (code 1, MAXDAILYMEAN), affected by regulation or diversion (code 6, REGULATED), and affected to an unknown degree (code 5, UNKNOWNREGULATION). The QC report lists every qualifier seen. At Foster Park, the 15 peaks of 1933–1947 are unaffected, the 12 of 1948–1959 (Matilija Dam only) are affected to an unknown degree, and every peak since Casitas Dam (1959) is regulated |
| Wet and dry years | Runoff in acre-feet for water years with at least 330 days on record; wet/dry is log10(runoff / median year) |
| Flashiness | Richards–Baker index (day-to-day change in flow, summed, divided by total flow). Left unscored in years with fewer than 30 flowing days, when it measures a dry bed rather than storms |
| Sediment rating | Two segments in log space, joined at a break chosen by least squares: log10(SSC) = a + b₁·log10(Q) + b₂·max(log10(Q) − log10(Q_break), 0). Reported with the one-line fit, a ±1.96σ prediction band and Duan's smearing factor |
| Sediment loads | Summed only for water years with at least 330 days of record |
| Storm screening | Flags, never deletions: zero readings within 72 h after a peak; runs of at least eight identical 15-minute readings (2 h) above 2% of the peak; and windows reviewed by eye (`REVIEWED` in the script). The 1995 storm has one, 23.5–37.5 h after the peak, for step jumps, flat runs and zeros in mid-flood |

## How the scripts were checked

On November 25, 2026 the scripts ran end to end against the live USGS services in Google Colab. A test notebook
compared their results with the numbers published on the dashboard:

- **Identical:** the regional counts (2,658 locations, 5,105 series, 77 gauges, 1,512 wells, and how many still report),
  the five-year gauge counts, all nine skylines point for point, the 93 Foster Park peaks, the record peak, the
  log-Pearson III levels, the dry-day share, runoff and flashiness for all 97 water years, the sediment record and loads,
  and all eight storms.
- **Within rounding:** the sediment rating's break (14.5 ft³/s; the dashboard rounds it to 15) and its upper slope
  (1.024; the dashboard shows 1.03, fitted at exactly 15 ft³/s).

## Data and credits

- USGS Water Data APIs (v1): daily values, annual peaks, daily sediment, 15-minute flow and monitoring-location metadata.
- USGS 3D Elevation Program (3DEP) and the Watershed Boundary Dataset, via The National Map.
- Backups only: geoconnex reference watersheds, and AWS Terrain Tiles.
- Palette: deep classic cubehelix (Green 2011; start 0.5, rotation −1.5, hue 1.15, range 0.08–0.66). The background mesh uses a
  brighter cubehelix (start 0.4, rotation −1.0, hue 2.0).
- Type: Abril Fatface and Public Sans (Google Fonts).

USGS data are public domain. This is an independent project, not a USGS product.

## License

The code is released under the [MIT License](LICENSE).
