# Colab notebooks

The original Google Colab notebooks behind the dashboard. Each runs on its own: **no uploads, no logins, nothing
to type.** Unlike the scripts in `src/`, they also draw the figures, in the deep classic cubehelix palette
(start 0.5, rotation −1.5, hue 1.15, range 0.08–0.66).

| Notebook | What it does | Results zip it downloads |
|---|---|---|
| `01_USGS_Inventory.ipynb` | Every USGS monitoring location from Point Conception to Malibu, what each records, and for how long | `USGS_inventory_results_<date>.zip` |
| `02_Topography_PaperArt.ipynb` | Ventura River elevation and the skylines behind the layered-paper landing page | `topography_paper_art_results_<date>.zip` |
| `03_Ventura_River.ipynb` | Flow, floods, sediment and storms on the Ventura River, with six figures | `ventura_river_results_<date>.zip` |
| `Test_GitHub_Scripts.ipynb` | Runs the three scripts in `src/` against the live USGS services and checks their numbers against the dashboard | `github_scripts_test_results_<date>.zip` |

## How to run a notebook

1. Open it in Google Colab and click **Runtime → Run all**.
2. Wait a few minutes (01: 3–5, 02: 1–3, 03: 3–6, test: 10–15). Each step prints what it found.
3. The results zip **downloads by itself**; inside, `READ_ME_FIRST.txt` explains every file. If your browser
   blocks the download, the last printout says where to click (folder icon on Colab's left edge → the zip → ⋮ → Download).

## Notes

- **Flood frequency is exploratory.** Notebook 03 fits log-Pearson III with station skew only. Design values come
  from USGS Bulletin 17C (PeakFQ: regional skew, expected-moments fitting, low-outlier tests).
- **The test notebook** carries an exact copy of the scripts in `src/` and prints their fingerprint, so a run can be
  matched to this version of the repository. Its `comparison.md` marks each check ✓ same, ≈ close or ✗ different.
- The notebooks keep their own copy of the shared settings, as they were run. The scripts in `src/` are the cleaned,
  plotting-free version of the same queries and statistics, with a few later refinements.
