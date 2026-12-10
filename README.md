# excursion-runs

Code and results for the paper *Exact laws of threshold-defined environmental extremes under minimum-duration and pooling rules, and attribution of their change to mean, variability and persistence* (Fadli Ardiansyah, Politeknik Statistika STIS).

Every number, table and figure in the paper is produced by the scripts in `R/`.

## Data (free, direct download)

| Data | Source | Used by |
|---|---|---|
| NOAA OISST v2.1, daily, 0.25°, 1982–2025 | https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2.highres/ (files `sst.day.mean.YYYY.nc`) | `R/10_oisst_boxes.R` downloads them itself |
| Caravan v1.6, csv version | https://doi.org/10.5281/zenodo.15530022 (file `Caravan-csv.tar.gz`) | download manually, then run `py/caravan_stream.py` |

```bash
python3 py/caravan_stream.py Caravan-csv.tar.gz data_raw/caravan
```

Raw data go to `data_raw/`, prepared series to `data/`. Neither is part of the repository.

## Requirements

R ≥ 4.3 with `data.table`, `ncdf4`, `ggplot2`, `patchwork`, `ragg`; Python 3 (standard library only).
Set `OPENBLAS_NUM_THREADS=1` before running the parallel scripts. Run every script from the repository root, e.g. `Rscript R/12_mhw_boxes.R`.

## Scripts (in order)

| Script | Purpose |
|---|---|
| `functions_runs.R` | event detection, detection automaton, exact event law (window evaluator), two-timescale model and Kalman likelihood |
| `functions_attrib.R` | Shapley attribution with delta-method standard errors (Gaussian models) |
| `functions_np.R` | augmented rank-Markov chain, its event law and bootstrap attribution |
| `01b_automaton_memory.R` | exhaustive check of the finite-memory theorem |
| `01c_validate_window.R` | exact law vs Monte Carlo |
| `02_validate_attribution.R` | bias and coverage of the attribution (Table 1) |
| `03_definition_map.R`, `03b_definition_map_mc.R` | effect of the event definition on reported change (Fig. 1b) and its Monte Carlo check |
| `10_oisst_boxes.R`, `11_mhw_prepare.R` | OISST download, 5° box means, standardised anomalies |
| `12_mhw_boxes.R`, `13_mhw_summary.R`, `14_mhw_adequacy.R` | marine heatwave fits, exact laws, attribution and adequacy |
| `19_flow_coverage.R`, `20_flow_prepare.R` | Caravan gauge selection and normal scores |
| `21_flow_gauges.R`, `22_flow_summary.R` | streamflow droughts with Gaussian models |
| `22b_np_pilot.R` | pre-specified choice of the rank-chain configuration |
| `23_flow_np.R`, `24_flow_np_summary.R` | streamflow droughts with the rank-Markov chain |
| `25_surrogates.R` | Gaussian (phase-randomised) surrogate test (Table 2) |
| `30_figures.R` | Figures 1–6 (run with a UTF-8 locale) |

Scripts 12, 14, 21, 23 and 25 are long (hours to days on a few cores) and cache per-location results in `output/*/cache` and `output/flow/np_cache`, so they can be stopped and resumed.

## Results included

`output/` holds the summary tables behind the paper and `figures/` the figures, in 300 dpi PNG and PDF.

## License

MIT, see `LICENSE`.
