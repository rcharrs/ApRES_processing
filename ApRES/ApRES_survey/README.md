# ApRES survey-mode processing

Processes **ApRES** (phase-sensitive FMCW radar, 200-400 MHz) data collected in survey mode (moving radar, 1 s chirps) into basal reflector picks and ice thickness profiles. Optional coherent ω-k migration and manual guide points help with noisy returns.

## What it does

1. Reads `*.DAT` bursts (parameters taken from the burst headers, not `Config.ini`) and computes range profiles.
2. Matches chirps to a GPX track, projects to polar stereographic, and stacks them over a distance window.
3. Optionally migrates the complex chirp spectra (`--migrate`, elevation from the DEM).
4. Picks the base jointly along the profile (Viterbi, 1-Lipschitz constraint). A DEM or thickness raster only sets the search window.
5. Optionally forces the picker through points you click (`--draw`).
6. Writes thickness, bed elevation, QC flags, CSVs and a figure.

## Requirements

```bash
pip install numpy scipy matplotlib pyproj rasterio   # tif file can replace rasterio
```

`--migrate` also needs `omega_k_apres.py` in the same folder as the script.

## Usage

```bash
python apres_survey_draw_omegaK.py DAY_DIR/DATA \
    --gpx DAY_DIR/DAY.gpx \
    --dem dem.tif \
    --thickness-raster ice_thickness.tif \
    --crs EPSG:3031 \
    --migrate save \
    --mig-z-smooth 2 \
    --rmax 1000 \
    --prior none
```

| Option | Meaning |
|---|---|
| `--crs` | projected CRS of the rasters (EPSG:3413 Greenland, EPSG:3031 Antarctica) |
| `--dem` | surface elevation GeoTIFF; required for migration |
| `--thickness-raster` | your own thickness GeoTIFF, used for the search window |
| `--migrate save\|pick` | `save`: write migrated image, picks stay on unmigrated stacks; `pick`: pick on migrated stacks |
| `--mig-z-smooth` | smoothing (m) of DEM elevation before the phase correction |
| `--rmax` | maximum apparent range processed (m) |
| `--prior hydro\|none\|auto` | how the base search window is set; use `none` or `auto` across the grounding line |
| `--pick-mode edge --edge-db 1` | pick the leading edge instead of the peak |
| `--draw` / `--guide-points FILE` | click guide points, or reuse saved ones |

Run with `-h` for all options.

## Outputs

Written to `DAY_DIR/apres_out` (change with `--out`):

- `apres_picks.csv`: picks per stack (position, thickness, bed elevation, prominence, QC flag)
- `apres_regular.csv`: profile resampled at regular spacing
- `stacks.npz`, `migrated.npz`: radargram arrays
- `radargram_picks.png`: radargram with picks

## Notes

- Ranges are apparent (constant permittivity) unless the firn correction is enabled.
- Inspect `migrated.npz` before trusting migrated picks.

## Citation

If you use this code, please cite: *(add paper / DOI here)*

## License

TBD
