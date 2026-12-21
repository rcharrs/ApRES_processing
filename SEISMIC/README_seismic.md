# Seismic_processing

MATLAB scripts to pick the ice base and seabed reflections in active-source seismic shots (geophone line on an ice shelf), and to combine them with ApRES ice thickness to get **water column thickness and seabed elevation**.

The seismic ice base pick is often unreliable because the P-wave velocity in ice is uncertain. The method therefore uses the ApRES ice thickness for the ice part and the seismic data only for the seabed reflection:

- Seismic only: ice thickness and water column from the two seismic picks.
- ApRES + seismic: water column from the seabed pick and the ApRES ice base (**final seabed elevation**).

## Scripts

| Script | Role |
|---|---|
| `Process_all_seismic_ApRES_rb25.m` | Driver. Set paths and the picking guesses for each shot, then run it. |
| `Process_seismic_ApRES_rb25.m` | Function. Geolocates the shot, samples the rasters, converts travel times to thickness and elevation, writes the `.xyz` file. |
| `correlation_traces_to_get_peak_v2.m` | Function. Picks the ice base and seabed travel times for one shot and makes the wiggle plot. |

## Inputs

Folder structure (`path` in the driver):

```
path/
├── DATA/       one text file per shot (e.g. 36.txt), matrix: samples x traces
├── RESULTS/    output; needs an xyz/ subfolder
├── PLOT/       output figures
├── Geode_ice_base_seabed_calc.xlsx
├── ice_thickness_ApRES_survey_rb_2025_50m.tif
└── DEM_WV_2025_rb_50m.tif
```

- **Shot file:** `DATA/<id>.txt`, one column per geophone.
- **Geolocation table (`.xlsx`):** needs columns `File_number` (e.g. `36.dat`), `Latitude`, `Longitude`. Coordinates are converted to EPSG:3031. An example is in the repository.
- **ApRES ice thickness raster:** positive thickness (m), on the EPSG:3031 grid. If the shot falls on a NaN cell, the nearest valid value is used. An example is in the repository.
- **Surface DEM (GeoTIFF):** surface elevation (m). An example is in the repository.

## Usage

Edit the driver:

```matlab
path     = "C:\path\to\SEISMIC\";
list_dat = [36];       % shot ids (36 -> 36.txt)
list_ice = [0.22];     % guess of ice base two-way travel time, from the wiggle plot
list_bed = [0.75];     % guess of seabed two-way travel time
list_tr  = {[]};       % bad traces to remove (e.g. {[7]}); [] for none
```

Then run `Process_all_seismic_ApRES_rb25;`. It loops over the shots.

How to choose the guesses: run a shot once with rough values, look at the wiggle plot, and update `list_ice` and `list_bed`. Use `NaN` when a reflection cannot be identified. Remove traces from a bad geophone or cable connection with `list_tr`.

## Method

1. **Load** the traces and remove the bad ones.
2. **Align** the traces with a hyperbolic (NMO) correction using the guess time and the geophone offsets (10 m spacing, 0.125 ms sampling).
3. **Matched filter:** convolve each aligned trace with a synthetic wavelet (one for the ice base, one for the seabed).
4. **Stack** the energy (mean of squared traces, log scale).
5. **Pick** the peak closest to the guess, within ±0.05 s. The ice base peak needs a minimum prominence of 0.05.
6. **Convert** to thickness and elevation:
   - ice thickness (seismic) = t_ice · v_ice / 2
   - water column (seismic) = (t_bed − t_ice) · v_water / 2
   - water column (ApRES + seismic) = (t_bed − t_ice,ApRES) · v_water / 2, with t_ice,ApRES = 2 · ice thickness / v_ice
   - ice base elevation = DEM surface − ApRES ice thickness
   - seabed elevation = ice base elevation − water column

## Outputs

For each shot, in `RESULTS/xyz/<id>.xyz`:

| Column | Description |
|---|---|
| `id` | shot file name |
| `X, Y` | coordinates in EPSG:3031 |
| `Seabed (ms)` | seabed travel time |
| `Ice base (ms)` | ice base travel time |
| `Ice thickness - radar (m)` | ApRES ice thickness |
| `Surface - DEM (m)` | DEM surface elevation |
| `Water column - seis (m)` | from the two seismic picks only |
| `Water column - radar (m)` | from the seabed pick and the ApRES ice base |
| `Ice base (m)` | ice base elevation (ApRES) |
| `Seabed -seis (m)` | seabed elevation, seismic only |
| `Seabed final (m)` | seabed elevation from ApRES ice thickness + seismic seabed pick |

Plots in `PLOT/`: `wiggle_<id>.txt.pdf` and `.png`, the traces with the ice base pick (cyan) and seabed pick (red).

## Parameters to check for a new site

In `correlation_traces_to_get_peak_v2.m`:
- `deltaT` (sampling interval), `spacing` (geophone spacing)
- `v_ice`, `v_bed` (water velocity)
- `guess_margin`, matched filter lengths

In `Process_seismic_ApRES_rb25.m`:
- `v_ice`, `v_water`

## Requirements

MATLAB with the Mapping Toolbox (`readgeoraster`, `projcrs`, `projfwd`), Signal Processing Toolbox (`butter`, `filtfilt`, `findpeaks`, `xcorr`) and Statistics Toolbox (`nanmean`).
