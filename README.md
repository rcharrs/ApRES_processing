# ApRES_processing

MATLAB scripts to process ApRES (phase-sensitive FMCW radar, 200-400 MHz) time series. The repository goes from raw data to basal melt rate time series. The method tracks the ice base reflection and compares it to an internal layer, so that the ice thickness change is independent of surface and firn processes.

## Preliminary checks

Quick quality checks and first processing of the data (codes by Keith Nicholls).

### Step 1: Visual check of the bursts

```matlab
% Plot amplitude and phase of the data files
fmcw_plot;
```

### Step 2: Stack the bursts into a time series

```matlab
% Compute the spectrum of each burst in a set of ApRES data
spc = calc_spectra('files', 0, 'dmax', 1300);
```

### Step 3: Plot the amplitude of the spectra

```matlab
PlotAmp(spc);
```

### Step 4: Time series processing

```matlab
tsp_out = tsp(spc, 'plot', 1, 'interval', 6);
```

The output figure shows:
- **Top:** stack of displacement time series (depth interval set to 6 m above).
- **Bottom left:** first and last amplitude.
- **Bottom middle:** vertical velocity for each depth interval.
- **Bottom right:** mean correlation amplitude for each depth interval.

## Roi Baudouin 2025 time series

Scripts used to process the ApRES2025 time series at Roi Baudouin (see Charrassin et al., in prep).

### Step 1: Stack the bursts into a time series

```matlab
spc_rb_2025 = calc_spectra('files', 0, 'dmax', 1300);
```

### Step 2: From spectra to basal melt rate

```matlab
Analyse_rb_2025;
```

Before running, edit the script:
- `DIR`: path to your data folder (it needs `PLOT/` and `RESULTS/` subfolders).
- `Name`: label used in output file names (e.g. `'rb'`).
- Depth ranges (m) where reflectors are tracked: `lim1_B`/`lim2_B` (ice base), `lim1_I`/`lim2_I` (internal layer), `lim1_vs`/`lim2_vs` (vertical strain rate).

The method:
1. **Track** the peak of the ice base reflection and of a chosen internal layer to get their thinning rates.
2. **Clean** the signals: remove spikes (high-pass filter + threshold, then linear interpolation) and low-pass filter.
3. **Remove tides** with a 3-day low-pass filter. A 7-day and a 16-day version are also computed.
4. **Correct for surface and firn changes** by subtracting the thinning rate of the internal layer from that of the ice base.
5. **Compute the vertical strain (compression) rate** of internal layers not affected by surface, firn or melt processes, then clean it and filter it at 3 days.
6. **Compute the basal melt rate**, correcting for vertical strain.

### Outputs

Saved in `DIR/RESULTS`:

| Variable | Description |
|---|---|
| `cr_cln_lpf` | Compression rate, corrected for tides and spikes |
| `t_cr` | Time of the compression rate |
| `tr_melt` | Basal melt rate (m/yr) |
| `t_melt` | Time of the basal melt rate |

### Options

If the internal layer is noisy (weak signal or poor burst quality), use an alternative correction for the surface signal:
- `tr_melt_m`: uses the **mean** of the internal layer thinning rate.
- `tr_melt_t`: uses the **linear trend** of the internal layer thinning rate.

These are computed in the script but not saved by default.

## Requirements

MATLAB, plus the ApRES toolbox functions (`calc_spectra`, `tsp`, `TrackPeakCross`, etc.) and the helper functions `cheb`, `interpnan` and `PlotTidalLines` on your path.
