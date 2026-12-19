# ApRES_processing
Repository of MATLAB scripts used to process ApRES time series and surveys. The repository includes codes to process ApRES time series, from raw data to basal melt time series. The method identify the ice base reflection and compare it to internal layers to estimate the ice thickness change. 

## PRELIMINARY CHECK.
The following steps show preliminary scripts to check the quality of the data and preliminary process the data. Codes by Keith Nicholls.

### Step 1: Visual check of the ApRES bursts.
% Preliminary plot of the amplitude and phase of data files. 
fmcw_plot;

### Step 2: Stacking data in a time series.
% This function is computing the spectra from each burst in a set of ApRES data.
spc = calc_spectra('files', 0, 'dmax', 1300);

### Step 3: Visualize the amplitude of the spectra.
PlotAmp(spc);

### Step 4: Time series processing.
% Output plot shows: (TOP) Stack of time series of displacements, interval depth has been set up at 6 in the code above; (BOTTOM LEFT) First and last amplitude; (BOTTOM MIDDLE) Vertical velocity measured for each depth interval; (BOTTOM RIGHT) Average correlation amplitude for each depth interval.

tsp_out = tsp(spc, 'plot', 1, 'interval', 6);

## SCRIPTS used to process Roi Baudouin data.
The following steps show the scripts used to process the Roi Baudouin data. This README shows the codes for the time series of the instrument ApRES2025 (see Charrassin et al., in prep).

### Step 1: Stacking data in a time series.
spc_rb_2025 = calc_spectra('files', 0, 'dmax', 1300);

### Step 2: Process the time series from spectra to basal melt rates.
% The method includes tracking the peak of the ice base reflection and of a chosen internal layer. Subtracting the thinning rate of the internal layer from the thinning rate of the ice base to be independent of surface processes. Correcting the remaining signal from the tide (3-day averaged). Smoothing of the signal (7-days and 16-days average. Correcting form the vertical strain rate.

Analyze_rb_2025;

OUTPUTS:

cr_cln_lpf: Compression rate corrected from tides and spikes.
t_cr: Time corresponding to the compression rate.
tr_melt: Basal melt rate.
t_melt: Time corresponding to the basal melt rate.

Options: If the internal layers are noisy because of the quality of the bursts/signal too weak, use tr_m_melt (using the mean of the internal layer) or tr_t_melt (using the trend of the internal layers).



