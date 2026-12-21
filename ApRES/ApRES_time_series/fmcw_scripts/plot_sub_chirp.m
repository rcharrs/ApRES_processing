% Script to creat range amplituce plot ussing a limited portion of a chirp

start_freq = 200; % starting frequency (200 <=start_freq < end_freq)
end_freq = 400; % ending frequency (start_freq <end_freq <=400)
burst_no = 1; % Burst to use within file (usually 1 if one burst per file)

% Find name of data file
[fname,path] = uigetfile('*.dat','Select ApRES data file');

% Load the burst from the file
vdat = fmcw_load([path,fname],burst_no);

% Average all the chirps in the burst
v = mean(vdat.vif);

% Transform the required section of the chirp into the range domain
[spc,range] = PerformCFFT(v,'f0',start_freq*1e6,'f1',end_freq*1e6);

% Plot the amplitude
figure
plot(range,20*log10(abs(spc)))
grid
title([fname,': ',num2str(start_freq),' to ',num2str(end_freq),'MHz'],'interpreter','none')
xlabel('Range (m)')
ylabel('Amplitude (dB)')
xlim([0,3500])
