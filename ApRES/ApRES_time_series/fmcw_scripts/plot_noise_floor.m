% Script to plot noisefloor as a function of number of chirps being
% averaged. Operates on a single burst

avge_int = 1;
r = [2000,2500];
start_freq = 200; % starting frequency (200 <=start_freq < end_freq)
end_freq = 400; % ending frequency (start_freq <end_freq <=400)
burst_no = 1; % Burst to use within file (usually 1 if one burst per file)

% Find name of data file
[fname,path] = uigetfile('*.dat','Select ApRES data file');

% Load the burst from the file
vdat = fmcw_load([path,fname],burst_no);

% Convert the range limits for noise calculation into bin number
s = floor(4*r*vdat.B*(end_freq-start_freq)*1e6/((vdat.f1-vdat.f0)*vdat.ci * vdat.T));
if s(2)>vdat.SamplesPerChirp, s(2) = vdat.SamplesPerChirp; end

% Create sequence of number of chirps to average
n = [1,avge_int:avge_int:vdat.ChirpsInBurst];

% Prepare vector to accept noise level
noise = zeros(length(n),1);

for k = 1:length(n)
    % v takes average chirp
    if n(k)>1
        v = mean(vdat.vif(1:n(k),:));
    else % If k'th n is 1, then mean is simply the single chirp
        v = vdat.vif(n(k),:);
    end
    % Transform the required section of the chirp into the range domain
    [spc,range] = PerformCFFT(v,'f0',start_freq*1e6,'f1',end_freq*1e6);
    
    % Calculate noise between s(1) and s(2)
    noise(k) = 20*log10(rms(spc(s(1):s(2))));
end

% Plot the amplitude
figure
plot(range,20*log10(abs(spc)))
grid
title([fname,': ',num2str(start_freq),' to ',num2str(end_freq),'MHz'],'interpreter','none')
xlabel('Range (m)')
ylabel('Amplitude (dB)')
xlim([0,3500])

% Plot the noise as a function of number of chirps in average
figure
semilogx(n,noise)
%plot(log10(n),noise)
% Plot ideal noice characteristic
hold
plot(n,noise(1)-10*(log10(10*n)-1))
grid
title([fname,': ',num2str(start_freq),' to ',num2str(end_freq),'MHz'],'interpreter','none')
xlabel('Number of chirps')
ylabel('Noise (dB)')


