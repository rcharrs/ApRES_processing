% Scripts to analyse ApRES2025 Roi Baudouin data

% 

load spc_rb_2025.mat
DIR = dir; % Insert your path directory
DIR = "C:\Users\Raphaelle\OneDrive - UC Irvine\Desktop\RAPH_SEARCH\DATA_RESSOURCES\ApRES\BAUDOUIN\TIME_SERIES\2025\";
Name = "rb"; % Insert a name. In this example, 'rb' stands for Roi Baudouin.

%% Find thinning rate
fprintf('== Find thinning rate == ');

% Insert the depth range where to locate reflectors:
% lim1_B: minimum limit of the depth range where we expect the ice base reflector,
% lim2_B: maximum limit of the depth range where we expect the ice base reflector,
% lim1_I: minimum limit of the depth range of the internal layer,
% lim2_I: maximum limit of the depth range of the internal layer,
% lim1_vs: minimum limit of the depth range where we compute the vertical strain rate,
% lim2_vs: maximum limit of the depth range where we compute the vertical strain rate,

lim1_B = 757; lim2_B = 759;
lim1_I = 450; lim2_I = 550; % Take a larger interval? to better correct from the mean surface influence
lim1_vs = 460; lim2_vs = 700;

% The following function tracks a peak during an ApRES time series, between a given range. We compute that for the ice base (B), 
% the inner layers (I) and the inner layers where to compute the vertical
% strain rate (vs).
tpk_B = TrackPeakCross(spc_rb_2025,'limits',[lim1_B,lim2_B]);
tpk_I = TrackPeakCross(spc_rb_2025,'limits',[lim1_I,lim2_I]);

tr_B = tpk_B.w; % tr = thinning rate
tr_I = tpk_I.w;

t = tpk_B.t; % t = time

% Remove spikes from thinning rate (tr). First high pass filter, then
% remove "outliers", then linearly-interpolate over resulting gaps. To
% high-pass filter, remove low frequency variability by subtracting lpf
% version.

%tr_B(1:3) = [];
%tr_I(1:3) = [];
%t(1:3) = [];

tr_B_lpf = cheb(tr_B,0,0.01); % lpf stands for low pass filter
tr_B_hpf = tr_B-tr_B_lpf; % hpf stands for high pass filter
tr_I_lpf = cheb(tr_I,0,0.01);
tr_I_hpf = tr_I-tr_I_lpf;

% Form histogram and decide on threshold for spikes
figure; histogram(tr_B_hpf,2000)
xlim([-20,20]);

% Use threshold of 10
tr_B_dspk = tr_B;
tr_B_dspk(abs(tr_B_hpf)>10) = nan; % replace spikes with nans
tr_B_dspk = interpnan(t,tr_B_dspk); % interpnan is linear interpolation over nans
tr_I_dspk = tr_I;
tr_I_dspk(abs(tr_I_hpf)>10) = nan; % replace spikes with nans
tr_I_dspk = interpnan(t,tr_I_dspk); % interpnan is linear interpolation over nans

% Low pass filter with a cut-off of six hours. This is to try and smooth
% over artifacts from the despiking.
% Here, the second parameter is 0, the lower frequency cut-off (this is a
% low pass filter). In the second paramter, the high frequency cut-off,
% 1/12 is 1/12th of a day - half the sampling rate, or the "Nyquist
% frequency". We then divide by 1/8 because 1/8 of a day is the cut-off we
% require (three hours).
tr_B_cln = cheb(tr_B_dspk,0,1/12/0.125);
tr_I_cln = cheb(tr_I_dspk,0,1/12/0.125);

dt = median(diff(datenum(t)));
n_remove = round(3 / dt);

tr_B_dspk = tr_B_dspk(n_remove+1:end);
tr_B = tr_B(n_remove+1:end);
tr_B_cln = tr_B_cln(n_remove+1:end);
tr_I_cln = tr_I_cln(n_remove+1:end);
tr_I = tr_I(n_remove+1:end);
t    = t(n_remove+1:end);

% Plot original and clean versions, and a spectrum of despiked version.
% Also, include major tidal lines. Seems we have mainly O1, K1, M2 and S2.
% Remember that this is the tidal response of the ice shelf to the ocean
% tides. Any tidal signal in the melt rate is almost certainly negligible
% in comparison.
figure;plot(t,tr_B,t,tr_B_cln)
figure;pmtm(tr_B_dspk)
PlotTidalLines(12)
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Ice Base thinning signal before filtering');grid on

figure;plot(t,tr_I,t,tr_I_cln)
figure;pmtm(tr_I_dspk)
PlotTidalLines(12)
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Upper Inner Layer thinning signal before filtering');grid on

% To remove the effect of tides, apply a low pass filter with a cutoff of 3
% days.
tr_B_cln_lpf = cheb(tr_B_cln,0,1/12/3);
%tr_B_cln_lpf = tr_B_cln_lpf(n_remove+1:end);
figure;plot(t,tr_B_cln_lpf)
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Ice Base thinning rate, 3 days filter');grid on

%print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_B_cln_lpf_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');

tr_B_cln_lpf7 = cheb(tr_B_cln,0,1/12/7);
%tr_B_cln_lpf = tr_B_cln_lpf(n_remove+1:end);
figure;plot(t,tr_B_cln_lpf7)
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Ice Base thinning rate, 7 days filter');grid on

%print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_B_cln_lpf7_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS', sprintf('tr_B_cln_lpf7_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"tr_B_cln_lpf7");
%save(fullfile(DIR, 'RESULTS', sprintf('t_B_7_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"t");

tr_B_cln_lpf16 = cheb(tr_B_cln,0,1/12/16);
figure;plot(t,tr_B_cln_lpf16)
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Ice Base thinning rate, 16 days filter');grid on

%print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_B_cln_lpf16_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS', sprintf('tr_B_cln_lpf16_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"tr_B_cln_lpf16");
%save(fullfile(DIR, 'RESULTS', sprintf('t_B_16_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"t");

tr_I_cln_lpf = cheb(tr_I_cln,0,1/12/3);
tr_I_cln_lpf7 = cheb(tr_I_cln,0,1/12/7);
tr_I_cln_lpf16 = cheb(tr_I_cln,0,1/12/16);
%tr_I_cln_lpf = tr_I_cln_lpf(n_remove+1:end);
m_tr_I = mean(tr_I_cln_lpf,'omitnan');
m_tr_I7 = mean(tr_I_cln_lpf7,'omitnan');
m_tr_I16 = mean(tr_I_cln_lpf16,'omitnan');
figure;
plot(t, tr_I_cln_lpf, 'b', 'LineWidth', 1);
hold on
% ---- Horizontal mean line ----
yline(m_tr_I, '--r', 'LineWidth', 1.5);
% ---- Compute linear trend ----
% Convert time to decimal years
t_num = datenum(t);
t_years = (t_num - t_num(1)) / 365.25;  % time in years from start
% Remove NaNs for regression
valid_I = ~isnan(tr_I_cln_lpf);
p_I = polyfit(t_years(valid_I), tr_I_cln_lpf(valid_I), 1);
trend_line_I = polyval(p_I, t_years);

% Detrended signal
residuals_I = tr_I_cln_lpf - trend_line_I;

%Detect Abnormally High Values (Median Absolute Deviation
med_val = median(residuals_I(valid_I));
mad_val = median(abs(residuals_I(valid_I) - med_val));
% Convert MAD to robust std estimate
robust_std = 1.4826 * mad_val;
% Identify outliers (> 3 robust std)
outliers = abs(residuals_I - med_val) > 3 * robust_std;
% Remove them
residuals_clean = residuals_I;
residuals_clean(outliers) = NaN;

%Quantify Internal Variability
internal_std = std(residuals_clean,'omitnan');
internal_rms = rms(residuals_clean,'omitnan');
internal_range = max(residuals_clean) - min(residuals_clean);

fprintf('Internal variability (robust std) = %.4f m/yr\n', internal_std);
fprintf('Internal RMS variability          = %.4f m/yr\n', internal_rms);
fprintf('Peak-to-peak variability          = %.4f m/yr\n', internal_range);

plot(t, trend_line_I, '--k', 'LineWidth', 1.5);
% Trend slope (m/yr per year)
trend_slope_I = p_I(1);
% ---- Formatting ----
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Upper Inner Layer thinning rate');
grid on
% ---- Add text box with stats ----
txt = sprintf('Mean = %.3f m/yr\nTrend = %.4f m/yr^2', ...
               m_tr_I, trend_slope_I);
x_pos = t(round(length(t)*0.05));
y_pos = max(tr_I_cln_lpf);
text(x_pos, y_pos, txt, ...
    'BackgroundColor','white', ...
    'EdgeColor','black');
hold off

print(gcf, fullfile(DIR, 'PLOT', ...
    sprintf('tr_I_cln_lpf_%s-%s_%s.pdf', ...
    string(lim1_I), string(lim2_I), Name)), ...
    '-dpdf', '-bestfit');

figure
plot(t, residuals_I, 'b')
hold on
plot(t(outliers), residuals_I(outliers), 'ro')
yline(0,'k--')
title('Detrended thinning rate (internal variability)')
ylabel('Residual (m/yr)')
grid on

txt_1 = sprintf('Internal variability = %.4f m/yr', internal_std);
txt_2 = sprintf('Internal RMS variability = %.4f m/yr', internal_rms);
txt_3 = sprintf('Peak-to-peak variability = %.4f m/yr', internal_range);

x_pos = t(round(length(t)*0.05));
y_pos = max(tr_I_cln_lpf);
text(x_pos, y_pos, txt_1, ...
    'BackgroundColor','white', ...
    'EdgeColor','black');
text(x_pos, y_pos+50, txt_2, ...
    'BackgroundColor','white', ...
    'EdgeColor','black');
text(x_pos, y_pos+100, txt_3, ...
    'BackgroundColor','white', ...
    'EdgeColor','black');
hold off

print(gcf, fullfile(DIR, 'PLOT', ...
    sprintf('tr_I_cln_lpf_var_%s-%s_%s.pdf', ...
    string(lim1_I), string(lim2_I), Name)), ...
    '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS', sprintf('tr_I_cln_lpf_%s-%s_%s.mat',string(lim1_I), string(lim2_I), Name)),"tr_I_cln_lpf");

%% Correct from surface and firn changes
fprintf('== Correct from surface and firn changes == ');
tr_corr_cln_lpf = tr_B_cln_lpf - tr_I_cln_lpf;
tr_corr_m_cln_lpf = tr_B_cln_lpf - m_tr_I;
tr_corr_cln_lpf7 = tr_B_cln_lpf7 - tr_I_cln_lpf7;
tr_corr_m_cln_lpf7 = tr_B_cln_lpf7 - m_tr_I7;
tr_corr_cln_lpf16 = tr_B_cln_lpf16 - tr_I_cln_lpf16;
tr_corr_m_cln_lpf16 = tr_B_cln_lpf16 - m_tr_I16;
tr_corr_t_cln_lpf = tr_B_cln_lpf - trend_slope_I;
%tr_corr_cln_lpf = tr_B_cln_lpf;
figure;plot(t,tr_corr_cln_lpf)
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Thinning rate corrected from surface changes');grid on

%print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_corr_cln_lpf_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS', sprintf('tr_corr_cln_lpf_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"tr_corr_cln_lpf");

figure;plot(t,tr_corr_cln_lpf7)
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Thinning rate corrected from surface changes, 7 days filter');grid on

print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_corr_cln_lpf7_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');
%
%Save stucture 
%save(fullfile(DIR, 'RESULTS', sprintf('tr_corr_cln_lpf7_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"tr_corr_cln_lpf7");

figure;plot(t,tr_corr_cln_lpf16)
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Thinning rate corrected from surface changes, 16 days filter');grid on

%print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_corr_cln_lpf16_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS', sprintf('tr_corr_cln_lpf16_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"tr_corr_cln_lpf16");

%%Corrected using mean
figure;plot(t,tr_corr_m_cln_lpf)
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Thinning rate corrected from mean surface changes');grid on

%print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_corr_m_cln_lpf_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS', sprintf('tr_corr_m_cln_lpf_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"tr_corr_m_cln_lpf");

figure;plot(t,tr_corr_m_cln_lpf7)
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Thinning rate corrected from mean surface changes, 7 days filter');grid on

%print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_corr_m_cln_lpf7_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS', sprintf('tr_corr_m_cln_lpf7_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"tr_corr_m_cln_lpf7");


figure;plot(t,tr_corr_m_cln_lpf16)
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Thinning rate corrected from mean surface changes, 16 days filter');grid on

%print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_corr_m_cln_lpf16_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS', sprintf('tr_corr_m_cln_lpf16_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"tr_corr_m_cln_lpf16");

%%Corrected using trend
figure;plot(t,tr_corr_t_cln_lpf)
datetick('x',4)
ylabel('Thinning rate (m/yr)');
title('Thinning rate corrected from trend surface changes');grid on

%print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_corr_t_cln_lpf_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS', sprintf('tr_corr_t_cln_lpf_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"tr_corr_t_cln_lpf");


%% Find vsr: assuming constant through the year

% Above, we have been tracking the base of the ice shelf. Now we need to
% try and track the motion of internal reflectors. Do this using tsp, which
% divides the ice column into a sequence of layers, and cross-correlates
% the radar signal from each layer with the corresponding one from the next
% burst. But the bursts are separated by only 1 hour, and we get very noisy
% internal layers (not much changes in one hour). So I am correlating each
% burst with the one 24 hours later. This also removes most of the tidal
% signal. The parameter is called 'leapfrog'. Interstingly, for a lot of
% sites, we can quite successfully use a leapfrog of one or two. Not sure
% why this site is different.

 tspout = tsp(spc_rb_2025,'interval',10,'mult',50,'leapfrog',24);
%tspout = tsp(spc_pg,'interval',10,'mult',50,'leapfrog',24);

% The centre bottom graph shows the mean vertical velocity of the ice
% layers over the year. This is from fitting a straight line to each of the
% time series in the upper panel, and simply plotting the slope of the line
% as a function of depth.

% We need to extrapolate the vertical velocity graph to the depth of the
% basal reflector. From a rough look, for this site it looks like it's
% about -0.1 m per year. It gets a bit untidy below about 500 m depth. It's
% common for the vertical velocities to become messy as the base is
% approached.

% For an ice shelf that is freely floating, we would expect a
% constant vertical strain rate, which translates to a constant slope of
% the grapher of vertical velocity against depth. At this site, that is far
% from the truth. We are near a grounding line, and the ice can be doing
% various complicated things.

% Particularly strange is the horizontal compression in the upper 100 m,
% leading to a strong, positive vsr. Then a rapid change to horizontal
% extension (vertical thinning, negative vsr) from 100 m to ~250 m, and
% then nothing much until the complexity and messiness at 500 m.

% We then subtract the vsr, extrapolated to the ice base, from the thinning
% rate to get the basal melt rate.

%% Time-varying vsr?
fprintf('== Time-varying vertical strain ==');
% Except for variation at tidal frequencies, in cases where the site is a
% long way from grounding lines the vsr can be expected to be constant over
% the period of a year, say. Ifthe site is near grounded ice, or major
% shear margins, it might vary over longer periods. In some cases I've seen
% it gradually increase or decrease, and that has had an effect on the
% calculated longer term variability in melt rates.

% In the case of the Roi Baudouin site, I imagine that the rate of strain
% thinning will be generally low enough to ignore. But the data produced by
% tsp (in the tspout structure) contains all we need to calculate the
% variability. tspout.dr is the change in range (in metres) to each layer
% as a function of time, and tspout.dra is the amplitude of the
% cross-correlation coefficient: smaller numbers show a weaker (less
% reliable) correlation.

% Start by inspecting the graph showing vertical velocity against depth
% (central lower panel produced by tsp). In this case, you could take the
% interval from 300 to 500 m and fit a straight line, and see where it
% intersects the ice base. You can do that for every one of the pairs of
% bursts (separated by 'leapfrog'), and plot as a function of time the
% vertical velocity at the intersection.

% To start, though, it would be easiest to look at the variation with time
% of the mean vertical velocity between, say, 400 and 500 m. You can easily
% do that using TrackPeakPlot again:

%tpk_vsr = TrackPeakCross(spc_rb,'limits',[778,782],'leapfrog',3);
tpk_vsr = TrackPeakCross(spc_rb_2025,'limits',[lim1_vs,lim2_vs],'leapfrog',3);

% Here, we are keeping the leapfrog down to 3, so that we can see the tides
% in the time series. There are many spikes, so we need to to remove them
% and replace with nans, then linearly interpolate. The underlying
% variation is small, so we can simply look for outliers without first high
% pass filtering:

vs = tpk_vsr.w;
t_vs = tpk_vsr.t;

% Form histogram and decide on threshold for spikes
figure; histogram(vs,2000)
xlim([-20,20]);

% Use threshold of 10
vs_dspk = vs;
vs_dspk(abs(vs)>10) = nan; % replace spikes with nans
vs_dspk = interpnan(t_vs,vs_dspk); % interpnan is linear interpolation over nans

% Low pass filter with a cut-off of three hours to remove some artifacts of
% despiking
vs_cln = cheb(vs_dspk,0,1/12/0.125);

%Save stucture 
%save(fullfile(DIR, 'RESULTS',sprintf('vs_cln_%s-%s_%s.mat',string(lim1_vs), string(lim2_vs), Name)),"vs_cln");

figure;plot(t_vs,vs,t_vs,vs_cln)
figure;pmtm(vs_dspk)
PlotTidalLines(12)
datetick('x',4)
ylabel('Vertical strain (m)');
title('Vertical strain clean');grid on

% I've used various filtering methods and can't find any underlying trend.
% The mean value of the vertical velocity in this depth range (400-500 m)
% is -0.10 m/a, so if that is similar to the value at the ice base, then
% the contribution of vertical strain to the total thinning rate is very
% small. Of course, in the case of Petermann, where the non-summer thinning
% rate is also small, the contribution from vertical strain might be
% significant.

% To look for significant non-tidal variations we need to use low pass
% filtering methods. The cheb filter (used above) provides a starting
% point. In order to low pass filter to The approach we use is first to low
% pass filter, then to subsample the filtered version, and then low pass
% filter again. In my experience, it doesn;t work well to try and filter
% directly with a cutoff frequency that is too low compared with the
% sampling frequency. I find it better to use a higher cutoff frequency,
% then sub-sample, and then use a lower one. There may well be experts out
% there who know a better way, of course.

vs_cln_lpf = cheb(vs_dspk,0,1/12/1.5); % Filter at 1.5 days
vs_cln_lpf3d = cheb(vs_dspk,0,1/12/3); % Filter at 3 days
it = t_vs(1:12:end);               % Sub-sample to one sample per 12 hours
i_lpf = interp1(t_vs,vs_cln_lpf,it);
vs_cln_lpf15d = cheb(i_lpf,0,1/15);      % Filter at 15 days

figure; plot(it,vs_cln_lpf15d)
datetick('x', 4)
ylabel('Vertical strain (m)');
title('Vertical strain 15 days filtered');grid on

figure; plot(t_vs,vs_cln_lpf3d)
datetick('x', 4)
ylabel('Vertical strain (m)');
title('Vertical strain 3 days filtered');grid on

%print(gcf, fullfile(DIR, 'PLOT', sprintf('vs_cln_lpf3d_%s-%s_%s.pdf',string(lim1_vs), string(lim2_vs), Name)), '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS', sprintf('vs_cln_lpf3d_%s-%s_%s.mat',string(lim1_vs), string(lim2_vs), Name)),"vs_cln_lpf3d");
%save(fullfile(DIR, 'RESULTS',sprintf('t_vs_%s-%s_%s.mat',string(lim1_vs), string(lim2_vs), Name)),"t_vs");

% There's a lot of variability, but I think that's mainly from the noisy
% periods of the record that have been removed and interpolated over. There
% is another method for extracting the underlying trend that I can tell you
% about sometime, or you can check out (SSA - Singular Spectrum Analysis).
% I have a function that can do that, but I think the data here are telling
% us that the strain rate is essentially constant through the year. See how
% you get on with the Petermann data, whichwe can talk about once you've
% made a start.


% To Do: use vsr to compute basal melt + save outputs
fprintf('== Time-varying vertical strain rate (compression rate) ==');

%% Compute compression rate for ice not affected nether by surface, firn nor by basal melt processes
fprintf('== Compute Vertical strain rate for inner layers, independant of surface, firn and melt processes ==');
y_min = 460;
y_max = 700;

tsp_n = tsp_new(spc_rb_2025L, 'plot', 0, 'interval', 5, 'compression', 1,'dmax', y_max);

cr_3D_init = tsp_n.cmpr_time;
y = tsp_n.y;
t_cr = tsp_n.t;

% Trouver l'index où T atteint ou dépasse la valeur donnée
idx = find(y >= y_min, 1, 'first');
    
% Vérifier si une valeur correspondante a été trouvée
if isempty(idx)
    error('Aucune valeur dans T ne dépasse ou n''atteint la valeur donnée.');
end

% Extraire la partie de SPC avant cet index
cr_3D_cut = cr_3D_init(1:idx-1, :);

%% Compression of depth intervals as function of time

cr = mean(cr_3D_cut, 1, 'omitnan');
std_cr = std(cr_3D_cut, 0, 1, 'omitnan');
%mean_cmpr_time = [0, mean_cmpr_time];
%std_cmpr_time  = [0, std_cmpr_time];

figure;
%fill([out.t, fliplr(out.t)], ...
    %[mean_cmpr_time + std_cmpr_time, ...
    %fliplr(mean_cmpr_time - std_cmpr_time)], ...
    %[0.9 0.9 0.7], 'EdgeColor', 'none');
%hold on;
plot(t_cr, cr);
datetick('x', 'mmm-yyyy');
xlabel('Time'); ylabel('Compression Rate (m/yr)');
title(sprintf('Compression Rate Over Time %s-%s',string(y_min), string(y_max)));
grid on;

mu = mean(cr, 'omitnan');
sigma = mean(std_cr, 'omitnan');
text(0.98, 0.02, ...  % near bottom-right (X,Y in normalized units)
    sprintf('\\mu = %.2e\n\\sigma = %.2e', mu, sigma), ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 10, ...
    'BackgroundColor', 'w', ...
    'EdgeColor', 'k', ...
    'Margin', 4);

%print(gcf, fullfile(DIR, 'PLOT', sprintf('cr_%s.pdf', Name)), '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS', sprintf('cr_%s.mat', Name)),"cr");

%% Correct cr from artefacts and tides

% Form histogram and decide on threshold for spikes
figure; histogram(cr,2000)
xlim([-0.01,0.01]);

% Use threshold of 10
cr_dspk = cr;
cr_dspk(abs(cr)>0.003) = nan; % replace spikes with nans
cr_dspk = interpnan(t_cr,cr_dspk); % interpnan is linear interpolation over nans

% Low pass filter with a cut-off of three hours to remove some artifacts of
% despiking
cr_cln = cheb(cr_dspk,0,1/12/0.125);

%Save stucture 
%save(fullfile(DIR, 'RESULTS',sprintf('cr_cln_%s-%s_%s.mat',string(y_min), string(y_max), Name)),"cr_cln");

figure;plot(t_cr,cr,t_cr,cr_cln)
figure;pmtm(cr_dspk)
PlotTidalLines(12)
datetick('x',4)
ylabel('Vertical strain rate (m)');
title('Vertical strain rate clean');grid on

cr_cln_lpf = cheb(cr_dspk,0,1/12/3); % Filter at 3 days

figure; plot(t_cr,cr_cln_lpf)
datetick('x', 4)
ylabel('Vertical strain rate (m)');
title('Vertical strain rate 3 days filtered');grid on

%print(gcf, fullfile(DIR, 'PLOT', sprintf('cr_cln_lpf_%s-%s_%s.pdf',string(y_min), string(y_max), Name)), '-dpdf', '-bestfit');

%Save stucture 
save(fullfile(DIR, 'RESULTS',sprintf('cr_cln_lpf_%s-%s_%s.mat',string(y_min), string(y_max), Name)),"cr_cln_lpf");
save(fullfile(DIR, 'RESULTS',sprintf('t_cr_%s-%s_%s.mat',string(y_min), string(y_max), Name)),"t_cr");


%% Compute basal melt over time
fprintf('== Compute final basal melt ==');
t(1) = [];
cr_cln_lpf(1:4) = [];
cr_cln_lpf(end) = [];
cr_cln_lpf = cr_cln_lpf'

%[Ninterval, Nt] = size(t);
%tr_melt = nan(Ninterval, Nt-1);
%tr_melt = zeros(length(tr_corr_cln_lpf) - 1, 1);
n = length(tr_corr_cln_lpf);  % ou size(tr_corr_cln_lpf, 1)
tr_melt = zeros(n - 1, 1);
tr_melt_m = zeros(n - 1, 1);
tr_melt_t = zeros(n - 1, 1);

for i = 1:(n - 1)
    tr_melt(i) = tr_corr_cln_lpf(i+1) - cr_cln_lpf(i) * tr_corr_cln_lpf(i);
    tr_melt_m(i) = tr_corr_m_cln_lpf(i+1) - cr_cln_lpf(i) * tr_corr_m_cln_lpf(i);
    tr_melt_t(i) = tr_corr_t_cln_lpf(i+1) - cr_cln_lpf(i) * tr_corr_t_cln_lpf(i);
%end
%for i = 1:length(t)
    %tr_melt(:, i) = tr_corr_cln_lpf(:, i+1) - cr_cln_lpf(i) .* tr_corr_cln_lpf(:, i);
    %tr_melt(i) = tr_corr_cln_lpf(i+1) - cr_cln_lpf(i) * tr_corr_cln_lpf(i);
end

% Compute mean and std of w_melt over depth (omit NaNs)
mean_melt = mean(tr_melt, 1, 'omitnan');
std_melt  = std(tr_melt, 0, 1, 'omitnan');
mean_melt_m = mean(tr_melt_m, 1, 'omitnan');
std_melt_m  = std(tr_melt_m, 0, 1, 'omitnan');
mean_melt_t = mean(tr_melt_t, 1, 'omitnan');
std_melt_t  = std(tr_melt_t, 0, 1, 'omitnan');

figure;
hold on;

% Mean ± std shaded region
%fill([t, fliplr(t)], ...
%     [mean_melt + std_melt, fliplr(mean_melt - std_melt)], ...
%     [0.8 0.9 1], 'EdgeColor', 'none', 'FaceAlpha', 0.4);

% Overlay basal melt
plot(t, tr_melt, 'k-', 'LineWidth', 1);
% Mean line
plot(t, mean_melt, 'b--', 'LineWidth', 1.5);

xlabel('Time');
ylabel('Thinning Rate (m/year)');
title('Thinning Rate Due to Melt');
%legend('Mean ± Std', 'Mean Melt', 'Basal Melt', 'Location', 'Best');
grid on;
datetick('x', 'mmm-yyyy');

mu = mean_melt;
sigma =std_melt;
text(0.98, 0.02, ...  % near bottom-right (X,Y in normalized units)
    sprintf('\\mu = %.2e\n\\sigma = %.2e', mu, sigma), ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 10, ...
    'BackgroundColor', 'w', ...
    'EdgeColor', 'k', ...
    'Margin', 4);

%print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_melt_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');

%Save stucture 
save(fullfile(DIR, 'RESULTS',sprintf('tr_melt_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"tr_melt");
save(fullfile(DIR, 'RESULTS',sprintf('t_melt_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"t");

%% Mean correctiom
figure;
hold on;

% Mean ± std shaded region
%fill([t, fliplr(t)], ...
%     [mean_melt + std_melt, fliplr(mean_melt - std_melt)], ...
%     [0.8 0.9 1], 'EdgeColor', 'none', 'FaceAlpha', 0.4);

% Overlay basal melt
plot(t, tr_melt_m, 'k-', 'LineWidth', 1);
% Mean line
plot(t, mean_melt_m, 'b--', 'LineWidth', 1.5);

xlabel('Time');
ylabel('Thinning Rate (m/year)');
title('Thinning Rate Due to Melt (correction mean)');
%legend('Mean ± Std', 'Mean Melt', 'Basal Melt', 'Location', 'Best');
grid on;
datetick('x', 'mmm-yyyy');

mu = mean_melt_m;
sigma =std_melt_m;
text(0.98, 0.02, ...  % near bottom-right (X,Y in normalized units)
    sprintf('\\mu = %.2e\n\\sigma = %.2e', mu, sigma), ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 10, ...
    'BackgroundColor', 'w', ...
    'EdgeColor', 'k', ...
    'Margin', 4);

%print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_melt_m_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS',sprintf('tr_melt_m_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"tr_melt_m");

%% Trend correction
figure;
hold on;

% Mean ± std shaded region
%fill([t, fliplr(t)], ...
%     [mean_melt + std_melt, fliplr(mean_melt - std_melt)], ...
%     [0.8 0.9 1], 'EdgeColor', 'none', 'FaceAlpha', 0.4);

% Overlay basal melt
plot(t, tr_melt_t, 'k-', 'LineWidth', 1);
% Mean line
plot(t, mean_melt_t, 'b--', 'LineWidth', 1.5);

xlabel('Time');
ylabel('Thinning Rate (m/year)');
title('Thinning Rate Due to Melt (correction trend)');
%legend('Mean ± Std', 'Mean Melt', 'Basal Melt', 'Location', 'Best');
grid on;
datetick('x', 'mmm-yyyy');

mu = mean_melt_t;
sigma =std_melt_t;
text(0.98, 0.02, ...  % near bottom-right (X,Y in normalized units)
    sprintf('\\mu = %.2e\n\\sigma = %.2e', mu, sigma), ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 10, ...
    'BackgroundColor', 'w', ...
    'EdgeColor', 'k', ...
    'Margin', 4);

%print(gcf, fullfile(DIR, 'PLOT', sprintf('tr_melt_t_%s-%s_%s.pdf',string(lim1_B), string(lim2_B), Name)), '-dpdf', '-bestfit');

%Save stucture 
%save(fullfile(DIR, 'RESULTS',sprintf('tr_melt_t_%s-%s_%s.mat',string(lim1_B), string(lim2_B), Name)),"tr_melt_t");