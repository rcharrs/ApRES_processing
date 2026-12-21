%clear; clc; close all;
function out = correlation_traces_to_get_peak_v2(plot_path, data_path, files, ice_guess, bed_guess, bad_traces)
%% ===================== PARAMETERS =====================
% 
% if nargin < 5
%     bad_traces = [];
% end

% Acquisition
deltaT  = 0.000125;   % sampling interval (s)
spacing = 10;         % geophone spacing (m)

% Velocities (adjust if needed)
v_ice = 3800;         % m/s
%v_bed = 1430.64; %PETERMANN        % first approximation
v_bed = 1446.22; %ROI BAUDOUIN

% Initial guesses (seconds)
%bed_guess = 0.7;
%ice_guess = 0.38;
guess_margin = 0.05;

% Matched filters
sample_conv_len_bed = 52;
sample_conv_len_ice = 24;

impulse_bed = -sin(linspace(0,2*pi,sample_conv_len_bed));
impulse_bed(1:floor(end/2)) = impulse_bed(1:floor(end/2))/2;

impulse_ice = -sin(linspace(0,2*pi,sample_conv_len_ice));
impulse_ice(1:floor(end/2)) = impulse_ice(1:floor(end/2))/2;

%% ====== PLOT IMPULSE IDEAL SIGNAL ================
% figure;
% hold on;
% 
% tb = (0:length(impulse_bed)-1) * deltaT * 1e3;
% ti = (0:length(impulse_ice)-1) * deltaT * 1e3;
% 
% plot(tb, impulse_bed / max(abs(impulse_bed)), 'r', 'LineWidth', 2);
% plot(ti, impulse_ice / max(abs(impulse_ice)), 'b', 'LineWidth', 2);
% 
% xlabel('Time (ms)');
% ylabel('Normalized amplitude');
% title('Synthetic wavelets (matched filters)');
% legend('Bed wavelet','Ice wavelet');
% grid on;

%% ===================== OUTPUT =====================

seabed_pick_ms = nan(length(files),1);
ice_base_pick_ms = nan(length(files),1);

%% ===================== LOOP =====================

for k = 1:length(files)

    fprintf('Processing file %d / %d\n', k, length(files));

    %% ---- Load data ----
    traces = load(fullfile(data_path, files(k).name));
    [nt, ntr] = size(traces);

    % ---- REMOVE BAD TRACES ----
    if ~isempty(bad_traces)
        bad_traces = bad_traces(bad_traces >= 1 & bad_traces <= ntr); % safety
        traces(:, bad_traces) = [];
        fprintf('  Removed traces: %s\n', mat2str(bad_traces));
    end
    
    [nt, ntr] = size(traces); % update after removal

    Delay = (0:nt-1)' * deltaT;

    %% ---- PASS-BAND FILTER BUTTERWORTH ----

    fs = 1 / deltaT;
    
    % --- paramètres du filtre ---
    fmin = 120;    % Hz (à tester)
    fmax = 300;   % Hz (à tester)
    order = 4;
    
    [b, a] = butter(order, [fmin fmax]/(fs/2), 'bandpass');
    
    % --- application du filtre ---
    traces_filt = zeros(size(traces));
    
    for i = 1:ntr
        tr = traces(:,i);
        tr = tr - mean(tr); % enlever offset DC
        traces_filt(:,i) = filtfilt(b, a, tr); % zéro phase
    end
    
    % remplacer traces
    %traces = traces_filt;

    %% ---- PLOT RAW SEISMIC (IMPULSES) ----

    t_ms = Delay * 1e3;
    
    % --- Test filters ---
    bands = [
        30 120;
        120 300;
        %80 400;
    ];
    
    for ib = 1:size(bands,1)
    
        fmin = bands(ib,1);
        fmax = bands(ib,2);
    
        [b,a] = butter(4, [fmin fmax]/(fs/2), 'bandpass');
    
        test_trace = filtfilt(b,a,traces(:, round(ntr/2)));
    
        %figure;
        %plot(t_ms, test_trace);
        %set(gca,'YDir','reverse');
        %title(sprintf('Bandpass %d-%d Hz', fmin, fmax));
    end

    % --- Sectra ---
    trace = traces(:, round(ntr/2));

    N = length(trace);
    f = (0:N-1)*(fs/N);
    
    figure;
    plot(f, abs(fft(trace)));
    xlim([0 1000]);
    title('Frequential spectra');
    xlabel('Hz');

    %% ---- OFFSETS (PHYSICS-BASED NMO) ----

    x = spacing * (0:ntr-1); % offsets
    x = x - mean(x);  % centre les offsets (important pour stabilité)

    % --- Bed ---
    t_bed = sqrt(bed_guess^2 + (x./v_bed).^2);
    dt_bed = t_bed - bed_guess;
    Offset_bed = round(dt_bed / deltaT);

    % --- Ice ---
    t_ice = sqrt(ice_guess^2 + (x./v_ice).^2);
    dt_ice = t_ice - ice_guess;
    Offset_ice = round(dt_ice / deltaT);

    %% ---- ALIGN TRACES ----

    tracesAlign_bed = nan(nt, ntr);
    tracesAlign_ice = nan(nt, ntr);

    for j = 1:ntr

        shift_bed = Offset_bed(j);
        shift_ice = Offset_ice(j);

        % --- Bed alignment ---
        if shift_bed < nt
            tracesAlign_bed(1:nt-shift_bed, j) = traces(shift_bed+1:end, j);
        end

        % --- Ice alignment ---
        if shift_ice < nt
            tracesAlign_ice(1:nt-shift_ice, j) = traces(shift_ice+1:end, j);
        end
    end

    %% ---- CONVOLUTION (MATCHED FILTER) ----

    conv_bed = nan(nt, ntr);
    conv_bed_slope = nan(nt, ntr);
    conv_ice = nan(nt, ntr);

    for j = 1:ntr
        conv_bed(:,j) = conv(tracesAlign_bed(:,j), impulse_bed, 'same');
        conv_bed_slope(:,j) = conv(traces(:,j), impulse_bed, 'same');
        conv_ice(:,j) = conv(tracesAlign_ice(:,j), impulse_ice, 'same');
    end

    %% ---- STACK ----

    stack_bed = mean(conv_bed.^2, 2, 'omitnan');
    stack_ice = mean(conv_ice.^2, 2, 'omitnan');

    % log scale
    stack_bed = log10(stack_bed);
    stack_ice = log10(stack_ice);

    %% ===================== TRACE-BY-TRACE CROSS-CORRELATION =====================

    dt_shift = nan(1, ntr-1);

    for j = 1:ntr-1
        
        tr1 = conv_bed_slope(:,j);
        tr2 = conv_bed_slope(:,j+1);
        
        % enlever NaN
        tr1(isnan(tr1)) = 0;
        tr2(isnan(tr2)) = 0;
        
        % cross-correlation
        [c, lags] = xcorr(tr2, tr1, 200, 'coeff');
        
        % trouver max corr
        [~, idx] = max(c);
        
        dt_shift(j) = lags(idx) * deltaT;
    end

    dx = spacing;

    slope_local = dt_shift / dx;

    slope = nanmean(slope_local);

    theta = atan(slope);
    theta_deg = rad2deg(theta);

    %fprintf('  Slope local: %.1f m/s\n', slope_local);
    %fprintf('  Slope: %.2f m\n', slope);
    %fprintf('  Dip: %.2f deg\n', theta_deg);

    %figure;
    %plot(slope_local, '-o');
    %xlabel('Trace index');
    %ylabel('dt/dx (s/m)');
    %title('Cross-correlation slope');
    %grid on;

    %% ===================== BED PICK =====================

    mask = (Delay > (bed_guess - guess_margin)) & ...
           (Delay < (bed_guess + guess_margin));

    signal = stack_bed;
    signal(~mask) = nan;

    [pks, locs] = findpeaks(signal, Delay);

    if isempty(pks)
        seabed_pick_ms(k) = nan;
    else
        % pick closest to guess (more stable than max)
        [~, ind] = min(abs(locs - bed_guess));
        seabed_pick_ms(k) = locs(ind) * 1e3;
    end

    %% ===================== ICE PICK =====================

    mask = (Delay > (ice_guess - guess_margin)) & ...
           (Delay < (ice_guess + guess_margin));

    signal = stack_ice;
    signal(~mask) = nan;

    [pks, locs] = findpeaks(signal, Delay, 'MinPeakProminence', 0.05);

    if isempty(pks)
        ice_base_pick_ms(k) = nan;
    else
        [~, ind] = min(abs(locs - ice_guess));
        ice_base_pick_ms(k) = locs(ind) * 1e3;
    end
    %% ---- STACK WITH PICKS ----

    %figure;
    %plot(Delay*1e3, stack_bed, 'k', 'LineWidth', 1.5); hold on;
    %plot(Delay*1e3, stack_ice, 'b', 'LineWidth', 1.5);
    
    %xline(seabed_pick_ms(k), 'r', 'LineWidth', 2);
    %xline(ice_base_pick_ms(k), 'c', 'LineWidth', 2);
    
    %xlabel('Time (ms)');
    %ylabel('Log Energy');
    %title(['Stack + Picks:', files(k).name]);
    
    %legend('Bed energy','Ice energy','Seabed pick','Ice pick');

    %print(gcf, fullfile(path,'PLOT', sprintf('stack_%s.pdf',files(k).name)), '-dpdf', '-bestfit');
    
    %% ---- PLOT ----

    % --- Wiggle plot ---
    figure;
    hold on;

    scale = 10; % change scale if needed
    dx = 4; % spacing factor (try 2, 3, etc.)

    for i = 1:ntr
        trace = traces(:, i);
        trace = trace / max(abs(trace)); % normalize

        plot(dx*i + scale * trace, t_ms, 'k');
    end
    
    ib = yline(ice_base_pick_ms(k), 'c', 'LineWidth', 2, 'DisplayName','Ice base pick');
    sb = yline(seabed_pick_ms(k), 'r', 'LineWidth', 2, 'DisplayName','Seabed pick');
    legend([ib, sb],{'Ice base pick', 'Seabed pick'},...
        'Location','southeast')
    set(gca, 'YDir', 'reverse');
    xlabel('Trace number');
    ylabel('Time (ms)');
    title(['Wiggle Plot - ', files(k).name]);
    print(gcf, fullfile(plot_path, sprintf('wiggle_%s.pdf',files(k).name)), '-dpdf', '-bestfit');
    print(gcf, fullfile(plot_path, sprintf('wiggle_%s.png',files(k).name)), '-dpng', '-r300');

    %% ---- DISPLAY ----

    fprintf('  Seabed: %.3f ms\n', seabed_pick_ms(k));
    fprintf('  Ice base: %.3f ms\n', ice_base_pick_ms(k));

end

out.seabed = seabed_pick_ms;
out.ice_base = ice_base_pick_ms;