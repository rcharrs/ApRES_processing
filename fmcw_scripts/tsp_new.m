
% Time series processing
%
% Requires structure from calc_spectra, then creates stack of time series
% of range to each depth interval.
%
% Returns structure containing dr, dra, t and y
%   dr = double array of displacements (m)
%   dra = double array of correlations
%   y = vector of central depths of each interval (m) 
%   t = vector of times (datenum)
%   w = vertical velocity from each interval (m/yr)
%   slopes = gradient of linear fit to each time series formed by cumsum(dr)
%   tides = structure array containing u-tide output for the
%           motion (i.e. cumsum(dr) not speed) for each of the depth
%           intervals. Only if 'tides' set to 1.
%
% Input parameters are:
%   spectra = structure from calc_spectra
% Optional value pairs:
%   'tspout',   Output structure from previous invocation. Any available
%               data will be plotted if plot=1(eg if tides structure
%               array exists in tspout, then those results will be plotted etc).
%               Original spectra structure is still required.
%   'leapfrog', Defaults to 1. Separation (in sample intervals) between
%               profiles that are being cross-correlated (unless
%               'leapfrogdays' is set to 1.
%   'leapfrogdays', Defaults to 0. If 1, 'leapfrog' is measured in days
%   'interval', Defaults to 8 m. Depth interval (m) of sections of profile
%               that are being cross-correlated.
%               If interval is a vector, it is treated as a vector of
%               depths defining bin sequence
%   'plot',     If 1, plot some things. Default is 0.
%
%   'tides',    If 1, then do tidal analysis using U-tide. This could be
%               very slow. Default is 0.
%   'cons',     Cell array of tidal constituents. Ignored if tides is 0.
%               Default is {'M2  ';'S2  ';'O1  ';'K1  ';'MSF '}
%   'lat',      Latitude of site used for nodal corrections. Ignored if
%               tides is 0. Default = -80 degrees
%   'dmax',     Maximum depth (m) we are interested in
%   'startday', Start of time period of interest (default is start)
%   'endday',   End of time period of interest (default is end)
%   'mult'      Multiplier for amplitude of time series in plot (default = 1)
%   'overlap'   Fractional overlap of sequential depth intervals (default = 0.0)
%
% eg: out = tsp(spc,'interval',4,'leapfrog',4);
%     tsp(spc, 'tspout', out, 'plot',1);
%     out = tsp(spc,'dmax',900,'tides',1,'lat',-75,'plot',1);

function out = tsp(spectra,varargin)

rad2m = spectra.rad2m;
m2bin = spectra.m2bin;
bin2m = 1/m2bin;
out.m2bin = m2bin;
out.rad2m = rad2m;
out.bin2m = bin2m;
spc = spectra.spc;
maxbin = spectra.maxbin;

% Set defaults for input parameter pairs
dh = 8; % Nominal depth interval (m). (To be updated to nearest bin.)
leapfrog = 1; % Leapfrog
doplot = 0;
dotides = 0;
cnsts = {'MSF ';'O1  ';'K1  ';'M2  ';'S2  '};
lat = -80;
plot_tsp = 0;
dmax = maxbin*bin2m;
startday = spectra.t(1);
endday = spectra.t(end);
mult = 1;
leapfrogdays = 0;
F = 0.0;
dmax_filt = 0;

% Collect input parameter pairs
for i = 1:2:nargin-1
    switch varargin{i}
        case 'compression'
            compression = varargin{i+1};
        case 'leapfrog'
            leapfrog = varargin{i+1};
        case 'leapfrogdays'
            leapfrogdays = varargin{i+1};
        case 'tspout'
            % In this case, a valid structure from tsp is being supplied,
            % so expecting to do only plotting.
            out = varargin{i+1};
            plot_tsp = 1;
            Ninterval = varargin{i+1}.Ninterval;
        case 'interval'
            dh = varargin{i+1};
        case 'plot'
            doplot = varargin{i+1};
        case 'tides'
            dotides = varargin{i+1};
        case 'cons'
            cnsts = varargin{i+1};
        case 'lat'
            lat = varargin{i+1};
        case 'dmax'
            dmax = varargin{i+1};
            maxbin = floor(dmax*m2bin);
        case 'startday'
            startday = varargin{i+1};
        case 'endday'
            endday = varargin{i+1};
        case 'mult'
            mult = varargin{i+1};
        case 'overlap'
            F = varargin{i+1};
            if F < 0
                F = 0;
                fprintf('Overlap < 0: set to zero\n')
            elseif F > 1
                F = 1;
            end
        otherwise
            fprintf('Unrecognised value: %s\n',varargin{i}); beep
            return
    end
end

out.leapfrogdays = leapfrogdays;

if plot_tsp == 0
    out.leapfrog = leapfrog;
    
    % find start and end indices for the time series, using startday and
    % endday
    if startday <= spectra.t(1)
        startindex = 1;
    else
        startindex = find(startday>=spectra.t,1,'last');
    end
    if endday >= spectra.t(end)
        endindex = length(spectra.t);
    else
        endindex = find(endday<=spectra.t,1);
    end
    out.startindex = startindex; out.endindex = endindex;
    indend = ones(endindex-startindex+1,1)*nan;
    if leapfrogdays == 1
        ind = find(spectra.t<=(spectra.t(endindex)-leapfrog),1,'last');
        for k = startindex:ind
            [~, indend(k-startindex+1)] = min(abs(spectra.t - (spectra.t(k) + leapfrog)));
        end
    else
        indend = (startindex+leapfrog):endindex;
    end
    ind = find(~isnan(indend),1,'last');
    indend(ind+1:end) = [];
    
    % Calculate depth interval in number of bins over which cross correlations
    % will be calculated. If less than one bin, set it to one.
    if length(dh) == 1
        db = round(dh * m2bin); % Bin interval
        if db < 1
            db = 1;
            fprintf('Depth interval too small: set to one bin\n')
        end
        Fdb = round(F * db);
        if  Fdb >= db
            Fdb = db - 1;
            fprintf('Overlap too large: set to maximum possible\n')         
        end
        % Calculate actual dh to be used, to the nearest integer number of bins.
        dh = db/m2bin;
%        Ninterval = floor(maxbin/db);
        Ninterval = floor((maxbin-db)/(db - Fdb));
        
        [out.dr, out.dra] = deal(zeros(Ninterval,length(indend)));
        out.y = zeros(Ninterval,1);
        
        % For each depth interval
        for interval = 0:(Ninterval-1)
            intStart = interval * (db-Fdb) + 1;
            % For each time interval
             for j = startindex:(startindex+length(indend)-1)
%                 f = spc(interval*db+1:(interval+1)*db,j);
%                 g = spc(interval*db+1:(interval+1)*db,indend(j-startindex+1));
                f = spc(intStart:intStart + db,j);
                g = spc(intStart:intStart + db,indend(j-startindex+1));
                out.y(interval + 1) = bin2m * (intStart + db/2);
                
                % Calculate zero-lag cross correlation, and extract phase and
                % amplitude
                tmp = sum(conj(f).* g);
                out.dr(interval+1,j-startindex+1) = angle(tmp) * rad2m;
                out.dra(interval+1,j-startindex+1) = abs(tmp/(sqrt(sum(abs(f).^2)).*sqrt(sum(abs(g).^2))));
                if interval == 0
                    out.t(j-startindex+1) = (spectra.t(j) + spectra.t(indend(j-startindex+1)))/2;
                    out.dt(j-startindex+1) = spectra.t(indend(j-startindex+1)) - spectra.t(j);
                end
            end
        end
        
        out.interval = dh;
%        out.y = ((((db-Fdb)/2):(db-Fdb):((Ninterval-1)*(db-Fdb) + (db-Fdb)/2))*bin2m)';
        out.w = out.dr./repmat(out.dt,Ninterval,1);

        if compression == 1
            % Estimate compression rate (rate of change of thickness between
            % adjacent depth intervals) cmpr = compression
            out.cmpr = zeros(Ninterval-1, length(out.t)); % One less than number of intervals
            %out.cmpr_yr = zeros(Ninterval-1, length(out.t)); % One less than number of intervals
            for k = 1:Ninterval-1
                % Difference in vertical velocity between adjacent intervals
                delta_w = out.w(k+1,:) - out.w(k,:);
                % Thickness of the layer between centers of intervals
                delta_y = out.y(k+1) - out.y(k);
                % Compression rate (negative = compression, positive = expansion)
                %out.cmpr(k,:) = delta_w / delta_y; % Units: 1/year
                out.cmpr(k,:) = delta_w; % Units: m/year
            end
            % Total thickness change between adjacent depth layers (displacement difference)
            out.cmpr_total = out.dr(2:end,:) - out.dr(1:end-1,:);  % Units: meters
            out.y_cmpr = 0.5 * (out.y(1:end-1) + out.y(2:end));


            %% Compression rate as function of time
            % Compute cumulative displacement (motion) at each depth level over time
            disp = cumsum(out.w .* repmat(out.dt, size(out.w,1), 1), 2);  % size: [Ninterval x Nt]

            % Preallocate
            cmpr_core = zeros(size(out.w,1) - 1, size(out.w,2) - 1);  % One fewer in both dimensions
            % Compute compression rate over time (between adjacent intervals and time steps)
            for t = 2:size(out.w,2)
                dt = out.t(t) - out.t(t-1);  % In days
                for k = 1:size(out.w,1)-1
                    % Thickness at time t
                    thick_t = out.y(k+1) + disp(k+1,t) - (out.y(k) + disp(k,t));
                    % Thickness at time t-1
                    thick_t1 = out.y(k+1) + disp(k+1,t-1) - (out.y(k) + disp(k,t-1));
                    % Compression rate (change in thickness / time)
                    cmpr_core(k, t-1) = (thick_t - thick_t1) / dt;  % Units: m/day
                end
            end
            out.cmpr_time = [zeros(size(cmpr_core,1), 1), cmpr_core];
        end
    else
        Ninterval = length(dh)-1;dh = dh';
        db = round(dh * m2bin); % Bin interval
        if ~isempty(find(diff(db) <= 0, 1))
            error('Elements must increase monotonically, and must be at least one bin wide: %f m\n',1/m2bin);
        end
        [out.dr, out.dra] = deal(zeros(length(db)-1,length(indend)));
        for binind = 1:Ninterval
            for j = startindex:(startindex+length(indend)-1)
                f = spc(db(binind):db(binind+1),j);
                g = spc(db(binind):db(binind+1),indend(j-startindex+1));
                
                % Calculate zero-lag cross correlation, and extract phase and
                % amplitude
                tmp = sum(conj(f).* g);
                out.dr(binind,j-startindex+1) = angle(tmp) * rad2m;
                out.dra(binind,j-startindex+1) = abs(tmp/(sqrt(sum(abs(f).^2)).*sqrt(sum(abs(g).^2))));
                if binind == 1
                    out.t(j-startindex+1) = (spectra.t(j) + spectra.t(indend(j-startindex+1)))/2;
                    out.dt(j-startindex+1) = spectra.t(indend(j-startindex+1)) - spectra.t(j);
                end
            end
        end
        out.y = (mean([db(1:end-1),db(2:end)],2)/m2bin)';
        out.w = out.dr./repmat(out.dt,Ninterval,1);
        
        if compression == 1
            % Estimate compression rate (rate of change of thickness between
            % adjacent depth intervals) cmpr = compression
            out.cmpr = zeros(Ninterval-1, length(out.t)); % One less than number of intervals
            %out.cmpr_yr = zeros(Ninterval-1, length(out.t)); % One less than number of intervals
            for k = 1:Ninterval-1
                % Difference in vertical velocity between adjacent intervals
                delta_w = out.w(k+1,:) - out.w(k,:);
                % Thickness of the layer between centers of intervals
                delta_y = out.y(k+1) - out.y(k);
                % Compression rate (negative = compression, positive = expansion)
                %out.cmpr(k,:) = delta_w / delta_y; % Units: 1/year
                out.cmpr(k,:) = delta_w .* delta_y / delta_y; % Units: m/year
            end
            % Total thickness change between adjacent depth layers (displacement difference)
            out.cmpr_total = out.dr(2:end,:) - out.dr(1:end-1,:);  % Units: meters
            out.y_cmpr = 0.5 * (out.y(1:end-1) + out.y(2:end));

            %% Compression rate as function of time
            % Compute cumulative displacement (motion) at each depth level over time
            disp = cumsum(out.w .* repmat(out.dt, size(out.w,1), 1), 2);  % size: [Ninterval x Nt]

            % Preallocate
            cmpr_core = zeros(size(out.w,1) - 1, size(out.w,2) - 1);  % One fewer in both dimensions
            % Compute compression rate over time (between adjacent intervals and time steps)
            for t = 2:size(out.w,2)
                dt = out.t(t) - out.t(t-1);  % In days
                for k = 1:size(out.w,1)-1
                    % Thickness at time t
                    thick_t = out.y(k+1) + disp(k+1,t) - (out.y(k) + disp(k,t));
                    % Thickness at time t-1
                    thick_t1 = out.y(k+1) + disp(k+1,t-1) - (out.y(k) + disp(k,t-1));
                    % Compression rate (change in thickness / time)
                    cmpr_core(k, t-1) = (thick_t - thick_t1) / dt;  % Units: m/day
                end
            end
            out.cmpr_time = [zeros(size(cmpr_core,1), 1), cmpr_core];
            
        end

        out.interval = db*bin2m;
    end
    
    out.Ninterval = Ninterval;
    tpr = out.t-mean(out.t);
    slopes = ones(Ninterval,1)*nan;
    for binind = 1:Ninterval
        P = polyfit(tpr(1:end-1),cumsum(out.w(binind,1:end-1).*diff(out.t)),1);
        slopes(binind) = P(1);
    end
    out.slopes = slopes;
    out.indend = indend;
    out.overlap = F;
end

if doplot
    figure('units','centimeters','position',[2,2,20,18]);
    tsaxes = axes('position',[0.1,0.55,0.8,0.4]);
    ampaxes = axes('position',[0.1,0.1,0.8/3,0.45]);
    gradaxes = axes('position',[0.1+0.8/3,0.1,0.8/3,0.45]);
    corraxes = axes('position',[0.1+2*0.8/3,0.1,0.8/3,0.45]);
    
    plot(tsaxes,out.t(1:end-1),cumsum(out.w(:,1:end-1).*repmat(diff(out.t),Ninterval,1),2)*mult + repmat(out.y,1,size(out.dr,2)-1))
    box(tsaxes,'on'); grid(tsaxes,'on')
    datetick(tsaxes,'x','mmm')
    ylabel(tsaxes,'Range (m)')
    set(tsaxes,'xaxislocation','top','ydir','reverse')

    line(ampaxes,20*log10(abs(spectra.spc(1:maxbin,out.startindex))),spectra.range(1:maxbin))
    line(ampaxes,20*log10(abs(spectra.spc(1:maxbin,out.endindex))),spectra.range(1:maxbin),'color','r')
    box(ampaxes,'on'); grid(ampaxes,'on')
    xlabel(ampaxes,'Amplitude (dB)')
    ylabel(ampaxes,'Range (m)')
    set(ampaxes,'ydir','reverse')
    
    plot(gradaxes,out.slopes*365.25,out.y,'+')
    set(gradaxes,'ydir','reverse','yticklabels','')
    xlabel(gradaxes,'Velocity (m a^{-1})')
    box(gradaxes,'on'); grid(gradaxes,'on');
    
    plot(corraxes,mean(out.dra,2),out.y)
    set(corraxes,'ydir','reverse','yaxislocation','right','yticklabel','')
    box(corraxes,'on'); grid(corraxes,'on');
    linkaxes([tsaxes,gradaxes,corraxes,ampaxes],'y')
end
if dotides
    hbar=waitbar(0,'U-Tide analyses...');
    for binind = 1:out.Ninterval
        waitbar(binind/out.Ninterval,hbar);
        tides(binind) = ut_solv(out.t,cumsum(out.dr(binind,:),2),[],lat,cnsts,'RunTimeDisp','nnn','NoTrend');
    end
    delete(hbar);
    out.tides = tides;
    out.lat = lat;
    out.cnsts = cnsts;
    
end
if doplot && isfield(out,'tides')
    figure;
    subplot(1,2,1); hold
    for con = 1:length(out.tides(1).name)
        [tmp, tmp1] = deal(zeros(out.Ninterval,1));
        for binind = 1:out.Ninterval
            tmp(binind) = out.tides(binind).A(con); %* 2*pi*out.tides(binind).aux.frq(con)*24*365.25;
            tmp1(binind) = out.tides(binind).A_ci(con);% * 2*pi*out.tides(binind).aux.frq(con)*24*365.25;
        end
%         plot(tmp,out.y)
%         patch([tmp+tmp1;tmp-tmp1],[out.y;flipud(out.y)],[0.5, 0.5, 0.5])
        errorbar(tmp,out.y,[],[],tmp1,tmp1),
    end
    set(gca,'ydir','reverse')
    legend(out.tides(1).name)
    grid on
    box on
    xlabel('Amplitude (m)')
    ylabel('Depth (m)')
    h = gca;
    
    subplot(1,2,2); hold
    for con = 1:length(out.tides(1).name)
        tmp = zeros(1,out.Ninterval);
        for binind = 1:out.Ninterval
            tmp(binind) = out.tides(binind).g(con);% -90;
            %if tmp(binind)<0, tmp(binind) = tmp(binind) + 360; end
        end
        plot(tmp,out.y,'+')
    end
    set(gca,'ydir','reverse')
    legend(out.tides(1).name)
    grid on
    box on
    xlabel('Phase (degrees)')
    ylabel('Depth (m)')
    linkaxes([h,gca],'y')
end

if compression == 1
  
    %% 2. Mean Compression Rate Over Time
    figure;
    mean_cmpr_time = mean(out.cmpr, 1);  % Average over depth
    std_cmpr_time = std(out.cmpr, 0, 1, 'omitnan');  % Standard deviation over depth
    fill([out.t, fliplr(out.t)], ...
        [mean_cmpr_time + std_cmpr_time, fliplr(mean_cmpr_time - std_cmpr_time)], ...
        [0.8, 0.8, 1], 'EdgeColor', 'none');  % shaded region
    hold on;
    plot(out.t, mean_cmpr_time, 'LineWidth', 1);
    datetick('x', 'mmm-yyyy');
    xlabel('Time');
    ylabel('Mean Vertical velocity change (m/yr)');
    title('Mean ± Std vertical velocity change Over Time');
    grid on;
    
    % Annotate with mean and std
    mu = mean(mean_cmpr_time, 'omitnan');
    sigma = mean(std_cmpr_time, 'omitnan');
    text(0.98, 0.02, ...  % near bottom-right (X,Y in normalized units)
        sprintf('\\mu = %.2e\n\\sigma = %.2e', mu, sigma), ...
        'Units', 'normalized', ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 10, ...
        'BackgroundColor', 'w', ...
        'EdgeColor', 'k', ...
        'Margin', 4);

    %% 3. Mean Compression Rate by Depth Interval
    % Define depth bins: 0 to max depth in 50 m steps
    depth_bins = 0:50:max(out.y_cmpr);
    mean_cmpr_depth = zeros(length(depth_bins)-1, 1);
    std_cmpr_depth = zeros(length(depth_bins)-1, 1);

    for i = 1:length(depth_bins)-1
        % Logical index for rows in compression layer that fall in this bin
        idx = out.y_cmpr >= depth_bins(i) & out.y_cmpr < depth_bins(i+1);
        % Mean over time and selected depths
        mean_cmpr_depth(i) = mean(out.cmpr(idx, :), 'all', 'omitnan');
        std_cmpr_depth(i) = std(out.cmpr(idx, :), 0, 'all', 'omitnan');
    end

    % Midpoints for plotting
    depth_bin_centers = (depth_bins(1:end-1) + depth_bins(2:end)) / 2;

    % Plot
    figure;
    fill([mean_cmpr_depth + std_cmpr_depth; flipud(mean_cmpr_depth - std_cmpr_depth)], ...
        [depth_bin_centers, fliplr(depth_bin_centers)]', ...
        [0.8, 0.8, 1], 'EdgeColor', 'none');
    hold on;
    plot(mean_cmpr_depth, depth_bin_centers, '-o', 'LineWidth', 1);
    set(gca, 'YDir', 'reverse'); % Depth increases downward
    xlabel('Mean Compression Rate (m/year)');
    ylabel('Depth (m)');
    title('Mean ± Std Compression Rate by 50 m Depth Interval');
    grid on;

    mu = mean(mean_cmpr_depth, 'omitnan');
    sigma = mean(std_cmpr_depth, 'omitnan');
    text(0.98, 0.02, ...  % near bottom-right (X,Y in normalized units)
        sprintf('\\mu = %.2e\n\\sigma = %.2e', mu, sigma), ...
        'Units', 'normalized', ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 10, ...
        'BackgroundColor', 'w', ...
        'EdgeColor', 'k', ...
        'Margin', 4);

    %% 4. Mean Total Thickness Change Over Time

    mean_cmpr_total_time = mean(out.cmpr_total, 1, 'omitnan');
    std_cmpr_total_time = std(out.cmpr_total, 0, 1, 'omitnan');

    figure;
    fill([out.t, fliplr(out.t)], ...
        [mean_cmpr_total_time + std_cmpr_total_time, ...
        fliplr(mean_cmpr_total_time - std_cmpr_total_time)], ...
        [0.9 0.9 0.7], 'EdgeColor', 'none');
    hold on;
    plot(out.t, mean_cmpr_total_time, 'k-', 'LineWidth', 1.5);
    xlabel('Time');
    ylabel('Mean Total Thickness Change (m)');
    title('Mean ± Std Total Thickness Change Over Time All Depth');
    grid on;
    datetick('x', 'mmm-yyyy');
    

    mu = mean(mean_cmpr_total_time, 'omitnan');
    sigma = mean(std_cmpr_total_time, 'omitnan');
    text(0.98, 0.02, ...  % near bottom-right (X,Y in normalized units)
        sprintf('\\mu = %.2e\n\\sigma = %.2e', mu, sigma), ...
        'Units', 'normalized', ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 10, ...
        'BackgroundColor', 'w', ...
        'EdgeColor', 'k', ...
        'Margin', 4);

    %% 5. Total Thickness Change by Depth (no fill)

    mean_cmpr_total_depth = mean(out.cmpr_total, 1, 'omitnan');
    std_cmpr_total_depth = std(out.cmpr_total, 0, 1, 'omitnan');

    figure;
    plot(mean(out.cmpr_total, 2, 'omitnan'), out.y_cmpr, '-o', 'LineWidth', 1);
    set(gca, 'YDir', 'reverse'); % Depth increases downward
    xlabel('Mean Total Thickness Change (m)');
    ylabel('Depth (m)');
    title('Total Thickness Change by Depth, All Depth');
    grid on;
    
    mu = mean(mean_cmpr_total_depth, 'omitnan');
    sigma = mean(std_cmpr_total_depth, 'omitnan');
    text(0.98, 0.02, ...  % near bottom-right (X,Y in normalized units)
        sprintf('\\mu = %.2e\n\\sigma = %.2e', mu, sigma), ...
        'Units', 'normalized', ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 10, ...
        'BackgroundColor', 'w', ...
        'EdgeColor', 'k', ...
        'Margin', 4);

    %% Compression of depth intervals as function of time

    mean_cmpr_time = mean(cmpr_core, 1, 'omitnan');
    std_cmpr_time = std(cmpr_core, 0, 1, 'omitnan');
    out.mean_cmpr_time = [0, mean_cmpr_time];
    out.std_cmpr_time  = [0, std_cmpr_time];

    figure;
    %fill([out.t, fliplr(out.t)], ...
        %[mean_cmpr_time + std_cmpr_time, ...
        %fliplr(mean_cmpr_time - std_cmpr_time)], ...
        %[0.9 0.9 0.7], 'EdgeColor', 'none');
    %hold on;
    plot(out.t(2:end), mean_cmpr_time);
    datetick('x', 'mmm-yyyy');
    xlabel('Time'); ylabel('Compression Rate (m/yr)');
    title('Compression Rate Over Time, All Depth');
    grid on;

    mu = mean(mean_cmpr_time, 'omitnan');
    sigma = mean(std_cmpr_time, 'omitnan');
    text(0.98, 0.02, ...  % near bottom-right (X,Y in normalized units)
        sprintf('\\mu = %.2e\n\\sigma = %.2e', mu, sigma), ...
        'Units', 'normalized', ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 10, ...
        'BackgroundColor', 'w', ...
        'EdgeColor', 'k', ...
        'Margin', 4);
    
    if dmax_filt ~= 0
        %% Cut Total Thickness Change by Depth (no fill)
        
        mean_cmpr_total_depth = mean(out.cmpr_total, 1, 'omitnan');
        std_cmpr_total_depth = std(out.cmpr_total, 0, 1, 'omitnan');

        figure;
        plot(mean(out.cmpr_total, 2, 'omitnan'), out.y_cmpr, '-o', 'LineWidth', 1);
        set(gca, 'YDir', 'reverse'); % Depth increases downward
        xlabel('Mean Total Thickness Change (m)');
        ylabel('Depth (m)');
        title('Total Thickness Change by Depth, cut');
        grid on;
    
        mu = mean(mean_cmpr_total_depth, 'omitnan');
        sigma = mean(std_cmpr_total_depth, 'omitnan');
        text(0.98, 0.02, ...  % near bottom-right (X,Y in normalized units)
            sprintf('\\mu = %.2e\n\\sigma = %.2e', mu, sigma), ...
            'Units', 'normalized', ...
            'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'bottom', ...
            'FontSize', 10, ...
            'BackgroundColor', 'w', ...
            'EdgeColor', 'k', ...
            'Margin', 4);

        %% Cut Compression of depth intervals as function of time

        mean_cmpr_time = mean(cmpr_core, 1, 'omitnan');
        std_cmpr_time = std(cmpr_core, 0, 1, 'omitnan');
        out.mean_cmpr_time = [0, mean_cmpr_time];
        out.std_cmpr_time  = [0, std_cmpr_time];

        figure;
        plot(out.t(2:end), mean_cmpr_time);
        datetick('x', 'mmm-yyyy');
        xlabel('Time'); ylabel('Compression Rate (m/yr)');
        title('Compression Rate Over Time, cut');
        grid on;

        mu = mean(mean_cmpr_time, 'omitnan');
        sigma = mean(std_cmpr_time, 'omitnan');
        text(0.98, 0.02, ...  % near bottom-right (X,Y in normalized units)
            sprintf('\\mu = %.2e\n\\sigma = %.2e', mu, sigma), ...
            'Units', 'normalized', ...
            'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'bottom', ...
            'FontSize', 10, ...
            'BackgroundColor', 'w', ...
            'EdgeColor', 'k', ...
            'Margin', 4);
    end
end

