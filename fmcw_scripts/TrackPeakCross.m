% Tracks a peak during an ApRES time series.  Requires the spectra dataset
% (as given by calc_spectra) as an input.
%
% Optional parameter pairs:
%
%   'mu' (<=1, default = 0.9) is a multiplier that
%   determines sensitivity of tracking. A large mu means higher
%   sensitivity, which will be more likely to result in flicker as bins are
%   crossed. A mu of zero would mean the bin number would never change.
%
%   'plot' (0 or 1, default = 1) Set to 0 to suppress a plot of the output
%
%   'limits' (pair indicating depth limits for correlation window at the
%   start of the time series.
%
%   'leapfrogdays' (0 for interpret leapfrog in terms of bursts, '1' for
%   interpret as number of days for the leapfrog)
%
%   'startday' (datenum for the start time for processing. Default is the
%   start of the record)
%
%   'endday' (datenum for the end time for processing. Default is the
%   end of the record)
%
%   'slave' 0 means no slave interval (default);
%           [] means select slave interval from plot;
%           Two-element vector giving shallow and deep depths of slave
%           interval
%
% Output is a structure with a variety of bits and pieces.
%
%   out = TrackPeakCross(in,varargin)

% Keith Nicholls, BAS.

% 10th Jan 2023 - corrected bug in bin switching (kwn)
% 11th Jan 2023 - change default mu to 0.9

function out = TrackPeakCross(in,varargin)

mu = .9;
limits = [];
doplot = 1;
leap = 1;
leapfrogdays = 0;
f0 = in.f0;
f1 = in.f1;
startind = 1;
endind = length(in.t);
slave = 0;

if nargin > 1
    for parm = 1:2:nargin-1
        switch(lower(varargin{parm}))
            case 'mu'
                mu = varargin{parm+1};
            case 'slave'
                slave = varargin{parm+1};
            case 'limits'
                limits = varargin{parm+1};
            case 'plot'
                doplot = varargin{parm+1};
            case 'leapfrog'
                leap = varargin{parm+1};
            case 'leapfrogdays'
                leapfrogdays = varargin{parm+1};
            case 'startday'
                startind = find(in.t >= varargin{parm+1},1);
            case 'endday'
                endind = find(in.t <= varargin{parm+1},1,'last');
            otherwise
                fprintf('Recognized parameters: ''mu'',''limits'',''plot'',''leapfrog'',\n''leapfrogdays'',''startday'',''endday'',''slave''\n')
                return
        end
    end
end

tim = in.t(startind:endind);
spc = in.spc(:,startind:endind);

out.f0 = in.f0;
out.f1 = in.f1;
out.pad = in.pad;
out.dmax = in.dmax;
out.leapfrogdays = leapfrogdays;
out.leapfrog = leap;

% Some other constants needed to get the range scale correct.
c = 3e8;
B = f1-f0; % Bandwidth
er = 3.18; % Assumed permittivity of ice.
m2bin = in.m2bin;
bin2m = in.bin2m; % Conversion from bin number (in depth domain) to depth in metres
rad2m = in.rad2m; % Conversion from radians of phase to metres
range = in.range;

if doplot, ampFig = PlotAmp(in); end

clear in
N = size(spc,2); % Number of samples in time sequence
out.B = B; out.er = er; out.m2bin = m2bin; out.bin2m = bin2m; out.rad2m = rad2m;
out.mu = mu;

if isempty(limits)
    button = 3;
    while button == 3
        % Create figure to allow us to select section to correlate
        fighan = figure; abshan = plot(range,20*log10(abs(spc(:,1))));
        hold
        % Get user input from cursor to select depth range
        [x,~] = ginput(1);
        
        % Zoom in to allow user to select range
        xlim([x-20,x+20]);
        
        % Get upper limit
        [xs(1),~] = ginput(1);
        limits(1) = xs(1);
        xs(1) = round(xs(1)*m2bin);
        linhan = plot([xs(1),xs(1)]*bin2m,ylim,'r');
        
        % Get deeper limit
        [xs(2),~] = ginput(1);
        limits(2) = xs(2);
        xs(2) = round(xs(2)*m2bin);
        linhan = [linhan, plot([xs(2),xs(2)]*bin2m,ylim,'r')];
        xs = sort(xs);
        
        % Pause so user can check that they are happy with the range selection. User
        % must click left to continue, or click right to try again
        disp('Left click to continue, right click to try again');
        [~,~,button] = ginput(1);
        if button == 3
            delete([linhan, fighan]);
        end
    end  
else
    xs = round(limits * m2bin);
end
out.limits = limits;
out.startbins = xs;

% Now get slave limits, if a slave interval is defined
if isempty(slave)
    button = 3;
    while button == 3
        % Create figure to allow us to select section to correlate
        fighan = figure; abshan = plot(range,20*log10(abs(spc(:,1))));
        hold
        % Zoom in to allow user to select range. Use a zoom from 100 m
        % above limit to shallow edge of limit
        xlim([limits(1)-100,limits(1)+10]);
        
        % Get upper slave interval
        [xs_slave(1),~] = ginput(1);
        slave(1) = xs_slave(1);
        xs_slave(1) = round(xs_slave(1)*m2bin);
        linhan = plot([xs_slave(1),xs_slave(1)]*bin2m,ylim,'r');
        
        % Get deeper slave interval
        [xs_slave(2),~] = ginput(1);
        slave(2) = xs_slave(2);
        xs_slave(2) = round(xs_slave(2)*m2bin);
        linhan = [linhan, plot([xs_slave(2),xs_slave(2)]*bin2m,ylim,'r')];
        xs_slave = sort(xs_slave);
        
        % Pause so user can check that they are happy with the range selection. User
        % must click left to continue, or click right to try again
        disp('Left click to continue, right click to try again');
        [~,~,button] = ginput(1);
        if button == 3
            delete([linhan, fighan]);
        end
    end  
else
    if slave, xs_slave = round(slave * m2bin); end
end
if slave
    out.slave = slave;
    out.slave_startbins = xs_slave;
end


% indend is the index of the end of the time window
indend = ones(N,1)*nan;
if leapfrogdays == 1
    ind = find(tim<=(tim(end)-leap),1,'last');
    for k = 1:ind
        [~, indend(k)] = min(abs(tim - (tim(k) + leap)));
    end  
else
    indend = (leap+1):length(tim);
end
ind = find(~isnan(indend),1,'last');
indend(ind+1:end) = [];

% Make vectors to write results during tracking
[dr,dra,bin,t,dt,amp] = deal(ones(N,1)*nan);
if slave,[dr_slave,dra_slave,bin_slave] = deal(ones(N,1)*nan);end

acc = 0.0; % accumulator used in action of hysteresis
drift = 0.0;

% For each averaged burst...
for ii = 1:(length(indend)-1)
    f = spc(xs(1):xs(2),ii);
    g = spc(xs(1):xs(2),indend(ii));
    amp(ii) = 20*log10(mean([abs(f); abs(g)]));
    tmp = sum(conj(f).* g);
    dr(ii) = angle(tmp) * rad2m;
    dra(ii) = abs(tmp./(sqrt(sum(abs(f).^2)).*sqrt(sum(abs(g).^2))));
    if slave
        f_slave = spc(xs_slave(1):xs_slave(2),ii);
        g_slave = spc(xs_slave(1):xs_slave(2),indend(ii));
        tmp = sum(conj(f_slave).* g_slave);
        dr_slave(ii) = angle(tmp) * rad2m;
        dra_slave(ii) = abs(tmp./(sqrt(sum(abs(f_slave).^2)).*sqrt(sum(abs(g_slave).^2))));
    end
    t(ii) = (tim(ii) + tim(indend(ii)))/2;
    dt(ii) = tim(indend(ii)) - tim(ii);
    
    drift = drift + dr(ii)/(indend(ii)-ii);
    acc = acc + fix(drift * m2bin) * mu;
    
    % If magnitude of accumulator is greater than 1, it's time to switch to
    % the new bin.
    if abs(acc) > 1
        xs = xs + fix(drift * m2bin);
        if slave, xs_slave = xs_slave + fix(drift * m2bin); end
        acc = 0.0; % Reset accumulator
        drift = 0.0;
    end
    
    % Save bin number
    bin(ii) = mean(xs);
    if slave, bin_slave(ii) = mean(xs_slave);end
    t(ii) = mean([tim(ii),tim(indend(ii))]);
    
end

w = dr./dt;
if slave, w_slave = dr_slave./dt; end
if doplot
    h = 0.02;
    H = 0.05;
    Y = (1-4*h-H)/4;
    figure('units','normalized','position',[0.27,0.1,0.46,0.8],...
        'name',sprintf('master: lf=%1.2f lims=%1.2f - %1.2f',leap,limits(1),limits(2)))
    subplot('position',[0.1,H+3*(Y+h),0.85,Y])
    plot(t,bin)
    han = gca;
    ylabel('Bin number')
    grid on
    datetick('x',4)
    set(gca,'xticklabel','')
    yyaxis right
    plot(t,bin*bin2m)
    han = [han,gca];
    
    subplot('position',[0.1,H+2*(Y+h),0.85,Y])
    vertMotion = cumsum(w(1:end-1).*diff(t));
    plot(t(1:end-1),vertMotion)
    ylabel('Vertical motion (m)')
    grid on
    datetick('x',4)
    set(gca,'xticklabel','')
    han = [han,gca];
    
    subplot('position',[0.1,H+1*(Y+h),0.85,Y])
    plot(t,log10(1-dra))
    ylabel('log10(1-xcorr)')
    grid on
    datetick('x',4)
    set(gca,'xticklabel','')
    han = [han,gca];
    
    subplot('position',[0.1,H,0.85,Y])
    plot(t,w*365.25)
    ylabel('w (m a^{-1})')
    datetick('x',4)
    han = [han,gca];
    xlabel('Month')
    grid on
    linkaxes(han,'x');
    figure(ampFig)
    line(t,bin*bin2m + diff(limits)/2,'color',[0,0,0]);
    line(t,bin*bin2m,'color',[0,0,0]);
    line(t(1:end-1),vertMotion + bin(1)*bin2m,'color',[0,0,0]);
    line(t,bin*bin2m - diff(limits)/2,'color',[0,0,0]);
end

if doplot && slave(1)
    h = 0.02;
    H = 0.05;
    Y = (1-4*h-H)/4;
    figure('units','normalized','position',[0.27,0.1,0.46,0.8],...
        'name',sprintf('slave: lf=%1.2f lims=%1.2f - %1.2f',leap,slave(1),slave(2)))
    subplot('position',[0.1,H+3*(Y+h),0.85,Y])
    plot(t,bin_slave)
    han = gca;
    ylabel('Bin number')
    grid on
    datetick('x',4)
    set(gca,'xticklabel','')
    yyaxis right
    plot(t,bin_slave*bin2m)
    han = [han,gca];
    
    subplot('position',[0.1,H+2*(Y+h),0.85,Y])
    plot(t(1:end-1),cumsum(w_slave(1:end-1).*diff(t)))
    ylabel('Vertical motion (m)')
    grid on
    datetick('x',4)
    set(gca,'xticklabel','')
    han = [han,gca];
    
    subplot('position',[0.1,H+1*(Y+h),0.85,Y])
    plot(t,log10(1-dra_slave))
    ylabel('log10(1-xcorr)')
    grid on
    datetick('x',4)
    set(gca,'xticklabel','')
    han = [han,gca];
    
    subplot('position',[0.1,H,0.85,Y])
    plot(t,w_slave*365.25)
    ylabel('w (m a^{-1})')
    datetick('x',4)
    han = [han,gca];
    xlabel('Month')
    grid on
    linkaxes(han,'x');
    figure(ampFig)
    line(t,bin_slave*bin2m + diff(slave)/2,'color',[1,1,1],'linewidth',2);
    line(t,bin_slave*bin2m - diff(slave)/2,'color',[1,1,1],'linewidth',2);
end

if slave
    out.bin_slave = bin_slave(~isnan(dt));
    out.dr_slave = dr_slave(~isnan(dt));
    out.dra_slave = dra_slave(~isnan(dt));
    out.w_slave = w_slave(~isnan(dt)) * 365.25;
end
out.bin = bin(~isnan(dt));
out.t = t(~isnan(dt));
out.dr = dr(~isnan(dt));
out.dra = dra(~isnan(dt));
out.w = w(~isnan(dt)) * 365.25;
out.dt = dt(~isnan(dt));
out.indend = indend(~isnan(dt));
out.amp = amp(~isnan(dt));

return