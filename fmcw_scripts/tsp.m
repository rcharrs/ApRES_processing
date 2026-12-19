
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

% Collect input parameter pairs
for i = 1:2:nargin-1
    switch varargin{i}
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
