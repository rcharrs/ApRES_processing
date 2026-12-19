% Tracks a peak during an ApRES time series.  Requires the spectra dataset
% (as given by calc_spectra) as an input.
%
% Optional parameter pairs:
%
%   'minamp, maxamp' (default -90, -10) Limits for amplitude plot (dB)
%
%   'vis' (default 1) 1 means monitor plot during tracking, 0 otherwise
%   (much quicker) 'vid' (default 0) If vis is 1, create video file
%
%   'search' (default 3) +/- search is window (in bins)over which routine
%   searches for a peak, or number of bins before start bin from which to
%   search for the threshold crossing.
%
%   'mu' (<=1, default = 0.01) is a multiplier that
%   determines sensitivity of tracking. A large mu means higher
%   sensitivity, which will be more likely to result in flicker as bins are
%   crossed. An mu of 1 removes the effect of the hysteresis completely, an
%   mu of zeros would mean the bin number would never change, which means
%   the peak could not be tracked past bin boundaries.
%
%   'peak' (default 1) determines whether search for peak or threshold
%
%   'interp' (default 1/24 (1 hour)) determines interpolation interval for
%   calculated vertical velocity
%
%   out = TrackPeak(in,varargin)

function out = TrackPeak(in,varargin)

peak = 1;
MaxAmp = -10;
MinAmp = -90;
vis = 0;
vid = 0;
search = 3;
mu = 0.01;
interpinterval = 1/24;
target = 0;

if nargin > 1
    for parm = 1:2:nargin-1
        switch(varargin{parm})
            case 'minamp'
                MinAmp = varargin{parm+1};
            case 'maxamp'
                MaxAmp = varargin{parm+1};
            case 'search'
                search = varargin{parm+1};
            case 'target'
                target = varargin{parm+1};
            case 'vis'
                vis = varargin{parm+1};
            case 'vid'
                vid = varargin{parm+1};
            case 'mu'
                mu = varargin{parm+1};
            case 'peak'
                peak = varargin{parm+1};
            case 'interp'
                interpinterval = varargin{parm+1};
            otherwise
                fprintf('Recognized parameters: "peak", "minamp", "maxamp", "search", "vid", "mu" and "vis"\n')
                return
        end
    end
end

f0 = in.f0;
f1 = in.f1;
fc = (f0 + f1)/2;
pad = in.pad;
dmax = in.dmax;
tim = in.t;

out.f0 = in.f0;
out.f1 = in.f1;
out.pad = in.pad;
out.dmax = in.dmax;
% Some other constants needed to get the range scale correct.
c = 3e8;
B = f1-f0; % Bandwidth
er = 3.18; % Assumed permittivity of ice.
m2bin = in.m2bin;
bin2m = in.bin2m; % Conversion from bin number (in depth domain) to depth in metres
rad2m = in.rad2m; % Conversion from radians of phase to metres
maxbin = in.maxbin;

out.B = B; out.er = er; out.m2bin = m2bin; out.bin2m = bin2m; out.rad2m = rad2m;

% Create figure to allow us to select peak that we wish to track
fighan = figure;abshan = plot(in.range,20*log10(abs(in.spc(:,1))));
hold

if target == 0
    % Get user input from cursor to select bin nearest peak
    [x,threshold] = ginput(1);
else
    x = target;
end

% Zoom in around selected peak to get a closer look, then user selects
% again (hopefully more precisely).
xlim([x-10,x+10]);

if target == 0
    [xs,threshold] = ginput(1);
else
    xs = target;
end
xs = xs*m2bin;
% Round cursor output to nearest bin
xs = round(xs);

if peak
    % Search for local peak and plot line to mark it
    [tmp,ind] = max(abs(in.spc(xs-search:xs+search,1)));
else
    % Search for threshold and plot line to mark it
    ind = find(20*log10(abs(in.spc(xs-search:end,1)))>threshold,1,'first');
end
linhan = plot([xs-search-1+ind,xs-search-1+ind]*bin2m,ylim,'r');

if target == 0
    % Pause so user can check that they are happy with the peak selection. User
    % must press any key to continue
    disp('Press any key to continue');
    pause
end

% Calculate the (absolute) bin number of the peak
x = xs-search - 1+ind;

% Delete the vertical marker line, and write time and date to the figure
delete(linhan);
txthan = text(xs-140,-15,datestr(tim(1)));

% Make vectors to write phase, amplitude and bin number to during tracking
Phase = ones(size(in.spc,2),1)*nan;
Bin = Phase;
Amp = Phase;

acc = 0.0; % accumulator used in action of hysteresis

% Set up structure to record a movie
F(size(in.spc,2)) = struct('cdata',[],'colormap',[]);

% For each averaged burst...
for i = 1:size(in.spc,2)
    if peak
        % find maximum in amplitude nearest starting bin
        [Amp(i),ind] = max(20*log10(abs(in.spc(x-search:x+search,i))));
    else
        % find first threshold transition from start bin
        ind = find(20*log10(abs(in.spc(x-search:x+search,i)))>threshold,1,'first');
    end
    % Get absolute bin number for the maximum
    xnew = x-search-1+ind;
    
    % Update accumulator
    acc = acc + (xnew-x)*mu;
    
    % If magnitude of accumulator is greater than 1, it's time to switch to
    % the new bin.
    if abs(acc) > 1
        x = xnew;
        acc = 0.0; % Reset accumulator
    end
    
    % Save phase and bin number in their respective vectors
    Phase(i) = angle(in.spc(x,i));
    Bin(i) = x;
    a = polyfit((1:5)',20*log10(abs(in.spc(x-2:x+2,i))),2);
    Amp(i) = a(3) - a(2)*a(2)/4/a(1);
    
    if vis
        % Rewrite marker line, time and date, and burst amplitude
        delete([linhan,abshan]);
        delete([abshan, txthan]);
        abshan = plot(in.range(1:maxbin),20*log10(abs(in.spc(1:maxbin,i))),'linewidth',2);
        set(gca,'ylim',[MinAmp, MaxAmp]);
        xlim([xs-150,xs+40]*bin2m);
        try
            linhan = plot([x-search-1+ind,x-search-1+ind]*bin2m,[MinAmp, MaxAmp],'r');
        catch
            keyboard
        end
        txthan = text((xs-140)*bin2m,-15,datestr(tim(i)));
        
        % Refresh figure
        drawnow
        
        if vid
            % Place figure into the movie structure
            F(i) = getframe(gcf);
        end
    end
end

% Plot time series of tracked bin number, phase and amplitude
figure('units','normalized','position',[0.01,0.01,0.48,0.9]);subplot(3,1,1)
plot(tim,Bin); h = gca;
subplot(3,1,2)
plot(tim,unwrap(Phase)*rad2m);datetick('x',4); h = [h,gca];
ylabel('delta z (m)');

% Process results of tracking

% Calculate rate of change of phase
duPhase = deriv(tim,unwrap(Phase));
dR = diff(unwrap(Phase)) * rad2m ./diff(tim);
dR(abs(diff(dR))>0.3) = nan; dR = interpnan(dR);
Range = cumsum(dR) .* diff(tim');
Range = [Range, Range(end)];

% Despike by interpolating over Bin transitions
duPhase(abs(deriv(Bin))>0) = nan;
usdsPhase = interpnan(tim,duPhase);

% Interpolate onto standard time grid (1/24th of a day, in this case)
it = tim(1):interpinterval:tim(end);
iusdsPhase = interp1(tim,usdsPhase,it);

% Calculate velocity of peak with respect to antenna
w_base = iusdsPhase*rad2m*365.2425;
subplot(3,1,3);plot(it,w_base);datetick('x',4);h = [h,gca];

linkaxes(h,'x');

figure('units','centimeters','position',[2,5,15,8]);
plot(it,w_base);
datetick('x',4);
ylabel('w (m a^{-1})');
dat = datevec(mean(it));
xlabel(['Month in ',num2str(dat(1))])
grid on
box on
%ylim([mean(w_base)-std(w_base)*2,mean(w_base)+std(w_base)*2]);

if vid && vis
    % Write video
    out.myobj = VideoWriter('PIG_S3','MPEG-4');
    open(out.myobj);
    writeVideo(out.myobj,F);
    close(out.myobj);
end

out.Bin = Bin;
out.w = w_base;
out.tim = tim;
out.it = it;
out.Phase = Phase;
out.Amp = Amp;
out.Range = Range;
delete(fighan);
return