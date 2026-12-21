% Function to calculate spectra from each burst in a set of ApRES data
% files. The output is a structure.

% Modified:
% 15/11/22 Keith. Use cell array for file list
% 25/11/22 Keith. Allow averaging of Naverage sequential bursts to reduce output
% file size
%
% Optional parameter pairs are (case insensitive):
%   'pad' (default = 2)
%   'f0' desired start frequency within chirp (default = 200e6 Hz)
%   'f1' desired end frequency within chirp (default = 400e6 Hz)
%   'T_native' actual length of transmitted chirp (default = 1.0 s)
%   'dmax' maximum depth (default = 2000 m)
%   'files' specifies whether to select from file list (default) or folders
%   'trim' specifies number of chirps to trim from the start of each burst
%   'filter' specifies the correction vector for flat phase
%   'fs'
%   'phaseref' apply phase reference (1 default) or (0) not
%   'er' specifies dielectric constant of medium (default = 3.18)
%   'Nsamples' specifies number of samples in each chirp
%   'f0_native' specifies actual start frequency of transmitted chirp
%               (default = 200 MHz)
%   'f1_native' specifies actual end frequency of transmitted chirp
%               (default = 400 MHz)
%   'BL' Default 0. If 1, then load burstlist BL.mat from current folder (if it exists)
%   'IQ' Default 0. If 1, then use IQ processing
%   'Naverage'  Default 1. Number of sequential bursts to average. This
%   assumes the bursts are in time order. They should be, but beware.
%
% out = calc_spectra(varargin)

function out = calc_spectra(varargin)

% Set defaults for optional input parameters
BL = 0;
IQ = 0;
Nsamples = 40000;
T = 1.0;
fs = 40000;
f0_native = 200e6;
f1_native = 400e6;
f0 = f0_native;
f1 = f1_native;
phaseref = 1;
pad = 2; % Pad factor used in the calculation of the spectra
% Maximum depth we are interested in (a bit deeper than the ice thickness)
dmax = 2000;
files = 1;
trim = 0;
firstonly = 0;
filt = [];
er = 3.18; % Assumed permittivity of ice.
Naverage = 1;

for nparms = 1:2:nargin
    switch lower(varargin{nparms})
        case 'naverage'
            Naverage = varargin{nparms+1};
        case 'bl'
            BL = varargin{nparms+1};
        case 'iq'
            IQ = varargin{nparms+1};
        case 'pad'
            pad  = varargin{nparms+1};
        case 'f0'
            f0 = varargin{nparms+1};
        case 'f1'
            f1 = varargin{nparms+1};
        case 't_native'
            T = varargin{nparms+1};
        case 'f0_native'
            f0_native = varargin{nparms+1};
        case 'f1_native'
            f1_native = varargin{nparms+1};
        case 'dmax'
            dmax = varargin{nparms+1};
        case 'nsamples'
            Nsamples = varargin{nparms+1};
        case 'files'
            files = varargin{nparms+1};
        case 'trim'
            trim = varargin{nparms+1};
        case 'firstonly'
            firstonly = varargin{nparms+1};
        case 'filter'
            filt = varargin{nparms+1};
        case 'phaseref'
            phaseref = varargin{nparms+1};
        case 'fs'
            fs = varargin{nparms+1};
        case 'er'
            er = varargin{nparms+1};
        otherwise
            fprintf(['Recognized parameters are: ', '"trim" ',...
                '"files", "pad", "f0", "f1", "fs", "er", ',...
                '"dmax", ','"Nsamples", ','"f0_native", "f1_native" ',...
                '"phaseref"','"filter"','"IQ"','"BL"','"N"','"Naverage"',...
                '\n']);
            out = [];
            return;
    end
end

if IQ==1
    fs = 80000;
    Nsamples = 80000;
end

if BL == 1 && isfile('BL.mat')
    fprintf('Loading saved burstlist....')
    load BL FileList BurstList NBursts
    fprintf('saved burstlist loaded\n')
else
    FileList = getApRESfilelist('files',files);
    BurstList = CreateBurstList(FileList,'firstonly',firstonly);
    NBursts = size(BurstList,1);
    save BL FileList BurstList NBursts
end

% Some other constants needed to get the range scale correct.
fc = (f0 + f1)/2;
c = 3e8;
B = f1-f0; % Bandwidth
T = Nsamples/fs;
m2bin = 2*sqrt(er)*pad*B/(c);
bin2m = 1/m2bin;
rad2m = 1/2/pi * c/2/fc/sqrt(er);
maxbin = round(m2bin * dmax);

% Reserve space for output arrays
spc = ones(maxbin,floor(NBursts/Naverage))*nan;
tim = ones(floor(NBursts/Naverage),1)*nan;
T1 = ones(floor(NBursts/Naverage),1)*nan;
T2 = ones(floor(NBursts/Naverage),1)*nan;

% Set up "waitbar" to indicate progress
h = waitbar(0,'Processing files');

K = (f1_native - f0_native)/T;
B = f1 - f0;
s1 = floor((f0 - f0_native)/K * fs)+1;
s2 = floor((f1 - f0_native)/K * fs);
N = s2 - s1 + 1;
% rang = c /2/pad/B/sqrt(er) * (1:maxbin);
N_av = 0;
meanchirp = zeros(Nsamples,1);
meanT1 = 0;
meanT2 = 0;
meanTimestamp = 0;
for burst = 1:NBursts  % for each burst
    
    % Update the waitbar
    waitbar(burst/NBursts,h, ['Processing files: ',num2str(round(burst*100/NBursts),'%d%%')]);
    % load the burst
    vdat = fmcw_load(FileList{BurstList(burst,1)},BurstList(burst,2));

    %disp(vdat)
    %disp(vdat.vif)
    %disp(numel(vdat.vif))

    if vdat.Code == 0
        if IQ == 0
            if vdat.ChirpsInBurst > 1
                % Initialise the vector used to average the chirps in the burst
                v = zeros(vdat.Endind(1)-vdat.Startind(1)+1,1);
                %v = zeros(Nsamples,1);
                for k = trim+1:vdat.ChirpsInBurst % For each chirp in the burst
                    
                    % Sum the chirps into vector v
                    v = v + vdat.v(vdat.Startind(k):vdat.Endind(k));
                end
                
                % Calculate the mean chirp
                avchirp = double(v/(vdat.ChirpsInBurst-trim));
            else % only one chirp per burst - probably result of Average=1
                avchirp = double(vdat.v(vdat.Startind(1):vdat.Endind(1)));
            end
        else
            Ib=double(vdat.v(1:2:end));
            Qb=double(vdat.v(2:2:end));

            %disp(80000*vdat.ChirpsInBurst)
            %disp(vdat.ChirpsInBurst)
            %disp(numel(Ib))
            %disp(numel(vdat.v))
            %disp(numel(Qb))

            %if numel(Ib) == 80000 * vdat.ChirpsInBurst
            %    Ib = reshape(Ib, 80000, vdat.ChirpsInBurst);
            %else
            %    error('Mismatch in number of elements in Ib');
            %end
            Ib = reshape(Ib,80000,vdat.ChirpsInBurst);
            Qb = reshape(Qb,80000,vdat.ChirpsInBurst);
            I = mean(Ib(:,trim+1:end),2);
            Q = mean(Qb(:,trim+1:end),2);
            
            avchirp = complex(I,Q);
        end
        
        % If length filt > 0 carry out "flat-phase" preprocessing
        if ~isempty(filt)
            try
                avchirp = (avchirp-mean(avchirp))./filt;
            catch
                error('size(filt) must be size(chirp).');
            end
        end
        
        %disp(numel(meanchirp))
        
        meanchirp = meanchirp + avchirp;
        meanT1 = meanT1 + vdat.Temperature_1;
        meanT2 = meanT2 + vdat.Temperature_2;
        meanTimestamp = meanTimestamp + vdat.TimeStamp;
        N_av = N_av + 1;

        if N_av >= Naverage
            meanchirp = meanchirp / Naverage;
            
            % Carry out the fft to convert from the time domain into the depth
            % domain and insert into the spectra array.
            
            meanchirp = meanchirp(s1:s2);
            
            % Weight signal
            meanchirp = meanchirp - mean(meanchirp);
            
            meanchirp = meanchirp.*blackman(N);
            
            % Zero-pad and shift centre of deramped signal to t=0
            vifpad = zeros(1,pad*N);
            vifpad(1:(0.5*N)) = meanchirp((0.5*N) + 1:N);
            vifpad(pad*N - (0.5*N) + 1:pad*N) = meanchirp(1:((0.5*N)));
            meanchirp = vifpad';
            
            Krad=2*pi*K;
            m = 0:round(N/2-0.5)-1;
            m = m/pad;
            phiref=2*pi*fc.*m/B-Krad*m.*m/2/B/B;
            comp=exp(-1i*phiref);
            
            % Take FFT and scale
            fftvif=(sqrt(2*pad)/N)*fft(meanchirp);
            fftvif = fftvif.';
            spec = fftvif(1:round(N/2-0.5));
            if phaseref, spec = spec.*comp; end
            
            % Compensate for window
            tmp = spec/sqrt(mean(blackman(N).*blackman(N)));
            
            spc(:,floor(burst/Naverage)) = tmp(1:maxbin).';
            tim(floor(burst/Naverage)) = meanTimestamp;
            
            if isnan(tim(floor(burst/Naverage)))
                warning('tim is not being updated correctly at burst %d', burst);
            end

            T1(floor(burst/Naverage)) = meanT1;
            T2(floor(burst/Naverage)) = meanT2;
            N_av = 0;
            meanchirp = zeros(Nsamples,1);
            meanT1 = 0;
            meanT2 = 0;
            meanTimestamp = 0;
        end
    else
        %fprintf('Problem reading file: %s Code = %d\n',FileList(BurstList(burst,1),:),vdat.Code);
        fprintf('Problem reading file: %s Code = %d\n',FileList{BurstList(burst,1),:},vdat.Code);
    end
end

% Delete the wait bar
delete(h);

% Truncate each spectrum to the maximum bin number requested (which depends
% on the maximum depth that we're interested in).
spc = spc(1:maxbin,:);

% Place bursts in time order
[tim, ind] = sort(tim);
spc = spc(:,ind);
T1 = T1(ind);
T2 = T2(ind);

rang = (0:size(spc,1)-1)*bin2m;

out.T1 = T1;
out.T2 = T2;
out.spc = spc;
out.range = rang;
out.t = tim;
out.f0 = f0;
out.f1 = f1;
out.pad = pad;
out.dmax = dmax;
out.maxbin = maxbin;
out.m2bin = m2bin;
out.bin2m = bin2m;
out.rad2m = rad2m;
out.Naverage = Naverage;

fclose('all');
