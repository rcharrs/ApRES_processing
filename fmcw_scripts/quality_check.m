% Function to calculate spectra from each burst in a set of ApRES data
% files. The output is a structure.
%
% Optional parameter pairs are:
%   'files' specifies whether to select from file list (default) or folders
%   'BL' Default 0. If 1, then load burstlist BL.mat from current folder (if it exists)
%   'highlim'
%   'lowlim'
%
% [clip, tim] = quality_check(varargin)

function [clip, tim] = quality_check(varargin)

% Set defaults for optional input parameters
BL = 0;
files = 1;
lowlim = 0.772;
highlim = 1.726;
for nparms = 1:2:nargin
    switch lower(varargin{nparms})
        case 'bl'
            BL = varargin{nparms+1};
        case 'files'
            files = varargin{nparms+1};
        case 'lowlim'
            lowlim = varargin{nparms+1};
        case 'highlim'
            highlim = varargin{nparms+1};
        otherwise
            fprintf(['Recognized parameters are: ', ...
                '"files (def 1)"','"BL (def 0)"', '"lowlim (def 0.772)"', '"highlim (def 1.726)"','\n']);
            return;
    end
end

if BL == 1 && isfile('BL.mat')
    fprintf('Loading saved burstlist....') 
    load BL FileList BurstList NBursts
    fprintf('saved burstlist loaded\n')
else
    FileList = getApRESfilelist('files',files,'folder','.');
    BurstList = CreateBurstList(FileList,'firstonly',firstonly);
    NBursts = size(BurstList,1);
    save BL FileList BurstList NBursts
end

[clip, tim] = deal(zeros(1,NBursts));

% Set up "waitbar" to indicate progress
h = waitbar(0,'Processing files');

for burst = 1:NBursts  % for each burst
    
    % Update the waitbar
    waitbar(burst/NBursts,h, ['Processing files: ',num2str(round(burst*100/NBursts),'%d%%')]);
    
    % load the burst
    vdat = fmcw_load(FileList(BurstList(burst,1),:),BurstList(burst,2));
 
    if vdat.Code == 0
        if max(mean(vdat.vif)) > highlim || min(mean(vdat.vif)) < lowlim
            clip(burst) = 1;
        end
        tim(burst) = vdat.TimeStamp;

    else
        fprintf('Problem reading file: %s Code = %d\n',FileList(BurstList(burst,1),:),vdat.Code);
        clip(burst) = 2;
    end
end

% Delete the wait bar
delete(h);


% Place bursts in time order
[tim, ind] = sort(tim);
clip = clip(ind);
fclose('all');
