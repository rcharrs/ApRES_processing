% Function to process ApRES time series data by simply applying Craig's
% standard fmcw_melt code with a pre-settable offset and leapfrog.
%
% Important to remember to place appropriately modified copy of
% fmcw_process_config_vsr.m in the Matlab working directory to ensure the
% correct operation of fmcw_melt.
%
% Leapfrog is the gap between bursts, measured in bursts (not time).
% Offset is the number of bursts between the starts of each consecutive
% interval. So, an Offset of 1 gives maximum overlap.
%
% Including the optional parameter pair {"files", 1} (default is 0) allows
% user to select files directly.  Otherwise, the function will look in the
% selected directory for sub-directories, from which it will construct a
% filelist.
%
%   out = StrainWithMelt(Offset, LeapFrog, varargin)

function out = StrainWithMelt(Offset, LeapFrog, varargin)
files = 0;
folder = '..\';
if nargin > 2
    for i = 1:2:nargin-2
        switch(varargin{i})
            case 'files'
                files = varargin{i+1};
            case 'folder'
                folder = varargin{i+1};
            otherwise
                fprintf('Only recognized parameters are ''files'' and ''folder''\n')
                return
        end
    end
end

FileList = getApRESfilelist('files',files,'folder',folder);

% The list of data files is held in FileList

NFiles = size(FileList,1);

datetime = zeros(NFiles,6);
for FileNo = 1:NFiles
    datetime(FileNo,1:5) = sscanf(FileList(FileNo,end-18:end-4),'%4d-%2d-%2d-%2d%2d');
end
dattim = datenum(datetime);
[~,ind] = sort(dattim);
FileList = FileList(ind,:);

% Find number of bursts in each file

BurstIndex = CreateBurstList(FileList);
Nbursts = length(BurstIndex);

h = waitbar(0,'Processing burst pairs: ');

out = struct('cfg',fmcw_process_config_vsr,'vsr',[], 'vsre', [], 't1', [], 't2', [], 'melt', [], 'melte', [], 'M', []);

% Run through the files.
for Burst = 1:Offset:Nbursts - LeapFrog
    waitbar(Burst/(Nbursts - LeapFrog),h,['Processing burst pairs: ',...
        num2str(floor(Burst/Offset)+1) ' of ' num2str(floor((Nbursts - LeapFrog)/Offset)+1)]);
    VSRdat = fmcw_melt_SelBurst(FileList(BurstIndex(Burst,1),:),...
        FileList(BurstIndex(Burst+LeapFrog,1),:),...
        BurstIndex(Burst,2),BurstIndex(Burst+LeapFrog,2));
    if VSRdat.code == 0
        out.vsr = [out.vsr, VSRdat.vsr];
        out.vsre = [out.vsre,VSRdat.vsre];
        %    n = [n, VSRdat.AB.n];
        out.t1 = [out.t1, VSRdat.t1];
        out.t2 = [out.t2, VSRdat.t2];
        out.melt = [out.melt, VSRdat.meltRate];
        out.melte = [out.melte, VSRdat.meltRateError];
        out.M = [out.M;VSRdat.fit.M'];
    end
end
out.t = (out.t1+out.t2)/2;
out.Leapfrog = LeapFrog;
out.Offset = Offset;
delete(h)
