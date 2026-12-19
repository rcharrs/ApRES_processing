% Returns time series of rms deviations of the chirps from the mean of each
% burst
%
% sumdevs = calc_burst_var(varargin)

function sumdevs = calc_burst_var(varargin)

files = 1;
if nargin > 0
    for i = 1:2:nargin
        switch(varargin{i})
            case 'files'
                files = varargin{i+1};
            otherwise
                fprintf('The only recognized parameter is "files"\n');
                sumdevs = [];
                return
        end
    end
end

FileList = getApRESfilelist('files',files);
BurstList = CreateBurstList(FileList);
NBursts = length(BurstList);
% variance = zeros(NBursts,1);
tim = zeros(NBursts,1);

h = waitbar(0,'Processing bursts ');
vdat = fmcw_load(FileList(BurstList(1,1),:),BurstList(1,2));

sumdevs = zeros(size(vdat.vif,1),NBursts);

for burst = 1:NBursts
    waitbar(burst/NBursts,h);
    vdat = fmcw_load(FileList(BurstList(burst,1),:),BurstList(burst,2));
    meanvif = mean(vdat.vif,1);
    devs = abs(vdat.vif - repmat(meanvif,size(vdat.vif,1),1));
    sumdevs(:,burst) = sum(devs,2);
%    variance(burst) = mean(var(vdat.vif,0,2));
    tim(burst) = vdat.TimeStamp;
end
delete(h);
return
