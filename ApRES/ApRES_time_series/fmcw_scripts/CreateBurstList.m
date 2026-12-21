% Returns two-column list of bursts present in the files whose names are
% included in the filelist input parameter. The first column is the index
% of the file in the filelist, the second column is the burst number within
% the file.
%
% Setting an optional parameter 'firstonly' as 1 causes only first burst of each file
% to be used.
%
% The filelist must be a character array
% BurstIndex = CreateBurstList(FileList [,'firstonly', {1/0}])

% Modified:
% 15/11/22 Keith. Use cell array for file list

function BurstIndex = CreateBurstList(FileList, varargin)

firstonly = 0;
if nargin>1
    for i = 1:2:nargin-1
        switch varargin{i}
            case 'firstonly'
                firstonly = varargin{i+1};
        end
    end
end

NFiles = size(FileList,1);
h=waitbar(0,'Gathering burst numbers... ');

BurstIndex = [];
for FileNo = 1:NFiles
    fprintf('%s\n',FileList{FileNo})
    waitbar(FileNo/NFiles,h);
    if firstonly
        BurstIndex = [BurstIndex;[FileNo,1]];
    else
        vdat = fmcw_load(FileList{FileNo},1000);
        
        % If Code is -4, vdat.Burst will be number of last burst in file
        if vdat.Code == -4
            
            % If all well (Burst exists as a field)
            if isfield(vdat, 'Burst')
                
                % Read last burst
                vdat = fmcw_load(FileList{FileNo},vdat.Burst);
                
                % ...and make sure it's clean
                if vdat.Code == 0
                    BurstIndex = [BurstIndex;[ones(vdat.Burst,1)*FileNo,(1:vdat.Burst)']];
                
                    % If not clean, then the one before it (Burst-1) is
                    % probably clean. So, as long as there are more than
                    % one bursts in the file, use Burst-1 as the last in
                    % the file,
                elseif vdat.Burst >= 2
                    BurstIndex = [BurstIndex;[ones(vdat.Burst-1,1)*FileNo,(1:vdat.Burst-1)']];
                    fprintf('Problem reading last burst in %s\n',FileList(FileNo,:));
                end
            end
        else
            fprintf('Problem reading data from %s\n',FileList{FileNo});
        end
    end
end
delete(h);
fprintf('\n');
