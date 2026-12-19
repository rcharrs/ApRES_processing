% Function to return list of .DAT filenames from within the ApRES data file
% structure. Specifically designed for ApRES file structure, which is a
% sequence of sub-directories, each containing a set of .DAT files using
% the standard ApRES naming convention for directory and data file.ie:
%   "DIRyyyy-mm-dd-hhmmss\DATAyyyy-mm-dd-hhmmss.DAT"

% This is the default usage.  The alternative usage would be to include the
% parameter pair {'files', 1} which would enable the user to select a file
% list directly. Including the parameter pair {'folder', <folder name>}
% would start the search from the given folder.

% Modified:
% 15/11/22 Keith. Use cell array for file list
% 17/11/22 Keith. Various debugging

function FileList = getApRESfilelist(varargin)

files = 0;
for i = 1:2:nargin
    switch(varargin{i})
        case 'files'
            files = varargin{i+1};
        case 'folders'
            if varargin{i+1} == 0, files = 1; end
        otherwise
            fprintf('Recognized parameters are ''folders'' and ''files''\n');
            return
    end
end

if files == 0
    folder = uigetdir('','Select start folder, cancel for current dir');
    if ~ischar(folder)
        folder = '.';
        list = dir;
    else
        list = dir(folder);
    end
    FileList = {};
    fileno = 1;
    for entry = 3:length(list)
        if  ~list(entry).isdir
            [~,~,ext] = fileparts(list(entry).name);
            if strncmp(ext,'.DAT',4)
                fprintf('%s\n',list(entry).name)
                FileList{fileno} = [list(entry).folder, '/', list(entry).name];
                fileno = fileno + 1;
            end
        elseif strncmp(list(entry).name,'DIR',3)
            sublist = dir([folder,'/', list(entry).name]);
            for subentry = 1:length(sublist)
                [~,~,ext] = fileparts(sublist(subentry).name);
                if strncmp(ext,'.DAT',4)
                    fprintf('%s\n',list(entry).name)
                    FileList{fileno} = [folder, '/', list(entry).name,'/',sublist(subentry).name];
                    fileno = fileno + 1;
                end
            end
        end
    end
    FileList = FileList';   
else
    [fnams, path] = uigetfile('./*.dat','Enter files to process:','Multiselect','on');
    FileList = {};
    if size(fnams,2) > 1
        fnams = fnams';
        for i = 1:size(fnams,1)
            nam = cell2mat(fnams(i));
            FileList{i} = [path,nam];
        end
        FileList = FileList';
    else
        FileList{1} = [path,fnams];
    end
end
