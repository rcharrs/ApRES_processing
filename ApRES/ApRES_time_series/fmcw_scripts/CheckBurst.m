Filelist = getApRESfilelist('files',1,'folder','.');

datlen = zeros(size(Filelist,1),5);
for i = 1:size(Filelist,1)
    fid = fopen(Filelist(i,:),'r');
    [A, count] = fread(fid,inf,'*char');
    fclose(fid);
    k = strfind(A','*** Burst Header ***');
    k1 = strfind(A','*** End Header ***');
    datlen(i,1:length(k)-1) = k1(1:end-1) + 20 - k(2:end) - 2;
    datlen(i,length(k)) = length(A) - k1(end) - 19;
end

