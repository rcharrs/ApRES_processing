function list = list_bad_bursts(sumdevs,threshold)

ssdevs = sum(sumdevs,1);
list = [];
dssdevs = diff(ssdevs);
ind = find(dssdevs < -threshold);
while ~isempty(ind)
    list = [list, ind];
    ssdevs(ind) = nan;
    ssdevs = interpnan(ssdevs);
    dssdevs = diff(ssdevs);
    ind = find(dssdevs < -threshold);
end
return