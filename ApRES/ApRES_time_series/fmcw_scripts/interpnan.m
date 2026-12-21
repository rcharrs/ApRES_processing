function dat = interpnan(varargin)

if length(varargin)==1
    y = varargin{1};
    x = 1:length(y);
else
    y = varargin{2};
    x = varargin{1};
end

NonNanInd = find(~isnan(y));
if ~isempty(NonNanInd)
    if NonNanInd(1) ~= 1
        y(1:NonNanInd(1)-1) = y(NonNanInd(1));
    end

    if NonNanInd(end) ~= length(y)
        y(NonNanInd(end)+1:end) = y(NonNanInd(end));
    end

    xi = x;
    nanind = find(isnan(y));
    y(nanind) = [];
    x(nanind) = [];

    dat = interp1(x,y,xi);
else
    dat = zeros(size(y));
end
return