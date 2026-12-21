% Script to investigate iStar basal returns

% Idea is to recover phase for peaks for short-intervals to see whether
% they can indicate how fast the ice near bed is moving wrt the bed, or how
% fast the reflectors are moving wrt the ice surface.

pad = 10; c = 3e8; B = 2e8; er = 3.18; f0 = 3e8;
m2bin = 1/(c/2/pad/B/sqrt(er)); % Bins per metre
rad2m = c/sqrt(er)/f0/2/2/pi;
dMatch = 3;
AmpThreshold = 3e-5;

CoarseInterval = 10;
CoarseIntervalBin = m2bin*CoarseInterval;

[file,path] = uigetfile({'*.dat;*.DAT;*.000;*.mat','Radar files: .dat, .DAT, .000 and .mat'},...
    'Choose first (or both) radar files to calculate strain rate','multiselect','on');
if isa(file,'double') % no files chosen
    return
end
if ischar(file) % then we've only selected one file as second is in a different dir. repeat
    filename1 = [path file];
    [file,path] = uigetfile({'*.dat;*.DAT;*.000;*.mat','Radar files: .dat, .DAT, .000 and .mat'},...
        'Choose second radar file to calculate strain rate');
    if isa(file,'double') % no file chosen
        return
    end
    filename2 = [path file];
else
    filename1 = [path file{1}];
    filename2 = [path file{2}];
end
[path1,name1,ext1] = fileparts(filename1);
[path2,name2,ext2] = fileparts(filename2);
fBurst = 1;
gBurst = 1;

% Load
f = fmcw_load(filename1,fBurst);
g = fmcw_load(filename2,gBurst);

if g.TimeStamp < f.TimeStamp
    tmp = f;
    f = g;
    g = tmp;
    clear tmp;
end
 
[fspec,frange] = PerformCFFT(f.vif(f.Startind(1):f.Endind(1))',pad);
[gspec,grange] = PerformCFFT(g.vif(g.Startind(1):g.Endind(1))',pad);

[a,b] = xcorr(abs(fspec),abs(gspec),'coeff');
figure;plot(b,a);

fighan = figure;plot(frange,20*log10(abs(fspec)));title('Select range:');
xlim([0,2500]);
[x,y] = ginput(2);
close(fighan);
% get range in bins
x = x*m2bin;

% Determine location of peaks in f
absf = abs(fspec);
d2absf = diff(diff(absf)); d1absf = diff(absf);
d2absf(d2absf>0) = nan;
tmp = d1absf(1:end-1).*d1absf(2:end);
tmp(tmp>0) = nan;
tmp2 = tmp.*d2absf;
BasePeakIndf = tmp2(round(x(1))-1:round(x(2))-1);
BasePeakIndf = find(~isnan(BasePeakIndf)) + round(x(1))-1;

% Determine location of peaks in g
absg = abs(gspec);
d2absg= diff(diff(absg)); d1absg = diff(absg);
d2absg(d2absg>0) = nan;
tmp = d1absg(1:end-1).*d1absg(2:end);
tmp(tmp>0) = nan;
tmp2 = tmp.*d2absg;
BasePeakIndg = tmp2(round(x(1))-1:round(x(2))-1);
BasePeakIndg = find(~isnan(BasePeakIndg)) + round(x(1))-1;
HiAmpInd = find(absf>AmpThreshold);

BasePeak = [];
if length(BasePeakIndg)>length(BasePeakIndf)
    for i = 1:length(BasePeakIndf)
        if min(abs(BasePeakIndg - BasePeakIndf(i)))<dMatch &&...
                absf(BasePeakIndf(i)) > AmpThreshold
            BasePeak = [BasePeak, BasePeakIndf(i)];
        end
    end
else
    for i = 1:length(BasePeakIndg)
        if min(abs(BasePeakIndf - BasePeakIndg(i)))<dMatch &&...
                absg(BasePeakIndg(i)) > AmpThreshold
            BasePeak = [BasePeak, BasePeakIndg(i)];
        end
    end
end
dAng = angle(fspec(BasePeak)) - angle(gspec(BasePeak));
%figure;errorbar(frange(BasePeak),dAng*R2M,1e-6./(absf(BasePeak)),'o')
figure;plot(frange(BasePeak),dAng*rad2m,'+')
hold;


