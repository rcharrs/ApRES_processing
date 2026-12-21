% Requires structure from
%  calc_spectra as an input parameter.
% Plots Log amplitude time series
%
% Optional parameter pairs:
%   dmin: lower depth, default is first bin depth
%   dmax: upper depth, default is last bin depth
%
% PlotPhaseSeries(spc)

function varargout = PlotAmp(in, varargin)

if ~exist('in','var')
    fprintf('Error: spc structure (created by calc_spectra)\n       is mandatory first parameter\n')
    return
elseif ~isstruct(in)
    fprintf('Error: spc structure (created by calc_spectra)\n       is mandatory first parameter\n')
    return
end

dmax = in.dmax;
dmin = in.bin2m;

if ~isempty(varargin)
    for k = 1:2:length(varargin)
        switch varargin{k}
            case 'dmax'
                dmax = varargin{k+1};
            case 'dmin'
                dmin = varargin{k+1};
            otherwise
                fprintf('Error: Unknown parameter: %s\n',varargin{k})
                return
        end
    end
end

maxbin = round(dmax * in.m2bin);
minbin = round(dmin * in.m2bin);

disp(maxbin)
disp(minbin)

varargout{1} = figure;
imagesc(in.t,in.range(minbin:maxbin),20*log10(abs(in.spc(minbin:maxbin,:))))
colormap jet
set(gca,'Fontsize',12,'Linewidth',1)
%clim([-100; -40])
grid on
datetick('x','mmm'); ylabel('Depth (m)')
title('Amplitude');
return