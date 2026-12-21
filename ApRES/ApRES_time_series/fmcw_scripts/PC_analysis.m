% Carries out principal component analysis using spectra structure as an
% input (ie the output from calc_spectra).
%
% Additional parameter pairs:   
%   'pc' (defaults to 1) the number of the PC to be displayed
%   'interval' (defaults to 2 hr) the interpolation time interval to be
%   used (in days)
% 

function PC_analysis(in,varargin)

% Gather input parameters

interval = 1/12;
Npc = 1;
if nargin > 1
    for i = 1:2:nargin-1
        switch(varargin{i})
            case 'pc'
                Npc = varargin{i+1};
            case 'interval'
                interval = varargin{i+1};
            otherwise
                fprintf('Only recognized parameters are "pc" and "interval"\n');
                return
        end
    end
end

a = angle(in.spc(1:in.maxbin,:));
sz = size(a);

% Unwrap along rows (time) dimension
una = unwrap(a,[],2);

% Remove mean
muna = una - repmat(mean(una,2),1,sz(2));

% Interpolate to "interval" intervals
t = in.t(1):interval:in.t(end);
muna = (interp1(in.t,muna',t))';

er = 3.18; % Relative permittivity of ice.
% We use this in the calculation of the depth from the bin number

% Find eigvenvectors of the covariance matrix of mean-removed, unwrapped
% phase.  I'm not an expert on principal component analysis, but this seems
% to work quite well...
[eigvects, eigvals] = eig(muna'*muna/length(muna));

% Because of numerical issues, can get very small negative eigenvalues, so
% replace with nans before plotting the log. The eigenvalues indicate the
% relative contribution of the various eigenvectors to the total variance of
% the signal.
eigvals(eigvals < 0.0) = nan;
eigvals = diag(eigvals);
figure;semilogy(eigvals*100/sum(eigvals(~isnan(eigvals))));
grid;
title('Eigenvalues');
ylabel('Variance accounted for (%)');

% Find first principal component.  This, I believe, is the amplitude of
% the first eigenvector (the eof explaining the maximum variance).  In our
% case, this is what we believe to be signal we are interested in.  I use
% the last eigenvector because the order of the sizes is reversed for a
% reason that I don't quite understand.  Like I say, I'm no expert in
% this stuff...
pc1 = muna * eigvects(:,end-Npc+1);
figure;plot((1:in.maxbin)/in.maxbin*in.dmax,pc1)
title('First principal component');
grid on
xlabel('Depth (m)');
ylabel('Amplitude')

% Plot first eof.  This is what we want - the underlying signal, which then
% needs to be scaled according to the principal component value for
% whichever depth we are interested in.
figure;
plot(t,500 * eigvects(:,end-Npc+1)/4/pi/sqrt(er));
xlabel('Time (hour)');
ylabel('Motion of deepest layer relative to surface (m)');
title('First eof');
datetick('x',4,'keeplimits')
grid

