%% R05
tpk = tpk05;
t = tpk.tim;
uphase = unwrap(tpk.Phase);
z = uphase*tpk.rad2m;
z([6,208,209,219,220]) = [];
t([6,208,209,219,220]) = [];
figure;plot(t,z);title('Relative range to base (m)');
hold on

tpr = t-mean(t);
A = polyfit(tpr,z,2);
fit2 = A(3) + tpr*A(2) + tpr.*tpr*A(1);
plot(t, fit2);
detz = z - fit2;
udetz = detz; udetz(detz>0.01|detz<-0.01) = nan; 
figure;plot(t, udetz)

w = diff(z)./diff(t)*365.25;
w(w>10|w<-10) = nan;
coef = ut_solv(t(1:end-1),w,[],-79,'auto');
[fit,~] = ut_reconstr(t(1:end-1),coef);

untid = w - fit;

%% R03

tpk = tpk03;
t = tpk.tim;
uphase = unwrap(tpk.Phase);
z = uphase*tpk.rad2m;
%z([6,208,209,219,220]) = [];
%t([6,208,209,219,220]) = [];
figure;plot(t,z);title('Relative range to base (m)');
hold on

w = diff(z)./diff(t)*365.25;
w(w>10|w<-10) = nan;
coef = ut_solv(t(1:end-1),w,[],-79,'auto');
[fit,~] = ut_reconstr(t(1:end-1),coef);

untid = w - fit;

it = t(1):1/12:t(end-1);
ifit = interp1(t(1:end-1),fit,it);
iw = interp1(t(1:end-1),w,it);

%% FSE1

tpk = tpkFSE1;
t = tpk.tim;
uphase = unwrap(tpk.Phase);
z = uphase*tpk.rad2m;

w = diff(z)./diff(t)*365.25;
w(w>10|w<-10) = nan;

load ut_constants
coef = ut_solv(t(1:end-1),w,[],-79,num2cell(const.name(8:end,:),2),'notrend');
[fit,~] = ut_reconstr(t(1:end-1),coef);

untid = w - detrend(fit);

it = t(1):1/12:t(end-1);
ifit = interp1(t(1:end-1),fit,it);
iw = interp1(t(1:end-1),interpnan(t(1:end-1),w),it);
iuntid = interp1(t(1:end-1),interpnan(t(1:end-1),untid),it);

figure;plot(it,iuntid,t(1:end-1),untid,it,medfilt1(iuntid,3))

h = gca;
figure;plot(it,detrend(cheb(medfilt1(iuntid,3),0,1/12),'constant') - 0.017)
% (0.017 m/yr is the result given by fmcw_melt for the mean meltrate)
linkaxes([h,gca],'x');
grid on

