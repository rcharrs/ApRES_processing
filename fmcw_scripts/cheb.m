function filt=cheb(y,low,high)

order = 5;          % Order of filter
ripple = 0.5;       % Pass band ripple amplitude (dB)
if(low>1e-10) && (high<=1.0) %Case of bandpass
    [b,a] = cheby1(order,ripple,[low min(0.999,high)]);
    filt = filtfilt(b,a,y-mean(y));
elseif (low>1e-10)  % Case of high pass
    [b,a] = cheby1(order,ripple,low,'high');
    filt = filtfilt(b,a,y-mean(y));
else  % Case of low pass
    [b,a] = cheby1(order,ripple,min(0.999,high));
    filt = filtfilt(b,a,y-mean(y))+mean(y);
end