vdat = LoadBurstRMB6('DATA2020-01-23-0305.dat',1);
I = zeros(80000,1); Q = zeros(80000,1);
for i = 1:20
    I = I + vdat.v(1:2:160000)/20;
    Q = Q + vdat.v(2:2:160000)/20;
end
[sI,range] = PerformCFFT(I,'samplerate',80000);
figure;plot(range,20*log10(abs(sI)))
hold;
[sQ,range] = PerformCFFT(Q,'samplerate',80000);
plot(range,20*log10(abs(sQ)))
figure;plot(range,unwrap(angle(sQ))-unwrap(angle(sI)))
