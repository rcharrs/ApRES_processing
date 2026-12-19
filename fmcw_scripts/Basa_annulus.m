H = 500; % Thickness of ice
z = 0:1:200; % Range starting at first return (H)
c = 3e8; % Speed of light in vacuo
B = 2e8; % Bandwidth
er = 3.18; % Permittivity if ice


% Calculate width of annulus on base
dx = c/2/B./sqrt(er) * 4*(z + H)./sqrt(z.^2 + 2*z*H);

% Calculate total area illuminated by radar
x = sqrt(z.^2 + 2*z*H);
A = pi*(2*x.*dx + dx.^2);

figure
subplot(3,1,1)
plot(z,x)
ylabel('Annulus radius (m)')
subplot(3,1,2)
plot(z,dx)
ylabel('Annulus width (m)')
subplot(3,1,3)
plot(z,A)
ylabel('Area (m^2)')
xlabel('Range beyond nadir (m)')
grid on
