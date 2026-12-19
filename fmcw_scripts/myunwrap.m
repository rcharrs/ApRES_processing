function aout = myunwrap(a,tol)

da = diff(a);
ind = find(abs(da)>tol*pi);
da(ind) = da(ind) - sign(da(ind)) * 2 * pi;
aout = [a(1),cumsum(da) + a(1)];
return