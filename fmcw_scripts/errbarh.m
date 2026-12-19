function errbarh(ax,x,y,err)

if size(x,1) > size(x,2), x = x'; end
if size(y,1) > size(y,2), y = y'; end
if size(err,1) > size(err,2), err = err'; end

Y = repmat(y(1,:),3,1); Y = Y(:);
X = [ones(1,size(x,2)) * nan; x + err; x - err]; X = X(:);

plot(ax,x,y,'+');
hold
plot(ax,X,Y,'r');