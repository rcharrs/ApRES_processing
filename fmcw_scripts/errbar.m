function errbar(x,y,err)

if size(x,1) > size(x,2), x = x'; end
if size(y,1) > size(y,2), y = y'; end
if size(err,1) > size(err,2), err = err'; end

X = repmat(x(1,:),3,1); X = X(:);
Y = [ones(1,size(y,2)) * nan; y + err; y - err]; Y = Y(:);

plot(x,y,'+');
hold
plot(X,Y,'r');