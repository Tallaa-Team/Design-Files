function z = lin_interp2(xb, yb, Z, x, y)
% Bilinear interpolation of Z(xb,yb), end values held outside the range.
nx = numel(xb); ny = numel(yb);
x = min(max(x, xb(1)), xb(nx));
y = min(max(y, yb(1)), yb(ny));
i = 1; while i < nx-1 && x >= xb(i+1), i = i + 1; end
j = 1; while j < ny-1 && y >= yb(j+1), j = j + 1; end
s = (x - xb(i))/(xb(i+1) - xb(i));
r = (y - yb(j))/(yb(j+1) - yb(j));
z = (1-s)*(1-r)*Z(i,j) + s*(1-r)*Z(i+1,j) + (1-s)*r*Z(i,j+1) + s*r*Z(i+1,j+1);
end
