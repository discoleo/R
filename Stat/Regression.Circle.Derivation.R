

### Derivation of the Regression equations


#######################

### Circular Regression

### Check: Data
n = 30;
r = 10;
x0 = 5; y0 = 2;
# Random data:
phi = (2*pi)*runif(n);
dri =  runif(n, -1,1) / 10 * r;
x = x0 + (r+dri) * sin(phi);
y = y0 + (r+dri) * cos(phi);

### Derivation:

#
xm = mean(x); ym = mean(y);
dx = x - xm; dy = y - ym;

# Eq 1:
sum((x-x0)^2 + (y-y0)^2 - r^2) # = 0
r^2 - sum((x-x0)^2 + (y-y0)^2) / n # = 0

# Eq 2 & 3:
sum(((x-x0)^2 + (y-y0)^2 - r^2) * (x-x0)) # = 0
sum(((x-x0)^2 + (y-y0)^2 - r^2) * (y-y0)) # = 0

# Substituting Eq 1 in Eqs 2&3:
sum(((x-x0)^2 + (y-y0)^2 - r^2) * x) # = 0
sum(((x-x0)^2 + (y-y0)^2 - r^2) * y) # = 0
# =>
sum((x-x0)^2*x + (y-y0)^2*x - xm*(x-x0)^2 - xm*(y-y0)^2) # = 0
sum((x-x0)^2*y + (y-y0)^2*y - ym*(x-x0)^2 - ym*(y-y0)^2) # = 0

# =>
sum(x^2*(x-xm) - 2*x*(x-xm)*x0 + (x-xm)*x0^2 + (x-xm)*y^2 - 2*(x-xm)*y*y0 + (x-xm)*y0^2) # = 0
sum(x^2*(y-ym) - 2*x*(y-ym)*x0 + (y-ym)*x0^2 + (y-ym)*y^2 - 2*(y-ym)*y*y0 + (y-ym)*y0^2) # = 0

# =>
sum(x^2*dx + dx*y^2 - 2*x*dx*x0 - 2*dx*y*y0) # = 0
sum(x^2*dy + dy*y^2 - 2*x*dy*x0 - 2*dy*y*y0) # = 0
# =>
sum(x^2*dx + dx*y^2 - 2*x*dx*x0) * sum(dy*y) - sum(x^2*dy + dy*y^2 - 2*x*dy*x0) * sum(dx*y) # = 0
#
divx = 2*(sum(x*dx) * sum(dy*y) - sum(x*dy) * sum(dx*y));
(sum(x^2*dx + dx*y^2) * sum(dy*y) - sum(x^2*dy + dy*y^2) * sum(dx*y)) / divx;
(sum((x^2 + y^2)*dx) * sum(dy*y) - sum((x^2 + y^2)*dy) * sum(dx*y)) / divx;
x0;
#
divy = 2*(sum(dx*y)* sum(dy*x) - sum(dy*y) * sum(dx*x));
(sum(x^2*dx + dx*y^2) * sum(dy*x) - sum(x^2*dy + dy*y^2) * sum(dx*x)) / divy;
y0;

# Check/Plot:
xx = (sum(x^2*dx + dx*y^2) * sum(dy*y) - sum(x^2*dy + dy*y^2) * sum(dx*y)) / divx;
yy = (sum(x^2*dx + dx*y^2) * sum(dy*x) - sum(x^2*dy + dy*y^2) * sum(dx*x)) / divy;
plot(x, y, xlim = range(x) + c(-1,1), ylim=range(y) + c(-1,1) )
points(r*sin(phi) + xx, r*cos(phi) +y0, col = "red")


### Line through Center
# yc = a*xc + b;
b = yc - xc*a;
b = 0; # when centered on (0,0);
sum((y-yc - a*(x - xc))^2) / (a^2 + 1);
# Minimize
sum((y-yc - a*(x - xc))*(x - xc)) * (a^2 + 1) + a*sum((y-yc - a*(x - xc))^2); # = 0
(a^2 + 1)*sum((x - xc)*(y-yc)) - a*(a^2 + 1)*sum((x - xc)^2) +
	+ a^3*sum((x - xc)^2) + a*sum((y-yc)^2) - 2*a^2*sum((x - xc)*(y-yc));
a^2*sum((x - xc)*(y-yc)) - a*sum((y-yc)^2 - (x - xc)^2) - sum((x - xc)*(y-yc));
#
delta = sum((y-yc)^2 - (x - xc)^2)^2 + 4*sum((x - xc)*(y-yc))^2;
a = (sum((y-yc)^2 - (x - xc)^2) + c(-1,1) * sqrt(delta)) / (2*sum((x - xc)*(y-yc)));

# TODO: more checking;


### Line with given Slope
# e.g. Line orthogonal to the mean Vector (mV);
# a = - mVx / mVy;
# Check
n = 10; a = 1; b = 0.1; xc = yc = 0; nn = 2*n;
x = seq(n) - 1; y = seq(n) + 1 + runif(n, -1/2, 1/2);
x = c(x, seq(n) + 1); y = c(y, seq(n) - 1) + runif(n, -1/2, 1/2);
#
sum((y-yc - a*(x - xc) - b)^2) / (a^2 + 1);
# Minimize:
b = sum(y-yc - a*(x - xc)) / nn;


#####################
#####################

### Spherical Regression

### Check: Data
n = 20;
r = 10;
x0 = 5; y0 = 2; z0 = 1;
# Random data:
phi = (2*pi)*runif(n);
dri =  runif(n, -1,1) / 10 * r;
dz  = seq(0, r, length.out = 5) * 0.8;
# dz  = seq(-r, r, length.out = 5) * 0.8;
x = numeric(0); y = numeric(0);
z = rep(z0 + dz, each = n);
for(zi in dz) {
	dphi = pi * runif(1);
	rz = sqrt(r^2 - zi^2);
	x = c(x, x0 + (rz+dri) * sin(phi + dphi));
	y = c(y, y0 + (rz+dri) * cos(phi + dphi));
}

### Derivation:

#
xm = mean(x); ym = mean(y); zm = mean(z);
dx = x - xm; dy = y - ym; dz = z - zm;

# Eq 1:
sum((x-x0)^2 + (y-y0)^2 + (z-z0)^2 - r^2) # = 0
r^2 - sum((x-x0)^2 + (y-y0)^2 + (z-z0)^2) / n # = 0

# Eq 2, 3, 4:
sum(((x-x0)^2 + (y-y0)^2 + (z-z0)^2 - r^2) * (x-x0)) # = 0
sum(((x-x0)^2 + (y-y0)^2 + (z-z0)^2 - r^2) * (y-y0)) # = 0
sum(((x-x0)^2 + (y-y0)^2 + (z-z0)^2 - r^2) * (z-z0)) # = 0

# Substituting Eq 1 in Eqs 2-4:
sum(((x-x0)^2 + (y-y0)^2 + (z-z0)^2 - r^2) * x) # = 0
sum(((x-x0)^2 + (y-y0)^2 + (z-z0)^2 - r^2) * y) # = 0
sum(((x-x0)^2 + (y-y0)^2 + (z-z0)^2 - r^2) * z) # = 0
# =>
sum((x-x0)^2*x + (y-y0)^2*x + (z-z0)^2*x - xm*(x-x0)^2 - xm*(y-y0)^2 - xm*(z-z0)^2) # = 0
sum((x-x0)^2*y + (y-y0)^2*y + (z-z0)^2*y - ym*(x-x0)^2 - ym*(y-y0)^2 - ym*(z-z0)^2) # = 0
sum((x-x0)^2*z + (y-y0)^2*z + (z-z0)^2*z - zm*(x-x0)^2 - zm*(y-y0)^2 - zm*(z-z0)^2) # = 0

=>
sum(dx*(x^2 + y^2 + z^2) - 2*dx*(x*x0 + y*y0 + z*z0)) # = 0
sum(dy*(x^2 + y^2 + z^2) - 2*dy*(x*x0 + y*y0 + z*z0)) # = 0
sum(dz*(x^2 + y^2 + z^2) - 2*dz*(x*x0 + y*y0 + z*z0)) # = 0

coefXYZ = 2 * c(
	sum(dx*x), sum(dx*y), sum(dx*z),
	sum(dy*x), sum(dy*y), sum(dy*z),
	sum(dz*x), sum(dz*y), sum(dz*z)
	);
coefXYZ = matrix(coefXYZ, nrow = 3, byrow=T);
mY = c(sum(dx*(x^2 + y^2 + z^2)), sum(dy*(x^2 + y^2 + z^2)), sum(dz*(x^2 + y^2 + z^2)));
cc = solve(coefXYZ, mY);
print(cc);

