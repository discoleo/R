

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


#######################
#######################


############
### Ellipse:

n = 30; r = 5;
x0 = 5; y0 = 2; a = 9; b = 4;
# Random data:
phi = (2*pi)*runif(n);
dri =  runif(n, -1,1) / 10 * r;
x = x0 + (a+dri) * sin(phi);
y = y0 + (b+dri) * cos(phi);
#
Sx = sum(x); S2x = sum(x^2); S3x = sum(x^3); S4x = sum(x^4);
Sy = sum(y); S2y = sum(y^2); S3y = sum(y^3); S4y = sum(y^4);
S2xy = sum(x^2*y); S2yx = sum(x*y^2); Sxy = sum(x*y); S22 = sum(x^2*y^2);
a2r = 1/a^2; b2r = 1/b^2;
#
plot(x, y, asp = 1)

### Eq 1 & 2:
# Minimize:
sum(((x-x0)^2/a^2 + (y-y0)^2/b^2 - 1)^2) # ~ = 0;
# d/da, d/db:
sum(((x-x0)^2/a^2 + (y-y0)^2/b^2 - 1) * (x-x0)^2) # == 0;
sum(((x-x0)^2/a^2 + (y-y0)^2/b^2 - 1) * (y-y0)^2) # == 0;


### Eqs 3 & 4:
# d/dx0, d/dy0:
sum(((x-x0)^2/a^2 + (y-y0)^2/b^2 - 1) * (x-x0)) # == 0;
sum(((x-x0)^2/a^2 + (y-y0)^2/b^2 - 1) * (y-y0)) # == 0;
#
sum((x-x0)^3/a^2 + (x-x0)*(y-y0)^2/b^2 - (x-x0)) # == 0;
sum((y-y0)^3/b^2 + (x-x0)^2*(y-y0)/a^2 - (y-y0)) # == 0;

# Eq 3:
sum((x-x0)^3/a^2 + (x-x0)*(y-y0)^2/b^2 - (x-x0)) # == 0;
(S3x - 3*S2x*x0 + 3*Sx*x0^2 - n*x0^3) * a2r +
	+ (S2yx -2*Sxy*y0 + Sx*y0^2 - S2y*x0 + 2*Sy*x0*y0 - n*x0*y0^2) * b2r - Sx + n*x0 # == 0;
# Eq 4:
sum((y-y0)^3/b^2 + (x-x0)^2*(y-y0)/a^2 - (y-y0)) # == 0;
(S3y - 3*S2y*y0 + 3*Sy*y0^2 - n*y0^3) * b2r +
	+ (S2xy -2*Sxy*x0 + Sy*x0^2 - S2x*y0 + 2*Sx*x0*y0 - n*x0^2*y0) * a2r - Sy + n*y0 # == 0;

# Eq 1:
sum((x-x0)^4/a^2 + (x-x0)^2*(y-y0)^2/b^2 - (x-x0)^2) # == 0;
(S4x - 4*S3x*x0 + 6*S2x*x0^2 - 4*Sx*x0^3 + n*x0^4) * a2r +
	+ (S22 - 2*S2xy*y0 + S2x*y0^2 - 2*S2yx*x0 + 4*Sxy*x0*y0 - 2*Sx*x0*y0^2 + S2y*x0^2 +
		- 2*Sy*x0^2*y0 + n*x0^2*y0^2) * b2r - S2x + 2*Sx*x0 - n*x0^2 # == 0;

# Eq 2:
sum(((x-x0)^2/a^2 + (y-y0)^2/b^2 - 1) * (y-y0)^2) # == 0;
(S4y - 4*S3y*y0 + 6*S2y*y0^2 - 4*Sy*y0^3 + n*y0^4) * b2r +
	+ (S22 - 2*S2yx*x0 + S2y*x0^2 - 2*S2xy*y0 + 4*Sxy*y0*x0 - 2*Sy*y0*x0^2 + S2x*y0^2 +
		- 2*Sx*y0^2*x0 + n*y0^2*x0^2) * a2r - S2y + 2*Sy*y0 - n*y0^2 # == 0;

# Solve: 1/a^2 & 1/b^2:
div = (S3x - 3*S2x*x0 + 3*Sx*x0^2 - n*x0^3)*(S3y - 3*S2y*y0 + 3*Sy*y0^2 - n*y0^3) +
	- (S2xy -2*Sxy*x0 + Sy*x0^2 - S2x*y0 + 2*Sx*x0*y0 - n*x0^2*y0) *
	(S2yx -2*Sxy*y0 + Sx*y0^2 - S2y*x0 + 2*Sy*x0*y0 - n*x0*y0^2);
# Note: (a,b) are NOT yet optimized;
1/a^2 # ~=
((S3y - 3*S2y*y0 + 3*Sy*y0^2 - n*y0^3)*(Sx - n*x0) +
	- (S2yx -2*Sxy*y0 + Sx*y0^2 - S2y*x0 + 2*Sy*x0*y0 - n*x0*y0^2)*(Sy - n*y0)) / div;
1/b^2 # ~=
((S3x - 3*S2x*x0 + 3*Sx*x0^2 - n*x0^3)*(Sy - n*y0) +
	- (S2xy -2*Sxy*x0 + Sy*x0^2 - S2x*y0 + 2*Sx*x0*y0 - n*x0^2*y0)*(Sx - n*x0)) / div;

div # ==
(Sy*S2y - n*S3y) * x0^3 + (Sx*S2x - n*S3x) * y0^3 +
	+ 2*(n*S2y - Sy^2) * x0^3*y0 + 2*(n*S2x - Sx^2) * x0*y0^3 + 
+ 4*(Sx*Sy - n*Sxy) * x0^2*y0^2 +
+ (6*Sy*Sxy + n*S2yx - 7*Sx*S2y) * x0^2*y0 + (6*Sx*Sxy + n*S2xy - 7*Sy*S2x) * x0*y0^2 +
+ (3*Sx*S3y - 2*S2y*Sxy - Sy*S2yx) * x0^2 + (3*Sy*S3x - 2*S2x*Sxy - Sx*S2xy) * y0^2 +
- (4*Sxy^2 + 2*Sx*S2yx + 2*Sy*S2xy - 8*S2y*S2x) * x0*y0 +
+ (2*Sxy*S2yx + S2y*S2xy - 3*S2x*S3y) * x0 + (2*Sxy*S2xy  + S2x*S2yx - 3*S2y*S3x) * y0 +
 + S3x*S3y - S2xy*S2yx;


# =>
a2nodiv = a2r * div; b2nodiv = b2r * div;
# TODO: substitute;
(S4x - 4*S3x*x0 + 6*S2x*x0^2 - 4*Sx*x0^3 + n*x0^4) * a2nodiv +
	+ (S22 - 2*S2xy*y0 + S2x*y0^2 - 2*S2yx*x0 + 4*Sxy*x0*y0 - 2*Sx*x0*y0^2 + S2y*x0^2 +
		- 2*Sy*x0^2*y0 + n*x0^2*y0^2) * b2nodiv +
	- (S2x - 2*Sx*x0 + n*x0^2) * div # == 0;
(S4y - 4*S3y*y0 + 6*S2y*y0^2 - 4*Sy*y0^3 + n*y0^4) * b2nodiv +
	+ (S22 - 2*S2yx*x0 + S2y*x0^2 - 2*S2xy*y0 + 4*Sxy*y0*x0 - 2*Sy*y0*x0^2 + S2x*y0^2 +
		- 2*Sx*y0^2*x0 + n*y0^2*x0^2) * a2nodiv +
	- (S2y - 2*Sy*y0 + n*y0^2) * div # == 0;

# TODO: Solve;


# Experiments: Transformations of Eqs 1 & 2:
# Diff(... / (a^2, b^2)) =>
sum((x-x0)^4/a^4 - (y-y0)^4/b^4 + (y-y0)^2/b^2 - (x-x0)^2/a^2) # == 0;
sum(((x-x0)^2/a^2 - (y-y0)^2/b^2) * ((x-x0)^2/a^2 + (y-y0)^2/b^2 - 1)) # == 0;
# Note: the 2 components of the product are NOT independent;

# Sum((Eq 1 & 2) / c(a^2, b^2)):
sum((x-x0)^4/a^4 + (y-y0)^4/b^4 + 2*(x-x0)^2*(y-y0)^2 / (a*b)^2 - (x-x0)^2/a^2 - (y-y0)^2/b^2) # == 0;
sum(((x-x0)^2/a^2 + (y-y0)^2/b^2)^2 - (x-x0)^2/a^2 - (y-y0)^2/b^2) # == 0;
sum(((x-x0)^2/a^2 + (y-y0)^2/b^2) * ((x-x0)^2/a^2 + (y-y0)^2/b^2 - 1)) # == 0;
# Note: the 2 components of the product are NOT independent;

# Diff(... * c(sum((y-y0)^2), sum((x-x0)^2)))
sum((x-x0)^4/a^2 + (x-x0)^2*(y-y0)^2/b^2) * sum((y-y0)^2) +
	- sum((x-x0)^2*(y-y0)^2/a^2 + (y-y0)^4/b^2) * sum((x-x0)^2) # == 0;
sum((x-x0)^4) * sum((y-y0)^2) / a^2 - sum((x-x0)^2) * sum((y-y0)^4) / b^2 +
	+ sum((x-x0)^2*(y-y0)^2) * (sum((y-y0)^2)/b^2 - sum((x-x0)^2)/a^2) # = 0;

