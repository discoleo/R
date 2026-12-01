

### Regression on a Circle/Sphere

### Functionality:
# - Regression Circle (2D):
#   for points distributed in a circle or circle-segment;
# - Regression on a 3D Sphere;
# - Extendible (easily) to spheres in higher dimensions;


### TODO:

# Explore:
# 1. circular: Circular Statistics
#    https://cran.r-project.org/web/packages/circular/index.html
# 2. circularKDE: Recent Methods for Kernel Density Estimation of Circular Data
#    https://cran.r-project.org/web/packages/circularKDE/index.html
# 3. circda: Circular Data Analysis
#    https://cran.r-project.org/web/packages/circda/index.html

# Note:
# - Derivation of formulas moved to file:
#   Regression.Circle.Derivation.R;

####################

### Helper Functions

# Regression on Circle (2D)
lm.circle = function(x, y) {
	xm = mean(x); ym = mean(y);
	dx = x - xm; dy = y - ym;
	n  = length(x);
	S2 = x^2 + y^2;
	Sdx = sum(S2*dx);
	Sdy = sum(S2*dy);
	#
	divx = 2*(sum(x*dx) * sum(dy*y) - sum(x*dy) * sum(dx*y));
	x0 = (Sdx * sum(dy*y) - Sdy * sum(dx*y)) / divx;
	#
	y0 = - (Sdx * sum(dy*x) - Sdy * sum(dx*x)) / divx;
	# Radius:
	r = sum((x-x0)^2, (y-y0)^2);
	r = sqrt(r/n);
	#
	fit = list(C = c(x0, y0), R = r);
	return(fit);
}
# 3D: Regression on 3D Sphere
lm.sphere = function(x, y, z) {
	xm = mean(x); ym = mean(y); zm = mean(z);
	dx = x - xm; dy = y - ym; dz = z - zm;
	n  = length(x); # Number of data-points;
	coefXYZ = 2 * c(
		sum(dx*x), sum(dx*y), sum(dx*z),
		sum(dy*x), sum(dy*y), sum(dy*z),
		sum(dz*x), sum(dz*y), sum(dz*z)
	);
	coefXYZ = matrix(coefXYZ, nrow = 3, byrow=T);
	mY = c(sum(dx*(x^2 + y^2 + z^2)), sum(dy*(x^2 + y^2 + z^2)), sum(dz*(x^2 + y^2 + z^2)));
	cc = solve(coefXYZ, mY);
	# Radius:
	r = sum((x-x0)^2, (y-y0)^2, (z-z0)^2);
	r = sqrt(r/n);
	rez = list(C = cc, R = r);
	return(rez);
}

### Line Orthogonal to Mean-Vector
# - Should always minimize Distance;
# - Distance should increase as line moves out of the circle;
# - Most points are in the direction of the Mean-Vector:
#   Line separates this "compact" set from a more diffuse set;
lm.C2OrthoLine = function(x, y, xyC) {
	dx = x - xyC[[1]]; mVx = sum(dx);
	dy = y - xyC[[2]]; mVy = sum(dy);
	a  = - mVx / mVy; n = length(x);
	b = sum(dy - a*dx) / n;
	# Translate to xyC:
	b = b + xyC[2] - a*xyC[1];
	coeff = list(a=a, b=b);
	return(coeff);
}

### Lines passing through Center of Circle
# - Minimizes & Maximizes (?) distance to points;
# - BUT difficult to interpret / non-intuitive;
lm.C2line = function(x, y, xyC) {
	dx = x - xyC[1];
	dy = y - xyC[2];
	pxy = sum(dx*dy); dyx = sum(dy^2 - dx^2);
	delta = dyx^2 + 4*pxy^2;
	a = (dyx + c(-1,1) * sqrt(delta)) / (2*pxy);
	b = xyC[2] - a*xyC[1];
	# y = a*x + b;
	# Note: Reverse order to abline(coef = ...);
	return(data.frame(a = a, b = b));
}

### Predictions
predict.circle = function(fit, x, y) {
	Cxy = fit$C;
	phi.fit = atan2(x - Cxy[1], y - Cxy[2]);
	# Predicted:
	xPred = fit$R * sin(phi.fit) + Cxy[1];
	yPred = fit$R * cos(phi.fit) + Cxy[2];
	list(xPred=xPred, yPred=yPred);
}

# Distance to Line
dist.line = function(x, y, a, b) {
	if(missing(b)) {
		b = a[[2]]; a = a[[1]];
	}
	sum((y - a*x - b)^2) / (a^2 + 1);
}

### Plot:
lines.circle = function(r, centre = c(0,0), ..., n = 33) {
	phi = seq(0, 2*pi, length.out = n);
	phi[n] = phi[1];
	x = r*sin(phi) + centre[1];
	y = r*cos(phi) + centre[2];
	lines(x, y, ...);
	invisible(cbind(x,y));
}
lines.coef = function(coef, col, ...) {
	a = coef$a; b = coef$b;
	for(id in seq_along(b)) {
		abline(coef = c(b[[id]], a[[id]]), col = col, ...);
	}
	invisible();
}


####################
####################

### Examples:

### Ex 1:
n = 30;
r = 10;
x0 = 5; y0 = 2;
# Random data:
phi = (2*pi)*runif(n);
dri =  runif(n, -1,1) / 10 * r;
x = x0 + (r+dri) * sin(phi);
y = y0 + (r+dri) * cos(phi);

# Fit
fit = lm.circle(x, y);
Cxy = fit$C;
phi.fit = atan2(x - Cxy[1], y - Cxy[2]);
# Mean Vector:
Vm = c(sum(sin(phi.fit)), sum(cos(phi.fit)));
# Predicted:
xPred = fit$R * sin(phi.fit) + Cxy[1];
yPred = fit$R * cos(phi.fit) + Cxy[2];

# Plot:
plot(x, y, xlim = range(x) + c(-1,1), ylim=range(y) + c(-1,1) )
lines.circle(fit$R, fit$C, col = "#C28092D2")
points(xPred, yPred, col = "red")
# Mean Vector: often very limited cancellation
lines(rbind(Cxy, fit$R*Vm + Cxy), col = "purple", lwd=2)
sqrt(sum(Vm^2)); # Multiples of R;
# Orthogonal Line to Mean Vector
ortho = lm.C2OrthoLine(xPred, yPred, Cxy);
lines.coef(ortho, col = "#D2C292");
dist.line(xPred, yPred, ortho);
# Line though C:
cLine = lm.C2line(xPred, yPred, Cxy);
lines.coef(cLine, col = "green");



#########
### Ex 2:
n = 30;
r = 10;
x0 = 5; y0 = 2;
# Random data:
phi = (2*pi)*runif(n, 0, 3/5);
dri =  runif(n, -1,1) / 10 * r;
x = x0 + (r+dri) * sin(phi);
y = y0 + (r+dri) * cos(phi);

# Fit
fit = lm.circle(x, y);
Cxy = fit$C;
phi.fit = atan2(x - Cxy[1], y - Cxy[2]);
# Predicted:
xPred = fit$R * sin(phi.fit) + Cxy[1];
yPred = fit$R * cos(phi.fit) + Cxy[2];

# Plot:
plot(x, y, xlim = range(x) + c(-1,1), ylim=range(y) + c(-1,1), asp=1)
lines.circle(fit$R, fit$C, col = "#C28092D2")
points(xPred, yPred, col = "red")
# Orthogonal Line to Mean Vector
ortho = lm.C2OrthoLine(xPred, yPred, Cxy);
lines.coef(ortho, col = "#D2C292");
dist.line(xPred, yPred, ortho);
# Line though C:
cLine = lm.C2line(xPred, yPred, Cxy);
lines.coef(cLine, col = "green");


#########
### Ex 3:
n = 30;
r = 10;
x0 = 5; y0 = 2;
# Random data:
phi = (2*pi)*runif(n, -1/4, 1/4);
dri =  runif(n, -1,1) / 10 * r;
x = x0 + (r+dri) * sin(phi);
y = y0 + (r+dri) * cos(phi);

# Fit
fit = lm.circle(x, y);
Cxy = fit$C;
phi.fit = atan2(x - Cxy[1], y - Cxy[2]);
# Predicted:
xPred = fit$R * sin(phi.fit) + Cxy[1];
yPred = fit$R * cos(phi.fit) + Cxy[2];

# Plot:
plot(x, y, xlim = range(x) + c(-1,1), ylim=range(y) + c(-1,1), asp=1)
lines.circle(fit$R, fit$C, col = "#C28092D2")
points(xPred, yPred, col = "red")
# Orthogonal Line to Mean Vector
ortho = lm.C2OrthoLine(xPred, yPred, Cxy);
lines.coef(ortho, col = "#D2C292");
dist.line(xPred, yPred, ortho);
# Line though C:
cLine = lm.C2line(xPred, yPred, Cxy);
lines.coef(cLine, col = "green");


### Higher-Order Correlations

## TODO: perform some experiments or some theoretical approach;


#######################
#######################

### 3D

library(rgl)

### Ex 1:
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

# Fit:
lm.fit = lm.sphere(x, y, z);
C0 = lm.fit$C; r0 = lm.fit$R;
px = x - C0[1]; py = y - C0[2]; pz = z - C0[3];
rp = sqrt(px^2 + py^2 + pz^2);
px = C0[1] + r0*px/rp;
py = C0[2] + r0*py/rp;
pz = C0[3] + r0*pz/rp;

# Plot:
points3d(x, y, z, size=5)
points3d(px, py, pz, size=5, col = "red", alpha = 0.7)
# TODO: sphere-cap;
spheres3d(C0[1], C0[2], C0[3], radius = r0, col = "#C28092", alpha = 0.6)

