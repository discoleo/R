

### Analysis

# Ref:
# - Response to: [R] Regression on Circle/Sphere: Correlation Coefficient?
#   https://stat.ethz.ch/pipermail/r-help/2026-November/481892.html


#######################

### Helper Functions

library(KPC)
library(kernlab)

# Requires also code in file:
# Regression.Circle.R;

### Conditional Dependency:
dependency = function(x, y, xPred = NULL, yPred = NULL, fit = NULL) {
	if(is.null(xPred)) {
		if(is.null(fit))
			stop("Provide either the predicted values or the fitted model!");
		cPred = predict.circle(fit, x, y);
		xPred = cPred$xPred; yPred = cPred$yPred;
	} else if(inherits(xPred, "list")) {
		yPred = xPred$yPred; xPred = xPred$xPred;
	}
	# Data:
	X = cbind(x, y);
	Y = cbind(xPred, yPred);
	# Kernels:
	ky = rbfdot(1 / (2 * median(dist(Y))^2))
	kz = rbfdot(1 / (2 * median(dist(X))^2))
	# Conditional Dependency:
	dep = KPCRKHS(
		Y = Y, X = NULL, Z = X,
		ky = ky, kxz = kz);
	return(dep);
}

#######################
#######################

#########
### Ex 1:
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
# Predicted:
pred  = predict.circle(fit, x, y);
xPred = pred$xPred;
yPred = pred$yPred;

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


### Goodness of Fit
dependency(x, y, xPred, yPred)


################

### Ex 2: Random Collection
n = 30; # n = 100; # n = 300;
r = 10;
x0 = 5; y0 = 2;
# Random data:
x = x0 + r * runif(n);
y = y0 + r * runif(n);

# Fit
fit = lm.circle(x, y);
Cxy = fit$C;
# Predicted:
pred  = predict.circle(fit, x, y);
xPred = pred$xPred;
yPred = pred$yPred;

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


### Goodness of Fit
dependency(x, y, xPred, yPred)

# Note:
# (Always) >= 0.90 when n <= 300;


################

### Ex 3: Quasi-Random, approaching Line
n = 30; # n = 100; # n = 300;
r = 10; sc = 3; # Scale for X;
x0 = 5; y0 = 2;
# Random data:
x = x0 + sc * r * runif(n);
y = y0 + r * runif(n);

# Fit
fit = lm.circle(x, y);
Cxy = fit$C;
# Predicted:
pred  = predict.circle(fit, x, y);
xPred = pred$xPred;
yPred = pred$yPred;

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


### Goodness of Fit
dependency(x, y, xPred, yPred)

# Note:
# >= 0.89 (and often >= 0.90) when n <= 300;


##########################
##########################

### Specific Constructions

# Constructing examples with very low "correlation" is difficult
# and NOT random!

# Note:
# - Case: 3 sets of points with high density inside the sets,
#   while the sets are far apart:
#   - the circle will likely pass through the centres of those sets,
#     with minimal residual error; (if the centres are not collinear)
# - Case: in order to maximize the residual error
#   when a 4th set is added, this set should be in the centre of
#   the previous triangle;
#   - If it contains more points than any of the first 3 sets,
#     then it will likely become itself a vertex in the triangle,
#     replacing one of the first 3 sets;
#   - Another minimising solution may pass through 2 of the sets,
#     as well as between the 2 remaining sets (if those are sufficiently
#     small and/or close together);
#   - The residual error will remain relatively small:
#     at most 25% of points behave badly (but not extremely bad);

