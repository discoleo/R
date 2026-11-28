#####################
##
## Leonard Mada
## (the one and only)
##
## NL ODE: Derived from I( Trig )
## Type: Tan-Integrals
##
## v.0.2a



####################

### Helper Functions

source("Polynomials.Helper.R")
source("DE.ODE.Helper.R")


#########################
#########################

### y = x * I(tan(k*x^2)) + F0(x)

### D(y)
(y - f0)/x + x*tan(k*x^2) + df0;
### x*dy =
(y - f0) + x^2*tan(k*x^2) + x*df0;

### D2(y)
# x*d2y + dy =
dy + 2*x*tan(k*x^2) + 2*k*x^3*(tan(k*x^2)^2 + 1) + x*d2f0
# x*d2y =
2*x*tan(k*x^2) + 2*k*x^3*tan(k*x^2)^2 + 2*k*x^3 + x*d2f0
# x^2*d2y =
2*(x*dy - y + f0 - x*df0) + 2*k*(x*dy - y + f0 - x*df0)^2 + 2*k*x^4 + x^2*d2f0


### Solution & Plot:
y.I = function(x, k=1, n=2, lower=0) {
	sapply(x, function(upper)
		integrate(function(x) tan(k*x^n), lower=lower, upper=upper)$value)
}
y = function(x, b=0, k=1, n=2, lower=0) {
	# x * I(tan(k*x^2)) + F0(x)
	I.v = y.I(x, k=k, n=n, lower=lower)
	r = x*I.v + eval.pol(x, b);
	return(r)
}
dy = function(x, b=0, k=1, n=2, lower=0) {
	I.v = y.I(x, k=k, n=n, lower=lower)
	# (y - f0) + x^2*tan(k*x^2) + x*df0
	# y - f0 = x*I.v;
	r = x*I.v + x^2 * tan(k*x^2) + deriv.pol(x, b, x.mult=1); # x*df0
	div = x;
	r = ifelse(div != 0, r / div,
		dy(x + 1E-3, b=b, k=k, n=n, lower=lower)) # TODO
	return(r)
}
d2y = function(x, b=0, k=1, n=2, lower=0) {
	y.x = y(x, b=b, k=k, n=n, lower=lower)
	dy.x = dy(x, b=b, k=k, n=n, lower=lower)
	# 2*(x*dy - y + f0 - x*df0) + 2*k*(x*dy - y + f0 - x*df0)^2 + 2*k*x^4 + x^2*d2f0
	f0 = eval.pol(x, b); xdf0 = deriv.pol(x, b, dn=1, x.mult=1);
	d2f0 = deriv.pol(x, b, dn=2, x.mult=0);
	x2 = x^2;
	Tx = x*dy.x - y.x + f0 - xdf0;
	dp = 2*Tx + 2*k*Tx^2 + 2*k*x2*x2 + x2*d2f0;
	div = x2;
	dp = ifelse(div != 0, dp / div, d2y(x + 1E-3, b=b, n=n, lower=lower)); # TODO
	return(dp)
}
### Plot:
b = c(0, 1); k = 1;
x.px = c(-2:2 * 2/7); xlim = sqrt(pi/2)/k - 1E-2;
curve(y(x, b=b, k=k), from= -xlim, to = xlim, ylim=c(-2, 3.5))
line.tan(x.px*2.08, dx=1.6, p=y, dp=dy, b=b, k=k)
#
curve(dy(x, b=b, k=k), add=T, col="green")
line.tan(x.px*1.6, dx=1.5, p=dy, dp=d2y, b=b, k=k, col="orange")


### Ex 2:
b = c(0, 1); k = 2;
x.px = c(-2:2 * 1/7); xlim = sqrt(pi/2)/k - 1E-2;
curve(y(x, b=b, k=k), from= -xlim, to = xlim, ylim=c(-1, 2))
line.tan(x.px*2.08, dx=1.6, p=y, dp=dy, b=b, k=k)
#
curve(dy(x, b=b, k=k), add=T, col="green")
line.tan(x.px*1.7, dx=1.5, p=dy, dp=d2y, b=b, k=k, col="orange")

