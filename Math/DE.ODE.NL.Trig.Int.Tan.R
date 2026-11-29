#####################
##
## Leonard Mada
## (the one and only)
##
## NL ODE: Derived from I( Trig )
## Type: Tan-Integrals
##
## v.0.3b


### Examples:

# x^2*d2y - 2*k*x^2 * dy^2 + 4*k*x*y*dy - 2*x*dy - 2*k*y^2 + 2*y - 2*k*x^4 = 0;
# x^2*d2y - K*x^(n-2)*(x*dy - y)^2 - 2*(x*dy - y) - K*x^(n+2) = 0;
# x^2*d2y - K*x^(n-p)*(x*dy - y)^2 - p*(x*dy - y) - K*x^(n+p) = 0;

# x^2*d2y - K*x^(n-p)*(x*dy - 2*y)^2 - (p+1)*x*dy + 2*p*y - K*x^(n+p) = 0;

# Mixed EXP * Trig:
# x*d2y - K*x^(n-p)*(dy + w*y)^2 + (w*x - p)*dy - p*w*y - K*x^(n+p) = 0;
# x*d2y - K*x^(n-p)*(dy + w*x*y)^2 + (w*x^2 - p)*dy - w*(p-1)*x*y - K*x^(n+p) = 0;
# x*d2y - K*x^(n-p)*(dy + w*x^m*y)^2 + (w*x^(m+1) - p)*dy - w*(p-m)*x^m*y - K*x^(n+p) # = 0


####################

### Helper Functions

source("Polynomials.Helper.R")
source("DE.ODE.Helper.R")


#########################
#########################

### y = x * I(tan(k*x^2)) + F0(x)

# Check:
x  = 1/5 * pi; k = 1/sqrt(3); # x = x + 1E-5; # Numeric D();
f0 = 2*sqrt(x); df0 = 1/sqrt(x); d2f0 = - x^(-3/2) / 2;
#  f0 = 0; df0 = 0; d2f0 = 0;
It = integrate(\(x) tan(k*x^2), 0, x)$value;
y  = x * It + f0;
dy = (y - f0)/x + x*tan(k*x^2) + df0;

### D(y)
dy - (y - f0)/x - x*tan(k*x^2) - df0 # = 0
x*dy - (y - f0) - x^2*tan(k*x^2) - x*df0 # = 0

### D2(y)
x*d2y - 2*x*tan(k*x^2) - 2*k*x^3*(tan(k*x^2)^2 + 1) - x*d2f0 # = 0
x^2*d2y - 2*(x*dy - y + f0 - x*df0) - 2*k*(x*dy - y + f0 - x*df0)^2 - 2*k*x^4 - x^2*d2f0 # = 0
x^2*d2y - 2*x*dy + 2*(y - f0) - 2*k*(x*dy - (y - f0) - x*df0)^2 - 2*k*x^4 - x^2*d2f0 + 2*x*df0 # = 0

### ODE:
x^2*d2y - 2*k*x^2 * dy^2 + 4*k*x * (y-f0)*dy + 4*k*df0*x^2 * dy - 2*x*dy +
	- 2*k*(y - f0)^2 - (4*k*x*df0 - 2) * (y-f0) +
	- 2*k*x^4 - (2*k*df0^2 + d2f0)*x^2 + 2*x*df0 # = 0


### Special Cases:

### Homogenous: f0 = 0
x^2*d2y - 2*k*x^2 * dy^2 + 4*k*x * y*dy - 2*x*dy - 2*k*y^2 + 2*y - 2*k*x^4 # = 0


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


#########################

### y = x * I(tan(k*x^n))

# Check:
x = 1/5 * pi; # x = x + 1E-5; # Numeric D();
n = sqrt(2); k = 1/sqrt(3); 
It = integrate(\(x) tan(k*x^n), 0, x)$value;
y  = x * It;
dy = y/x + x*tan(k*x^n);
d2y = 2*tan(k*x^n) + k*n*x^n*tan(k*x^n)^2 + k*n*x^n;

### D(y)
dy - y/x - x*tan(k*x^n) # = 0
x*dy - y - x^2*tan(k*x^n) # = 0

### D2(y)
x*d2y - 2*x*tan(k*x^n) - k*n*x^(n+1)*tan(k*x^n)^2 - k*n*x^(n+1) # = 0
x^2*d2y - 2*(x*dy - y) - k*n*x^(n-2)*(x*dy - y)^2 - k*n*x^(n+2) # = 0

### ODE:
x^2*d2y - k*n*x^(n-2)*(x*dy - y)^2 - 2*(x*dy - y) - k*n*x^(n+2) # = 0


#########################

### y = x * I(x^p * tan(k*x^n))

# Check:
n = sqrt(2); p = exp(1/2); k = 1/sqrt(3);
x = 1/5 * pi; # x = x + 1E-5; # Numeric D();
It = integrate(\(x) x^p * tan(k*x^n), 0, x)$value;
y  = x * It;
dy = y/x + x^(p+1) * tan(k*x^n);
d2y = (p+2)*x^p * tan(k*x^n) + k*n*x^(n+p) * (tan(k*x^n)^2 + 1);

### D(y)
dy - y/x - x^(p+1) * tan(k*x^n) # = 0
x*dy - y - x^(p+2) * tan(k*x^n) # = 0

### D2(y)
x*d2y - (p+2)*x^(p+1) * tan(k*x^n) - k*n*x^(n+p+1) * (tan(k*x^n)^2 + 1) # = 0

### ODE:
x^2*d2y - k*n*x^(n-p-2) * (x*dy - y)^2 - (p+2)*(x*dy - y) - k*n*x^(n+p+2) # = 0

# Reformulated:
K = k*n; p2 = p+2;
x^2*d2y - K*x^(n-p2) * (x*dy - y)^2 - p2*(x*dy - y) - K*x^(n+p2) # = 0


### Special Cases:

### Case: p = n-2;
K = k*n;
x^2*d2y - K*(x*dy - y)^2 - n*(x*dy - y) - K*x^(2*n) # = 0


#########################

### y = x^2 * I(x^p * tan(k*x^n))

# Check:
n = sqrt(2); p = exp(1/2); k = 1/sqrt(3);
x = 1/5 * pi; # x = x + 1E-5; # Numeric D();
It = integrate(\(x) x^p * tan(k*x^n), 0, x)$value;
y  = x^2 * It;
dy = 2*y/x + x^(p+2) * tan(k*x^n);
d2y = ((p+4)*x*dy - 2*(p+3)*y) / x^2 + k*n*x^(n+p+1) * (tan(k*x^n)^2 + 1);

### D(y)
dy - 2*y/x - x^(p+2) * tan(k*x^n) # = 0
x*dy - 2*y - x^(p+3) * tan(k*x^n) # = 0

### D2(y)
x*d2y - dy - (p+3)*(x*dy - 2*y) / x - k*n*x^(n+p+2) * (tan(k*x^n)^2 + 1) # = 0
x^2*d2y - (p+4)*x*dy + 2*(p+3)*y - k*n*x^(n+p+3) * (tan(k*x^n)^2 + 1) # = 0

### ODE:
x^2*d2y - k*n*x^(n-p-3) * (x*dy - 2*y)^2 - (p+4)*x*dy + 2*(p+3)*y - k*n*x^(n+p+3) # = 0

# Reformulated:
K = k*n; pj = p+3;
x^2*d2y - K*x^(n-pj) * (x*dy - 2*y)^2 - (pj+1)*x*dy + 2*pj*y - K*x^(n+pj) # = 0


#########################
#########################

### w. Coupled EXP

### y = exp(-w*x) * I(x^p * tan(k*x^n) * exp(w*x))

# Check:
n = sqrt(2); p = exp(1/2); k = sqrt(3); w = - sqrt(2);
x = 1/5 * pi; # x = x + 1E-5; # Numeric D();
It = integrate(\(x) x^p * tan(k*x^n) * exp(w*x), 0, x)$value;
y  = exp(-w*x) * It;
dy = -w*y + x^p * tan(k*x^n);
d2y = -w*dy + p*(dy + w*y)/x + n*k*x^(n+p-1) * (tan(k*x^n)^2 + 1);

### D(y)
dy + w*y - x^p * tan(k*x^n) # = 0

### D2(y)
d2y + w*dy - p*(dy + w*y)/x - n*k*x^(n+p-1) * (tan(k*x^n)^2 + 1) # = 0

### ODE:
x*d2y - n*k*x^(n-p) * (dy + w*y)^2 + (w*x - p)*dy - p*w*y - n*k*x^(n+p) # = 0


#########################

### y = exp(-w*x^2) * I(x^p * tan(k*x^n) * exp(w*x^2))

# Check:
n = sqrt(2); p = exp(1/2); k = sqrt(3); w = - sqrt(2);
x = 1/5 * pi; # x = x + 1E-5; # Numeric D();
It = integrate(\(x) x^p * tan(k*x^n) * exp(w*x^2), 0, x)$value;
y  = exp(-w*x^2) * It;
dy = -2*w*x*y + x^p * tan(k*x^n);
d2y = p*(dy + 2*w*x*y) / x - 2*w*x*dy - 2*w*y + k*n*x^(n+p-1) * (tan(k*x^n)^2 + 1);

### D(y)
dy + 2*w*x*y - x^p * tan(k*x^n) # = 0

### D2(y)
d2y + 2*w*x*dy + 2*w*y - p*(dy + 2*w*x*y) / x - k*n*x^(n+p-1) * (tan(k*x^n)^2 + 1) # = 0
x*d2y + (2*w*x^2 - p)*dy - 2*w*(p-1)*x*y - k*n*x^(n+p) * (tan(k*x^n)^2 + 1) # = 0

### ODE:
x*d2y - k*n*x^(n-p) * (dy + 2*w*x*y)^2 + (2*w*x^2 - p)*dy - 2*w*(p-1)*x*y - k*n*x^(n+p) # = 0


#########################

### y = exp(-w*x^m) * I(x^p * tan(k*x^n) * exp(w*x^m))

# Check:
n = sqrt(2); p = exp(1/2); m = 1/sqrt(2); k = sqrt(3); w = - sqrt(2);
x = 1/5 * pi; # x = x + 1E-5; # Numeric D();
It = integrate(\(x) x^p * tan(k*x^n) * exp(w*x^m), 0, x)$value;
y  = exp(-w*x^m) * It;
dy = -m*w*x^(m-1)*y + x^p * tan(k*x^n);
d2y = - ((m*w*x^m - p)*dy - m*w*(p-m+1)*x^(m-1)*y - k*n*x^(n+p) * (tan(k*x^n)^2 + 1)) / x;

### D(y)
dy + m*w*x^(m-1)*y - x^p * tan(k*x^n) # = 0

### D2(y)
d2y + m*w*x^(m-1)*dy + m*(m-1)*w*x^(m-2)*y +
	- p*(dy + m*w*x^(m-1)*y) / x - k*n*x^(n+p-1) * (tan(k*x^n)^2 + 1) # = 0
x*d2y + (m*w*x^m - p)*dy - m*w*(p-m+1)*x^(m-1)*y - k*n*x^(n+p) * (tan(k*x^n)^2 + 1) # = 0

### ODE:
x*d2y - k*n*x^(n-p) * (dy + w*m*x^(m-1)*y)^2 + (w*m*x^m - p)*dy - w*m*(p-m+1)*x^(m-1)*y - k*n*x^(n+p) # = 0

# Reformulated:
K = k*n; W = w*m; M = m-1;
x*d2y - K*x^(n-p) * (dy + W*x^M*y)^2 + (W*x^(M+1) - p)*dy - W*(p-M)*x^M*y - K*x^(n+p) # = 0

