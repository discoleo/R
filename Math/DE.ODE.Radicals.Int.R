########################
##
## Leonard Mada
## [the one and only]
##
## Differential Equations
## Linear ODEs - Radicals
## Type: Integrals of Radicals
##
## draft v.0.1b


### Examples

# Simple:
# x^2*(x^3-1)*d2y - x*(2*x^3-3)*dy + (2*x^3-3)*y = 0;

# w. Coupled EXPs:
# x*(x^3-1)*d2y + (w*x^4 - w*x + 1)*dy + w*y = 0;


####################

### Helper Functions

library(deSolve)

source("Polynomials.Helper.R")
source("DE.ODE.Helper.R")


#######################
#######################

### y = x * I(x/(1-x^3)^(1/3))

# Check:
x = exp(-1/2);
params = list(x=x);
yi = integrate(\(x) x/(1-x^3)^(1/3), 0, x)$value;
y  = x * yi;
ye = expression(x^2/(1-x^3)^(1/3))[[1]];
dv = eval(ye, params); dy = yi + dv;
d2y = eval(D(ye, "x"), params) + dv/x;

# D
x*dy - y - x^3/(1-x^3)^(1/3) # = 0

# D2
x^2*d2y - 3*(x*dy - y) - x^6/(1-x^3)^(4/3) # = 0
x^2*d2y - 3*(x*dy - y) - x^3/(1-x^3)*(x*dy - y) # = 0
x^2*(1-x^3)*d2y - (3 - 2*x^3)*(x*dy - y) # = 0

### ODE:
x^2*(x^3-1)*d2y - x*(2*x^3-3)*dy + (2*x^3-3)*y # = 0


#########################
#########################

### Type: w. Coupled EXPs

### y = exp(-w*x) * I(x * exp(w*x)/(1-x^3)^(1/3))

# Check:
x = exp(-1/2); w = 1/exp(2);
params = list(x=x, w=w);
yi = integrate(\(x) x * exp(w*x) / (1-x^3)^(1/3), 0, x)$value;
y  = yi * exp(-w*x);
ye = expression(x/(1-x^3)^(1/3))[[1]];
dv = eval(ye, params); dy = -w*y + dv;
d2y = eval(D(ye, "x"), params) - w*dy;

# D
dy + w*y - x/(1-x^3)^(1/3) # = 0

# D2
d2y + w*dy - (dy + w*y)/x - x^3/(1-x^3)^(4/3) # = 0
x*(1-x^3)*d2y + (w*x)*(1-x^3)*dy - (dy + w*y) # = 0

### ODE:
x*(x^3-1)*d2y + (w*x^4 - w*x + 1)*dy + w*y # = 0

