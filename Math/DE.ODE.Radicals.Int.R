########################
##
## Leonard Mada
## [the one and only]
##
## Differential Equations
## Linear ODEs - Radicals
## Type: Integrals of Radicals
##
## draft v.0.1a


### Examples

# x^2*(x^3-1)*d2y - x*(2*x^3-3)*dy + (2*x^3-3)*y = 0;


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

