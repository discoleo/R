########################
###
### Leonard Mada
### [the one and only]
###
### Polynomial Systems: S2
### Asymmetric Derived from Ht/Symmetric
### Transform: Fractions
###
### draft v.0.1b


#######################

### Helper Functions

source("Polynomials.Helper.R")


########################


########################
### Hetero-Symmetric ###
########################

### Division-Type

### Base System: P[2]
# x^2 + b2*x*y + b1*y = R
# y^2 + b2*x*y + b1*x = R

### Transform:
# x => x;
# y => y/x;

### Eq 1:
x^3 + b2*x*y - R*x + b1*y # = 0

### Eq 2:
b1*x^3 - R*x^2 + y^2 + b2*x^2*y # = 0
y^2 + b2*x^2*y - R*x^2 - b1*b2*x*y + b1*R*x - b1^2*y # = 0

### System:
x^3 + b2*x*y - R*x + b1*y # = 0
y^2 + b2*x^2*y - R*x^2 - b1*b2*x*y + b1*R*x - b1^2*y # = 0


### Solver:

solve.S2AsymFr.P2 = function(R, b, debug=TRUE) {
	b1 = b[1]; b2 = b[2];
	S  = b1;
	if(debug) print(S);
	xy = - (S^2 + b1*S - 2*R) / (2*b2 - 2);
	d = sqrt(S^2 - 4*xy + 0i);
	x = (S + d)/2; y = S - x;
	x = c(x, y); y = x[c(2, 1)];
	# Tr:
	y = x*y;
	#
	sol = cbind(x, y);
	return(sol);
}
test.S2AsymFr.P2 = function(sol, R, b) {
	x = sol[,1]; y = sol[,2];
	b1 = b[1]; b2 = b[2];
	err1 = x^3 + b2*x*y - R*x + b1*y;
	err2 = y^2 + b2*x^2*y - R*x^2 - b1*b2*x*y + b1*R*x - b1^2*y;
	err = rbind(err1, err2);
	err = round0(err);
	return(err);
}

### Example:

R = -2; b = c(3,-2);
sol = solve.S2AsymFr.P2(R, b)

test.S2AsymFr.P2(sol, R=R, b=b)


### Ex 2:
R = 3; b = c(-1, 4);
sol = solve.S2AsymFr.P2(R, b)

test.S2AsymFr.P2(sol, R=R, b=b)


##############

### Variant:
### Transform:
# x => x / (y + f1);
# y => y / (x + f2);

# TODO


###################
###################


### Base System: P[3]
# x^3 = b*y + R
# y^3 = b*x + R

### Transform:
# x0 => (x+y - 1)/y;
# y0 => (y-x + 1)/x;

# Check:
x0 = sqrt(2); y0 = sqrt(3);
b  = - (x0^3 - y0^3) / (x0-y0);
R  = x0^3 - b*y0;
#
div = (x0-1)*(y0+1) - 1;
x = (x0-2) / div;
y = - y0 / div;
x - (x0-1)*y - 1 # = 0
(y0+1)*x - y - 1 # = 0


# Tr =>
(x+y-1)^3*x - b*(y-x+1)*y^3 - R*x*y^3 # = 0
(y-x+1)^3*y - b*(x+y-1)*x^3 - R*x^3*y # = 0

### System:
x^4 - b*y^4 + 3*x^3*y - (R-b-1)*x*y^3 + 3*x^2*y^2 +
	- 3*x^3 - b*y^3 - 6*x^2*y - 3*x*y^2 + 3*x^2 + 3*x*y - x # = 0
b*x^4 - y^4 + (R+b+1)*x^3*y + 3*x*y^3 - 3*x^2*y^2 +
	- b*x^3 - 3*y^3 - 3*x^2*y + 6*x*y^2 - 3*y^2 + 3*x*y - y # = 0

