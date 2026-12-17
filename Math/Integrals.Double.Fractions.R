#####################
##
## Leonard Mada
## (the one and only)
##
## Integrals: Double Integrals
## Type: Fractions
##
## v.0.2a

### Double Integrals
### Type: Fractions

### Examples:
# I( x^p * y^q / (x^n + y^n) ) on [1, Inf]^2
# I( x^p * y^q / (1 + x^n + y^n)^k ) on [0, Inf]^2


####################

### Helper Constants
Euler   = 0.577215664901532860606512090;
Catalan = 0.915965594177219015054603514;
dzeta2  = - 0.937548254316;

#####################
#####################

### Basic: on [1, Inf]


### I( x^p * y^q / (x^n + y^n) )
n = 5; p = 0.235; q = 0.12;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p * y^q / (x^n + y^n), 1, Inf, rel.tol=1E-13)$value), 1, Inf, rel.tol=1E-13)
# Numerical issues:
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p * y^q / (x^n + y^n), 1, Inf, rel.tol=1E-8)$value), 1, Inf, rel.tol=1E-9)
(digamma(1-(q+1)/(2*n)) - digamma(1/2-(q+1)/(2*n)) +
	+ digamma(1-(p+1)/(2*n)) - digamma(1/2-(p+1)/(2*n))) / (2*n*(n-2-p-q));

# Alternative: I( 1 / (x^p * y^q * (x + y)) )
p = 1.25; q = 1.55;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (x^p * y^q * (x + y)), 1, Inf, rel.tol=1E-13)$value), 1, Inf, rel.tol=1E-13)
# Numerical issues:
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (x^p * y^q * (x + y)), 1, Inf, rel.tol=1E-6)$value), 1, Inf, rel.tol=1E-6)
(digamma((q+1)/2) - digamma(q/2) +
	+ digamma((p+1)/2) - digamma(p/2)) / (2*(p+q-1));


# Variant: Pow = 2
p = 1.45; q = 1.55;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (x^p * y^q * (x + y)^2), 1, Inf, rel.tol=1E-6)$value), 1, Inf, rel.tol=1E-6)
pi / sin(pi*q) - (digamma(1-q/2) - digamma((-q+1)/2)) / 2 +
	- (digamma((q+1)/2) - digamma(q/2) + digamma(1+p/2) - digamma((p+1)/2)) * p / (2*(p+q));
# Identical:
pi / sin(pi*p) - (digamma(1-p/2) - digamma((-p+1)/2)) / 2 +
	- (digamma((p+1)/2) - digamma(p/2) + digamma(1+q/2) - digamma((q+1)/2)) * q / (2*(p+q));
# TODO: (p * ... + q * ...) / (p+q);


### Simpler Cases:

### I( x^p / (x^n + y^n) )
n = 5; p = 0.235;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p / (x^n + y^n), 1, Inf, rel.tol=1E-13)$value), 1, Inf, rel.tol=1E-13)
# Numerical issues:
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p / (x^n + y^n), 1, Inf, rel.tol=1E-8)$value), 1, Inf, rel.tol=1E-9)
(digamma(1-1/(2*n)) - digamma(1/2-1/(2*n)) +
	+ digamma(1-(p+1)/(2*n)) - digamma(1/2-(p+1)/(2*n))) / (2*n*(n-2-p));


### I( 1 / (x^n + y^n) )
n = 7.25; # sqrt(...) behaves very badly!
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (x^n + y^n), 1, Inf, rel.tol=1E-13)$value), 1, Inf, rel.tol=1E-13)
(digamma(1-1/(2*n)) - digamma(1/2-1/(2*n))) / (n*(n-2));


### I( 1 / (x^3 + y^3) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (x^3 + y^3), 1, Inf, rel.tol=1E-13)$value), 1, Inf, rel.tol=1E-13)
(digamma(5/6) - digamma(1/3)) / 3;

### I( 1 / (x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (x^4 + y^4), 1, Inf, rel.tol=1E-13)$value), 1, Inf, rel.tol=1E-13)
(digamma(7/8) - digamma(3/8)) / 8;

### Coeff: x

### I( x / (x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x / (x^4 + y^4), 1, Inf, rel.tol=1E-13)$value), 1, Inf, rel.tol=1E-13)
(digamma(7/8) - digamma(3/8) + pi) / 8;

### I( x / (x^5 + y^5) )
n = 5;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x / (x^n + y^n), 1, Inf, rel.tol=1E-13)$value), 1, Inf, rel.tol=1E-13)
(digamma(1-1/(2*n)) - digamma(1/2-1/(2*n)) +
	+ digamma(1-2/(2*n)) - digamma(1/2-2/(2*n))) / (2*n*(n-3));

### I( x*y / (x^5 + y^5) )
n = 5;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x*y / (x^n + y^n), 1, Inf, rel.tol=1E-13)$value), 1, Inf, rel.tol=1E-13)
(digamma(1-1/n) - digamma(1/2-1/n)) / (n*(n-4));


########################

### on [0, 1] x [1, Inf]

### Gen: I( x^p * y^q / (x^n + y^n) )
n = 7; p = 2; q = 1/2;
# n = sqrt(11); p = sqrt(3); q = 1/3;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p * y^q / (x^n + y^n), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(digamma(1/2-(p+1)/(2*n)) - digamma(1-(p+1)/(2*n)) - digamma((q+1)/(2*n)) + digamma((n+q+1)/(2*n))) / (2*n*(n-p-q-2));


### Gen: I( x^p / (x^n + y^n) )
n = 7; p = 2;
# n = sqrt(11); p = sqrt(3); # n = 11/3; p = sqrt(2);
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p / (x^n + y^n), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(digamma(1/2-(p+1)/(2*n)) - digamma(1-(p+1)/(2*n)) - digamma(1/(2*n)) + digamma((n+1)/(2*n))) / (2*n*(n-p-2));

### Gen: I( 1 / (x^n + y^n) )
n = 5; # n = pi^2;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (x^n + y^n), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(digamma(1/2-1/(2*n)) - digamma(1-1/(2*n)) - digamma(1/(2*n)) + digamma((n+1)/(2*n))) / (2*n*(n-2));


### Pow = 3

### I( 1 / (x^3 + y^3) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (x^3 + y^3), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
log(2) * 2/3;

### I( x / (x^3 + y^3) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x / (x^3 + y^3), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(pracma::psi(1, 1/6) - pracma::psi(1, 2/3)) / 36;

### Pow = 4

### I( 1 / (x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (x^4 + y^4), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
log(1 + sqrt(2)) * sqrt(2) / 4;

### I( x / (x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x / (x^4 + y^4), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(digamma(5/8) - digamma(1/8) - pi) / 8;

### I( y / (x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	y / (x^4 + y^4), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(digamma(3/8) - digamma(7/8) + pi) / 8;

### I( y^2 / (x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	y^2 / (x^4 + y^4), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(pracma::psi(1, 3/8) - pracma::psi(1, 7/8)) / 64;

### I( y^3 / (x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	y^3 / (x^4 + y^4), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(digamma(7/8) - digamma(3/8)) / 8 - log(2)/4;

### I( x*y^2 / (x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x*y^2 / (x^4 + y^4), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(digamma(3/8) - digamma(7/8) + pi) / 8;

### I( x^2*y^2 / (x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^2*y^2 / (x^4 + y^4), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
log(1 + sqrt(2)) * sqrt(2) / 4;
(digamma(3/8) - digamma(1/8) - pi) / 8;

 
### I( 1 / (x^5 + y^5) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (x^5 + y^5), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(digamma(4/10) - digamma(9/10) - digamma(1/10) + digamma(6/10)) / 30;

### I( x / (x^5 + y^5) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x / (x^5 + y^5), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(2*digamma(3/5) - digamma(1/5) - digamma(4/5)) / 10;

### I( y / (x^5 + y^5) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	y / (x^5 + y^5), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(2*digamma(2/5) - digamma(1/5) - digamma(4/5)) / 10;

### I( x^2 / (x^5 + y^5) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^2 / (x^5 + y^5), 1, Inf, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
(digamma(2/10) - digamma(7/10) - digamma(1/10) + digamma(6/10)) / 10;


#######################
#######################

### Simple: on [0, Inf]

### I( x^p * y^q / (1 + x^n + y^n)^k )
p = 0.35; q = 0.15;
n = 5; k = 2.125;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p * y^q / (1 + x^n + y^n)^k, 0, Inf, rel.tol=1E-13)$value), 0, Inf, rel.tol=1E-13)
# Numeric issues:
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p * y^q / (1 + x^n + y^n)^k, 0, Inf, rel.tol=1E-10)$value), 0, 1, rel.tol=1E-10)$value +
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p * y^q / (1 + x^n + y^n)^k, 0, Inf, rel.tol=1E-8)$value), 1, Inf, rel.tol=1E-8)$value;
beta((p+1)/n, (q+1)/n) * beta((p+q+2)/n, k-(p+q+2)/n) / n^2;


### I( x^p / (1 + x^n + y^n) )
p = 0.35; n = 5;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p / (1 + x^n + y^n), 0, Inf, rel.tol=1E-13)$value), 0, Inf, rel.tol=1E-13)
# Numeric issues:
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p / (1 + x^n + y^n), 0, Inf, rel.tol=1E-10)$value), 0, 1, rel.tol=1E-10)$value +
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p / (1 + x^n + y^n), 0, Inf, rel.tol=1E-8)$value), 1, Inf, rel.tol=1E-8)$value;
beta(1/n, (p+1)/n) * beta((p+2)/n, 1-(p+2)/n) / n^2;


### I( x^p * y^q / (1 + x^n + y^n) )
p = 0.35; q = 0.15; n = 5;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p * y^q / (1 + x^n + y^n), 0, Inf, rel.tol=1E-13)$value), 0, Inf, rel.tol=1E-13)
# Numeric issues:
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p * y^q / (1 + x^n + y^n), 0, Inf, rel.tol=1E-10)$value), 0, 1, rel.tol=1E-10)$value +
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^p * y^q / (1 + x^n + y^n), 0, Inf, rel.tol=1E-8)$value), 1, Inf, rel.tol=1E-8)$value;
beta((p+1)/n, (q+1)/n) * beta((p+q+2)/n, 1-(p+q+2)/n) / n^2;


### I( 1 / (1 + x^3 + y^3) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (1 + x^3 + y^3), 0, Inf, rel.tol=1E-13)$value), 0, Inf, rel.tol=1E-13)
gamma(1/3)^3 / 9;


### I( 1 / (1 + x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (1 + x^4 + y^4), 0, Inf, rel.tol=1E-13)$value), 0, Inf, rel.tol=1E-13)
gamma(1/4)^2 * gamma(1/2) / 16;


### I( 1 / (1 + x^n + y^n) )
n = 5;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (1 + x^n + y^n), 0, Inf, rel.tol=1E-10)$value), 0, Inf, rel.tol=1E-10)
beta(1/n, 1/n) * beta(2/n, 1-2/n) / n^2;

# Note: takes long;
# library(Rmpfr)
FUN = \(x, y, n) {
	x = mpfr(x, 160); y = mpfr(y, 160);
	as.numeric(1 / (1 + x^n + y^n));
}
n = sqrt(15); # sqrt() behaves very badly;
# upper = Inf; # done by splitting y over [0,1] & [1, 10^5];
integrate(\(x) sapply(x, \(y) integrate(FUN, 0, Inf, y=y, n=n,
	rel.tol=1E-7)$value), 0, 10^5, rel.tol=1E-7)
beta(1/n, 1/n) * beta(2/n, 1-2/n) / n^2;


### w. Coeff:

### I( x / (1 + x^n + y^n) )
n = 5.25; # behaves very badly w. most other values;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x / (1 + x^n + y^n), 0, Inf, rel.tol=1E-13)$value), 0, Inf, rel.tol=1E-13)
beta(1/n, 2/n) * beta(3/n, 1-3/n) / n^2;

### I( x / (1 + x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x / (1 + x^4 + y^4), 0, Inf, rel.tol=1E-13)$value), 0, Inf, rel.tol=1E-13)
gamma(1/4)^2 * gamma(1/2) / 16;

### I( x / (1 + x^5 + y^5) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x / (1 + x^5 + y^5), 0, Inf, rel.tol=1E-13)$value), 0, Inf, rel.tol=1E-13)
beta(1/5, 2/5) * beta(2/5, 3/5) / 25;


################

### on [0, 1]^2

### I( 1 / (1 + x^3 + y^3) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (1 + x^3 + y^3), 0, 1, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
gamma(1/3)^3 / 27;

### I( x*y / (1 + x^3 + y^3) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x*y / (1 + x^3 + y^3), 0, 1, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
# TODO

### I( x^3 / (1 + x^3 + y^3) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^3 / (1 + x^3 + y^3), 0, 1, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
1/2 - gamma(1/3)^3 / (2*27);


### Pow = 4

### I( 1 / (1 + x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	1 / (1 + x^4 + y^4), 0, 1, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
# TODO


### I( x / (1 + x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x / (1 + x^4 + y^4), 0, 1, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
# TODO


### I( x^2 / (1 + x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	x^2 / (1 + x^4 + y^4), 0, 1, rel.tol=1E-13)$value), 0, 1, rel.tol=1E-13)
# TODO


###################
###################

### Exp on [0, Inf]

### I( (1 - exp(-x^n-y^n)) / (x^n + y^n) )
n = 3.75; # n = 3.92; # n = 4.75;
# n = 5;
integrate(\(x) sapply(x, \(y) integrate(\(x)
	(1 - exp(-x^n-y^n)) / (x^n + y^n), 0, Inf, rel.tol=1E-6)$value), 0, Inf, rel.tol=1E-7)
gamma(1/n)^2 / (n*(n-2));

### I( (1 - exp(-x^3-y^3)) / (x^3 + y^3) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	(1 - exp(-x^3-y^3)) / (x^3 + y^3), 0, Inf, rel.tol=1E-11)$value), 0, Inf, rel.tol=1E-12)
gamma(1/3)^2 / 3;

### I( (1 - exp(-x^4-y^4)) / (x^4 + y^4) )
integrate(\(x) sapply(x, \(y) integrate(\(x)
	(1 - exp(-x^4-y^4)) / (x^4 + y^4), 0, Inf, rel.tol=1E-7)$value), 0, Inf, rel.tol=1E-7)
gamma(1/4)^2 / 8;

