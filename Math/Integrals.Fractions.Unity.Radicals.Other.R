#####################
##
## Leonard Mada
## [the one and only]
##
## Polynomial Radicals:
## Other Types


### Note:
# - Basic types are in file:
#   Integrals.Fractions.Unity.Radicals.R;


####################

### Helper Constants
Euler   = 0.577215664901532860606512090;
Catalan = 0.915965594177219015054603514;

### Helper Functions

### I( 1 / (sin(x) + a) )
# - evaluated at x;
# - see file: Integrals.Trig.Fractions.R;
int.sinfr = function(x, a, sg = NULL) {
	if(a == 1) {
		r = 2*sin(x/2) / (sin(x/2) + cos(x/2));
		return(diff(r));
	}
	# with fractions; alternative: atan;
	a.inv = 1/a; a.sqi = sqrt(as.complex(1 - a.inv^2));
	r.atn = atan((tan(x/2) + a.inv) / a.sqi);
	r = 2*a.inv / a.sqi * diff(r.atn);
	return(r);
}

##########################
##########################

### I( sqrt(sqrt(1 + x^4) + 1) )
# Maths 505: A deceivingly tough integral
# https://www.youtube.com/watch?v=nGx8j7-KHxI
# Subst: x = sqrt(tan(x));

### I( sqrt(sqrt(1 + x^4) + 1) )
integrate(\(x) sqrt(sqrt(x^4 + 1) + 1), 0, 1)
integrate(\(x) (1 + x^4) / (1 - x^4)^2 * 2, 0, sqrt(tan(pi/8)))
integrate(\(x) 1/(1-x^2)^2 + 1/(1+x^2)^2, 0, sqrt(tan(pi/8)))
z = sqrt(tan(pi/8))
z/(1-z^4) + atan(z)/2 + log((1+z)/(1-z)) / 4
z/(1-z^4) + atan(z)/2 + atan(1i*z) / 2i


### I( sqrt(sqrt(1 + x^4) - 1) )
integrate(\(x) sqrt(sqrt(x^4 + 1) - 1), 0, 1)
integrate(\(x) sqrt((1-cos(x))/sin(x)) / cos(x)^2 / 2, 0, pi/4)
integrate(\(x) sqrt(sin(x/2)/cos(x/2)) / cos(x)^2 / 2, 0, pi/4)
integrate(\(x) 2 * x^2 * (1 + x^4)/(1-x^4)^2, 0, sqrt(tan(pi/8)))
integrate(\(x) x^2/(1-x^2)^2 + 1/(1+x^2) - 1/(1+x^2)^2, 0, sqrt(tan(pi/8)))
z = sqrt(tan(pi/8))
z^3/(1-z^4) + atan(z)/2 - atan(1i*z) / 2i


###
integrate(\(x) sqrt(sqrt(x^4 + 1) + x^2), 0, 1)
z = sqrt(tan(pi/8))
(z/(1-z^2) + atan(z)) / sqrt(2)

###
integrate(\(x) sqrt(sqrt(x^4 + 1) - x^2), 0, 1)
z = sqrt(tan(pi/8))
(z/(1+z^2) + atan(1i*z) / 1i) / sqrt(2)


### Gen:

###
b = sqrt(3);
integrate(\(x) sqrt(sqrt(x^4 + b^4) + b^2), 0, 1)
integrate(\(x) sqrt(sqrt(x^4 + 1) + 1) * b^2, 0, 1/b)
z = sqrt(tan(atan(1/b^2)/2))
b^2 * (z/(1-z^4) + atan(z)/2 + atan(1i*z) / 2i)

###
integrate(\(x) sqrt(sqrt(x^4 + b^4) - b^2), 0, 1)
z = sqrt(tan(atan(1/b^2)/2))
b^2 * (z^3/(1-z^4) + atan(z)/2 - atan(1i*z) / 2i);


##############

### Pow 2/3

### I( (sqrt(x^6 + 1) + 1)^(2/3) )
integrate(\(x) (sqrt(x^6 + 1) + 1)^(2/3), 0, 1)
integrate(\(x) 1/3 * (cos(x/2)/sin(x/2))^(2/3) / cos(x)^2, 0, pi/4)
integrate(\(x) 2/3 * x^(-2/3) * (1 + 4*x^2/(1-x^2)^2) / (1+x^2), 0, tan(pi/8))
integrate(\(x) 2/3 * x^(-2/3) * (1+x^2) / (1-x^2)^2, 0, tan(pi/8))
integrate(\(x) 2 * (1+x^6) / (1-x^6)^2, 0, (tan(pi/8))^(1/3))
z = (tan(pi/8))^(1/3);
integrate(\(x) 2/3 /(1-x^3) + 2/3 /(1+x^3), 0, z)$value +
	+ 2/3 * z / (1-z^6);
1/9 * (log(z^2+z+1) + 2*sqrt(3)*atan((2*z+1)/sqrt(3)) - 4i*atan(1i*z) +
	- log(z^2-z+1) + 2*sqrt(3)*atan((2*z-1)/sqrt(3)) ) +
	+ 2/3 * z / (1-z^6);
1/9 * (log(z^2+z+1) - log(z^2-z+1) +
	+ 2*sqrt(3) * atan(sqrt(3)*z / (1 - z^2)) - 4i*atan(1i*z) ) +
	+ 2/3 * z / (1-z^6);


### I( (sqrt(x^6 + 1) - 1)^(2/3) )
integrate(\(x) (sqrt(x^6 + 1) - 1)^(2/3), 0, 1)
integrate(\(x) 1/3 * (sin(x/2)/cos(x/2))^(2/3) / cos(x)^2, 0, pi/4)
integrate(\(x) 2/3 * x^(2/3) * (1 + 4*x^2/(1-x^2)^2) / (1+x^2), 0, tan(pi/8))
integrate(\(x) 2/3 * x^(2/3) * (1+x^2) / (1-x^2)^2, 0, tan(pi/8))
integrate(\(x) 2 * x^4 * (1+x^6) / (1-x^6)^2, 0, (tan(pi/8))^(1/3))
z = (tan(pi/8))^(1/3);
integrate(\(x) 2/3 * x/(1+x^3) - 2/3 * x/(1-x^3), 0, up)$value +
	+ diff(x^2/(1-x^3) - x^2/(1+x^3)) / 3;
# TODO


### Gen:
b = sqrt(5)
integrate(\(x) (sqrt(x^6 + b^6) + b^3)^(2/3), 0, 1)
z = (tan(atan(1/b^3)/2))^(1/3);
b^3 / 9 * (log(z^2+z+1) - log(z^2-z+1) + 6*z / (1-z^6) +
	+ 2*sqrt(3) * atan(sqrt(3)*z / (1 - z^2)) - 4i*atan(1i*z) );


### Derivation:

# Fraction Decomposition
up = (tan(pi/8))^(1/3);
integrate(\(x) 2 * (1+x^6) / (1-x^6)^2, 0, up)
integrate(\(x) -2/(1-x^6) + 4 / (1-x^6)^2, 0, up)
integrate(\(x) -2/(1-x^6) + (1/(1-x^3) + 1/(1+x^3))^2, 0, up)
integrate(\(x) 1/(1-x^3)^2 + 1/(1+x^3)^2, 0, up)
# =>
x = c(0,up);
integrate(\(x) 2/3 /(1-x^3) + 2/3 /(1+x^3), 0, up)$value +
	+ diff(x/(1-x^3) + x/(1+x^3)) / 3;

# Fraction 2:
up = (tan(pi/8))^(1/3);
integrate(\(x) 2 * x^4 * (1+x^6) / (1-x^6)^2, 0, up)
integrate(\(x) x^4/(1-x^3)^2 + x^4/(1+x^3)^2, 0, up)
integrate(\(x) x/(1+x^3) - x/(1-x^3) + x/(1-x^3)^2 - x/(1+x^3)^2, 0, up)
# =>
x = c(0,up);
integrate(\(x) 2/3 * x/(1+x^3) - 2/3 * x/(1-x^3), 0, up)$value +
	+ diff(x^2/(1-x^3) - x^2/(1+x^3)) / 3;


# Integration by Parts:
x = c(0,up);
integrate(\(x) 1/(1-x^3), 0, up)
diff(x/(1-x^3)) - integrate(\(x) 3*x^3/(1-x^3)^2, 0, up)$value
diff(x/(1-x^3)) + integrate(\(x) 3/(1-x^3) - 3/(1-x^3)^2, 0, up)$value

#
integrate(\(x) 1/(1+x^3), 0, up)
diff(x/(1+x^3)) + integrate(\(x) 3*x^3/(1+x^3)^2, 0, up)$value
diff(x/(1+x^3)) + integrate(\(x) 3/(1+x^3) - 3/(1+x^3)^2, 0, up)$value


#################
#################

### Fractions


### Power = 3

### I( sqrt(1-x) / (x^3+1) )
integrate(\(x) sqrt(1-x) / (x^3+1), 0, 1, rel.tol=1E-13)
integrate(\(x) 2*x^2 / ((1-x^2)^3+1), 0, 1, rel.tol=1E-13)
integrate(\(x) 2/3 * x^2 * (1/ ((1-x^2)+1) +
	- (1-x^2 - 2)/ ((1-x^2)^2-(1-x^2)+1)), 0, 1, rel.tol=1E-13);
integrate(\(x) 2/3 * (2/ (2-x^2) - 1 +
	+ x^2*(x^2 + 1)/ ((1-x^2)^2-(1-x^2)+1)), 0, 1, rel.tol=1E-13);
integrate(\(x) 4/3 / (2-x^2) - 2/3 + 2*sqrt(3)/9 *
	x^2*(x^2+1) * Im(1/(x^2 - 1/2-sin(2*pi/3)*1i) - 1/(x^2 - 1/2+sin(2*pi/3)*1i)), 0, 1);
integrate(\(x) 4/3 / (2-x^2) + 2*sqrt(3)/9 *
	Im((1/2+sin(2*pi/3)*1i)*(3/2+sin(2*pi/3)*1i)/(x^2 - 1/2-sin(2*pi/3)*1i) +
	- (1/2-sin(2*pi/3)*1i)*(3/2-sin(2*pi/3)*1i)/(x^2 - 1/2+sin(2*pi/3)*1i)), 0, 1);
integrate(\(x) sqrt(2)/3 * log((sqrt(2)+1)/(sqrt(2)-1)) + 2*sqrt(3)/9 *
	Im(exp(1i*pi/3)*(3/2+sin(2*pi/3)*1i)/(x^2 - exp(1i*pi/3)) +
	- exp(-1i*pi/3)*(3/2-sin(2*pi/3)*1i)/(x^2 - exp(-1i*pi/3))), 0, 1);
integrate(\(x) sqrt(2)/3 * log((sqrt(2)+1)/(sqrt(2)-1)) + sqrt(3)/9 *
	Im(exp(1i*pi/6)*(3/2+sin(2*pi/3)*1i) * (1/(x - exp(1i*pi/6)) - 1/(x + exp(1i*pi/6))) +
	- exp(-1i*pi/6)*(3/2-sin(2*pi/3)*1i) * (1/(x - exp(-1i*pi/6)) - 1/(x + exp(-1i*pi/6)))), 0, 1);
sqrt(2)/3 * log((sqrt(2)+1)/(sqrt(2)-1)) + sqrt(3)/9 * Im(
	+ exp(pi*1i/6)*(3/2+sin(2*pi/3)*1i)  * log(-(1 - exp(1i*pi/6)) / (1 + exp(1i*pi/6))) +
	- exp(-pi*1i/6)*(3/2-sin(2*pi/3)*1i) * log(-(1 - exp(-1i*pi/6)) / (1 + exp(-1i*pi/6))) );
sqrt(2)/3 * log((sqrt(2)+1)/(sqrt(2)-1)) + pi/6 + sqrt(3)/3 * Re(
	log(-(1 - exp(1i*pi/6)) / (1 + exp(1i*pi/6))) );
sqrt(2)/3 * log((sqrt(2)+1)/(sqrt(2)-1)) + pi/6 - 2*sqrt(3)/3 * log(2*sin(5*pi/12));


### I( x * sqrt(1-x) / (x^3+1) )
integrate(\(x) x * sqrt(1-x) / (x^3+1), 0, 1, rel.tol=1E-13)
integrate(\(x) 2*x^2*(1-x^2) / ((1-x^2)^3+1), 0, 1, rel.tol=1E-13)
integrate(\(x)  4/3 - 4/3 / (2-x^2) - 2*sqrt(3)/9 * (x^2-1) *
	Im(exp(1i*pi/3)*(3/2+sin(2*pi/3)*1i)/(x^2 - exp(1i*pi/3)) +
	- exp(-1i*pi/3)*(3/2-sin(2*pi/3)*1i)/(x^2 - exp(-1i*pi/3))), 0, 1);
integrate(\(x) 4/3 / (x^2-2) - 2*sqrt(3)/9 *
	Im(exp(1i*pi/3)*(3/2+sin(2*pi/3)*1i)*(exp(1i*pi/3)-1)/(x^2 - exp(1i*pi/3)) +
	- exp(-1i*pi/3)*(3/2-sin(2*pi/3)*1i)*(exp(-1i*pi/3)-1)/(x^2 - exp(-1i*pi/3))), 0, 1);
sqrt(2)/3 * log((sqrt(2)-1)/(sqrt(2)+1)) - sqrt(3)/9 *
	Im(exp(1i*pi/6)*(3/2+sin(2*pi/3)*1i)*(exp(1i*pi/3)-1)  * log(-(1 - exp(1i*pi/6)) / (1 + exp(1i*pi/6))) +
	- exp(-1i*pi/6)*(3/2-sin(2*pi/3)*1i)*(exp(-1i*pi/3)-1) * log(-(1 - exp(-1i*pi/6)) / (1 + exp(-1i*pi/6))) );
sqrt(2)/3 * log((sqrt(2)-1)/(sqrt(2)+1)) + pi/3;


### I( x^2 * sqrt(1-x) / (x^3+1) )
integrate(\(x) x^2 * sqrt(1-x) / (x^3+1), 0, 1, rel.tol=1E-13)
integrate(\(x) 2*x^2*(1-x^2)^2 / ((1-x^2)^3+1), 0, 1, rel.tol=1E-13)
integrate(\(x) -4/3 - 4/3 / (x^2-2) - 2*sqrt(3)/9 * (1-x^2) *
	Im(exp(1i*pi/3)*(3/2+sin(2*pi/3)*1i)*(exp(1i*pi/3)-1)/(x^2 - exp(1i*pi/3)) +
	- exp(-1i*pi/3)*(3/2-sin(2*pi/3)*1i)*(exp(-1i*pi/3)-1)/(x^2 - exp(-1i*pi/3))), 0, 1);
integrate(\(x) -2 - 4/3 / (x^2-2) + 2*sqrt(3)/9 *
	Im(exp(1i*pi/3)*(3/2+sin(2*pi/3)*1i)*(exp(1i*pi/3)-1)^2/(x^2 - exp(1i*pi/3)) +
	- exp(-1i*pi/3)*(3/2-sin(2*pi/3)*1i)*(exp(-1i*pi/3)-1)^2/(x^2 - exp(-1i*pi/3))), 0, 1);
-2 - sqrt(2)/3 * log((sqrt(2)-1)/(sqrt(2)+1)) + sqrt(3)/9 *
	Im(exp(1i*pi/6)*(3/2+sin(2*pi/3)*1i)*(exp(1i*pi/3)-1)^2  * log(-(1 - exp(1i*pi/6)) / (1 + exp(1i*pi/6))) +
	- exp(-1i*pi/6)*(3/2-sin(2*pi/3)*1i)*(exp(-1i*pi/3)-1)^2 * log(-(1 - exp(-1i*pi/6)) / (1 + exp(-1i*pi/6))) );
pi/6 - 2 - sqrt(2)/3 * log((sqrt(2)-1)/(sqrt(2)+1)) + 2*sqrt(3)/3 * log(2*sin(5*pi/12));


### I( sqrt(1-x^2) / (x^3+1) )
integrate(\(x) sqrt(1-x^2) / (x^3+1), 0, 1, rel.tol=1E-13)
integrate(\(x) cos(x)^2 / (sin(x)^3+1), 0, pi/2, rel.tol=1E-13)
integrate(\(x) cos(x)^2 * (1/(sin(x)+1) - (sin(x)-2)/(sin(x)^2-sin(x)+1)) / 3, 0, pi/2, rel.tol=1E-13)
integrate(\(x) 1/3 - sin(x)/3 - cos(x)^2 * (sin(x)-2)/(sin(x)^2-sin(x)+1) / 3, 0, pi/2, rel.tol=1E-13)
integrate(\(x) (1 - sin(x)) / (sin(x)^2-sin(x)+1), 0, pi/2);
integrate(\(x) 1/2/sin(pi/3) * (1 - sin(x)) * Im(1/(sin(x) - exp(1i*pi/3)) - 1/(sin(x) - exp(-1i*pi/3))), 0, pi/2);
integrate(\(x) -1/2/sin(pi/3) * Im((exp(1i*pi/3)-1)/(sin(x) - exp(1i*pi/3)) +
	- (exp(-1i*pi/3)-1)/(sin(x) - exp(-1i*pi/3))), 0, pi/2);
Im( + (exp(1i*pi/3)-1) * int.sinfr(c(pi/2,0), - exp(1i*pi/3)) +
	- (exp(-1i*pi/3)-1) * int.sinfr(c(pi/2,0), - exp(-1i*pi/3)) ) / sin(pi/3) / 2;

# TODO: simplify;


### I( x * sqrt(1-x^2) / (x^3+1) )
integrate(\(x) x * sqrt(1-x^2) / (x^3+1), 0, 1, rel.tol=1E-13)
integrate(\(x) sin(x) * cos(x)^2 / (sin(x)^3+1), 0, pi/2, rel.tol=1E-13)
integrate(\(x) -1/2/sin(pi/3) * sin(x) * Im((exp(1i*pi/3)-1)/(sin(x) - exp(1i*pi/3)) +
	- (exp(-1i*pi/3)-1)/(sin(x) - exp(-1i*pi/3))), 0, pi/2);
integrate(\(x) -1 - 1/2/sin(pi/3) * Im(
	+ (exp(1i*pi/3)-1)*exp(1i*pi/3)   / (sin(x) - exp(1i*pi/3)) +
	- (exp(-1i*pi/3)-1)*exp(-1i*pi/3) / (sin(x) - exp(-1i*pi/3))), 0, pi/2);
Im( + exp(1i*pi/3)*(exp(1i*pi/3)-1)   * int.sinfr(c(pi/2,0), - exp(1i*pi/3)) +
	- exp(-1i*pi/3)*(exp(-1i*pi/3)-1) * int.sinfr(c(pi/2,0), - exp(-1i*pi/3)) ) / sin(pi/3) / 2 - pi/2;


### Power = 4

### I( sqrt(1-x^2) / (x^4+1) )
integrate(\(x) sqrt(1-x^2) / (x^4+1), 0, 1, rel.tol=1E-13)
pi / cos(pi/8) * 2^(3/4) / 8;

### I( x^2 * sqrt(1-x^2) / (x^4+1) )
integrate(\(x) x^2 * sqrt(1-x^2) / (x^4+1), 0, 1, rel.tol=1E-13)
pi * sin(3*pi/8) * 2^(1/4) / 2 - pi/2;


### I( sqrt(1-x) / (x^4+1) )
integrate(\(x) sqrt(1-x) / (x^4+1), 0, 1, rel.tol=1E-13)
integrate(\(x) 2*x^2 / ((1-x^2)^4+1), 0, 1, rel.tol=1E-13)
integrate(\(x) x^2 * Im(1/ ((1-x^2)^2-1i) - 1/ ((1-x^2)^2+1i)), 0, 1, rel.tol=1E-13)
integrate(\(x) x^2 * Im((1/ (1-x^2-exp(pi*1i/4)) - 1/(1-x^2+exp(pi*1i/4))) / (2*exp(pi*1i/4)) +
	- (1/(1-x^2-exp(pi*3i/4)) - 1/(1-x^2+exp(pi*3i/4))) / (2*exp(pi*3i/4))), 0, 1);
integrate(\(x) 1/2 * Im(((exp(-pi*1i/4)-1)/(1-x^2-exp(pi*1i/4)) - (exp(-pi*1i/4)+1)/(1-x^2+exp(pi*1i/4))) +
	- ((exp(-pi*3i/4)-1)/(1-x^2-exp(pi*3i/4)) - (exp(-pi*3i/4)+1)/(1-x^2+exp(pi*3i/4)))), 0, 1);
integrate(\(x) Im(((exp(-pi*1i/4)-1)/(1-x^2-exp(pi*1i/4)) - (exp(-pi*1i/4)+1)/(1-x^2+exp(pi*1i/4)))), 0, 1);
integrate(\(x) sqrt(2)/2 * Im((1-sqrt(2)-1i)/(1-x^2-exp(pi*1i/4)) +
	- (1+sqrt(2)-1i)/(1-x^2+exp(pi*1i/4))), 0, 1);
sqrt(2)/2 * Im((1-sqrt(2)-1i)/sqrt(1-exp(pi*1i/4)) * log((sqrt(1-exp(pi*1i/4)) + 1) / sqrt(1-exp(pi*1i/4) - 1)) +
	- (1+sqrt(2)-1i)/sqrt(1+exp(pi*1i/4)) * log((sqrt(1+exp(pi*1i/4)) + 1) / sqrt(1+exp(pi*1i/4) - 1)));

# TODO: simplify;


### I( x * sqrt(1-x) / (x^4+1) )
integrate(\(x) x * sqrt(1-x) / (x^4+1), 0, 1, rel.tol=1E-13)
integrate(\(x) 2*x^2 * (1-x^2) / ((1-x^2)^4+1), 0, 1, rel.tol=1E-13)
integrate(\(x) sqrt(2)/2 * (1-x^2) * Im((1-sqrt(2)-1i)/(1-x^2-exp(pi*1i/4)) +
	- (1+sqrt(2)-1i)/(1-x^2+exp(pi*1i/4))), 0, 1);
integrate(\(x) sqrt(2)/2 * Im((1-sqrt(2)-1i)*exp(pi*1i/4)/(1-x^2-exp(pi*1i/4)) +
	+ (1+sqrt(2)-1i)*exp(pi*1i/4)/(1-x^2+exp(pi*1i/4))), 0, 1);
integrate(\(x) 1/2 * Im((1+1i)*(1-sqrt(2)-1i)/(1-x^2-exp(pi*1i/4)) +
	+ (1+1i)*(1+sqrt(2)-1i)/(1-x^2+exp(pi*1i/4))), 0, 1);
Im((1+1i)/2 *
	((1-sqrt(2)-1i)/sqrt(1-exp(pi*1i/4)) * log((sqrt(1-exp(pi*1i/4)) + 1) / sqrt(1-exp(pi*1i/4) - 1)) +
	+ (1+sqrt(2)-1i)/sqrt(1+exp(pi*1i/4)) * log((sqrt(1+exp(pi*1i/4)) + 1) / sqrt(1+exp(pi*1i/4) - 1))));


#######################
#######################

### SQRT: Higher Powers


### I( 1/x * sqrt(1-x^4) / (x^4+1) )
integrate(\(x) 1/x - 1/x * sqrt(1-x^3) / (x^3+1), 0, 1, rel.tol=1E-13)
(sqrt(2) * log(1+sqrt(2)) - log(2)) * 2/3;


### Pow = 4

### I( sqrt(1-x^4) / (x^4+1) )
integrate(\(x) sqrt(1-x^4) / (x^4+1), 0, 1, rel.tol=1E-13)
pi/4;


### I( x^2 * sqrt(1-x^4) / (x^4+1) )
integrate(\(x) x^2 * sqrt(1-x^4) / (x^4+1), 0, 1, rel.tol=1E-13)
pi/4 - gamma(3/4)^2 / gamma(1/2) * sqrt(2)/2;


### I( 1/x * sqrt(1-x^4) / (x^4+1) )
integrate(\(x) 1/x - 1/x * sqrt(1-x^4) / (x^4+1), 0, 1, rel.tol=1E-13)
sqrt(2)/2 * log(1+sqrt(2)) - log(2)/2;

