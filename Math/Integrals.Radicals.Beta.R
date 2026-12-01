

####################

### Helper Constants
Euler   = 0.577215664901532860606512090;
Catalan = 0.915965594177219015054603514;


####################
####################

### Simple Radicals:
### Quasi-Beta on [0, 1/2]

### Gen: I( x^(-1/n) * (1-x)^(-1/n) ) on [0, 1/2]
n = pi;
integrate(\(x) x^(-1/n) * (1-x)^(-1/n), 0, 1/2)
beta(1/2, 1-1/n) / 2^(2 - 2/n);

### on [1/2, 1]
integrate(\(x) x^(-1/n) * (1-x)^(-1/n), 1/2, 1)
beta(1-1/n, 1-1/n) - beta(1/2, 1-1/n) / 2^(2 - 2/n);


### Individual Cases:

###
integrate(\(x) x^(-1/3) * (1-x)^(-1/3), 0, 1/2)
beta(1/2, 2/3) / 2^(4/3);

###
integrate(\(x) x^(-1/4) * (1-x)^(-1/4), 0, 1/2)
beta(1/2, 3/4) / 2^(3/2);

###
integrate(\(x) x^(-1/5) * (1-x)^(-1/5), 0, 1/2)
beta(1/2, 4/5) / 2^(1 + 3/5);


### Derivation:
integrate(\(x) x^(-1/3) * (1-x)^(-1/3), 0, 1/2)
integrate(\(x) (x - x^2)^(-1/3), 0, 1/2)
integrate(\(x) (1/4 - (x - 1/2)^2)^(-1/3), 0, 1/2)
integrate(\(x) (1/4 - x^2)^(-1/3), -1/2, 0)
integrate(\(x) 2^(2/3-1) * (1 - x^2)^(-1/3), 0, 1)
beta(1/2, 2/3) / 2^(4/3);


####################
####################


### I( (1-x)^(-2/3) / x ) on [1/2, 1]
integrate(\(x) (1-x)^(1/3-1) / x, 1/2, 1)
integrate(\(x) 3 / (x^3 + 1)^(1/3), 0, 1)
- (digamma(1/3) + Euler) + 3/2 * log((2^(2/3) + 2^(1/3) + 1)/3) +
	- sqrt(3) * atan(1/sqrt(3) * (2^(1/3) - 1) / (2^(1/3) + 1));
# on [0, 1/2]
# Note: extra log(2);
integrate(\(x) (1-x)^(1/3-1) / x - 1/x, 0, 1/2)
log(2) - 3/2 * log((2^(2/3) + 2^(1/3) + 1)/3) +
	+ sqrt(3) * atan(1/sqrt(3) * (2^(1/3) - 1) / (2^(1/3) + 1));

# on [0, 1]
integrate(\(x) (1-x)^(1/3-1) / x - 1/x, 0, 1)
- (digamma(1/3) + Euler);


# Derivation:
integrate(\(x) 1 / (x^3 + 1)^(1/3), 0, 1)
integrate(\(x) 1/3 * x^(1/3-1) * (x + 1)^(-1/3), 0, 1)
integrate(\(x) 1/3 * (1-x)^(1/3-1) * (2-x)^(-1/3), 0, 1)
integrate(\(x) 1/3 * 2^(1-1/3) * (1-2*x)^(1/3-1) * (1-x)^(-1/3), 0, 1/2)
integrate(\(x) 1/3 * 2^(1-1/3) * (2*x-1)^(1/3-1) * x^(-1/3), 1/2, 1)
integrate(\(x) 1/3 * (x-1)^(1/3-1) * x^(-1/3), 1, 2)
integrate(\(x) 1/3 * (1-x)^(1/3-1) / x, 1/2, 1)

# Base: I( 1 / (x^3 + 1)^(1/3) )
# - see file: Integrals.Fractions.Unity.Radicals.R;
integrate(\(x) 1 / (x^3 + 1)^(1/3), 0, 1)
- (digamma(1/3) + Euler)/3 + 1/2*log((2^(2/3) + 2^(1/3) + 1)/3) +
	- 1/sqrt(3) * atan(1/sqrt(3) * (2^(1/3) - 1) / (2^(1/3) + 1));


### I( (1-x)^(-3/4) / x ) on [1/2, 1]
integrate(\(x) (1-x)^(1/4-1) / x, 1/2, 1)
integrate(\(x) 4 / (x^4 + 1)^(1/4), 0, 1)
2*log(1+2^(1/4)) + log(1+2^(1/2)) + 2*atan(1/2^(1/4));
# - see file: Integrals.Fractions.Unity.Radicals.R;

