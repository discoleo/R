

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
