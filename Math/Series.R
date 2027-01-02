

### Series

# - Some series;

# Note:
# - Fast convergence resulting from both series converging to the common limit;

###################

# Note:
# - All series depend on the initial values;


### Arithmetic/Geometric Mean:
a = 1; b = sqrt(2);
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) / 2;
# [Rescaled Base-Iteration]
a = (sqrt(2)+1); b = 2^(5/4);
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2);
#
a = (sqrt(2)+1)^2; b = 2*sqrt(3*sqrt(2)+4);
a = (sqrt(2)+1)^2; b = 2*(sqrt(2)+1)*2^(1/4);
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) * (sqrt(2) + 1);

###
a = 1; b = sqrt(2)/2;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 3/4) / 2;

###
a = 1; b = sqrt(2) - 1;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(5/8, 1/2) / 4;

###
a = 1; b = sqrt(2) + 1;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(5/8, 1/2) * (sqrt(2) + 1) / 4;

###
a = sqrt(2) + 1; b = sqrt(2) - 1;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) / 2;
#
a = 1; b = (sqrt(2) + 1)^2;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) * (sqrt(2) + 1) / 2;
#
a = (sqrt(2) + 1)^2 - 2*sqrt(4+3*sqrt(2));
b = (sqrt(2) + 1)^2 + 2*sqrt(4+3*sqrt(2));
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) * (sqrt(2) + 1) / 2;
#
a = 1; b = (sqrt(2) - 1)^2;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) * (sqrt(2) - 1) / 2;

###
a = sqrt(2)-1; b = 2 - sqrt(2);
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) * (sqrt(2) - 1) / 2;

###
a = sqrt(sqrt(2)-1); b = 2 - sqrt(2);
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/8, 5/8) / beta(1/8, 1/2) * 2^(3/4);
beta(7/8, 1/4) * (2-sqrt(2)) / 4;

###
a = sqrt(sqrt(2)+1); b = sqrt(2);
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/8, 5/8) / beta(1/8, 1/2) * (sqrt(2)+1) * 2^(3/4);
beta(7/8, 1/4) * sqrt(2) / 4;


### Complex:
a = 1i; b = 1;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) / 4 * (1+1i);

###
a = -1+0i; b = sqrt(2);
for(i in 1:7) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) / 10 * (1+2i);

###
a = -1+0i; b = sqrt(2)/2;
for(i in 1:7) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 3/4) / 26 * (3 + 2i);

###
a = -1+0i; b = sqrt(2)-1;
for(i in 1:9) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(5/8, 1/2) * (3 + 1i*sqrt(2)) / 44;
#
a = -1+0i; b = sqrt(2)+1;
for(i in 1:9) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(5/8, 1/2) * (sqrt(2) + 1) * (1 + 1i*sqrt(2)) / 12;


### [Iteration 2 w. scaling]
a = 2^(-1/4); b = (2 + sqrt(2))/4;
for(i in 1:9) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) / 2^(3/2);
#
a = 2^(1/4) * (sqrt(2) - 1); b = 1/2;
for(i in 1:9) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) * (sqrt(2) - 1) / 2;
#
a = (sqrt(2) - 1); b = 1/2^(5/4);
for(i in 1:9) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) * (sqrt(2) - 1) / 2^(5/4);

#
a = 1 + sqrt(2) + 2^(5/4); b = 1 + sqrt(2) - 2^(5/4);
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) / 2;

###
a = 3 - sqrt(2) - 2*sqrt(2*(sqrt(2)-1))*1i; b = sqrt(2)+1;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(7/8, 1/4) * sqrt(2) / 4 * (sqrt(2) + 1i*sqrt(sqrt(2)-1));


### Relations:

###
a = 1; b = 1/2;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
# Scaling of Iter 1:
a0 = a; a = 1; b = 2/3 * sqrt(2);
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
3/4 * a - a0;
a = 1; b = 3/4 * sqrt(2); # Scaling of Iter 1;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
a0 * sqrt(2) - a;

###
a = 1; b = 1/3;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
a0 = a; a = 1; b = sqrt(3)/2; # Simple scaling of Iter 1;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
2/3 * a;


### Other Values:
# - but NO formula;
a = 1; b = 0.928565075623007; # beta(3/8, 1/2) / 4;
a = 1; b = 3.165303930391636; # beta(3/8, 1/2) / 2;

f = \(x, a=1) { b = x; for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; }; return(a); }
curve(f(x), xlim = c(0.1, 4))
abline(h = beta(3/8, 1/2) / 2, col = "red")
abline(h = beta(3/8, 1/2) / 4, col = "red")

if(FALSE) {
a = mpfr(1, 160);
b = mpfr("0.928565075623007", 160);
val3 = mpfr(3, 160)

for(i in 1:9) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
a - beta(val3/8, 1/2) / 4; # Order: E-17;
}

##################

### Translation

### Gen:
# Note: does NOT scale any more;
a = 1; b = pi/3; b0=b;
for(i in 1:6) { tmp = (a+b) / 2; b = ((a+1)*(b+1))^(1/2) - 1; a = tmp; print(a, 14); }
a0 = a; a = 1; b = (b0+1)/2; # Relation to A-G;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
2*a - 1 - a0;

###
a = 1; b = 2*sqrt(2) - 1;
for(i in 1:6) { tmp = (a+b) / 2; b = ((a+1)*(b+1))^(1/2) - 1; a = tmp; print(a, 14); }
beta(3/4, 1/2) - 1;

###
a = 1; b = sqrt(2) - 1;
for(i in 1:6) { tmp = (a+b) / 2; b = ((a+1)*(b+1))^(1/2) - 1; a = tmp; print(a, 14); }
beta(3/4, 3/4) - 1;

###
a = 1; b = 3/2*sqrt(2) - 1;
for(i in 1:6) { tmp = (a+b) / 2; b = ((a+1)*(b+1))^(1/2) - 1; a = tmp; print(a, 14); }
a0 = a; a = 1; b = 1/2; # Relation to A-G;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
a * sqrt(2)*2 - 1 - a0;
a = 1; b = 3/4 * sqrt(2); # Relation to A-G;
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
a * 2 - 1 - a0;


######################

### Harmonic/Geometric Mean:

###
a = 1; b = sqrt(2);
for(i in 1:6) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(1/4, 1/4) / (2*pi);

###
a = 1; b = sqrt(2)/2;
for(i in 1:6) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(1/4, 1/2) / (2*pi);

###
a = 1; b = sqrt(2) - 1;
for(i in 1:6) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(3/8, 1/2) / (2*pi);
# [scaling of previous]
a = 1; b = sqrt(2) + 1;
for(i in 1:6) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(3/8, 1/2) * (sqrt(2) + 1) / (2*pi);
# Iter +1;
a = sqrt(2); b = sqrt(sqrt(2) + 1);
for(i in 1:6) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(3/8, 1/2) * (sqrt(2) + 1) / (2*pi);

###
a = sqrt(2) - 1; b = sqrt(2) + 1;
for(i in 1:6) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(1/4, 1/2) / (2*pi);

###
a = sqrt(sqrt(2)-1); b = 2 - sqrt(2);
for(i in 1:6) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(3/8, 1/2) / (2*pi);

### Complex:

###
a = 1; b = 1i;
for(i in 1:6) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(1/4, 1/2) / (2*pi) * (1+1i);

###
a = -1+0i; b = sqrt(2);
for(i in 1:8) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(1/4, 1/4) / (2*pi) * (3+2i);

###
a = -1+0i; b = sqrt(2)/2;
for(i in 1:7) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(1/4, 1/2) / (2*pi) * (1+2i);

###
a = -1+0i; b = sqrt(2) - 1;
for(i in 1:7) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(3/8, 1/2) / (2*pi) * (1 + 1i*sqrt(2));

###
a = -1+0i; b = sqrt(2) + 1;
for(i in 1:7) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(3/8, 1/2) / (2*pi) * (sqrt(2) + 1) * (3 + 1i*sqrt(2));


#######################

### Harmonic/Arithmetic Mean:

### Gen:
a0 = exp(-1); b0 = exp(1);
# Note: a0 can be seen as a scaling;
a = a0; b = b0;
for(i in 1:6) { tmp = 2 / (1/a+1/b); b = (a+b)/2; a = tmp; print(a, 14); }
sqrt(a0*b0);

### Gen:
b0 = exp(1);
a = 1; b = b0;
for(i in 1:6) { tmp = 2 / (1/a+1/b); b = (a+b)/2; a = tmp; print(a, 14); }
sqrt(b0);

### Particular case:
a = 1; b = sqrt(2);
for(i in 1:6) { tmp = 2 / (1/a+1/b); b = (a+b)/2; a = tmp; print(a, 14); }
2^(1/4);


#############
### Mixed ###

### Gen: Relations
a = 1/pi; b = exp(-1/2); # a = 2/pi; b = sqrt(3);
a0 = a; b0 = b;
for(i in 1:6) { tmp = (a+b + 2*sqrt(a*b)) / 4; b = (a*b)^(1/2); a = tmp; print(a, 14); }
v0 = a; a = sqrt(a0); b = sqrt(b0);
for(i in 1:6) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
a - sqrt(v0);


###
a = 1; b = 2;
for(i in 1:6) { tmp = (a+b + 2*sqrt(a*b)) / 4; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 3/4)^2 / 2;
# Scaling: by 1/sqrt(2);
a = 1/sqrt(2); b = sqrt(2);
for(i in 1:6) { tmp = (a+b + 2*sqrt(a*b)) / 4; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) * beta(3/4, 3/4) / 4;
beta(3/4, 1/2)^2 / sqrt(2) / 4;
#
a = 1; b = 1/2;
for(i in 1:6) { tmp = (a+b + 2*sqrt(a*b)) / 4; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 3/4)^2 / 4;

###
a = sqrt(2)-1; b = sqrt(2)+1;
for(i in 1:6) { tmp = (a+b + 2*sqrt(a*b)) / 4; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(7/8, 1/4)^2 / 16;

###
a = sqrt(2)-1; b = 1/2;
for(i in 1:6) { tmp = (a+b + 2*sqrt(a*b)) / 4; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(5/8, 1/2)^2 / 16;

###
a = (sqrt(2)+1)^2 / 4; b = sqrt(2);
for(i in 1:6) { tmp = (a+b + 2*sqrt(a*b)) / 4; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 3/4)^2 / 2;
#
a = (sqrt(2)+1) / 4; b = 2-sqrt(2);
for(i in 1:6) { tmp = (a+b + 2*sqrt(a*b)) / 4; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 3/4)^2 * (sqrt(2)-1) / 2;


#################
### Mixed w. Diff

### Gen:
a = exp(-1); b = 1/pi;
a0 = a; b0 = b;
for(i in 1:6) { tmp = (a+b - sqrt(a*b)); b = (a*b)^(1/2); a = tmp; print(a, 14); }
(a0+b0) / 2;

###
a = 1; b = sqrt(2);
for(i in 1:6) { tmp = (a+b - sqrt(a*b)); b = (a*b)^(1/2); a = tmp; print(a, 14); }
(1 + sqrt(2)) / 2;

###
a = sqrt(2); b = 2;
for(i in 1:6) { tmp = (a+b - sqrt(a*b)); b = (a*b)^(1/2); a = tmp; print(a, 14); }
1/sqrt(2) + 1;

###
a = 1/sqrt(2); b = sqrt(2);
for(i in 1:6) { tmp = (a+b - sqrt(a*b)); b = (a*b)^(1/2); a = tmp; print(a, 14); }
3*sqrt(2)/4;

###
a = sqrt(3); b = 3;
for(i in 1:6) { tmp = (a+b - sqrt(a*b)); b = (a*b)^(1/2); a = tmp; print(a, 14); }
sqrt(6) * sin(5*pi/12);

###
a = 1; b = exp(pi*1i/4);
for(i in 1:6) { tmp = (a+b - sqrt(a*b)); b = (a*b)^(1/2); a = tmp; print(a, 14); }
sqrt(2)/4 + 1/2 + 1i * sqrt(2)/4;


#################

### Ideas:

###
a = 1; b = 3/2;
for(i in 1:6) { mg = sqrt(a*b); a = (a+b+mg)/3; b = mg; print(a, 14); }

###
a = 1; b = 2;
for(i in 1:6) { mg = sqrt(a*b); s = a+b; a = (s+2*mg)/4; b = s/2; print(a, 14); }
# TODO


### Ar-Geom
a = 1; b = 3/4 * sqrt(2);
for(i in 1:6) { tmp = (a+b - sqrt(a*b)); b = (a+b)/2; a = tmp; print(a, 14); }
a0 = a; a = 1; b = 2/3 * sqrt(2); # Scaling
for(i in 1:6) { tmp = (a+b - sqrt(a*b)); b = (a+b)/2; a = tmp; print(a, 14); }
a * 3*sqrt(2)/4 - a0;


###
a = 1; b = 2;
# a = 1; b = sqrt(2);
for(i in 1:6) { tmp = (a+b - sqrt(a*b)); b = (a+b)/2; a = tmp; print(a, 14); }
# TODO

###
a = 1+1i; b = sqrt(2) * 1i;
for(i in 1:6) { tmp = (a+b - sqrt(a*b)); b = (a+b)/2; a = tmp; print(a, 14); }
# TODO: * ((sqrt(2) - 1) + 1i);


### A-G, H:
a = 1; b = 1/2;
for(i in 1:9) { tmp = (a+b - sqrt(a*b)); b = 2/(1/a+1/b); a = tmp; print(a, 14); }
# TODO


###
a = 1i; b = 1;
for(i in 1:6) { tmp = (a+b - 2/(1/a+1/b)); b = sqrt(a*b); a = tmp; print(a, 14); }
sqrt(2)/2 * (1+1i);

###
a = 1i; b = sqrt(2);
for(i in 1:9) { tmp = (a+b - 2/(1/a+1/b)); b = sqrt(a*b); a = tmp; print(a, 14); }
# TODO

###
a = 1; b = 1/sqrt(2);
for(i in 1:9) { tmp = (a*sqrt(a)+b*sqrt(b)) / (2*(a*b)^(1/4)); b = sqrt(a*b); a = tmp; print(a, 14); }
# TODO

###
a = 1; b = 1/sqrt(2);
# a = 1; b = 1/2;
for(i in 1:12) { tmp = (a^3/b^2 + b^3/a^2) / 2; b = (a^2/b + b^2/a) / 2; a = tmp; print(a, 14); }
# TODO


### Asymmetric

###
a = 1; b = -1+0i;
for(i in 1:7) { tmp = (2*a+b)/3; b = (a*a*b)^(1/3); a = tmp; print(a, 14); }
# TODO

### Anti-Symmetric
# - Converges very slow;
a = 1; b = -1+0i;
for(i in 1:33) { tmp = (2*a+b)/3; b = (a*b*b)^(1/3); a = tmp; print(a, 14); }
# TODO

### A-G: Asym
# Note: converges very slowly;
a = 1; b = sqrt(2);
# a = 1; b = sqrt(2)/2;
for(i in 1:43) { gm = sqrt(a*b); tmp = (2*a+b - gm) / 2; b = (a+2*b-gm)/2; a = tmp; print(a, 14); }

