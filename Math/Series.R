

### Series

# - Some series;

###################

# Note:
# - All series depend on the initial values;


###
a = 1; b = sqrt(2);
for(i in 1:10) { tmp = (a+b) / 2; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 1/2) / 2;


###
a = 1; b = sqrt(2);
for(i in 1:10) { tmp = 2 / (1/a+1/b); b = sqrt(a*b); a = tmp; print(a, 14); }
beta(1/4, 1/4) / (2*pi);


###
a = 1; b = 2;
for(i in 1:10) { tmp = (a+b + 2*sqrt(a*b)) / 4; b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(3/4, 3/4)^2 / 2;


###
a = 1; b = sqrt(2);
for(i in 1:10) { tmp = (a+b - sqrt(a*b)); b = (a*b)^(1/2); a = tmp; print(a, 14); }
tan(3*pi/8) / 2;

###
a = sqrt(2); b = 2;
for(i in 1:10) { tmp = (a+b - sqrt(a*b)); b = (a*b)^(1/2); a = tmp; print(a, 14); }
1/sqrt(2) + 1;

###
a = sqrt(3); b = 3;
for(i in 1:10) { tmp = (a+b - sqrt(a*b)); b = (a*b)^(1/2); a = tmp; print(a, 14); }
beta(1/12, 1/3) / beta(1/6, 1/6) * 2^(1/3) * 3/2;

