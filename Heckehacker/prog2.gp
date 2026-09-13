default(parisizemax,1000000000);

counter = 0;
for (i=1, 601, \
[N,k,chi] = [i, 4, Mod(1, i)]; \
mf = mfinit([N,k,chi],0);\
lf = mfeigenbasis(mf);\
for (j=1, length(lf), \
f = lf[j]; \
coef = mfcoefs(f, 100); \
if (type(coef[1]) <> "t_POLMOD", \
counter = counter + 1;\
print("L2[", counter, "]=", [N, j, coef] ); \
););); 