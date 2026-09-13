default(parisizemax,1000000000);
thelist = [1, 2, 3, 4, 6, 8, 9, 12, 16, 18, 24, 27, 32, 36, 48, 54, 64, 72, 81, 96, 108, 128, 144, 162, 192, 216, 243, 256, 288, 324, 384, 432, 486, 512, 576, 648, 729, 768, 864, 972, 1024, 1152, 1296, 1458, 1536, 1728];
l = length(thelist);


counter = 0;
for (i=1, l, \
[N,k,chi] = [thelist[i], 2, Mod(1, thelist[i])]; \
mf = mfinit([N,k,chi],0);\
lf = mfeigenbasis(mf);\
for (j=1, length(lf), \
f = lf[j]; \
coef = mfcoefs(f, 99); \
if (type(coef[1]) <> "t_POLMOD", \
counter = counter + 1;\
print("L2[", counter, "]=", [N, j, coef] ); \
););); 