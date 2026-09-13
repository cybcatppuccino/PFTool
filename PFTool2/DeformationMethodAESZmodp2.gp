\\ ---------- Methods for the computation of Frobenius polynomials ----------

MUMSOL(L,ord)={
    local(f=[1,0,0,0]);
    L=matrix(4,poldegree(L,z)+1,X,Y,diffop(polcoef(L,Y-1,z),[Theta],[1],X-1));
    for(X=1,4,
        for(k=1,ord,
            f[X]-=sum(i=0,min(#L-1,k),sum(j=1,X,subst(L[j,i+1],Theta,k-i)/(j-1)!*polcoef(f[X-j+1],k-i,z)))/subst(L[1,1],Theta,k)*z^k
        );
        f[X]+=O(z^(ord+1))
    );
    f
};

BMATRIX(f)={
	local(df=z*deriv(f,z),ddf=z*deriv(df,z),dddf=z*deriv(ddf,z));
	[f[1],df[1],ddf[1],dddf[1];f[2],f[1]+df[2],2*df[1]+ddf[2],3*ddf[1]+dddf[2];f[3],f[2]+df[3],f[1]+2*df[2]+ddf[3],3*df[1]+3*ddf[2]+dddf[3];f[4],f[3]+df[4],f[2]+2*df[3]+ddf[4],f[1]+3*df[2]+3*ddf[3]+dddf[4]]
};

FROB(L,ord,ord1,ord2,plist,disc)={
    local(TRUNC=(M,n)->matrix(#M,#M,X,Y,M[X,Y]+O(z^(n+1))));
    local(f,b,binv,binvp,p,frob);
    f=MUMSOL(L,ord(plist[#plist]));
    b=BMATRIX(f);
    binv=matsolve(TRUNC(b,ord1(p)),matid(4));
    for(k=1,#plist,
        p=plist[k];
        binvp=TRUNC(subst(binv,z,z^p),ord(p));
        frob=binvp*[1,0,0,0;0,p,0,0;0,0,p^2,0;0,0,0,p^3]*TRUNC(b,ord(p));
        frob=truncate(lift(frob*disc^ord2(p)+O(p^3)*sum(i=0,ord(p),z^i)*matrix(4,4,X,Y,1)));
        plist[k]=[p,frob];
    );
    plist
};

FROBNUM(frob,xlist,disc,ord2)={
    local(p,tr1);
    p=frob[1];
    tr1=-trace(frob[2]);

    xlist=lift(apply(x->centerlift(subst([x,tr1+O(p^2),disc+O(p^2)],z,teichmuller(x+O(p^2)))),xlist));
    xlist=apply(v->[v[1],centerlift((v[2]+O(p^2))/v[3]^ord2(p))],xlist);
};

\\ Numerical computation of p-adic zeta(3)
ZETA3(p) = {
  local(e=p^10,n=35);
  -(gamma(3*e+O(p^n))-3*gamma(2*e+O(p^n))+3*gamma(e+O(p^n))-1-(gamma(e+O(p^n))-1)^3)/(2*e^3) + O(p^20)
};



\\ ---------- Computations ----------

default(parisize,"1G")

\\ Define L
L = 65536*Theta^4*z^2 - 512*Theta^4*z + Theta^4 + 360448*Theta^3*z^2 - 1408*Theta^3*z + 738304*Theta^2*z^2 - 1652*Theta^2*z + 667392*Theta*z^2 - 948*Theta*z + 224640*z^2 - 216*z;
\\ Finished

primeList = primes(primepi(100));
primeList = primeList[4..#primeList];
disc = polcoef(L,4,Theta);
disc = disc / content(disc);
disc = gcd(disc, deriv(disc, z));
pd = poldegree(disc, z);

ord = x->(2*x + 5);
ord1 = x->(4);
ord2 = x->(1);

frob = FROB(L,ord,ord1,ord2,primeList, disc);

points = vector(#frob,i,[frob[i][1],select(x->Mod(subst(z*polcoef(L,4,Theta),z,x),frob[i][1])!=0,vector(frob[i][1],j,j-1))]);
nums = vector(#frob,i,[frob[i][1],FROBNUM(frob[i],points[i][2],disc, ord2)]);

print(nums)

quit();