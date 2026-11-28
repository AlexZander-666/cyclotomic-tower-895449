default(nbthreads,1);
default(realprecision,160);
setrand(7);
as_coords(z,n)=vector(n,i,polcoef(lift(z),i-1));

verify()={
  my(f=Polrev(abs_poly), B=bnfinit(f,1), t=Mod(Polrev(cubic_root),f), r=Mod(Polrev(sqrt_two),f));
  my(s=Mod(Polrev(sigma_coefficients),f), h=Polrev(cubic_polynomial));
  if(!isprime(ell) || !polisirreducible(h) || nfinit(h).disc!=ell^2 ||
     subst(h,x,t)!=0 || r^2!=2 || Mod(x,f)!=t-r || !isprime(qq),error("field and prime"));
  if(bnfcertify(B)!=1 || B.nf.sign!=[6,0] || B.no!=12 || Vec(B.cyc)!=[6,2] ||
     B.nf.disc!=8^3*ell^4,error("certified class group"));
  if(subst(lift(r),x,s)!=r || subst(lift(t),x,s)!=(t^2+15*t-766)/8,error("automorphism direction"));
  my(D=idealprimedec(B.nf,qq));
  if(#D!=6 || sum(i=1,6,D[i].f!=1 || D[i].e!=1),error("complete splitting"));
  my(H=apply(P->idealhnf(B.nf,P),D),
     points=apply(P->[lift(nfmodpr(B.nf,t,P)),lift(nfmodpr(B.nf,r,P))],D),
     shift1=apply(P->nfgaloisapply(B.nf,lift(s),P),H),
     shift2=apply(P->nfgaloisapply(B.nf,lift(s),P),shift1));
  if(#Set(points)!=6 || Set(shift1)!=Set(H) || Set(shift2)!=Set(H),error("incomplete split orbit"));
  for(i=1,6,
    if(H[i]==shift1[i] || H[i]==shift2[i] || shift1[i]==shift2[i],error("short orbit"));
    for(j=1,2,
      my(target=if(j==1,shift1[i],shift2[i]), I=idealdiv(B.nf,H[i],target));
      if(bnfisprincipal(B,I,0)==[0,0]~,error("simple pole and zero can be principal"));
    );
  );
  my(w=vector(2,k,Mod(Polrev(witness_coefficients[k]),f)));
  for(k=1,2,
    my(z=w[k], J=idealhnf(B.nf,z), vals=apply(P->idealval(B.nf,J,P),D),
       scalar=if(k==1,qq^2,qq), coords=nfalgtobasis(B.nf,scalar*z));
    if(denominator(coords)!=1 || denominator(nfalgtobasis(B.nf,z))!=scalar ||
       idealnorm(B.nf,J)!=1,error("incorrect denominator or absolute ideal norm"));
    if(subst(lift(z),x,s)*z*subst(lift(z),x,subst(lift(s),x,s))!=1+r,error("oriented norm"));
    print("DIVISOR|",k,"|",vector(6,i,concat(points[i],[vals[i]])));
  );
  print("CERTIFIED|12|[6, 2]|12");
};
iferr(verify(),err,print(err);quit(2));
quit(0);
