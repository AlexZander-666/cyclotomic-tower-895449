default(nbthreads,1);
default(realprecision,160);
setrand(1);

coeffs(a,d)=vector(d,i,polcoef(lift(a),i-1));
idealcols(M)=vector(#M,i,Vec(M[,i]));

check()={
  my(P=x^3-3*x+1,H=bnfinit(P,1),t=Mod(x,P));
  if(bnfcertify(H)!=1 || H.no!=1 || H.nf.index!=1 || H.nf.sign!=[3,0],error("certified cubic"));
  print("VERSION|",version());
  print("CERTIFIED_BASE_POLY_UNITS|",[1,coeffs(P,4),apply(u->coeffs(u,3),H.fu),apply(u->coeffs(u,3),H.nf.zk)]);
  for(i=1,#parameters,
    my(s=parameters[i], R=vecsort(Vec(lift(polrootsmod(P,s)))));
    if(!isprime(s) || #R!=3,error("split prime"));
    my(r=R[1], u=(r^4-4*r^2+2)%s, v=(u^4-4*u^2+2)%s, roots=[r,u,v]);
    if(vecsort(roots)!=R || sum(j=1,3,subst(P,x,roots[j])%s)!=0,error("oriented roots"));
    if(sum(j=1,3,kronecker(-roots[j],s))==3,
      my(q=idealhnf(H.nf,s,t-r), z=bnfisprincipal(H,q,3));
      if(idealnorm(H.nf,q)!=s || #z[1]!=0 || #z[2]!=3,error("cubic ideal"));
      my(pi=nfbasistoalg(H.nf,z[2]));
      if(norm(pi)==-s,pi=-pi);
      if(idealhnf(H.nf,pi)!=q || norm(pi)!=s,error("principal generator"));
      my(values=apply(w->lift(Mod(subst(lift(pi),x,w),s)),roots));
      if(values[1]!=0 || values[2]==0 || values[3]==0,error("other prime residues"));
      print("ROW|",[s,roots,coeffs(pi,3),idealcols(q),values]);
    ,
      print("ROW|",[s,roots]);
    );
  );
  print("CUBIC_PRINCIPAL_GENERATORS_VERIFIED");
};
iferr(check(),err,print(err);quit(2));
quit(0);
