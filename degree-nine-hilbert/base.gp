default(nbthreads,1);
default(realprecision,160);
setrand(1);

cheb(n,t)={
  my(a=2,b=t);
  for(j=1,n,my(c=t*b-a);a=b;b=c);
  a
};
coeffs(a,d)=vector(d,j,polcoef(lift(a),j-1));
idealcols(M)=vector(#M,j,Vec(M[,j]));

check()={
  my(P=cheb(9,x)+1,H=bnfinit(P,1),t=Mod(x,P));
  if(bnfcertify(H)!=1 || H.no!=1 || H.nf.index!=1 || H.nf.sign!=[9,0],error("certified degree-nine basis"));
  my(pr2=idealprimedec(H.nf,2));
  if(#pr2!=1 || pr2[1][3]!=1 || pr2[1][4]!=9,error("unique unramified dyadic prime"));
  print("PARI|",version());
  print("BASE|",[1,H.no,coeffs(P,10),apply(u->coeffs(u,9),H.nf.zk),[pr2[1][3],pr2[1][4]]]);
  for(k=1,#samples,
    my(s=samples[k],raw=vecsort(Vec(lift(polrootsmod(P,s)))),r=raw[1],rr=vector(9));
    if(!isprime(s) || s%4!=3 || #raw!=9,error("expected a rational splitting prime"));
    for(i=1,9,rr[i]=r;r=cheb(4,r)%s);
    if(vecsort(rr)!=raw,error("root order"));
    my(I=idealhnf(H.nf,s,t-rr[1]), z=bnfisprincipal(H,I,3));
    if(#z[1]!=0 || #z[2]!=9 || idealnorm(H.nf,I)!=s,error("base prime generator"));
    my(pi=nfbasistoalg(H.nf,z[2]));
    if(norm(pi)==-s,pi=-pi);
    if(norm(pi)!=s || idealhnf(H.nf,pi)!=I,error("generator norm or HNF"));
    print("ROW|",[s,rr,coeffs(pi,9),idealcols(I)]);
  );
  print("CERTIFIED_DEGREE_NINE_CUBIC_TOWER_INPUTS");
};
iferr(check(),err,print(err);quit(2));
quit(0);
