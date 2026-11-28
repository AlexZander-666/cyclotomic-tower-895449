default(nbthreads,1);
default(realprecision,160);
setrand(7);

at(u,v)=subst(lift(u),x,v);
relative(u,g,g2)=u*at(u,g)*at(u,g2);
coeff(u,n)=vector(n,i,polcoef(lift(u),i-1));
read_hnf(rows)=mattranspose(Mat(apply(Col,rows)));
class_mod(v,ord)=vector(#ord,i,v[i]%ord[i]);
ordiv(v,e,ord)=sum(i=1,#ord,(e*v[i])%ord[i]!=0)==0;
matrix_rows(H)=vector(matsize(H)[1],i,apply(a->Str(a),Vec(H[i,])));

run_check()={
  my(f=Polrev(fcoeff), B=bnfinit(f,1), A=bnfinit(y^2-2,1), H=Polrev(hcoeff));
  my(r=Mod(Polrev(rcoeff),f), t=Mod(Polrev(tcoeff),f), g=Mod(Polrev(gcoeff),f), a=Mod(x,f), g2=at(g,g));
  if(!isprime(ell) || ell%3!=1 || ell%8!=1 || !polisirreducible(H) ||
     nfinit(H).disc!=ell^2 || subst(H,x,t)!=0 || r^2!=2 || at(r,g)!=r ||
     at(g2,g)!=a || g==a || at(t,g)==t,error("incorrect conductor or oriented generator"));
  if(bnfcertify(B)!=1 || bnfcertify(A)!=1 || A.no!=1 ||
     B.nf.sign!=[6,0] || B.nf.disc!=8^3*ell^4 ||
     B.no!=12 || Vec(B.cyc)!=[6,2] || #B.fu!=5 || B.tu!=[2,-1],
     error("incorrect certified number field"));
  for(i=1,6,
    if(B.nf.zk[i]!=Mod(Polrev(ibasis[i]),f),error("frozen integral basis differs")));
  my(eps=1+r, eps0=Mod(1+y,y^2-2), direction=bnfisunit(A,eps0)[1]);
  my(C=Mat([Col(coeff(1,6)),Col(coeff(r,6))]), idx=3);
  if(abs(direction)!=1,error("lower fundamental unit"));
  for(i=1,#B.fu,
    my(n=relative(B.fu[i],g,g2), coords=matinverseimage(C,Col(coeff(n,6))));
    if(#coords!=2,error("relative norm outside lower field"));
    my(signed=bnfisunit(A,Mod(Polrev(Vec(coords),y),y^2-2)));
    if(#signed!=2 || n!=(-1)^signed[2]*eps^(signed[1]/direction),error("incorrect signed norm"));
    idx=gcd(idx,signed[1]);
  );
  if(idx!=3,error("relative unit norm index"));
  my(ram=idealprimedec(B.nf,ell));
  if(#ram!=2 || sum(i=1,#ram,ram[i].e!=3 || ram[i].f!=1) ||
     sum(i=1,#ram,bnfisprincipal(B,ram[i],0)!=[0,0]~),error("ramified prime class"));
  my(ord=Vec(B.cyc), z=Mod(Polrev(taucoeff),f),
     G=apply(read_hnf,genhnfs), c1=Vec(bnfisprincipal(B,G[1],0)), c2=Vec(bnfisprincipal(B,G[2],0)));
  my(m=matrix(6,2,i,j,class_mod((i-1)*c1+(j-1)*c2,ord)));
  if(#Set(Vec(m[,1])) != 6 || #Set(concat(Vec(m[,1]),Vec(m[,2]))) != 12 ||
     class_mod(6*c1,ord)!=[0,0] || class_mod(2*c2,ord)!=[0,0],
     error("the frozen ideals do not generate the certified class group"));
  if(at(r,z)!=-r || at(t,z)!=t || at(z,z)!=a || at(z,g)!=at(g,z),
     error("incorrect quadratic involution"));
  for(i=1,2,
    my(s=Vec(bnfisprincipal(B,nfgaloisapply(B.nf,lift(g),G[i]),0)),
       u=Vec(bnfisprincipal(B,nfgaloisapply(B.nf,lift(z),G[i]),0)));
    if(s!=class_mod(sycls[i][1]*c1+sycls[i][2]*c2,ord) ||
       u!=class_mod(taucls[i][1]*c1+taucls[i][2]*c2,ord),error("class action in frozen basis"));
  );
  print("FIELD|",B.no,"|",ord,"|",idx);
  for(v=1,#checks,
    my(q=checks[v], D=idealprimedec(B.nf,q), simple=0, usable=0);
    if(#D!=6 || sum(i=1,#D,D[i].e!=1 || D[i].f!=1),error("prime does not split fully"));
    my(d=apply(P->idealhnf(B.nf,P),D), shifted=apply(P->nfgaloisapply(B.nf,lift(g),P),d));
    if(Set(d)!=Set(shifted),error("sigma does not permute the six prime ideals"));
    my(observed=List());
    for(i=1,6,
      my(c=Vec(bnfisprincipal(B,d[i],0)), J=idealdiv(B.nf,d[i],shifted[i]),
         quot=bnfisprincipal(B,J,0));
      if(quot==[0,0]~ && c!=[0,0],simple++);
      if(!ordiv(c,4,ord),usable++);
      listput(observed,c);
    );
    my(wanted=apply(c->class_mod(c[1]*c1+c[2]*c2,ord),primeclasses[v]));
    if(vecsort(Vec(observed))!=vecsort(wanted),error("six prime classes differ from frozen input"));
    print("PRIME|",q,"|",simple,"|",usable);
    if(q!=wq,next);
    my(P=read_hnf(wprime));
    if(!setsearch(Set(d),P),error("witness positive prime HNF not found"));
    my(Q=nfgaloisapply(B.nf,lift(g),P), J=idealpow(B.nf,idealdiv(B.nf,P,Q),wexp),
       u=Mod(Polrev(wcoeff),f), coords=matinverseimage(C,Col(coeff(relative(u,g,g2),6))));
    if(abs(wexp)!=2 || P==Q || idealhnf(B.nf,u)!=J ||
       relative(u,g,g2)!=eps || Vec(coords)!=[1,1],error("oriented norm witness"));
    if(idealhnf(B.nf,u^2)==J || relative(u^2,g,g2)==eps,error("squared witness must differ"));
    my(i=sum(k=1,6,k*(d[k]==P)), j=sum(k=1,6,k*(d[k]==Q)));
    if(!i || !j,error("witness prime positions"));
    my(residue_pairs=[[lift(nfmodpr(B.nf,t,D[i])),lift(nfmodpr(B.nf,r,D[i]))],
                      [lift(nfmodpr(B.nf,t,D[j])),lift(nfmodpr(B.nf,r,D[j]))]]);
    print("WITNESS|",q,"|",wexp,"|",matrix_rows(J),"|",Vec(coords),"|",residue_pairs);
  );
  print("VERIFIED");
};
iferr(run_check(),err,print(err);quit(2));
quit(0);
