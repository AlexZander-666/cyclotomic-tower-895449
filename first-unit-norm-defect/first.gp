default(nbthreads,1);
default(realprecision,160);
setrand(1);

coeffs(a,d)=vector(d,i,polcoef(lift(a),i-1));
encoded(a,d)=apply(v->Str(v),coeffs(a,d));
eval_in(a,b)=subst(lift(a),x,b);

certified(B,d)={
  if(bnfcertify(B)!=1 || B.nf.sign!=[d,0] || #B.fu!=d-1 || B.tu!=[2,-1],error("unconditional real BNF"));
  for(i=1,d-1,if(idealhnf(B.nf,B.fu[i])!=matid(d),error("fundamental unit ideal")));
};

check()={
  if(!isprime(s) || s<7 || s>=3000 || s%4!=3,error("prime parameter"));
  my(R=x^2-x+(1-3*s)/4,B=bnfinit(R,1),epsilon=B.fu[1]);
  certified(B,2);
  if(B.nf.disc!=3*s || B.nf.index!=1,error("quadratic field definition"));
  print("PARI|",version());
  print("S|",s);
  print("BASE_BNFCERTIFY|",1);
  print("BASE_POLY|",coeffs(R,3));
  print("BASE_CLASS_NUMBER|",B.no);
  print("BASE_CLASS_INVARIANTS|",B.cyc);
  print("BASE_FUNDAMENTAL_UNIT|",encoded(epsilon,2));
  if(B.no%3,
    print("UNIT_INDEX_BY_CLASS_NUMBER|",1);
    print("FIRST_NORM_DEFECT_CASE_CERTIFIED");
    return();
  );

  my(H=x^3-3*x+1,v=polcompositum(H,R,1));
  if(#v!=1,error("sextic compositum"));
  my(P=v[1][1],t0=v[1][2],w0=v[1][3],red=polredabs(P,1),Q=red[1],old=red[2]);
  my(t=eval_in(t0,old),w=eval_in(w0,old),z=Mod(x,Q));
  if(poldegree(Q)!=6 || eval_in(P,old)!=0 || eval_in(R,w)!=0 || eval_in(H,t)!=0,error("actual base embeddings"));
  my(E=bnfinit(Q,1));
  certified(E,6);
  my(ordered=apply(a->Mod(a,Q),nfgaloisconj(E.nf)),
     gen=select(a->eval_in(w,a)==w && eval_in(t,a)==t^4-4*t^2+2,ordered));
  if(#gen!=1,error("oriented cubic automorphism"));
  my(g=gen[1],g2=eval_in(g,g));
  if(g==z || g2==g || g2==z || eval_in(g2,g)!=z,error("order-three action"));
  my(basis=Mat([Col(coeffs(1,6)),Col(coeffs(w,6))]));
  my(units=concat([-1],E.fu), norms=vector(6), coords=vector(6));
  for(i=1,6,
    my(u=units[i],c=u*eval_in(u,g)*eval_in(u,g2));
    my(v=matinverseimage(basis,Col(coeffs(c,6))));
    if(#v!=2 || basis*v!=Col(coeffs(c,6)) || sum(j=1,2,denominator(v[j])!=1),error("integral quadratic norm"));
    my(b=Mod(Polrev(Vec(v)),R), ex=bnfisunit(B,b));
    if(#ex!=2 || eval_in(b,w)!=c,error("norm transport"));
    ex[2]%=2;
    if((-1)^ex[2]*epsilon^ex[1]!=b,error("signed norm reconstruction"));
    norms[i]=Vec(v);coords[i]=Vec(ex);
  );
  if(norms[1]!=[-1,0] || coords[1]!=[0,1],error("minus-one vertical norm"));
  my(upper_epsilon=eval_in(epsilon,w), upper_epsilon_coordinates=bnfisunit(E,upper_epsilon));
  if(#upper_epsilon_coordinates!=6 ||
     (-1)^upper_epsilon_coordinates[6]*prod(j=1,5,E.fu[j]^upper_epsilon_coordinates[j])!=upper_epsilon ||
     sum(j=1,5,upper_epsilon_coordinates[j]*coords[j+1][1])!=3,
     error("extension followed by norm"));

  my(index=gcd(apply(v->v[1],coords)));
  if(index!=1 && index!=3,error("vertical norm index of a quadratic unit lattice"));
  print("UPPER_BNFCERTIFY|",1);
  print("UPPER_CLASS_NUMBER|",E.no);
  print("UPPER_CLASS_INVARIANTS|",E.cyc);
  print("UPPER_POLY|",coeffs(Q,7));
  print("BASE_W_IN_UPPER|",encoded(w,6));
  print("T_IN_UPPER|",encoded(t,6));
  print("SIGMA_IN_UPPER|",encoded(g,6));
  print("INTEGRAL_BASIS_UPPER|",apply(u->encoded(u,6),E.nf.zk));
  print("UPPER_SIGNED_FUNDAMENTAL_SYSTEM|",apply(u->encoded(u,6),units));
  print("UPPER_EPSILON_SIGNED_COORDINATES|",Vec(upper_epsilon_coordinates));
  print("NORMS_IN_BASE_POWER_BASIS|",norms);
  print("NORMS_IN_BASE_SIGNED_COORDINATES|",coords);
  print("UNIT_INDEX_BY_CERTIFIED_NORMS|",index);
  print("FIRST_NORM_DEFECT_CASE_CERTIFIED");
};
iferr(check(),err,print(err);quit(2));
quit(0);
