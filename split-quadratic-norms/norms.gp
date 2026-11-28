default(nbthreads,1);
default(realprecision,160);
setrand(1);

coeffs(a,d)=vector(d,i,polcoef(lift(a),i-1));
encoded(a,d)=apply(v->Str(v),coeffs(a,d));
eval_in(a,b)=subst(lift(a),x,b);

certified(B,d)={
  if(bnfcertify(B)!=1 || B.nf.sign!=[d,0] || #B.fu!=d-1 || B.tu!=[2,-1],
     error("expected a certified totally real unit basis"));
  for(i=1,d-1,if(idealhnf(B.nf,B.fu[i])!=matid(d),error("fundamental unit ideal")));
};

row()={
  if(!isprime(s) || s%4!=3 || (s%9!=1 && s%9!=8),error("split-prime parameter"));
  my(P=x^3-3*x+1, H=bnfinit(P,1));
  certified(H,3);
  if(H.no!=1 || H.nf.index!=1,error("base class number or integral basis"));
  my(parts=polcompositum(P,x^2-3*s,1));
  if(#parts!=1,error("expected compositum field"));
  my(R=parts[1][1], T0=parts[1][2], S0=parts[1][3]);
  my(red=polredabs(R,1), Q=red[1], old=red[2]);
  my(t=eval_in(T0,old), sq=eval_in(S0,old), X=Mod(x,Q));
  if(poldegree(Q)!=6 || eval_in(R,old)!=0 || eval_in(P,t)!=0 || sq^2!=3*s,
     error("actual embedding of the base and quadratic generator"));
  my(F=bnfinit(Q,1));
  certified(F,6);

  my(taus=select(a->eval_in(t,a)==t && eval_in(sq,a)==-sq,nfgaloisconj(F.nf)));
  if(#taus!=1,error("relative involution"));
  my(tau=Mod(taus[1],Q));
  if(eval_in(Q,tau)!=0 || eval_in(tau,tau)!=X,error("relative involution identities"));
  my(inc=Mat([Col(coeffs(1,6)),Col(coeffs(t,6)),Col(coeffs(t^2,6))]));
  my(units=concat([-1],F.fu), norms=vector(6), norm_basis=vector(6));
  for(i=1,6,
    my(v=units[i]*eval_in(units[i],tau));
    my(c=matinverseimage(inc,Col(coeffs(v,6))));
    if(#c!=3 || inc*c!=Col(coeffs(v,6)) || sum(j=1,#c,denominator(c[j])!=1),error("integral base norm"));
    my(y=Mod(Polrev(Vec(c)),P), b=bnfisunit(H,y));
    if(#b!=3 || eval_in(y,t)!=v,error("fixed-field transport"));
    b[3]%=2;
    if((-1)^b[3]*prod(j=1,2,H.fu[j]^b[j])!=y,error("signed base decomposition"));
    norms[i]=Vec(c); norm_basis[i]=Vec(b);
  );

  my(p3=idealprimedec(H.nf,3), ps=idealprimedec(H.nf,s));
  if(#p3!=1 || p3[1][3]!=3 || p3[1][4]!=1 || #ps!=3,
     error("base prime decomposition"));
  for(i=1,3,if(ps[i][3]!=1 || ps[i][4]!=1,error("split prime degree")));
  my(s3=idealprimedec(F.nf,3), ss=idealprimedec(F.nf,s));
  if(#s3!=1 || s3[1][3]!=6 || s3[1][4]!=1 || #ss!=3,error("sextic prime decomposition"));
  for(i=1,3,if(ss[i][3]!=2 || ss[i][4]!=1,error("relative ramification")));
  if(F.nf.disc/H.nf.disc^2!=3*s^3,error("relative discriminant norm"));

  print("PARI|",version());
  print("S|",s);
  print("BNFCERTIFY|",[1,1]);
  print("CLASS_NUMBERS|",[H.no,F.no]);
  print("CLASS_INVARIANTS|",[H.cyc,F.cyc]);
  print("DISCRIMINANTS|",[H.nf.disc,F.nf.disc]);
  print("RELATIVE_DISCRIMINANT_NORM|",F.nf.disc/H.nf.disc^2);
  print("BASE_POLY|",coeffs(P,4));
  print("BASE_UNITS|",apply(u->coeffs(u,3),H.fu));
  print("SEXTIC_POLY|",coeffs(Q,7));
  print("T_IN_SEXTIC|",encoded(t,6));
  print("SQRT_IN_SEXTIC|",encoded(sq,6));
  print("TAU_ON_SEXTIC_PRIMITIVE|",encoded(tau,6));
  print("SEXTIC_UNITS|",apply(u->encoded(u,6),units));
  print("QUADRATIC_NORMS_IN_BASE_POWER_BASIS|",norms);
  print("QUADRATIC_NORMS_IN_BASE_SIGNED_UNIT_BASIS|",norm_basis);
  print("SPLIT_QUADRATIC_NORM_UNITS_CERTIFIED");
};
iferr(row(),err,print(err);quit(2));
quit(0);
