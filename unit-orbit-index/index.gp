default(nbthreads,1);
default(realprecision,160);
setrand(1);

cheb(n,t)={
  my(a=2,b=t);
  for(j=1,n,my(c=t*b-a);a=b;b=c);
  a
};
coeffs(a,d)=vector(d,i,polcoef(lift(a),i-1));
encoded(a,d)=apply(v->Str(v),coeffs(a,d));
from_sparse(v)=sum(i=1,#v,v[i][2]*x^v[i][1]);
evaluate(a,b)=subst(lift(a),x,b);
cols(M)=vector(#M,i,Vec(M[,i]));

certified(B,d)={
  if(bnfcertify(B)!=1 || B.nf.sign!=[d,0] || #B.fu!=d-1 || B.tu!=[2,-1],error("fixed certified BNF"));
  for(i=1,d-1,if(idealhnf(B.nf,B.fu[i])!=matid(d),error("fundamental unit ideal")));
};

decompose(B,z,d)={
  my(v=bnfisunit(B,z));
  if(#v!=d,error("fundamental-unit coordinates"));
  v[d]%=2;
  if((-1)^v[d]*prod(i=1,d-1,B.fu[i]^v[i])!=z,error("signed unit reconstruction"));
  Vec(v)
};

as_column(v,d)=Col(vector(d,i,polcoef(lift(v),i-1)));

coordinates(v,M,degree)={
  my(column=as_column(v,degree), c=matinverseimage(M,column));
  if(#c!=#M || M*c!=column,error("not in the actual field span"));
  Polrev(Vec(c))
};

unit_lattice(v,d)={
  if(d==1,return([[],[],1]));
  my(A=Mat(apply(c->Col(c[1..d-1]),v)), H=mathnf(A));
  if(matsize(H)!=[d-1,d-1],error("unit lattice rank"));
  my(smith=vecsort(Vec(matsnf(H))));
  if(abs(matdet(H))!=prod(i=1,#smith,smith[i]),error("Smith/Hermite index"));
  [cols(H),smith,abs(matdet(H))]
};

check()={
  my(d=n/3,D=2*d,m=s*n,C=polcyclo(m),big=poldegree(C),z=Mod(x,C));
  my(Hpoly=cheb(d,x)+1,H=bnfinit(Hpoly,1));
  certified(H,d);
  my(t=z^s+z^(m-s),S=Mod(from_sparse(gauss),C), w=t-S);
  if(evaluate(Hpoly,t)!=0 || S^2!=3*s,error("ambient quadratic compositum coordinates"));
  my(M=Mat(vector(D,j,as_column(w^(j-1),big))));
  if(matrank(M)!=D,error("primitive element"));
  my(R=x^D-coordinates(w^D,M,big));
  if(!polisirreducible(R) || evaluate(R,w)!=0,error("minimal polynomial"));
  my(red=polredabs(R,1),Q=red[1],old=red[2]);
  if(poldegree(Q)!=D || evaluate(R,old)!=0,error("reduced field"));
  my(T=evaluate(coordinates(t,M,big),old),A=evaluate(coordinates(S,M,big),old));
  if(evaluate(Hpoly,T)!=0 || A^2!=3*s || T-A!=old,error("compatible embeddings"));
  my(B=bnfinit(Q,1));
  certified(B,D);
  my(aut=apply(p->Mod(p,Q),nfgaloisconj(B.nf)));
  my(tau=select(p->evaluate(A,p)==-A && evaluate(T,p)==T,aut));
  my(gamma=select(p->evaluate(A,p)==A && evaluate(T,p)==cheb(4,T),aut));
  if(#tau!=1 || #gamma!=1,error("oriented automorphisms"));
  tau=tau[1]; gamma=gamma[1];

  my(beta=prod(j=1,#kernel,1-z^kernel[j]),half=(n+1)/2, eta=z^(s*half)+z^(m-s*half));
  if(beta!=Mod(from_sparse(prior_beta),C),error("beta original product"));
  my(rebuilt=concat(vector(d,j,evaluate(eta,z^lifts[j])),vector(2*d,j,evaluate(beta,z^cosets[j]))));
  if(rebuilt!=apply(v->Mod(from_sparse(v),C),prior_orbits),error("oriented orbit differs from fixed rank computation"));
  my(orig=apply(v->coordinates(v,M,big),rebuilt));
  my(all=apply(v->evaluate(v,old),orig));
  my(U=all[1..d],BP=all[d+1..2*d],BM=all[2*d+1..3*d]);
  my(Delta=vector(d,j,BP[j]/BM[j]));
  if(prod(j=1,d,U[j])!=-1,error("torsion witness in eta orbit"));
  for(j=1,d,
    if(evaluate(U[j],gamma)!=U[j%d+1] || evaluate(BP[j],gamma)!=BP[j%d+1] ||
       evaluate(BP[j],tau)!=BM[j] || evaluate(Delta[j],tau)*Delta[j]!=1,error("unit orbit action"));
  );
  my(HU=vector(d,j,cheb(half*powmod4[j],Mod(x,Hpoly))));
  if(apply(h->evaluate(h,T),HU)!=U,error("base orbit transport"));
  my(hc=apply(v->decompose(H,v,d),HU));
  my(uc=apply(v->decompose(B,v,D),U),bc=apply(v->decompose(B,v,D),concat(BP,BM)));
  my(dc=apply(v->decompose(B,v,D),concat(Delta,apply(v->1/v,Delta))));
  print("PARI|",version());
  print("PARAMETERS|",[s,n,d]);
  print("BNFCERTIFY|",[1,1]);
  print("CLASS_NUMBERS|",[H.no,B.no]);
  print("CLASS_INVARIANTS|",[H.cyc,B.cyc]);
  print("BASE_POLYNOMIAL|",coeffs(Hpoly,d+1));
  print("UNREDUCED_POLYNOMIAL|",coeffs(R,D+1));
  print("REDUCED_POLYNOMIAL|",coeffs(Q,D+1));
  print("UNREDUCED_GENERATOR_IN_REDUCED_BASIS|",encoded(old,D));
  print("T_IN_REDUCED_BASIS|",encoded(T,D));
  print("SQRT_IN_REDUCED_BASIS|",encoded(A,D));
  print("TAU_IN_REDUCED_BASIS|",encoded(tau,D));
  print("GAMMA_IN_REDUCED_BASIS|",encoded(gamma,D));
  print("AMBIENT_T_COORDINATES_SPARSE|",select(v->v[2]!=0,vector(big,i,[i-1,polcoef(lift(t),i-1)])));
  print("AMBIENT_ORBITS_IN_UNREDUCED_BASIS|",apply(v->encoded(v,D),orig));
  print("BASE_FUNDAMENTAL_UNITS|",apply(v->encoded(v,d),H.fu));
  print("UPPER_FUNDAMENTAL_UNITS|",apply(v->encoded(v,D),B.fu));
  print("BASE_U_ORBIT|",apply(v->encoded(v,d),HU));
  print("UPPER_U_ORBIT|",apply(v->encoded(v,D),U));
  print("UPPER_BETA_ORBIT|",apply(v->encoded(v,D),concat(BP,BM)));
  print("UPPER_DELTA_ORBIT|",apply(v->encoded(v,D),concat(Delta,apply(v->1/v,Delta))));
  print("BASE_U_SIGNED_COLUMNS|",hc);
  print("UPPER_U_SIGNED_COLUMNS|",uc);
  print("UPPER_BETA_SIGNED_COLUMNS|",bc);
  print("UPPER_DELTA_SIGNED_COLUMNS|",dc);
  print("BASE_LATTICE|",unit_lattice(hc,d));
  print("BETA_LATTICE|",unit_lattice(concat(uc,bc),D));
  print("DELTA_LATTICE|",unit_lattice(concat(uc,dc),D));
  print("TWO_ORBIT_LATTICES_CERTIFIED");
};
iferr(check(),err,print(err);quit(2));
quit(0);
