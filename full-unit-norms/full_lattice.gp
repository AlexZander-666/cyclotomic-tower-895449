default(nbthreads,1); default(realprecision,160); default(parisizemax,1000000000);

coeff(a)=vector(degree,i,Str(polcoef(lift(a),i-1)));
pcole(M)=vector(#M,j,Vec(M[,j]));
ueval(v,s)=(-1)^s*prod(i=1,r,eps[i]^v[i]);
tau(y)=subst(lift(y),x,tau_x);
gal_value(y)=subst(lift(y),x,gamma_x);
fixedsign(a,v)=lift(Mod(a*v,2));
membership(M,v)={
  my(c=matinverseimage(M,v));
  #c==#M && M*c==v && sum(i=1,#c,denominator(c[i])!=1)==0
};
coords(M,v)={
  my(c=matinverseimage(M,v));
  if(#c!=#M || M*c!=v || sum(i=1,#c,denominator(c[i])!=1),error("integral lattice coordinates"));
  c
};
smith(M)=select(x->x>1,vecsort(Vec(matsnf(M))));
detidx(M)=abs(matdet(M));
vectorbasis(i,n)=Col(vector(n,j,j==i));
parity_kernel(K,a)={
  if(!#K,return(K));
  my(par=vector(#K,i,fixedsign(a,K[,i])), pivot=0);
  for(i=1,#par,if(par[i],pivot=i;break));
  if(!pivot,return(K));
  my(H=matid(#par));
  H[pivot,pivot]=2;
  for(j=1,#par,if(j!=pivot,H[pivot,j]=-par[j]));
  K*H
};

check()={
  if(degree!=2*3^k || #eps!=r || poldegree(Q)!=degree || #L!=3^k || #V!=#L,error("dimensions"));
  my(X=Mod(x,Q), Id=matid(r), S=Mod(Polrev(sdata),Q), T=Mod(Polrev(tdata),Q));
  if(S^2!=895449 || tau(S)!=-S || tau(T)!=T || tau(tau_x)!=X ||
     subst(Q,x,tau_x)!=0 || tau(-1)!=-1,error("quadratic orientation"));
  if(if(k,T^3-3*T+1,T+1),error("real cyclotomic root"));
  if(gal_value(S)!=S || gal_value(T)!=T^4-4*T^2+2 || gal_value(gal_value(gal_value(X)))!=X || subst(Q,x,gamma_x)!=0,
     error("cyclotomic orientation"));
  for(i=1,r,
    if(tau(eps[i])!=ueval(A[,i],a[i]),error("signed tau certificate"));
  );
  if(A^2!=Id,error("tau action period"));
  my(D=Id-A);
  for(i=1,#L,if(ueval(L[,i],0)*tau(ueval(L[,i],0))!=1,error("L actual positive norm")));
  for(i=1,#V,
    coords(L,V[,i]);
    if(ueval(V[,i],0)*tau(ueval(V[,i],0))!=1,error("V actual positive norm"));
  );
  my(V_in_L=Mat(vector(#V,i,coords(L,V[,i]))));
  my(L_over_V=smith(V_in_L));
  my(ps=matkerint(D), P=parity_kernel(ps,a));
  if(#P!=r-#L,error("fixed unit rank"));
  for(i=1,#P,if(tau(ueval(P[,i],0))!=ueval(P[,i],0),error("P signed fixed basis")));
  my(PL=mathnf(concat(P,L)), PV=mathnf(concat(P,V)));
  my(Rho=(2-gal_value(T))/(2-T), rho=Rho, rho_exps=List());
  if(k,
    my(p1=ueval(P[,1],0),p2=ueval(P[,2],0));
    for(j=1,3,
      my(found=List());
      for(u=-4,4,for(v=-4,4,
        my(candidate=p1^u*p2^v);
        if(candidate==rho,listput(found,[u,v,0]));
        if(-candidate==rho,listput(found,[u,v,1]));
      ));
      if(#found!=1,error("actual rho orbit relative to P"));
      listput(rho_exps,found[1]);
      rho=gal_value(rho);
    );
    if(rho!=Rho || gal_value(Rho)==gal_value(gal_value(Rho)),error("rho direction"));
  ,
    if(Rho!=1,error("base rho"));
  );
  my(rho_smith=if(k,smith(mathnf(Mat(vector(3,j,Col(rho_exps[j][1..2]))))),[]));
  my(ker=matkerint(concat(D,-V)));
  if(#ker!=r,error("W preimage rank"));
  my(W=mathnf(matrix(r,r,i,j,ker[i,j])));
  my(W_n=matrix(#V,r,i,j,coords(V,D*W[,j])[i]));
  for(j=1,#W,
    my(z=ueval(W[,j],0), sign=fixedsign(a,W[,j]), plus=(Id+A)*W[,j]);
    if(#P,coords(P,plus),if(plus!=vector(r)~,error("empty P basis")));
    if(z/tau(z)!=ueval(V*W_n[,j],sign) || z*tau(z)!=ueval(plus,sign),
       error("W polynomial norm and ratio"));
  );
  my(PV_in_W=Mat(vector(r,i,coords(W,PV[,i]))));
  my(PV_in_PL=Mat(vector(r,i,coords(PL,PV[,i]))));
  my(E_PL=smith(PL), W_PV=smith(PV_in_W), E_W=smith(W));
  if(E_PL!=W_PV || E_W!=L_over_V || smith(PV_in_PL)!=L_over_V,error("Smith pairing"));
  if(detidx(W)!=prod(i=1,#L_over_V,L_over_V[i]) || detidx(W)%2==0 ||
     detidx(PV)!=detidx(W)*detidx(PV_in_W) || detidx(PL)!=detidx(PV_in_W),error("glue indices"));
  for(i=1,r,
    coords(PL,2*vectorbasis(i,r));
    coords(PV,2*W[,i]);
  );
  my(PV_without_torsion=matrix(r+1,r+1,i,j,if(j<=r && i<=r,PV[i,j],if(i==r+1 && j==i,2,0))));
  my(W_lift=matrix(r+1,r+1,i,j,if(j<=r && i<=r,W[i,j],if(i==r+1 && j==i,1,0))));
  my(omit=Mat(vector(r+1,i,coords(W_lift,PV_without_torsion[,i]))));
  if(detidx(omit)!=2*detidx(PV_in_W) || membership(omit,vectorbasis(r+1,r+1)),
     error("omit torsion glue control"));

  my(reps=List(), mix=List(), last=if(#E_W,E_W[#E_W],1));
  for(i=0,2^r-1,
    my(v=Col(vector(r,j,bittest(i,r-j))));
    if(sum(j=1,#reps,membership(PL,v-reps[j]))==0,listput(reps,v))
  );
  if(#reps!=detidx(PL),error("all E/PL classes"));
  for(i=1,#reps,
    my(v0=reps[i], v=last*v0, z=ueval(v,0), cc=coords(V,D*v), neg=fixedsign(a,v));
    my(corr=(last-1)/2, norm_v0=(Id+A)*v0, norm_s=fixedsign(a,v0));
    my(normal_v=v0+corr*D*v0, normal_s=(corr*norm_s)%2);
    my(z0=ueval(v0,0), normalized=ueval(normal_v,normal_s), norm_z=z0*tau(z0));
    coords(W,v);
    coords(W,normal_v);
    coords(PL,v-v0);
    coords(PV,normal_v-v);
    coords(V,D*normal_v);
    if(z/tau(z)!=ueval(V*cc,neg),error("glue quotient actual ratio"));
    if(norm_z!=ueval(norm_v0,norm_s) || normalized*tau(normalized)!=norm_z ||
       normalized!=z0*(z0/tau(z0))^corr ||
       normalized/tau(normalized)!=(z0/tau(z0))^last,error("norm-preserving mixed lifts"));
    if(i>1 && (membership(PV,v) || tau(z)==z || z*tau(z)==1),
       error("glue representative lies in pure factors"));
    for(j=1,i-1,if(membership(PV,v-last*reps[j]),error("glue duplicate")));
    listput(mix,[Vec(v0),Vec(v),0,coeff(z),Vec(cc),neg,coeff(z/tau(z)),
                 Vec(normal_v),normal_s,coeff(normalized),coeff(norm_z)]);
  );
  my(bad=0);
  for(i=1,r,if(!membership(W,vectorbasis(i,r)),bad=i;break));
  if(!bad || membership(V,D*vectorbasis(bad,r)),error("nonuniversal fundamental unit"));
  my(badL=coords(L,D*vectorbasis(bad,r)));
  my(badV=matsolve(V_in_L,badL));
  if(ueval(D*vectorbasis(bad,r),fixedsign(a,vectorbasis(bad,r)))!=eps[bad]/tau(eps[bad]),
     error("wrong nonuniversal ratio"));
  if(sum(i=1,#badV,denominator(badV[i])!=1)==0,error("nonuniversal denominator control"));

  print("RHO_IN_P_ORBIT_EXPONENTS_WITH_SIGN|",Vec(rho_exps));
  print("P_MOD_RHO_AND_TORSION_SMITH|",rho_smith);
  print("P_FREE_COLUMNS|",pcole(P)); print("L_FREE_COLUMNS|",pcole(L)); print("V_FREE_COLUMNS|",pcole(V));
  print("W_FREE_COLUMNS|",pcole(W)); print("PL_FREE_COLUMNS|",pcole(PL)); print("PV_FREE_COLUMNS|",pcole(PV));
  print("W_RATIO_EXPONENT_COLUMNS_IN_V|",pcole(W_n));
  print("W_RATIO_SIGN_ROW|",vector(r,i,fixedsign(a,W[,i])));
  print("P_BASIS_POLYNOMIAL_COORDINATES|",vector(#P,i,coeff(ueval(P[,i],0))));
  print("W_BASIS_POLYNOMIAL_COORDINATES|",vector(r,i,coeff(ueval(W[,i],0))));
  print("E_MOD_P_L_SMITH|",E_PL); print("W_MOD_P_V_SMITH|",W_PV); print("E_MOD_W_SMITH|",E_W);
  print("E_MOD_P_V_SMITH|",smith(PV)); print("P_L_MOD_P_V_SMITH|",smith(PV_in_PL));
  print("OMIT_MINUS_ONE_SMITH|",smith(omit));
  print("INDICES|",[detidx(W),detidx(PL),detidx(PV_in_W),detidx(PV),detidx(PV_in_PL)]);
  print("NEGATIVE_FUNDAMENTAL_UNIT|",bad);
  print("NEGATIVE_RATIO_COORDINATES_IN_V|",vector(#badV,i,Str(badV[i])));
  print("MIXED|",Vec(mix));
  print("EXACT_FULL_UNIT_NORM_LATTICE");
};
iferr(check(),err,print(err);quit(2));
quit(0);
