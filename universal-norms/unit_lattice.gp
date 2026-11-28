default(nbthreads,1); default(realprecision,160); default(parisizemax,2000000000);

coeff(a)=Col(vector(d,i,polcoef(lift(a),i-1)));
coeffstr(a)=vector(d,i,Str(polcoef(lift(a),i-1)));
cols(M)=vector(matsize(M)[2],i,Vec(M[,i]));
cyclo(k,t)={
  my(a=2,b=t);
  for(i=1,k,my(c=t*b-a);a=b;b=c);
  a
};
uvalue(A,B,T,S)={
  (A[1]+S*B[1]+sum(j=1,#A-1,(A[j+1]+S*B[j+1])*cyclo(j,T)))/12
};
substfield(u,w)=subst(lift(u),x,w);
decompose(v)={
  my(c=bnfisunit(B,v));
  if(#c!=d,error("unit decomposition unavailable"));
  c[d]=c[d]%2;
  if(ueval(c)!=v,error("unit exponent roundtrip"));
  c
};
ueval(c)=(-1)^c[d]*prod(i=1,d-1,eps[i]^c[i]);
free_exp(c)=Col(vector(d-1,i,c[i]));
sign_row(M)=vector(matsize(M)[2],i,M[d,i]);
unitfree(M)=matrix(d-1,matsize(M)[2],i,j,M[i,j]);
invimage(A,v)={
  my(c=matinverseimage(A,v));
  if(#c!=matsize(A)[2] || A*c!=v || sum(i=1,#c,denominator(c[i])!=1)>0,
     error("lattice membership"));
  c
};
smith(M)={
  my(a=vecsort(Vec(matsnf(M))));
  select(x->x>1,a)
};
verify_count(M,expected)={
  if(abs(matdet(M))!=expected,error("lattice index"));
};
check()={
  my(cache=read(binfile));
  if(type(cache)!="t_VEC" || #cache!=3,error("saved certified field"));
  B=cache[1]; S=cache[2]; T=cache[3]; Q=B.pol; d=poldegree(Q); eps=B.fu;
  if(d!=2*3^k || #eps!=d-1 || B.tu[1]!=2 || B.tu[2]!=-1,error("saved fundamental basis"));
  my(r=3^k, t_gamma=cyclo(4,T));
  if(S^2!=895449 || if(k,T^3-3*T+1,T+1),error("real basis"));
  my(xbase=vector(d,j,if(j<=r,T^(j-1),S*T^(j-r-1))));
  my(C=Mat(vector(d,j,coeff(xbase[j]))));
  my(pr=matsolve(C,coeff(Mod(x,Q))));
  my(tau_basis=vector(d,j,if(j<=r,T^(j-1),-S*T^(j-r-1))));
  my(gamma_basis=vector(d,j,if(j<=r,t_gamma^(j-1),S*t_gamma^(j-r-1))));
  my(xtau=tau_basis*pr, xgamma=gamma_basis*pr);
  if(substfield(Q,xtau) || substfield(Q,xgamma) ||
     substfield(S,xtau)!=-S || substfield(T,xtau)!=T ||
     substfield(S,xgamma)!=S || substfield(T,xgamma)!=t_gamma,error("oriented automorphisms"));
  if(substfield(xtau,xtau)!=Mod(x,Q) || substfield(xtau,xgamma)!=substfield(xgamma,xtau),
     error("automorphism identities"));
  my(w=Mod(x,Q));
  for(i=1,r,w=substfield(w,xgamma));
  if(w!=Mod(x,Q) || (k && xgamma==Mod(x,Q)),error("wrong gamma order"));

  my(TFULL=Mat(vector(d-1,j,decompose(substfield(eps[j],xtau)))));
  my(GFULL=Mat(vector(d-1,j,decompose(substfield(eps[j],xgamma)))));
  my(A=unitfree(TFULL), a=sign_row(TFULL), G=unitfree(GFULL), g=sign_row(GFULL));
  my(Id=matid(d-1));
  if(A^2!=Id || G^r!=Id || A*G!=G*A ||
     (a*Id+a*A)%2!=vector(d-1) ||
     (a*G+g-g*A-a)%2!=vector(d-1),error("signed basis action"));

  my(K=matkerint(Id+A));
  if(matsize(K)[2]!=r,error("negative rank"));
  my(par=(a*K)%2, H=matid(r), pivot=0);
  for(i=1,r,if(par[i],pivot=i;break));
  if(pivot,
    H[pivot,pivot]=2;
    for(j=1,r,if(j!=pivot,H[pivot,j]=-par[j]));
  );
  my(L=K*H);
  if((Id+A)*L!=matrix(d-1,r) || (a*L)%2!=vector(r),error("norm-one exponent lattice"));
  my(lunits=vector(r,j,ueval(concat(L[,j],[0]~))));
  for(j=1,r,if(lunits[j]*substfield(lunits[j],xtau)!=1,error("L basis not relative norm one")));
  if(pivot && ueval(concat(K[,pivot],[0]~))*substfield(ueval(concat(K[,pivot],[0]~)),xtau)!=-1,
     error("free negative parity witness"));
  if(substfield(-1,xtau)!=-1 || substfield(-1,xgamma)!=-1,error("torsion action"));

  my(U=uvalue(AT,BT,T,S));
  my(U0=uvalue(A0,B0,-1,S));
  my(orbit=vector(r));
  orbit[1]=U;
  for(i=2,r,orbit[i]=substfield(orbit[i-1],xgamma));
  for(i=1,r,
    if(substfield(orbit[i],xtau)!=1/orbit[i],error("circle unit relative norm"));
    if(substfield(orbit[i],xgamma)!=orbit[1+i%r],error("cycle labels"));
  );
  if(U==1 || U==1/U || U0==1/U0,error("orientation trivial"));
  if(k,
     if(#Set(orbit)!=r || orbit[2]==orbit[r] || prod(i=1,r,orbit[i])!=1/U0 ||
        prod(i=1,r,orbit[i])==U0,error("circle unit norm direction"));
  ,
     if(U!=U0,error("quadratic unit source"))
  );
  my(FULL=Mat(vector(r,j,decompose(orbit[j]))));
  my(Cir=Mat(vector(r,j,invimage(L,free_exp(FULL[,j])))));
  if(matdet(Cir)==0,error("circle unit rank"));
  my(Dlat=mathnf(Cir), full=smith(Dlat));
  my(I_D=prod(i=1,#full,full[i]));
  verify_count(Dlat,I_D);
  my(three=select(x->x>1,vector(#full,i,3^valuation(full[i],3))));
  my(jmax=if(#three,valuation(three[#three],3),0));
  my(Scale=3^jmax, Plat=mathnf(concat(Dlat,Scale*matid(r))));
  my(I_P=prod(i=1,#three,three[i]));
  verify_count(Plat,I_P);
  if(smith(Plat)!=three || I_D%I_P || (I_D/I_P)%3==0,error("prime-to-3 saturation"));
  my(D_in_P=Mat(vector(r,j,invimage(Plat,Dlat[,j]))));
  verify_count(D_in_P,I_D/I_P);
  my(primepart=smith(D_in_P));
  if(primepart!=select(x->x>1,vector(#full,i,full[i]/3^valuation(full[i],3))),error("prime-to-3 quotient factors"));

  my(Dsign=sign_row(FULL), omit=matrix(r+1,r+1,i,j,
      if(j<=r,if(i<=r,Cir[i,j],Dsign[j]),if(i==r+1,2,0))));
  verify_count(omit,2*I_D);
  my(Omit=smith(omit));
  if(prod(i=1,#Omit,Omit[i])!=2*I_D || invimage(L,vector(d-1)~)!=vector(r)~,
     error("omit minus-one test"));
  my(omit_sign=matinverseimage(omit,vector(r+1,i,i==r+1)~));
  if(#omit_sign && sum(i=1,#omit_sign,denominator(omit_sign[i])!=1)==0,
     error("lost order-two class not detected"));

  my(Pexp=L*Plat, Dexp=L*Dlat, punits=vector(r), dunits=vector(r));
  for(j=1,r,
    punits[j]=ueval(concat(Pexp[,j],[0]~));
    dunits[j]=ueval(concat(Dexp[,j],[0]~));
    if(punits[j]*substfield(punits[j],xtau)!=1,error("universal basis norm"));
    if(dunits[j]*substfield(dunits[j],xtau)!=1,error("D basis norm"));
    if(ueval(concat((L*Plat)[,j],[1]~))!=-punits[j],error("torsion lift"));
    invimage(Dlat,(I_D/I_P)*Plat[,j]);
  );

  print("FIELD_POLYNOMIAL|",vector(d+1,i,Str(polcoef(Q,i-1))));
  print("X_IN_REAL_PAIR_BASIS|",vector(d,i,Str(pr[i])));
  print("SQRT_COORDINATES|",coeffstr(S));
  print("T_COORDINATES|",coeffstr(T));
  print("TAU_ON_PRIMITIVE|",coeffstr(xtau));
  print("GAMMA_ON_PRIMITIVE|",coeffstr(xgamma));
  print("FUNDAMENTAL_UNITS|",vector(d-1,j,coeffstr(eps[j])));
  print("TAU_FREE_COLUMNS|",cols(A)); print("TAU_SIGN_ROW|",a);
  print("GAMMA_FREE_COLUMNS|",cols(G)); print("GAMMA_SIGN_ROW|",g);
  print("TORSION|",[-1,2,1,1]);
  print("ANTI_FREE_KERNEL_COLUMNS|",cols(K)); print("ANTI_NORM_SIGN_PARITY_ROW|",par);
  print("ANTI_NORM_SIGN_INDEX|",if(pivot,2,1));
  print("L_FREE_COLUMNS|",cols(L)); print("L_BASIS_UNITS|",vector(r,j,coeffstr(lunits[j])));
  print("U_ORBIT_COORDINATES|",vector(r,j,coeffstr(orbit[j])));
  print("U_ORBIT_FUNDAMENTAL_EXPONENT_COLUMNS_WITH_SIGN|",cols(FULL));
  print("U_ORBIT_COORDINATES_IN_L|",cols(Cir));
  print("D_HNF_IN_L_COLUMNS|",cols(Dlat)); print("D_HNF_EXPONENT_COLUMNS|",cols(Dexp));
  print("D_HNF_BASIS_UNITS|",vector(r,j,coeffstr(dunits[j])));
  print("V_HNF_IN_L_COLUMNS|",cols(Plat)); print("V_HNF_EXPONENT_COLUMNS|",cols(Pexp));
  print("V_BASIS_UNITS|",vector(r,j,coeffstr(punits[j])));
  print("D_IN_V_COLUMNS|",cols(D_in_P));
  print("L_MOD_D_SMITH|",full); print("L_MOD_V_SMITH|",three); print("V_MOD_D_SMITH|",primepart);
  print("INDICES|",[I_D,I_P,I_D/I_P]); print("SATURATION_MULTIPLIER|",Scale);
  print("OMIT_MINUS_ONE_NEGATIVE_CONTROL_SMITH|",Omit);
  print("OMIT_MINUS_ONE_NEGATIVE_CONTROL_INDEX|",2*I_D);
  print("GAMMA_DIRECTION_CONTROL|",if(k,[1,1,1],[1,0,0]));
  print("SIGNED_NORM_UNIT_LATTICES_EXACT");
};
iferr(check(),err,print(err);quit(2));
quit(0);
