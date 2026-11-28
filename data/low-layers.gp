default(realprecision,280);f=895449;depth=2;
\\ The runner supplies q and depth. Print checked field data and action witnesses.
default(nbthreads,1);
setrand(1);

pol_coeffs(P,n)=vector(n,i,Str(polcoef(P,i-1)));
v_coeffs(v)=vector(#v,i,Str(v[i]));

certifyOrders(B,label)={
  my(n=poldegree(B.pol));
  print("POLYNOMIAL_COEFFS|",label,"|",pol_coeffs(B.pol,n+1));
  print("INTEGRAL_BASIS|",label,"|",vector(n,i,pol_coeffs(B.nf.zk[i],n)));
  for(i=1,#B.cyc,
    my(g=idealhnf(B.nf,B.gen[i]), r=B.cyc[i],
      P=idealpow(B.nf,g,r), w=bnfisprincipal(B,P,1),
      c=bnfisprincipal(B,g,0), hnf=idealhnf(B.nf,w[2]));
    if(c!=vector(#B.cyc,j,i==j)~ || w[1]!=vector(#B.cyc,j,0)~ || P!=hnf,
      error("class generator order HNF mismatch",i));
    print("ORDER|",label,"|",i,"|",r,"|",v_coeffs(w[2]),"|",hnf)
  )
};

action(B,g,label)={
  my(d=#B.cyc);
  my(matrix=vector(d,i,vector(d)));
  for(i=1,d,
    my(image=idealhnf(B.nf,nfgaloisapply(B.nf,g,B.gen[i])));
    my(witness=bnfisprincipal(B,image,1));
    my(product=idealhnf(B.nf,1));
    for(j=1,d,
      product=idealmul(B.nf,product,idealpow(B.nf,B.gen[j],witness[1][j]));
      matrix[i][j]=witness[1][j]%B.cyc[j]
    );
    my(quotient=idealhnf(B.nf,idealdiv(B.nf,image,product)));
    my(principal=idealhnf(B.nf,witness[2]));
    if(quotient!=principal,error("principal HNF mismatch"));
    print("WITNESS|",label,"|",i,"|",image,"|",witness[1],"|",witness[2],"|",principal)
  );
  print("ACTION|",label,"|",matrix);
};

checkfield(B,label)={
  if(bnfcertify(B)!=1,error("class group certification failed"));
  print("FIELD|",label,"|",B.disc,"|",B.cyc,"|",B.sign,"|",B.no,"|",B.pol);
  for(i=1,#B.cyc,print("GENERATOR|",label,"|",i,"|",idealhnf(B.nf,B.gen[i])));
  certifyOrders(B,label);
};

main(f,depth)={
  my(P,Q,E,C,R,a,b,tmp,F,label,automorphisms,n,autotau,autosigma,g,ag,bg,iterate);
  if(f<=0 || f%3 || quaddisc(f)!=f || depth!=2,error("invalid discriminant or depth"));
  P=x^2-f;
  Q=x^3-3*x+1;
  if(depth==3,Q=subst(Q,x,x^3-3*x));
  E=bnfinit(P,1);
  checkfield(E,"quadratic");
  action(E,-x,"quadratic_tau");
  C=polcompositum(P,Q,1)[1];
  R=C[1];
  a=C[2];
  b=C[3];
  if(a^2!=f,tmp=a;a=b;b=tmp);
  if(a^2!=f || subst(Q,x,b)!=0,error("invalid composite embeddings"));
  print("PRIMITIVE|sextic|",lift(Mod(x,R)));
  print("EMBEDDING_COEFFS|sqrt_f|",pol_coeffs(lift(a),6));
  print("EMBEDDING_COEFFS|t|",pol_coeffs(lift(b),6));
  print("EMBEDDINGS|",lift(a),"|",lift(b));
  F=bnfinit(R,1);
  label=if(depth==2,"sextic","degree18");
  checkfield(F,label);
  automorphisms=nfgaloisconj(F.nf);
  n=3^(depth-1);
  if(#automorphisms!=2*n,error("wrong number of automorphisms"));
  autotau=[];
  autosigma=[];
  for(i=1,#automorphisms,
    g=Mod(automorphisms[i],R);
    ag=subst(lift(a),x,g);
    bg=subst(lift(b),x,g);
    if(ag==-a && bg==b,autotau=lift(g));
    if(ag==a && bg==b^4-4*b^2+2,autosigma=lift(g))
  );
  if(#autotau==0 || #autosigma==0,error("automorphism orientation missing"));
  if(Mod(subst(autotau,x,autotau),R)!=Mod(x,R),error("quadratic generator has wrong order"));
  iterate=Mod(x,R);
  for(i=1,n,
    iterate=subst(autosigma,x,iterate);
    if(i==n/3 && iterate==Mod(x,R),error("cyclotomic generator has order too small"))
  );
  if(iterate!=Mod(x,R),error("cyclotomic generator has wrong order"));
  print("AUTOMORPHISM|tau|",autotau);
  print("AUTOMORPHISM|sigma|",autosigma);
  print("AUTOMORPHISM_COEFFS|tau|",pol_coeffs(autotau,6));
  print("AUTOMORPHISM_COEFFS|sigma|",pol_coeffs(autosigma,6));
  print("ORIENTATION|sigma|kappa=4|fixes_sqrt_f|t^4-4*t^2+2|order=",n);
  action(F,autotau,Str(label,"_tau"));
  action(F,autosigma,Str(label,"_sigma"));
  print("VERIFIED|",f,"|",depth);
};

iferr(main(f,depth),err,print("ERROR|",err);quit(2));
quit(0);
