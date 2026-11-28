default(nbthreads,1);

sparse(a)=select(v->v[2]!=0,vector(poldegree(lift(a))+1,i,[i-1,polcoef(lift(a),i-1)]));
autom(a,T,e)=subst(lift(a),x,T^e);

layer(s,n,T,m)={
  my(M=n*s,scale=m/M,h=(M+1)/2,v=T^(scale*h)+T^(scale*(M-h)));
  my(D=vector(s-1),count=0);
  for(j=0,s-1,my(e=1+n*j);if(e%s,count++;D[count]=e));
  if(count!=s-1,error("relative subgroup"));
  my(A=1,B=1);
  for(j=1,count,
    my(e=D[j],u=T^((scale*h*e)%m)+T^((-scale*h*e)%m));
    B*=u;
    if(kronecker(e,s)==1,A*=u);
  );
  [v,A,B]
};

check()={
  print("PARI|",version());
  for(i=1,#cases,
    my(s=cases[i][1],n=cases[i][2],m=3*n*s,T=Mod(x,polcyclo(m)));
    my(L=layer(s,n,T,m),U=layer(s,3*n,T,m),G=[1,1+n*s,1+2*n*s]);
    my(projected=vector(3,j,prod(h=1,3,autom(U[j],T,G[h]))));
    if(projected!=L,error("vertical exact norm"));
    print("ROW|",[s,n,apply(sparse,L),apply(sparse,U),apply(sparse,projected)]);
  );
  print("PARI_VERTICAL_CYCLOTOMIC_IDENTITIES_EXACT");
};
iferr(check(),err,print(err);quit(2));
quit(0);
