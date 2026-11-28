Q=x^2-x-223862; S=2*Mod(x,Q)-1; T=-1;

if(S^2!=895449,error("quadratic embedding"));
binfile="layer0.bnf";

default(nbthreads,1); default(realprecision,160); default(parisizemax,2000000000);
setrand(1);
coeffs(a,n)=vector(n,i,Str(polcoef(lift(a),i-1)));
cert()={
  my(B=bnfinit(Q,1));
  if(bnfcertify(B)!=1,error("bnfcertify"));
  my(d=poldegree(Q), base=B.fu);
  if(B.nf.sign!=[d,0] || #base!=d-1 || B.tu[1]!=2 || B.tu[2]!=-1,
     error("incorrect signature or roots of unity"));
  if(#Set(base)!=#base,error("duplicate fundamental units"));
  for(i=1,#base,
    if(idealhnf(B.nf,base[i])!=idealhnf(B.nf,1),error("nonunit fundamental basis"));
    my(c=bnfisunit(B,base[i]));
    if(#c!=d || c[i]!=1 || sum(j=1,d,abs(c[j]))!=1,error("fundamental basis extraction"));
  );
  print("PARI_VERSION|",Str(version()));
  print("FIELD_POLY|",coeffs(Q,d+1));
  print("SQRT|",coeffs(S,d));
  print("T|",coeffs(T,d));
  print("UNIT_BASIS|",vector(#base,j,coeffs(base[j],d)));
  print("INTEGRAL_BASIS|",vector(d,j,coeffs(B.nf.zk[j],d)));
  print("DISCRIMINANT|",B.nf.disc);
  print("CLASS_NUMBER|",B.no);
  C=[B,S,T];
  writebin(binfile,C);
  print("CERTIFIED_BNF_AND_UNITS");
};
iferr(cert(),err,print(err);quit(2));
quit(0);
