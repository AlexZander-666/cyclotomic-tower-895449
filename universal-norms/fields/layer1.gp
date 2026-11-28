P=Polrev([-717992086098793283,5372688,2405486734812,2,-2686353,0,1]);
S0=Mod(Polrev([-2702454535602/1701910017987875209,-9573273251538062291/5105730053963625627,-2586853/1701910017987875209,2375791357590/1701910017987875209,1/5105730053963625627,-795954/1701910017987875209]),P);
T0=Mod(Polrev([-2702454535602/1701910017987875209,-4467543197574436664/5105730053963625627,-2586853/1701910017987875209,2375791357590/1701910017987875209,1/5105730053963625627,-795954/1701910017987875209]),P);
Tau0=Mod(Polrev([-5404909071204/1701910017987875209,-14040816449112498955/5105730053963625627,-5173706/1701910017987875209,4751582715180/1701910017987875209,2/5105730053963625627,-1591908/1701910017987875209]),P);
Gam0=Mod(Polrev([-380992874074426165648255/1701910017987875209,14040807005364686455/5105730053963625627,2552875718004716185/5105730053963625627,-4751580725290/1701910017987875209,-1425467650970/5105730053963625627,4775722/5105730053963625627]),P);

if(S0^2!=895449 || T0^3-3*T0+1 || T0-S0!=Mod(x,P),error("source primitive element"));
if(subst(lift(T0),x,Tau0)!=T0 || subst(lift(S0),x,Tau0)!=-S0,error("source tau"));
if(subst(lift(T0),x,Gam0)!=T0^4-4*T0^2+2 || subst(lift(S0),x,Gam0)!=S0,error("source gamma"));
red=polredabs(P,1);
Q=red[1]; oldx=red[2];
if(poldegree(Q)!=6 || subst(P,x,oldx)!=0,error("polredabs map"));
S=subst(lift(S0),x,oldx);
T=subst(lift(T0),x,oldx);
if(S^2!=895449 || T^3-3*T+1 || T-S!=oldx,error("transport to reduced field"));
binfile="layer1.bnf";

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
