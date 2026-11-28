default(nbthreads,1);
default(realprecision,certprec);
setrand(1);

rows(M)=vector(matsize(M)[1],i,Vec(M[i,]));
coeff(P)=vector(poldegree(lift(P))+1,i,polcoef(lift(P),i-1));
{if((root^2-2)%ell || Mod(1+root,ell)^((ell-1)/3)!=1,error("bad conductor residue conditions"));

AA=bnfinit(y^2-2,1);
if(AA.no!=1 || !bnfcertify(AA),error("base class number differs"));
CP=polsubcyclo(ell,3);
if(type(CP)!="t_POL" || poldegree(CP)!=3 || nfinit(CP).disc!=ell^2,error("not the unique conductor cubic"));
RR=rnfinit(AA.nf,CP);
BB=bnfinit(RR.polabs,1);
if(!bnfcertify(BB) || BB.nf.sign!=[6,0],error("uncertified upper class group"));

I0=idealadd(AA.nf,idealhnf(AA.nf,ell),idealhnf(AA.nf,y-root));
V0=bnfisprincipal(AA,I0,3);
if(idealnorm(AA.nf,I0)!=ell || idealhnf(AA.nf,V0[2])!=I0,error("base prime ideal identity"));
J0=rnfidealup(RR,I0,1);
Q=idealprimedec(BB.nf,ell);
if(#Q!=2 || vector(2,i,[Q[i].e,Q[i].f])!=[[3,1],[3,1]],error("not the two total ramification primes"));
P0=select(q->idealpow(BB.nf,q,3)==J0,Q);
if(#P0!=1,error("could not identify the oriented upper prime"));
P0=P0[1];
PP=idealhnf(BB.nf,P0);
if(idealnorm(BB.nf,PP)!=ell,error("upper norm ideal differs"));
upbase=rnfeltreltoabs(RR,nfbasistoalg(AA.nf,V0[2]));
if(idealhnf(BB.nf,upbase)!=J0,error("extended base principal cube identity"));

V=bnfisprincipal(BB,PP,3);
primary=idealhnf(BB.nf,1);
for(j=1,#BB.cyc,primary=idealmul(BB.nf,primary,idealpow(BB.nf,BB.gen[j],V[1][j])));
if(idealmul(BB.nf,primary,idealhnf(BB.nf,V[2]))!=PP,error("upper ideal class/principal witness"));
if(vecsum(vector(#BB.cyc,j,abs(V[1][j]*3%BB.cyc[j]))),error("upper oriented class not killed by 3"));
P1=select(q->idealhnf(BB.nf,q)!=PP,Q)[1];
V1=bnfisprincipal(BB,P1,3);
if(vecsum(vector(#BB.cyc,j,abs((V[1][j]+V1[1][j])%BB.cyc[j]))),error("conjugate ideal classes fail to cancel"));
W=idealmul(BB.nf,Q[1],Q[2]);
W0=bnfisprincipal(BB,W,3);
if(idealhnf(BB.nf,W0[2])!=W,error("product of two ramified ideals not principal"));
print("PARI|",version());
print("FIELDS|",coeff(CP),"|",coeff(RR.polabs),"|",BB.nf.disc,"|",BB.no,"|",BB.cyc);
print("BASE|",rows(I0),"|",vector(2,j,Str(V0[2][j])));
print("UPPER|",rows(PP),"|",rows(J0),"|",Vec(V[1]),"|",vector(6,j,Str(V[2][j])),"|",rows(W),"|",vector(6,j,Str(W0[2][j])));
print("CLASSES|",vector(#BB.gen,j,rows(idealhnf(BB.nf,BB.gen[j]))),"|",Vec(V1[1]));
print("INTEGRAL_BASIS|",vector(6,i,vector(6,j,Str(polcoef(BB.nf.zk[i],j-1)))));
GABS=nfbasistoalg(BB.nf,V[2]);
GNORM=nfeltnorm(BB.nf,GABS);
GCHAR=charpoly(GABS);
GREL=lift(rnfeltabstorel(RR,GABS));
if(V[1]==0*V[1] && (abs(GNORM)!=ell || denominator(GCHAR)!=1),
  error("principal multiplier is not an integral element of signed absolute norm ell"));
print("MULTIPLIER|",Str(GNORM),"|",vector(7,j,Str(polcoef(GCHAR,j-1))),
      "|",vector(3,i,vector(2,j,Str(polcoef(lift(polcoef(GREL,i-1)),j-1)))));
print("TERMINAL|",ell,"|",if(V[1]==0*V[1],3,1));
};
quit;
