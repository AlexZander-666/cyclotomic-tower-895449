default(nbthreads,1);
default(realprecision,120);
setrand(1);

verify()={
  my(f=895449,B=bnfinit(x^2-f,1),w=(x-1)/2,P,Q,a,b,alpha1,alpha2);
  if(bnfcertify(B)!=1 || B.disc!=f || B.cyc!=[9,3],error("base class group certification failed"));
  P=idealadd(B.nf,idealhnf(B.nf,2),idealhnf(B.nf,w));
  Q=idealadd(B.nf,idealhnf(B.nf,5),idealhnf(B.nf,w-1));
  if(idealnorm(B.nf,P)!=2 || idealnorm(B.nf,Q)!=5,error("wrong named ideal norms"));
  a=bnfisprincipal(B,P,0);b=bnfisprincipal(B,Q,0);
  if(gcd(matdet(Mat([a,b])),3)!=1,error("named classes do not generate"));
  if(lcm(vector(2,i,B.cyc[i]/gcd(a[i],B.cyc[i])))!=9,error("wrong order for P"));
  if(lcm(vector(2,i,B.cyc[i]/gcd(b[i],B.cyc[i])))!=3,error("wrong order for Q"));
  alpha1=-5210-11*w;alpha2=9745595775151-20619453606*w;
  if(idealpow(B.nf,P,9)!=idealhnf(B.nf,alpha1) || idealpow(B.nf,Q,3)!=idealhnf(B.nf,alpha2),
     error("frozen principal powers do not match the named primes"));
  print("CLASS|",f,"|",B.cyc,"|",a,"|",b);
  print("VERIFIED|bnfcertify=1|P=(2,w)|Q=(5,w-1)|P^9|Q^3");
}
iferr(verify(),e,print("ERROR|",e);quit(2));
quit(0);
