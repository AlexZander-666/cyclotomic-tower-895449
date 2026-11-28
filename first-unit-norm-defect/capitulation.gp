default(nbthreads,1);
default(realprecision,120);
setrand(1);

rows(M)=vector(matsize(M)[1],i,Vec(M[i,]));
pcoeffs(P,n)=vector(n,i,Str(polcoef(lift(P),i-1)));
basis(N)=vector(poldegree(N.pol),i,pcoeffs(N.zk[i],poldegree(N.pol)));
defect(P,e)=sum(i=1,#e,abs(e[i]%P[i]));

{ exact_up(A,B,R,I) =
  my(J=rnfidealup(R,I,1), J2=idealhnf(B.nf,0));
  for(i=1,matsize(I)[2],
    my(a=rnfeltreltoabs(R,nfbasistoalg(A.nf,I[,i])));
    J2=idealadd(B.nf,J2,idealhnf(B.nf,a));
  );
  if(J!=J2,error("relative extension differs from sum of absolute principal ideals"));
  J;
}

{ check_candidate(p,A) =
  my(R=rnfinit(A.nf,x^3-3*x+1), B=bnfinit(R.polabs,1));
  my(O=A.cyc, b=B.cyc, selected=select(i->O[i]%3==0,vector(#O,i,i)), images=[]);
  if(!bnfcertify(B),error("uncertified upper class group"));
  for(i=1,#O,
    my(J=exact_up(A,B,R,idealhnf(A.nf,A.gen[i])));
    images=concat(images,[Vec(bnfisprincipal(B,J,0))]);
    if(defect(b,images[i]*O[i]),error("class map does not respect source order"));
  );
  print("CANDIDATE|",p,"|",B.no,"|",b,"|",images);
  my(found=0, num=3^#selected);
  for(t=1,num-1,
    my(src=vector(#O),u=t,I0=idealhnf(A.nf,1), target=vector(#b));
    for(i=1,#selected,
      my(j=selected[i]);
      src[j]=(u%3)*(O[j]/3);
      u=u\3;
      if(src[j],
        I0=idealmul(A.nf,I0,idealpow(A.nf,A.gen[j],src[j]));
        target+=src[j]*images[j];
      );
    );
    my(J=exact_up(A,B,R,I0), coords=Vec(bnfisprincipal(B,J,0)));
    if(defect(b,coords-target),error("independent direct coordinates disagree"));
    print("THREE_TORSION|",p,"|",src,"|",coords);
    if(defect(b,coords)==0,
      my(v=bnfisprincipal(B,J,3), g=nfbasistoalg(B.nf,v[2]));
      my(h=rnfeltnorm(R,rnfeltabstorel(R,g)));
      if(defect(O,Vec(bnfisprincipal(A,I0,0))-src),error("source ideal class changed"));
      if(idealhnf(B.nf,g)!=J,error("upper principal ideal identity"));
      if(idealhnf(A.nf,h)!=idealpow(A.nf,I0,3),error("relative norm ideal identity"));
      print("WITNESS|",p,"|",src,"|",rows(I0),"|",rows(J),"|",Vec(v[2]),"|",pcoeffs(h,2));
      if(!found,
        print("FIELDS|",p,"|",pcoeffs(A.pol,3),"|",pcoeffs(B.pol,7),"|",basis(A.nf),"|",basis(B.nf));
        my(vrel=lift(rnfeltabstorel(R,g)));
        print("GENERATOR_TOWER|",p,"|",vector(3,i,pcoeffs(polcoef(vrel,i-1),2)));
      );
      found++;
    );
  );
  found;
}

{ main() =
  my(candidates=List(), hit=0);
  print("PARI|",version());
  forprime(p=7,upper-1,
    if(p%4!=3,next);
    my(A=bnfinit(y^2-3*p,1));
    if(!bnfcertify(A),error("uncertified quadratic class group"));
    if(A.nf.disc!=3*p,error("wrong quadratic discriminant"));
    print("BASE|",p,"|",A.no,"|",A.cyc,"|",A.nf.disc);
    if(A.no%3==0,listput(candidates,p));
  );
  for(i=1,#candidates,
    my(p=candidates[i],A=bnfinit(y^2-3*p,1));
    if(check_candidate(p,A),hit=p;break);
  );
  if(hit!=107,error("first capitulation differs from expected 107"));
  my(K=y^2-321,T=x^3-3*x+1,R=rnfinit(nfinit(K),T));
  my(eps=Mod(215+12*y,K), expected=Mod(12*y-215,K));
  my(V=rnfisnorm(rnfisnorminit(K,T,1),eps), a=V[1], ab=rnfeltreltoabs(R,a));
  if(V[2]!=1 || rnfeltnorm(R,a)!=eps,error("field-element norm witness"));
  if(rnfeltnorm(R,-1/a)!=expected,error("inverse direction"));
  my(coords=Vec(nfalgtobasis(nfinit(R.polabs),ab)), den=lcm(vector(#coords,i,denominator(coords[i]))));
  if(den==1,error("field-element norm witness is integral"));
  print("FIELD_NORM_WITNESS|",hit,"|",pcoeffs(eps,2),"|",vector(3,i,pcoeffs(polcoef(lift(a),i-1),2)),"|",den,"|",vector(6,i,Str(coords[i])));
  my(z=Mod(15-3*x,T), rr=Mod(y,K), vshort=Mod(lift((z+rr)/(z-rr)),T));
  if(rnfeltnorm(R,z+rr)!=969*(18+rr) || rnfeltnorm(R,z-rr)!=969*(18-rr),
    error("short numerator or denominator norm"));
  if(rnfeltnorm(R,vshort)!=eps,error("short witness norm"));
  my(vcoord=Vec(nfalgtobasis(nfinit(R.polabs),rnfeltreltoabs(R,vshort))));
  my(vden=lcm(vector(#vcoord,i,denominator(vcoord[i]))));
  if(vden==1,error("short witness is integral"));
  print("SHORT_FIELD_NORM_WITNESS|",hit,"|",vector(3,i,pcoeffs(polcoef(lift(vshort),i-1),2)),
        "|",vden,"|",vector(6,i,Str(vcoord[i])));
  print("TERMINAL|",hit,"|",#candidates);
}
main();
quit;
