default(nbthreads,1);
default(realprecision,160);

idealcols(M)=vector(#M,j,Vec(M[,j]));
matrixrows(M)=vector(matsize(M)[1],j,Vec(M[j,]));

check()={
  my(P=Polrev(polynomial),H=nfinit(P),t=Mod(x,P),pr2=idealprimedec(H,2)[1]);
  for(k=1,#samples,
    my(s=samples[k][1],rr=samples[k][2],p=apply(a->Mod(Polrev(a),P),samples[k][3]));
    my(pr=idealprimedec(H,s), ordered=vector(9,i,
        my(candidates=select(q->idealval(H,t-rr[i],q)>0,pr));
        if(#candidates!=1,error("directed prime"));
        candidates[1]));
    my(I=vector(9,i,idealhnf(H,ordered[i])));
    for(i=1,9,
      if(idealhnf(H,p[i])!=I[i] || norm(p[i])!=s,error("normalized principal generator HNF"));
    );
    my(D=matrix(9,9,i,j,(1-nfhilbert(H,p[i],p[j],pr2))/2));
    my(T=matrix(9,9,i,j,if(i==j,0,(1-nfhilbert(H,p[i],p[j],ordered[i]))/2)));
    my(R=matrix(9,9,i,j,(1-nfhilbert(H,p[j],3*s,ordered[i]))/2));
    print("ROW|",[s,apply(idealcols,I),matrixrows(D),matrixrows(T),matrixrows(R)]);
  );
  print("LOCAL_HILBERT_SYMBOLS_AND_DIRECTED_PRINCIPAL_IDEALS_VERIFIED");
};
iferr(check(),err,print(err);quit(2));
quit(0);
