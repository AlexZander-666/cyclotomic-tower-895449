k=2;
default(nbthreads,1);
default(realprecision,160);
setrand(1);

cheb(n,t)={
  my(a=2,b=t);
  for(i=1,n,my(c=t*b-a);a=b;b=c);
  a
};
field_poly(layer)=cheb(3^layer,x)+1;
coeff(a,d)=vector(d,i,polcoef(lift(a),i-1));

signed_coordinates(B,v,d)={
  my(c=bnfisunit(B,v));
  if(#c!=d,error("fundamental-unit coordinates"));
  c[d]%=2;
  if((-1)^c[d]*prod(i=1,d-1,B.fu[i]^c[i])!=v,error("signed coordinate roundtrip"));
  Vec(c)
};

check()={
  my(d=3^k,m=3*d,P=field_poly(k),B=bnfinit(P,1),t=Mod(x,P));
  my(cert=bnfcertify(B));
  if(cert!=1 || B.nf.sign!=[d,0] || B.nf.index!=1 || #B.fu!=d-1 || B.tu!=[2,-1],
     error("certified totally real unit basis"));
  my(tags=vector(d,i,lift(Mod(4,m)^(i-1))));
  my(T=vector(d,i,cheb(tags[i],t)), orbit=-T);
  if(#Set(T)!=d || sum(i=1,d,subst(P,x,T[i])!=0)>0,error("real embedding orbit"));
  my(eps_norms=vector(d-1,i,norm(B.fu[i])));
  if(sum(i=1,#eps_norms,abs(eps_norms[i])!=1)>0,error("fundamental unit norm"));
  my(abs_norms=apply(norm,orbit), wrong_sign_norms=apply(norm,T));
  if(abs_norms!=vector(d,i,1) || wrong_sign_norms!=vector(d,i,-1),error("absolute norm sign controls"));
  my(coords=vector(d,i,signed_coordinates(B,orbit[i],d)));
  my(wrong_sign=vector(d,i,signed_coordinates(B,T[i],d)));
  for(i=1,d,
    if(coords[i][d]==wrong_sign[i][d] || sum(j=1,d-1,coords[i][j]!=wrong_sign[i][j])>0 ||
       (-1)^coords[i][d]*prod(j=1,d-1,eps_norms[j]^coords[i][j])!=1,error("norm-normalized coordinates"));
  );

  my(pi_ratio=(2-cheb(4,t))/(2-t), half=lift(1/Mod(2,m)));
  my(pi_sqrt=cheb(half,t)+cheb((3*half)%m,t));
  if(pi_sqrt^2!=pi_ratio || norm(pi_ratio)!=1,error("pi-ratio square witness"));
  my(pi_coords=signed_coordinates(B,pi_ratio,d), pi_sqrt_coords=signed_coordinates(B,pi_sqrt,d));
  if(sum(i=1,d,pi_coords[i]%2)!=0 || sum(i=1,d-1,pi_coords[i]!=2*pi_sqrt_coords[i])>0,
     error("pi-ratio class"));

  print("PARI|",version());
  print("LAYER|",k);
  print("DEGREE|",d);
  print("ROOT_ORDER|",m);
  print("POLYNOMIAL|",coeff(P,d+1));
  print("CLASS_NUMBER|",B.no);
  print("BNFCERTIFY|",cert);
  print("FUNDAMENTAL_UNITS|",vector(d-1,i,coeff(B.fu[i],d)));
  print("FUNDAMENTAL_ABSOLUTE_NORMS|",eps_norms);
  print("ORBIT_TAGS|",tags);
  print("B_ORBIT|",apply(v->coeff(v,d),orbit));
  print("B_ABSOLUTE_NORMS|",abs_norms);
  print("B_SIGNED_COLUMNS|",coords);
  print("WRONG_SIGN_ABSOLUTE_NORMS|",wrong_sign_norms);
  print("WRONG_SIGN_SIGNED_COLUMNS|",wrong_sign);
  print("PI_RATIO|",coeff(pi_ratio,d));
  print("PI_RATIO_SQRT|",coeff(pi_sqrt,d));
  print("PI_RATIO_SIGNED_COORDINATES|",pi_coords);
  print("PI_RATIO_SQRT_SIGNED_COORDINATES|",pi_sqrt_coords);
  if(k,
    my(e=d/3, Q=field_poly(k-1), base_t=cheb(3,t));
    my(kernel_tags=vector(3,i,lift(Mod(4,m)^((i-1)*e))));
    my(kernel_roots=apply(a->cheb(a,t),kernel_tags));
    if(subst(Q,x,base_t)!=0 || #Set(kernel_roots)!=3 ||
       sum(i=1,3,cheb(3,kernel_roots[i])!=base_t)>0,error("oriented subfield and kernel embeddngs"));
    my(actual=vector(e,j,prod(i=0,2,orbit[j+i*e])));
    my(expected=vector(e,i,-cheb(tags[i]%(m/3),base_t)));
    if(actual!=expected || actual[1]==base_t,error("relative norm or mixed-layer wrong sign"));
    print("SUBFIELD_GENERATOR_IMAGE|",coeff(base_t,d));
    print("RELATIVE_NORM_KERNEL_TAGS|",kernel_tags);
    print("RELATIVE_NORM_ORBIT|",apply(v->coeff(v,d),actual));
    print("RELATIVE_NORM_TARGET_ORBIT|",apply(v->coeff(v,d),expected));
    print("MIXED_LAYER_WRONG_SIGN_TARGET|",coeff(base_t,d));
  );
  print("COHERENT_BASE_UNIT_ARITHMETIC_VERIFIED");
};
iferr(check(),err,print(err);quit(2));
quit(0);
