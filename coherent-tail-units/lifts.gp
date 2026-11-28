require(ok, message) = if(!ok, error(message));
act(v, a, z) = subst(lift(v), 'x, z^a);
embed(v, z) = subst(lift(v), 'x, z^3);
unit(v) = my(p = minpoly(v, 'y)); denominator(p)==1 && pollead(p)==1 && abs(polcoef(p,0))==1;

lift_values(k, exponents) = {
  my(hcon=3^(k+1), m=7*hcon, d=3^k, z=Mod('x, polcyclo(m)));
  my(g, fh, ff, tau, t, r, w, xk, yk, zk, shadow, unsigned, square_root, u);
  require(#exponents==d, "wrong exponent length");
  g=select(j -> gcd(j,m)==1,[1..(m-1)/2]);
  r=z^7+z^-7;
  w=sum(j=1,21,kronecker(21,j)*z^(3^k*j));
  require(w^2==21, "wrong standard quadratic Gauss sum");
  fh=select(j -> act(r,j,z)==r,g);
  ff=select(j -> act(w,j,z)==w,fh);
  require(#g==6*d && #fh==6 && #ff==3, "wrong fixed field degrees");
  require(ff==select(j -> kronecker(21,j)==1,fh), "wrong quadratic character");
  tau=select(j -> act(w,j,z)==-w,fh)[1];
  t=select(j -> act(w,j,z)==w && act(r,j,z)==act(r,2,z),g)[1];
  require(act(r,t^d,z)==r && act(w,t^d,z)==w, "correct lift does not have order dividing d");
  if(k>0, require(act(r,t^(d/3),z)!=r, "correct lift order is too small"));
  require(act(w,2^d,z)==-w && act(r,2^d,z)==r && act(w,2^(2*d),z)==w, "wrong arithmetic lift order");

  xk=prod(i=1,#ff,act(z^((m-1)/2)*(1+z),ff[i],z));
  require(act(xk,-1,z)==xk && select(j -> act(xk,j,z)==xk,ff)==ff, "source is outside F");
  require(act(xk,t^d,z)==xk && act(xk,2^d,z)==act(xk,tau,z), "wrong action on actual source");
  yk=xk*act(xk,tau,z);
  u=(z^7)^((hcon-1)/2)*(1+z^7);
  require(yk==u/act(u,lift(Mod(7,hcon)^-1),z), "wrong horizontal unit norm");
  require(prod(i=0,d-1,act(yk,t^i,z))==1, "orbit product must be one");
  if(k==1,
    require(yk==-r^2-2*r && subst('x^3-3*'x+1,'x,r)==0,"wrong nontrivial square class witness");
    require(polsturm('x^3-3*'x+1,[3/2,8/5])==1,"largest real embedding interval missing");
    print("Y1_NEGATIVE_AT_LARGEST_REAL_ROOT=1");
  );

  zk=prod(i=0,d-1,act(xk,t^i,z)^exponents[i+1]);
  shadow=prod(i=0,d-1,act(xk,2^i,z)^exponents[i+1]);
  unsigned=prod(i=0,d-1,act(xk,t^i,z)^(exponents[i+1]%2));
  if(k==0,
    require(exponents==[0] && yk==1 && zk==1, "wrong bottom layer"),
    require(vecmin(exponents)<0, "test lost its negative exponents");
    require(exponents[1]%2==0 && sum(i=2,d,exponents[i]%2)==d-1, "prototype must represent f=1");
    square_root=prod(i=0,d-1,act(yk,t^i,z)^((exponents[i+1]+(i>0))/2));
    require(zk*act(zk,tau,z)==yk*square_root^2, "target square class does not match y");
  );
  require(unit(xk) && unit(yk) && unit(zk), "nonunit in field check");
  print("LAYER=",k," D=",d," INTEGER_WORD=",exponents," FIXING_F0_LIFT_REP=",t," TAU_REP=",tau);
  print("LIFT_ORDER=",d," ARITHMETIC_2_ORDER=",2*d," X_FIXED_BY_2_TO_D=",act(xk,2^d,z)==xk);
  print("X_COORDINATES=",lift(xk),"\nY_COORDINATES=",lift(yk),"\nZ_COORDINATES=",lift(zk));
  if(k>0,print("SQUARE_FACTOR_COORDINATES=",lift(square_root)));
  [z,r,w,t,xk,yk,zk,shadow,unsigned];
};

vertical(v, power, z, d) = prod(j=0,2,act(v,power^(j*d),z));
main() = {
  my(words=[[0],[-2,1,1],[-4,-1,-1,1,1,1,1,1,1]], layers, upper, lower, z, t, d, w, unsigned_delta, wrong_delta);
  layers=vector(3,j,lift_values(j-1,words[j]));
  for(k=1,2,
    lower=layers[k]; upper=layers[k+1]; z=upper[1]; t=upper[4]; d=3^(k-1);
    require(act(embed(lower[2],z),t,z)==embed(act(lower[2],lower[4],lower[1]),z), "upper lift fails on H below");
    require(embed(lower[3],z)==upper[3] && act(upper[3],t,z)==upper[3], "upper lift fails on F0 below");
    for(j=5,7, require(vertical(upper[j],t,z,d)==embed(lower[j],z), "wrong exact vertical norm"));
    unsigned_delta=vertical(upper[9],t,z,d)!=embed(lower[9],z);
    wrong_delta=vertical(upper[8],t,z,d)!=embed(lower[8],z);
    if(k==2,require(unsigned_delta && wrong_delta,"upper layer lost its exact-equality negative controls"));
    print("TRANSITION=",k,"->",k-1," EXACT_X_Y_Z_NORMS=1 UNSIGNED_NORM_DIFFERS=",unsigned_delta," ARITHMETIC_LIFT_NORM_DIFFERS=",wrong_delta);
  );
  print("EXACT_INTEGRAL_LIFTS_S7_VERIFIED");
};

iferr(main(), E, print(Str(E)); quit(1));
quit(0);
