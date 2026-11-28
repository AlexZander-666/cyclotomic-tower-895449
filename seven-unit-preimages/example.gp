check(ok, label) = if(!ok, error(label));
cyclounit(root, m) = root ^ ((m - 1) / 2) * (1 + root);
act(v, a, z) = subst(lift(v), 'x, z ^ a);
coords(v, n) = vector(n, j, polcoef(lift(v), j - 1));
poly(v) = sum(j = 1, #v, v[j] * 'x ^ (j - 1));
intpoly(v) = denominator(v) == 1;
absunit(v, y) = my(p = minpoly(v, y)); intpoly(p) && abs(polcoef(p, 0)) == 1;

main() = {
  my(m = 63, f = polcyclo(m), z = Mod('x, f), z9 = z^7, t = z9 + z9^-1);
  my(a = cyclounit(z, 63), h = cyclounit(z9, 9), g, kh, kf, tau, d, v, vs, tv, n, n2);
  my(base = 'x^3 - 3*'x + 1, cells = [[-19/10,-9/5],[3/10,2/5],[151/100,8/5]]);
  my(b, c, w, rp, s, polynomials, bits, rank, t21, d21, f21);

  \\ Representatives of the real Galois group (Z/63)^*/{+1,-1}.
  g = select(j -> gcd(j, m)==1, [1..(m-1)/2]);
  kh = select(j -> j%9==1 || j%9==8, g);
  kf = select(j -> kronecker(21,j)==1, kh);
  check(#g==18 && #kh==6 && #kf==3, "wrong subgroup orders");
  tau = select(j -> kronecker(21,j)==-1, kh)[1];
  d = sum(j=1,21,kronecker(21,j)*z^(3*j));
  check(d^2==21 && subst(base,'x,t)==0, "wrong generators");
  t21 = z^3 + z^-3;
  f21 = subst(minpoly(t21,'y),'y,'x);
  d21 = poly([3,12,-8,-10,2,2]);
  check(d==subst(d21,'x,t21), "wrong real Gauss coordinates");
  \\ In the standard embedding t21 is the largest root; all are less than 2.
  check(polsturm(f21,[19/10,2])==1 && exact_sign(d21,[19/10,2])==1, "wrong positive square root");
  check(select(j -> act(t,j,z)==t,g)==kh, "wrong H stabilizer");
  check(select(j -> act(t,j,z)==t && act(d,j,z)==d,g)==kf, "wrong F stabilizer");
  check(act(t,tau,z)==t && act(d,tau,z)==-d, "wrong quadratic involution");
  check(act(d,4,z)==d && act(t,4,z)!=t && act(t,4^3,z)==t, "wrong order-three lift");
  check(a==z^31*(1-z^2)/(1-z) && h==z9^4*(1-z9^2)/(1-z9), "wrong unit normalization");
  check(act(a,-1,z)==a && absunit(a,'y), "eta63 must be a real unit");
  check(act(h,-1,z)==h && absunit(h,'y), "eta9 must be a real unit");

  v = prod(i=1,#kf,act(a,kf[i],z));
  vs = act(v,4,z);
  n = prod(i=1,#kh,act(a,kh[i],z));
  n2 = h / act(h,4,z);
  check(n==n2 && n!=1 && n!=-1, "wrong distribution factor or sign");
  check(n!=h/act(h,7,z), "Frobenius-direction control failed");
  check(select(j -> act(v,j,z)==v,g)==kf, "wrong stabilizer of the preimage");
  check(n==v*act(v,tau,z), "wrong first quadratic norm");
  check(act(n,4,z)==vs*act(vs,tau,z), "wrong second quadratic norm");
  check(absunit(v,'y) && absunit(vs,'y) && absunit(n,'y) && absunit(act(n,4,z),'y), "nonunit");
  check(prod(i=0,2,act(n,4^i,z))==1, "wrong absolute norm on H");

  \\ Solve for the exact coordinates, then re-embed to check the answer.
  b = [1,t,t^2,d,d*t,d*t^2];
  c = matrix(poldegree(f),#b,i,j,polcoef(lift(b[j]),i-1));
  w = [v,vs,n,act(n,4,z)];
  rp = vector(#w,i,exact_coordinates(c,coords(w[i],poldegree(f))));
  for(i=1,#w,check(sum(j=1,#b,rp[i][j]*b[j])==w[i],"coordinate re-embedding failed"));
  check(rp[3][4..6]==[0,0,0] && rp[4][4..6]==[0,0,0], "target outside H");

  \\ Sturm isolates all three real embeddings and rules out sign changes.
  polynomials = [poly(rp[3][1..3]), poly(rp[4][1..3])];
  for(i=1,#cells,check(polsturm(base,cells[i])==1,"missing real embedding"));
  s = matrix(3,2,i,j,exact_sign(polynomials[j],cells[i]));
  bits = matrix(3,2,i,j,(1-s[i,j])/2);
  rank = matrank(Mod(bits,2));
  check(rank==2, "dependent target square classes");

  print("PHI63=",f);
  print("G=",g," H_KERNEL=",kh," F_KERNEL=",kf," TAU=",tau);
  print("POSITIVE_SQRT21=",lift(d)," REAL_CERTIFICATE=",[d21,f21,[19/10,2]]);
  print("QUADRATIC_CHARACTER_BY_G_REP=",vector(#g,i,kronecker(21,g[i])));
  print("SOURCE_COORDINATES_1_T_T2_D_DT_DT2=",rp[1..2]);
  print("TARGET_COORDINATES_1_T_T2=",[rp[3][1..3],rp[4][1..3]]);
  print("SOURCE_MINPOLYS=",[minpoly(v,'y),minpoly(vs,'y)]);
  print("TARGET_MINPOLY=",minpoly(n,'y));
  print("ROOT_CELLS=",cells);
  print("TARGET_SIGN_ROWS_BY_REAL_EMBEDDING=",vector(3,i,Vec(s[i,])));
  print("TARGET_NEGATIVE_BITS=",vector(3,i,Vec(bits[i,]))," RANK_MOD2=",rank);
  print("ABSOLUTE_TARGET_NORM=1");
  print("WRONG_FROBENIUS_DIRECTION_REJECTED=1");
  print("EXAMPLE7_EXACT_UNIT_NORMS_VERIFIED");
};

exact_coordinates(a, b) = Vec(matinverseimage(a,b~));
exact_sign(p, cell) = {
  my(l=cell[1],r=cell[2]);
  check(subst(p,'x,l)*subst(p,'x,r)>0 && polsturm(p,cell)==0,"uncertified sign");
  sign(subst(p,'x,l));
};

iferr(main(), E, print(Str(E)); quit(1));
quit(0);
