/* Exact oriented root checks in the quadratic-cyclotomic integer basis. */
#define main gauss_coordinate_generator
#include GAUSS_RING_SOURCE
#undef main

enum { DEGREE = 27, CYCLIC_ORDER = 81 };
static const ulong C = (298483+1)/4;

static void copy_pair(Pair *out,const Pair *in) {
    fmpz_poly_set(out->a,in->a);
    fmpz_poly_set(out->b,in->b);
}

static void num_power(Pair *out,const Pair *base,unsigned power) {
    Pair square; init_pair(&square); copy_pair(&square,base);
    fmpz_poly_one(out->a); fmpz_poly_zero(out->b);
    for (;power;power>>=1) {
        if (power&1) pair_mul(out,out,&square,DEGREE,C);
        if (power>1) pair_mul(&square,&square,&square,DEGREE,C);
    }
    clear_pair(&square);
}

static void orbit_product(Pair *out,const Pair *unit,const int exponents[DEGREE]) {
    Pair image_u,image_inv,powered;
    init_pair(&image_u);init_pair(&image_inv);init_pair(&powered);
    fmpz_poly_one(out->a);fmpz_poly_zero(out->b);
    for (int i=0,gamma=1;i<DEGREE;i++,gamma=4*gamma%CYCLIC_ORDER) {
        int e=exponents[i];
        if (!e) continue;
        image(&image_u,unit,gamma,DEGREE);
        if (e<0) conjugate(&image_inv,&image_u);
        num_power(&powered,e<0?&image_inv:&image_u,(unsigned)abs(e));
        pair_mul(out,out,&powered,DEGREE,C);
    }
    clear_pair(&image_u);clear_pair(&image_inv);clear_pair(&powered);
}

static void read_integer(FILE *file,fmpz_t value) {
    need(fmpz_fread(file,value)>0,"missing integer");
}

static void read_polynomial(FILE *file,fmpz_poly_t polynomial,slong length) {
    fmpz_t value;fmpz_init(value);
    for (slong i=0;i<length;i++) {
        read_integer(file,value);fmpz_poly_set_coeff_fmpz(polynomial,i,value);
    }
    fmpz_clear(value);
}

static void scale_pair(Pair *out,const Pair *in,const fmpz_t factor) {
    fmpz_poly_scalar_mul_fmpz(out->a,in->a,factor);
    fmpz_poly_scalar_mul_fmpz(out->b,in->b,factor);
}

static void integral_quotient(fmpz_poly_t block,const fmpz_t denominator) {
    for (slong j=0;j<fmpz_poly_length(block);j++)
        need(fmpz_divisible(fmpz_poly_get_coeff_ptr(block,j),denominator),"nonintegral theta coordinate");
    fmpz_poly_scalar_divexact_fmpz(block,block,denominator);
}

int main(int argc,char **argv) {
    need(argc==2,"usage: check_unit DATA");
    FILE *file=fopen(argv[1],"r");need(file!=NULL,"cannot read certificate");
    fmpz_t den,den_power,theta_den,old_den;fmpz_init(den);fmpz_init(den_power);fmpz_init(theta_den);fmpz_init(old_den);
    read_integer(file,den);need(fmpz_sgn(den)>0,"nonpositive denominator");
    Pair U,U0,U2,R,R2,Rtau,V,W,S,Theta,Thetainv,Recorded,One,D,Norm;
    Pair *all[]={&U,&U0,&U2,&R,&R2,&Rtau,&V,&W,&S,&Theta,&Thetainv,&Recorded,&One,&D,&Norm};
    for (unsigned i=0;i<sizeof(all)/sizeof(*all);i++) init_pair(all[i]);
    read_polynomial(file,U.a,2*DEGREE);read_polynomial(file,U.b,2*DEGREE);
    fmpz_poly_t work;fmpz_poly_init(work);
    read_polynomial(file,work,2);fold(U0.a,work,DEGREE,DEGREE);
    fmpz_poly_zero(work);read_polynomial(file,work,2);fold(U0.b,work,DEGREE,DEGREE);
    read_polynomial(file,R.a,2*DEGREE);read_polynomial(file,R.b,2*DEGREE);
    read_integer(file,theta_den);need(fmpz_sgn(theta_den)>0,"nonpositive theta denominator");
    read_polynomial(file,Recorded.a,2*DEGREE);read_polynomial(file,Recorded.b,2*DEGREE);
    read_polynomial(file,U2.a,2*DEGREE);read_polynomial(file,U2.b,2*DEGREE);
    read_integer(file,old_den);need(fmpz_sgn(old_den)>0,"nonpositive R2 denominator");
    read_polynomial(file,R2.a,2*DEGREE);read_polynomial(file,R2.b,2*DEGREE);
    int old_exponents[DEGREE]={0};
    for (int i=0;i<9;i++)
        need(fscanf(file,"%d",old_exponents+i)==1 && abs(old_exponents[i])<=121,"bad old exponent");
    int exponents[DEGREE],ones[DEGREE],k[DEGREE];
    for (int i=0;i<DEGREE;i++) {
        need(fscanf(file,"%d",exponents+i)==1 && abs(exponents[i])<=13,"bad exponent");
        ones[i]=1;
    }
    int ch; do ch=fgetc(file); while(ch==' ' || ch=='\n' || ch=='\r' || ch=='\t');
    need(ch==EOF && !ferror(file),"extra input");fclose(file);

    fmpz_poly_one(One.a);
    conjugate(&W,&U);pair_mul(&S,&U,&W,DEGREE,C);
    need(equal_pair(&S,&One),"U not a relative unit");
    image(&S,&W,-1,DEGREE);need(equal_pair(&S,&U),"U not real");
    conjugate(&S,&U2);pair_mul(&W,&U2,&S,DEGREE,C);
    need(equal_pair(&W,&One),"U2 not a relative unit");
    image(&S,&U,modular_pow(4,9,CYCLIC_ORDER),DEGREE);
    image(&W,&U,modular_pow(4,18,CYCLIC_ORDER),DEGREE);
    pair_mul(&V,&U,&S,DEGREE,C);pair_mul(&V,&V,&W,DEGREE,C);
    conjugate(&S,&U2);need(equal_pair(&S,&V),"exact adjacent norm has wrong sign");
    conjugate(&Rtau,&R2);pair_mul(&Norm,&R2,&Rtau,DEGREE,C);
    fmpz_pow_ui(den_power,old_den,2);scale_pair(&S,&One,den_power);
    need(equal_pair(&Norm,&S),"old R2 has wrong relative norm");
    orbit_product(&V,&U2,old_exponents);
    num_power(&W,&R2,243);num_power(&S,&V,2);
    fmpz_pow_ui(den_power,old_den,243);scale_pair(&S,&S,den_power);
    need(equal_pair(&S,&W),"old R2^243 != V2^2");
    puts("EXACT_OLD_R243_V2_AND_SIGNED_ADJACENT_NORM");

    conjugate(&Rtau,&R);pair_mul(&Norm,&R,&Rtau,DEGREE,C);
    fmpz_pow_ui(den_power,den,2);scale_pair(&S,&One,den_power);
    need(equal_pair(&Norm,&S),"R does not have relative norm 1");
    image(&S,&Rtau,-1,DEGREE);need(equal_pair(&S,&R),"R not real");

    orbit_product(&V,&U,exponents);
    num_power(&W,&R,27);num_power(&S,&V,2);
    fmpz_pow_ui(den_power,den,27);scale_pair(&S,&S,den_power);
    need(equal_pair(&S,&W),"exact R^27 != V^2");
    conjugate(&S,&W);need(!equal_pair(&S,&W),"wrong-direction power control did not distinguish");
    num_power(&W,&Rtau,13);pair_mul(&Theta,&V,&W,DEGREE,C);
    fmpz_pow_ui(den_power,den,13);
    integral_quotient(Theta.a,den_power);integral_quotient(Theta.b,den_power);
    scale_pair(&S,&Theta,theta_den);
    need(equal_pair(&S,&Recorded),"the supplied theta is not V/R^13");
    num_power(&W,&Theta,27);need(equal_pair(&W,&V),"signed theta^27 != V");
    conjugate(&Thetainv,&Theta);pair_mul(&S,&Theta,&Thetainv,DEGREE,C);
    need(equal_pair(&S,&One),"theta is not a relative unit");

    orbit_product(&W,&U,ones);conjugate(&S,&U0);
    need(equal_pair(&W,&S),"oriented total product != U0 inverse");
    for (int i=0;i<DEGREE;i++) {
        int diff=exponents[(i+DEGREE-9)%DEGREE]-exponents[i];
        need((diff-9)%27==0,"wrong signed gamma^9 difference");
        k[i]=(9-diff)/27;
    }
    orbit_product(&W,&U,k);
    image(&S,&Theta,modular_pow(4,9,CYCLIC_ORDER),DEGREE);
    need(!equal_pair(&S,&Theta),"theta fixed by gamma^9");
    need(!equal_pair(&Thetainv,&Theta),"theta fixed by tau");
    pair_mul(&D,&S,&Thetainv,DEGREE,C);pair_mul(&D,&D,&W,DEGREE,C);
    num_power(&W,&D,3);conjugate(&S,&U0);
    need(equal_pair(&W,&S) && !equal_pair(&D,&One),"signed three-step unit law");
    image(&S,&Theta,modular_pow(4,18,CYCLIC_ORDER),DEGREE);
    pair_mul(&D,&S,&Thetainv,DEGREE,C);
    orbit_product(&W,&U,k);pair_mul(&D,&D,&W,DEGREE,C);
    num_power(&W,&D,3);conjugate(&S,&U0);
    need(!equal_pair(&W,&S),"inverse gamma^9 accepted with positively oriented correction");
    puts("EXACT_R27_V2_AND_THETA27_V");
    puts("RELATIVE_UNIT_NORM_AND_WRONG_ORIENTATION");
    puts("SIGNED_GAMMA9_CUBE_AND_ABSOLUTE_DEGREE_54");
    for (unsigned i=0;i<sizeof(all)/sizeof(*all);i++) clear_pair(all[i]);
    fmpz_poly_clear(work);fmpz_clear(den);fmpz_clear(den_power);fmpz_clear(theta_den);fmpz_clear(old_den);
    flint_cleanup();return 0;
}
