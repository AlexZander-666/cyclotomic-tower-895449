/* Exact Gauss factor and real cyclotomic unit arithmetic with FLINT. */
#include <flint/fmpz_poly.h>
#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>
#include <gmp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct { fmpz_poly_t a,b; } Pair;

static void need(int ok,const char *why) {
    if (!ok) { fprintf(stderr,"gauss_ring: %s\n",why); exit(1); }
}

static uint64_t read_le(FILE *f,unsigned n) {
    uint64_t out=0;
    for (unsigned j=0;j<n;j++) {
        int c=fgetc(f);
        need(c!=EOF,"truncated pair file");
        out|=(uint64_t)c<<(8*j);
    }
    return out;
}

static void read_fmpz(FILE *f,fmpz_t out,mpz_t raw) {
    uint64_t header=read_le(f,4);
    size_t length=header&UINT32_C(0x7fffffff);
    unsigned char bytes[512];
    need(length<=sizeof(bytes),"coefficient exceeds bound");
    need(fread(bytes,1,length,f)==length,"truncated signed coefficient");
    need(length ? bytes[length-1]!=0 : header==0,"non-canonical coefficient");
    mpz_import(raw,length,-1,1,0,0,bytes);
    if (header>>31) mpz_neg(raw,raw);
    fmpz_set_mpz(out,raw);
}

static void factors(const char *name, fmpz_poly_t A,fmpz_poly_t B,ulong *q) {
    FILE *f=fopen(name,"rb");
    need(f!=NULL,"cannot open pair file");
    unsigned char stamp[8],expect[8]={'G','P','A','B','v','1',0,0};
    need(fread(stamp,1,8,f)==8 && memcmp(stamp,expect,8)==0,"wrong binary magic");
    *q=(ulong)read_le(f,8);
    slong degree=(slong)read_le(f,8);
    slong cnt=(slong)read_le(f,8);
    need(*q>=7 && *q<=400003 && (*q%4)==3 && degree==(slong)(*q-1)/2 && cnt==degree/2+1,"wrong Gauss factor dimensions");
    for (ulong p=2;p<=*q/p;p++) need(*q%p!=0,"q is composite");
    fmpz_poly_fit_length(A,degree+1); fmpz_poly_fit_length(B,degree+1);
    mpz_t raw; mpz_init(raw);
    fmpz_t a,b,c; fmpz_init(a); fmpz_init(b); fmpz_init(c);
    for (slong i=0;i<cnt;i++) {
        read_fmpz(f,a,raw); read_fmpz(f,b,raw);
        fmpz_sub(c,a,b); need(fmpz_is_even(c),"factor is not integral in quadratic basis");
        fmpz_poly_set_coeff_fmpz(A,i,a); fmpz_poly_set_coeff_fmpz(B,i,b);
        fmpz_neg(a,a);
        fmpz_poly_set_coeff_fmpz(A,degree-i,a); fmpz_poly_set_coeff_fmpz(B,degree-i,b);
    }
    need(fgetc(f)==EOF && !ferror(f),"trailing pair data or read failure");
    fclose(f); mpz_clear(raw);
    need(fmpz_poly_get_coeff_si(A,0)==2 && !fmpz_poly_get_coeff_si(B,0) &&
         fmpz_poly_get_coeff_si(A,1)==1 && fmpz_poly_get_coeff_si(B,1)==-1,
         "wrong Gauss orientation in constant/linear terms");
    fmpz_poly_t AA,BB; fmpz_poly_init(AA); fmpz_poly_init(BB);
    fmpz_poly_sqr(AA,A); fmpz_poly_sqr(BB,B);
    fmpz_poly_scalar_mul_ui(BB,BB,*q); fmpz_poly_add(AA,AA,BB);
    need(fmpz_poly_length(AA)==(slong)*q,"wrong product degree");
    for (slong i=0;i<(slong)*q;i++) {
        fmpz_poly_get_coeff_fmpz(c,AA,i);
        need(fmpz_cmp_si(c,4)==0,"A^2+qB^2 != 4 Phi_q");
    }
    fmpz_poly_clear(AA); fmpz_poly_clear(BB);
    fmpz_clear(a); fmpz_clear(b); fmpz_clear(c);
    fprintf(stderr,"A^2 + q B^2 verified over the integers, q=%lu\n",*q);
}

static void init_pair(Pair *p) { fmpz_poly_init(p->a); fmpz_poly_init(p->b); }
static void clear_pair(Pair *p) { fmpz_poly_clear(p->a); fmpz_poly_clear(p->b); }
static int equal_pair(const Pair *u,const Pair *v) {
    return fmpz_poly_equal(u->a,v->a) && fmpz_poly_equal(u->b,v->b);
}

/* Evaluation at X^exponent and reduction by X^(2d)+X^d+1. */
static void fold(fmpz_poly_t out,const fmpz_poly_t in,slong exponent,slong d) {
    slong m=3*d;
    fmpz *v=_fmpz_vec_init(m);
    for (slong j=0;j<fmpz_poly_length(in);j++) {
        slong k=(j*exponent)%m; if (k<0) k+=m;
        fmpz_add(v+k,v+k,fmpz_poly_get_coeff_ptr(in,j));
    }
    fmpz_poly_zero(out);
    for (slong j=0;j<d;j++) {
        fmpz_sub(v+j,v+j,v+2*d+j);
        fmpz_sub(v+d+j,v+d+j,v+2*d+j);
    }
    for (slong j=0;j<2*d;j++) fmpz_poly_set_coeff_fmpz(out,j,v+j);
    _fmpz_vec_clear(v,m);
}

static void image(Pair *out,const Pair *in,slong exponent,slong d) {
    fold(out->a,in->a,exponent,d); fold(out->b,in->b,exponent,d);
}

/* Multiplication in Z[w,X], w^2=w-c, then cyclotomic reduction. */
static void pair_mul(Pair *out,const Pair *u,const Pair *v,slong d,ulong c) {
    fmpz_poly_t aa,bb,cross,x,y;
    fmpz_poly_init(aa);fmpz_poly_init(bb);fmpz_poly_init(cross);fmpz_poly_init(x);fmpz_poly_init(y);
    fmpz_poly_mul(aa,u->a,v->a); fmpz_poly_mul(bb,u->b,v->b);
    fmpz_poly_add(x,u->a,u->b);fmpz_poly_add(y,v->a,v->b);fmpz_poly_mul(cross,x,y);
    fmpz_poly_sub(cross,cross,aa);
    fmpz_poly_scalar_mul_ui(x,bb,c);fmpz_poly_sub(aa,aa,x);
    fold(out->a,aa,1,d);fold(out->b,cross,1,d);
    fmpz_poly_clear(aa);fmpz_poly_clear(bb);fmpz_poly_clear(cross);fmpz_poly_clear(x);fmpz_poly_clear(y);
}

static void conjugate(Pair *out,const Pair *u) {
    fmpz_poly_add(out->a,u->a,u->b);fmpz_poly_neg(out->b,u->b);
}
static ulong modular_pow(ulong x,ulong n,ulong mod) {
    ulong out=1;
    for (;n;n>>=1,x=x*x%mod) if (n&1) out=out*x%mod;
    return out;
}

static void coefficients(const fmpz_poly_t p,slong d) {
    fmpz_t a;fmpz_init(a);
    putchar('[');
    for (slong i=0;i<d;i++) {
        if(i) putchar(',');
        fmpz_poly_get_coeff_fmpz(a,p,i);fmpz_fprint(stdout,a);
    }
    putchar(']'); fmpz_clear(a);
}

static void layer(ulong q,int n,slong d,const fmpz_poly_t A,const fmpz_poly_t B,Pair *output,const Pair *before) {
    const slong m=3*d; const ulong c=(q+1)/4;
    Pair P,M,S,R,T,W,V,PHI,ONE;
    Pair *pairs[]={&P,&M,&S,&R,&T,&W,&V,&PHI,&ONE};
    for (unsigned i=0;i<sizeof(pairs)/sizeof(pairs[0]);i++) init_pair(pairs[i]);
    fmpz_poly_t a,b; fmpz_poly_init(a);fmpz_poly_init(b);
    /* F_+=(A-B)/2 + B w; F_- is its quadratic conjugate. */
    fold(a,A,1,d); fold(b,B,1,d);
    fmpz_poly_sub(P.a,a,b);fmpz_poly_scalar_tdiv_2exp(P.a,P.a,1);fmpz_poly_set(P.b,b);
    conjugate(&M,&P);
    /* Count the coefficients of Phi_q mod X^m-1 before cyclotomic reduction. */
    for (slong i=0;i<m;i++) fmpz_poly_set_coeff_ui(a,i,q/m+((ulong)i<q%m));
    fold(PHI.a,a,1,d);
    pair_mul(&S,&P,&M,d,c); need(equal_pair(&S,&PHI),"local F+ F- product");
    slong k=1; while(k<m && q*k%m!=1) k++;
    need(k<m,"q is not coprime to cyclotomic order");
    fmpz_poly_zero(b);
    for(slong i=0;i<k;i++) fmpz_poly_set_coeff_ui(b,i*q%m,1);
    fold(T.a,b,1,d);
    fmpz_poly_one(ONE.a);
    pair_mul(&S,&PHI,&T,d,c);need(equal_pair(&S,&ONE),"geometric inverse of Phi_q");
    pair_mul(&S,&P,&P,d,c);pair_mul(output,&S,&T,d,c);
    conjugate(&R,output);
    pair_mul(&W,output,&R,d,c);need(equal_pair(&W,&ONE),"tau(U) is not U^-1");
    image(&W,&R,-1,d);need(equal_pair(&W,output),"U is not fixed by complex conjugation");
    image(&R,&P,4,d);image(&W,&T,4,d);pair_mul(&V,&R,&R,d,c);pair_mul(&S,&V,&W,d,c);
    image(&V,output,4,d);need(equal_pair(&S,&V),"gamma direction disagrees with Gauss substitution");
    if (n) {
        const slong g=(slong)modular_pow(4,d/3,m);
        image(&S,output,g,d);image(&R,output,g*g%m,d);
        need(!equal_pair(&S,output),"short gamma orbit");
        pair_mul(&V,output,&S,d,c);pair_mul(&W,&V,&R,d,c);
        if (modular_pow(3,(q-1)/2,q)==q-1) {
            conjugate(&V,before);image(&S,&V,3,d);
        } else {
            image(&S,before,3,d);
        }
        need(equal_pair(&W,&S),"adjacent norm differs from lower inverse");
    }
    printf("{\"n\":%d,\"q\":%lu,\"root_order\":%ld,\"quadratic_constant\":%lu,\"inverse_exponent\":%ld,\"F_plus\":{\"a\":",n,q,m,c,k);
    coefficients(P.a,2*d);printf(",\"b\":");coefficients(P.b,2*d);
    printf("},\"U\":{\"a\":");coefficients(output->a,2*d);printf(",\"b\":");coefficients(output->b,2*d);
    printf("}}\n");fflush(stdout);
    for (unsigned i=0;i<sizeof(pairs)/sizeof(pairs[0]);i++) clear_pair(pairs[i]);
    fmpz_poly_clear(a);fmpz_poly_clear(b);
}

int main(int argc,char **argv) {
    need(argc==3,"usage: gauss_ring PAIR.bin MAX_LAYER");
    int nmax=atoi(argv[2]);need(nmax>=0 && nmax<=6,"invalid layer");
    fmpz_poly_t A,B;fmpz_poly_init(A);fmpz_poly_init(B);
    ulong q;factors(argv[1],A,B,&q);
    Pair unit[7]; slong d=1;
    for(int n=0;n<=nmax;n++,d*=3) {
        init_pair(unit+n);layer(q,n,d,A,B,unit+n,n?unit+n-1:NULL);
    }
    for(int n=0;n<=nmax;n++) clear_pair(unit+n);
    fmpz_poly_clear(A);fmpz_poly_clear(B);flint_cleanup(); return 0;
}
