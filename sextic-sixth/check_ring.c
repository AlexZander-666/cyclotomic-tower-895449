/* Independent integer and residue certificate in the primitive 3-power X-basis. */
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_vec.h>
#include <stdio.h>
#include <stdlib.h>

static const ulong field_discriminant=895449;
typedef struct { fmpz_poly_t a,b; } Pair;

static void need(int passed,const char *message) {
    if (!passed) { fprintf(stderr,"check_ring: %s\n",message); exit(1); }
}
static void readz(FILE *stream,fmpz_t a) {
    need(fmpz_fread(stream,a)>0,"missing or invalid integer coordinate");
}
static void initpair(Pair *p) {fmpz_poly_init(p->a); fmpz_poly_init(p->b);}
static void clearpair(Pair *p) {fmpz_poly_clear(p->a); fmpz_poly_clear(p->b);}

/* X^(3d)=1 and X^(2d)=-1-X^d. A permutation of the monomials is allowed. */
static void fold(fmpz_poly_t out,const fmpz_poly_t in,slong d,slong exponent) {
    slong m=3*d;
    fmpz *v=_fmpz_vec_init(m);
    for (slong j=0;j<fmpz_poly_length(in);j++) {
        slong i=j*exponent%m;
        if (i<0) i+=m;
        fmpz_add(v+i,v+i,fmpz_poly_get_coeff_ptr(in,j));
    }
    fmpz_poly_zero(out);
    for (slong i=0;i<d;i++) {
        fmpz_sub(v+i,v+i,v+2*d+i);
        fmpz_sub(v+d+i,v+d+i,v+2*d+i);
    }
    for (slong i=0;i<2*d;i++) fmpz_poly_set_coeff_fmpz(out,i,v+i);
    _fmpz_vec_clear(v,m);
}

/* Read coefficients of the real power basis (X+X^-1)^i in ascending order. */
static void real_lift(FILE *stream,fmpz_poly_t out,slong d) {
    slong m=3*d;
    fmpz *coeff=_fmpz_vec_init(d),*v=_fmpz_vec_init(m),*next=_fmpz_vec_init(m);
    for (slong i=0;i<d;i++) readz(stream,coeff+i);
    for (slong i=d-1;i>=0;i--) {
        for (slong j=0;j<m;j++) fmpz_add(next+j,v+(j+m-1)%m,v+(j+1)%m);
        fmpz_add(next,next,coeff+i);
        fmpz *swap=v; v=next; next=swap;
    }
    for (slong j=0;j<d;j++) {
        fmpz_sub(v+j,v+j,v+2*d+j); fmpz_sub(v+d+j,v+d+j,v+2*d+j);
    }
    for (slong j=0;j<2*d;j++) fmpz_poly_set_coeff_fmpz(out,j,v+j);
    _fmpz_vec_clear(coeff,d); _fmpz_vec_clear(v,m); _fmpz_vec_clear(next,m);
}

/* Read three coefficients in E_1 and embed (X^(d/3)+X^(-d/3))^i. */
static void low_lift(FILE *stream,fmpz_poly_t out,slong d) {
    slong e=d/3,m=3*d;
    fmpz_t a,b,c; fmpz_init(a);fmpz_init(b);fmpz_init(c);
    readz(stream,a);readz(stream,b);readz(stream,c);
    fmpz_addmul_ui(a,c,2);
    fmpz_poly_t work; fmpz_poly_init(work);
    fmpz_poly_set_coeff_fmpz(work,0,a);
    fmpz_poly_set_coeff_fmpz(work,e,b);fmpz_poly_set_coeff_fmpz(work,m-e,b);
    fmpz_poly_set_coeff_fmpz(work,2*e,c);fmpz_poly_set_coeff_fmpz(work,m-2*e,c);
    fold(out,work,d,1);
    fmpz_poly_clear(work);fmpz_clear(a);fmpz_clear(b);fmpz_clear(c);
}

static void modulo(fmpz_poly_t a,const fmpz_t mod) {
    fmpz_t c; fmpz_init(c);
    for (slong i=fmpz_poly_length(a)-1;i>=0;i--) {
        fmpz_poly_get_coeff_fmpz(c,a,i); fmpz_mod(c,c,mod);
        fmpz_poly_set_coeff_fmpz(a,i,c);
    }
    fmpz_clear(c);
}
static void pairmul(Pair *out,const Pair *u,const Pair *v,slong d,const fmpz_t mod) {
    fmpz_poly_t aa,bb,cross,a,b;
    fmpz_poly_init(aa);fmpz_poly_init(bb);fmpz_poly_init(cross);fmpz_poly_init(a);fmpz_poly_init(b);
    fmpz_poly_mul(aa,u->a,v->a);fmpz_poly_mul(bb,u->b,v->b);
    fmpz_poly_add(a,u->a,u->b);fmpz_poly_add(b,v->a,v->b);
    fmpz_poly_mul(cross,a,b);fmpz_poly_sub(cross,cross,aa);fmpz_poly_sub(cross,cross,bb);
    fmpz_poly_scalar_mul_ui(a,bb,field_discriminant);fmpz_poly_add(aa,aa,a);
    fold(out->a,aa,d,1);fold(out->b,cross,d,1);
    modulo(out->a,mod);modulo(out->b,mod);
    fmpz_poly_clear(aa);fmpz_poly_clear(bb);fmpz_poly_clear(cross);fmpz_poly_clear(a);fmpz_poly_clear(b);
}

static void exact_norm(const Pair *g,const fmpz_poly_t expected,slong d,const fmpz_t num_den,const fmpz_t expected_den) {
    fmpz_poly_t A,B,C,want; fmpz_poly_init(A);fmpz_poly_init(B);fmpz_poly_init(C);fmpz_poly_init(want);
    fmpz_poly_sqr(A,g->a); fmpz_poly_sqr(B,g->b);
    fmpz_poly_scalar_mul_ui(B,B,field_discriminant);fmpz_poly_sub(A,A,B);
    fold(C,A,d,1); fmpz_poly_scalar_mul_fmpz(C,C,expected_den);
    fmpz_poly_scalar_mul_fmpz(want,expected,num_den);
    need(fmpz_poly_equal(C,want),"wrong exact relative norm");
    fmpz_poly_clear(A);fmpz_poly_clear(B);fmpz_poly_clear(C);fmpz_poly_clear(want);
}

static void denominator(fmpz_t out,const fmpz_poly_t in,const fmpz_t den) {
    fmpz_t v,c;fmpz_init(v);fmpz_init(c);
    fmpz_set(v,den);
    for (slong i=0;i<fmpz_poly_length(in);i++) {
        fmpz_poly_get_coeff_fmpz(c,in,i);fmpz_gcd(v,v,c);
    }
    fmpz_divexact(out,den,v); fmpz_clear(v);fmpz_clear(c);
}

static void checks(const char *label,const Pair *power,const Pair *inverse,slong d,const fmpz_t modulus,const fmpz_t trace_den,const fmpz_t wrong_den) {
    fmpz_poly_t A,B,T,V;fmpz_poly_init(A);fmpz_poly_init(B);fmpz_poly_init(T);fmpz_poly_init(V);
    fmpz_poly_mul(A,power->a,inverse->a); fmpz_poly_mul(B,power->b,inverse->b);
    fmpz_poly_scalar_mul_ui(B,B,field_discriminant);
    fmpz_poly_add(T,A,B); fmpz_poly_scalar_mul_ui(T,T,2);
    fold(V,T,d,1); modulo(V,modulus);
    fmpz_t found;fmpz_init(found);
    denominator(found,V,trace_den);need(fmpz_is_one(found),"true trace is not integral");
    fmpz_poly_sub(T,A,B);fmpz_poly_scalar_mul_ui(T,T,2);
    fold(V,T,d,1); modulo(V,modulus);
    denominator(found,V,trace_den);
    if (!fmpz_equal(found,wrong_den)) {
        fprintf(stderr,"check_ring: wrong conjugate denominator for %s: ",label);fmpz_fprint(stderr,found);fputc('\n',stderr);
        exit(1);
    }
    printf("%s|1|",label);fmpz_fprint(stdout,found);putchar('\n');
    fmpz_clear(found);fmpz_poly_clear(A);fmpz_poly_clear(B);fmpz_poly_clear(T);fmpz_poly_clear(V);
}

static ulong ipowmod(ulong a,ulong n,ulong m) {
    ulong r=1;for (;n;n>>=1,a=a*a%m) if(n&1) r=r*a%m;
    return r;
}

int main(int argc,char **argv) {
    need(argc==4,"usage: check_ring DATA LAYER ODD_POWER");
    long n=strtol(argv[2],NULL,10),m=strtol(argv[3],NULL,10);
    need(n>=2 && n<=6 && m>=1 && m<=27 && (m&1),"invalid layer or power");
    slong d=1;for (int j=0;j<n;j++) d*=3;
    FILE *f=fopen(argv[1],"r");need(f!=NULL,"cannot open data");
    fmpz_t gden,pden,rden,nden,bad,den2,tden1,tden2,mod;
    fmpz_init(gden);fmpz_init(pden);fmpz_init(rden);fmpz_init(nden);fmpz_init(bad);
    fmpz_init(den2);fmpz_init(tden1);fmpz_init(tden2);fmpz_init(mod);
    readz(f,gden);readz(f,pden);readz(f,rden);readz(f,nden);readz(f,bad);
    need(fmpz_sgn(gden)>0 && fmpz_sgn(pden)>0 && fmpz_sgn(rden)>0 && fmpz_sgn(nden)>0 && fmpz_cmp_ui(bad,1)>0,
         "invalid certificate denominators");
    Pair g,raw,normalized,power;
    initpair(&g);initpair(&raw);initpair(&normalized);initpair(&power);
    fmpz_poly_t expect,pcheck; fmpz_poly_init(expect);fmpz_poly_init(pcheck);
    low_lift(f,expect,d);
    low_lift(f,raw.a,d);low_lift(f,raw.b,d);
    low_lift(f,normalized.a,d);low_lift(f,normalized.b,d);
    real_lift(f,g.a,d);real_lift(f,g.b,d);
    int c; do c=fgetc(f); while(c==' ' || c=='\n' || c=='\r' || c=='\t');
    need(c==EOF && !ferror(f),"trailing coordinate input");fclose(f);
    fmpz_mul(den2,gden,gden);
    exact_norm(&g,expect,d,den2,pden);
    fmpz_poly_scalar_mul_ui(pcheck,g.a,2);
    fmpz_t a0; fmpz_init(a0);fmpz_poly_get_coeff_fmpz(a0,pcheck,0);fmpz_add(a0,a0,gden);
    fmpz_poly_set_coeff_fmpz(pcheck,0,a0);need(!fmpz_poly_is_zero(pcheck),"G+1 preserves exact norm");
    need(!fmpz_poly_is_zero(g.b),"candidate is fixed by tau");
    ulong gamma=ipowmod(4,d/3,3*d);
    fold(pcheck,g.a,d,(slong)gamma);
    int unequal=!fmpz_poly_equal(pcheck,g.a);
    fold(pcheck,g.b,d,(slong)gamma);
    need(unequal || !fmpz_poly_equal(pcheck,g.b),"candidate already belongs to the preceding layer");
    puts("EXACT_NORM_AND_FIXED_SUBFIELD_CONTROLS|1");fflush(stdout);
    fmpz_pow_ui(den2,gden,(ulong)m);
    fmpz_mul(tden1,den2,rden);fmpz_mul(tden2,den2,nden);fmpz_lcm(mod,tden1,tden2);
    modulo(g.a,mod);modulo(g.b,mod);fmpz_poly_one(power.a);
    for (long k=m;k;k>>=1) {
        if(k&1) pairmul(&power,&power,&g,d,mod);
        if(k>1) pairmul(&g,&g,&g,d,mod);
    }
    checks("RAW_TRACE",&power,&raw,d,mod,tden1,bad);
    checks("NORMALIZED_TRACE",&power,&normalized,d,mod,tden2,bad);
    puts("SEXTIC_EXACT_RING_CHECKED");
    fmpz_clear(a0);fmpz_poly_clear(expect);fmpz_poly_clear(pcheck);
    clearpair(&g);clearpair(&raw);clearpair(&normalized);clearpair(&power);
    fmpz_clear(gden);fmpz_clear(pden);fmpz_clear(rden);fmpz_clear(nden);fmpz_clear(bad);
    fmpz_clear(den2);fmpz_clear(tden1);fmpz_clear(tden2);fmpz_clear(mod);
    flint_cleanup();return 0;
}
