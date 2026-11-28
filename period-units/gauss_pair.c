/* Gauss factors by modular series exponentiation and centered integer CRT. */
#include <errno.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_vec.h>
#include <flint/nmod_poly.h>
#include <flint/ulong_extras.h>

static const unsigned char magic[8]={'G','P','A','B','v','1',0,0};

static void fail(const char *message) {
    fprintf(stderr,"%s\n",message);
    exit(2);
}

static void write_uint(FILE *file, uint64_t x, unsigned n) {
    for (unsigned i=0;i<n;i++,x>>=8)
        if (fputc((unsigned)(x&255u),file)==EOF) fail("Writing output integer failed");
}

static uint64_t read_uint(FILE *file, unsigned n) {
    uint64_t x=0;
    for (unsigned i=0;i<n;i++) {
        int v=fgetc(file);
        if (v==EOF) fail("Truncated integer");
        x|=(uint64_t)v<<(8*i);
    }
    return x;
}

static void write_number(FILE *file,const fmpz_t x,mpz_t temp) {
    fmpz_get_mpz(temp,x);
    size_t bytes=0;
    unsigned char *value=mpz_export(NULL,&bytes,-1,1,0,0,temp);
    if (bytes>=UINT32_C(0x80000000)) fail("Coefficient too large");
    uint32_t word=(uint32_t)bytes;
    if (mpz_sgn(temp)<0) word|=UINT32_C(0x80000000);
    write_uint(file,word,4);
    if (bytes && fwrite(value,1,bytes,file)!=bytes) fail("Writing coefficient failed");
    free(value);
}

static void read_number(FILE *file,fmpz_t x,mpz_t temp) {
    uint32_t word=(uint32_t)read_uint(file,4);
    size_t size=word&UINT32_C(0x7fffffff);
    unsigned char *value=size?malloc(size):NULL;
    if (size && (!value || fread(value,1,size,file)!=size || !value[size-1])) fail("Invalid coefficient");
    mpz_import(temp,size,-1,1,0,0,value);
    if (word>>31) {
        if (!size) fail("Negative zero");
        mpz_neg(temp,temp);
    }
    fmpz_set_mpz(x,temp);
    free(value);
}

static void write_pair(const char *name,ulong q,slong m,slong n,const fmpz_poly_t A,const fmpz_poly_t B) {
    FILE *file=fopen(name,"wb");
    if (!file || fwrite(magic,1,sizeof(magic),file)!=sizeof(magic)) fail("Writing coefficient file failed");
    write_uint(file,q,8); write_uint(file,m,8); write_uint(file,n,8);
    fmpz_t c;
    fmpz_init(c);
    mpz_t temp;
    mpz_init(temp);
    for (slong i=0;i<n;i++) {
        fmpz_poly_get_coeff_fmpz(c,A,i); write_number(file,c,temp);
        fmpz_poly_get_coeff_fmpz(c,B,i); write_number(file,c,temp);
    }
    mpz_clear(temp);
    fmpz_clear(c);
    if (fclose(file)) fail("Closing coefficient file failed");
}

static void mirrored_coefficients(fmpz_poly_t A,fmpz_poly_t B,slong m,slong i,fmpz_t a,fmpz_t b) {
    fmpz_poly_set_coeff_fmpz(A,i,a);
    fmpz_neg(a,a);
    fmpz_poly_set_coeff_fmpz(A,m-i,a);
    fmpz_poly_set_coeff_fmpz(B,i,b);
    fmpz_poly_set_coeff_fmpz(B,m-i,b);
}

static double elapsed(struct timespec t) {
    struct timespec now;
    timespec_get(&now,TIME_UTC);
    return (double)(now.tv_sec-t.tv_sec)+(double)(now.tv_nsec-t.tv_nsec)/1e9;
}

static int norm_identity(ulong q,slong m,const fmpz_poly_t A,const fmpz_poly_t B) {
    if (fmpz_poly_degree(A)!=m || fmpz_poly_degree(B)!=m-1) return 0;
    fmpz_poly_t a,b;
    fmpz_poly_init(a); fmpz_poly_init(b);
    fmpz_poly_sqr(a,A);
    fmpz_poly_sqr(b,B);
    fmpz_poly_scalar_mul_ui(b,b,q);
    fmpz_poly_add(a,a,b);
    int good=fmpz_poly_degree(a)==2*m;
    for (slong i=0;good && i<=2*m;i++)
        good=!fmpz_cmp_ui(fmpz_poly_get_coeff_ptr(a,i),4);
    fmpz_poly_clear(a); fmpz_poly_clear(b);
    return good;
}

static int direction(slong m,const fmpz_poly_t A,const fmpz_poly_t B) {
    fmpz_t a,b;
    fmpz_init(a); fmpz_init(b);
    fmpz_poly_get_coeff_fmpz(a,A,0);
    fmpz_poly_get_coeff_fmpz(b,B,0);
    int good=fmpz_equal_si(a,2) && fmpz_is_zero(b);
    fmpz_poly_get_coeff_fmpz(a,A,1);
    fmpz_poly_get_coeff_fmpz(b,B,1);
    good=good && fmpz_equal_si(a,1) && fmpz_equal_si(b,-1);
    for (slong i=0;good && i<=m;i++) {
        fmpz_poly_get_coeff_fmpz(a,A,i);
        fmpz_poly_get_coeff_fmpz(b,B,i);
        good=fmpz_is_even(a)==fmpz_is_even(b);
    }
    fmpz_clear(a); fmpz_clear(b);
    return good;
}

static void center(fmpz_t value,const fmpz_t residue,const fmpz_t modulus,const fmpz_t half) {
    if (fmpz_cmp(residue,half)>0) fmpz_sub(value,residue,modulus);
    else fmpz_set(value,residue);
}

static ulong powmod(ulong a,ulong n,nmod_t p) {
    ulong r=1;
    for (;n;n>>=1) {
        if (n&1) r=nmod_mul(a,r,p);
        a=nmod_mul(a,a,p);
    }
    return r;
}

static int screen(const fmpz *a,const fmpz *b,slong n,slong m,ulong q,const fmpz_t modulus,const fmpz_t half) {
    nmod_t p;
    nmod_init(&p,1000000007UL);
    for (ulong y=2;y<=3;y++) {
        ulong left=1,right=powmod(y,(ulong)m,p),ya=0,yb=0;
        ulong inv=n_invmod(y,p.n);
        ulong modulus_p=fmpz_fdiv_ui(modulus,p.n);
        for (slong i=0;i<n;i++) {
            ulong u=fmpz_fdiv_ui(a+i,p.n),v=fmpz_fdiv_ui(b+i,p.n);
            if (fmpz_cmp(a+i,half)>0) u=nmod_sub(u,modulus_p,p);
            if (fmpz_cmp(b+i,half)>0) v=nmod_sub(v,modulus_p,p);
            ya=nmod_add(ya,nmod_mul(u,nmod_sub(left,right,p),p),p);
            yb=nmod_add(yb,nmod_mul(v,nmod_add(left,right,p),p),p);
            left=nmod_mul(left,y,p);
            right=nmod_mul(right,inv,p);
        }
        ulong term=nmod_add(nmod_mul(ya,ya,p),nmod_mul(q,nmod_mul(yb,yb,p),p),p);
        ulong target=nmod_mul(4,nmod_mul(nmod_sub(powmod(y,q,p),1,p),n_invmod(y-1,p.n),p),p);
        if (term!=target) return 0;
    }
    return 1;
}

static void crt_add(fmpz_t coefficient,ulong value,const fmpz_t modulus,ulong inv,nmod_t p) {
    ulong d=nmod_sub(value,fmpz_fdiv_ui(coefficient,p.n),p);
    fmpz_addmul_ui(coefficient,modulus,nmod_mul(d,inv,p));
}

static void modular_step(fmpz *ar,fmpz *br,slong n,ulong p,ulong s,const unsigned char *squares, const fmpz_t modulus) {
    nmod_t mod;
    nmod_init(&mod,p);
    ulong sinv=n_invmod(s,p);
    ulong ninv=n_invmod(fmpz_fdiv_ui(modulus,p),p);
    ulong fourth=(p+1)/2;
    nmod_poly_t hp,hm,fp,fm;
    nmod_poly_init(hp,p); nmod_poly_init(hm,p); nmod_poly_init(fp,p); nmod_poly_init(fm,p);
    ulong *inv=flint_malloc((size_t)n*sizeof(*inv));
    inv[1]=1;
    for (slong i=1;i<n;i++) {
        ulong k=(ulong)i;
        if (i!=1) inv[i]=nmod_neg(nmod_mul(p/k,inv[p%k],mod),mod);
        ulong ss=squares[i]?s:nmod_neg(s,mod);
        ulong v=nmod_mul(fourth,inv[i],mod);
        nmod_poly_set_coeff_ui(hp,i,nmod_mul(v,nmod_sub(1,ss,mod),mod));
        nmod_poly_set_coeff_ui(hm,i,nmod_mul(v,nmod_add(1,ss,mod),mod));
    }
    flint_free(inv);
    nmod_poly_exp_series(fp,hp,n);
    nmod_poly_exp_series(fm,hm,n);
    for (slong i=0;i<n;i++) {
        ulong a=nmod_poly_get_coeff_ui(fp,i),b=nmod_poly_get_coeff_ui(fm,i);
        crt_add(ar+i,nmod_add(a,b,mod),modulus,ninv,mod);
        crt_add(br+i,nmod_mul(nmod_sub(a,b,mod),sinv,mod),modulus,ninv,mod);
    }
    nmod_poly_clear(hp); nmod_poly_clear(hm); nmod_poly_clear(fp); nmod_poly_clear(fm);
}

static int compute(ulong q,unsigned max_primes,unsigned workers,const char *out) {
    if (q<=3 || q>=1000000007UL || q%4!=3 || !n_is_prime(q)) fail("Expected q>3 prime and q=3 mod 4");
    const slong m=(slong)((q-1)/2),n=m/2+1;
    flint_set_num_threads((int)workers);
    unsigned char *squares=calloc(q,1);
    if (!squares) fail("Allocating quadratic residue table failed");
    for (ulong i=1;i<=q/2;i++) squares[(i*i)%q]=1;
    fmpz *ar=_fmpz_vec_init(n),*br=_fmpz_vec_init(n);
    fmpz_t modulus,half,a,b;
    fmpz_init_set_ui(modulus,1); fmpz_init(half); fmpz_init(a); fmpz_init(b);
    fmpz_poly_t A,B;
    fmpz_poly_init(A); fmpz_poly_init(B);
    ulong p=(1UL<<61)-1;
    int good=0;
    printf("START q=%lu m=%ld low=%ld workers=%u flint=%s\n",q,m,n,workers,flint_version);
    fflush(stdout);
    for (unsigned k=1;k<=max_primes;k++) {
        struct timespec start;
        timespec_get(&start,TIME_UTC);
        ulong s;
        do {
            p=n_nextprime(p,1);
            s=n_sqrtmod(p-q,p);
        } while (s==0);
        nmod_t mod;
        nmod_init(&mod,p);
        if (p<q || nmod_mul(s,s,mod)!=p-q) fail("Invalid split prime square root");
        modular_step(ar,br,n,p,s,squares,modulus);
        fmpz_mul_ui(modulus,modulus,p);
        fmpz_fdiv_q_2exp(half,modulus,1);
        int screened=screen(ar,br,n,m,q,modulus,half);
        printf("STEP count=%u p=%lu s=%lu bits=%lu elapsed_s=%.4f modular_screen=%d\n",
               k,p,s,(ulong)fmpz_bits(modulus),elapsed(start),screened);
        fflush(stdout);
        if (!screened) continue;
        for (slong i=0;i<n;i++) {
            center(a,ar+i,modulus,half);
            center(b,br+i,modulus,half);
            mirrored_coefficients(A,B,m,i,a,b);
        }
        good=direction(m,A,B) && norm_identity(q,m,A,B);
        printf("EXACT_CHECK count=%u coefficient_count=%lu result=%d elapsed_s=%.4f\n",k,q,good,elapsed(start));
        fflush(stdout);
        if (good) {
            write_pair(out,q,m,n,A,B);
            printf("GAUSS_PERIOD_PAIR_CERTIFIED q=%lu primes=%u max_bits_A=%ld max_bits_B=%ld\n",
                   q,k,labs(fmpz_poly_max_bits(A)),labs(fmpz_poly_max_bits(B)));
            break;
        }
    }
    free(squares);
    _fmpz_vec_clear(ar,n); _fmpz_vec_clear(br,n);
    fmpz_clear(modulus); fmpz_clear(half); fmpz_clear(a); fmpz_clear(b);
    fmpz_poly_clear(A); fmpz_poly_clear(B);
    return good?0:3;
}

static int verify(const char *name) {
    FILE *file=fopen(name,"rb");
    unsigned char h[sizeof(magic)];
    if (!file || fread(h,1,sizeof(h),file)!=sizeof(h) || memcmp(h,magic,sizeof(h))) fail("Invalid binary file header");
    ulong q=read_uint(file,8),m=read_uint(file,8),n=read_uint(file,8);
    if (q<=3 || q%4!=3 || !n_is_prime(q) || m!=(q-1)/2 || n!=m/2+1) fail("Invalid conductor/degrees");
    fmpz_poly_t A,B;
    fmpz_poly_init(A); fmpz_poly_init(B);
    fmpz_t a,b;
    fmpz_init(a); fmpz_init(b);
    mpz_t temp;
    mpz_init(temp);
    for (ulong i=0;i<n;i++) {
        read_number(file,a,temp); read_number(file,b,temp);
        mirrored_coefficients(A,B,(slong)m,(slong)i,a,b);
    }
    if (fgetc(file)!=EOF || ferror(file)) fail("Unexpected ending");
    fclose(file);
    int good=direction((slong)m,A,B) && norm_identity(q,(slong)m,A,B);
    printf("GAUSS_PERIOD_PAIR_REPLAY q=%lu degree_A=%ld degree_B=%ld norm_id_and_direction=%d\n",
           q,fmpz_poly_degree(A),fmpz_poly_degree(B),good);
    fmpz_poly_clear(A); fmpz_poly_clear(B);
    fmpz_clear(a); fmpz_clear(b); mpz_clear(temp);
    return good?0:3;
}

int main(int argc,char **argv) {
    int code;
    if (argc==3 && !strcmp(argv[1],"verify")) code=verify(argv[2]);
    else if (argc==5) code=compute(strtoul(argv[1],NULL,10),(unsigned)strtoul(argv[2],NULL,10),
                                   (unsigned)strtoul(argv[3],NULL,10),argv[4]);
    else fail("usage: gauss_pair q max_primes threads output | gauss_pair verify input");
    flint_cleanup_master();
    return code;
}
