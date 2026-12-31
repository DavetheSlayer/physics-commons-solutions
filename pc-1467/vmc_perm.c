
// VMC / exact evaluation of Gutzwiller-projected Schwinger-boson states
// psi(sigma) = perm( F[U,D] ), U = up sites, D = down sites (sorted).
// H = J sum_<ij> S_i.S_j  (J=1). Energy reported per site.
// usage: vmc_perm input.txt mode seed nmeas sweeps_between nthermal out.txt
//   mode 0 = VMC, 1 = exact enumeration, 2 = benchmark one permanent
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <stdint.h>
typedef double complex cplx;
static int N, NB, n;
static int *bi, *bj;
static cplx *F;   // N x N row-major
static uint64_t rng_s[2];
static inline uint64_t rotl(const uint64_t x, int k){ return (x<<k)|(x>>(64-k)); }
static uint64_t rnext(void){ uint64_t s0=rng_s[0], s1=rng_s[1], r=s0+s1; s1^=s0; rng_s[0]=rotl(s0,55)^s1^(s1<<14); rng_s[1]=rotl(s1,36); return r; }
static double runif(void){ return (rnext()>>11)*(1.0/9007199254740992.0); }

// Glynn formula with Gray code. M is n x n row-major (rows i, cols j).
static cplx perm(const cplx *M, int n){
    if(n==0) return 1.0;
    double sr[64], si[64];
    for(int j=0;j<n;j++){ double ar=0, ai=0; for(int i=0;i<n;i++){ ar+=creal(M[i*n+j]); ai+=cimag(M[i*n+j]); } sr[j]=ar; si[j]=ai; }
    // delta all +1 initially
    int sign=1; double totr=0, toti=0;
    int delta[64]; for(int i=0;i<n;i++) delta[i]=1;
    uint64_t lim = 1ULL<<(n-1);
    for(uint64_t g=0; g<lim; g++){
        // product of sums
        double pr=1, pi=0;
        for(int j=0;j<n;j++){ double tr=pr*sr[j]-pi*si[j]; pi=pr*si[j]+pi*sr[j]; pr=tr; }
        if(sign>0){ totr+=pr; toti+=pi; } else { totr-=pr; toti-=pi; }
        if(g+1==lim) break;
        // flip bit: index of lowest set bit of (g+1) -> row k = that+1
        int k = __builtin_ctzll(g+1)+1;
        double f = (delta[k]>0)? -2.0 : 2.0;
        delta[k] = -delta[k]; sign=-sign;
        const cplx *row = M + k*n;
        for(int j=0;j<n;j++){ sr[j]+=f*creal(row[j]); si[j]+=f*cimag(row[j]); }
    }
    return (totr + I*toti)/ (double)lim;
}

// 8-lane SIMD Glynn: lanes fix delta of rows n-3,n-2,n-1
static cplx perm8(const cplx *M, int n){
    if(n<8) return perm(M,n);
    double sr[64*8] __attribute__((aligned(64))), si[64*8] __attribute__((aligned(64)));
    double sg[8] __attribute__((aligned(64)));
    double accr[8]={0}, acci[8]={0};
    for(int l=0;l<8;l++){
        double d[3]; for(int t=0;t<3;t++) d[t]=((l>>t)&1)? -1.0: 1.0;
        sg[l]=d[0]*d[1]*d[2];
        for(int j=0;j<n;j++){
            double ar=0, ai=0;
            for(int i=0;i<n-3;i++){ ar+=creal(M[i*n+j]); ai+=cimag(M[i*n+j]); }
            for(int t=0;t<3;t++){ ar+=d[t]*creal(M[(n-3+t)*n+j]); ai+=d[t]*cimag(M[(n-3+t)*n+j]); }
            sr[j*8+l]=ar; si[j*8+l]=ai;
        }
    }
    int delta[64]; for(int i=0;i<n;i++) delta[i]=1;
    double rowr[64], rowi[64];
    uint64_t lim = 1ULL<<(n-4);
    double gs=1.0;
    for(uint64_t g=0; g<lim; g++){
        double pr[8] __attribute__((aligned(64))), pi[8] __attribute__((aligned(64)));
        for(int l=0;l<8;l++){ pr[l]=sr[l]; pi[l]=si[l]; }
        for(int j=1;j<n;j++){
            const double *a=sr+j*8, *b=si+j*8;
            for(int l=0;l<8;l++){ double tr=pr[l]*a[l]-pi[l]*b[l]; pi[l]=pr[l]*b[l]+pi[l]*a[l]; pr[l]=tr; }
        }
        for(int l=0;l<8;l++){ accr[l]+=gs*sg[l]*pr[l]; acci[l]+=gs*sg[l]*pi[l]; }
        if(g+1==lim) break;
        int k = __builtin_ctzll(g+1)+1;   // rows 1..n-4
        double f = (delta[k]>0)? -2.0 : 2.0;
        delta[k]=-delta[k]; gs=-gs;
        const cplx *row=M+k*n;
        for(int j=0;j<n;j++){ rowr[j]=f*creal(row[j]); rowi[j]=f*cimag(row[j]); }
        for(int j=0;j<n;j++){ double *a=sr+j*8, *b=si+j*8; double xr=rowr[j], xi=rowi[j];
            for(int l=0;l<8;l++){ a[l]+=xr; b[l]+=xi; } }
    }
    double tr=0, ti=0; for(int l=0;l<8;l++){ tr+=accr[l]; ti+=acci[l]; }
    return (tr+I*ti)/(double)(1ULL<<(n-1));
}

static int *spin; // 1 up, 0 down
static cplx *Mbuf;
static cplx amp(const int *sp){
    int U[64],D[64],nu=0,nd=0;
    for(int i=0;i<N;i++){ if(sp[i]) U[nu++]=i; else D[nd++]=i; }
    for(int a=0;a<n;a++) for(int b=0;b<n;b++) Mbuf[a*n+b]=F[U[a]*N+D[b]];
    return perm8(Mbuf,n);
}
static double eloc(int *sp, cplx a0, double *offd){
    double ez=0; cplx eo=0;
    for(int b=0;b<NB;b++){
        int i=bi[b], j=bj[b];
        if(sp[i]==sp[j]) ez+=0.25; else {
            ez-=0.25;
            sp[i]^=1; sp[j]^=1;
            cplx a1=amp(sp);
            sp[i]^=1; sp[j]^=1;
            eo += 0.5*a1/a0;
        }
    }
    *offd = cimag(eo);
    return (ez+creal(eo))/N;
}
static int KSUB=0;
static double eloc_sub(int *sp, cplx a0){
    // unbiased estimator using KSUB random distinct bonds
    static int idx[1024]; for(int b=0;b<NB;b++) idx[b]=b;
    double e=0;
    for(int k=0;k<KSUB;k++){ int r=k+rnext()%(NB-k); int t=idx[k]; idx[k]=idx[r]; idx[r]=t; int b=idx[k];
        int i=bi[b], j=bj[b];
        if(sp[i]==sp[j]) e+=0.25; else { e-=0.25; sp[i]^=1; sp[j]^=1; cplx a1=amp(sp); sp[i]^=1; sp[j]^=1; e+=creal(0.5*a1/a0); } }
    return e*(double)NB/KSUB/N;
}
int main(int argc, char **argv){
    if(argc<8){ fprintf(stderr,"usage\n"); return 1; }
    FILE *fp=fopen(argv[1],"r"); int mode=atoi(argv[2]); uint64_t seed=strtoull(argv[3],0,10);
    long nmeas=atol(argv[4]); int swb=atoi(argv[5]); int nth=atoi(argv[6]); FILE *fo=fopen(argv[7],"w"); if(argc>8) KSUB=atoi(argv[8]);
    if(fscanf(fp,"%d %d",&N,&NB)!=2) return 2; n=N/2;
    bi=malloc(NB*sizeof(int)); bj=malloc(NB*sizeof(int));
    for(int b=0;b<NB;b++) if(fscanf(fp,"%d %d",&bi[b],&bj[b])!=2) return 3;
    F=malloc((size_t)N*N*sizeof(cplx));
    for(int k=0;k<N*N;k++){ double re,im; if(fscanf(fp,"%lf %lf",&re,&im)!=2) return 4; F[k]=re+I*im; }
    fclose(fp);
    Mbuf=malloc((size_t)n*n*sizeof(cplx)); spin=calloc(N,sizeof(int));
    rng_s[0]=seed*0x9E3779B97F4A7C15ULL+1; rng_s[1]=seed^0xD1B54A32D192ED03ULL; for(int k=0;k<20;k++) rnext();
    if(mode==2){ for(int i=0;i<N;i++) spin[i]=(i<n); cplx a=amp(spin); fprintf(fo,"%.17g %.17g\n",creal(a),cimag(a)); return 0; }
    if(mode==3){ for(int rep=0;rep<6;rep++){ for(int i=0;i<N;i++) spin[i]=0; for(int k=0;k<n;){ int i=rnext()%N; if(!spin[i]){spin[i]=1;k++;} } int U[64],D[64],nu=0,nd=0; for(int i=0;i<N;i++){ if(spin[i]) U[nu++]=i; else D[nd++]=i; } for(int a=0;a<n;a++) for(int b=0;b<n;b++) Mbuf[a*n+b]=F[U[a]*N+D[b]]; cplx p2=perm8(Mbuf,n); cplx *M2=malloc(n*n*sizeof(cplx)); for(int a=0;a<n;a++) for(int b=0;b<n;b++) M2[a*n+b]=Mbuf[(n-1-a)*n+(b+3)%n]; cplx p3=perm8(M2,n); free(M2); fprintf(fo,"%.6e reldiff %.2e\n",cabs(p2),cabs(p2-p3)/cabs(p2)); } return 0; }
    if(mode==1){
        // exact enumeration over all S^z=0 configurations
        double num=0, den=0, numim=0;
        for(uint64_t c=0;c<(1ULL<<N);c++){
            if(__builtin_popcountll(c)!=n) continue;
            for(int i=0;i<N;i++) spin[i]=(c>>i)&1;
            cplx a0=amp(spin); double w=creal(a0*conj(a0)); if(w<1e-300) continue;
            // <x|H|psi> / psi(x) weighted
            double off; double e=eloc(spin,a0,&off);
            num+=w*e; den+=w; numim+=w*off;
        }
        fprintf(fo,"EXACT %.12f imag %.3e norm %.6e\n",num/den,numim/den/N,den);
        return 0;
    }
    // VMC: random initial config with n up
    for(int i=0;i<N;i++) spin[i]=0;
    for(int k=0;k<n;){ int i=rnext()%N; if(!spin[i]){spin[i]=1;k++;} }
    cplx a0=amp(spin);
    while(cabs(a0)<1e-300){ for(int i=0;i<N;i++) spin[i]=0; for(int k=0;k<n;){ int i=rnext()%N; if(!spin[i]){spin[i]=1;k++;} } a0=amp(spin); }
    long acc=0, prop=0;
    for(long m=-nth; m<nmeas; m++){
        for(int s=0;s<swb*N/2;s++){
            int b=rnext()%NB; int i=bi[b], j=bj[b];
            if(spin[i]==spin[j]) continue;
            spin[i]^=1; spin[j]^=1; cplx a1=amp(spin); prop++;
            double r=creal(a1*conj(a1))/creal(a0*conj(a0));
            if(runif()<r){ a0=a1; acc++; } else { spin[i]^=1; spin[j]^=1; }
        }
        if(m>=0){ if(KSUB>0){ double e=eloc_sub(spin,a0); fprintf(fo,"%.10f 0\n",e);} else { double off; double e=eloc(spin,a0,&off); fprintf(fo,"%.10f %.3e\n",e,off/N);} fflush(fo); }
    }
    fprintf(stderr,"acc %.3f\n",(double)acc/prop);
    return 0;
}
