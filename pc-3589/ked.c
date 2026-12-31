// ked.c : symmetry-resolved Lanczos ED for spin-1/2 Heisenberg models (N<=32)
// Usage:
//   ked scan cfg scanfile nev outprefix [savevec=1] [tol=1e-9]
//   ked corr cfg vecfile quadfile outfile
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <stdint.h>
#ifdef REALV
typedef double cplx;
#define conj(x) (x)
#define creal(x) (x)
#define cimag(x) (0.0)
#else
typedef double complex cplx;
#endif

static int N, nup, nsym, nsets, nmeas;
static uint32_t (*tab)[4][256];
static int *sflip; static cplx *chi;
static int *nb; static int **bi, **bj;
static uint32_t (*mtab)[4][256]; static int *mflip;
static uint32_t FULL;
static int nlo, nhi; static uint32_t lomask;
static int64_t *Jhi; static int32_t *Jlo;
static int64_t D; static uint32_t *rmap; // (op<<24)|(idx+1), 0 invalid
#define RIDX(x) ((int32_t)((x)&0xffffffu)-1)
#define ROP(x) ((x)>>24)
static int64_t R; static uint32_t *reps; static double *nrm;

static inline uint32_t app(uint32_t (*t)[256], int fl, uint32_t s){
  uint32_t r = t[0][s&255] | t[1][(s>>8)&255] | t[2][(s>>16)&255] | t[3][(s>>24)&255];
  if(fl) r ^= FULL; return r; }
static inline int64_t rank_of(uint32_t s){ return Jhi[s>>nlo] + Jlo[s & lomask]; }
static int64_t binom(int n,int k){ if(k<0||k>n) return 0; int64_t r=1; for(int i=1;i<=k;i++) r = r*(n-k+i)/i; return r; }

static void build_tab(uint32_t (*t)[256], int *p){
  for(int b=0;b<4;b++) for(int v=0;v<256;v++){ uint32_t r=0; for(int k=0;k<8;k++){ int site=b*8+k; if(site<N && ((v>>k)&1)) r |= 1u<<p[site]; } t[b][v]=r; } }

static void read_cfg(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){perror(fn);exit(1);}
  if(fscanf(f,"%d %d",&N,&nup)!=2) exit(2);
  FULL = (N==32)?0xffffffffu:((1u<<N)-1);
  fscanf(f,"%d",&nsym);
  tab = malloc(sizeof(*tab)*nsym); sflip=malloc(sizeof(int)*nsym); chi=malloc(sizeof(cplx)*nsym);
  int p[32];
  for(int g=0;g<nsym;g++){ double re,im; fscanf(f,"%d %lf %lf",&sflip[g],&re,&im); 
#ifdef REALV
 if(fabs(im)>1e-9){fprintf(stderr,"complex chi in REALV build\n"); exit(5);} chi[g]=re;
#else
 chi[g]=re+I*im;
#endif
 for(int i=0;i<N;i++) fscanf(f,"%d",&p[i]); build_tab(tab[g],p); }
  fscanf(f,"%d",&nsets); nb=malloc(sizeof(int)*nsets); bi=malloc(sizeof(int*)*nsets); bj=malloc(sizeof(int*)*nsets);
  for(int k=0;k<nsets;k++){ fscanf(f,"%d",&nb[k]); bi[k]=malloc(sizeof(int)*nb[k]); bj[k]=malloc(sizeof(int)*nb[k]); for(int b=0;b<nb[k];b++) fscanf(f,"%d %d",&bi[k][b],&bj[k][b]); }
  if(fscanf(f,"%d",&nmeas)!=1) nmeas=0;
  mtab=malloc(sizeof(*mtab)*(nmeas+1)); mflip=malloc(sizeof(int)*(nmeas+1));
  for(int m=0;m<nmeas;m++){ fscanf(f,"%d",&mflip[m]); for(int i=0;i<N;i++) fscanf(f,"%d",&p[i]); build_tab(mtab[m],p); }
  fclose(f);
}

static void build_basis(void){
  nlo = N/2; nhi = N-nlo; lomask=(1u<<nlo)-1;
  Jlo = malloc(sizeof(int32_t)<<nlo); int cnt[33]={0};
  for(uint32_t l=0;l<(1u<<nlo);l++){ int pc=__builtin_popcount(l); Jlo[l]=cnt[pc]++; }
  Jhi = malloc(sizeof(int64_t)<<nhi); int64_t off=0;
  for(uint32_t h=0;h<(1u<<nhi);h++){ int pc=__builtin_popcount(h); int need=nup-pc; if(need>=0 && need<=nlo){ Jhi[h]=off; off+=binom(nlo,need);} else Jhi[h]=-1; }
  D=off;
  rmap=malloc(sizeof(uint32_t)*D);
  // lower pattern lists by popcount
  uint32_t **lol=malloc(sizeof(uint32_t*)*(nlo+1)); int *nl=calloc(nlo+1,sizeof(int));
  for(int pc=0;pc<=nlo;pc++){ lol[pc]=malloc(sizeof(uint32_t)*binom(nlo,pc)); }
  for(uint32_t l=0;l<(1u<<nlo);l++){ int pc=__builtin_popcount(l); lol[pc][nl[pc]++]=l; }
  int64_t cap=1024; reps=malloc(sizeof(uint32_t)*cap); nrm=malloc(sizeof(double)*cap); R=0;
  int64_t idx=0;
  for(uint32_t h=0;h<(1u<<nhi);h++){ int pc=__builtin_popcount(h); int need=nup-pc; if(need<0||need>nlo) continue;
    for(int q=0;q<nl[need];q++){ uint32_t s=(h<<nlo)|lol[need][q];
      uint32_t mn=s; int gm=0; cplx nsum=0;
      for(int g=0;g<nsym;g++){ uint32_t t=app(tab[g],sflip[g],s); if(t<mn){mn=t;gm=g;} if(t==s) nsum+=conj(chi[g]); }
      if(mn==s){ if(cabs(nsum)>1e-6){ if(R==cap){cap*=2; reps=realloc(reps,sizeof(uint32_t)*cap); nrm=realloc(nrm,sizeof(double)*cap);} reps[R]=s; nrm[R]=sqrt(creal(nsum)); rmap[idx]=(uint32_t)(R+1); R++; } else { rmap[idx]=0; } }
      else { int64_t j=rank_of(mn); rmap[idx]= rmap[j] ? ((rmap[j]&0xffffffu)|((uint32_t)gm<<24)) : 0; }
      idx++; } }
  for(int pc=0;pc<=nlo;pc++) free(lol[pc]); free(lol); free(nl);
  fprintf(stderr,"N=%d nup=%d D=%lld nsym=%d R=%lld\n",N,nup,(long long)D,nsym,(long long)R);
}

static double *Jc; // couplings per set
static void matvec(const cplx*v, cplx*w){
  #pragma omp parallel for schedule(dynamic,4096)
  for(int64_t a=0;a<R;a++){ uint32_t s=reps[a]; double dg=0; cplx acc=0;
    for(int k=0;k<nsets;k++){ double J=Jc[k]; if(J==0) continue; int*I_=bi[k],*J_=bj[k];
      for(int b=0;b<nb[k];b++){ int i=I_[b], j=J_[b]; uint32_t x=((s>>i)^(s>>j))&1u;
        if(!x) dg+=0.25*J; else { dg-=0.25*J; uint32_t t=s^((1u<<i)|(1u<<j)); uint32_t rm=rmap[rank_of(t)]; if(rm){ int32_t bb=RIDX(rm); acc += 0.5*J*chi[ROP(rm)]*nrm[bb]*v[bb]; } } } }
    w[a]=dg*v[a] + acc/nrm[a]; } }
// all-pairs sum_{i<j} S_i.S_j
static void matvec_allpairs(const cplx*v, cplx*w){
  #pragma omp parallel for schedule(dynamic,4096)
  for(int64_t a=0;a<R;a++){ uint32_t s=reps[a]; double dg=0; cplx acc=0;
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ uint32_t x=((s>>i)^(s>>j))&1u; if(!x) dg+=0.25; else { dg-=0.25; uint32_t t=s^((1u<<i)|(1u<<j)); uint32_t rm=rmap[rank_of(t)]; if(rm){ int32_t bb=RIDX(rm); acc+=0.5*chi[ROP(rm)]*nrm[bb]*v[bb]; } } }
    w[a]=dg*v[a]+acc/nrm[a]; } }
static void matvec_set(int k, const cplx*v, cplx*w){ double *sv=malloc(sizeof(double)*nsets); memcpy(sv,Jc,sizeof(double)*nsets); for(int q=0;q<nsets;q++) Jc[q]=(q==k); matvec(v,w); memcpy(Jc,sv,sizeof(double)*nsets); free(sv); }
static cplx dotc(const cplx*a,const cplx*b){ double sr=0,si=0;
  #pragma omp parallel for reduction(+:sr,si)
  for(int64_t i=0;i<R;i++){ cplx t=conj(a[i])*b[i]; sr+=creal(t); si+=cimag(t);}
#ifdef REALV
  return sr;
#else
  return sr+I*si;
#endif
}
static double nrm2(const cplx*a){ double s=0; for(int64_t i=0;i<R;i++) s+=creal(a[i])*creal(a[i])+cimag(a[i])*cimag(a[i]); return sqrt(s); }
static cplx meas_op(int m, const cplx*v){ cplx s=0; for(int64_t b=0;b<R;b++){ if(v[b]==0) continue; uint32_t t=app(mtab[m],mflip[m],reps[b]); uint32_t rm=rmap[rank_of(t)]; if(!rm) continue; int32_t c=RIDX(rm); s += v[b]*conj(v[c])*conj(chi[ROP(rm)])*nrm[c]/nrm[b]; } return s; }

// tqli: symmetric tridiagonal eigen (NR), d[0..n-1], e[0..n-1] (e[i] couples i,i+1 after shift), z n*n
static double pythag(double a,double b){ return hypot(a,b); }
static void tqli(double*d,double*e,int n,double*z){
  for(int i=1;i<n;i++) e[i-1]=e[i]; e[n-1]=0.0;
  for(int l=0;l<n;l++){ int iter=0,m; do{ for(m=l;m<n-1;m++){ double dd=fabs(d[m])+fabs(d[m+1]); if(fabs(e[m])<=1e-15*dd) break; }
      if(m!=l){ if(iter++==60){fprintf(stderr,"tqli iter\n"); break;} double g=(d[l+1]-d[l])/(2.0*e[l]); double r=pythag(g,1.0); g=d[m]-d[l]+e[l]/(g+(g>=0?fabs(r):-fabs(r))); double s=1,c=1,p=0; int i;
        for(i=m-1;i>=l;i--){ double f=s*e[i], b=c*e[i]; e[i+1]=(r=pythag(f,g)); if(r==0.0){ d[i+1]-=p; e[m]=0.0; break;} s=f/r; c=g/r; g=d[i+1]-p; r=(d[i]-g)*s+2.0*c*b; d[i+1]=g+(p=s*r); g=c*r-b;
          for(int k=0;k<n;k++){ f=z[k*n+i+1]; z[k*n+i+1]=s*z[k*n+i]+c*f; z[k*n+i]=c*z[k*n+i]-s*f; } }
        if(r==0.0 && i>=l) continue; d[l]-=p; e[l]=g; e[m]=0.0; } } while(m!=l); } }
// lowest eigenpair of T (alpha[0..m-1], beta[0..m-2])
static double tri_lowest(const double*al,const double*be,int m,double*vec){
  double *d=malloc(sizeof(double)*m),*e=malloc(sizeof(double)*m),*z=calloc((size_t)m*m,sizeof(double));
  for(int i=0;i<m;i++){ d[i]=al[i]; e[i]=(i>0)?be[i-1]:0; z[i*m+i]=1; }
  tqli(d,e,m,z); int im=0; for(int i=1;i<m;i++) if(d[i]<d[im]) im=i; double E=d[im];
  if(vec) for(int k=0;k<m;k++) vec[k]=z[k*m+im];
  free(d);free(e);free(z); return E; }

static void orth(cplx*w, cplx**defl,int nd){ for(int q=0;q<nd;q++){ cplx c=dotc(defl[q],w); for(int64_t i=0;i<R;i++) w[i]-=c*defl[q][i]; } }

// one Lanczos cycle from start x (normalized, orth to defl). returns E, writes psi
static double lanczos_cycle(cplx*x, cplx**defl,int nd, int maxit, double tol, cplx*psi, cplx*v0,cplx*v1,cplx*w, int *itsout){
  double *al=malloc(sizeof(double)*maxit),*be=malloc(sizeof(double)*maxit),*sv=malloc(sizeof(double)*maxit);
  memcpy(v1,x,sizeof(cplx)*R); memset(v0,0,sizeof(cplx)*R); int m=0; double E=0,Eold=1e300; double bprev=0;
  for(int j=0;j<maxit;j++){ matvec(v1,w); orth(w,defl,nd); double a=creal(dotc(v1,w)); al[j]=a;
    for(int64_t i=0;i<R;i++) w[i]-=a*v1[i]+bprev*v0[i]; orth(w,defl,nd);
    double b=nrm2(w); be[j]=b; m=j+1;
    if((j%5==4)||b<1e-12||j==maxit-1){ E=tri_lowest(al,be,m,sv); double res=fabs(b*sv[m-1]); if(res<tol||b<1e-12||fabs(E-Eold)<1e-14) break; Eold=E; }
    for(int64_t i=0;i<R;i++){ cplx t=v1[i]; v1[i]=w[i]/b; v0[i]=t; } bprev=b; }
  E=tri_lowest(al,be,m,sv);
  // pass 2
  memcpy(v1,x,sizeof(cplx)*R); memset(v0,0,sizeof(cplx)*R); memset(psi,0,sizeof(cplx)*R); bprev=0;
  for(int j=0;j<m;j++){ for(int64_t i=0;i<R;i++) psi[i]+=sv[j]*v1[i]; if(j==m-1) break; matvec(v1,w); orth(w,defl,nd);
    for(int64_t i=0;i<R;i++) w[i]-=al[j]*v1[i]+bprev*v0[i]; orth(w,defl,nd);
    double b=be[j]; for(int64_t i=0;i<R;i++){ cplx t=v1[i]; v1[i]=w[i]/b; v0[i]=t; } bprev=b; }
  orth(psi,defl,nd); double nn=nrm2(psi); for(int64_t i=0;i<R;i++) psi[i]/=nn;
  free(al);free(be);free(sv); *itsout=m; return E; }

static uint64_t rng=88172645463325252ull; static double urand(){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return (rng>>11)*(1.0/9007199254740992.0); }

int main(int argc,char**argv){
  if(argc<3){fprintf(stderr,"usage\n");return 1;}
  read_cfg(argv[2]); build_basis();
  if(!strcmp(argv[1],"scan")){
    const char*scanfn=argv[3]; int nev=atoi(argv[4]); const char*out=argv[5]; int save=argc>6?atoi(argv[6]):1; double tol=argc>7?atof(argv[7]):1e-9;
    Jc=malloc(sizeof(double)*nsets);
    cplx **ev=malloc(sizeof(cplx*)*nev); for(int q=0;q<nev;q++){ ev[q]=malloc(sizeof(cplx)*R); for(int64_t i=0;i<R;i++) ev[q][i]=urand()-0.5; }
    int haveprev=0;
    cplx *x=malloc(sizeof(cplx)*R),*psi=malloc(sizeof(cplx)*R),*v0=malloc(sizeof(cplx)*R),*v1=malloc(sizeof(cplx)*R),*w=malloc(sizeof(cplx)*R);
    int complexsec=0; for(int g=0;g<nsym;g++) if(fabs(cimag(chi[g]))>1e-12) complexsec=1;
    FILE*sf=fopen(scanfn,"r"); char line[1024]; int li=0; char fn[1024]; snprintf(fn,sizeof fn,"%s.dat",out); FILE*of=fopen(fn,"w");
    fprintf(of,"# line state J... E residual S2 <set_k>... <meas_m> re im ...\n");
    while(fgets(line,sizeof line,sf)){ if(line[0]=='#'||strlen(line)<2) continue; char*p=line; for(int k=0;k<nsets;k++) Jc[k]=strtod(p,&p);
      if(R==0){ li++; continue; }
      for(int q=0;q<nev;q++){
        // start: previous vector + noise
        for(int64_t i=0;i<R;i++){ double nz=(urand()-0.5); cplx base= haveprev? ev[q][i] : 0; 
#ifdef REALV
 x[i]= base + (haveprev?1e-3:1.0)*nz;
#else
 x[i]= base + (haveprev?1e-3:1.0)*(nz + (complexsec? I*(urand()-0.5):0));
#endif
 }
        orth(x,ev,q); double nn=nrm2(x); for(int64_t i=0;i<R;i++) x[i]/=nn;
        double E=0,res=1; int its=0,tot=0;
        for(int cyc=0;cyc<12;cyc++){ E=lanczos_cycle(x,ev,q,250,tol*0.1,psi,v0,v1,w,&its); tot+=its; matvec(psi,w); orth(w,ev,q); double r2=0; for(int64_t i=0;i<R;i++){ cplx d_=w[i]-E*psi[i]; r2+=creal(d_)*creal(d_)+cimag(d_)*cimag(d_);} res=sqrt(r2); memcpy(x,psi,sizeof(cplx)*R); if(res<tol*10) break; }
        // Rayleigh quotient with full H (no deflation)
        matvec(psi,w); E=creal(dotc(psi,w));
        // store into ev[q]
        memcpy(ev[q],psi,sizeof(cplx)*R);
        double S2=-1; if(!getenv("NOS2")){ matvec_allpairs(psi,w); S2=0.75*N+2.0*creal(dotc(psi,w)); }
        fprintf(of,"%d %d",li,q); for(int k=0;k<nsets;k++) fprintf(of," %.6f",Jc[k]); fprintf(of," %.14f %.2e %.8f",E,res,S2);
        for(int k=0;k<nsets;k++){ matvec_set(k,psi,w); fprintf(of," %.12f",creal(dotc(psi,w))); }
        for(int mm=0;mm<nmeas;mm++){ cplx c=meas_op(mm,psi); fprintf(of," %.8f %.8f",creal(c),cimag(c)); }
        fprintf(of," its=%d\n",tot); fflush(of);
        if(save){ snprintf(fn,sizeof fn,"%s_l%d_s%d.bin",out,li,q); FILE*vf=fopen(fn,"wb"); { int64_t hdr = R | ((int64_t)(sizeof(cplx)==8)<<62); fwrite(&hdr,sizeof(int64_t),1,vf);} fwrite(psi,sizeof(cplx),R,vf); fclose(vf); }
      }
      // sort ev by energy not needed (deflation gives ascending in exact arithmetic)
      haveprev=1; li++; }
    fclose(of); fclose(sf); return 0;
  }
  if(!strcmp(argv[1],"corr")){
    // quadfile lines: i j k l  -> <(S_i.S_j)(S_k.S_l)> ; if k<0 -> <S_i.S_j>
    FILE*vf=fopen(argv[3],"rb"); int64_t RR; fread(&RR,sizeof(int64_t),1,vf); if(((RR>>62)&1) != (sizeof(cplx)==8)){fprintf(stderr,"real/complex mismatch\n");return 4;} RR &= ~((int64_t)1<<62); if(RR!=R){fprintf(stderr,"R mismatch\n");return 3;} cplx*v=malloc(sizeof(cplx)*R); fread(v,sizeof(cplx),R,vf); fclose(vf);
    double G=0; G=nsym; double sq=1.0/sqrt(G);
    FILE*qf=fopen(argv[4],"r"); FILE*of=fopen(argv[5],"w"); int i,j,k,l;
    while(fscanf(qf,"%d %d %d %d",&i,&j,&k,&l)==4){ cplx tot=0;
      // iterate over full basis via ranks: loop states
      for(uint32_t h=0;h<(1u<<nhi);h++){ if(Jhi[h]<0) continue; int need=nup-__builtin_popcount(h);
        for(uint32_t lo=0;lo<(1u<<nlo);lo++){ if(__builtin_popcount(lo)!=need) continue; uint32_t s=(h<<nlo)|lo; uint32_t rm=rmap[rank_of(s)]; if(!rm) continue; int32_t a=RIDX(rm); cplx amp=v[a]*chi[ROP(rm)]*nrm[a]*sq; if(amp==0) continue;
          // apply B = S_k.S_l (or identity) then A = S_i.S_j
          uint32_t st1[2]; double c1[2]; int n1=0;
          if(k<0){ st1[0]=s; c1[0]=1; n1=1; } else { uint32_t x=((s>>k)^(s>>l))&1u; if(!x){ st1[0]=s;c1[0]=0.25;n1=1;} else { st1[0]=s;c1[0]=-0.25; st1[1]=s^((1u<<k)|(1u<<l)); c1[1]=0.5; n1=2; } }
          for(int q=0;q<n1;q++){ uint32_t t=st1[q]; uint32_t x=((t>>i)^(t>>j))&1u; uint32_t t2[2]; double c2[2]; int n2;
            if(!x){t2[0]=t;c2[0]=0.25;n2=1;} else {t2[0]=t;c2[0]=-0.25;t2[1]=t^((1u<<i)|(1u<<j));c2[1]=0.5;n2=2;}
            for(int u=0;u<n2;u++){ uint32_t rm2=rmap[rank_of(t2[u])]; if(!rm2) continue; int32_t b=RIDX(rm2); cplx amp2=v[b]*chi[ROP(rm2)]*nrm[b]*sq; tot+=conj(amp2)*c1[q]*c2[u]*amp; } } } }
      fprintf(of,"%d %d %d %d %.12f %.3e\n",i,j,k,l,creal(tot),cimag(tot)); fflush(of); }
    fclose(of); return 0;
  }
  return 0;
}
