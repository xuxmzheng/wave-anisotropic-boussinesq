/* boussinesq.c  -  MPI solver of the forced Boussinesq perturbation system on the periodic box [0,2pi]^2

   Vorticity-temperature form of the first-order system that is equivalent to the wave formulation of the paper:
      w_t     + u.grad w     = nu D_11 w      + D_1 theta + rho,     rho = D_1 R_u2 - D_2 R_u1
      theta_t + u.grad theta = eta D_22 theta - u2        + q,       q   = R_theta
   Compatible initial data:   R = 0.
   Incompatible initial data: R(0) = ( nu (D_22 - D_11) u(0), eta (D_11 - D_22) theta(0) ).
   R solves its own linear system. Each Fourier mode of R is advanced with its exact 2x2 matrix exponential.
   The modes k1=0 of w and theta are written as (exact solution without the products u.grad) + deviation, and only the
   deviation is advanced. So the limits of the horizontal means carry no time-step error.
   Space: Fourier pseudo-spectral with the 2/3 rule.  Time: 4th-order Runge-Kutta, dissipation integrated exactly.

   Parallel: FFTW MPI (slab decomposition).
      physical space: x1 is distributed,  index (i,j) = i*(row length)+j,  i = local x1, j = x2
      Fourier space:  k2 is distributed (transposed output), index jj = j*N0+i,  j = local k2 >= 0, i = k1
   The four transforms of each stage are done together, to save communication.

   Run:  mpirun -np 4 ./boussinesq   in a folder with the file "input" (see README.md)                           */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <signal.h>
#include <unistd.h>
#include <mpi.h>
#include <fftw3-mpi.h>
#undef I
#define I _Complex_I
#define PI 3.14159265358979323846
typedef double complex cplx;

/* ---------- parameters from "input" ---------- */
double TMAX, dt, dt_norms, dt_print, eta, nu, epsilon, WALL_HOURS, dt_measure, len_measure;
int N0, N1, data_set, incompatible, irestart, K_measure;
char restart;

/* ---------- parallel layout and arrays ---------- */
int my_rank, nprocs;
ptrdiff_t alloc_local, local_n0, local_start, local_nk, local_kstart;   /* x1 slab; k2 slab */
int NK, ND, KM, row;             /* NK=N1/2+1; ND=local number of modes; KM=largest kept mode; row=padded x2 length */
double *k1, *k2, *ksq, *ksqi, *wt;  int *keep;
double *phys;  cplx *spec;       /* transform buffers, four interleaved fields */
fftw_plan planR2C, planC2R;
double umax;
volatile sig_atomic_t got_signal = 0;
static void on_signal(int s){ (void)s; got_signal = 1; }

static void quit(const char *msg, const char *arg){   /* error on one process: stop all of them */
   fprintf(stderr, "ERROR: %s %s\n", msg, arg); fflush(stderr); MPI_Abort(MPI_COMM_WORLD, 1); exit(1); }
static cplx *newc(void){ size_t n = ND > 0 ? ND : 1; cplx *a = fftw_alloc_complex(n); if(!a) quit("out of memory",""); memset(a,0,n*sizeof(cplx)); return a; }
static double *newd(void){ size_t n = ND > 0 ? ND : 1; double *a = fftw_alloc_real(n); if(!a) quit("out of memory",""); memset(a,0,n*sizeof(double)); return a; }

/* ---------- input: each line is  value  //NAME ; the order does not matter ---------- */
static char *findline(const char *name, int optional){
   static char L[256]; FILE *f = fopen("input","r"); if(!f) quit("cannot open the file","input");
   while(fgets(L,256,f)){ char *c = strstr(L,"//"), nm[64]; if(c && sscanf(c+2,"%63s",nm)==1 && !strcmp(nm,name)){ fclose(f); return L; } }
   fclose(f); if(!optional) quit("missing in input:",name); return 0; }
static double getd(const char *name){ double a; if(sscanf(findline(name,0),"%lf",&a)!=1) quit("cannot read in input:",name); if(my_rank==0) printf(" read %-12s = %g\n",name,a); return a; }
static double getopt_d(const char *name, double def){ return findline(name,1) ? getd(name) : def; }
static void ReadInput(void){
   nu=getd("nu"); eta=getd("eta"); epsilon=getd("epsilon"); data_set=(int)getd("data_set"); incompatible=(int)getd("incompatible");
   N0=N1=(int)getd("N"); TMAX=getd("TMAX"); dt=getd("dt"); dt_norms=getd("dt_norms"); dt_print=getd("dt_print");
   /* the rest may be left out */
   restart='n'; if(findline("restart",1) && (sscanf(findline("restart",0)," %c",&restart)!=1 || !strchr("nya",restart))) quit("restart must be n, y or a","");
   irestart=(int)getopt_d("irestart",-1); WALL_HOURS=getopt_d("WALL_HOURS",0);
   dt_measure=getopt_d("dt_measure",dt_norms); len_measure=getopt_d("len_measure",60); K_measure=(int)getopt_d("K_measure",0); }
static long steps(double T, const char *name){ long n = lround(T/dt); if(n<1 || fabs(n*dt-T)>1e-9*(1+T)) quit("must be a positive multiple of dt:",name); return n; }

/* ---------- nonlinear terms, buoyancy, coupling and forcing ---------- */
static void RHS(cplx *fw, cplx *ft, const cplx *w, const cplx *th, const cplx *rho, const cplx *q, int compute_umax){
   for(int m=0; m<ND; m++){ spec[4*m]=I*k2[m]*ksqi[m]*w[m]; spec[4*m+1]=-I*k1[m]*ksqi[m]*w[m]; spec[4*m+2]=w[m]; spec[4*m+3]=th[m]; }
   fftw_mpi_execute_dft_c2r(planC2R, spec, phys);                  /* u1, u2, w, theta in physical space */
   double big=0;
   for(int i=0; i<local_n0; i++) for(int j=0; j<N1; j++){
      double *a = phys + 4*((ptrdiff_t)i*row+j), u1=a[0], u2=a[1], ww=a[2], tt=a[3];
      if(compute_umax){ double s=u1*u1+u2*u2; if(!(s<=big)) big=s; }
      a[0]=u1*ww; a[1]=u2*ww; a[2]=u1*tt; a[3]=u2*tt; }
   if(compute_umax){ if(!(big<1e300)) big=1e300; MPI_Allreduce(&big,&umax,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD); umax=sqrt(umax); }
   fftw_mpi_execute_dft_r2c(planR2C, phys, spec);
   double s = 1.0/((double)N0*N1);
   for(int m=0; m<ND; m++){
      if(!keep[m]){ fw[m]=ft[m]=0; continue; }
      cplx *a = spec+4*m;
      fw[m] = -I*s*(k1[m]*a[0]+k2[m]*a[1]) + I*k1[m]*th[m]        + rho[m];
      ft[m] = -I*s*(k1[m]*a[2]+k2[m]*a[3]) + I*k1[m]*ksqi[m]*w[m] + q[m]; } }

/* ---------- state files: "TWL1", int N, int K, then records {double t, w^, theta^}, only the modes |k1|,k2 <= K.
   dataNNNN and checkpoint have one record and then the three time integrals. K = K_measure in the files measureTTTTTT ---------- */
static int *cnt, *dsp;           /* for Gatherv / Scatterv, in complex numbers */
static cplx *all[2], *line;      /* on process 0 only */
static void gather(cplx **S){ for(int s=0;s<2;s++) MPI_Gatherv(S[s],ND,MPI_C_DOUBLE_COMPLEX,all[s],cnt,dsp,MPI_C_DOUBLE_COMPLEX,0,MPI_COMM_WORLD); }
static void put_header(FILE *f, int K){ int h[2]={N0,K}; if(fwrite("TWL1",1,4,f)!=4 || fwrite(h,4,2,f)!=2) quit("write failed",""); }
static void put_record(FILE *f, double t, int K){
   int ok = fwrite(&t,8,1,f)==1;
   for(int s=0;s<2;s++) for(int a=-K;a<=K;a++){ for(int b=0;b<=K;b++) line[b]=all[s][(ptrdiff_t)b*N0+(a<0?a+N0:a)]; ok &= fwrite(line,sizeof(cplx),K+1,f)==(size_t)(K+1); }
   if(!ok) quit("write failed (disk full or over quota?)",""); }
static double Int[3];              /* time integrals of W1 from 0 to t, without the factors: |D1 u|^2_H2, |D2 th~|^2_H2, |D1 th|^2_L2 */
static void write_state(const char *fn, double t){           /* new file first, then rename: a crash cannot destroy the old one */
   char tmp[300]; snprintf(tmp,300,"%s.new",fn); FILE *f=fopen(tmp,"wb"); if(!f) quit("cannot write",tmp);
   put_header(f,KM); put_record(f,t,KM); if(fwrite(Int,8,3,f)!=3) quit("write failed (disk full or over quota?)",""); fflush(f); fsync(fileno(f)); if(fclose(f) || rename(tmp,fn)) quit("cannot write",fn); }
static void read_state(const char *fn, double *t, cplx **S){
   if(my_rank==0){
      FILE *f=fopen(fn,"rb"); char m[4]; int h[2]; if(!f) quit("cannot open",fn);
      if(fread(m,1,4,f)!=4 || memcmp(m,"TWL1",4) || fread(h,4,2,f)!=2) quit("not a data file of this program:",fn);
      if(h[0]!=N0) quit("N in input differs from N of the data file",fn);
      int ok = fread(t,8,1,f)==1;
      for(int s=0;s<2;s++){ memset(all[s],0,sizeof(cplx)*(size_t)NK*N0);
         for(int a=-KM;a<=KM;a++){ ok &= fread(line,sizeof(cplx),KM+1,f)==(size_t)(KM+1); for(int b=0;b<=KM;b++) all[s][(ptrdiff_t)b*N0+(a<0?a+N0:a)]=line[b]; } }
      if(!ok || fread(Int,8,3,f)!=3) quit("truncated file:",fn);
      fclose(f); printf("starting from %s, t = %.4f\n",fn,*t); }
   MPI_Bcast(t,1,MPI_DOUBLE,0,MPI_COMM_WORLD); MPI_Bcast(Int,3,MPI_DOUBLE,0,MPI_COMM_WORLD);
   for(int s=0;s<2;s++) MPI_Scatterv(all[s],cnt,dsp,MPI_C_DOUBLE_COMPLEX,S[s],ND,MPI_C_DOUBLE_COMPLEX,0,MPI_COMM_WORLD); }

/* keep only the lines of a text file with time < t */
static void trim_text(const char *fn, double t){
   FILE *f=fopen(fn,"r"), *g; if(!f) return; char L[2000], tmp[300]; double a; snprintf(tmp,300,"%s.new",fn); g=fopen(tmp,"w"); if(!g) quit("cannot write",tmp);
   while(fgets(L,2000,f)) if(strchr(L,'\n') && (L[0]=='#' || (sscanf(L,"%lf",&a)==1 && a<t-1e-6))) fputs(L,g);
   fclose(f); if(fclose(g) || rename(tmp,fn)) quit("cannot write",fn); }

/* modes k1=0: exact solution at time t without the products.  L[0] = w0 (1 - nu k2^2 phi), phi = (1-exp(-eta k2^2 t))/(eta k2^2)  (phi = t if eta=0);
   L[1] = thbar(0) with the residual, which is constant for these modes; exp(-eta k2^2 t) thbar(0) without it */
static int ns, *shear;  static cplx *sh0[2];
static cplx exact(int s, int j, double t){ double q=k2[shear[j]]*k2[shear[j]], e=eta*q*t;
   if(s==1) return incompatible ? sh0[1][j] : exp(-e)*sh0[1][j];
   return incompatible ? sh0[0][j]*(eta>0 ? 1+nu/eta*expm1(-e) : 1-nu*q*t) : sh0[0][j]; }
static void add_exact(cplx **Y, double t, double sign){ for(int s=0;s<2;s++) for(int j=0;j<ns;j++) Y[s][shear[j]]+=sign*exact(s,j,t); }

static double theta0_1d(double s){ return 205.0/36-4*cos(s)-cos(2*s)-4.0/9*cos(3*s)-0.25*cos(4*s); }

int main(int argc, char **argv){
   MPI_Init(&argc,&argv); fftw_mpi_init();
   MPI_Comm_rank(MPI_COMM_WORLD,&my_rank); MPI_Comm_size(MPI_COMM_WORLD,&nprocs);
   double wall0=MPI_Wtime();
   if(my_rank==0) printf("input parameters:\n");
   ReadInput();
   if(N0<16 || N0%2) quit("N must be even and at least 16",""); 
   if(nprocs>N0/2) quit("too many processes for this N","");
   signal(SIGTERM,on_signal); signal(SIGUSR1,on_signal);

   /* ----- layout and plans ----- */
   NK=N1/2+1; KM=(N0-1)/3; row=2*NK; if(K_measure<1 || K_measure>KM) K_measure=KM;
   ptrdiff_t nc[2]={N0,NK}, nr[2]={N0,N1};
   alloc_local=fftw_mpi_local_size_many_transposed(2,nc,4,FFTW_MPI_DEFAULT_BLOCK,FFTW_MPI_DEFAULT_BLOCK,MPI_COMM_WORLD,&local_n0,&local_start,&local_nk,&local_kstart);
   ND=(int)(local_nk*N0);
   phys=fftw_alloc_real(2*alloc_local+16); spec=fftw_alloc_complex(alloc_local+8); if(!phys||!spec) quit("out of memory","");
   planR2C=fftw_mpi_plan_many_dft_r2c(2,nr,4,FFTW_MPI_DEFAULT_BLOCK,FFTW_MPI_DEFAULT_BLOCK,phys,spec,MPI_COMM_WORLD,FFTW_MEASURE|FFTW_MPI_TRANSPOSED_OUT);
   planC2R=fftw_mpi_plan_many_dft_c2r(2,nr,4,FFTW_MPI_DEFAULT_BLOCK,FFTW_MPI_DEFAULT_BLOCK,spec,phys,MPI_COMM_WORLD,FFTW_MEASURE|FFTW_MPI_TRANSPOSED_IN);
   if(!planR2C||!planC2R) quit("FFTW could not make a plan","");
   k1=newd(); k2=newd(); ksq=newd(); ksqi=newd(); wt=newd(); keep=(int*)calloc(ND+1,sizeof(int));
   for(int j=0;j<local_nk;j++) for(int i=0;i<N0;i++){ int m=j*N0+i;
      k1[m]=i<=N0/2?i:i-N0; k2[m]=local_kstart+j; ksq[m]=k1[m]*k1[m]+k2[m]*k2[m]; ksqi[m]=ksq[m]>0?1/ksq[m]:0;
      wt[m]=k2[m]==0?1:2;                                          /* the modes k2<0 are not stored */
      keep[m]=ksq[m]>0 && 3*fabs(k1[m])<N0 && 3*k2[m]<N1; }        /* 2/3 rule; zero mean */
   cnt=(int*)calloc(nprocs,sizeof(int)); dsp=(int*)calloc(nprocs,sizeof(int));
   { int st=(int)(local_kstart*N0); if(ND==0) st=0; MPI_Gather(&ND,1,MPI_INT,cnt,1,MPI_INT,0,MPI_COMM_WORLD); MPI_Gather(&st,1,MPI_INT,dsp,1,MPI_INT,0,MPI_COMM_WORLD); }
   if(my_rank==0){ for(int s=0;s<2;s++) all[s]=fftw_alloc_complex((size_t)NK*N0); line=fftw_alloc_complex(KM+1); if(!all[0]||!all[1]||!line) quit("out of memory",""); }

   cplx *S[2], *K[4][2], *Y[2], *R[2], *Rh[2], *Rf[2], *P[4], *thbar0=newc(); double *E[2];
   for(int s=0;s<2;s++){ S[s]=newc(); Y[s]=newc(); R[s]=newc(); Rh[s]=newc(); Rf[s]=newc(); E[s]=newd(); for(int j=0;j<4;j++) K[j][s]=newc(); }
   for(int j=0;j<4;j++) P[j]=newc();

   /* ----- data at t=0. They also define R(0) and the initial profile thbar(0) when we start from a later time ----- */
   for(int i=0;i<local_n0;i++) for(int j=0;j<N1;j++){ double x=2*PI*(local_start+i)/N0, y=2*PI*j/N1, *a=phys+4*((ptrdiff_t)i*row+j);
      a[0]=epsilon*pow(sin(3*x),2)*sin(6*y); a[1]=-epsilon*sin(6*x)*pow(sin(3*y),2);
      a[2]=epsilon*(data_set==1?theta0_1d(x)*theta0_1d(y):exp(sin(x))*cos(y)); a[3]=0; }
   fftw_mpi_execute_dft_r2c(planR2C,phys,spec);
   for(int m=0;m<ND;m++) if(keep[m]){ double s=1.0/((double)N0*N1), a=k1[m]*k1[m]-k2[m]*k2[m];
      S[0][m]=s*(I*k1[m]*spec[4*m+1]-I*k2[m]*spec[4*m]); S[1][m]=s*spec[4*m+2]; if(k1[m]==0) thbar0[m]=S[1][m];
      if(incompatible && k1[m]!=0){ R[0][m]=nu*a*S[0][m]; R[1][m]=-eta*a*S[1][m]; } }   /* R(0); it is zero for the compatible data. k1=0: see exact() */
   shear=(int*)calloc(ND+1,sizeof(int)); for(int m=0;m<ND;m++) if(keep[m] && k1[m]==0) shear[ns++]=m;
   for(int s=0;s<2;s++){ sh0[s]=newc(); for(int j=0;j<ns;j++) sh0[s][j]=S[s][shear[j]]; }

   /* ----- start: n = from t=0, y = from data<irestart>, a = from "checkpoint" if it exists, else as y (irestart>=0) or n ----- */
   double t=0; char fn[300]; int have=0, from_state=1;
   if(my_rank==0) have = restart=='a' && access("checkpoint",F_OK)==0;
   MPI_Bcast(&have,1,MPI_INT,0,MPI_COMM_WORLD);
   if(have) read_state("checkpoint",&t,S);
   else if(restart=='y' || (restart=='a' && irestart>=0)){ snprintf(fn,300,"data%04d",irestart); read_state(fn,&t,S); }
   else { from_state=0; if(my_rank==0) printf("starting from t = 0\n"); }

   add_exact(S,t,-1);                                            /* from here on S holds the deviation in the modes k1=0 */

   /* ----- weights of the three integrands of W1, H2 norm: 1+k1^2+k2^2+k1^4+k2^4+k1^2 k2^2 ----- */
   double *g1=newd(), *g2=newd(), *g3=newd(), *h2=newd(), gnow[3], gprev[3]={0}, gmid[3]={0};
   for(int m=0;m<ND;m++) if(keep[m]){ double a=k1[m]*k1[m], b=k2[m]*k2[m]; h2[m]=wt[m]*(1+a+b+a*a+b*b+a*b);
      g1[m]=a*h2[m]*ksqi[m]; g2[m]=a>0?b*h2[m]:0; g3[m]=a*wt[m]; }
   if(my_rank!=0) for(int j=0;j<3;j++) Int[j]=0;                  /* each process adds its own part; process 0 also holds the past */

   /* ----- exact propagators of R: once over [0,t], then over half a step; dissipation factors ----- */
   for(int pass=0; pass<2; pass++){ double tt = pass ? dt/2 : t; if(!pass && t==0) continue;
      for(int m=0;m<ND;m++){ if(!keep[m]) continue;
         double a=-eta*k2[m]*k2[m], d=-nu*k1[m]*k1[m]; cplx b=-I*k1[m], g=-I*k1[m]*ksqi[m], q0,q1,q2,q3;
         if(k1[m]==0){ q0=exp(a*tt); q1=q2=0; q3=1; }              /* the horizontal mean of R_theta is conserved exactly */
         else { double mu=(a+d)/2, de=(a-d)/2; cplx s=csqrt(de*de+b*g), ep=cexp((mu+s)*tt), em=cexp((mu-s)*tt), ch=(ep+em)/2, sh;
            if(cabs(s*tt)<1e-3){ cplx z=s*s*tt*tt; sh=exp(mu*tt)*tt*(1+z/6+z*z/120); } else sh=(ep-em)/(2*s);
            q0=ch+sh*de; q1=sh*b; q2=sh*g; q3=ch-sh*de; }
         if(!pass){ cplx x=R[0][m], y=R[1][m]; R[0][m]=q0*x+q1*y; R[1][m]=q2*x+q3*y; }
         else { P[0][m]=q0; P[1][m]=q1; P[2][m]=q2; P[3][m]=q3; E[0][m]=exp(d*tt); E[1][m]=exp(a*tt); } } }

   /* ----- times are whole numbers of steps from t=0, so the output times do not depend on where a run was stopped ----- */
   long it0=lround(t/dt), itmax=lround(TMAX/dt), it_norms=steps(dt_norms,"dt_norms"), it_print=steps(dt_print,"dt_print");
   long it_m=steps(dt_measure,"dt_measure"), it_len=steps(len_measure,"len_measure"), *ms=(long*)calloc(1000,sizeof(long)), it_ck=lround(100/dt); int nm=0;
   if(it_ck<2) it_ck=2;
   if(it_ck%2) it_ck++;
   if(it_norms%2 || it_print%2 || it0%2 || itmax%2) quit("TMAX, dt_norms, dt_print and the start time must be even multiples of dt","(Simpson rule in W1)");
   if(fabs(it0*dt-t)>1e-6) quit("the start time is not a multiple of dt","");
   if(my_rank==0){ FILE *f=fopen("measure_times","r"); char L[200]; double a; if(!f) printf("no file measure_times: no states are saved for the measure\n");
      else { while(nm<1000 && fgets(L,200,f)) if(L[0]!='#' && sscanf(L,"%lf",&a)==1) ms[nm++]=lround(a/dt); fclose(f); } }
   MPI_Bcast(&nm,1,MPI_INT,0,MPI_COMM_WORLD); MPI_Bcast(ms,1000,MPI_LONG,0,MPI_COMM_WORLD);
   FILE *fnorm=0, *ftrack=0;
   if(my_rank==0){
      unlink("finished");
      if(from_state){ trim_text("norms",t); trim_text("tracking",t);          /* drop what was written after the start time */
         long rec=8+2L*sizeof(cplx)*(2*K_measure+1)*(K_measure+1);
         for(int j=0;j<nm;j++) if(it0>=ms[j] && it0<=ms[j]+it_len){ snprintf(fn,300,"measure%06ld",lround(ms[j]*dt)); long n=(it0-ms[j]+it_m-1)/it_m;
            if(access(fn,F_OK)==0 && truncate(fn,12+n*rec)) quit("cannot shorten",fn); } }
      int newfile = !from_state || access("norms",F_OK)!=0;
      fnorm=fopen("norms",from_state?"a":"w"); ftrack=fopen("tracking",from_state?"a":"w"); if(!fnorm||!ftrack) quit("cannot write","norms or tracking");
      if(newfile){ fprintf(fnorm,"# N=%d dt=%g nu=%g eta=%g epsilon=%g data_set=%d incompatible=%d\n# t  W2  W3  |u1|_H1  |u2|_H1  |theta-thbar(0)|_L2  |ubar1|_L2  umax  tail(w)  tail(theta)  Re,Im of theta^(1,1)  W1  int|D1u|^2_H2  int|D2th~|^2_H2  int|D1th|^2_L2  |u|^2_H2  |theta|^2_H2 (mean of theta = 0)\n",N0,dt,nu,eta,epsilon,data_set,incompatible);
         fprintf(ftrack,"# t  theta at the points (3,105) (57,49) (80,98) (121,13) of the 128 grid, mean of theta = 0\n"); }
      printf("N=%d dt=%g TMAX=%g nprocs=%d, %d start times for the measure\n",N0,dt,TMAX,nprocs,nm); fflush(stdout); }

   /* ================= time loop ================= */
   const double A=4*PI*PI, sx[4]={3,57,80,121}, sy[4]={105,49,98,13}; double wall1=MPI_Wtime(); int stop=0, done=0; long it;
   for(it=it0; ; it++){
      t=it*dt;
      for(int s=0;s<2;s++) memcpy(Y[s],S[s],ND*sizeof(cplx));
      add_exact(Y,t,1);                                            /* Y = the full solution at time t */
      { double a1=0,a2=0,a3=0; const cplx *w=Y[0], *h=Y[1];        /* integrals: Simpson's rule on pairs of steps */
        for(int m=0;m<ND;m++){ double aw=creal(w[m])*creal(w[m])+cimag(w[m])*cimag(w[m]), at=creal(h[m])*creal(h[m])+cimag(h[m])*cimag(h[m]); a1+=g1[m]*aw; a2+=g2[m]*at; a3+=g3[m]*at; }
        gnow[0]=4*PI*PI*a1; gnow[1]=4*PI*PI*a2; gnow[2]=4*PI*PI*a3;
        if(it%2) memcpy(gmid,gnow,sizeof gnow);
        else { if(it>it0) for(int j=0;j<3;j++) Int[j]+=dt/3*(gprev[j]+4*gmid[j]+gnow[j]); memcpy(gprev,gnow,sizeof gnow); } }
      if(it%it_norms==0 || it==itmax){                             /* norms and tracking */
         double v[18]={0}, big[4]={0}, G[18], B[4];                /* sums: u~, th~, u1, u2, th-thbar0, ubar1, Re, Im, four points */
         for(int m=0;m<ND;m++) if(keep[m]){ double q1=k1[m]*k1[m], q2=k2[m]*k2[m], aw=cabs(Y[0][m]), at=cabs(Y[1][m]), H=1+ksq[m];
            double u1=wt[m]*aw*aw*q2*ksqi[m]*ksqi[m], u2=wt[m]*aw*aw*q1*ksqi[m]*ksqi[m], z=cabs(k1[m]==0 && incompatible ? S[1][m] : Y[1][m]-thbar0[m]);
            v[2]+=H*u1; v[3]+=H*u2; v[4]+=wt[m]*z*z; v[12]+=h2[m]*aw*aw*ksqi[m]; v[13]+=h2[m]*at*at; if(k1[m]!=0){ v[0]+=H*(u1+u2); v[1]+=H*wt[m]*at*at; } else v[5]+=u1;
            if(k1[m]==1&&k2[m]==1){ v[6]=creal(Y[1][m]); v[7]=cimag(Y[1][m]); }
            for(int p=0;p<4;p++) v[8+p]+=wt[m]*creal(Y[1][m]*cexp(I*2*PI/128*(k1[m]*sx[p]+k2[m]*sy[p])));
            if(aw>big[0]) big[0]=aw; if(at>big[1]) big[1]=at; if(fabs(k1[m])>.8*N0/3||k2[m]>.8*N0/3){ if(aw>big[2]) big[2]=aw; if(at>big[3]) big[3]=at; } }
         for(int j=0;j<3;j++) v[14+j]=Int[j];
         MPI_Reduce(v,G,18,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD); MPI_Reduce(big,B,4,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);
         RHS(K[0][0],K[0][1],Y[0],Y[1],R[0],R[1],1);
         if(my_rank==0){
            if(!(umax<1e6)) quit("the solution blew up (dt too large?)","");
            double a=sqrt(A*G[0]), b=sqrt(A*G[1]);
            fprintf(fnorm,"%.4f %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.2e %.2e %.15e %.15e %.10e %.10e %.10e %.10e %.10e %.10e\n",t,a+b,t*(a*a+b*b),sqrt(A*G[2]),sqrt(A*G[3]),sqrt(A*G[4]),sqrt(A*G[5]),umax,B[2]/B[0],B[3]/B[1],G[6],G[7],
                    A*(G[12]+G[13])+2*nu*G[14]+2*eta*G[15]+G[16],G[14],G[15],G[16],A*G[12],A*G[13]);
            fprintf(ftrack,"%.4f %.10e %.10e %.10e %.10e\n",t,G[8],G[9],G[10],G[11]); } }
      if(it%100==0){ int s=got_signal || (WALL_HOURS>0 && MPI_Wtime()-wall0>3600*WALL_HOURS); MPI_Allreduce(&s,&stop,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD); }
      done = it>=itmax;
      int im=-1; for(int j=0;j<nm;j++) if(it>=ms[j] && it<=ms[j]+it_len && (it-ms[j])%it_m==0) im=j;
      int pr = it%it_print==0 && it>it0, ck = (it%it_ck==0 && it>it0) || stop || done;
      if(im>=0 || pr || ck){ gather(Y);
         double loc[3]; memcpy(loc,Int,sizeof loc); MPI_Reduce(loc,Int,3,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD); if(my_rank!=0) for(int j=0;j<3;j++) Int[j]=0;
         if(my_rank==0){
            for(int j=0;j<nm;j++) if(it>=ms[j] && it<=ms[j]+it_len && (it-ms[j])%it_m==0){ snprintf(fn,300,"measure%06ld",lround(ms[j]*dt));
               int first = it==ms[j]; if(!first && access(fn,F_OK)!=0) continue;          /* its first state is missing: skip it */
               FILE *f=fopen(fn,first?"wb":"ab"); if(!f) quit("cannot write",fn); if(first) put_header(f,K_measure); put_record(f,t,K_measure); if(fclose(f)) quit("write failed",fn); }
            if(pr){ snprintf(fn,300,"data%04ld",it/it_print); write_state(fn,t); printf("t = %.2f  %s  umax = %.6f  %.3f s per time unit\n",t,fn,umax,(MPI_Wtime()-wall1)/((it-it0)*dt)); }
            if(ck){ if(fflush(fnorm)||fflush(ftrack)) quit("write failed","norms or tracking"); write_state("checkpoint",t); }
            fflush(stdout); } }
      if(done || stop) break;

      /* R at the middle and at the end of the step */
      for(int m=0;m<ND;m++){ Rh[0][m]=P[0][m]*R[0][m]+P[1][m]*R[1][m];  Rh[1][m]=P[2][m]*R[0][m]+P[3][m]*R[1][m];
                             Rf[0][m]=P[0][m]*Rh[0][m]+P[1][m]*Rh[1][m]; Rf[1][m]=P[2][m]*Rh[0][m]+P[3][m]*Rh[1][m]; }
      /* RK4 with integrating factor */
      RHS(K[0][0],K[0][1],Y[0],Y[1],R[0],R[1],0);
      for(int s=0;s<2;s++) for(int m=0;m<ND;m++) Y[s][m]=E[s][m]*(S[s][m]+dt/2*K[0][s][m]);
      add_exact(Y,t+dt/2,1);
      RHS(K[1][0],K[1][1],Y[0],Y[1],Rh[0],Rh[1],0);
      for(int s=0;s<2;s++) for(int m=0;m<ND;m++) Y[s][m]=E[s][m]*S[s][m]+dt/2*K[1][s][m];
      add_exact(Y,t+dt/2,1);
      RHS(K[2][0],K[2][1],Y[0],Y[1],Rh[0],Rh[1],0);
      for(int s=0;s<2;s++) for(int m=0;m<ND;m++) Y[s][m]=E[s][m]*(E[s][m]*S[s][m]+dt*K[2][s][m]);
      add_exact(Y,t+dt,1);
      RHS(K[3][0],K[3][1],Y[0],Y[1],Rf[0],Rf[1],0);
      for(int s=0;s<2;s++) for(int m=0;m<ND;m++){ double e=E[s][m];
         S[s][m]=e*e*S[s][m]+dt/6*(e*e*K[0][s][m]+2*e*(K[1][s][m]+K[2][s][m])+K[3][s][m]); R[s][m]=Rf[s][m]; }
   }
   if(my_rank==0){ fclose(fnorm); fclose(ftrack);
      if(done){ FILE *f=fopen("finished","w"); if(f){ fprintf(f,"t = %.4f\n",t); fclose(f); } }
      printf("%s at t = %.4f, %.2f hours, %.4f s per time unit\n",done?"finished":"stopped early (run again with restart = a to continue)",t,(MPI_Wtime()-wall0)/3600,it>it0?(MPI_Wtime()-wall1)/((it-it0)*dt):0.); }
   fftw_destroy_plan(planR2C); fftw_destroy_plan(planC2R); fftw_mpi_cleanup(); MPI_Finalize(); return 0;
}
