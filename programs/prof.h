#include "hh.h"
static double ad(const arb_t a){return arf_get_d(arb_midref(a),ARF_RND_NEAR);}
static const double WT[5]={1,11,.02,.05,.05};
// weighted sup norm of a matrix
static void wnorm(arb_t r,const arb_mat_t A,slong p){ arb_t s,t;arb_init(s);arb_init(t);arb_zero(r);
  for(int i=0;i<5;i++){arb_zero(s);for(int j=0;j<5;j++){arb_abs(t,arb_mat_entry(A,i,j));arb_set_d(r+0,0);arb_t w;arb_init(w);arb_set_d(w,WT[j]);arb_mul(t,t,w,p);arb_set_d(w,WT[i]);arb_div(t,t,w,p);arb_add(s,s,t,p);arb_clear(w);}
    static arb_t best;static int ini=0;if(!ini){arb_init(best);ini=1;} if(i==0)arb_zero(best); arb_max(best,best,s,p); arb_set(r,best);}
  arb_clear(s);arb_clear(t);}
static void chi(arb_t r,const arb_t mu,acb_srcptr o,const arb_t K,slong p){ arb_t t,s;arb_init(t);arb_init(s);
  arb_set(s,acb_realref(o)); for(int g=0;g<3;g++){arb_add(t,mu,acb_realref(o+4+g),p);arb_div(t,acb_realref(o+7+g),t,p);arb_addmul(s,t,acb_realref(o+1+g),p);}
  arb_sub(t,mu,K,p);arb_mul(t,t,mu,p);arb_submul(t,s,K,p);arb_set(r,t);arb_clear(t);arb_clear(s);}
static void unstable(arb_t mu,acb_srcptr o,const arb_t K,slong p){ arb_t a,b,fa,fb,t,u;arb_init(a);arb_init(b);arb_init(fa);arb_init(fb);arb_init(t);arb_init(u);
  arb_set_d(a,10.8);arb_set_d(b,10.9);arb_t Km;arb_init(Km);arb_get_mid_arb(Km,K);chi(fa,a,o,Km,p);
  for(int i=0;i<60;i++){chi(fb,b,o,Km,p);arb_sub(t,fb,fa,p);arb_get_mid_arb(t,t);if(arb_is_zero(t))break;arb_sub(u,b,a,p);arb_mul(u,u,fb,p);arb_div(u,u,t,p);arb_get_mid_arb(u,u);
   arb_set(a,b);arb_set(fa,fb);arb_sub(b,b,u,p);arb_get_mid_arb(b,b);if(arf_cmpabs_2exp_si(arb_midref(u),-(p-60))<0)break;}
  mag_t e;mag_init(e);mag_set(e,arb_radref(K));mag_mul_ui(e,e,4);mag_t e2;mag_init(e2);mag_set_ui_2exp_si(e2,1,-(p-80));mag_add(e,e,e2);
  arb_t d;arb_init(d);arf_set_mag(arb_midref(d),e);arb_sub(a,b,d,p);chi(fa,a,o,K,p);arb_add(a,b,d,p);chi(fb,a,o,K,p);
  if(!(arb_is_negative(fa)&&arb_is_positive(fb))){printf("FAIL mu\n");exit(1);}
  arb_add_error_mag(b,e);arb_set(mu,b);}
static arb_struct MANB[5];static int MANI=0;
// point of the local unstable manifold, amplitude sigma0=2^-s0exp (V - V0 ~ sigma0). n = order
static void manifold(arb_ptr x,arb_t mu,arb_srcptr E0,acb_srcptr o,const arb_t K,int s0exp,int n,int rig,slong p){
  jet J;jet_init(&J,n+1);arb_ptr f=_arb_vec_init(5);unstable(mu,o,K,p);
  for(int i=0;i<5;i++)arb_set(J.c[i],E0+i);aux(&J,0,p);
  arb_one(J.c[V]+1);arb_set(J.c[Q]+1,mu);for(int g=0;g<3;g++){arb_add(f,mu,acb_realref(o+4+g),p);arb_div(J.c[M+g]+1,acb_realref(o+7+g),f,p);}
  aux(&J,1,p); arb_mat_t A,B,b,X;arb_mat_init(A,5,5);arb_mat_init(B,5,5);arb_mat_init(b,5,1);arb_mat_init(X,5,1);jacob(A,o,K,p);
  for(int k=2;k<=n;k++){ for(int i=0;i<5;i++)arb_zero(J.c[i]+k);aux(&J,k,p);field(f,&J,k,K,p);
    arb_mat_neg(B,A);for(int i=0;i<5;i++){arb_addmul_ui(arb_mat_entry(B,i,i),mu,k,p);arb_set(arb_mat_entry(b,i,0),f+i);}
    if(!arb_mat_solve(X,B,b,p)){printf("FAIL man solve\n");exit(1);} for(int i=0;i<5;i++)arb_set(J.c[i]+k,arb_mat_entry(X,i,0));aux(&J,k,p);}
  arb_t s;arb_init(s);arb_one(s);arb_mul_2exp_si(s,s,-s0exp);for(int i=0;i<5;i++)_arb_poly_evaluate(x+i,J.c[i],n+1,s,p);
  if(rig){ // rho=2^-8 ; g=F(y_n)-mu sigma y_n'
    slong lp=128;arb_t rho,t,u,g,L;arb_init(rho);arb_init(t);arb_init(u);arb_init(g);arb_init(L);arb_one(rho);arb_mul_2exp_si(rho,rho,-8);
    acb_ptr y=_acb_vec_init(5),F=_acb_vec_init(5),oo=_acb_vec_init(10);arb_ptr dd=_arb_vec_init(5);
    for(int i=0;i<5;i++){arb_zero(t);arb_zero(dd+i);for(int k=n;k>=1;k--){arb_abs(u,J.c[i]+k);arb_add(t,t,u,lp);arb_mul(t,t,rho,lp);}
      // derivative bound sum k|c_k| rho^k
      arb_t pw;arb_init(pw);arb_set(pw,rho);for(int k=1;k<=n;k++){arb_abs(u,J.c[i]+k);arb_mul(u,u,pw,lp);arb_addmul_ui(dd+i,u,k,lp);arb_mul(pw,pw,rho,lp);}
      if(!MANI)arb_init(MANB+i);arb_set(MANB+i,t);if(i==4)MANI=1;
      acb_set_arb(y+i,E0+i);mag_t m;mag_init(m);arb_get_mag(m,t);acb_add_error_mag(y+i,m);}
    fieldc(F,y,K,lp);arb_zero(g);for(int i=0;i<5;i++){acb_abs(t,F+i,lp);arb_mul(u,dd+i,mu,lp);arb_add(t,t,u,lp);arb_set_d(u,WT[i]);arb_div(t,t,u,lp);arb_max(g,g,t,lp);}
    lin(oo,y,lp);jacob(A,oo,K,lp);wnorm(L,A,lp); // Lipschitz constant on the (larger) ball
    arb_mul_ui(t,mu,n+1,lp);arb_sub(t,t,L,lp);if(!arb_is_positive(t)){printf("FAIL man contraction\n");exit(1);}
    arb_div(g,g,t,lp);arb_div(u,s,rho,lp);arb_pow_ui(u,u,n+1,lp);arb_mul(g,g,u,lp); // |z|_w <= g, must keep y_n+z in the ball: g<<rho
    arb_mul_2exp_si(t,g,20);if(!arb_lt(t,rho)){printf("FAIL man ball\n");exit(1);}
    for(int i=0;i<5;i++){mag_t m;mag_init(m);arb_set_d(u,WT[i]);arb_mul(u,u,g,lp);arb_get_mag(m,u);arb_add_error_mag(x+i,m);}
    printf("manifold: L=");arb_printn(L,6,0);printf(" err=");arb_printn(g,4,0);printf("\n");}
}
// one step. R: proposed radius (in/out). returns h (exact double)
static double Rprop=0.01; static jet *JJ=NULL;
typedef struct {double h; slong n; acb_struct y[5];} stepinfo;
static int cstep(arb_srcptr x,const arb_t K,double*R,double*r,acb_ptr y){ // find R,r : R*sup|F|<=r on polydisc
  slong lp=64;acb_ptr f=_acb_vec_init(5);arb_t t,z;arb_init(t);arb_init(z);arb_ptr xx=_arb_vec_init(5);
  for(int i=0;i<5;i++)arb_set_round(xx+i,x+i,lp);
  for(int i=0;i<5;i++)acb_set_arb(y+i,xx+i); fieldc(f,y,K,lp);double f0[5];
  for(int i=0;i<5;i++){acb_get_mag(arb_radref(z),f+i);f0[i]=mag_get_d(arb_radref(z));}
  for(int tr=0;tr<80;tr++){ for(int i=0;i<5;i++)r[i]=*R*f0[i]*1.3+1e-300; int ok=0;
    for(int it=0;it<8&&!ok;it++){ for(int i=0;i<5;i++){acb_set_arb(y+i,xx+i);mag_t m;mag_init(m);mag_set_d(m,r[i]);acb_add_error_mag(y+i,m);}
      fieldc(f,y,K,lp);ok=1;double big=0;for(int i=0;i<5;i++){mag_t m;mag_init(m);acb_get_mag(m,f+i);double v=mag_get_d(m)*(*R)*(1+1e-12);if(!(v<=r[i])){ok=0;r[i]=v*1.15;} if(!isfinite(v))big=1;} if(big)break;}
    if(ok){_acb_vec_clear(f,5);_arb_vec_clear(xx,5);arb_clear(t);arb_clear(z);return 1;} *R*=0.85;}
  printf("FAIL cstep R=%g\n",*R);for(int i=0;i<5;i++){printf(" %g:%g",ad(x+i),r[i]);}printf("\n");exit(1);}
static double step(arb_ptr x,const arb_t K,double tleft,int rig,slong p,double*Rout,double*r,acb_ptr y,slong*nout){
  double R=Rprop*1.15;cstep(x,K,&R,r,y);Rprop=R; double h=R/4;
  double v=ad(x+V),q=ad(x+Q);
  // removable singularities V=10,25: the quotient recursion loses (h|q|/d)^n ; cross them with one very short step
  for(int j=0;j<2;j++){ double vs=j?25:10,d=fabs(v-vs),ts=d/fmax(fabs(q),1e-300); int toward=(vs-v)*q>0;
    if(ts>1.4*h)continue;
    if(!toward)h=fmin(h,0.95*ts); else if(ts>R*ldexp(1,-9))h=fmin(h,0.95*ts); else h=fmin(h,1.3*ts); }
  h=ldexp(floor(ldexp(h,50)),-50); int last=0; if(h>=tleft){h=tleft;last=1;}
  // order
  double lr=log2(R/h); double need; if(!rig)need=p; else {double w=-1e9;for(int i=0;i<5;i++){ double e= mag_is_zero(arb_radref(x+i))?-(double)p:mag_get_d_log2_approx(arb_radref(x+i));w=fmax(w,log2(r[i])-e);}need=w+12;}
  slong n=(slong)(need/lr)+2; if(n<40)n=40; if(n>2000)n=2000;
  if(!JJ||JJ->len<n+1){JJ=malloc(sizeof(jet));jet_init(JJ,n+200);}
  taylor(JJ,x,n,K,p); arb_t H;arb_init(H);arb_set_d(H,h);
  for(int i=0;i<5;i++){_arb_poly_evaluate(x+i,JJ->c[i],n+1,H,p); if(rig){ arb_t e,s;arb_init(e);arb_init(s);arb_set_d(s,R);arb_div(s,H,s,64);arb_pow_ui(e,s,n+1,64);arb_sub_ui(s,s,1,64);arb_neg(s,s);arb_div(e,e,s,64);arb_set_d(s,r[i]);arb_mul(e,e,s,64);mag_t m;mag_init(m);arb_get_mag(m,e);arb_add_error_mag(x+i,m);arb_clear(e);arb_clear(s);} else mag_zero(arb_radref(x+i));}
  *Rout=R;*nout=n;arb_clear(H);return last?tleft:h;}
