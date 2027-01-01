// Hodgkin-Huxley 1952 travelling wave, jets in ball arithmetic (FLINT/Arb)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <flint/arb.h>
#include <flint/arb_poly.h>
#include <flint/acb_poly.h>
#include <flint/acb.h>
#include <flint/arb_mat.h>
#include <flint/acb_mat.h>
#define NV 5
enum {V,Q,M,H,N,  E80,E20,EM,E18, AM,AN,BH, DM,DN,DH, SM,SH,SN, M2,M3,M3H,N2,N4,VK,VNA, CUR, NS};
static arb_t PHI; static slong PR;
static void phi_init(slong p){ arb_t t; arb_init(t); arb_init(PHI); arb_set_str(t,"1.22",p); arb_set_ui(PHI,3); arb_pow(PHI,PHI,t,p); arb_clear(t);}
static void cst(arb_t x,const char*s,slong p){ arb_set_str(x,s,p);}
typedef struct { arb_ptr c[NS]; slong len; } jet;
static void jet_init(jet*J,slong len){J->len=len;for(int i=0;i<NS;i++)J->c[i]=_arb_vec_init(len);}
#define DOT(r,a,b,k) arb_dot(r,NULL,0,(a),1,(b)+(k),-1,(k)+1,p)
// exponential: e' = f V' ; e_k = f/k sum_{j=1..k} j V_j e_{k-j}; jV = array of j V_j
static void expk(arb_ptr e,arb_srcptr jV,slong k,const char*f,slong p){
  arb_t t,g;arb_init(t);arb_init(g); arb_dot(t,NULL,0,jV+1,1,e+k-1,-1,k,p); cst(g,f,p); arb_div(t,t,g,p); arb_div_si(e+k,t,-k,p); arb_clear(t);arb_clear(g);}
// x/D quotient: a_k = (num - sum_{j=1..k} D_j a_{k-j})/D_0
static void quo(arb_ptr a,arb_srcptr D,const arb_t num,slong k,slong p){
  arb_t t;arb_init(t); arb_dot(t,num,1,D+1,1,a+k-1,-1,k,p); arb_div(a+k,t,D,p); arb_clear(t);}
static arb_ptr jV=NULL; static slong jVn=0;
// auxiliary series of order k from V,Q,M,H,N known to order k
static void aux(jet*J,slong k,slong p){
  arb_ptr*c=J->c; arb_t t,u,s; arb_init(t);arb_init(u);arb_init(s);
  if(jVn<J->len){ if(jV)_arb_vec_clear(jV,jVn); jVn=J->len; jV=_arb_vec_init(jVn);}
  arb_mul_ui(jV+k,c[V]+k,k,p);
  if(k==0){
    arb_div_si(t,c[V],-80,p); arb_exp(c[E80],t,p); arb_div_si(t,c[V],-20,p); arb_exp(c[E20],t,p);
    arb_div_si(t,c[V],-18,p); arb_exp(c[E18],t,p); arb_sub_ui(t,c[V],25,p); arb_div_si(t,t,-10,p); arb_exp(c[EM],t,p);
  } else { expk(c[E80],jV,k,"80",p); expk(c[E20],jV,k,"20",p); expk(c[E18],jV,k,"18",p); expk(c[EM],jV,k,"10",p); }
  // DM=1-EM, DN=1-e^{-1.5}EM, DH=1+e^{.5}EM
  arb_neg(c[DM]+k,c[EM]+k);
  cst(s,"-1.5",p); arb_exp(s,s,p); arb_mul(c[DN]+k,c[EM]+k,s,p); arb_neg(c[DN]+k,c[DN]+k);
  cst(s,"0.5",p); arb_exp(s,s,p); arb_mul(c[DH]+k,c[EM]+k,s,p);
  if(!k){arb_add_ui(c[DM],c[DM],1,p);arb_add_ui(c[DN],c[DN],1,p);arb_add_ui(c[DH],c[DH],1,p);}
  arb_set(t,c[V]+k); if(!k)arb_sub_ui(t,t,25,p); arb_div_ui(t,t,10,p);
  arb_set(u,c[V]+k); if(!k)arb_sub_ui(u,u,10,p); arb_div_ui(u,u,100,p);
  arb_set_ui(s,k==0);
  if(k){ quo(c[AM],c[DM],t,k,p); quo(c[AN],c[DN],u,k,p); quo(c[BH],c[DH],s,k,p);}
  else { arb_div(c[AM],t,c[DM],p); arb_div(c[AN],u,c[DN],p); arb_div(c[BH],s,c[DH],p);}
  arb_mul_ui(t,c[E18]+k,4,p); arb_add(t,t,c[AM]+k,p); arb_mul(c[SM]+k,t,PHI,p);
  cst(s,"0.07",p); arb_mul(t,c[E20]+k,s,p); arb_add(t,t,c[BH]+k,p); arb_mul(c[SH]+k,t,PHI,p);
  arb_div_ui(t,c[E80]+k,8,p); arb_add(t,t,c[AN]+k,p); arb_mul(c[SN]+k,t,PHI,p);
  DOT(c[M2]+k,c[M],c[M],k); DOT(c[M3]+k,c[M2],c[M],k); DOT(c[M3H]+k,c[M3],c[H],k);
  DOT(c[N2]+k,c[N],c[N],k); DOT(c[N4]+k,c[N2],c[N2],k);
  arb_set(c[VK]+k,c[V]+k); if(!k)arb_add_ui(c[VK],c[VK],12,p);
  arb_set(c[VNA]+k,c[V]+k); if(!k)arb_sub_ui(c[VNA],c[VNA],115,p);
  DOT(t,c[N4],c[VK],k); arb_mul_ui(t,t,36,p); DOT(u,c[M3H],c[VNA],k); arb_mul_ui(u,u,120,p); arb_add(t,t,u,p);
  arb_set(u,c[V]+k); if(!k){cst(s,"10.613",p);arb_sub(u,u,s,p);} cst(s,"0.3",p); arb_mul(u,u,s,p); arb_add(c[CUR]+k,t,u,p);
  arb_clear(t);arb_clear(u);arb_clear(s);}
// order-k coefficient of the vector field (aux(k) done)
static void field(arb_ptr f,jet*J,slong k,const arb_t K,slong p){
  arb_ptr*c=J->c; arb_t t;arb_init(t);
  arb_set(f+V,c[Q]+k); arb_add(f+Q,c[Q]+k,c[CUR]+k,p); arb_mul(f+Q,f+Q,K,p);
  DOT(t,c[SM],c[M],k); arb_mul(f+M,c[AM]+k,PHI,p); arb_sub(f+M,f+M,t,p);
  arb_t s;arb_init(s);cst(s,"0.07",p); arb_mul(f+H,c[E20]+k,s,p); arb_mul(f+H,f+H,PHI,p); DOT(t,c[SH],c[H],k); arb_sub(f+H,f+H,t,p);
  DOT(t,c[SN],c[N],k); arb_mul(f+N,c[AN]+k,PHI,p); arb_sub(f+N,f+N,t,p);
  arb_clear(t);arb_clear(s);}
// Taylor coefficients 0..n of the solution from x
static void taylor(jet*J,arb_srcptr x,slong n,const arb_t K,slong p){
  arb_ptr f=_arb_vec_init(5); for(int i=0;i<5;i++)arb_set(J->c[i],x+i);
  for(slong k=0;k<n;k++){ aux(J,k,p); field(f,J,k,K,p); for(int i=0;i<5;i++)arb_div_ui(J->c[i]+k+1,f+i,k+1,p);}
  aux(J,n,p); _arb_vec_clear(f,5);}
// complex versions, tolerant of the removable singularities
static void xfun(acb_t r,const acb_t u,slong p){ // u/(1-exp(-u))
  arb_t a;arb_init(a); acb_abs(a,u,p); acb_t t,s; acb_init(t);acb_init(s);
  arb_t one;arb_init(one);arb_set_ui(one,1);
  arb_t qq;arb_init(qq);arb_set_d(qq,0.25); if(p<=128?arb_lt(a,one):arb_lt(a,qq)){ // 1/sum (-u)^k/(k+1)!
    acb_one(t); acb_one(s); for(int k=1;k<30;k++){acb_mul(t,t,u,p);acb_div_si(t,t,-(k+1),p);acb_add(s,s,t,p);}
    mag_t e;mag_init(e);mag_set_d(e,1e-30);acb_add_error_mag(s,e);mag_clear(e); acb_inv(r,s,p);}
  else {acb_neg(t,u);acb_exp(t,t,p);acb_sub_ui(t,t,1,p);acb_neg(t,t);acb_div(r,u,t,p);}
  arb_clear(a);arb_clear(one);acb_clear(t);acb_clear(s);}
// rates and derivatives w.r.t. V : am bm ah bh an bn
static void rates(acb_ptr r,const acb_t v,slong p){
  acb_t t;acb_init(t); arb_t s;arb_init(s);
  acb_sub_ui(t,v,25,p);acb_div_ui(t,t,10,p);xfun(r,t,p);
  acb_div_si(t,v,-18,p);acb_exp(t,t,p);acb_mul_ui(r+1,t,4,p);
  acb_div_si(t,v,-20,p);acb_exp(t,t,p);cst(s,"0.07",p);acb_mul_arb(r+2,t,s,p);
  acb_sub_ui(t,v,30,p);acb_div_si(t,t,-10,p);acb_exp(t,t,p);acb_add_ui(t,t,1,p);acb_inv(r+3,t,p);
  acb_sub_ui(t,v,10,p);acb_div_ui(t,t,10,p);xfun(r+4,t,p);acb_div_ui(r+4,r+4,10,p);
  acb_div_si(t,v,-80,p);acb_exp(t,t,p);acb_div_ui(r+5,t,8,p);
  acb_clear(t);arb_clear(s);}
static void fieldc(acb_ptr f,acb_srcptr y,const arb_t K,slong p){
  acb_ptr r=_acb_vec_init(6);acb_t t,u,c;acb_init(t);acb_init(u);acb_init(c);arb_t s;arb_init(s); rates(r,y+V,p);
  acb_pow_ui(t,y+N,4,p);acb_add_ui(u,y+V,12,p);acb_mul(t,t,u,p);acb_mul_ui(c,t,36,p);
  acb_pow_ui(t,y+M,3,p);acb_mul(t,t,y+H,p);acb_sub_ui(u,y+V,115,p);acb_mul(t,t,u,p);acb_mul_ui(t,t,120,p);acb_add(c,c,t,p);
  cst(s,"10.613",p);acb_sub_arb(u,y+V,s,p);cst(s,"0.3",p);acb_mul_arb(u,u,s,p);acb_add(c,c,u,p);
  acb_set(f+V,y+Q);acb_add(t,y+Q,c,p);acb_mul_arb(f+Q,t,K,p);
  for(int g=0;g<3;g++){ acb_add(t,r+2*g,r+2*g+1,p);acb_mul(t,t,y+M+g,p);acb_sub(t,r+2*g,t,p);acb_mul_arb(f+M+g,t,PHI,p);}
  _acb_vec_clear(r,6);acb_clear(t);acb_clear(u);acb_clear(c);arb_clear(s);}
// linearisation coefficients at a state (complex enclosure): out[0]=F_V, [1..3]=F_m,F_h,F_n, [4..6]=S, [7..9]=G
static void lin(acb_ptr o,acb_srcptr y,slong p){
  acb_ptr r=_acb_vec_init(6),d=_acb_vec_init(6);acb_t t,u,w;acb_init(t);acb_init(u);acb_init(w);arb_t s;arb_init(s);
  rates(r,y+V,p);
  // derivatives: x'(u) = x(1 + (1 - x)/u) is singular at 0: use x' = x*(1-g2*x), from x=1/g: x'=-g'/g^2, g'=sum
  for(int q=0;q<2;q++){ acb_sub_ui(u,y+V,q?10:25,p);acb_div_ui(u,u,10,p);arb_t a,one;arb_init(a);arb_init(one);arb_one(one);acb_abs(a,u,p);
    arb_t qq;arb_init(qq);arb_set_d(qq,0.25); if(p<=128?arb_lt(a,one):arb_lt(a,qq)){ // g=sum (-u)^k/(k+1)!, g'= -sum_{k>=0} (k+1)(-u)^k/(k+2)!
      acb_one(t);acb_zero(w); for(int k=0;k<30;k++){ acb_set(d+5,t);acb_mul_ui(d+5,d+5,k+1,p); arb_fac_ui(s,k+2,p);acb_div_arb(d+5,d+5,s,p);acb_add(w,w,d+5,p);acb_mul(t,t,u,p);acb_neg(t,t);}
      mag_t e;mag_init(e);mag_set_d(e,1e-29);acb_add_error_mag(w,e);mag_clear(e);
      xfun(t,u,p);acb_mul(w,w,t,p);acb_mul(w,w,t,p);}
    else { acb_neg(t,u);acb_exp(t,t,p); // E ; x' = (1 - x E)/(1-E)
      xfun(w,u,p);acb_mul(w,w,t,p);acb_sub_ui(w,w,1,p);acb_sub_ui(t,t,1,p);acb_div(w,w,t,p);}
    acb_div_ui(w,w,q?100:10,p);acb_set(d+(q?4:0),w);arb_clear(a);arb_clear(one);}
  acb_div_si(d+1,r+1,-18,p);acb_div_si(d+2,r+2,-20,p);acb_div_si(d+5,r+5,-80,p);
  acb_sub_ui(t,r+3,1,p);acb_mul(t,t,r+3,p);acb_div_si(d+3,t,-10,p);
  acb_pow_ui(t,y+N,4,p);acb_mul_ui(t,t,36,p);acb_pow_ui(u,y+M,3,p);acb_mul(u,u,y+H,p);acb_mul_ui(u,u,120,p);acb_add(t,t,u,p);cst(s,"0.3",p);acb_add_arb(o,t,s,p);
  acb_sub_ui(w,y+V,115,p);
  acb_mul(t,y+M,y+M,p);acb_mul(u,t,y+H,p);acb_mul(u,u,w,p);acb_mul_ui(o+1,u,360,p);
  acb_mul(t,t,y+M,p);acb_mul(t,t,w,p);acb_mul_ui(o+2,t,120,p);
  acb_add_ui(w,y+V,12,p);acb_pow_ui(t,y+N,3,p);acb_mul(t,t,w,p);acb_mul_ui(o+3,t,144,p);
  for(int g=0;g<3;g++){acb_add(t,r+2*g,r+2*g+1,p);acb_mul_arb(o+4+g,t,PHI,p);
    acb_add(t,d+2*g,d+2*g+1,p);acb_mul(t,t,y+M+g,p);acb_sub(t,d+2*g,t,p);acb_mul_arb(o+7+g,t,PHI,p);}
  _acb_vec_clear(r,6);_acb_vec_clear(d,6);acb_clear(t);acb_clear(u);acb_clear(w);arb_clear(s);}
// real Jacobian of the 5-dim wave field at lambda=0 from lin()
static void jacob(arb_mat_t A,acb_srcptr o,const arb_t K,slong p){
  arb_mat_zero(A);arb_one(arb_mat_entry(A,0,1));arb_set(arb_mat_entry(A,1,1),K);
  for(int j=0;j<4;j++)arb_mul(arb_mat_entry(A,1,j?j+1:0),acb_realref(o+j),K,p);
  for(int g=0;g<3;g++){arb_set(arb_mat_entry(A,2+g,0),acb_realref(o+7+g));arb_neg(arb_mat_entry(A,2+g,2+g),acb_realref(o+4+g));}}
// rest state: V0 by the secant method on I(V,m_inf,h_inf,n_inf)=0, then a rigorous sign check
static void restI(arb_t r,arb_ptr x,const arb_t v,slong p){ acb_ptr R=_acb_vec_init(6),y=_acb_vec_init(5),f=_acb_vec_init(5);acb_t a;acb_init(a);acb_set_arb(a,v);rates(R,a,p);
  acb_set_arb(y,v);acb_zero(y+1);for(int g=0;g<3;g++){acb_add(a,R+2*g,R+2*g+1,p);acb_div(y+2+g,R+2*g,a,p);}
  arb_t one;arb_init(one);arb_one(one);fieldc(f,y,one,p);arb_set(r,acb_realref(f+Q));for(int i=0;i<5;i++)arb_set(x+i,acb_realref(y+i));
  _acb_vec_clear(R,6);_acb_vec_clear(y,5);_acb_vec_clear(f,5);acb_clear(a);arb_clear(one);}
static void rest(arb_ptr x,slong p){ // secant to convergence then sign check at v +- 2^-(p-60)
  arb_t a,b,fa,fb,t,u;arb_init(a);arb_init(b);arb_init(fa);arb_init(fb);arb_init(t);arb_init(u);
  arb_set_d(a,0.0036);arb_set_d(b,0.0037);restI(fa,x,a,p);
  for(int i=0;i<60;i++){restI(fb,x,b,p);arb_sub(t,fb,fa,p);arb_get_mid_arb(t,t);if(arb_is_zero(t))break;arb_sub(u,b,a,p);arb_mul(u,u,fb,p);arb_div(u,u,t,p);arb_get_mid_arb(u,u);
    arb_set(a,b);arb_set(fa,fb);arb_sub(b,b,u,p);arb_get_mid_arb(b,b);if(arf_cmpabs_2exp_si(arb_midref(u),-(p-40))<0)break;}
  arb_one(t);arb_mul_2exp_si(t,t,-(p-60));arb_sub(a,b,t,p);restI(fa,x,a,p);arb_add(a,b,t,p);restI(fb,x,a,p);
  if(!(arb_is_negative(fa)&&arb_is_positive(fb))){printf("FAIL rest\n");exit(1);}
  mag_t e;mag_init(e);mag_set_ui_2exp_si(e,1,-(p-60));arb_add_error_mag(b,e);restI(t,x,b,p);}
