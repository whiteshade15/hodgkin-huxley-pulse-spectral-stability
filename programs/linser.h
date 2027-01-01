#include "prof.h"
#define NE 56
static void _arb_vec_scalar_mul_ui(arb_ptr r,arb_srcptr a,slong L,ulong m,slong p){for(slong i=0;i<L;i++)arb_mul_ui(r+i,a+i,m,p);}
static void _arb_vec_scalar_mul_si(arb_ptr r,arb_srcptr a,slong L,slong m,slong p){for(slong i=0;i<L;i++)arb_mul_si(r+i,a+i,m,p);}
static void wr(FILE*f,const arb_t x){arb_t t;arb_init(t);arb_set_round(t,x,256);arb_dump_file(f,t);fputc('\n',f);arb_clear(t);}
// series of the linearisation coefficients
static void linser(arb_ptr*o,jet*J,slong n,slong p){ arb_ptr*c=J->c; slong L=n+1; arb_ptr t=_arb_vec_init(L),u=_arb_vec_init(L),d[6];for(int i=0;i<6;i++)d[i]=_arb_vec_init(L);arb_t s,z;arb_init(s);arb_init(z);
  #define MULL(r,a,b) _arb_poly_mullow(r,a,L,b,L,L,p)
  for(slong k=0;k<L;k++){arb_mul_ui(o[0]+k,c[N4]+k,36,p);arb_addmul_ui(o[0]+k,c[M3H]+k,120,p);} cst(s,"0.3",p);arb_add(o[0],o[0],s,p);
  MULL(t,c[M2],c[H]);MULL(u,t,c[VNA]);_arb_vec_scalar_mul_ui(o[1],u,L,360,p);
  MULL(u,c[M3],c[VNA]);_arb_vec_scalar_mul_ui(o[2],u,L,120,p);
  MULL(t,c[N2],c[N]);MULL(u,t,c[VK]);_arb_vec_scalar_mul_ui(o[3],u,L,144,p);
  _arb_vec_set(o[4],c[SM],L);_arb_vec_set(o[5],c[SH],L);_arb_vec_set(o[6],c[SN],L);
  // am' = (1/10)(1 - am E)/D
  MULL(t,c[AM],c[EM]);_arb_vec_neg(t,t,L);arb_add_ui(t,t,1,p);for(slong k=0;k<L;k++){arb_div_ui(z,t+k,10,p); if(k)quo(d[0],c[DM],z,k,p);else arb_div(d[0],z,c[DM],p);}
  // an' = (1/100)(1 - 10 an E_n)/D_n , E_n=1-D_n
  _arb_vec_neg(u,c[DN],L);arb_add_ui(u,u,1,p);MULL(t,c[AN],u);_arb_vec_scalar_mul_si(t,t,L,-10,p);arb_add_ui(t,t,1,p);for(slong k=0;k<L;k++){arb_div_ui(z,t+k,100,p); if(k)quo(d[4],c[DN],z,k,p);else arb_div(d[4],z,c[DN],p);}
  arb_ptr r[6];for(int i=0;i<6;i++)r[i]=_arb_vec_init(L);
  _arb_vec_set(r[0],c[AM],L);_arb_vec_scalar_mul_ui(r[1],c[E18],L,4,p);cst(s,"0.07",p);_arb_vec_scalar_mul(r[2],c[E20],L,s,p);_arb_vec_set(r[3],c[BH],L);_arb_vec_set(r[4],c[AN],L);for(slong k=0;k<L;k++)arb_div_ui(r[5]+k,c[E80]+k,8,p);
  for(slong k=0;k<L;k++){arb_div_si(d[1]+k,r[1]+k,-18,p);arb_div_si(d[2]+k,r[2]+k,-20,p);arb_div_si(d[5]+k,r[5]+k,-80,p);}
  _arb_vec_neg(t,c[BH],L);arb_add_ui(t,t,1,p);MULL(u,t,c[BH]);for(slong k=0;k<L;k++)arb_div_ui(d[3]+k,u+k,10,p);
  for(int g=0;g<3;g++){_arb_vec_add(t,d[2*g],d[2*g+1],L,p);MULL(u,t,c[M+g]);_arb_vec_sub(u,d[2*g],u,L,p);_arb_vec_scalar_mul(o[7+g],u,L,PHI,p);}
  for(int i=0;i<6;i++){_arb_vec_clear(d[i],L);_arb_vec_clear(r[i],L);}_arb_vec_clear(t,L);_arb_vec_clear(u,L);arb_clear(s);arb_clear(z);}
