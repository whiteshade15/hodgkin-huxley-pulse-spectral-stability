// Exclusion of |lambda|>=R, Re lambda>=-1/10 : pointwise quadratic-form inequality along the whole wave.
// usage: big dump tail R
#include "linser.h"
static void rd(FILE*f,arb_t x){if(arb_load_file(x,f)){printf("FAIL read\n");exit(1);}}
static arb_t K,nr,nm,f0,om[3];
static int badq=0; // set by any margin that is not a positive number (NaN included)
static double margin(arb_srcptr o){ slong p=80;arb_t l,t,u;arb_init(l);arb_init(t);arb_init(u); // nr/2 - 2K|F_V-f0|/nm - sum (K|F|/nm+w|G|)^2/(2(S-1/10+K/2)w)
  arb_mul_2exp_si(l,nr,-1);arb_sub(t,o,f0,p);arb_abs(t,t);arb_mul(t,t,K,p);arb_mul_2exp_si(t,t,1);arb_div(t,t,nm,p);arb_sub(l,l,t,p);
  for(int g=0;g<3;g++){arb_abs(t,o+1+g);arb_mul(t,t,K,p);arb_div(t,t,nm,p);arb_abs(u,o+7+g);arb_addmul(t,u,om[g],p);arb_mul(t,t,t,p);
    arb_t d;arb_init(d);arb_set_str(d,"0.1",p);arb_mul_2exp_si(u,o+4+g,1);arb_sub(u,u,d,p);arb_sub(u,u,d,p);arb_add(u,u,K,p);if(!arb_is_positive(u)){badq=1;return -INFINITY;}arb_mul(u,u,om[g],p);arb_div(t,t,u,p);arb_sub(l,l,t,p);arb_clear(d);}
  arf_t a;arf_init(a);arb_get_lbound_arf(a,l,53);double r=arf_get_d(a,ARF_RND_FLOOR);arb_clear(l);arb_clear(t);arb_clear(u);if(!(r>0))badq=1;return r;}
int main(int c,char**v){slong p=128;double R=atof(v[3]);phi_init(300);arb_init(K);arb_init(nr);arb_init(nm);arb_init(f0);FILE*f=fopen(v[1],"r");arb_ptr E0=_arb_vec_init(5),o=_arb_vec_init(10),o0=_arb_vec_init(10);rd(f,K);for(int i=0;i<5;i++)rd(f,E0+i);for(int i=0;i<5;i++)rd(f,o);
  arb_set_d(f0,15);double W[3]={1500,18000,15500};for(int g=0;g<3;g++){arb_init(om[g]);arb_set_d(om[g],W[g]);}
  arb_t a,b,e,m;arb_init(a);arb_init(b);arb_init(e);arb_init(m);arb_set_str(e,"0.1",p); // nu^2 = K^2+4K(lambda+f0)
  arb_mul_2exp_si(b,K,-2);arb_add(b,b,f0,p);arb_mul(m,b,b,p);arb_mul(a,b,e,p);arb_mul_2exp_si(a,a,1);arb_sub(m,m,a,p);arb_set_d(a,R);arb_addmul(m,a,a,p);arb_sqrt(m,m,p);arb_mul(m,m,K,p);arb_mul_2exp_si(m,m,2); // |nu^2|
  arb_sub(a,b,e,p);arb_mul(a,a,K,p);arb_mul_2exp_si(a,a,2);arb_add(a,a,m,p);arb_mul_2exp_si(a,a,-1);arb_sqrt(nr,a,p);arb_sqrt(nm,m,p);
  acb_ptr y=_acb_vec_init(5),oc=_acb_vec_init(10);for(int i=0;i<5;i++)acb_set_arb(y+i,E0+i);lin(oc,y,300);for(int i=0;i<10;i++)arb_set(o0+i,acb_realref(oc+i));
  double mn=margin(o0);printf("rest margin %.6g\n",mn);
  FILE*g=fopen(v[2],"r");double x1,x2;if(fscanf(g,"%la %la",&x1,&x2)!=2)return 1;double rT[10],rL[10];for(int i=0;i<10;i++)if(fscanf(g,"%la %la",rT+i,rL+i)!=2)return 1;fclose(g);
  for(int q=0;q<2;q++){for(int i=0;i<10;i++){arb_set(o+i,o0+i);mag_t z;mag_init(z);mag_set_d(z,q?rL[i]:rT[i]);arb_add_error_mag(o+i,z);}double z=margin(o);printf("%s tail margin %.6g\n",q?"left":"right",z);mn=fmin(mn,z);}
  char bb[64];double t=0,tw=0;int n=0;arb_ptr A=_arb_vec_init(NE+1);static arb_ptr S[10];for(int i=0;i<10;i++)S[i]=_arb_vec_init(NE+1);
  for(;;){if(fscanf(f,"%63s",bb)!=1){printf("FAIL eof\n");return 1;}if(!strcmp(bb,"end"))break;double h=strtod(bb,0),Rr,er[10],su;int ne;if(fscanf(f,"%la %d",&Rr,&ne)!=2)return 1;for(int i=0;i<10;i++){if(fscanf(f,"%la %la",&su,er+i)!=2)return 1;for(int j=0;j<=ne;j++)rd(f,S[i]+j);}
    int sub=6;for(int k=0;k<sub;k++){arb_set_d(a,h);arb_mul_ui(a,a,2*k+1,p);arb_div_ui(a,a,2*sub,p);arb_set_d(b,h/(2*sub)*(1+1e-10));mag_t z;mag_init(z);arb_get_mag(z,b);arb_add_error_mag(a,z);
      for(int i=0;i<10;i++){_arb_poly_evaluate(o+i,S[i],ne+1,a,p);mag_set_d(z,er[i]);arb_add_error_mag(o+i,z);}double q=margin(o);if(q<mn){mn=q;tw=t;}}
    t+=h;n++;}
  printf("steps %d, minimum margin %.6g near s=%.4f : %s\n",n,mn,tw,(mn>0&&!badq)?"OK all |lambda|>=R excluded":"FAIL");return !(mn>0&&!badq&&n>0);}
