// Rigorous Evans function of the linearised wave along segments of the lambda-plane.
// usage: evans dump tail Lam nseg  x0 y0 x1 y1 ndisc nsub [x0 y0 x1 y1 ndisc nsub ...]
#include "linser.h"
#include <omp.h>
#define DEG NE
#define ML 14
#define MT 48
static slong lp=224;
typedef struct{double h,R,sup[10],er[10];arb_ptr a[10];} st;
typedef struct{arb_ptr c;double err;} leaf;            // c[(i*5+j)*(DEG+1)+d] , weighted basis
typedef struct{acb_ptr c[25];int len;double err,nrm;} tm; // polynomials in t, |t|<=1, operator-norm error
static double up(const arb_t a){mag_t m;mag_init(m);arb_get_mag(m,a);double d=mag_get_d(m);mag_clear(m);return d*(1+1e-14);}
static double upc(const acb_t a){mag_t m;mag_init(m);acb_get_mag(m,a);double d=mag_get_d(m);mag_clear(m);return d*(1+1e-14);}
#define U(x) ((x)*(1+1e-12))
static void rd(FILE*f,arb_t x){if(arb_load_file(x,f)){printf("FAIL read\n");exit(1);}}
static double wnormd(const double*o,double Kd,double Lam){ // weighted norm of the matrix with entries bounded by o and lambda
  double q=(o[0]+Lam)*WT[0];for(int g=0;g<3;g++)q+=o[1+g]*WT[2+g];q=Kd*(1+q/WT[1]);double m=fmax(q,WT[1]/WT[0]);for(int g=0;g<3;g++)m=fmax(m,o[4+g]+Lam+o[7+g]*WT[0]/WT[2+g]);return U(m);}
static void mkleaf(leaf*L,st*s,const arb_t K,double Lam){ slong N=DEG+1;L->c=_arb_vec_init(25*N);arb_t t,H,w;arb_init(t);arb_init(H);arb_init(w);arb_set_d(H,s->h);
  arb_ptr y=_arb_vec_init(5*N*(N+1)); // y[i][d][m]
  #define YY(i,d,m) (y+((i)*N+(d))*(N+1)+(m))
  for(int cc=0;cc<5;cc++){_arb_vec_zero(y,5*N*(N+1));arb_set_d(YY(cc,0,0),WT[cc]);
    for(slong m=0;m<DEG;m++)for(slong d=0;d<=m+1;d++){ slong e=m<d?0:m-d+1; // y[.][d][k] is zero for k<d
      for(int i=0;i<5;i++)arb_zero(YY(i,d,m+1));
      if(e){arb_set(YY(V,d,m+1),YY(Q,d,m));arb_dot(t,NULL,0,s->a[0],1,YY(V,d,m),-1,e,lp);for(int g=0;g<3;g++)arb_dot(t,t,0,s->a[1+g],1,YY(M+g,d,m),-1,e,lp);arb_add(t,t,YY(Q,d,m),lp);arb_set(YY(Q,d,m+1),t);
        for(int g=0;g<3;g++){arb_dot(t,NULL,0,s->a[7+g],1,YY(V,d,m),-1,e,lp);arb_dot(t,t,1,s->a[4+g],1,YY(M+g,d,m),-1,e,lp);arb_set(YY(M+g,d,m+1),t);}}
      if(d){arb_add(YY(Q,d,m+1),YY(Q,d,m+1),YY(V,d-1,m),lp);for(int g=0;g<3;g++)arb_sub(YY(M+g,d,m+1),YY(M+g,d,m+1),YY(M+g,d-1,m),lp);}
      arb_mul(YY(Q,d,m+1),YY(Q,d,m+1),K,lp);for(int i=0;i<5;i++)arb_div_ui(YY(i,d,m+1),YY(i,d,m+1),m+1,lp);}
    for(int i=0;i<5;i++)for(slong d=0;d<N;d++){arb_ptr en=L->c+(i*5+cc)*N+d;_arb_poly_evaluate(en,YY(i,d,0),N,H,lp);arb_set_d(w,WT[i]);arb_div(en,en,w,lp);}}
  double Kd=up(K),a=wnormd(s->sup,Kd,Lam),best=INFINITY;for(double fr=1;fr>0.3;fr-=0.05){double R=s->R*fr,x=U(s->h/R);if(x>=0.95)continue;double b=U(U(exp(U(a*R)))*U(pow(x,DEG+1))/(1-x));best=fmin(best,b*(1+1e-10));}
  double ea=wnormd(s->er,Kd,0)-0; // over-estimate: contains K and WT ratios, so remove the exact entries
  {double q=s->er[0];for(int g=0;g<3;g++)q+=s->er[1+g]*WT[2+g];q=Kd*q/WT[1];double m=q;for(int g=0;g<3;g++)m=fmax(m,s->er[4+g]+s->er[7+g]/WT[2+g]);ea=U(m);}
  L->err=U(best+U(s->h*ea*exp(U((a+ea)*s->h)))); _arb_vec_clear(y,5*N*(N+1));arb_clear(t);arb_clear(H);arb_clear(w);}
static void tm_init(tm*a,int len){a->len=len;for(int i=0;i<25;i++)a->c[i]=_acb_vec_init(len);a->err=0;}
static void tm_clear(tm*a){for(int i=0;i<25;i++)_acb_vec_clear(a->c[i],a->len);}
static void tm_norm(tm*a){double n=0;for(int i=0;i<5;i++){double s=0;for(int j=0;j<5;j++)for(int k=0;k<a->len;k++)s+=upc(a->c[5*i+j]+k);n=fmax(n,s);}a->nrm=U(n);
  while(a->len>1){double m=0;for(int i=0;i<5;i++){double s=0;for(int j=0;j<5;j++)s+=upc(a->c[5*i+j]+a->len-1);m=fmax(m,s);}if(m>1e-45*a->nrm)break;a->err=U(a->err+m);for(int i=0;i<25;i++)acb_clear(a->c[i]+a->len-1);a->len--;}
  // absorb radii into err is unnecessary (kept in balls)
}
static void tm_mul(tm*r,tm*a,tm*b){ int full=a->len+b->len-1,len=full<MT?full:MT;tm_init(r,len);acb_ptr t=_acb_vec_init(len);double cut=0;
  if(full>len){ // sum over i+j>=len of |a_i||b_j| (norms of coefficient matrices)
    double*na=calloc(a->len,8),*nb=calloc(b->len+1,8);for(int k=0;k<a->len;k++)for(int i=0;i<5;i++){double s=0;for(int j=0;j<5;j++)s+=upc(a->c[5*i+j]+k);na[k]=fmax(na[k],s);}for(int k=0;k<b->len;k++)for(int i=0;i<5;i++){double s=0;for(int j=0;j<5;j++)s+=upc(b->c[5*i+j]+k);nb[k]=fmax(nb[k],s);}
    for(int k=b->len-1;k>=0;k--)nb[k]+=nb[k+1];for(int k=0;k<a->len;k++){int q=len-k;if(q<0)q=0;if(q<b->len)cut+=na[k]*nb[q];}cut=U(cut);free(na);free(nb);}
  for(int i=0;i<5;i++)for(int j=0;j<5;j++)for(int k=0;k<5;k++){acb_ptr x=a->c[5*i+k],y=b->c[5*k+j];if(a->len>=b->len)_acb_poly_mullow(t,x,a->len<len?a->len:len,y,b->len<len?b->len:len,len,lp);else _acb_poly_mullow(t,y,b->len<len?b->len:len,x,a->len<len?a->len:len,len,lp);_acb_vec_add(r->c[5*i+j],r->c[5*i+j],t,len,lp);}
  _acb_vec_clear(t,len);r->err=U(U(a->nrm*b->err)+U(a->err*b->nrm)+U(a->err*b->err)+cut);tm_norm(r);}
static void tree(tm*r,leaf*L,int lo,int hi,acb_ptr*TT,arb_ptr ab,double*dropv){ // product L[hi-1]...L[lo]
  if(hi-lo==1){tm_init(r,ML);slong N=DEG+1;r->err=L[lo].err;double dr=0;arb_t q,z;arb_init(q);arb_init(z);
    for(int i=0;i<5;i++){double s=0;for(int j=0;j<5;j++){arb_ptr c=L[lo].c+(i*5+j)*N;for(int k=0;k<ML;k++){arb_dot(acb_realref(r->c[5*i+j]+k),NULL,0,(arb_ptr)TT[k]+2*k,4/2,c+k,1,N-k,lp);arb_dot(acb_imagref(r->c[5*i+j]+k),NULL,0,(arb_ptr)TT[k]+2*k+1,2,c+k,1,N-k,lp);}
        for(slong d=ML;d<N;d++)s+=up(c+d)*dropv[d];}dr=fmax(dr,s);}r->err=U(r->err+dr);tm_norm(r);arb_clear(q);arb_clear(z);return;}
  int mid=(lo+hi)/2;tm a,b;tree(&a,L,lo,mid,TT,ab,dropv);tree(&b,L,mid,hi,TT,ab,dropv);tm_mul(r,&b,&a);tm_clear(&a);tm_clear(&b);}
// constants at rest
static arb_t K;static arb_ptr o0;static double T,kap,mu0,rT[10],rL[10];
static void chic(acb_t r,acb_t dr,const acb_t mu,const acb_t lam,slong p){acb_t t,s,d,u;acb_init(t);acb_init(s);acb_init(d);acb_init(u);acb_add_arb(s,lam,o0,p);
  for(int g=0;g<3;g++){acb_add(t,mu,lam,p);acb_add_arb(t,t,o0+4+g,p);acb_inv(t,t,p);acb_mul_arb(u,t,o0+1+g,p);acb_mul_arb(u,u,o0+7+g,p);acb_add(s,s,u,p);acb_submul(d,u,t,p);}
  if(r){acb_sub_arb(t,mu,K,p);acb_mul(t,t,mu,p);acb_submul_arb(t,s,K,p);acb_set(r,t);} if(dr){acb_mul_2exp_si(t,mu,1);acb_sub_arb(t,t,K,p);acb_submul_arb(t,d,K,p);acb_set(dr,t);}
  acb_clear(t);acb_clear(s);acb_clear(d);acb_clear(u);}
static int muball(acb_t mu,const acb_t lam,slong p){ // unique unstable spatial eigenvalue for lambda in a ball
  acb_t m,r,d,l,Ub;acb_init(m);acb_init(r);acb_init(d);acb_init(l);acb_init(Ub);acb_get_mid(l,lam);
  acb_add_arb(m,l,o0,p);acb_mul_arb(m,m,K,p);acb_mul_2exp_si(m,m,2);arb_t k2;arb_init(k2);arb_mul(k2,K,K,p);acb_add_arb(m,m,k2,p);acb_sqrt(m,m,p);acb_add_arb(m,m,K,p);acb_mul_2exp_si(m,m,-1);acb_get_mid(m,m);
  for(int i=0;i<40;i++){chic(r,d,m,l,p);acb_div(r,r,d,p);acb_sub(m,m,r,p);acb_get_mid(m,m);if(upc(r)<1e-40)break;}
  double rad=1e-38;int ok=0;for(int it=0;it<40&&!ok;it++){acb_set(Ub,m);mag_t g;mag_init(g);mag_set_d(g,rad);acb_add_error_mag(Ub,g);chic(r,NULL,m,lam,p);chic(NULL,d,Ub,lam,p);acb_div(r,r,d,p);acb_sub(r,m,r,p);if(acb_is_finite(r)&&acb_contains(Ub,r)){ok=1;acb_set(mu,r);}else {acb_sub(d,r,m,p);double x=acb_is_finite(d)?upc(d)*1.3:INFINITY;rad=fmax(rad*1.5,x);if(!(rad<5))break;}}
  if(ok&&!arb_is_positive(acb_realref(mu)))ok=0;acb_clear(m);acb_clear(r);acb_clear(d);acb_clear(l);acb_clear(Ub);return ok;}
// D(lambda) e^{-mu T} on the ball lam, from the product TM P (t=(lam-c)/rho)
static int evalD(acb_t D,tm*P,const acb_t lam,const acb_t t,slong p){ acb_t mu,s,u,lv;acb_init(mu);acb_init(s);acb_init(u);acb_init(lv);if(!muball(mu,lam,p))return 0;
  acb_ptr v=_acb_vec_init(5),l=_acb_vec_init(5),y=_acb_vec_init(5),x=_acb_vec_init(5),rr=_acb_vec_init(3);acb_one(v);acb_set(v+1,mu);acb_one(l+1);acb_sub_arb(l,mu,K,p);
  for(int g=0;g<3;g++){acb_add(s,mu,lam,p);acb_add_arb(s,s,o0+4+g,p);acb_inv(s,s,p);acb_mul_arb(v+2+g,s,o0+7+g,p);acb_mul_arb(l+2+g,s,o0+1+g,p);acb_mul_arb(l+2+g,l+2+g,K,p);}
  acb_dot(lv,NULL,0,l,1,v,1,5,p);
  // basis P(lambda) = [v ; s_i (e_i - (l_i/l_q) e_q), i=p,m,h,n ]; inverse: first row l/(lv), others (x - v (l x)/(lv))_i / s_i
  double al[5],av[5];for(int i=0;i<5;i++){al[i]=upc(l+i);av[i]=upc(v+i);}acb_inv(u,lv,p);double ilv=upc(u),Kd=up(K);int idx[4]={0,2,3,4};
  double bestT=INFINITY,bL=INFINITY;double bs[4],cw[400][4],cN[400][2];int nc=0; // admissible weights for the right tail
  for(double f0=0.02;f0<100;f0*=1.6)for(double f1=0.0001;f1<0.2;f1*=2){ double w[4]={f0,f0*f1,f0*f1*2,f0*f1*2}; // dissipativity of the stable block, sup norm
    acb_mul_2exp_si(s,mu,1);acb_sub_arb(s,s,K,p);arb_neg(acb_realref(s),acb_realref(s));arb_get_ubound_arf(arb_midref(acb_realref(u)),acb_realref(s),64);double q=arf_get_d(arb_midref(acb_realref(u)),ARF_RND_CEIL);for(int g=0;g<3;g++)q+=al[2+g]*w[1+g]/w[0]; if(!(U(q)<0&&q<-1e-9))continue;
    int ok=1;double gd=-q*(1-1e-9);for(int g=0;g<3;g++){acb_add(s,mu,lam,p);acb_add_arb(s,s,o0+4+g,p);arb_get_lbound_arf(arb_midref(acb_realref(u)),acb_realref(s),64);double lo=arf_get_d(arb_midref(acb_realref(u)),ARF_RND_FLOOR);double hi=up(o0+7+g)*w[0]/w[1+g]*(1+1e-9);if(!(hi<lo))ok=0;gd=fmin(gd,(lo-hi)*(1-1e-9));}if(!ok)continue;
    for(int side=0;side<2;side++){double*b=side?rL:rT; // |B| entries: q row K[b0,0,b1,b2,b3], gate g: b[7+g] p, b[4+g] r
      double BP[5][5];double Pm[5][5]={{0}};for(int i=0;i<5;i++)Pm[i][0]=av[i];for(int j=0;j<4;j++){Pm[idx[j]][1+j]=w[j];Pm[1][1+j]=w[j]*al[idx[j]];}
      for(int j=0;j<5;j++){BP[0][j]=0;BP[1][j]=Kd*(b[0]*Pm[0][j]+b[1]*Pm[2][j]+b[2]*Pm[3][j]+b[3]*Pm[4][j]);for(int g=0;g<3;g++)BP[2+g][j]=b[7+g]*Pm[0][j]+b[4+g]*Pm[2+g][j];}
      double beta=0;double lb[5];double s0=0;for(int j=0;j<5;j++){lb[j]=0;for(int i=0;i<5;i++)lb[j]+=al[i]*BP[i][j];lb[j]*=ilv;s0+=lb[j];}beta=s0;
      for(int a=0;a<4;a++){double ss=0;for(int j=0;j<5;j++)ss+=(BP[idx[a]][j]+av[idx[a]]*lb[j])/w[a];beta=fmax(beta,ss);} beta=U(beta);
      if(side==0){ // split estimate: marginal row/column (direction v) and stable block damped at rate gd
        double b11=lb[0],b1s=0,bs1=0,bss=0;for(int j=1;j<5;j++)b1s+=lb[j];for(int a=0;a<4;a++){double s1=(BP[idx[a]][0]+av[idx[a]]*lb[0])/w[a],s2=0;for(int j=1;j<5;j++)s2+=(BP[idx[a]][j]+av[idx[a]]*lb[j])/w[a];bs1=fmax(bs1,s1);bss=fmax(bss,s2);}
        b11=U(b11);b1s=U(b1s);bs1=U(bs1);bss=U(bss);double A1=1-b11/kap*(1+1e-12),A2=1-bss/gd*(1+1e-12);if(A1<=0.1||A2<=0.1)continue;double e1=U(b11/kap),c1=U(bs1/kap),e2=U(b1s/gd),c2=e2; // A1 N1 = e1 + c1 Ns , A2 Ns = e2 + c2 N1
        double det=A1*A2-c1*c2;if(det<=0.05)continue;double n1=U((e1*A2+c1*e2)/det*(1+1e-10)),ns=U((A1*e2+c2*e1)/det*(1+1e-10));if(nc<400){memcpy(cw[nc],w,sizeof w);cN[nc][0]=n1;cN[nc][1]=ns;nc++;bestT=fmin(bestT,n1+ns);}}
      if(side==1&&beta<bL){bL=beta;memcpy(bs,w,sizeof w);}}}
  double eT=bestT,eL=U(bL/mu0);if(!(eT<50&&eL<0.9)){static int once=0;if(!once++){printf("tail beta %g %g\n",eT,eL);}return 0;}eL=U(eL/(1-eL));
  // y0 = v + P ball(eL)
  for(int i=0;i<5;i++)acb_set(x+i,v+i); {double e[5]={0};for(int i=0;i<5;i++)e[i]=av[i]*eL;for(int j=0;j<4;j++){e[idx[j]]+=bs[j]*eL;e[1]+=bs[j]*al[idx[j]]*eL;}for(int i=0;i<5;i++){mag_t m;mag_init(m);mag_set_d(m,U(e[i]));acb_add_error_mag(x+i,m);}}
  arb_t w;arb_init(w);double xn=0;for(int i=0;i<5;i++){arb_set_d(w,WT[i]);acb_div_arb(x+i,x+i,w,p);xn=fmax(xn,upc(x+i));}
  for(int i=0;i<5;i++){acb_zero(y+i);for(int j=0;j<5;j++){_acb_poly_evaluate(s,P->c[5*i+j],P->len,t,p);acb_addmul(y+i,s,x+j,p);}mag_t m;mag_init(m);mag_set_d(m,U(P->err*xn));acb_add_error_mag(y+i,m);arb_set_d(w,WT[i]);acb_mul_arb(y+i,y+i,w,p);}
  acb_dot(D,NULL,0,l,1,y,1,5,p);
  {acb_div(u,D,lv,p);double n1=upc(u),c_[4],be=INFINITY;for(int j=0;j<4;j++){acb_mul(s,u,v+idx[j],p);acb_sub(s,y+idx[j],s,p);c_[j]=upc(s);} // components of P^{-1}y before scaling
   for(int k=0;k<nc;k++){double n=0;for(int j=0;j<4;j++)n=fmax(n,c_[j]/cw[k][j]);be=fmin(be,U(U(cN[k][0]*n1)+U(cN[k][1]*U(n))));}
   mag_t m;mag_init(m);mag_set_d(m,U(U(upc(lv))*be));acb_add_error_mag(D,m);}
  acb_set_d(s,-T);acb_mul(s,s,mu,p);acb_exp(s,s,p);acb_mul(D,D,s,p);acb_div(D,D,lv,p);
  _acb_vec_clear(v,5);_acb_vec_clear(l,5);_acb_vec_clear(y,5);_acb_vec_clear(x,5);_acb_vec_clear(rr,3);acb_clear(mu);acb_clear(s);acb_clear(u);acb_clear(lv);arb_clear(w);return 1;}
int main(int c,char**v){ FILE*f=fopen(v[1],"r");double Lam=atof(v[3]);int ns=atoi(v[4]);phi_init(300);arb_init(K);arb_ptr E0=_arb_vec_init(5),X0=_arb_vec_init(5);rd(f,K);for(int i=0;i<5;i++)rd(f,E0+i);for(int i=0;i<5;i++)rd(f,X0+i);
  static st S[20000];int n=0;T=0;char b[64];for(;;){if(fscanf(f,"%63s",b)!=1){printf("FAIL eof\n");return 1;}if(!strcmp(b,"end"))break;S[n].h=strtod(b,0);int ne;if(fscanf(f,"%la %d",&S[n].R,&ne)!=2||ne!=NE){printf("FAIL fmt\n");return 1;}for(int i=0;i<10;i++){if(fscanf(f,"%la %la",&S[n].sup[i],&S[n].er[i])!=2)return 1;S[n].a[i]=_arb_vec_init(NE+1);for(int j=0;j<=NE;j++)rd(f,S[n].a[i]+j);}T+=S[n].h;n++;}fclose(f);
  o0=_arb_vec_init(10);{acb_ptr e=_acb_vec_init(5),o=_acb_vec_init(10);for(int i=0;i<5;i++)acb_set_arb(e+i,E0+i);lin(o,e,300);for(int i=0;i<10;i++)arb_set(o0+i,acb_realref(o+i));}
  f=fopen(v[2],"r");if(fscanf(f,"%la %la",&kap,&mu0)!=2)return 1;for(int i=0;i<10;i++)if(fscanf(f,"%la %la",rT+i,rL+i)!=2)return 1;fclose(f);
  printf("steps %d T=%.17g kappa=%g\n",n,T,kap);leaf*L=malloc(n*sizeof(leaf));
  #pragma omp parallel for schedule(dynamic,4)
  for(int i=0;i<n;i++)mkleaf(L+i,S+i,K,Lam);
  double me=0;for(int i=0;i<n;i++)me=fmax(me,L[i].err);printf("leaves done, max err %.3g\n",me);fflush(stdout);
  double total=0,totr=0,eps0=0,pe[3]={0};int bad=0,chain=0; // the path must be given as one connected chain
  for(int q=0;q<ns;q++){double x0=atof(v[5+6*q]),y0=atof(v[6+6*q]),x1=atof(v[7+6*q]),y1=atof(v[8+6*q]);int nd=atoi(v[9+6*q]),sub=atoi(v[10+6*q]);double sumA=0,sumR=0,minD=INFINITY;double*ar=calloc(nd,8),*am=calloc(nd,8),*mn=calloc(nd,8);int*fl=calloc(nd,4);double*d0=calloc(4*nd,8);double*ed=calloc(6*nd,8); // mid values and relative radii at both ends of each disc arc
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<nd;i++){ slong p=lp;double ax=x0+(x1-x0)*i/nd,ay=y0+(y1-y0)*i/nd,bx=x0+(x1-x0)*(i+1)/nd,by=y0+(y1-y0)*(i+1)/nd;if(i==nd-1){bx=x1;by=y1;}double cx=(ax+bx)/2,cy=(ay+by)/2,rho=hypot(bx-ax,by-ay)/2*1.001+1e-9;if(hypot(fabs(cx),fabs(cy))+rho>Lam){fl[i]=9;continue;}
      acb_t ce,t,lam,D,Da,Db,z;acb_init(ce);acb_init(t);acb_init(lam);acb_init(D);acb_init(Da);acb_init(Db);acb_init(z);acb_set_d_d(ce,cx,cy);arb_t r;arb_init(r);arb_set_d(r,rho);
      acb_ptr TT[ML];double drop[DEG+1];acb_ptr pw=_acb_vec_init(DEG+2);_acb_vec_set_powers(pw,ce,DEG+2,p);double ac=U(hypot(cx,cy));
      for(int k=0;k<ML;k++){TT[k]=_acb_vec_init(DEG+1);arb_t rk,bi;arb_init(rk);arb_init(bi);arb_pow_ui(rk,r,k,p);for(int d=k;d<=DEG;d++){arb_bin_uiui(bi,d,k,p);arb_mul(bi,bi,rk,p);acb_mul_arb(TT[k]+d,pw+d-k,bi,p);}arb_clear(rk);arb_clear(bi);}
      for(int d=0;d<=DEG;d++){double s=0,bi=1;for(int k=0;k<=d;k++){if(k>=ML)s+=bi*pow(ac,d-k)*pow(rho,k);bi=bi*(d-k)/(k+1);}drop[d]=s*(1+1e-10);}
      tm P;tree(&P,L,0,n,TT,NULL,drop);
      mn[i]=INFINITY;if(getenv("DBG")){printf("disc %d len %d nrm %.3g err %.3g\n",i,P.len,P.nrm,P.err);}
      for(int j=0;j<sub;j++){ double e0=(double)j/sub,e1=(double)(j+1)/sub,px=ax+(bx-ax)*e0,py=ay+(by-ay)*e0,qx=ax+(bx-ax)*e1,qy=ay+(by-ay)*e1;if(j==sub-1){qx=bx;qy=by;}
        for(int w=0;w<3;w++){ if(w==0){acb_set_d_d(lam,(px+qx)/2,(py+qy)/2);mag_t m;mag_init(m);mag_set_d(m,(fabs(qx-px)/2)*(1+1e-9)+1e-13);arb_add_error_mag(acb_realref(lam),m);mag_set_d(m,(fabs(qy-py)/2)*(1+1e-9)+1e-13);arb_add_error_mag(acb_imagref(lam),m);}else acb_set_d_d(lam,w==1?px:qx,w==1?py:qy);
          acb_sub(t,lam,ce,p);acb_div_arb(t,t,r,p);int okk;if(w==0){tm Pc;tm_init(&Pc,P.len);Pc.err=P.err;Pc.nrm=P.nrm;acb_t t0;acb_init(t0);acb_get_mid(t0,t);for(int q2=0;q2<25;q2++){_acb_vec_set(Pc.c[q2],P.c[q2],P.len);_acb_poly_taylor_shift(Pc.c[q2],t0,P.len,p);}acb_sub(t0,t,t0,p);okk=evalD(D,&Pc,lam,t0,p);tm_clear(&Pc);acb_clear(t0);}else okk=evalD(w==1?Da:Db,&P,lam,t,p);if(!okk){fl[i]=2;break;}}
        if(fl[i])break; if(getenv("DBG")&&j==0){printf("j0 D ");acb_printn(D,8,0);printf(" Da ");acb_printn(Da,8,0);printf("\n");}if(acb_contains_zero(D)){fl[i]=1;d0[4*i]=px;d0[4*i+1]=py;d0[4*i+2]=upc(D);break;}
        arb_t a;arb_init(a);{double lo=0;for(int u_=0;u_<2;u_++){arb_abs(a,u_?acb_imagref(D):acb_realref(D));arb_get_lbound_arf(arb_midref(acb_realref(z)),a,53);lo=fmax(lo,arf_get_d(arb_midref(acb_realref(z)),ARF_RND_FLOOR));}mn[i]=fmin(mn[i],lo);}
        acb_div(z,Db,Da,p);acb_arg(a,z,p);if(!arb_is_finite(a)||up(a)>3.0){fl[i]=3;break;} // enclosure of the true increment stays off the branch cut
        acb_t ma,mb;acb_init(ma);acb_init(mb);acb_get_mid(ma,Da);acb_get_mid(mb,Db);acb_div(z,mb,ma,p);acb_arg(a,z,p);am[i]+=ad(a);ar[i]+=1e-14;
        if(j==0||j==sub-1){for(int w=0;w<2;w++){if(w?j!=sub-1:j!=0)continue;double*e_=ed+6*i+3*w;acb_ptr q_=w?mb:ma;e_[0]=ad(acb_realref(q_));e_[1]=ad(acb_imagref(q_));acb_t dd;acb_init(dd);acb_sub(dd,w?Db:Da,q_,p);e_[2]=U(upc(dd)/hypot(e_[0],e_[1])*(1+1e-10));acb_clear(dd);}}acb_clear(ma);acb_clear(mb);
        if(j==0){d0[4*i]=ad(acb_realref(Da));d0[4*i+1]=ad(acb_imagref(Da));d0[4*i+2]=mag_get_d(arb_radref(acb_realref(Da)));}arb_clear(a);}
      tm_clear(&P);for(int k=0;k<ML;k++)_acb_vec_clear(TT[k],DEG+1);_acb_vec_clear(pw,DEG+2);}
    for(int i=0;i<nd;i++){if(fl[i]){bad++;if(bad<12)printf("  BAD disc %d flag %d near %g %g |D|<=%g\n",i,fl[i],d0[4*i],d0[4*i+1],d0[4*i+2]);}if(!fl[i]){sumA+=am[i];sumR+=ar[i];}
      if(!fl[i]){double*e_=ed+6*i;if(chain==0)eps0=asin(fmin(1,e_[2]));else{double j_=atan2(e_[1]*pe[0]-e_[0]*pe[1],e_[0]*pe[0]+e_[1]*pe[1]);if(!(e_[2]+pe[2]<0.9)){bad++;printf("  BAD join\n");}sumA+=j_;sumR+=1e-14;}chain=1;memcpy(pe,e_+3,24);}minD=fmin(minD,mn[i]);}
    for(int i=0;i<nd;i+=1+nd/8)printf("   D(%g,%g)=%.6g %+.6gi +-%.2g\n",x0+(x1-x0)*i/nd,y0+(y1-y0)*i/nd,d0[4*i],d0[4*i+1],d0[4*i+2]);
    printf("SEG (%g,%g)->(%g,%g) discs %d bad %d arg change %.10f +- %.3g  min|D| %.4g\n",x0,y0,x1,y1,nd,bad,sumA,sumR,minD);fflush(stdout);total+=sumA;totr+=sumR;}
  totr+=eps0+asin(fmin(1,pe[2]));
  printf("TOTAL bad %d arg/pi = %.10f +- %.3g\n",bad,total/M_PI,totr/M_PI+1e-12);
  // conclusion enforced: closed half contour (joined, both ends on the real axis), exactly one zero
  int ok=(bad==0&&ns>0);for(int q=0;q<ns;q++)for(int j=0;j<2;j++){if(q+1<ns&&atof(v[7+j+6*q])!=atof(v[5+j+6*(q+1)]))ok=0;}
  if(atof(v[6])!=0||atof(v[8+6*(ns-1)])!=0)ok=0;
  if(!(fabs(total/M_PI-1)+totr/M_PI+1e-12<0.5))ok=0;
  printf("%s\n",ok?"OK exactly one zero in the contour":"FAIL");return !ok;}
