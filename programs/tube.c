// Rigorous enclosure of the orbits of the unstable manifold of rest for every K in [Kc-W/2, Kc+W/2].
// usage: tube K0 W T prec dump ; Kc = K0. Orbit(K) in x_c(t) + (K-Kc) D(t), D by a QR (Lohner) scheme on the variational equation.
#include "linser.h"
static void magwc(arb_t r,acb_srcptr o,const arb_t K,slong p){ // weighted sup norm of the 5x5 linearisation (complex enclosure)
  arb_mat_t A;arb_mat_init(A,5,5);acb_ptr a=_acb_vec_init(10);for(int i=0;i<10;i++){arb_t t;arb_init(t);acb_abs(t,o+i,p);acb_set_arb(a+i,t);arb_clear(t);}jacob(A,a,K,p);wnorm(r,A,p);arb_mat_clear(A);_acb_vec_clear(a,10);}
static void add_err(arb_t x,const arb_t e){mag_t m;mag_init(m);arb_get_mag(m,e);arb_add_error_mag(x,m);mag_clear(m);}
// derivative of the manifold point with respect to K, for all K in the ball
static void dmanifold(arb_ptr D0,arb_srcptr E0,acb_srcptr o,const arb_t K,int s0exp,int n,slong p){
  jet J;jet_init(&J,n+1);arb_ptr f=_arb_vec_init(5);arb_t mu,dmu,t,u,s;arb_init(mu);arb_init(dmu);arb_init(t);arb_init(u);arb_init(s);unstable(mu,o,K,p);
  for(int i=0;i<5;i++)arb_set(J.c[i],E0+i);aux(&J,0,p);arb_one(J.c[V]+1);arb_set(J.c[Q]+1,mu);for(int g=0;g<3;g++){arb_add(f,mu,acb_realref(o+4+g),p);arb_div(J.c[M+g]+1,acb_realref(o+7+g),f,p);}aux(&J,1,p);
  arb_mat_t A,B,b,X;arb_mat_init(A,5,5);arb_mat_init(B,5,5);arb_mat_init(b,5,1);arb_mat_init(X,5,1);jacob(A,o,K,p);
  for(int k=2;k<=n;k++){for(int i=0;i<5;i++)arb_zero(J.c[i]+k);aux(&J,k,p);field(f,&J,k,K,p);arb_mat_neg(B,A);for(int i=0;i<5;i++){arb_addmul_ui(arb_mat_entry(B,i,i),mu,k,p);arb_set(arb_mat_entry(b,i,0),f+i);}
    if(!arb_mat_solve(X,B,b,p)){printf("FAIL\n");exit(1);}for(int i=0;i<5;i++)arb_set(J.c[i]+k,arb_mat_entry(X,i,0));aux(&J,k,p);}
  arb_ptr L[10];for(int i=0;i<10;i++)L[i]=_arb_vec_init(n+1);linser(L,&J,n,p);
  // dmu/dK from chi = mu^2 - K mu - K S(mu) = 0, S = F_V + sum F G/(mu+S_g)
  arb_t S,dS;arb_init(S);arb_init(dS);arb_set(S,acb_realref(o));for(int g=0;g<3;g++){arb_add(t,mu,acb_realref(o+4+g),p);arb_mul(u,acb_realref(o+1+g),acb_realref(o+7+g),p);arb_div(u,u,t,p);arb_add(S,S,u,p);arb_div(u,u,t,p);arb_sub(dS,dS,u,p);}
  arb_add(t,mu,S,p);arb_mul_2exp_si(u,mu,1);arb_sub(u,u,K,p);arb_submul(u,K,dS,p);arb_div(dmu,t,u,p);
  arb_ptr d[5];for(int i=0;i<5;i++)d[i]=_arb_vec_init(n+1);
  arb_set(d[Q]+1,dmu);for(int g=0;g<3;g++){arb_add(t,mu,acb_realref(o+4+g),p);arb_mul(t,t,t,p);arb_div(t,acb_realref(o+7+g),t,p);arb_mul(t,t,dmu,p);arb_neg(d[M+g]+1,t);}
  for(int k=2;k<=n;k++){ // (mu k - A) d_k = sum_{j>=1} J_j d_{k-j} + e_q (q+I)_k - dmu k c_k
    for(int i=0;i<5;i++){arb_mul(f+i,J.c[i]+k,dmu,p);arb_mul_si(f+i,f+i,-k,p);} arb_add(f+Q,f+Q,J.c[Q]+k,p);arb_add(f+Q,f+Q,J.c[CUR]+k,p);
    arb_zero(t);for(int j=1;j<k;j++){arb_addmul(t,L[0]+j,d[V]+k-j,p);for(int g=0;g<3;g++)arb_addmul(t,L[1+g]+j,d[M+g]+k-j,p);}arb_addmul(f+Q,t,K,p);
    for(int g=0;g<3;g++)for(int j=1;j<k;j++){arb_addmul(f+M+g,L[7+g]+j,d[V]+k-j,p);arb_submul(f+M+g,L[4+g]+j,d[M+g]+k-j,p);}
    arb_mat_neg(B,A);for(int i=0;i<5;i++){arb_addmul_ui(arb_mat_entry(B,i,i),mu,k,p);arb_set(arb_mat_entry(b,i,0),f+i);}
    if(!arb_mat_solve(X,B,b,p)){printf("FAIL\n");exit(1);}for(int i=0;i<5;i++)arb_set(d[i]+k,arb_mat_entry(X,i,0));}
  arb_one(s);arb_mul_2exp_si(s,s,-s0exp);for(int i=0;i<5;i++)_arb_poly_evaluate(D0+i,d[i],n+1,s,p);
  // remainder : see PROOF.md (derivative of the fixed point equation). rho=2^-8
  slong lp=128;arb_t rho,Lb,B1,B2,gK,Z,Y1,den,w,Th,q;arb_init(rho);arb_init(Lb);arb_init(B1);arb_init(B2);arb_init(gK);arb_init(Z);arb_init(Y1);arb_init(den);arb_init(w);arb_init(Th);arb_init(q);arb_one(rho);arb_mul_2exp_si(rho,rho,-8);
  acb_ptr y=_acb_vec_init(5),F=_acb_vec_init(5),oo=_acb_vec_init(10);arb_ptr tt=_arb_vec_init(5);arb_zero(Y1);
  for(int i=0;i<5;i++){arb_t a1,a2,a3,pw;arb_init(a1);arb_init(a2);arb_init(a3);arb_init(pw);arb_set(pw,rho);arb_set_d(w,WT[i]);for(int k=1;k<=n;k++){arb_abs(t,J.c[i]+k);arb_mul(t,t,pw,lp);arb_add(tt+i,tt+i,t,lp);arb_addmul_ui(a3,t,k,lp);arb_abs(t,d[i]+k);arb_mul(t,t,pw,lp);arb_add(a1,a1,t,lp);arb_addmul_ui(a2,t,k,lp);arb_mul(pw,pw,rho,lp);}
    arb_div(t,a1,w,lp);arb_max(B1,B1,t,lp);arb_div(t,a2,w,lp);arb_max(B2,B2,t,lp);arb_div(t,a3,w,lp);arb_max(Y1,Y1,t,lp);
    acb_set_arb(y+i,E0+i);arb_mul_2exp_si(t,tt+i,1);mag_t m;mag_init(m);arb_get_mag(m,t);acb_add_error_mag(y+i,m);} // doubled ball
  fieldc(F,y,K,lp);lin(oo,y,lp);magwc(Lb,oo,K,lp);
  arb_zero(t);for(int i=0;i<5;i++){acb_abs(u,F+i,lp);arb_set_d(w,WT[i]);arb_div(u,u,w,lp);arb_max(t,t,u,lp);} // |F|_w
  arb_mul_ui(den,mu,n+1,lp);arb_sub(den,den,Lb,lp);if(!arb_is_positive(den)){printf("FAIL\n");exit(1);}
  arb_mul(u,mu,Y1,lp);arb_add(Z,t,u,lp);arb_div(Z,Z,den,lp);arb_div(u,s,rho,lp);arb_pow_ui(u,u,n+1,lp);arb_mul(Z,Z,u,lp);
  arb_mul(gK,Lb,B1,lp);arb_div(q,t,K,lp);arb_add(gK,gK,q,lp);arb_abs(q,dmu);arb_addmul(gK,q,Y1,lp);arb_addmul(gK,mu,B2,lp);arb_mul(gK,gK,u,lp);
  arb_pos_inf(Th);for(int i=0;i<5;i++){arb_set_d(w,WT[i]);arb_mul(w,w,Z,lp);arb_div(w,tt+i,w,lp);arb_min(Th,Th,w,lp);}
  arb_mul_2exp_si(q,Lb,1);arb_div(q,q,Th,lp);arb_mul(q,q,B1,lp);arb_add(gK,gK,q,lp);arb_mul(q,Lb,Z,lp);arb_div(q,q,K,lp);arb_add(gK,gK,q,lp);
  arb_abs(q,dmu);arb_mul_ui(q,q,n+1,lp);arb_addmul(gK,q,Z,lp); // term -dmu/dK * sigma z', |mu sigma z'| <= (Lambda+den) Z = (n+1) mu Z
  arb_div(gK,gK,den,lp);
  for(int i=0;i<5;i++){arb_set_d(w,WT[i]);arb_mul(w,w,gK,lp);add_err(D0+i,w);} printf("dmanifold err ");arb_printn(gK,4,0);printf("\n");}
static void qrbasis(arb_mat_t Qm,arb_mat_t Qi,const arb_mat_t MQ,const double*r){ // columns of mid(MQ)*r sorted, Gram-Schmidt
  long double a[5][5],nr[5];int id[5];for(int j=0;j<5;j++){nr[j]=0;id[j]=j;double big=0;for(int i=0;i<5;i++){a[i][j]=(long double)ad(arb_mat_entry(MQ,i,j));nr[j]+=a[i][j]*a[i][j];}nr[j]=sqrtl(nr[j])*(long double)r[j];}
  for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)if(nr[id[j]]>nr[id[i]]){int t=id[i];id[i]=id[j];id[j]=t;}
  long double q[5][5];int nq=0;for(int c=0;c<10&&nq<5;c++){long double v[5],s=0;for(int i=0;i<5;i++){v[i]=c<5?a[i][id[c]]:(i==c-5);s+=v[i]*v[i];}s=sqrtl(s);if(s==0)continue;for(int i=0;i<5;i++)v[i]/=s;
    for(int rep=0;rep<2;rep++)for(int k=0;k<nq;k++){long double d=0;for(int i=0;i<5;i++)d+=q[i][k]*v[i];for(int i=0;i<5;i++)v[i]-=d*q[i][k];}
    s=0;for(int i=0;i<5;i++)s+=v[i]*v[i];s=sqrtl(s);if(s<1e-9)continue;for(int i=0;i<5;i++)q[i][nq]=v[i]/s;nq++;}
  for(int i=0;i<5;i++)for(int j=0;j<5;j++)arb_set_d(arb_mat_entry(Qm,i,j),(double)q[i][j]); if(!arb_mat_inv(Qi,Qm,128)){printf("FAIL qr\n");exit(1);}}
int main(int c,char**v){ slong p=atol(v[4]),lp=256;double T=atof(v[3]);phi_init(p);arb_t Kc,W,K,t,u,H;arb_init(Kc);arb_init(W);arb_init(K);arb_init(t);arb_init(u);arb_init(H);
  arb_set_str(Kc,v[1],p+100);arb_get_mid_arb(Kc,Kc);arb_set_str(W,v[2],64);arb_get_mid_arb(W,W);arb_mul_2exp_si(t,W,-1);arb_set(K,Kc);add_err(K,t); arb_t dK;arb_init(dK);add_err(dK,t);
  FILE*f=fopen(v[5],"w");arb_ptr E0=_arb_vec_init(5),x=_arb_vec_init(5),D=_arb_vec_init(5),D0=_arb_vec_init(5),X=_arb_vec_init(5),xs=_arb_vec_init(5);rest(E0,p);acb_ptr o=_acb_vec_init(10),e=_acb_vec_init(5),y=_acb_vec_init(5),os=_acb_vec_init(10),fc=_acb_vec_init(5);
  for(int i=0;i<5;i++)acb_set_arb(e+i,E0+i);lin(o,e,p);manifold(x,t,E0,o,Kc,30,40,1,p);dmanifold(D0,E0,o,K,30,40,p);manifold(X,t,E0,o,K,30,40,1,p); // last call: MANB valid for every K in the ball (left tail)
  // scaled variational unknown d = diag(WT)^-1 D
  arb_t w[5];for(int i=0;i<5;i++){arb_init(w[i]);arb_set_d(w[i],WT[i]);}
  arb_ptr dc=_arb_vec_init(5),z=_arb_vec_init(5);double r[5]={0,0,0,0,0},rr[5],rc[5];arb_mat_t Qm,Qi,Mn,MQ,Q2,Qi2,A;arb_mat_init(Qm,5,5);arb_mat_init(Qi,5,5);arb_mat_init(Mn,5,5);arb_mat_init(MQ,5,5);arb_mat_init(Q2,5,5);arb_mat_init(Qi2,5,5);arb_mat_init(A,5,5);arb_mat_one(Qm);arb_mat_one(Qi);
  for(int i=0;i<5;i++){arb_div(D0+i,D0+i,w[i],p);arb_get_mid_arb(dc+i,D0+i);r[i]=mag_get_d(arb_radref(D0+i))*1.0000001+1e-300;}
  wr(f,K);for(int i=0;i<5;i++)wr(f,E0+i);
  double tm=0;int k=0;jet JT;jet_init(&JT,NE+1);arb_ptr os2[10],Y[6][5];for(int i=0;i<10;i++)os2[i]=_arb_vec_init(NE+1);for(int j=0;j<6;j++)for(int i=0;i<5;i++)Y[j][i]=_arb_vec_init(NE+2);
  for(;;){ // tube X = x + dK * D
    for(int i=0;i<5;i++){arb_set(D+i,dc+i);for(int j=0;j<5;j++){arb_set_d(t,r[j]);arb_zero(u);add_err(u,t);arb_addmul(D+i,arb_mat_entry(Qm,i,j),u,128);}arb_mul(D+i,D+i,w[i],128);arb_mul(t,D+i,dK,128);arb_add(X+i,x+i,t,p);}
    if(k==0)for(int i=0;i<5;i++)wr(f,X+i);
    if(k%200==0){printf("%d t=%.5f V=%.5g rad_c=2^%.0f tube=2^%.0f |D|=%.3g r=%.2g\n",k,tm,ad(x),mag_get_d_log2_approx(arb_radref(x)),mag_get_d_log2_approx(arb_radref(X)),ad(D),r[0]);fflush(stdout);}
    if(tm>=T)break;
    double R=Rprop*1.15;cstep(X,K,&R,rc,y);Rprop=R;double h=R/4,V0=ad(x+V),q0=ad(x+Q);
    for(int j=0;j<2;j++){double vs=j?25:10,d=fabs(V0-vs),ts=d/fmax(fabs(q0),1e-300);int toward=(vs-V0)*q0>0;if(ts>1.4*h)continue;if(!toward)h=fmin(h,0.95*ts);else if(ts>R*ldexp(1,-9))h=fmin(h,0.95*ts);else h=fmin(h,1.3*ts);}
    h=ldexp(floor(ldexp(h,40)),-40);if(h<=0){printf("FAIL h\n");return 1;} int last=0;if(h>=T-tm){h=T-tm;last=1;} arb_set_d(H,h);
    // centre step
    double lr=log2(R/h),wm=-1e9;for(int i=0;i<5;i++){double a=mag_is_zero(arb_radref(x+i))?-(double)p:mag_get_d_log2_approx(arb_radref(x+i));wm=fmax(wm,log2(rc[i])-a);}
    slong n=(slong)((wm+12)/lr)+2;if(n<40)n=40;if(n>3000)n=3000;if(!JJ||JJ->len<n+1){JJ=malloc(sizeof(jet));jet_init(JJ,n+200);}
    taylor(JJ,x,n,Kc,p);
    for(int i=0;i<5;i++){_arb_poly_evaluate(x+i,JJ->c[i],n+1,H,p);arb_t a,s;arb_init(a);arb_init(s);arb_set_d(s,R);arb_div(s,H,s,64);arb_pow_ui(a,s,n+1,64);arb_sub_ui(s,s,1,64);arb_neg(s,s);arb_div(a,a,s,64);arb_set_d(s,rc[i]);arb_mul(a,a,s,64);add_err(x+i,a);arb_clear(a);arb_clear(s);}
    // tube series, linearisation
    for(int i=0;i<5;i++)arb_set_round(xs+i,X+i,lp+64);taylor(&JT,xs,NE,K,lp+64);linser(os2,&JT,NE,lp+64);lin(os,y,64);
    double rt=h/R,fac=pow(rt,NE+1)/(1-rt)*(1+1e-9);
    double err[10];fprintf(f,"%la %la %d\n",h,R,NE);for(int i=0;i<10;i++){mag_t m;mag_init(m);acb_get_mag(m,os+i);double sup=mag_get_d(m)*(1+1e-10);err[i]=sup*fac*(1+1e-9);fprintf(f,"%la %la\n",sup,err[i]);for(int j=0;j<=NE;j++)wr(f,os2[i]+j);}
    // variational series: columns 0-4 fundamental matrix, column 5 particular solution with forcing e_q (q+I)
    for(int cc=0;cc<6;cc++){arb_ptr*yy=Y[cc];for(int i=0;i<5;i++){_arb_vec_zero(yy[i],NE+2);if(i==cc)arb_set(yy[i],w[i]);}
      for(slong m=0;m<NE;m++){arb_set(yy[V]+m+1,yy[Q]+m);arb_dot(t,NULL,0,os2[0],1,yy[V]+m,-1,m+1,lp);for(int g=0;g<3;g++)arb_dot(t,t,0,os2[1+g],1,yy[M+g]+m,-1,m+1,lp);arb_add(t,t,yy[Q]+m,lp);arb_mul(t,t,K,lp);if(cc==5){arb_add(t,t,JT.c[Q]+m,lp);arb_add(t,t,JT.c[CUR]+m,lp);}arb_set(yy[Q]+m+1,t);
        for(int g=0;g<3;g++){arb_dot(t,NULL,0,os2[7+g],1,yy[V]+m,-1,m+1,lp);arb_dot(t,t,1,os2[4+g],1,yy[M+g]+m,-1,m+1,lp);arb_set(yy[M+g]+m+1,t);}
        for(int i=0;i<5;i++)arb_div_ui(yy[i]+m+1,yy[i]+m+1,m+1,lp);}}
    magwc(t,os,K,64);arb_set_d(u,R);arb_mul(t,t,u,64);arb_exp(t,t,64);arb_set_d(u,fac);arb_mul(t,t,u,64); // tail of Y in weighted norm
    arb_t tb;arb_init(tb);fieldc(fc,y,K,64);acb_abs(u,fc+Q,64);arb_div(u,u,K,64);arb_div(u,u,w[Q],64);arb_mul(tb,t,u,64);arb_set_d(u,R);arb_mul(tb,tb,u,64);
    for(int i=0;i<5;i++)for(int j=0;j<5;j++){arb_ptr en=arb_mat_entry(Mn,i,j);_arb_poly_evaluate(en,Y[j][i],NE+1,H,lp);arb_div(en,en,w[i],lp);add_err(en,t);}
    for(int i=0;i<5;i++){arb_ptr en=z+i;_arb_poly_evaluate(en,Y[5][i],NE+1,H,lp);arb_div(en,en,w[i],lp);add_err(en,tb);}
    // Lohner update
    for(int i=0;i<5;i++)for(int j=0;j<5;j++)arb_addmul(z+i,arb_mat_entry(Mn,i,j),dc+j,lp);for(int i=0;i<5;i++){arb_get_mid_arb(dc+i,z+i);arb_sub(z+i,z+i,dc+i,lp);}
    arb_mat_mul(MQ,Mn,Qm,128);qrbasis(Q2,Qi2,MQ,r);arb_mat_mul(A,Qi2,MQ,128);
    for(int i=0;i<5;i++){arb_zero(t);for(int j=0;j<5;j++){arb_abs(u,arb_mat_entry(A,i,j));arb_t q;arb_init(q);arb_set_d(q,r[j]);arb_addmul(t,u,q,64);arb_clear(q);}arb_t s;arb_init(s);for(int j=0;j<5;j++)arb_addmul(s,arb_mat_entry(Qi2,i,j),z+j,128);arb_abs(s,s);arb_add(t,t,s,64);mag_t m;mag_init(m);arb_get_mag(m,t);rr[i]=mag_get_d(m)*(1+1e-12)+1e-300;arb_clear(s);}
    for(int i=0;i<5;i++)r[i]=rr[i];arb_mat_swap(Qm,Q2);arb_mat_swap(Qi,Qi2);arb_clear(tb);
    tm=last?T:tm+h;k++;if(!arb_is_finite(x)){printf("FAIL blowup\n");return 1;}}
  fprintf(f,"end\n");fclose(f);FILE*g=fopen("end.txt","w");wr(g,Kc);wr(g,W);for(int i=0;i<5;i++)wr(g,E0+i);for(int i=0;i<5;i++)wr(g,x+i);for(int i=0;i<5;i++)wr(g,D+i);for(int i=0;i<5;i++)wr(g,MANB+i);fclose(g);
  printf("END steps %d\n",k);for(int i=0;i<5;i++){arb_sub(t,x+i,E0+i,p);arb_printn(t,12,0);printf("  D ");arb_printn(D+i,12,0);printf("\n");}}
