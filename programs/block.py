# Right block around rest, exit argument for K, tail decay, left tail, essential spectrum. usage: block.py end.txt tail.txt b L
import sys, numpy as np, flint
from flint import arb, acb, arb_mat, ctx
ctx.prec=300
def load(s):
    a=s.split(); 
    f=lambda m,e: arb(int(m,16))*arb(2)**int(e,16)
    return arb(f(a[0],a[1]).mid(), f(a[2],a[3]).abs_upper() if int(a[2],16) else 0)
L_=[load(l) for l in open(sys.argv[1]) if l.strip()]
Kc,W=L_[0],L_[1];E0=L_[2:7];x=L_[7:12];D=L_[12:17];t0=L_[17:22]   # t0: bound of |y-E0| on the local manifold at amplitude 2^-8
K=Kc+arb(0,(W/2).abs_upper())
PHI=arb(3)**(arb(122)/100)
def xf(u):
    if abs(u)<1:
        s=acb(1);t=acb(1)
        for k in range(1,40): t=-t*u/(k+1); s+=t
        e=arb(0,arb(10)**-40); return 1/(s+acb(e,e))
    return u/(1-(-u).exp())
def dxf(u,x): 
    if abs(u)<1:   # x=1/g, x'=-g' x^2
        s=acb(0);t=acb(1);f=arb(1)
        for k in range(0,40): f*= (k+2) if k>=0 else 1; s+=t*(k+1)/f; t=-t*u
        e=arb(0,arb(10)**-40); return (s+acb(e,e))*x*x
    E=(-u).exp(); return (1-x*E)/(1-E)
def lin(y):
    V,q,m,h,n=[acb(t) for t in y]
    u=(V-25)/10; am=xf(u); dam=dxf(u,am)/10; w=(V-10)/10; an=xf(w)/10; dan=dxf(w,an*10)/100
    bm=4*(-V/18).exp(); ah=acb(7)/100*(-V/20).exp(); bh=1/(((30-V)/10).exp()+1); bn=(-V/80).exp()/8
    F=[36*n**4+120*m**3*h+acb(3)/10, 360*m*m*h*(V-115), 120*m**3*(V-115), 144*n**3*(V+12)]
    S=[PHI*(am+bm),PHI*(ah+bh),PHI*(an+bn)]
    G=[PHI*(dam-(dam-bm/18)*m), PHI*(-ah/20-(-ah/20+bh*(1-bh)/10)*h), PHI*(dan-(dan-bn/80)*n)]
    return F+S+G
def jac(o):
    A=arb_mat(5,5); A[0,1]=1; A[1,1]=K; A[1,0]=K*o[0].real
    for g in range(3): A[1,2+g]=K*o[1+g].real; A[2+g,0]=o[7+g].real; A[2+g,2+g]=-o[4+g].real
    return A
o0=lin(E0); A0=jac(o0)
Ad=np.array([[float(A0[i,j].mid()) for j in range(5)] for i in range(5)])
w,v=np.linalg.eig(Ad); iu=int(np.argmax(w.real)); st=[i for i in range(5) if i!=iu]
cols=[v[:,iu].real/v[0,iu].real]
fast=min(st,key=lambda i:w[i].real); cplx=[i for i in st if w[i].imag>1e-9][0]; hh=[i for i in st if abs(w[i].imag)<1e-9 and i!=fast][0]
def nz(c): return c/np.abs(c).max()
c=v[:,cplx]; c=c/np.abs(c).max(); 
cols+=[c.real,c.imag,nz(v[:,hh].real),0.3*nz(v[:,fast].real)]
P=np.array(cols).T/10
a=0.2074; c1,c2=P[:,1].copy(),P[:,2].copy(); P[:,1]=np.cos(a)*c1+np.sin(a)*c2; P[:,2]=-np.sin(a)*c1+np.cos(a)*c2
for k,t in enumerate((5.543,5.574,2.455,5.481)): P[:,1+k]*=np.exp(t)
Pm=arb_mat(5,5,[float(t) for t in P.flatten()]); Pi=Pm.inv()
def up(a): return a.abs_upper()
def boxw(b1,bs): return [up(abs(Pm[i,0]))*b1+sum((abs(Pm[i,j])**2 for j in range(1,5)),arb(0)).sqrt()*bs for i in range(5)]
def M(rad):
    y=[arb(E0[i].mid(),(up(rad[i])+E0[i].rad()).abs_upper()) for i in range(5)]
    return Pi*jac(lin(y))*Pm
b=arb(sys.argv[3]); L=arb(sys.argv[4])
m=M(boxw(L*b,b))
def frob(l): return sum((up(t)**2 for t in l),arb(0)).sqrt()
m11=m[0,0]; M1s=frob([m[0,j] for j in range(1,5)]); Ms1=frob([m[i,0] for i in range(1,5)])
# nu = max eigenvalue of symmetric part of Mss : mid eig by numpy + verification by LDL
S=arb_mat(4,4)
for i in range(4):
    for j in range(4): S[i,j]=(m[i+1,j+1]+m[j+1,i+1])/2
mid=np.array([[float(S[i,j].mid()) for j in range(4)] for i in range(4)]); rr=max(sum((arb(S[i,j].rad()) for j in range(4)),arb(0)) for i in range(4))
nu=arb(float(np.linalg.eigvalsh(mid).max())+1e-9); rr=arb(rr.abs_upper())   # lambda_max(S) <= lambda_max(mid) + max row sum of radii
S=arb_mat(4,4,[S[i,j].mid() for i in range(4) for j in range(4)])
T=arb_mat(4,4)
for i in range(4):
    for j in range(4): T[i,j]=(nu if i==j else 0)-S[i,j]
ok=True
for k in range(4):   # positive definiteness by elimination
    ok&= bool(T[k,k]>0)
    for i in range(k+1,4):
        for j in range(k+1,4): T[i,j]=T[i,j]-T[i,k]*T[k,j]/T[k,k]
nu=nu+rr; kap=-(nu+L*Ms1)
print('block: m11',m11.str(6),'nu',nu.str(6),'M1s',M1s.str(4),'Ms1',Ms1.str(4),'kappa',kap.str(6))
checks={'psd':ok,'kappa>0':bool(kap>0),'cone invariant':bool(m11*L-M1s>nu*L+Ms1*L*L),'growth in cone':bool(m11-M1s/L>0)}
def kappa_of(b_):   # contraction rate in the box |z_s|<=b_, |z1|<=L b_
    m_=M(boxw(L*b_,b_)); S_=[[ (m_[i+1,j+1]+m_[j+1,i+1])/2 for j in range(4)] for i in range(4)]
    md=np.array([[float(S_[i][j].mid()) for j in range(4)] for i in range(4)]); r_=max(float(sum((arb(S_[i][j].rad()) for j in range(4)),arb(0)).abs_upper()) for i in range(4))*(1+1e-12)
    n_=arb(float(np.linalg.eigvalsh(md).max())+1e-9); T_=arb_mat(4,4,[(n_ if i==j else 0)-S_[i][j].mid() for i in range(4) for j in range(4)]); good=True
    for k in range(4):
        good&=bool(T_[k,k]>0)
        for i in range(k+1,4):
            for j in range(k+1,4): T_[i,j]=T_[i,j]-T_[i,k]*T_[k,j]/T_[k,k]
    assert good
    return -(n_+arb(r_)+L*frob([m_[i,0] for i in range(1,5)]))
z=Pi*arb_mat(5,1,[x[i]-E0[i] for i in range(5)]); d=Pi*arb_mat(5,1,list(D))
half=arb(0,(W/2).abs_upper())
zs=[z[i,0]+half*d[i,0] for i in range(1,5)]; zsn=up(frob(zs)); z1=z[0,0]+half*d[0,0]
zp=z[0,0]+W/2*d[0,0]; zm=z[0,0]-W/2*d[0,0]
print('at T: |z_s|<=',zsn.str(6),' z1 centre',z[0,0].str(5),' half-width',(W/2*d[0,0]).str(5),' L|z_s|',(L*zsn).str(5))
checks['tube in block']=bool(zsn<b) and bool(abs(z1)<L*b)
checks['ends exit on opposite sides']=(bool(zp>L*zsn) and bool(zm<-L*zsn)) or (bool(zp<-L*zsn) and bool(zm>L*zsn))
def radii(rad):
    y=[acb(arb(E0[i].mid(),(up(rad[i])+E0[i].rad()).abs_upper()),arb(0,up(rad[i]).abs_upper())) for i in range(5)]
    o=lin(y); return [up(abs(o[j]-o0[j])) for j in range(10)]
ladder=[zsn*arb(0.8)**j for j in range(31)]; kl=[kappa_of(t) for t in ladder]; checks['ladder kappa>0']=all(bool(k>0) for k in kl)
Int=sum(((ladder[j]-ladder[j+1])/kl[j] for j in range(30)),arb(0))+ladder[30]/kl[30]; kap=zsn/Int   # integral of |z_s| over [T,infinity) <= |z_s(T)|/kap
print('effective kappa',kap.str(6))
rT=radii(boxw(L*zsn,zsn)); scale=arb(2)**-22
rL=radii([t0[i].abs_upper()*scale*arb(1.0001)+arb(2)**-200 for i in range(5)])
mu=arb(10.89)  # lower bound of the unstable rate, checked with chi<0
chi=mu*mu-K*mu-K*(o0[0].real+sum((o0[1+g].real*o0[7+g].real/(mu+o0[4+g].real) for g in range(3)),arb(0)))
checks['mu0 lower bound']=bool(chi<0)
# essential spectrum: char. polynomial of J(s)+eta shifted, coefficients polynomial in s>=0, Routh-Hurwitz
from flint import arb_poly
def essential(eta):
    FV=o0[0].real;F=[o0[1+g].real for g in range(3)];S_=[o0[4+g].real-eta for g in range(3)];G=[o0[7+g].real for g in range(3)]
    # det(x+FV-eta+s ...) : (x+a+s) prod(x+S_i) + sum F_g G_g prod_{i!=g}(x+S_i)
    a=FV-eta; X=arb_poly([0,1]); p3=arb_poly([1])
    for g in range(3): p3=p3*(X+S_[g])
    p4=(X+a)*p3
    for g in range(3):
        q=arb_poly([F[g]*G[g]])
        for i in range(3):
            if i!=g: q=q*(X+S_[i])
        p4=p4+q
    # quartic coefficients c_k(s)=p4_k + s p3_k, as polynomials in s
    C=[arb_poly([p4[k], p3[k] if k<4 else 0]) for k in range(5)]
    a3,a2,a1,a0=C[3],C[2],C[1],C[0]
    h2=a3*a2-a1; h3=h2*a1-a3*a3*a0
    return all(bool(q[i]>=0) if i else bool(q[0]>0) for q in (a3,a2,a1,a0,h2,h3) for i in range(q.degree()+1)),[q.str(5) if hasattr(q,'str') else str(q)[:80] for q in (a0,h3)]
ess=essential(arb(1)/10); checks['essential spectrum Re<-1/10']=ess[0]
e2=essential(arb(44)/100); e3=essential(arb(47)/100); print('essential at 0.44:',e2[0],' negative control at 0.47:',e3[0]); checks['negative control']=not e3[0]; checks['essential spectrum Re<-0.44']=e2[0]
for k_,v_ in checks.items(): print(('OK   ' if v_ else 'FAIL ')+k_)
def hx(a,lo=False): 
    f=float(a.abs_upper() if not lo else a.abs_lower()); return (f*(1-1e-12) if lo else f*(1+1e-12)).hex()
with open(sys.argv[2],'w') as f:
    f.write(hx(kap,True)+' '+hx(mu,True)+'\n')
    for j in range(10): f.write(hx(rT[j])+' '+hx(rL[j])+'\n')
print('rT',[t.str(3,radius=False) for t in rT]); print('rL',[t.str(3,radius=False) for t in rL])
sys.exit(0 if all(checks.values()) else 1)
