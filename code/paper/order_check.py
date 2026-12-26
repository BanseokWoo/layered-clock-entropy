"""Order of the eigenvalues for the clocks of Table 1, in 50-digit decimal arithmetic (mode 1: double precision).
Independent of clock.py; only the rule that divides the curve into layers is the same."""
import numpy as np, math
from decimal import Decimal as D, getcontext
getcontext().prec=50
def curve(kend, n):
    # Simpson-type integration on a theta grid (own quadrature)
    G=200000; th=np.linspace(0,math.acos(kend),2*G+1); h=th[1]-th[0]
    def cum(f): # cumulative Simpson on even nodes
        return np.r_[0,np.cumsum(h/3*(f[:-2:2]+4*f[1:-1:2]+f[2::2]))]
    k=np.cos(th); half=cum(np.sqrt(k))
    # need x at all nodes: cumulative trapezoid + correction is enough for odd nodes; use fine Simpson by doubling
    t2=np.linspace(0,math.acos(kend),4*G+1); h2=t2[1]-t2[0]; f=np.sqrt(np.cos(t2))
    I=np.r_[0,np.cumsum(h2/3*(f[:-2:2]+4*f[1:-1:2]+f[2::2]))]
    x=I/(2*np.sqrt(k)); y=np.sin(th)-k*x
    den=x+k*y; r=np.where(den>0,y/np.where(den>0,den,1),0.5)
    lm=cum(r*np.sin(th))          # d ln mu = -y dk/(x+ky), dk=-sin dth
    ke=k[::2]; xe=x[::2]; mu=np.exp(lm); T=mu*np.sqrt(1-ke**2)
    s=np.r_[0,np.cumsum(np.diff(xe)*0.5*(1/mu[1:]+1/mu[:-1]))]
    grid=.5*T/T[-1]+.5*np.log1p(s)/np.log1p(s[-1])
    idx=[int(np.argmin(abs(grid-q))) for q in np.linspace(0,1,n+1)]; idx[-1]=len(T)-1
    M=T[-1]
    return [ (T[idx[i+1]]-T[idx[i]])/M for i in range(n)][::-1], [M*(s[idx[i+1]]-s[idx[i]]) for i in range(n)][::-1]
class C:  # decimal complex
    __slots__='r','i'
    def __init__(s,r,i=0): s.r=D(r); s.i=D(i)
    def __add__(a,b): return C(a.r+b.r,a.i+b.i)
    def __sub__(a,b): return C(a.r-b.r,a.i-b.i)
    def __mul__(a,b): return C(a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r)
    def __truediv__(a,b):
        q=b.r*b.r+b.i*b.i; return C((a.r*b.r+a.i*b.i)/q,(a.i*b.r-a.r*b.i)/q)
def solve1(A,b):
    n=len(b); A=[row[:]+[b[i]] for i,row in enumerate(A)]
    for i in range(n):
        for j in range(i+1,n):
            f=A[j][i]/A[i][i]
            for l in range(i,n+1): A[j][l]=A[j][l]-f*A[i][l]
    x=[None]*n
    for i in range(n-1,-1,-1):
        t=A[i][n]
        for l in range(i+1,n): t=t-A[i][l]*x[l]
        x[i]=t/A[i][i]
    return x
def negs(S): # inertia by LDL
    n=len(S); S=[r[:] for r in S]; c=0
    for i in range(n):
        if S[i][i]<0: c+=1
        for j in range(i+1,n):
            f=S[j][i]/S[i][i]
            for l in range(i,n): S[j][l]-=f*S[i][l]
    return c
PI=D('3.14159265358979323846264338327950288419716939937510582')
def sincos(x):
    s=t=x; k=1
    while abs(t)>D(10)**-60: t=-t*x*x/((k+1)*(k+2)); k+=2; s+=t
    c=t=D(1); k=0
    while abs(t)>D(10)**-60: t=-t*x*x/((k+1)*(k+2)); k+=2; c+=t
    return s,c
def row(n,kend,rho,eps):
    p,r=curve(kend,n); p=[D(float(v)) for v in p]; sp=sum(p); p=[v/sp for v in p]; r=[D(float(v)) for v in r]
    m=int(300*math.pi*rho**1.5/eps); eps=D(eps); rho=D(rho); g=eps/(1-eps); marg=eps*D('1e-4')/rho
    K=[[D(0)]*n for _ in range(n)]
    for j in range(n-1):
        K[j][j]+=1/r[j]/p[j];K[j][j+1]-=1/r[j]/p[j];K[j+1][j+1]+=1/r[j]/p[j+1];K[j+1][j]-=1/r[j]/p[j+1]
    b=[1/p[0]]+[D(0)]*(n-1); dn=1/(p[-1]*r[-1])
    def quad(re_add,zr,zi,H1,u): # <b,(H+gub+re_add*e_n-z)^-1 b>
        A=[[C(H1[i][j]) for j in range(n)] for i in range(n)]
        for i in range(n): A[i][i]=A[i][i]-C(zr,zi)
        A[0][0]=A[0][0]+C(g*u/p[0]); A[-1][-1]=A[-1][-1]+C(re_add)
        return solve1(A,[C(v) for v in b])[0]
    H=[[ (D(1) if i==j else D(0))-p[j]+rho*K[i][j] for j in range(n)] for i in range(n)]
    # limit: Z and R
    A=[[C(K[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n): A[i][i]=A[i][i]+C(0,1)
    A[-1][-1]=A[-1][-1]+C(dn); Z=solve1(A,[C(v) for v in b])[0]
    R=sum(r[j]*sum(p[j+1:])**2 for j in range(n-1)); lim=2*PI*(Z.r-R)
    z=1+marg; f=lambda u: u-z-g*u*u*quad(D(0),z,D(0),H,u).r
    a,bb=D(1),D('1.0001')
    fa,fb=f(a),f(bb)
    for _ in range(40):
        if fb==fa: break
        a,bb=bb,bb-fb*(bb-a)/(fb-fa); fa,fb=fb,f(bb)
        if abs(bb-a)<D(10)**-44: break
    u=bb
    Q=quad(rho*dn,D(1),-rho,H,u); gu2=g*u*u; de=1-u+gu2*Q.r; w=rho-gu2*Q.i
    t=2*PI/m; s,c=sincos(t); hp=(de/(1-c)+w/s)/2; hm=(de/(1-c)-w/s)/2
    sig=eps*(hp-hm)*(hp/hm).ln(); sav=2*PI*rho-2*PI*sig/rho
    # checks of the ordering
    pi=[eps]+[(1-eps)*v for v in p]
    def sym(shift,d):
        X=[[D(0)]*(n+1) for _ in range(n+1)]
        X[0][0]=u; X[0][1]=X[1][0]=-u*pi[0]
        X[0][0]=u*pi[0]
        for i in range(n):
            for j in range(n): X[i+1][j+1]=H[i][j]*pi[i+1]
        X[1][1]+=g*u/p[0]*pi[1]
        X[0][0]+=d*de*pi[0]; X[n][n]+=d*rho*dn*pi[n]
        for i in range(n+1): X[i][i]-=shift*pi[i]
        return X
    ok0=negs(sym(1+marg*D('0.999'),D(0))); d2=(s/ (sincos(t/2)[0]))**2
    ok2=negs(sym(1+eps,d2))
    X1=np.zeros((n+1,n+1),complex); X1[0,0]=float(u+de)-1j*float(w); X1[0,1]=-float(u); X1[1,0]=-float(g*u/p[0])
    X1[1:,1:]=[[float(v) for v in q] for q in H]; X1[1,1]+=float(g*u/p[0]); X1[n,n]+=float(rho*dn)
    ev=np.sort_complex(np.linalg.eigvals(X1))
    print(f"layers {n+1} rho {rho} eps {float(eps):.2e} m {m:.2e} hm>0 {hm>0} saving {float(sav):.6f} limit {float(lim):.6f} bound {float(4.509881987339-4.509881987339**2/(8*math.pi*float(rho))):.4f} "
          f"| mode0 eigenvalues below 1+0.999*margin: {ok0} (expected 1) | mode>=2 eigenvalues below 1+eps: {ok2} (expected 0) | mode1 {ev[0]:.8f}, next {ev[1].real:.2f}")
for a in [(6,.1,10,1e-3/10**1.5),(6,.1,100,1e-6),(6,.1,3000,1e-3/3000**1.5),(10,.056,1000,1e-8),(20,.0316,1000,1e-8),(40,.01,1000,1e-8)]: row(*a)
