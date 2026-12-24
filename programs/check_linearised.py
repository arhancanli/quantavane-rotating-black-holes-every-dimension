# Exact test of the equations of Section 3 of the paper against the Einstein-Maxwell equations; written independently of check_identities.py.
# Random data (zeta, G, phi, f phi-dot) at r = 1; the system (13), (15), (16), Lemma 2 is solved as a power series in r - 1. From it we build
#   g = -f(1+2 e alpha S)dt^2 + (1+2 e beta S)dr^2/f + r^2(1+2 e G S) gamma,  A = (phi_0 + e psi S)dt,  e^2 = 0,
# and evaluate the full linearised Einstein-Maxwell equations from the curvature of a doubly warped product over the (r,w) plane,
# w = cos(polar angle), with an arbitrary rational number k^2. Then the decoupled equation (18) is tested for both roots. Exact rationals.
# In the program: a = phi, V = f phi-dot, c = mu, c0 = 2N (coefficient of G in (16)).
# control:  mu is changed in (15) and Lemma 2: all metric components and (18) must fail; the Maxwell component does not contain mu.
# control2: the coefficient 2N of G in (16) is changed: the Maxwell component must fail in every case.
from fractions import Fraction as F
import random, sys
K=4                                      # series order in x = r-1
def mul(a,b): return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(K+1)]
def inv(a):
    b=[1/a[0]]
    for j in range(1,K+1): b.append(-sum(a[i]*b[j-i] for i in range(1,j+1))/a[0])
    return b
def add(*v): return [sum(t) for t in zip(*v)]
def sc(c,a): return [c*x for x in a]
def der(a): return [(i+1)*a[i+1] for i in range(K)]+[F(0)]           # last coefficient lost
X=[F(1),F(1)]+[F(0)]*(K-1)                                             # r
def powr(k):                                                          # r^k, k any integer
    b=X if k>=0 else inv(X); p=[F(1)]+[F(0)]*K
    for _ in range(abs(k)): p=mul(p,b)
    return p
def D(a): return mul(X,der(a))
class J:                                                              # polynomials in x (<=2), w (<=2), e (<=1)
    def __init__(s,d): s.d={k:v for k,v in d.items() if v}
    def __add__(s,o):
        o=o if isinstance(o,J) else J({(0,0,0):F(o)}); d=dict(s.d)
        for k,v in o.d.items(): d[k]=d.get(k,0)+v
        return J(d)
    __radd__=__add__
    def __neg__(s): return J({k:-v for k,v in s.d.items()})
    def __sub__(s,o): return s+(-o if isinstance(o,J) else -F(o))
    def __mul__(s,o):
        if not isinstance(o,J): return J({k:v*o for k,v in s.d.items()})
        d={}
        for (a,b,c),v in s.d.items():
            for (p,q,r),w in o.d.items():
                if a+p+b+q<=2 and c+r<=1: d[(a+p,b+q,c+r)]=d.get((a+p,b+q,c+r),0)+v*w
        return J(d)
    __rmul__=__mul__
    def inv(s):
        c=s.d[(0,0,0)]; n=s*(1/c)-1; r=J({(0,0,0):F(1)}); t=r
        for _ in range(4): t=-(t*n); r=r+t
        return r*(1/c)
    def dd(s,i): return J({((k[0]-1,k[1],k[2]) if i==0 else (k[0],k[1]-1,k[2])):v*k[i] for k,v in s.d.items() if k[i]>0})
    def e(s): return s.d.get((0,0,1),F(0))
    def z(s): return s.d.get((0,0,0),F(0))
def linres(n,la,x,q,e0,k2,al,be,G,ps,f,S0,S1,u0):
    # returns first order (in e) values at the point of the equations rr, ru, uu, tt, sphere, Maxwell and the zeroth order ones
    S2=(n*u0*S1-k2*S0)/(1-u0*u0)
    def rf(a,e=0): return J({(i,0,e):a[i] for i in range(3)})
    S=J({(0,0,0):S0,(0,1,0):S1,(0,2,0):S2/2}); w=J({(0,0,0):u0,(0,1,0):F(1)}); one=J({(0,0,0):F(1)}); sth=one-w*w
    fJ=rf(f); r2=rf(mul(X,X))
    P=fJ*(one+2*(rf(al,1)*S)); R=(one+2*(rf(be,1)*S))*fJ.inv(); gg=one+2*(rf(G,1)*S); U=r2*gg*sth.inv(); E=r2*gg*sth
    dp=rf(sc(e0,powr(-n)))                                            # phi0'
    psS=rf(ps,1)*S; Ar=dp+psS.dd(0); Au=psS.dd(1)                      # field strength components d_r A_t, d_u A_t
    g=[R,U]; gi=[R.inv(),U.inv()]
    d=lambda a,i:a.dd(i)
    def Gam(k,i,j):                                                   # Christoffel of diag(R,U)
        t=J({})
        if j==k: t=t+d(g[k],i)
        if i==k: t=t+d(g[k],j)
        if i==j: t=t-d(g[i],k)
        return t*gi[k]*F(1,2)
    # Gauss curvature of the base through R_{rr} = K g_rr
    def ric2(i,j):
        t=J({})
        for k in range(2):
            t=t+d(Gam(k,i,j),k)-d(Gam(k,i,k),j)
            for l in range(2): t=t+Gam(k,k,l)*Gam(l,i,j)-Gam(k,j,l)*Gam(l,i,k)
        return t
    fib=[(1,P,0),(n-1,E,1)]                                           # (dimension, radius^2, curvature)
    def lg(a,i): return d(a,i)*a.inv()*F(1,2)                          # d log radius
    def hess(a,i,j):                                                  # nabla_i nabla_j rho / rho
        l=[lg(a,0),lg(a,1)]; t=d(l[i],j)+l[i]*l[j]
        for k in range(2): t=t-Gam(k,i,j)*l[k]
        return t
    Fi=[Ar,Au]; Pi=P.inv(); nA=(Ar*Ar*gi[0]+Au*Au*gi[1])*Pi             # |dA|^2/rho_t^2;  F^2 = -2 nA
    L2=F(n+1)*la                                                      # 2 Lambda/n = (n+1) la
    out=[]
    for i,j in ((0,0),(0,1),(1,1)):
        t=ric2(i,j)
        for dm,a,c in fib: t=t-hess(a,i,j)*dm
        t=t+Fi[i]*Fi[j]*Pi*2                                           # -2 F_ac F_b^c = +2 dA dA/P
        if i==j: t=t-g[i]*(nA*F(2,n)+L2)                               # -(2/2n) F^2... : -2*( - g F^2/(2n)) = g F^2/n = -2 nA g/n
        out.append(t)
    for m,(dm,a,c) in enumerate(fib):
        l=[lg(a,0),lg(a,1)]; t=J({})
        if c: t=t+a.inv()*(dm-1)
        for i in range(2): t=t-hess(a,i,i)*gi[i]-l[i]*l[i]*gi[i]*(dm-1)
        o=fib[1-m]; lo=[lg(o[1],0),lg(o[1],1)]
        for i in range(2): t=t-l[i]*lo[i]*gi[i]*o[0]
        t=t-L2-nA*F(2,n)                                              # orthonormal component; F_{tc}F_t^c = |dA|^2/P, eta_tt = -1
        if m==0: t=t+nA*2                                             # R_tt(orth) = -t...: Ric(t,t) = -(...) so Ric = L2 g + 2FF: -t = -L2 + 2nA - 2nA/n
        out.append(t)
    M=J({})                                                           # Maxwell: div( sqrt(h) rho_t^-1 rho_s^(n-1) dA )
    lm=[lg(R,i)+lg(U,i)-lg(P,i)+lg(E,i)*(n-1) for i in range(2)]
    for i in range(2): M=M+d(Fi[i]*gi[i],i)+lm[i]*Fi[i]*gi[i]
    out.append(M)
    return [o.z() for o in out],[o.e() for o in out]
def case(seed,spoil=0):
    R=random.Random(seed); rq=lambda:F(R.randint(-30,30) or 7,R.randint(1,17))
    n=R.randint(2,9); N=n-1; e0=rq(); q=2*e0*e0/F(n*N); th=rq(); k2=rq(); m=k2-n; x=(th*th-4*m*q)/((n+1)*th); la=rq()
    s=powr(-N); s2=mul(s,s); r2=mul(X,X)
    f=add([F(1)]+[F(0)]*K,sc(-la,r2),sc(-x,s),sc(q,s2)); y=add(sc(-2*la,r2),sc(N*x,s),sc(-2*N*q,s2)); c=sc(2*n*N*q,s2)
    if spoil==1: c=sc(F(2*n*N+1)*q,s2)
    c0=F(2*N+1) if spoil==2 else F(2*N)
    B=add(y,sc(F(-2),f)); H=add([k2]+[F(0)]*K,sc(F(n,2),B))
    if not(f[0] and H[0] and y[0]): return None
    z,G,a,V=[[rq()]+[F(0)]*K for _ in range(4)]; fi=inv(f); Hi=inv(H); xi=inv(X)
    for j in range(K+1):                                              # each pass fixes one more coefficient
        t=add(sc(-k2,mul(y,z)),sc(F(-n),mul(y,mul(B,G))),mul(f,mul(add(sc(F(-4*(n-2)),H),[4*N*m]+[F(0)]*K,sc(F(2*n),c)),G)),sc(F(2),mul(c,mul(f,add(sc(k2,a),sc(F(n),V))))))
        be=sc(F(1,4),mul(t,mul(fi,Hi)))
        DG=sc(F(1,2),mul(fi,add(mul(B,G),sc(F(2),mul(f,be)),sc(k2/n,z)))); Da=mul(V,fi); DV=add(sc(F(N),V),sc(k2,a),sc(c0,G))
        Dz=add(sc(F(-N),z),sc(F(2),be),sc(F(2*N),G),mul(c,a))
        for v,dv in ((z,Dz),(G,DG),(a,Da),(V,DV)):
            w=mul(xi,dv)
            for i in range(K): v[i+1]=w[i]/(i+1)
    al=add(sc(F(-1),be),sc(F(-(n-2)),G)); ps=sc(-e0,mul(powr(1-n),mul(f,Da)))
    z0,z1=linres(n,la,x,q,e0,k2,al,be,G,ps,f,rq(),rq(),F(R.randint(1,9),R.randint(11,19)))
    # the decoupled equation (18) for both roots
    ok=[]
    for t in (th,(n+1)*x-th):
        L=add([t]+[F(0)]*K,sc(F(-2*n)*q,s)); u=add(mul(powr(N),add(sc(F(2),G),sc(F(-1),z))),mul(L,a))
        if L[0]==0: return None
        el=mul(D(L),inv(L)); fu=mul(f,D(u))
        r=add(D(fu),sc(F(-1),mul(add([F(N)]+[F(0)]*K,sc(F(2),el)),fu)),sc(-k2,mul(add([F(1)]+[F(0)]*K,sc(F(2,n),el)),u)))
        ok.append(all(v==0 for v in r[:K-1]))
    return all(v==0 for v in z0),[v==0 for v in z1],ok
mode={'control':1,'control2':2}.get(sys.argv[1],0) if len(sys.argv)>1 else 0
res=[r for r in (case(s,mode) for s in range(40)) if r]; n0=len(res)
bg=sum(r[0] for r in res); lin=[sum(r[1][i] for r in res) for i in range(6)]; dec=[sum(r[2][i] for r in res) for i in (0,1)]
ok=n0>=30 and bg==n0
if mode==0: ok=ok and lin==[n0]*6 and dec==[n0]*2
if mode==1: ok=ok and lin==[0]*5+[n0] and dec==[0,0]
if mode==2: ok=ok and lin[5]==0
print("RESULT",("check","control","control2")[mode],n0,"cases; background ok",bg,"; linearised rr rw ww tt sphere Maxwell ok",lin,"; decoupled equation, two roots, ok",dec,"PASSED" if ok else "FAILED",flush=True)
sys.exit(0 if ok else 1)
