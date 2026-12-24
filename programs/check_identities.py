# Exact rational test of the identities in Section 3 of the paper (r = 1, s = 1; all parameters are free random rational numbers).
# (E3) = the equation of Lemma 2: the derivative of (15), with (13), (14), (16) inserted, must vanish when dzeta/dr is given by Lemma 2.
# master = equation (18), the decoupled equation for u = r^N(2G - zeta) + L phi (here a = phi, V = f phi-dot).
# "control": one coefficient is changed, and every case must fail.
from fractions import Fraction as F
import random, sys
def run(seed, wrong=0):
    R = random.Random(seed); q_ = lambda: F(R.randint(-40, 40) or 7, R.randint(1, 23))
    n = R.randint(2, 11); N = n-1; k2 = q_(); m = k2-n; q = q_(); th = q_(); lam = q_()
    x = (th*th-4*m*q)/((n+1)*th)                      # th is a root of th^2-(n+1)x th-4mq
    f = 1-lam-x+q; y = -2*lam+N*x-2*N*q; y2 = -4*lam-N*N*x+4*N*N*q          # f, Df, D^2 f at r = 1
    B = y-2*f; DB = y2-2*y; H = k2+F(n, 2)*B; DH = F(n, 2)*DB
    c2 = 2*n*N*q+wrong; c3 = c2; L = th-2*n*q; DL = c3 if not wrong else 2*n*N*q
    if 0 in (f, y, H, L, k2): return None
    z, G, a, V = q_(), q_(), q_(), q_()               # state: zeta, G, a, V = f Da
    beta = (-k2*y*z-n*y*B*G+f*(-4*(n-2)*H+4*N*m+2*n*c2)*G+2*c2*f*(k2*a+n*V))/(4*f*H)      # (15)
    DG = (B*G+2*f*beta+k2/n*z)/(2*f); Da = V/f; DV = N*V+k2*a+2*N*G                         # (13), (16)
    Dz = -N*z+2*beta+2*N*G+c2*a                                                             # Lemma 2
    Dbeta = DG+(n-2)*G-y/(2*f)*(2*beta+(n-2)*G)-(n-2)*beta+c2*Da/2                          # (14)
    # derivative of (15) computed directly
    Gam = -4*(n-2)*H+4*N*m+2*n*c2; DGam = -4*(n-2)*DH-4*n*N*c2; Dc2 = -2*N*c2
    rhs = (-k2*(y2*z+y*Dz)-n*(y2*B*G+y*DB*G+y*B*DG)+y*Gam*G+f*DGam*G+f*Gam*DG
           +2*(Dc2*f+c2*y)*(k2*a+n*V)+2*c2*f*(k2*Da+n*DV))
    e1 = 4*(y*H*beta+f*DH*beta+f*H*Dbeta)-rhs
    # decoupled equation: D(f Du) = (N+2 ell) f Du + k2 (1+2 ell/n) u, ell = DL/L
    w = 2*G-z; Dw = 2*DG-Dz
    D2G = (DB*G+B*DG+2*y*beta+2*f*Dbeta+k2/n*Dz-2*y*DG)/(2*f); D2z = -N*Dz+2*Dbeta+2*N*DG+Dc2*a+c2*Da
    D2w = 2*D2G-D2z; D2a = (DV-y*Da)/f
    u = w+L*a; Du = N*w+Dw+DL*a+L*Da
    D2u = N*N*w+2*N*Dw+D2w+(-N*DL)*a+2*DL*Da+L*D2a
    ell = DL/L; e2 = y*Du+f*D2u-(N+2*ell)*f*Du-k2*(1+2*ell/n)*u
    return e1 == 0, e2 == 0
W = 1 if len(sys.argv) > 1 and sys.argv[1] == "control" else 0
res = [r for r in (run(s, W) for s in range(200)) if r]
e3, ma = sum(r[0] for r in res), sum(r[1] for r in res)
ok = len(res) > 150 and ((e3 == ma == len(res)) if not W else (e3 == ma == 0))
print("RESULT", "control" if W else "check", len(res), "cases, Lemma 2 ok:", e3, " master equation ok:", ma, "PASSED" if ok else "FAILED")
sys.exit(0 if ok else 1)
