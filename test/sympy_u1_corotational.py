"""
sympy_check.py - exact symbolic verification of the U1 corotational algebra
and exact (finite-difference-free) derivation of the geometric energy
gradient (fgeo) and Hessian (Kg).

Method: identities are written as exact symbolic derivatives (sp.diff /
series), then checked by exact/high-precision evaluation at random
rational points (50 digits) - no finite differences anywhere.

Blocks:
  A)  frame Jacobians wrt positions (dt block of cora_projan_u1)
  A2) frame Jacobians wrt the mean rotation (dtth block)
  B)  SO(3) chain identities behind ni / ai
  C)  geometric energy: objectivity of the transverse slope field
      and exact symbolic fgeo (gradient) and Kg (Hessian)
"""
import sympy as sp
import random

def skew(v):
    return sp.Matrix([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])

def rand_subs(syms, lo=-2, hi=2):
    random.seed(1234)
    return {s: sp.Rational(random.randint(lo*10, hi*10), 10) for s in syms}

def zero_check(expr, syms, pts=4, tol=sp.Float('1e-30')):
    """exact-derivative identity check: random rational points, 50 digits"""
    for _ in range(pts):
        subs = rand_subs(syms)
        val = sp.Abs(sp.N(expr.subs(subs), 50))
        if val > tol:
            print("   NOT zero at", subs, "value", val)
            return False
    return True

print("=== A) frame Jacobians wrt positions ===")
xs = sp.symbols('x0:6')
nbs = sp.symbols('nb0:3')
nb = sp.Matrix(nbs)
xd = [sp.Matrix(xs[0:3]), sp.Matrix(xs[3:6])]
d = xd[1]-xd[0]
dl = sp.sqrt(d.dot(d))
e1 = d/dl
m = nb-(nb.dot(e1))*e1
dm = sp.sqrt(m.dot(m))
e2 = m/dm
e3 = e1.cross(e2)

okA = True
for p in range(2):
    for c in range(3):
        Jd = sp.zeros(3,3)
        Jd[c,c] = 1 if p == 1 else -1
        je1 = (Jd-e1*(e1.T*Jd))/dl
        jm = -e1*(nb.T*je1) - (nb.dot(e1))*je1
        je2 = (jm-e2*(e2.T*jm))/dm
        de1c = sp.Matrix([je1[mm,c] for mm in range(3)])
        de2c = sp.Matrix([je2[mm,c] for mm in range(3)])
        de3c = de1c.cross(e2)+e1.cross(de2c)
        for k, ek in enumerate((e1,e2,e3)):
            for mm in range(3):
                num = sp.diff(ek[mm], xs[3*p+c])
                ana = (de1c,de2c,de3c)[k][mm]
                if not zero_check(num-ana, list(xs)+list(nbs)):
                    okA = False
                    print("A mismatch p,c,k,m:",p,c,k,mm)
print("A) position frame Jacobians:","OK" if okA else "FAILED")

print("=== A2) frame Jacobians wrt mean rotation ===")
thb = sp.Matrix(sp.symbols('tb0:3'))
n1 = sp.Matrix(sp.symbols('n0:3'))
a = sp.Matrix(sp.symbols('a0:3'))     # chord direction (fixed here)
def exp_so3(th):
    t = sp.sqrt(th.dot(th))
    ax = th/t
    return sp.eye(3)+sp.sin(t)*skew(ax)+(1-sp.cos(t))*skew(ax)*skew(ax)
def Jl(th):
    t = sp.sqrt(th.dot(th))
    ax = th/t
    st = sp.sin(t)/t
    ct = (1-sp.cos(t))/t
    return st*sp.eye(3)+(1-st)*(ax*ax.T)+ct*skew(ax)
th1 = sp.Matrix(sp.symbols('s0:3'))    # nodal rotation theta_1
thb2 = (th1+sp.Matrix(sp.symbols('z0:3')))/2   # theta_bar = (th1+th2)/2
nbar = exp_so3(thb2)*n1
e1n = a/a.norm()
ms = nbar-(nbar.dot(e1n))*e1n
dms = sp.sqrt(ms.dot(ms))
e2s = ms/dms
okA2 = True
symsA2 = list(th1)+list(sp.symbols('z0:3'))+list(n1)+list(a)
for j in range(3):
    # analytic: dtheta_bar/dtheta_1 = 1/2, spatial increment J_l(thb)/2
    dphi = Jl(thb2).col(j)/2
    dnb = -skew(nbar)*dphi
    dw = dnb-(dnb.dot(e1n))*e1n
    de2 = (dw-(dw.dot(e2s))*e2s)/dms
    for mm in range(3):
        num = sp.diff(e2s[mm], th1[j])
        if not zero_check(num-de2[mm], symsA2):
            okA2 = False
            print("A2 mismatch j,m:",j,mm)
print("A2) theta frame Jacobians:","OK" if okA2 else "FAILED")

print("=== B) SO(3) chains ===")
def axial(R):
    c = (sp.trace(R)-1)/2
    t = sp.acos(c)
    return t/(2*sp.sin(t))*sp.Matrix([R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1]])
oms = sp.Matrix(sp.symbols('o0:3'))
dws = sp.Matrix(sp.symbols('w0:3'))
eps = sp.Symbol('eps')
okB1 = okB2 = True
for trial in range(3):
    subsB = rand_subs(list(oms)+list(dws))
    om_v = oms.subs(subsB)
    dw_v = dws.subs(subsB)
    om2 = axial(exp_so3(eps*dw_v)*exp_so3(om_v))
    om3 = axial(exp_so3(om_v)*exp_so3(-eps*dw_v))
    for i in range(3):
        s2 = sp.series(om2[i], eps, 0, 2).removeO()
        t2 = om_v[i]+eps*(Jl(om_v).inv()*dw_v)[i]
        if sp.simplify(s2-t2) != 0:
            okB1 = False
        s3 = sp.series(om3[i], eps, 0, 2).removeO()
        t3 = om_v[i]-eps*(Jl(-om_v).inv()*dw_v)[i]
        if sp.simplify(s3-t3) != 0:
            okB2 = False
print("B1) axial(exp(dw)exp(om)) = om + J_l(om)^-1 dw:","OK" if okB1 else "FAILED")
print("B2) axial(exp(om)exp(-dw)) = om - J_r(om)^-1 dw:","OK" if okB2 else "FAILED")

print("=== C) geometric energy ===")
u = sp.symbols('theta')
eps_arc = sp.sin(u)/u-1
rt = sp.sqrt(3)/3
avg_lin = sp.Rational(1,4)*((u*(-rt))**2+(u*rt)**2)
avg_luo = sp.Rational(1,4)*((u*(2*(-rt)-1))**2+(u*(2*rt)-1)**2)
print("C1) s1 linear rotation field series:",
      sp.expand(sp.series(eps_arc+avg_lin,u,0,5).removeO()))
print("C1) s1 Luo slope field series:",
      sp.expand(sp.series(eps_arc+avg_luo,u,0,5).removeO()))

print("=== C2) exact gradient and Hessian of U_geo ===")
# symbolic local dofs
uv = sp.Matrix(sp.symbols('u0:12'))
def U_geo(u, EA_, EIp_, dl0_):
    U = 0
    gph = sp.zeros(1,12)
    gph[3] = -1/dl0_; gph[9] = 1/dl0_
    for xi in (-sp.sqrt(3)/3, sp.sqrt(3)/3):
        gu = sp.zeros(1,12)
        gu[0] = -1/dl0_; gu[6] = 1/dl0_
        gv = sp.zeros(1,12); gw = sp.zeros(1,12)
        gv[5] = (1-xi)/2; gv[11] = (1+xi)/2
        gw[4] = -(1-xi)/2; gw[10] = -(1+xi)/2
        eps = (gu*u)[0]
        vp = (gv*u)[0]; wp = (gw*u)[0]
        phip = (gph*u)[0]
        s1 = eps + sp.Rational(1,2)*(vp**2+wp**2)
        U += (dl0_/2)*(EA_*(s1**2-eps**2)/2 + EIp_*s1*phip**2/2)
    return sp.expand(U)
EA_ = sp.Symbol('EA'); EIp_ = sp.Symbol('EIp'); dl0_ = sp.Symbol('dl0')
U = U_geo(uv, EA_, EIp_, dl0_)
grad = sp.Matrix(12,1,lambda i,j: sp.diff(U, uv[i]))
hess = sp.Matrix(12,12,lambda i,j: sp.diff(U, uv[i], uv[j]))
# implementation formula
def fgeo_impl(u):
    f = [0]*12
    gph = [0]*12; gph[3] = -1/dl0_; gph[9] = 1/dl0_
    for xi in (-sp.sqrt(3)/3, sp.sqrt(3)/3):
        gu = [0]*12; gu[0] = -1/dl0_; gu[6] = 1/dl0_
        gv = [0]*12; gw = [0]*12
        gv[5] = (1-xi)/2; gv[11] = (1+xi)/2
        gw[4] = -(1-xi)/2; gw[10] = -(1+xi)/2
        wg = dl0_/2
        eps = sum(gu[i]*u[i] for i in range(12))
        vp = sum(gv[i]*u[i] for i in range(12))
        wp = sum(gw[i]*u[i] for i in range(12))
        phip = sum(gph[i]*u[i] for i in range(12))
        s1 = eps + sp.Rational(1,2)*(vp*vp+wp*wp)
        for i in range(12):
            dd = gu[i]+vp*gv[i]+wp*gw[i]
            f[i] += wg*(EA_*(s1*dd-eps*gu[i]) + EIp_*sp.Rational(1,2)*dd*phip**2)
        f[3] += wg*(-EIp_*s1*phip/dl0_)
        f[9] += wg*(EIp_*s1*phip/dl0_)
    return [sp.expand(x) for x in f]
def kg_impl(u):
    K = [[0]*12 for _ in range(12)]
    gph = [0]*12; gph[3] = -1/dl0_; gph[9] = 1/dl0_
    for xi in (-sp.sqrt(3)/3, sp.sqrt(3)/3):
        gu = [0]*12; gu[0] = -1/dl0_; gu[6] = 1/dl0_
        gv = [0]*12; gw = [0]*12
        gv[5] = (1-xi)/2; gv[11] = (1+xi)/2
        gw[4] = -(1-xi)/2; gw[10] = -(1+xi)/2
        wg = dl0_/2
        eps = sum(gu[i]*u[i] for i in range(12))
        vp = sum(gv[i]*u[i] for i in range(12))
        wp = sum(gw[i]*u[i] for i in range(12))
        phip = sum(gph[i]*u[i] for i in range(12))
        s1 = eps + sp.Rational(1,2)*(vp*vp+wp*wp)
        dd = [gu[i]+vp*gv[i]+wp*gw[i] for i in range(12)]
        for i in range(12):
            for j in range(12):
                h = EA_*(dd[i]*dd[j] + s1*(gv[i]*gv[j]+gw[i]*gw[j])
                         - gu[i]*gu[j])
                h = h + EIp_*(sp.Rational(1,2)*(gv[i]*gv[j]+gw[i]*gw[j])*phip**2
                              + dd[i]*phip*gph[j] + dd[j]*phip*gph[i]
                              + s1*gph[i]*gph[j])
                K[i][j] += wg*h
    return [[sp.expand(x) for x in row] for row in K]
fi = fgeo_impl(uv)
okg = all(sp.expand(grad[i]-fi[i])==0 for i in range(12))
print("C2) fgeo implementation = exact gradient:","OK" if okg else "FAILED")
Ki = kg_impl(uv)
okK = all(sp.expand(hess[i,j]-Ki[i][j])==0 for i in range(12) for j in range(12))
print("C2) Kg  implementation = exact Hessian:","OK" if okK else "FAILED")
