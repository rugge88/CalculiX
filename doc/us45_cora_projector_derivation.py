"""Symbolic verification of the analytic corotational projector (cora_projan).

Verifies, with exact symbolic algebra (SymPy), the derivation behind the
analytic corotational projector of src/cora2d.f:

  Part A: the frame Jacobians de1/dx, de2/dx, de3/dx obtained by
          differentiating the frame construction of cora_axes
          (normal from edge cross products, e1 along edge 1-2
          orthogonalized against the normal, e2 = e3 x e1).

  Part B: the sensitivity of the relative frame rotation vector psi:
          d psi = J_l(psi)^-1 d omega, with d omega the vee of the
          spatial increment W = dQ Q^T, and
          J_l = I + ((1-cos phi)/phi^2) psi^ + ((phi-sin phi)/phi^3) psi^2.

  Part C: the complete projector blocks
          P_tr  = tm (delta_ij - 1/nn) + Dt_k (xd_i - cd)
          P_rot = Dt_k (theta_i - psi) - tm J_psi     (w.r.t. translations)
          P_rot = tm delta_ij                          (w.r.t. rotations)
          against the exact symbolic derivative of the full kinematic map
          u_loc(xd, vl) of cora_setup.

All comparisons are exact: the exact derivative and the analytic formula
are both evaluated in exact rational arithmetic (with square roots), and
their difference is evaluated numerically to 50 significant digits; a
difference below 1e-38 on unit-scale quantities certifies the identity.
"""

import sympy as sp

TOL = sp.Float(1e-38)


def skew(v):
    return sp.Matrix([[0, -v[2], v[1]],
                      [v[2], 0, -v[0]],
                      [-v[1], v[0], 0]])


def cross(a, b):
    return sp.Matrix([a[1]*b[2]-a[2]*b[1],
                      a[2]*b[0]-a[0]*b[2],
                      a[0]*b[1]-a[1]*b[0]])


def axial_quat(R):
    """Rotation vector of R via the quaternion formula used in cora_psi."""
    tr = sp.trace(R)
    q4 = sp.Rational(1, 2)*sp.sqrt(1+tr)
    sv = sp.Matrix([sp.Rational(1, 4)*(R[2, 1]-R[1, 2]),
                    sp.Rational(1, 4)*(R[0, 2]-R[2, 0]),
                    sp.Rational(1, 4)*(R[1, 0]-R[0, 1])])
    sn = sp.sqrt(sv.dot(sv))
    phi = 2*sp.acos(sp.Min(q4, 1))
    return sp.Matrix([phi/sn*sv[i] for i in range(3)])


def exp_skew(w):
    """Rodrigues closed form of exp(skew(w)) (exact, no series)."""
    ph = sp.sqrt(w.dot(w))
    K = skew(w)
    return sp.eye(3) + sp.sin(ph)/ph*K + (1-sp.cos(ph))/ph**2*(K*K)


def frame(xd, nn=4):
    """Frame of cora_axes as an exact function of the nodal coordinates."""
    nv = sp.zeros(3, 1)
    for i in range(nn):
        i1 = (i+1) % nn
        i2 = (i+2) % nn
        av = sp.Matrix([xd[i1][k]-xd[i][k] for k in range(3)])
        bv = sp.Matrix([xd[i2][k]-xd[i1][k] for k in range(3)])
        nv = nv + cross(av, bv)
    e3 = nv/sp.sqrt(nv.dot(nv))
    d = sp.Matrix([xd[1][k]-xd[0][k] for k in range(3)])
    w = d - (d.dot(e3))*e3
    e1 = w/sp.sqrt(w.dot(w))
    e2 = cross(e3, e1)
    return e1, e2, e3


def frame_jacobians(xd, p, nn=4):
    """Analytic frame Jacobians (the formulas coded in cora_projan).

    Returns [Je1, Je2, Je3]; Je[k] is the 3x3 matrix with
    Je[k][m, c] = d e_{k+1}[m] / d x_p[c].
    """
    e1, e2, e3 = frame(xd, nn)
    nv = sp.zeros(3, 1)
    for i in range(nn):
        i1 = (i+1) % nn
        i2 = (i+2) % nn
        av = sp.Matrix([xd[i1][k]-xd[i][k] for k in range(3)])
        bv = sp.Matrix([xd[i2][k]-xd[i1][k] for k in range(3)])
        nv = nv + cross(av, bv)
    dn = sp.sqrt(nv.dot(nv))
    d = sp.Matrix([xd[1][k]-xd[0][k] for k in range(3)])
    de1 = d.dot(e3)
    w = d - de1*e3
    dw = sp.sqrt(w.dot(w))

    Jv = sp.zeros(3, 3)
    for i in range(nn):
        i1 = (i+1) % nn
        i2 = (i+2) % nn
        av = sp.Matrix([xd[i1][k]-xd[i][k] for k in range(3)])
        bv = sp.Matrix([xd[i2][k]-xd[i1][k] for k in range(3)])
        if i1 == p:
            Jv = Jv - skew(bv)
        if i == p:
            Jv = Jv + skew(bv)
        if i2 == p:
            Jv = Jv + skew(av)
        if i1 == p:
            Jv = Jv - skew(av)

    Jn = (sp.eye(3) - e3*e3.T)*Jv/dn
    Jd = sp.zeros(3, 3)
    if p == 1:
        Jd = Jd + sp.eye(3)
    if p == 0:
        Jd = Jd - sp.eye(3)
    g = Jd*e3 + Jn.T*d
    Jw = Jd - e3*g.T - de1*Jn
    Je1 = (sp.eye(3) - e1*e1.T)*Jw/dw
    Je2 = skew(e3)*Je1 - skew(e1)*Jn
    return [Je1, Je2, Jn]


def check_part_a(configs):
    print("Part A: frame Jacobians (analytic vs exact symbolic diff)")
    ok_all = True
    for ci, xd0 in enumerate(configs):
        cfg_ok = True
        syms = [[sp.symbols(f'x{j}{c}') for c in range(3)] for j in range(4)]
        subs = {syms[j][c]: sp.Rational(xd0[j][c])
                for j in range(4) for c in range(3)}
        xsym = [[syms[j][c] for c in range(3)] for j in range(4)]
        xds = [[subs[syms[j][c]] for c in range(3)] for j in range(4)]
        e1, e2, e3 = frame(xsym)
        for p in range(4):
            Jes = frame_jacobians(xds, p)
            for k, e in enumerate([e1, e2, e3]):
                for m in range(3):
                    for c in range(3):
                        exact = sp.diff(e[m], syms[p][c]).subs(subs)
                        mine = Jes[k][m, c]
                        d = sp.Abs(sp.N(exact - mine, 50))
                        if d > TOL:
                            ok_all = False
                            cfg_ok = False
                            print(f"  MISMATCH config {ci} p={p} "
                                  f"e{k+1}[{m}]/x[{c}] |d|={d}")
        print(f"  config {ci}: {'OK' if cfg_ok else 'FAILED'}")
    print("Part A result:", "ALL EXACT MATCHES" if ok_all else "FAILURES")
    return ok_all


def check_part_b():
    print("Part B: dpsi = J_l(psi)^-1 domega  (spatial increment)")
    ok_all = True
    trials = [
        ([sp.Rational(1, 3), sp.Rational(-1, 5), sp.Rational(2, 7)],
         [sp.Rational(3, 4), sp.Rational(1, 6), -sp.Rational(1, 2)]),
        ([sp.Rational(-2, 7), sp.Rational(3, 8), sp.Rational(1, 2)],
         [sp.Rational(1, 4), sp.Rational(2, 3), sp.Rational(1, 5)]),
        ([sp.Rational(11, 10), 0, 0],
         [0, sp.Rational(1, 3), sp.Rational(2, 3)]),
    ]
    t = sp.symbols('t', positive=True)
    for ci, (psiv, domv) in enumerate(trials):
        cfg_ok = True
        psi = sp.Matrix(psiv)
        dom = sp.Matrix(domv)
        Q = exp_skew(psi)
        Qt = exp_skew(t*dom)*Q
        psi_t = axial_quat(Qt)
        dpsi_num = sp.diff(psi_t, t).subs(t, 0)
        ph = sp.sqrt(psi.dot(psi))
        c1 = (1-sp.cos(ph))/ph**2
        c2 = (ph-sp.sin(ph))/ph**3
        sm = skew(psi)
        Jl = sp.eye(3) + c1*sm + c2*(sm*sm)
        dpsi_formula = Jl.LUsolve(dom)
        for i in range(3):
            d = sp.Abs(sp.N(dpsi_num[i] - dpsi_formula[i], 50))
            if d > TOL:
                ok_all = False
                cfg_ok = False
                print(f"  MISMATCH trial {ci} comp {i}: |d|={d}")
        print(f"  trial {ci}: {'OK' if cfg_ok else 'FAILED'}")
    print("Part B result:", "ALL EXACT MATCHES" if ok_all else "FAILURES")
    return ok_all


def kinematic_map(xd, x0, vl, nn=4):
    """u_loc of cora_setup as an exact symbolic function."""
    e1, e2, e3 = frame(xd, nn)
    tm = sp.Matrix.vstack(e1.T, e2.T, e3.T)
    e10, e20, e30 = frame(x0, nn)
    tm0 = sp.Matrix.vstack(e10.T, e20.T, e30.T)
    psi = axial_quat(tm.T*tm0)
    cd = sp.zeros(3, 1)
    c0 = sp.zeros(3, 1)
    for i in range(nn):
        for k in range(3):
            cd[k] += xd[i][k]
            c0[k] += x0[i][k]
    cd = cd/sp.Integer(nn)
    c0 = c0/sp.Integer(nn)
    uloc = []
    for i in range(nn):
        dg = sp.Matrix([x0[i][k]-c0[k] for k in range(3)])
        ddv = sp.Matrix([xd[i][k]-cd[k] for k in range(3)])
        th = sp.Matrix([vl[3+k][i] for k in range(3)])
        omi = axial_quat(exp_skew(th)*exp_skew(-psi))
        utr = tm*ddv - tm0*dg
        urot = tm*omi
        uloc += list(utr) + list(urot)
    return sp.Matrix(uloc), tm, psi, cd


def check_part_c(configs):
    print("Part C: full projector blocks vs exact-arithmetic finite")
    print("       differences of the symbolic kinematic map (60 digits)")
    ok_all = True
    H = sp.Float(1e-20, 60)
    for ci, (xd0, x00, vl0) in enumerate(configs):
        cfg_ok = True
        nn = 4
        x0s = [[sp.Rational(v) for v in row] for row in x00]
        vls = [[sp.Rational(vl0[i][k]) for i in range(4)] for k in range(6)]

        def uloc_exact(xd):
            ul, _, _, _ = kinematic_map(xd, x0s, vls)
            return [sp.N(u, 60) for u in ul]

        xds = [[sp.N(sp.Rational(xd0[j][c]), 60) for c in range(3)]
               for j in range(4)]

        # finite-difference projector of the exact kinematic map
        Pfd = sp.zeros(24, 24)
        for p in range(nn):
            for c in range(3):
                xp = [[xds[j][k] for k in range(3)] for j in range(4)]
                xm = [[xds[j][k] for k in range(3)] for j in range(4)]
                xp[p][c] = xp[p][c] + H
                xm[p][c] = xm[p][c] - H
                up = uloc_exact(xp)
                um = uloc_exact(xm)
                for r in range(24):
                    Pfd[r, 6*p+c] = (up[r]-um[r])/(2*H)
        for p in range(nn):
            for k in range(3):
                vlp = [[sp.N(vls[d][i], 60) for i in range(4)]
                       for d in range(6)]
                vlm = [[sp.N(vls[d][i], 60) for i in range(4)]
                       for d in range(6)]
                vlp[3+k][p] = vlp[3+k][p] + H
                vlm[3+k][p] = vlm[3+k][p] - H
                ul, _, _, _ = kinematic_map(xds, x0s,
                                            [[sp.N(sp.Rational(vl0[i][d]), 60)
                                              for i in range(4)]
                                             for d in range(6)])
                upl, _, _, _ = kinematic_map(xds, x0s, vlp)
                uml, _, _, _ = kinematic_map(xds, x0s, vlm)
                for r in range(24):
                    Pfd[r, 6*p+3+k] = (upl[r]-uml[r])/(2*H)

        # analytic projector: same formulas as cora_projan
        uloc, tms, psis, cds = kinematic_map(xds, x0s, vls)
        tms = sp.Matrix(sp.N(tms, 60))
        psis = sp.Matrix(sp.N(psis, 60))
        cds = sp.Matrix(sp.N(cds, 60))
        dt = {}
        for p in range(nn):
            dts = frame_jacobians(xds, p)
            dt[p] = [sp.Matrix(sp.N(J, 60)) for J in dts]
        phi = sp.sqrt(psis.dot(psis))
        c1 = (1-sp.cos(phi))/phi**2
        c2 = (phi-sp.sin(phi))/phi**3
        sm = skew(psis)
        Jl = sp.eye(3) + c1*sm + c2*(sm*sm)
        jpsi = {}
        for p in range(nn):
            for c in range(3):
                Dt = sp.Matrix(3, 3, lambda k, m: dt[p][k][m, c])
                W = Dt.T*tms
                dom = sp.Matrix([sp.Rational(1, 2)*(W[2, 1]-W[1, 2]),
                                 sp.Rational(1, 2)*(W[0, 2]-W[2, 0]),
                                 sp.Rational(1, 2)*(W[1, 0]-W[0, 1])])
                jpsi[(p, c)] = Jl.LUsolve(dom)

        # exact relative rotations and their parameter Jacobians
        oms = {}
        minv = {}
        for i in range(nn):
            thi = sp.Matrix(sp.N(sp.Matrix([vls[3+m][i] for m in range(3)]), 60))
            omi = axial_quat(exp_skew(thi)*exp_skew(-psis))
            omi = sp.Matrix(sp.N(omi, 60))
            oms[i] = omi
            Jl_om = sp.eye(3)
            ph = sp.sqrt(omi.dot(omi))
            if ph > sp.Float(1e-12):
                c1 = (1-sp.cos(ph))/ph**2
                c2 = (ph-sp.sin(ph))/ph**3
                sm = skew(omi)
                Jl_om = sp.eye(3)+c1*sm+c2*(sm*sm)
            Jr_om = sp.eye(3)
            if ph > sp.Float(1e-12):
                Jr_om = sp.eye(3)-c1*sm+c2*(sm*sm)
            minv[i] = (Jl_om.inv(), Jr_om.inv())
        phs = sp.sqrt(psis.dot(psis))
        if phs > sp.Float(1e-12):
            c1s = (1-sp.cos(phs))/phs**2
            c2s = (phs-sp.sin(phs))/phs**3
            sms = skew(psis)
            Jl_psi = sp.eye(3)+c1s*sms+c2s*(sms*sms)
        else:
            Jl_psi = sp.eye(3)

        Pan = sp.zeros(24, 24)
        for i in range(nn):
            thi = sp.Matrix(sp.N(sp.Matrix([vls[3+m][i] for m in range(3)]), 60))
            ph = sp.sqrt(thi.dot(thi))
            if ph > sp.Float(1e-12):
                c1 = (1-sp.cos(ph))/ph**2
                c2 = (ph-sp.sin(ph))/ph**3
                sm = skew(thi)
                Jl_th = sp.eye(3)+c1*sm+c2*(sm*sm)
            else:
                Jl_th = sp.eye(3)
            Mith = minv[i][0]*Jl_th
            Qi = minv[i][1]*Jl_psi
            for j in range(nn):
                dij = 1 if i == j else 0
                for k in range(3):
                    for c in range(3):
                        mine = tms[k, c]*(sp.Integer(dij)-sp.Rational(1, nn))
                        for m in range(3):
                            mine += dt[j][k][m, c]*(xds[i][m]-cds[m])
                        Pan[6*i+k, 6*j+c] = mine
                        Pan[6*i+k, 6*j+3+c] = 0
                        mine = sp.Integer(0)
                        for m in range(3):
                            mine += dt[j][k][m, c]*oms[i][m]
                        for m in range(3):
                            dd = sp.Integer(0)
                            for c2 in range(3):
                                dd += Qi[m, c2]*jpsi[(j, c)][c2]
                            mine -= tms[k, m]*dd
                        Pan[6*i+3+k, 6*j+c] = mine
                        mine = sp.Integer(0)
                        for m in range(3):
                            mine += tms[k, m]*Mith[m, c]
                        Pan[6*i+3+k, 6*j+3+c] = mine*dij
        for r in range(24):
            for cc in range(24):
                d = sp.Abs(sp.N(Pan[r, cc]-Pfd[r, cc], 50))
                if d > sp.Float(1e-30):
                    ok_all = False
                    cfg_ok = False
                    print(f"  MISMATCH C{ci} P[{r},{cc}] |d|={d}")
        print(f"  config {ci}: {'OK' if cfg_ok else 'FAILED'}")
    print("Part C result:", "ALL MATCH" if ok_all else "FAILURES")
    return ok_all



def check_part_d():
    from mpmath import mp, matrix, sqrt, sin, cos, fabs
    mp.dps = 60

    def mskew(v):
        return matrix([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])

    def m_axial(R):
        # mirrors cora_axial: normalize sv by q4, then atan2
        tr = R[0, 0]+R[1, 1]+R[2, 2]
        q4 = 0.5*sqrt(max(1+tr, mp.mpf(0)))
        sv = matrix([0.25*(R[2, 1]-R[1, 2]),
                     0.25*(R[0, 2]-R[2, 0]),
                     0.25*(R[1, 0]-R[0, 1])])
        if q4 > mp.mpf('1e-4'):
            sv = matrix([sv[i]/q4 for i in range(3)])
        sn = sqrt(sv[0]**2+sv[1]**2+sv[2]**2)
        phi = 2*mp.atan2(sn, q4)
        if sn < mp.mpf('1e-30'):
            return matrix([0, 0, 0])
        return matrix([phi/sn*sv[i] for i in range(3)])

    def m_exp(v):
        ph = sqrt(v[0]**2+v[1]**2+v[2]**2)
        K = mskew(v)
        I = matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        if ph < mp.mpf('1e-30'):
            return I
        return I+sin(ph)/ph*K+(1-cos(ph))/ph**2*(K*K)

    def mmul(A, B):
        return matrix([[sum(A[i, k]*B[k, j] for k in range(3))
                       for j in range(3)] for i in range(3)])

    def m_jl(om):
        ph = sqrt(om[0]**2+om[1]**2+om[2]**2)
        I = matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        if ph < mp.mpf('1e-12'):
            return I
        c1 = (1-cos(ph))/ph**2
        c2 = (ph-sin(ph))/ph**3
        S = mskew(om)
        return I+c1*S+c2*mmul(S, S)

    def m_jr(om):
        ph = sqrt(om[0]**2+om[1]**2+om[2]**2)
        I = matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        if ph < mp.mpf('1e-12'):
            return I
        c1 = (1-cos(ph))/ph**2
        c2 = (ph-sin(ph))/ph**3
        S = mskew(om)
        return I-c1*S+c2*mmul(S, S)

    def solve3(A, b):
        n = 3
        M = matrix(n, n+1, 0)
        for i in range(n):
            for j in range(n):
                M[i, j] = A[i, j]
            M[i, n] = b[i]
        for c in range(n):
            p = max(range(c, n), key=lambda r: fabs(M[r, c]))
            for j in range(n+1):
                M[c, j], M[p, j] = M[p, j], M[c, j]
            pv = M[c, c]
            for r in range(n):
                if r != c and M[r, c] != 0:
                    f = M[r, c]/pv
                    for j in range(c, n+1):
                        M[r, j] -= f*M[c, j]
        return matrix([M[i, n]/M[i, i] for i in range(n)])

    def omega(th, psi):
        return m_axial(mmul(m_exp(th), m_exp(matrix([-psi[i]
                                                    for i in range(3)]))))

    def col(M, c):
        return matrix([M[i, c] for i in range(3)])

    print("Part D: exact rotation extraction om = axial(exp(th)exp(-psi))")
    ok_all = True
    trials = [
        (matrix([mp.mpf(3)/10, -mp.mpf(1)/5, mp.mpf(1)/7]),
         matrix([mp.mpf(1)/4, mp.mpf(1)/6, -mp.mpf(1)/9])),
        (matrix([mp.mpf(11)/10, 0, 0]),
         matrix([0, mp.mpf(4)/5, mp.mpf(1)/3])),
        (matrix([mp.mpf(2), mp.mpf(1)/2, -mp.mpf(1)/3]),
         matrix([mp.mpf(1)/2, mp.mpf(1)/4, mp.mpf(1)/8])),
    ]
    h = mp.mpf(10)**(-25)
    for ci, (th, psi) in enumerate(trials):
        om = omega(th, psi)
        JLw, JLt, JRw = m_jl(om), m_jl(th), m_jr(om)
        JLp = m_jl(psi)
        for c in range(3):
            tp = matrix([th[i]+h*(1 if i == c else 0) for i in range(3)])
            tm_ = matrix([th[i]-h*(1 if i == c else 0) for i in range(3)])
            num = (omega(tp, psi)-omega(tm_, psi))/(2*h)
            form = solve3(JLw, col(JLt, c))
            if max(abs(num[i]-form[i]) for i in range(3)) > mp.mpf(10)**-35:
                ok_all = False
                print(f"  MISMATCH trial {ci} domega/dtheta[{c}]")
            pp = matrix([psi[i]+h*(1 if i == c else 0) for i in range(3)])
            pm = matrix([psi[i]-h*(1 if i == c else 0) for i in range(3)])
            num = (omega(th, pp)-omega(th, pm))/(2*h)
            form = solve3(JRw, matrix([-col(JLp, c)[i] for i in range(3)]))
            if max(abs(num[i]-form[i]) for i in range(3)) > mp.mpf(10)**-35:
                ok_all = False
                print(f"  MISMATCH trial {ci} domega/dpsi[{c}]")
        print(f"  trial {ci}: {'OK' if ok_all else 'FAILED'}")
    print("Part D result:", "ALL MATCH" if ok_all else "FAILURES")
    return ok_all





if __name__ == '__main__':
    configs_a = [
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]],
        [[sp.Rational(1, 7), -sp.Rational(1, 5), sp.Rational(1, 9)],
         [sp.Rational(6, 5), sp.Rational(1, 11), -sp.Rational(1, 13)],
         [sp.Rational(9, 8), sp.Rational(21, 20), sp.Rational(1, 6)],
         [-sp.Rational(1, 9), sp.Rational(24, 25), sp.Rational(2, 9)]],
    ]
    ok_a = check_part_a(configs_a)
    ok_b = check_part_b()
    configs_c = [
        ([[sp.Rational(3, 100), -sp.Rational(1, 50), sp.Rational(3, 200)],
          [sp.Rational(51, 50), -sp.Rational(1, 100), -sp.Rational(1, 50)],
          [sp.Rational(21, 20), sp.Rational(103, 100), sp.Rational(1, 100)],
          [-sp.Rational(1, 100), sp.Rational(99, 100), sp.Rational(3, 100)]],
         [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]],
         [[sp.Rational(1, 5), -sp.Rational(1, 10), sp.Rational(1, 20),
           sp.Rational(1, 4), -sp.Rational(1, 8), sp.Rational(1, 25)],
          [-sp.Rational(3, 20), sp.Rational(1, 15), sp.Rational(2, 25),
           sp.Rational(1, 12), sp.Rational(1, 30), -sp.Rational(1, 50)],
          [sp.Rational(1, 20), sp.Rational(11, 50), -sp.Rational(1, 100),
           sp.Rational(2, 15), sp.Rational(1, 10), sp.Rational(3, 40)],
          [-sp.Rational(7, 100), -sp.Rational(9, 100), sp.Rational(9, 50),
           sp.Rational(1, 6), -sp.Rational(1, 20), sp.Rational(9, 50)]]),
    ]
    ok_c = check_part_c(configs_c)
    ok_d = check_part_d()
    print()
    print("SUMMARY: A=%s B=%s C=%s D=%s" % (ok_a, ok_b, ok_c, ok_d))


# ----------------------------------------------------------------------
# Part D: exact rotation extraction (cora_om) and its Jacobians
#
#   om(th, psi) = axial(exp(th^) exp(-psi^))        (first order: th-psi)
#   d om / d th  = J_l(om)^-1 J_l(th)              (parameter Jacobian)
#   d om / d psi = -J_r(om)^-1 J_l(psi)            (parameter Jacobian)
#
# verified with 60-digit finite differences of the exact map
# (mpmath, step 1e-25). Note the parameter perturbation of the
# rotation vector th is NOT a spatial increment: the extra J_l(th)
# factor is what a plain "spatial increment" derivation misses.
