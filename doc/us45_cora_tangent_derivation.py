"""Symbolic verification of the ANALYTIC consistent tangent
(cora_tangenta).

Replaces the element-level finite difference tangent (cora_tangent,
~49 kinematic evaluations per element per assembly) with the exact
analytic linearization

    K = P^T (K_loc + K_geo) P + H ,
    H(a,b) = sum_c r_c d2u_loc_c / dq_a dq_b ,   r = K_loc u_loc + f_geo ,

whose building blocks are verified here:

  Block 1: directional derivative of the SO(3) Jacobian,
          dJ_sl(x).v  (left/right, closed form with the derivatives
          of the coefficient functions c1, c2).

  Block 2: Hessian of the normalization map e = n/|n|,
          d2e(a,b) = A n''(a,b)
                     - [de(b)(e.dn(a)) + e(de(b).dn(a))]/|n|
                     - (e.dn(b)) de(a)/|n| ,   A = (I - e e^T)/|n|
          (basis of the triad second derivatives d2tm of
          cora_triadd, together with the constant second
          derivative of the quadratic normal direction and the
          cross products of e2 = e3 x e1).

  Block 3: second derivatives of the exact rotation extraction
          om = axial(exp(th^) A), A constant w.r.t. th:
            ni  = dom/dth      = J_l(om)^-1 J_l(th)
            dni = d2om/dth dth = ali (dJ_l(th).e_d)
                                  - ali (dJ_l(om).ni_d) ni
          (verified numerically against finite differences;
          the fully symbolic form is intractable).

  Block 4: local geometric stiffness of the Green-Lagrange
          membrane correction,
            K_geo = d f_geo / d u_loc
                  = int [ B^T dm (1/2 amat^T G)
                    + G^T (1/2 W G + 1/2 amat dm B
                           + 1/4 amat dm amat^T G) ] dA ,
          with amat = dq/dg and W(k,l) = sum_j d amat(k,j)/dg_l fn_j.
          K_geo is symmetric (f_geo is an exact energy gradient for
          symmetric dm).

The Fortran implementation is validated against the reference FD
tangent (cora_tangent) in the standalone driver: relative agreement
~1e-9 over rotations up to 3.85 rad, both the total formulation and
the updated-Lagrangian mode (with stored nodal rotations), on unit
square elements and on real warped/rotated element states; the
assembled tangent is symmetric to machine precision.
"""

import sympy as sp
import numpy as np

TOL_FD = 1e-6

ok_all = True


def skew(w):
    return sp.Matrix([[0, -w[2], w[1]],
                      [w[2], 0, -w[0]],
                      [-w[1], w[0], 0]])


def Jsl(x, sl):
    ph = sp.sqrt(x.dot(x))
    c1 = (1 - sp.cos(ph)) / ph**2
    c2 = (ph - sp.sin(ph)) / ph**3
    return sp.eye(3) * (1 - c2 * ph**2) + c2 * (x * x.T) \
        + sl * c1 * skew(x)


def dJsl_hand(x, v, sl):
    """closed form of dJ_sl(x).v (cora_djac)"""
    ph = sp.sqrt(x.dot(x))
    xv = x.dot(v)
    c1 = (1 - sp.cos(ph)) / ph**2
    c2 = (ph - sp.sin(ph)) / ph**3
    c1p = sp.sin(ph) / ph**2 - 2 * (1 - sp.cos(ph)) / ph**3
    c2p = (1 - sp.cos(ph)) / ph**3 - 3 * (ph - sp.sin(ph)) / ph**4
    dphi = xv / ph
    dc1 = c1p * dphi
    dc2 = c2p * dphi
    return (-(dc2 * ph**2 + c2 * 2 * ph * dphi)) * sp.eye(3) \
        + dc2 * (x * x.T) + c2 * (v * x.T + x * v.T) \
        + sl * (dc1 * skew(x) + c1 * skew(v))


def check_block1():
    """dJ_sl(x).v - exact symbolic identity"""
    xs = sp.Matrix(sp.symbols('x1 x2 x3', real=True))
    vs = sp.Matrix(sp.symbols('v1 v2 v3', real=True))
    ok = True
    for sl in (+1, -1):
        J = Jsl(xs, sl)
        dJ = sp.zeros(3, 3)
        for j in range(3):
            dJ += vs[j] * sp.diff(J, xs[j])
        ok &= sp.simplify(dJ - dJsl_hand(xs, vs, sl)) == sp.zeros(3, 3)
    print("block 1 (dJ_sl.v, closed form):", "OK" if ok else "FAIL")
    return ok


def check_block2():
    """Hessian of the normalization map - symmetry and the
    single-direction Taylor identity (these two pin the bilinear
    form); numeric evaluation at random points."""
    n = sp.Matrix(sp.symbols('n1 n2 n3', real=True))
    nu = sp.sqrt(n.dot(n))
    e = n / nu
    da = sp.Matrix(sp.symbols('da1 da2 da3', real=True))
    db = sp.Matrix(sp.symbols('db1 db2 db3', real=True))
    q = sp.Matrix(sp.symbols('q1 q2 q3', real=True))  # n''(a,b)
    A = (sp.eye(3) - e * e.T) / nu

    def handf(dav, dbv, qv):
        return A * qv \
            - (A * dbv * (e.dot(dav))
               + e * ((A * dbv).dot(dav))) / nu \
            - (e.dot(dbv)) * (A * dav) / nu

    import random
    random.seed(42)
    ident = True
    for trial in range(6):
        alls = set()
        for i in range(3):
            alls |= handf(da, db, q)[i].free_symbols
        subs = {yy: random.uniform(-2, 2) for yy in alls}
        swap = {}
        for k in range(3):
            swap[da[k]] = db[k]
            swap[db[k]] = da[k]
        for i in range(3):
            hb = handf(da, db, q)[i].subs(swap, simultaneous=True)
            v1 = float(handf(da, db, q)[i].evalf(subs=subs))
            v2 = float(hb.evalf(subs=subs))
            if abs(v1 - v2) > 1e-11 * (1 + abs(v1)):
                ident = False
    eps = sp.symbols('eps', positive=True)
    n_a = n + eps * da + eps**2 * q / 2
    e_a = n_a / sp.sqrt(n_a.dot(n_a))
    for trial in range(5):
        subs = {}
        for yy in list((e_a[0] - e[0]).free_symbols):
            if yy != eps:
                subs[yy] = random.uniform(-2, 2)
        for i in range(3):
            lim = sp.limit((e_a[i] - e[i] - eps * (A * da)[i])
                           / eps**2, eps, 0)
            haa = handf(da, da, q)[i]
            d = float((2 * lim - haa).evalf(subs=subs))
            if abs(d) > 1e-9 * (1 + abs(float(haa.evalf(subs=subs)))):
                ident = False
    print("block 2 (normalization Hessian):",
          "OK" if ident else "FAIL")
    return ident


def rodrigues(t):
    ph = np.linalg.norm(t)
    if ph < 1e-14:
        sa, cb = 1.0, 0.5
    else:
        sa, cb = np.sin(ph) / ph, (1 - np.cos(ph)) / ph**2
    K = skewnp(t)
    return np.eye(3) + sa * K + cb * K @ K


def skewnp(w):
    return np.array([[0, -w[2], w[1]],
                     [w[2], 0, -w[0]],
                     [-w[1], w[0], 0]])


def axialnp(R):
    tr = R.trace()
    q4 = np.sqrt(max(1.0 + tr, 0.0) / 4)
    sv = np.array([(R[2, 1] - R[1, 2]),
                   (R[0, 2] - R[2, 0]),
                   (R[1, 0] - R[0, 1])]) / (4 * q4)
    sn = np.linalg.norm(sv)
    phi = 2 * np.arctan2(sn, q4)
    if sn < 1e-12:
        return np.zeros(3)
    return phi / sn * sv


def Jlnp(t):
    ph = np.linalg.norm(t)
    if ph < 1e-12:
        c1, c2 = 0.5, 1.0 / 6.0
    else:
        c1 = (1 - np.cos(ph)) / ph**2
        c2 = (ph - np.sin(ph)) / ph**3
    return (1 - c2 * ph**2) * np.eye(3) + c2 * np.outer(t, t) \
        + c1 * skewnp(t)


def check_block3():
    """ni and dni of the rotation extraction, numeric FD check"""
    rng = np.random.default_rng(7)
    worst_ni = worst_dni = 0.0
    for trial in range(30):
        Am = rodrigues(rng.uniform(-2, 2, 3))
        th = rng.uniform(-2.5, 2.5, 3)

        def omf(t):
            return axialnp(rodrigues(t) @ Am)

        om = omf(th)
        h = 1e-6
        ali = np.linalg.inv(Jlnp(om))
        ni = ali @ Jlnp(th)
        for c in range(3):
            tp = th.copy(); tp[c] += h
            tm = th.copy(); tm[c] -= h
            Jfd = (omf(tp) - omf(tm)) / (2 * h)
            worst_ni = max(worst_ni, np.abs(ni[:, c] - Jfd).max())
            nip = np.linalg.inv(Jlnp(omf(tp))) @ Jlnp(tp)
            nim = np.linalg.inv(Jlnp(omf(tm))) @ Jlnp(tm)
            dnifd = (nip - nim) / (2 * h)
            ec = np.zeros(3); ec[c] = 1.0
            hand = ali @ (dJlnp(th, ec)
                          - dJlnp(om, ni[:, c]) @ ni)
            worst_dni = max(worst_dni,
                            np.abs(hand - dnifd).max())
    ok = worst_ni < 1e-6 and worst_dni < 1e-5
    print(f"block 3 (ni/dni, numeric FD): ni max err="
          f"{worst_ni:.2e}  dni max err={worst_dni:.2e}")
    return ok


def dJlnp(t, v):
    """numeric counterpart of cora_djac (trig branch)"""
    ph = np.linalg.norm(t)
    xv = t @ v
    c1 = (1 - np.cos(ph)) / ph**2
    c2 = (ph - np.sin(ph)) / ph**3
    c1p = np.sin(ph) / ph**2 - 2 * (1 - np.cos(ph)) / ph**3
    c2p = (1 - np.cos(ph)) / ph**3 - 3 * (ph - np.sin(ph)) / ph**4
    dphi = xv / ph
    dc1, dc2 = c1p * dphi, c2p * dphi
    return (-(dc2 * ph**2 + c2 * 2 * ph * dphi)) * np.eye(3) \
        + dc2 * np.outer(t, t) \
        + c2 * (np.outer(v, t) + np.outer(t, v)) \
        + dc1 * skewnp(t) + c1 * skewnp(v)


def check_block4():
    """K_geo hand form vs numeric FD of f_geo"""
    rng = np.random.default_rng(11)
    worst = worst_sym = 0.0
    for trial in range(10):
        G = rng.normal(size=(6, 24))
        B = rng.normal(size=(3, 24))
        tmp = rng.normal(size=(3, 3))
        dm = 0.5 * (tmp + tmp.T)  # dm must be symmetric
        uv = rng.normal(size=24) * 0.3
        h = 1e-6

        def fgeo(u):
            g = G @ u
            ee = B @ u
            qv = np.array([g[0]**2 + g[2]**2 + g[4]**2,
                           g[1]**2 + g[3]**2 + g[5]**2,
                           g[0]*g[1] + g[2]*g[3] + g[4]*g[5]])
            fn = dm @ (ee + 0.5 * qv)
            amat = amat_of(g)
            return B.T @ dm @ (0.5 * qv) \
                + G.T @ (0.5 * amat @ fn)

        def amat_of(g):
            a = np.zeros((6, 3))
            a[0, 0] = 2*g[0]; a[2, 0] = 2*g[2]; a[4, 0] = 2*g[4]
            a[1, 1] = 2*g[1]; a[3, 1] = 2*g[3]; a[5, 1] = 2*g[5]
            a[0, 2] = g[1]; a[1, 2] = g[0]; a[2, 2] = g[3]
            a[3, 2] = g[2]; a[4, 2] = g[5]; a[5, 2] = g[4]
            return a

        g = G @ uv
        ee = B @ uv
        qv = np.array([g[0]**2 + g[2]**2 + g[4]**2,
                       g[1]**2 + g[3]**2 + g[5]**2,
                       g[0]*g[1] + g[2]*g[3] + g[4]*g[5]])
        fn = dm @ (ee + 0.5 * qv)
        amat = amat_of(g)
        W = np.zeros((6, 6))
        W[0, 0] = 2*fn[0]; W[2, 2] = 2*fn[0]; W[4, 4] = 2*fn[0]
        W[1, 1] = 2*fn[1]; W[3, 3] = 2*fn[1]; W[5, 5] = 2*fn[1]
        W[0, 1] = fn[2]; W[1, 0] = fn[2]
        W[2, 3] = fn[2]; W[3, 2] = fn[2]
        W[4, 5] = fn[2]; W[5, 4] = fn[2]
        Kh = B.T @ dm @ (0.5 * amat.T @ G) \
            + G.T @ (0.5 * W @ G + 0.5 * amat @ dm @ B
                     + 0.25 * amat @ dm @ amat.T @ G)
        Kfd = np.zeros((24, 24))
        for c in range(24):
            up = uv.copy(); up[c] += h
            um = uv.copy(); um[c] -= h
            Kfd[:, c] = (fgeo(up) - fgeo(um)) / (2 * h)
        worst = max(worst, np.abs(Kfd - Kh).max()
                    / max(1.0, np.abs(Kfd).max()))
        worst_sym = max(worst_sym, np.abs(Kh - Kh.T).max()
                        / max(1.0, np.abs(Kh).max()))
    ok = worst < 1e-6 and worst_sym < 1e-12
    print(f"block 4 (K_geo, numeric FD): max rel err={worst:.2e}"
          f"  asym={worst_sym:.2e}")
    return ok


if __name__ == "__main__":
    ok_all = check_block1()
    ok_all &= check_block2()
    ok_all &= check_block3()
    ok_all &= check_block4()
    print("ALL CHECKS:", "OK" if ok_all else "FAIL")
    raise SystemExit(0 if ok_all else 1)
