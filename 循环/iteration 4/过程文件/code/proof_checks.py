"""Exact (Gaussian-rational) verification of the algebra behind the paper's proofs.
Output: ../results/proof_checks.json (identities, A_1, A_2, Delta_2 for E1-E3, scalar-Sigma exactness,
restoration coefficients d*, eta*, response-bound constant C, the exact value 296/841).

No floating point is used except in the explicitly labelled numerical cross-checks. The response-bound
constant C is computed from its closed form with rigorous rational upper/lower brackets (no grid search).
Every check is registered with checks.Checker; the script exits with status 1 if any check fails.
Route used in the proofs (Appendix A of the paper):
  slow invariant subspace c = sqrt(eps) X a  =>  eps X (B + V X) = V^dag - (i/2) P X,
  A_eff(eps) = B + V X(eps) = sum_n eps^n A_n ,  slow poles = eig(A_eff) exactly.
Everything is expressed through M_k = V P^-k V^dag (rational for all examples):
  Z_{j,0} = -2i M_{j+1},  Z_{j,n} = 2i [ Z_{j+1,n-1} B + sum_{a+b=n-1} Z_{j+1,a} Z_{0,b} ],  A_n = Z_{0,n} (n>=1).
"""
from fractions import Fraction as Fr
import itertools
import json
import os
import random

import math

import numpy as np

from checks import Checker, ensure_dirs

ck = Checker("proof_checks")


# ------------------------------------------------------------ Gaussian rationals
class Q:
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = Fr(re)
        self.im = Fr(im)

    def __add__(s, o):
        o = q_(o); return Q(s.re + o.re, s.im + o.im)
    __radd__ = __add__

    def __sub__(s, o):
        o = q_(o); return Q(s.re - o.re, s.im - o.im)

    def __rsub__(s, o):
        return q_(o) - s

    def __mul__(s, o):
        o = q_(o); return Q(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)
    __rmul__ = __mul__

    def __truediv__(s, o):
        o = q_(o); d = o.re**2 + o.im**2
        return Q((s.re * o.re + s.im * o.im) / d, (s.im * o.re - s.re * o.im) / d)

    def __neg__(s):
        return Q(-s.re, -s.im)

    def conj(s):
        return Q(s.re, -s.im)

    def __eq__(s, o):
        o = q_(o); return s.re == o.re and s.im == o.im

    def __hash__(s):
        return hash((s.re, s.im))

    def iszero(s):
        return s.re == 0 and s.im == 0

    def __complex__(s):
        return complex(float(s.re), float(s.im))

    def __repr__(s):
        return f"({s.re}{'+' if s.im >= 0 else '-'}{abs(s.im)}i)"


def q_(x):
    if isinstance(x, Q):
        return x
    if isinstance(x, complex):
        raise TypeError("no floats in exact checks")
    return Q(x, 0)


I_ = Q(0, 1)


# ------------------------------------------------------------ 2x2 / general matrices
def mat(rows):
    return [[q_(x) for x in r] for r in rows]


def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def msub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), Q()) for j in range(len(B[0]))] for i in range(len(A))]


def msc(c, A):
    c = q_(c); return [[c * x for x in r] for r in A]


def dag(A):
    return [[A[j][i].conj() for j in range(len(A))] for i in range(len(A[0]))]


def eye(n):
    return [[Q(1) if i == j else Q() for j in range(n)] for i in range(n)]


def zeros(n, m=None):
    m = n if m is None else m
    return [[Q() for _ in range(m)] for _ in range(n)]


def tr(A):
    return sum((A[i][i] for i in range(len(A))), Q())


def det2(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def qf(A):
    """q(A) = (tr A)^2/4 - det A ; eigenvalue splitting^2 = 4 q."""
    t = tr(A)
    return t * t / 4 - det2(A)


def inv2(A):
    d = det2(A)
    return [[A[1][1] / d, -A[0][1] / d], [-A[1][0] / d, A[0][0] / d]]


def iszero_m(A):
    return all(x.iszero() for r in A for x in r)


def to_np(A):
    return np.array([[complex(x) for x in r] for r in A])


# ------------------------------------------------------------ model data (exact)
def M_k_from(Vcols_outer, rho, k):
    """M_k = sum_l (1/rho_l^k) * (v_l v_l^dag), given outer products v_l v_l^dag (exact)."""
    out = zeros(2)
    for O, r in zip(Vcols_outer, rho):
        out = madd(out, msc(Fr(1) / (Fr(r) ** k), O))
    return out


def E1(d=Fr(-1), eta=Fr(1)):
    B = mat([[Q(Fr(d) / 2, -(2 + Fr(eta))), 1], [1, Q(-Fr(d) / 2, -(2 - Fr(eta)))]])
    u = mat([[1, 1], [1, 1]])
    outers = [msc(Fr(1, 4), u)]  # v = u/2
    return B, outers, [Fr(1)]


def E2(alpha):
    B = mat([[Q(0, -3), 1], [1, Q(0, -1)]])
    rho = [Fr(1), Fr(alpha)]
    outers = [mat([[Fr(rho[0], 4), 0], [0, 0]]), mat([[0, 0], [0, Fr(rho[1], 4)]])]  # v_l = sqrt(rho_l)/2 e_l
    return B, outers, rho


def E3():
    B = mat([[Q(0, -3), 1], [1, Q(0, -1)]])
    rho = [Fr(1), Fr(2)]
    Pp = mat([[Fr(1, 2), Q(0, Fr(-1, 2))], [Q(0, Fr(1, 2)), Fr(1, 2)]])  # (1, i)(1, i)^dag / 2
    Pm = mat([[Fr(1, 2), Q(0, Fr(1, 2))], [Q(0, Fr(-1, 2)), Fr(1, 2)]])
    outers = [msc(rho[0] / 4, Pp), msc(rho[1] / 4, Pm)]  # c_pm = rho_pm/4
    return B, outers, rho


def derived(B, outers, rho, K):
    Mk = {k: M_k_from(outers, rho, k) for k in range(1, K + 3)}
    S = msc(2, Mk[1]); T = msc(4, Mk[2]); U = msc(8 * I_, Mk[3])
    A0 = msub(B, msc(I_, S))
    z0 = tr(A0) / 2
    N = msub(A0, msc(z0, eye(2)))
    # Riccati recursion for A_n
    Z = {}
    for j in range(K + 2):
        Z[(j, 0)] = msc(-2 * I_, Mk[j + 1])
    for n in range(1, K + 1):
        for j in range(K + 1 - n):
            acc = mmul(Z[(j + 1, n - 1)], B)
            for a in range(n):
                acc = madd(acc, mmul(Z[(j + 1, a)], Z[(0, n - 1 - a)]))
            Z[(j, n)] = msc(2 * I_, acc)
    An = [madd(B, Z[(0, 0)])] + [Z[(0, n)] for n in range(1, K + 1)]
    return dict(S=S, T=T, U=U, A0=A0, z0=z0, N=N, An=An, Mk=Mk)


def series_q(An, K):
    """Coefficients of q(A_eff(eps)) up to eps^K (exact)."""
    # q(A) = tr^2/4 - det ; expand with Cauchy products
    trs = [tr(A) for A in An]
    out = []
    for n in range(K + 1):
        c = Q()
        for a in range(n + 1):
            b = n - a
            c = c + trs[a] * trs[b] / 4
            Aa, Ab = An[a], An[b]
            c = c - (Aa[0][0] * Ab[1][1] - Aa[0][1] * Ab[1][0])
        out.append(c)
    return out


report = {}
random.seed(3)


def rq():
    return Q(Fr(random.randint(-9, 9), random.randint(1, 5)), Fr(random.randint(-9, 9), random.randint(1, 5)))


# ------------------------------------------------------------ item 1a: algebraic identities (exact, random)
ok_det = ok_q = ok_ch = True
for _ in range(300):
    a, b = rq(), rq()
    if b.iszero():
        continue
    s = rq()
    N = msc(s, [[a, b], [-(a * a) / b, -a]])  # traceless, det 0
    Y = [[rq(), rq()], [rq(), rq()]]
    lhs = det2(madd(N, Y)); rhs = -tr(mmul(N, Y)) + det2(Y)
    ok_det &= (lhs == rhs)
    M = [[rq(), rq()], [rq(), rq()]]; E = [[rq(), rq()], [rq(), rq()]]
    NM = msub(M, msc(tr(M) / 2, eye(2)))
    ok_q &= (qf(madd(M, E)) == qf(M) + tr(mmul(NM, E)) + qf(E))
    T = [[rq(), rq()], [rq(), rq()]]
    ok_ch &= (tr(mmul(N, mmul(T, T))) == tr(T) * tr(mmul(N, T)))
ck.true("identity det(N+Y) = -tr(NY) + det Y (300 random exact instances)", ok_det)
ck.true("identity q(M+E) = q(M) + tr(N_M E) + q(E) (300 random exact instances)", ok_q)
ck.true("identity tr(N T^2) = trT tr(NT) (300 random exact instances)", ok_ch)
report["identities"] = {"det(N+Y)=-tr(NY)+detY [N traceless nilpotent]": ok_det,
                        "q(M+E)=q(M)+tr(N_M E)+q(E)": ok_q,
                        "tr(N T^2)=trT tr(NT) [Cayley-Hamilton]": ok_ch}

# ------------------------------------------------------------ item 1b: reduction + series coefficients
K = 4
ex = {"E1": E1(), "E2_alpha2": E2(2), "E2_alpha1": E2(1), "E3": E3()}
ser = {}
for name, (B, outers, rho) in ex.items():
    dd = derived(B, outers, rho, K)
    A0, T, U, N, z0, An = dd["A0"], dd["T"], dd["U"], dd["N"], dd["z0"], dd["An"]
    rec = {}
    rec["A0_is_EP"] = qf(A0).iszero() and not iszero_m(N) and iszero_m(mmul(N, N))
    rec["A1 == T A0"] = An[1] == mmul(T, A0)
    rec["A2 == U A0^2 + T^2 A0"] = An[2] == madd(mmul(U, mmul(A0, A0)), mmul(mmul(T, T), A0))
    qs = series_q(An, K)
    kappa1 = z0 * tr(mmul(N, T))
    trNT = tr(mmul(N, T)); trT = tr(T)
    pred2 = (z0 * z0 * (qf(T) + tr(mmul(N, U))) + z0 * (2 * tr(mmul(N, mmul(T, T))) - trT * trNT / 2)
             + trNT * trNT / 4)
    rec["q0 = 0"] = qs[0].iszero()
    rec["q1 == z0 tr(NT)"] = qs[1] == kappa1
    rec["q2 == formula"] = qs[2] == pred2
    rec["q_coeffs"] = [repr(c) for c in qs]
    rec["D1=4q1"] = repr(4 * qs[1]); rec["D2=4q2"] = repr(4 * qs[2])
    # numerical cross-check: eig(A_eff truncated) vs full-matrix slow roots at r = 1e4
    r = 1e4; eps = 1 / r
    Aeff = sum((to_np(A) * eps**n for n, A in enumerate(An)), np.zeros((2, 2), complex))
    m = len(rho)
    Vn = np.zeros((2, m), complex)
    for l, O in enumerate(outers):
        On = to_np(O)
        # recover v_l from rank-one outer product (up to phase)
        w, vecs = np.linalg.eigh(On)
        Vn[:, l] = vecs[:, -1] * np.sqrt(max(w[-1], 0))
    Afull = np.zeros((2 + m, 2 + m), complex)
    Afull[:2, :2] = to_np(B); Afull[:2, 2:] = np.sqrt(r) * Vn
    Afull[2:, :2] = np.sqrt(r) * Vn.conj().T; Afull[2:, 2:] = np.diag([-0.5j * r * float(x) for x in rho])
    ev = sorted(np.linalg.eigvals(Afull), key=lambda e: abs(e - complex(z0)))[:2]
    ee = np.linalg.eigvals(Aeff)
    rec["max|eig(A_eff,K=4) - slow eig(full)| at r=1e4"] = float(min(
        abs(ev[0] - ee[0]) + abs(ev[1] - ee[1]), abs(ev[0] - ee[1]) + abs(ev[1] - ee[0])))
    for key in ["A0_is_EP", "A1 == T A0", "A2 == U A0^2 + T^2 A0", "q0 = 0", "q1 == z0 tr(NT)", "q2 == formula"]:
        ck.true(f"{name}: {key}", rec[key])
    # at an exact double root (E2_alpha1) numerical eigenvalues are accurate only to ~sqrt(eps_mach*||A||)
    ck.below(f"{name}: eig(A_eff, K=4) vs full-matrix slow eigenvalues at r=1e4",
             rec["max|eig(A_eff,K=4) - slow eig(full)| at r=1e4"], 1e-6 if name == "E2_alpha1" else 1e-8)
    ser[name] = rec
report["reduction_and_series"] = ser

# Theorem 1(ii) for E3: lim r|dz| = sqrt(|D2|) = 5/4 exactly
dd = derived(*E3(), K)
qs = series_q(dd["An"], K)
report["E3_D2"] = repr(4 * qs[2])
report["E3_D2 == -25/16"] = (4 * qs[2]) == Q(Fr(-25, 16))
# E1 second-order coefficient vs numerics
dd = derived(*E1(), K)
qs = series_q(dd["An"], K)
report["E1_D2"] = repr(4 * qs[2])
ck.true("E3: Delta_2 == -25/16", report["E3_D2 == -25/16"])
ck.true("E1: Delta_2 == -102-164i", (4 * qs[2]) == Q(-102, -164))

# ------------------------------------------------------------ item 4: scalar self-energy => exact EP for all eps
dd = derived(*E2(1), 6)
qs = series_q(dd["An"], 6)
Bm = E2(1)[0]
comm = all(iszero_m(msub(mmul(A, Bm), mmul(Bm, A))) for A in dd["An"])
NB = msub(Bm, msc(tr(Bm) / 2, eye(2)))
# A_eff = g(B) = g(lam) I + g'(lam) N_B : nilpotent part coefficient per order
nil_coeffs = []
for A in dd["An"]:
    NA = msub(A, msc(tr(A) / 2, eye(2)))
    # NA should be c * NB
    c = NA[0][1] / NB[0][1]
    nil_coeffs.append((repr(c), iszero_m(msub(NA, msc(c, NB)))))
ck.true("E2(alpha=1): all M_k scalar", all(iszero_m(msub(dd["Mk"][k], msc(dd["Mk"][k][0][0], eye(2)))) for k in dd["Mk"]))
ck.true("E2(alpha=1): q(A_eff) == 0 through eps^6", all(c.iszero() for c in qs))
ck.true("E2(alpha=1): every A_n commutes with B", comm)
ck.true("E2(alpha=1): nilpotent part of every A_n is proportional to N_B", all(ok for _, ok in nil_coeffs))
report["scalar_selfenergy"] = {
    "all M_k scalar": all(iszero_m(msub(dd["Mk"][k], msc(dd["Mk"][k][0][0], eye(2)))) for k in dd["Mk"]),
    "q(A_eff) == 0 through eps^6": all(c.iszero() for c in qs),
    "every A_n commutes with B": comm,
    "nilpotent part of A_n = c_n N_B (c_n, exact)": nil_coeffs,
}

# ------------------------------------------------------------ item 2: restoration branch (exact series)
# unknowns: d = -1 + x, eta = 1 + y with x = a1 e + a2 e^2, y = b1 e + b2 e^2 (real); solve q(A_eff)=0 order by order.
# Build q as polynomial in (e, x, y) up to total degree 3 using exact multivariate expansion.
from collections import defaultdict


def poly_eval_q(e_, x_, y_, K=3):
    """Exact evaluation of truncated q(A_eff) at rational point (for finite-difference-free coefficient extraction)."""
    B, outers, rho = E1(Fr(-1) + x_, Fr(1) + y_)
    dd = derived(B, outers, rho, K)
    qs = series_q(dd["An"], K)
    return sum((qs[n] * (Fr(e_) ** n) for n in range(K + 1)), Q())


# q_n(x,y) (coefficient of eps^n) is a polynomial in (x,y) of degree <= n+2 (B is linear in d, eta and
# A_n has degree <= n in B). Extract its Taylor coefficients exactly by tensor-product interpolation.
GRID = [Fr(k, 3) for k in range(-4, 5)]  # 9 points per axis -> exact up to degree 8


def interp_coeffs(xs, vals):
    """Exact monomial coefficients of the interpolating polynomial through (xs, vals)."""
    n = len(xs)
    rows = [[Q(x ** p) for p in range(n)] for x in xs]
    return solve_exact(rows, vals)


def solve_exact(Arows, b):
    n = len(Arows)
    Mx = [row[:] + [b[i]] for i, row in enumerate(Arows)]
    for cc in range(n):
        pr = next(r for r in range(cc, n) if not Mx[r][cc].iszero())
        Mx[cc], Mx[pr] = Mx[pr], Mx[cc]
        pv = Mx[cc][cc]
        Mx[cc] = [v / pv for v in Mx[cc]]
        for r in range(n):
            if r != cc and not Mx[r][cc].iszero():
                f = Mx[r][cc]
                Mx[r] = [Mx[r][kk] - f * Mx[cc][kk] for kk in range(n + 1)]
    return [Mx[i][n] for i in range(n)]


KQ = 3
table = {}
for x_ in GRID:
    for y_ in GRID:
        B, outers, rho = E1(Fr(-1) + x_, Fr(1) + y_)
        table[(x_, y_)] = series_q(derived(B, outers, rho, KQ)["An"], KQ)
coef = {}
for n in range(KQ + 1):
    # interpolate in x for each y, then in y
    cx = {y_: interp_coeffs(GRID, [table[(x_, y_)][n] for x_ in GRID]) for y_ in GRID}
    for j in range(len(GRID)):
        cy = interp_coeffs(GRID, [cx[y_][j] for y_ in GRID])
        for k in range(len(GRID)):
            if not cy[k].iszero():
                coef[(n, j, k)] = cy[k]
# (i) degree bound: no monomial of total degree > n+2 in the coefficient of eps^n
degree_ok = all(j + k <= n + 2 for (n, j, k) in coef)


# (ii) independent validation: evaluate the exact q-series at off-grid rational points and compare with
# the reconstructed polynomials (exact equality required)
def poly_from_coef(n, x_, y_):
    return sum((cval * (x_ ** j) * (y_ ** k) for (nn, j, k), cval in coef.items() if nn == n), Q())


TEST_PTS = [(Fr(1, 7), Fr(-2, 5)), (Fr(3, 11), Fr(5, 13)), (Fr(-5, 6), Fr(1, 9)), (Fr(2, 1), Fr(-3, 2))]
offgrid_ok = True
for x_, y_ in TEST_PTS:
    B, outers, rho = E1(Fr(-1) + x_, Fr(1) + y_)
    qs_t = series_q(derived(B, outers, rho, KQ)["An"], KQ)
    for n in range(KQ + 1):
        offgrid_ok &= (qs_t[n] == poly_from_coef(n, x_, y_))
ck.true("restoration: interpolated q_n(x,y) respect the degree bound j+k <= n+2", degree_ok)
ck.true("restoration: interpolated q_n(x,y) reproduce the exact series at 4 off-grid points", offgrid_ok)
# order-by-order solve: q(e, a1 e + a2 e^2, b1 e + b2 e^2) = 0, real unknowns
c = lambda i, j, k: coef.get((i, j, k), Q())
# order 1: c100 + c010 a1 + c001 b1 = 0
Jre = [[c(0, 1, 0).re, c(0, 0, 1).re], [c(0, 1, 0).im, c(0, 0, 1).im]]
detJ = Jre[0][0] * Jre[1][1] - Jre[0][1] * Jre[1][0]


def solve2(rhs_c):
    r1, r2 = -rhs_c.re, -rhs_c.im
    a = (r1 * Jre[1][1] - Jre[0][1] * r2) / detJ
    b = (Jre[0][0] * r2 - Jre[1][0] * r1) / detJ
    return a, b


a1, b1 = solve2(c(1, 0, 0))
# order 2: c010 a2 + c001 b2 + [c200 + c110 a1 + c101 b1 + c020 a1^2 + c011 a1 b1 + c002 b1^2] = 0
r2 = (c(2, 0, 0) + c(1, 1, 0) * a1 + c(1, 0, 1) * b1 + c(0, 2, 0) * a1 * a1 + c(0, 1, 1) * a1 * b1
      + c(0, 0, 2) * b1 * b1)
a2, b2 = solve2(r2)
ck.true("restoration: real Jacobian det == -5/2", detJ == Fr(-5, 2))
ck.true("restoration: d* = -1 - 5 eps - 61/2 eps^2", (a1, a2) == (Fr(-5), Fr(-61, 2)))
ck.true("restoration: eta* = 1 + 0 eps + 1/2 eps^2", (b1, b2) == (Fr(0), Fr(1, 2)))
report["restoration"] = {
    "degree_bound_respected": degree_ok,
    "reconstruction_exact_at_offgrid_points": {"points": [[str(a), str(b)] for a, b in TEST_PTS], "passed": offgrid_ok},
    "dq/dd at EP": repr(c(0, 1, 0)), "dq/deta at EP": repr(c(0, 0, 1)),
    "real Jacobian det (IFT)": str(detJ),
    "d* = -1 + a1 eps + a2 eps^2": [str(a1), str(a2)],
    "eta* = 1 + b1 eps + b2 eps^2": [str(b1), str(b2)],
}

# ------------------------------------------------------------ item 5: conventions vs phase 1
J, k, g, delta = Fr(1), Fr(1), Fr(1, 2), Fr(-1)
Hc = mat([[Q(delta / 2, -(k + 2 * J + g)), Q(J, -g)], [Q(J, -g), Q(-delta / 2, -(k + g))]])
dd = derived(*E1(), 1)
ck.true("conventions: A0(E1) == phase-1 H_c", dd["A0"] == Hc)
ck.true("conventions: S == gamma u u^dag", dd["S"] == msc(g, mat([[1, 1], [1, 1]])))
report["conventions"] = {
    "A0(E1, d=-1, eta=1) == phase-1 H_c(J=k=1, gamma=1/2, delta=-1)": dd["A0"] == Hc,
    "S == gamma * u u^dag with gamma=1/2 (common jump sqrt(2 gamma)(a1+a2))": dd["S"] == msc(g, mat([[1, 1], [1, 1]])),
    "local amplitude losses (2+eta, 2-eta) == (k+2J, k)": (Fr(3), Fr(1)) == (k + 2 * J, k),
    "aux: amplitude decay r/2 <-> energy rate kappa'=r ; coupling sqrt(r)/2 == J'": True,
}

# ------------------------------------------------------------ item 3: response bound (rigorous constant for E1)
# Closed form (Appendix A): C = 4||V||^2 (R + d_min) / (rho_min^2 d_min^2), R = ||B||_2 + 2||V||^2/rho_min,
# because |w| b(w)^2 is nondecreasing on [0, R+d_min] and decreasing beyond. ||B||_2^2 = lambda_max(B^dag B)
# = (t + sqrt(t^2 - 4 det))/2 with t, det exact rationals; square roots are bracketed rigorously with
# rational bounds (integer square roots), giving C_lower <= C <= C_upper. No frequency grid is used.
def sqrt_bracket(x, digits=30):
    """Rational lo <= sqrt(x) <= hi for a nonnegative Fraction x, width 10^-digits."""
    sc = 10 ** digits
    n = x.numerator * sc * sc // x.denominator  # floor(x * sc^2)
    lo = math.isqrt(n)
    hi = lo + 1 if lo * lo < x * sc * sc else lo
    if Fr(hi, 1) ** 2 < x * sc * sc:
        hi += 1
    return Fr(lo, sc), Fr(hi, sc)


B1 = E1()[0]
BB = mmul(dag(B1), B1)
tBB, dBB = tr(BB).re, det2(BB).re  # Hermitian: real
disc_lo, disc_hi = sqrt_bracket(tBB * tBB - 4 * dBB)
lam_lo, lam_hi = (tBB + disc_lo) / 2, (tBB + disc_hi) / 2
nB_lo, nB_hi = sqrt_bracket(lam_lo)[0], sqrt_bracket(lam_hi)[1]
V2_, dmin_, rho_min_ = Fr(1, 2), Fr(1), Fr(1)  # ||V||^2 = |(1,1)/2|^2 = 1/2 ; D = diag(3,1) ; rho = 1
R_lo, R_hi = nB_lo + 2 * V2_ / rho_min_, nB_hi + 2 * V2_ / rho_min_
C_lo = 4 * V2_ * (R_lo + dmin_) / (rho_min_ ** 2 * dmin_ ** 2)
C_hi = 4 * V2_ * (R_hi + dmin_) / (rho_min_ ** 2 * dmin_ ** 2)
ck.true("response bound: C bracket width < 1e-20", C_hi - C_lo < Fr(1, 10 ** 20))
ck.true("response bound: C_upper <= 10.549 (value quoted in the paper)", C_hi <= Fr(10549, 1000))
ck.true("response bound: C_lower >= 10.548 (paper's 10.549 is a correct 4-digit rounding)", C_lo >= Fr(10548, 1000))
ck.true("response bound: numerical r*sup = 0.560 lies below C", Fr(560, 1000) <= C_lo)
report["response_bound"] = {
    "formula": "C = 4||V||^2 (R + d_min) / (rho_min^2 d_min^2), R = ||B||_2 + 2||V||^2/rho_min (closed form, no grid)",
    "||B||_2 bracket": [f"{float(nB_lo):.15f}", f"{float(nB_hi):.15f}"],
    "C rigorous lower bound": f"{float(C_lo):.12f}",
    "C rigorous upper bound": f"{float(C_hi):.12f}",
    "numerical r*sup (from verify_all)": 0.560,
}
# exact first-order coefficient at w=1: || 1 * chi T chi ||_2 ^2 eigen of M^dag M
dd = derived(*E1(), 1)
chi = inv2(msub(eye(2), dd["A0"]))
Mw = mmul(chi, mmul(dd["T"], chi))
G = mmul(dag(Mw), Mw)
# largest eigenvalue of Hermitian 2x2 G: (t + sqrt(t^2 - 4 det))/2 ; compare with (296/841)^2
t = tr(G).re; dt = det2(G).re
target = Fr(296, 841) ** 2
# check target is root of x^2 - t x + det = 0
report["omega=1 first-order coefficient == 296/841 exactly"] = (target * target - t * target + dt) == 0
ck.true("omega=1: first-order response coefficient == 296/841 exactly", report["omega=1 first-order coefficient == 296/841 exactly"])

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
ensure_dirs(RES)
ck.finish(report)
out_path = os.path.join(RES, "proof_checks.json")
with open(out_path, "w") as fh:
    json.dump(report, fh, indent=1, default=str)
print(json.dumps(report, indent=1, default=str))
ck.exit()
