"""Checks for the extensions added in revision 2.

  X1  N-mode generalization: kappa_1 = z0 * y^dag T x (Jordan-normalized chain), 3-mode example.
  X2  Uniform crossover near kappa_1 = 0: (z+-z-)^2 = 4 kappa_1 eps + Delta_2 eps^2 + O(eps^3) uniformly
      along a one-parameter family whose kappa_1 crosses zero at fixed Markov generator.
  X3  Sensing near the restored EP (E1): square-root response to a detuning perturbation survives,
      with a responsivity that differs from the Markov one by O(1/r).
  X4  Platform numbers: exact vs asymptotic splitting and EP shift at r = kappa_a / J.
  X5  Anti-PT symmetry G A_r G^-1 = -conj(A_r) of the theta family and the exact finite-r EPs (Proposition 3).
Writes ../results/extensions.json and ../figures/fig3_crossover_sensing.{pdf,png} (paper Fig. 3);
also the numbers of Table I, Eq. (nmode) check, and Secs. V and VII.
Run:  cd code && MPLCONFIGDIR=.mpl python3 extensions.py
"""
import json
import os

import numpy as np

from fbep import common_aux, sx
from checks import Checker, ensure_dirs

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures")
ensure_dirs(RES, FIG)
ck = Checker("extensions")
out = {}


def cplx(z):
    return [float(np.real(z)), float(np.imag(z))]


def full(B, V, rho, r):
    n, m = V.shape
    A = np.zeros((n + m, n + m), complex)
    A[:n, :n] = B
    A[:n, n:] = np.sqrt(r) * V
    A[n:, :n] = np.sqrt(r) * V.conj().T
    A[n:, n:] = np.diag(-0.5j * r * np.asarray(rho))
    return A


def slow_pair(B, V, rho, r, z0):
    ev = np.linalg.eigvals(full(B, V, rho, r))
    ev = ev[np.argsort(abs(ev - z0))][:2]
    return ev


def moments(V, rho):
    P1 = np.diag(1 / np.asarray(rho))
    S = 2 * V @ P1 @ V.conj().T
    T = 4 * V @ P1 @ P1 @ V.conj().T
    U = 8j * V @ P1 @ P1 @ P1 @ V.conj().T
    return S, T, U


# ------------------------------------------------------------ X1: three system modes
rng = np.random.default_rng(7)
X = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
W, _ = np.linalg.qr(X)                      # unitary
z0, z1 = 0.3 - 5.0j, -0.8 - 6.0j
J = np.array([[z0, 1, 0], [0, z0, 0], [0, 0, z1]], complex)
A0 = W @ J @ W.conj().T                     # Markov generator with an EP2 at z0
V3 = 0.4 * (rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2)))
rho3 = np.array([1.0, 1.7])
S3, T3, _ = moments(V3, rho3)
B3 = A0 + 1j * S3                           # so that B - iS = A0
x = W[:, 0]                                 # right eigenvector
y = W[:, 1]                                 # left vector with N = x y^dag on the Jordan block
kap = z0 * (y.conj() @ T3 @ x)
passive = float(np.linalg.eigvalsh(-(B3 - B3.conj().T) / 2j).min())
rows = []
for r in [1e3, 1e4, 1e5, 1e6]:
    zp, zm = slow_pair(B3, V3, rho3, r, z0)
    rows.append({"r": r, "r*Delta": cplx(r * (zp - zm) ** 2)})
out["X1_three_mode"] = {"4*kappa_1 predicted": cplx(4 * kap), "rows": rows,
                        "min eig of -Im B (passivity)": passive}

# ------------------------------------------------------------ X2: crossover family
Bf = sx - 1j * np.diag([3.0, 1.0])
rhof = np.array([1.0, 2.0])


def family(theta):
    u1 = np.array([np.cos(theta), 1j * np.sin(theta)])
    u2 = np.array([1j * np.sin(theta), np.cos(theta)])
    V = np.column_stack([np.sqrt(rhof[0] / 4) * u1, np.sqrt(rhof[1] / 4) * u2])
    return V


def qf(M):
    return np.trace(M) ** 2 / 4 - np.linalg.det(M)


def coeffs(V):
    S, T, U = moments(V, rhof)
    A0 = Bf - 1j * S
    zz = np.trace(A0) / 2
    N = A0 - zz * np.eye(2)
    k1 = zz * np.trace(N @ T)
    d2 = 4 * (zz**2 * (qf(T) + np.trace(N @ U))
              + zz * (2 * np.trace(N @ T @ T) - 0.5 * np.trace(T) * np.trace(N @ T))
              + 0.25 * np.trace(N @ T) ** 2)
    return zz, N, k1, d2, abs(qf(A0))


thetas = np.linspace(np.pi / 4 - 0.15, np.pi / 4 + 0.15, 61)
cross = {"theta": thetas.tolist(), "kappa1": [], "Delta2": [], "markov_q": []}
unif = {}
for r in [1e2, 1e3, 1e4]:
    errs, scal = [], []
    for th in thetas:
        V = family(th)
        zz, N, k1, d2, mq = coeffs(V)
        zp, zm = slow_pair(Bf, V, rhof, r, zz)
        exact = r**2 * (zp - zm) ** 2
        errs.append(abs(exact - (4 * k1 * r + d2)))
        scal.append(cplx(exact))
        if r == 1e2:
            cross["kappa1"].append(cplx(k1)); cross["Delta2"].append(cplx(d2)); cross["markov_q"].append(mq)
    unif[str(r)] = {"sup_theta |r^2 Delta - 4 k1 r - D2|": float(max(errs)),
                    "times r": float(max(errs) * r), "r^2 Delta": scal}
out["X2_crossover"] = {"family": cross, "uniformity": unif}

# ------------------------------------------------------------ X3: sensing near restored EP (E1)


def ep_residual(xv, r):
    zr, zi, d, eta = xv
    mm = common_aux(d, eta)
    z = zr + 1j * zi
    f, fp = mm.F(z, r), mm.dF(z, r)
    return np.array([f.real, f.imag, fp.real, fp.imag])


def solve_ep(r, x0):
    xv = np.array(x0, float)
    for _ in range(80):
        f0 = ep_residual(xv, r)
        Jm = np.zeros((4, 4))
        for j in range(4):
            h_ = 1e-7 * max(1, abs(xv[j]))
            xp = xv.copy(); xp[j] += h_
            xm = xv.copy(); xm[j] -= h_
            Jm[:, j] = (ep_residual(xp, r) - ep_residual(xm, r)) / (2 * h_)
        dx = np.linalg.solve(Jm, -f0)
        xv = xv + dx
        if np.linalg.norm(dx) < 1e-15:
            break
    res = float(np.linalg.norm(ep_residual(xv, r)))
    if res > 1e-10:
        raise RuntimeError(f"EP restoration did not converge at r={r}: residual {res:.2e}")
    return xv


def e1_pair(d, eta, r):
    mm = common_aux(d, eta)
    return slow_pair(mm.B, mm.V, mm.rho, r, -2.5j)


# Markov responsivity: Delta_inf(delta) = 4 q(A0(d=-1+delta)), linear coefficient
def markov_delta(delta):
    mm = common_aux(-1 + delta, 1.0)
    return 4 * mm.q()


hd = 1e-6
s_inf = (markov_delta(hd) - markov_delta(-hd)) / (2 * hd)
sens = {"s_inf (dDelta/ddelta, Markov)": cplx(s_inf), "rows": []}
deltas = np.logspace(-8, -3, 11)
curves = {}
for r in [30.0, 1e2, 1e3, 1e4]:
    xv = solve_ep(r, [0.0, -2.5, -1 - 5 / r, 1.0])
    dstar, estar = xv[2], xv[3]
    vals = []
    for dl in deltas:
        zp, zm = e1_pair(dstar + dl, estar, r)
        vals.append(abs(zp - zm))
    vals = np.array(vals)
    slope = np.polyfit(np.log(deltas[:6]), np.log(vals[:6]), 1)[0]
    zp, zm = e1_pair(dstar + 1e-8, estar, r)
    s_r = (zp - zm) ** 2 / 1e-8
    sens["rows"].append({"r": r, "d*": float(dstar), "eta*": float(estar), "loglog slope": float(slope),
                         "s_r": cplx(s_r), "r*|s_r/s_inf - 1|": float(r * abs(s_r / s_inf - 1))})
    curves[r] = vals
# unrestored operation at the Markov EP point: floor set by the r^{-1/2} splitting
floor = {}
for r in [1e2, 1e3, 1e4]:
    floor[r] = np.array([abs(np.subtract(*e1_pair(-1 + dl, 1.0, r))) for dl in deltas])
out["X3_sensing"] = sens

# ------------------------------------------------------------ X4: platform numbers (E1 geometry)
plat = []
for r in [10.0, 30.0, 100.0, 300.0, 1000.0]:
    zp, zm = e1_pair(-1.0, 1.0, r)
    xv = solve_ep(r, [0.0, -2.5, -1 - 5 / r, 1.0])
    plat.append({"r": r, "split exact |z+-z-|/J": float(abs(zp - zm)),
                 "split asymptotic": float(np.sqrt(abs(-10 - 20j) / r)),
                 "EP shift exact (d*+1)": float(xv[2] + 1), "EP shift asymptotic": -5 / r - 30.5 / r**2,
                 "eta*-1 exact": float(xv[3] - 1)})
out["X4_platform_table"] = plat

with open(os.path.join(RES, "extensions.json"), "w") as f:
    json.dump(out, f, indent=1)

# ------------------------------------------------------------ figure
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6})
fig, ax = plt.subplots(1, 2, figsize=(6.8, 2.5))
k1 = np.array([complex(*c) for c in cross["kappa1"]])
d2 = np.array([complex(*c) for c in cross["Delta2"]])
for r, mk, c in [(1e2, "o", "C0"), (1e3, "s", "C1"), (1e4, "^", "C2")]:
    xs, ys = [], []
    for th in np.pi / 4 + np.linspace(-10 / r, 10 / r, 41):
        V = family(th)
        zz, N, kk, dd, _ = coeffs(V)
        zp, zm = slow_pair(Bf, V, rhof, r, zz)
        xs.append((4 * kk * r / dd).real)
        ys.append(r * abs(zp - zm) / np.sqrt(abs(dd)))
    ax[0].plot(xs, ys, mk, ms=2.2, mfc="none", color=c, label=f"exact, $r=10^{int(np.log10(r))}$")
xx = np.linspace(-60, 60, 2001)
ax[0].plot(xx, np.sqrt(abs(1 + xx)), "k-", lw=0.7, label=r"$\sqrt{|1+x|}$")
ax[0].set_xlim(-60, 60)
ax[0].set_yscale("log")
ax[0].set_xlabel(r"$x=4\kappa_1 r/\Delta_2$")
ax[0].set_ylabel(r"$r\,|z_+-z_-|/|\Delta_2|^{1/2}$")
ax[0].legend(frameon=False, fontsize=6)
ax[0].text(0.02, 0.92, "(a)", transform=ax[0].transAxes)
for r, c in [(1e2, "C0"), (1e3, "C1"), (1e4, "C2")]:
    ax[1].loglog(deltas, curves[r], "-", color=c, lw=1, label=f"restored, $r=10^{int(np.log10(r))}$")
    ax[1].loglog(deltas, floor[r], "--", color=c, lw=0.8)
ax[1].loglog(deltas, np.sqrt(abs(s_inf) * deltas), "k:", lw=0.8, label=r"Markov $\sqrt{|s_\infty|\delta}$")
ax[1].plot([], [], "k--", lw=0.8, label="unrestored (Markov EP point)")
ax[1].set_xlabel(r"detuning perturbation $\delta$")
ax[1].set_ylabel(r"$|z_+-z_-|$")
ax[1].legend(frameon=False, fontsize=6)
ax[1].text(0.02, 0.92, "(b)", transform=ax[1].transAxes)
fig.tight_layout()
for ext in ["pdf", "png"]:
    fig.savefig(os.path.join(FIG, f"fig3_crossover_sensing.{ext}"), dpi=200)
print(json.dumps({k: v for k, v in out.items() if k != "X2_crossover"}, indent=1))
print({r: (v["sup_theta |r^2 Delta - 4 k1 r - D2|"], v["times r"]) for r, v in unif.items()})
print("kappa1 range", k1[0], k1[30], k1[-1], "Delta2 at center", d2[30], "markov q max", max(cross["markov_q"]))

# ------------------------------------------------------------ X5: chiral (anti-PT) symmetry of the theta family
# Claim: G A_r G^{-1} = -conj(A_r) with G = diag(sigma_z, -1, +1), for every theta and r.
# Hence spec(A_r) = -conj(spec(A_r)); the slow pair near z0 = -5i/2 is mapped to itself, so Delta is real.
G = np.diag([1, -1, -1, 1]).astype(complex)
symres = 0.0
for th in np.linspace(0, np.pi / 2, 13):
    for r in [1.0, 10.0, 1e3]:
        A = full(Bf, family(th), rhof, r)
        symres = max(symres, float(np.linalg.norm(G @ A @ np.linalg.inv(G) + A.conj())))
ep_pts = []
for r in [1e2, 1e3, 1e4]:
    def Dreal(th):
        V = family(th)
        zz = coeffs(V)[0]
        zp, zm = slow_pair(Bf, V, rhof, r, zz)
        return ((zp - zm) ** 2)
    # bracket: Delta2 < 0 at pi/4; kappa1 sign chosen so that x = -1 lies on one side
    a, b = np.pi / 4 - 5 / r, np.pi / 4 + 5 / r
    ths = np.linspace(a, b, 201)
    vals = np.array([Dreal(t).real for t in ths])
    k = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
    lo, hi = ths[k[0]], ths[k[0] + 1]
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if np.sign(Dreal(mid).real) == np.sign(Dreal(lo).real):
            lo = mid
        else:
            hi = mid
    th_s = 0.5 * (lo + hi)
    V = family(th_s)
    zz, N, k1, d2, _ = coeffs(V)
    zp, zm = slow_pair(Bf, V, rhof, r, zz)
    zs = 0.5 * (zp + zm)
    sv = np.linalg.svd(full(Bf, V, rhof, r) - zs * np.eye(4), compute_uv=False)
    ep_pts.append({"r": r, "theta*-pi/4": float(th_s - np.pi / 4), "x": float((4 * k1 * r / d2).real),
                   "z*": cplx(zs), "max |Im Delta| on grid": float(max(abs(Dreal(t).imag) for t in ths[::20])),
                   "two smallest singular values of A_r - z*": [float(sv[-1]), float(sv[-2])]})
out["X5_symmetry"] = {"max ||G A G^-1 + conj(A)||": symres, "exact EPs": ep_pts}

# ------------------------------------------------------------ explicit checks with tolerances
x1 = out["X1_three_mode"]
pred = complex(*x1["4*kappa_1 predicted"])
ck.true("X1: three-mode example is passive (-Im B >= 0)", x1["min eig of -Im B (passivity)"] > 0)
ck.below("X1: relative deviation of r(z+-z-)^2 from 4 kappa_1 at r=1e6",
         abs(complex(*x1["rows"][-1]["r*Delta"]) - pred) / abs(pred), 1e-4)
ck.below("X2: Markov generator keeps its EP along the theta family (max |q(A0)|)", max(cross["markov_q"]), 1e-12)
for rr in ["1000.0", "10000.0"]:
    ck.below(f"X2: r * sup_theta |r^2 Delta - 4 kappa_1 r - Delta_2| at r={rr} (uniform O(1/r))",
             unif[rr]["times r"], 200)
for row in sens["rows"]:
    ck.close(f"X3: log-log slope of |z+-z-| vs delta at restored EP, r={row['r']:.0f}", row["loglog slope"], 0.5, 1e-5)
    ck.below(f"X3: r|s(eps)/s_inf - 1| bounded, r={row['r']:.0f}", row["r*|s_r/s_inf - 1|"], 10)
table = {10.0: (2.57, -1.06), 30.0: (1.04, -0.212), 100.0: (0.495, -0.0533), 300.0: (0.277, -0.0170), 1000.0: (0.150, -0.00503)}
for row in plat:
    sp, sh = table[row["r"]]
    ck.close(f"X4: Table I splitting at r={row['r']:.0f}", row["split exact |z+-z-|/J"], sp, 0.006 * abs(sp))
    ck.close(f"X4: Table I EP shift at r={row['r']:.0f}", row["EP shift exact (d*+1)"], sh, 0.006 * abs(sh))
ck.below("X5: anti-PT symmetry residual ||G A G^-1 + conj(A)||", symres, 1e-14)
for p_ in ep_pts:
    ck.below(f"X5: |Im Delta| along the theta grid, r={p_['r']:.0f}", p_["max |Im Delta| on grid"], 1e-10)
    sv1, sv2 = p_["two smallest singular values of A_r - z*"]
    ck.true(f"X5: exact EP at r={p_['r']:.0f} (one vanishing singular value)", sv1 < 1e-12 and sv2 > 1)
ck.close("X5: x(theta*) at r=1e4 vs -1", ep_pts[-1]["x"], -1.0, 0.01)
# ------------------------------------------------------------ X6: numbers added after external review
from fbep import Model, slow_roots as _slow_roots
x6 = {}
for S_, D_ in [((0.5, 0.5), (3.0, 1.0)), ((0.75, 0.25), (2.75, 1.25))]:
    Bx = sx - 1j * np.diag(D_)
    Vx = np.diag(np.sqrt(np.array(S_) / 2)).astype(complex)
    mx = Model(Bx, Vx, [1.0, 1.0])
    x6[str(S_)] = {"A0": [[cplx(v) for v in row] for row in mx.A0], "is_ep": mx.is_ep(), "kappa1": cplx(mx.c1())}
A0a = np.array([[complex(*v) for v in row] for row in x6["(0.5, 0.5)"]["A0"]])
A0b = np.array([[complex(*v) for v in row] for row in x6["(0.75, 0.25)"]["A0"]])
ck.below("X6: both loss splittings give the same A0", np.max(np.abs(A0a - A0b)), 1e-14)
ck.true("X6: both are EPs", x6["(0.5, 0.5)"]["is_ep"] and x6["(0.75, 0.25)"]["is_ep"])
ck.below("X6: kappa_1 = 0 for S = 1/2", complex(*x6["(0.5, 0.5)"]["kappa1"]), 1e-14)
ck.close("X6: kappa_1 = -5/2 for S = diag(0.75, 0.25)", complex(*x6["(0.75, 0.25)"]["kappa1"]), -2.5, 1e-12)
m1 = common_aux()
G = np.linalg.inv(np.eye(2) - m1.B - m1.Sigma(1.0, 100.0)); G0 = np.linalg.inv(np.eye(2) - m1.A0)
x6["r*err(omega=1) at r=100"] = float(100 * np.linalg.norm(G - G0, 2))
ck.close("X6: r||chi_r(1)-chi_inf(1)|| at r=100 (quoted 0.35187)", x6["r*err(omega=1) at r=100"], 0.35187, 1e-5)
ka = 2 * 8.49e-3 * 13.205e3          # MHz, energy linewidth 2 beta_L omega_c / 2pi
Jm = 4 * 17.0**2 / ka                 # E1: J = 4 g^2 / kappa_a
rr = ka / Jm
a_, b_, _ = _slow_roots(m1, rr)
x6["magnonics"] = {"kappa_a/2pi [MHz]": ka, "J/2pi [MHz]": Jm, "r": rr, "exact split/J": float(abs(a_ - b_)),
                   "asymptotic split/J": float(np.sqrt(abs(-10 - 20j) / rr))}
ck.close("X6: magnonics kappa_a/2pi ~ 224 MHz", ka, 224.2, 0.1)
ck.close("X6: magnonics J/2pi ~ 5.2 MHz", Jm, 5.16, 0.01)
ck.close("X6: magnonics r ~ 43", rr, 43.5, 0.1)
ck.close("X6: exact splitting 0.805 J at r~43", x6["magnonics"]["exact split/J"], 0.805, 1e-3)
ck.close("X6: asymptotic underestimate 11%", 1 - x6["magnonics"]["asymptotic split/J"] / x6["magnonics"]["exact split/J"], 0.11, 0.005)
out["X6_review_numbers"] = x6
ck.finish(out)
with open(os.path.join(RES, "extensions.json"), "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out["X5_symmetry"], indent=1))
ck.exit()
