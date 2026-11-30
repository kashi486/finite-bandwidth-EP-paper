"""Main numerical checks of the paper (Secs. II-VII and Appendix B).

Produces:
  ../results/verification.json, ../results/verify_log.txt
  ../figures/fig2_unfolding.{pdf,png}            -> paper Fig. 2 (E1-E3 unfolding, E2 coefficient vs alpha)
  ../figures/fig4_restoration_response.{pdf,png} -> paper Fig. 4 (restored EP branch, response deviation)
Numbers in the text taken from here: E1 r(z+-z-)^2 at r=1e6, fitted slopes, E3 limit 1.2502,
F_r residual 1e-31 for E2(alpha=1), restoration r(d*+1) and r^2(eta*-1), singular values at the
restored EP, r*sup||chi_r-chi_inf|| -> 0.560 and the value 296/841 at omega=1, Markov-level unitary equivalence.
The sup over omega is computed numerically on [-30, 30] (grid + golden refinement) and is made global
by the rigorous tail bound of Appendix A, which is checked to lie below the interior maximum.
Every check has an explicit tolerance (checks.Checker); the script exits with status 1 if any fails.
Run: cd code && MPLCONFIGDIR=.mpl python3 verify_all.py
"""
import json
import os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import builtins
import sys
from fbep import (Model, common_aux, independent_memory, zero_contraction, slow_roots, I2, sx)
from checks import Checker, ensure_dirs

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures")
ensure_dirs(RES, FIG)
LOG = open(os.path.join(RES, "verify_log.txt"), "w")


def print(*a, **k):  # noqa: A001  -- tee every printed line into results/verify_log.txt
    builtins.print(*a, **k)
    builtins.print(*a, **{**k, "file": LOG})


ck = Checker("verify_all")
out = {}
rs = np.logspace(2, 6, 17)


def cplx(z):
    return [float(np.real(z)), float(np.imag(z))]


# ------------------------------------------------------------ 1. Markov anchor
m1 = common_aux()
out["markov_anchor"] = {
    "A0": [[cplx(x) for x in row] for row in m1.A0],
    "phase1_H(J=k=1,gamma=1/2,delta=-1)": [[cplx(x) for x in row] for row in
                                          np.array([[-0.5 - 3.5j, 1 - 0.5j], [1 - 0.5j, 0.5 - 1.5j]])],
    "q(A0)": cplx(m1.q()),
    "N^2_norm": float(np.linalg.norm(m1.N @ m1.N)),
    "rank_N_singular_values": [float(s) for s in np.linalg.svd(m1.N, compute_uv=False)],
}

# Markov-level unitary equivalence (common channel <-> rotated independent losses):
# the generator depends on (h, K) only; rotate K to diagonal and compare mean-field matrices.
h = np.array([[-0.5, 1], [1, 0.5]], dtype=complex)
K = np.array([[3.5, 0.5], [0.5, 1.5]], dtype=complex)  # k+2J+gamma, gamma; gamma, k+gamma
w, Uk = np.linalg.eigh(K)
h_rot = Uk.conj().T @ h @ Uk
K_rot = Uk.conj().T @ K @ Uk
out["markov_unitary_equivalence"] = {
    "independent_rates": [float(x) for x in w],
    "predicted_rates_mu_pm_sqrt(J^2+g^2)": [2.5 - np.sqrt(1.25), 2.5 + np.sqrt(1.25)],
    "offdiag_K_rot": float(abs(K_rot[0, 1])),
    # compare characteristic polynomials (trace, determinant): well conditioned, unlike eigenvalues at an EP,
    # which numerical eigensolvers return only to ~sqrt(machine eps)
    "charpoly_diff": float(abs(np.trace(h - 1j * K) - np.trace(h_rot - 1j * K_rot))
                           + abs(np.linalg.det(h - 1j * K) - np.linalg.det(h_rot - 1j * K_rot))),
    "eigenvalue_diff_(ill-conditioned_at_EP)": float(np.max(np.abs(np.sort_complex(np.linalg.eigvals(h - 1j * K))
                                           - np.sort_complex(np.linalg.eigvals(h_rot - 1j * K_rot))))),
}

# ------------------------------------------------------------ 2. unfolding laws
examples = {
    "E1_common": common_aux(),
    "E2_independent_alpha2": independent_memory(2.0),
    "E2_independent_alpha1": independent_memory(1.0),
    "E3_zero_contraction": zero_contraction(),
}
split = {}
for key, m in examples.items():
    rec = {"z0": cplx(m.z0), "trNT": cplx(np.trace(m.N @ m.T)), "c1": cplx(m.c1()),
           "q_A0": cplx(m.q()), "T": [[cplx(x) for x in row] for row in m.T]}
    if abs(m.c1()) < 1e-12:
        rec["c2"] = cplx(m.c2())
    dz, res, dbl = [], [], []
    for r in rs:
        z1, z2, unresolved = slow_roots(m, r)
        dz.append(z1 - z2)
        dbl.append(unresolved)
        res.append(max(abs(m.F(z1, r)), abs(m.F(z2, r))))
        if unresolved:
            res[-1] = max(res[-1], abs(m.dF(z1, r)))
    dz = np.array(dz)
    rec["unresolved_pair_at_all_r"] = bool(all(dbl))
    rec["any_unresolved_pair"] = bool(any(dbl))
    rec["r"] = rs.tolist()
    rec["abs_dz"] = np.abs(dz).tolist()
    rec["r_dz2"] = [cplx(x) for x in rs * dz**2]
    rec["r_absdz"] = (rs * np.abs(dz)).tolist()
    rec["max_F_residual"] = float(max(res))
    # log-log slope from the last decade -- only meaningful for a resolved (nonzero) splitting.
    # Pairs unresolved at working precision are excluded from any scaling fit. For E2 with alpha = 1 the pair
    # is degenerate exactly by the scalar-self-energy theorem (proved analytically; checked to eps^6 in
    # proof_checks.py); the numerics only confirm that no splitting is resolved.
    if not any(dbl):
        rec["fitted_slope_last_decade"] = float(np.polyfit(np.log(rs[-5:]), np.log(np.abs(dz[-5:])), 1)[0])
    else:
        rec["fitted_slope_last_decade"] = None
    # cross-check against full (2+m)x(2+m) eigenvalues at r <= 1e4
    cc = []
    for r in rs[rs <= 1e4]:
        ev = sorted(np.linalg.eigvals(m.full(r)), key=lambda e: abs(e - m.z0))[:2]
        z1, z2, _ = slow_roots(m, r)
        cc.append(float(min(abs(ev[0] - z1) + abs(ev[1] - z2), abs(ev[0] - z2) + abs(ev[1] - z1))))
    rec["max_dev_from_full_eig_r<=1e4"] = max(cc)
    split[key] = rec
out["unfolding"] = split

# Equal-memory independent baths: Sigma(z) is scalar -> exact EP of B survives for all r.
m = independent_memory(1.0)
r = 1e3
Sg = m.Sigma(0.3 - 2j, r)
out["E2_alpha1_scalar_selfenergy_offdiag"] = float(abs(Sg[0, 1]) + abs(Sg[0, 0] - Sg[1, 1]))

# invariance under a common system unitary
rng = np.random.default_rng(7)
X = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
Q, _ = np.linalg.qr(X)
m = common_aux()
mu = Model(Q @ m.B @ Q.conj().T, Q @ m.V, m.rho)
z1, z2, _ = slow_roots(mu, 1e4)
y1, y2, _ = slow_roots(m, 1e4)
out["unitary_invariance"] = {"trNT_diff": float(abs(np.trace(mu.N @ mu.T) - np.trace(m.N @ m.T))),
                             "dz_diff": float(abs(abs(z1 - z2) - abs(y1 - y2)))}

# uniform memory time: T = 2 S / rho  => c1 = (2/rho) z0 tr(N S), fixed by Markov data
m = common_aux()
out["uniform_memory_identity"] = {"T_minus_2S": float(np.linalg.norm(m.T - 2 * m.S)),
                                  "c1_from_markov": cplx(2 * m.z0 * np.trace(m.N @ m.S)),
                                  "c1": cplx(m.c1())}


# ------------------------------------------------------------ 3. restoring the EP (E1)
def ep_residual(x, r):
    zr, zi, d, eta = x
    mm = common_aux(d, eta)
    z = zr + 1j * zi
    f, fp = mm.F(z, r), mm.dF(z, r)
    return np.array([f.real, f.imag, fp.real, fp.imag])


def solve_ep(r, x0):
    x = np.array(x0, float)
    for _ in range(60):
        f0 = ep_residual(x, r)
        Jm = np.zeros((4, 4))
        for j in range(4):
            h_ = 1e-7 * max(1, abs(x[j]))
            xp = x.copy(); xp[j] += h_
            xm = x.copy(); xm[j] -= h_
            Jm[:, j] = (ep_residual(xp, r) - ep_residual(xm, r)) / (2 * h_)
        dx = np.linalg.solve(Jm, -f0)
        x = x + dx
        if np.linalg.norm(dx) < 1e-15:
            break
    res = float(np.linalg.norm(ep_residual(x, r)))
    if res > 1e-10:
        raise RuntimeError(f"EP restoration did not converge at r={r}: residual {res:.2e}")
    return x, res


comp = {"r": [], "d": [], "eta": [], "z": [], "residual": [], "r(d+1)": [], "r2(eta-1)": [],
        "sv_full": [], "F2": []}
rc = np.logspace(1.5, 4, 11)
for r in rc:
    x, res = solve_ep(r, [0.0, -2.5, -1 - 5 / r, 1.0])
    z = x[0] + 1j * x[1]
    mm = common_aux(x[2], x[3])
    A = mm.full(r)
    sv = np.linalg.svd(A - z * np.eye(3), compute_uv=False)
    # second derivative of F at z (numerical) to confirm exactly double root
    hh = 1e-4
    F2 = (mm.F(z + hh, r) - 2 * mm.F(z, r) + mm.F(z - hh, r)) / hh**2
    comp["r"].append(float(r)); comp["d"].append(float(x[2])); comp["eta"].append(float(x[3]))
    comp["z"].append(cplx(z)); comp["residual"].append(res)
    comp["r(d+1)"].append(float(r * (x[2] + 1))); comp["r2(eta-1)"].append(float(r**2 * (x[3] - 1)))
    comp["sv_full"].append([float(s) for s in sv]); comp["F2"].append(cplx(F2))
out["restoration"] = comp

# ------------------------------------------------------------ 4. response error vs pole splitting (E1)
m = common_aux()


def resp_err(om, r):
    G = np.linalg.inv(om * I2 - m.B - m.Sigma(om, r))
    G0 = np.linalg.inv(om * I2 - m.A0)
    return np.linalg.norm(G - G0, 2)


resp = {"r": [], "r_sup_err": [], "omega_at_sup": [], "r_err_at_omega1": [],
        "note": "sup computed on [-W, W] (grid step 0.01 + golden refinement); outside, the rigorous bound "
                "r*||chi_r - chi_inf|| <= 4||V||^2 |w| / (rho_min^2 (|w| - R)^2) (Appendix A, decreasing for |w|>R) "
                "is checked to be below the interior maximum, so the interior value is the global sup."}
W = 30.0
grid = np.linspace(-W, W, 6001)
V2 = float(np.linalg.norm(m.V, 2) ** 2)
rho_min = float(min(m.rho))
R_ = float(np.linalg.norm(m.B, 2) + 2 * V2 / rho_min)
tail_bound_r = 4 * V2 * W / (rho_min**2 * (W - R_) ** 2)  # bound on r*err for all |w| >= W
resp["tail_bound_r_times_err_for_|w|>=W"] = float(tail_bound_r)
resp["W"] = W
for r in np.logspace(2, 6, 9):
    e = np.array([resp_err(o, r) for o in grid])
    k = int(np.argmax(e))
    lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    for _ in range(60):  # golden refinement
        a = lo + 0.382 * (hi - lo); b = lo + 0.618 * (hi - lo)
        if resp_err(a, r) > resp_err(b, r):
            hi = b
        else:
            lo = a
    om = 0.5 * (lo + hi)
    resp["r"].append(float(r)); resp["r_sup_err"].append(float(r * resp_err(om, r)))
    resp["omega_at_sup"].append(float(om)); resp["r_err_at_omega1"].append(float(r * resp_err(1.0, r)))
out["response"] = resp
for i in range(len(resp["r"])):
    ck.true(f"response r={resp['r'][i]:.0e}: tail bound {tail_bound_r:.4f} < interior max {resp['r_sup_err'][i]:.4f}",
            tail_bound_r < resp["r_sup_err"][i])
ck.close("response r*sup at r=1e6 vs 0.560", resp["r_sup_err"][-1], 0.560, 5e-4)
ck.close("response r*err(omega=1) at r=1e6 vs 296/841", resp["r_err_at_omega1"][-1], 296 / 841, 1e-5)

# ------------------------------------------------------------ explicit checks with tolerances
ma = out["markov_anchor"]
ck.below("Markov anchor: q(A0) = 0", complex(*ma["q(A0)"]), 1e-12)
ck.below("Markov anchor: N^2 = 0", ma["N^2_norm"], 1e-12)
ck.true("Markov anchor: N != 0 (genuine EP, not a scalar matrix)", ma["rank_N_singular_values"][0] > 1e-6)
ck.below("A0 equals phase-1 H_c", np.max(np.abs(m1.A0 - np.array([[-0.5 - 3.5j, 1 - 0.5j], [1 - 0.5j, 0.5 - 1.5j]]))), 1e-14)
ck.below("unitary equivalence: characteristic polynomials equal", out["markov_unitary_equivalence"]["charpoly_diff"], 1e-12)
# Full-matrix eigenvalues of a nearly defective pair carry an error ~ eps_mach*||A_r||/|z+-z-|, and
# ~ sqrt(eps_mach*||A_r||) at an exact double root; the tolerances below reflect that conditioning.
dev_tol = {"E1_common": 1e-10, "E2_independent_alpha2": 1e-10, "E3_zero_contraction": 1e-8}
for key in ["E1_common", "E2_independent_alpha2", "E3_zero_contraction"]:
    rec = split[key]
    ck.true(f"{key}: every root pair resolved", not rec["any_unresolved_pair"])
    ck.below(f"{key}: max |F| at roots", rec["max_F_residual"], 1e-12)
    ck.below(f"{key}: deviation from full-matrix eigenvalues (r<=1e4)", rec["max_dev_from_full_eig_r<=1e4"], dev_tol[key])
ck.below("E2_independent_alpha1: deviation from full-matrix eigenvalues at the unresolved (analytically exact) pair (r<=1e4)",
         split["E2_independent_alpha1"]["max_dev_from_full_eig_r<=1e4"], 1e-6)
ck.close("E1: slope -1/2", split["E1_common"]["fitted_slope_last_decade"], -0.5, 2e-3)
ck.close("E2(alpha=2): slope -1/2", split["E2_independent_alpha2"]["fitted_slope_last_decade"], -0.5, 2e-3)
ck.close("E3: slope -1", split["E3_zero_contraction"]["fitted_slope_last_decade"], -1.0, 2e-3)
ck.close("E1: r(z+-z-)^2 at r=1e6 vs -10-20i-(102+164i)/r", complex(*split["E1_common"]["r_dz2"][-1]),
         -10 - 20j - (102 + 164j) / 1e6, 1e-5)
ck.close("E2(alpha=2): r(z+-z-)^2 at r=1e6 vs 4 kappa_1 = -5", complex(*split["E2_independent_alpha2"]["r_dz2"][-1]), -5, 1e-4)
ck.close("E3: r|z+-z-| at r=1e6 vs 5/4", split["E3_zero_contraction"]["r_absdz"][-1], 1.25, 1e-3)
ck.true("E2(alpha=1): pair unresolved at every r (consistent with the exact degeneracy proved analytically; no scaling fit)",
        split["E2_independent_alpha1"]["unresolved_pair_at_all_r"])
_z1, _z2, _unres = slow_roots(independent_memory(1 + 1e-10), 1e6)
out["resolution_limit_example"] = {"model": "E2, alpha = 1 + 1e-10, r = 1e6", "theory splitting": float(2 * np.sqrt(abs(independent_memory(1 + 1e-10).c1()) / 1e6)),
                                   "reported_unresolved": bool(_unres)}
ck.true("resolution limit documented: genuine splitting ~3e-8 (alpha=1+1e-10, r=1e6) is reported as unresolved, not as exact",
        _unres and out["resolution_limit_example"]["theory splitting"] > 1e-8)
ck.below("E2(alpha=1): max(|F|, |F'|) at the unresolved pair", split["E2_independent_alpha1"]["max_F_residual"], 1e-12)
ck.below("E2(alpha=1): self-energy is scalar", out["E2_alpha1_scalar_selfenergy_offdiag"], 1e-14)
ck.below("unitary invariance of tr(NT)", out["unitary_invariance"]["trNT_diff"], 1e-12)
ck.below("unitary invariance of |z+-z-|", out["unitary_invariance"]["dz_diff"], 1e-10)
ck.below("single correlation time: T = 2S", out["uniform_memory_identity"]["T_minus_2S"], 1e-14)
for i, r in enumerate(comp["r"]):
    sv = comp["sv_full"][i]
    ck.below(f"restored EP r={r:.0f}: residual", comp["residual"][i], 1e-10)
    ck.true(f"restored EP r={r:.0f}: exactly one vanishing singular value", sv[-1] < 1e-12 and sv[-2] > 1e-2)
    ck.true(f"restored EP r={r:.0f}: F'' != 0 (second order)", abs(complex(*comp["F2"][i])) > 1e-2)
ck.close("restoration r(d*+1) at r=1e4 vs -5-30.5/r", comp["r(d+1)"][-1], -5 - 30.5 / 1e4, 2e-3)
ck.close("restoration r^2(eta*-1) at r=1e4 vs 1/2", comp["r2(eta-1)"][-1], 0.5, 5e-3)
ck.finish(out)

with open(os.path.join(RES, "verification.json"), "w") as fh:
    json.dump(out, fh, indent=1)

# ------------------------------------------------------------ figures
plt.rcParams.update({"font.size": 9, "figure.dpi": 150})
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.8))
sty = {"E1_common": ("C0", "o", "common pseudomode"),
       "E2_independent_alpha2": ("C1", "s", r"independent, $\alpha=2$"),
       "E3_zero_contraction": ("C2", "^", r"zero contraction"),
       }
for key, (c, mk, lab) in sty.items():
    rec = split[key]
    ax[0].loglog(rec["r"], rec["abs_dz"], mk, color=c, ms=3.5, label=lab)
    mm = examples[key]
    if key != "E3_zero_contraction":
        ax[0].loglog(rs, np.sqrt(4 * abs(mm.c1()) / rs), "-", color=c, lw=0.8)
    else:
        ax[0].loglog(rs, abs(mm.c2()) / rs, "-", color=c, lw=0.8)
ax[0].set_xlabel(r"bandwidth $r$"); ax[0].set_ylabel(r"$|z_+-z_-|$")
ax[0].legend(frameon=False, fontsize=7.5)
ax[0].text(0.92, 0.9, "(a)", transform=ax[0].transAxes)
alphas = np.linspace(0.3, 3.0, 28)
pred = [-10 * (1 - 1 / a) for a in alphas]
num = []
for a in alphas:
    mm = independent_memory(a)
    z1, z2, _ = slow_roots(mm, 1e6)
    num.append((1e6 * (z1 - z2) ** 2).real)
ax[1].plot(alphas, pred, "-", color="k", lw=0.8, label=r"$4z_0\,\mathrm{tr}(NT)=-10(1-\alpha^{-1})$")
ax[1].plot(alphas, num, "o", color="C1", ms=3, label=r"$r(z_+-z_-)^2$, $r=10^6$")
ax[1].axhline(0, color="0.6", lw=0.5)
ax[1].set_xlabel(r"memory-time ratio $\alpha$"); ax[1].set_ylabel("unfolding coefficient")
ax[1].legend(frameon=False, fontsize=7.5)
ax[1].text(0.03, 0.04, "(b)", transform=ax[1].transAxes)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FIG, f"fig2_unfolding.{ext}"))

fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.8))
ax[0].semilogx(comp["r"], comp["r(d+1)"], "o", ms=3.5, color="C0", label=r"$r(d^\ast+1)$")
ax[0].axhline(-5, color="C0", lw=0.8)
ax[0].semilogx(comp["r"], comp["r2(eta-1)"], "s", ms=3.5, color="C3", label=r"$r^2(\eta^\ast-1)$")
ax[0].axhline(0.5, color="C3", lw=0.8)
ax[0].set_xlabel(r"bandwidth $r$"); ax[0].legend(frameon=False, fontsize=7.5)
ax[0].text(0.03, 0.88, "(a)", transform=ax[0].transAxes)
ax[1].loglog(resp["r"], np.array(resp["r_sup_err"]) / np.array(resp["r"]), "o", ms=3.5, color="C2",
             label=r"$\sup_\omega\|\chi_r-\chi_\infty\|_2$")
ax[1].loglog(split["E1_common"]["r"], split["E1_common"]["abs_dz"], "-", color="C0", lw=1,
             label=r"$|z_+-z_-|$ (fixed path)")
ax[1].set_xlabel(r"bandwidth $r$"); ax[1].legend(frameon=False, fontsize=7.5)
ax[1].text(0.03, 0.04, "(b)", transform=ax[1].transAxes)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FIG, f"fig4_restoration_response.{ext}"))
print(json.dumps({k: out[k] for k in ["markov_unitary_equivalence", "unitary_invariance",
                                      "uniform_memory_identity", "E2_alpha1_scalar_selfenergy_offdiag"]}, indent=1))
for k, v in split.items():
    slope = v["fitted_slope_last_decade"]
    print(k, "c1", v["c1"], "c2", v.get("c2"), "slope", "unresolved pair (no fit)" if slope is None else round(slope, 4),
          "last r*dz^2", v["r_dz2"][-1], "last r|dz|", round(v["r_absdz"][-1], 6),
          "dev_full", v["max_dev_from_full_eig_r<=1e4"], "Fres", v["max_F_residual"])
for i in range(len(comp["r"])):
    print(f"r={comp['r'][i]:9.2f} r(d+1)={comp['r(d+1)'][i]:+.6f} r2(eta-1)={comp['r2(eta-1)'][i]:+.6f} "
          f"res={comp['residual'][i]:.1e} sv={[f'{s:.2e}' for s in comp['sv_full'][i]]} F2={comp['F2'][i]}")
for i in range(len(resp["r"])):
    print(f"r={resp['r'][i]:.0e} r*sup={resp['r_sup_err'][i]:.6f} at om={resp['omega_at_sup'][i]:.4f} "
          f"r*err(om=1)={resp['r_err_at_omega1'][i]:.6f}")
for r_ in out["checks"]["details"]:
    if not r_["passed"]:
        print("FAILED CHECK:", r_)
print(f"checks: {out['checks']['n_checks'] - out['checks']['n_failed']}/{out['checks']['n_checks']} passed")
LOG.close()
ck.exit()
