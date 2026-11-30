"""Noise-limited sensing with a finite-bandwidth reservoir (paper Sec. VII B, Proposition 4, Fig. 5).

Input-output model (amplitudes x = (a, c), channels: one local channel per system mode, one per auxiliary mode):
  dx/dt = -i A_r x + L xi_in ,   xi_out = xi_in - L^T x ,   L = diag( sqrt(2 D_jj), sqrt(r rho_l) ),
  A_r = H - i L L^T / 2  (H Hermitian),  S(omega) = 1 - i L^T (omega - A_r)^{-1} L   (unitary for real omega).
A coherent probe of photon flux |alpha|^2 at frequency omega enters the local channel p of system mode p; all other
inputs are vacuum (or thermal with a common occupation nbar, which divides every Fisher information by 2 nbar + 1).
The parameter delta enters B only (dB/ddelta = E). The output is a product of coherent states, so
  quantum Fisher information rate (all output channels):  F_Q = 4 |alpha|^2 || dS/ddelta e_p ||^2 ,
  Fisher information rate of the probed port (optimal homodyne):  F_p = 4 |alpha|^2 | dS_pp/ddelta |^2 .
Claim checked here: both are functionals of the system response chi_r(omega) = (omega - B - Sigma_r)^{-1} alone,
  F_Q = 8 |alpha|^2 w^dag (-Im chi_r) w ,  w = E chi_r sqrt(2 D_pp) e_p ;   F_p = 16 |alpha|^2 D_pp^2 |(chi_r E chi_r)_pp|^2 ,
hence |F_r - F_inf| <= C_F / r uniformly in omega (Proposition 4), and F stays bounded at the EP.
Writes ../results/noise_sensing.json and ../figures/fig5_noise_sensing.{pdf,png}.
Run: cd code && MPLCONFIGDIR=.mpl python3 noise_sensing.py
"""
import json
import os

import numpy as np

from checks import Checker, ensure_dirs
from fbep import common_aux

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures")
ensure_dirs(RES, FIG)
ck = Checker("noise_sensing")
out = {}
P_PORT = 0                      # probe enters the local channel of system mode 1
E = np.diag([0.5, -0.5]).astype(complex)  # dB/dd for E1 (detuning enters as diag(d/2, -d/2))


def full_S(m, r, omega):
    """Full scattering matrix of the (2+m)-mode model with explicit channels (no reduction)."""
    n, mm = 2, m.V.shape[1]
    A = m.full(r)
    Dd = -np.imag(np.diag(m.B))            # local amplitude decay rates (B = h - i D, D diagonal here)
    L = np.diag(np.concatenate([np.sqrt(2 * Dd), np.sqrt(r * m.rho)])).astype(complex)
    G = np.linalg.inv(omega * np.eye(n + mm) - A)
    return np.eye(n + mm) - 1j * L.T @ G @ L, L


def fisher_full(d, eta, r, omega, h=1e-6):
    """F_Q and F_p per unit probe flux from finite differences of the full S (central difference in d)."""
    Sp, _ = full_S(common_aux(d + h, eta), r, omega)
    Sm, _ = full_S(common_aux(d - h, eta), r, omega)
    dS = (Sp - Sm) / (2 * h)
    col = dS[:, P_PORT]
    return 4 * np.vdot(col, col).real, 4 * abs(dS[P_PORT, P_PORT]) ** 2


def chi(m, r, omega):
    if r == np.inf:
        return np.linalg.inv(omega * np.eye(2) - m.A0)
    return np.linalg.inv(omega * np.eye(2) - m.B - m.Sigma(omega, r))


def fisher_chi(d, eta, r, omega):
    """F_Q and F_p per unit probe flux from chi_r alone (formula of Proposition 4)."""
    m = common_aux(d, eta)
    Dpp = -np.imag(m.B[P_PORT, P_PORT])
    X = chi(m, r, omega)
    ep = np.zeros(2, complex); ep[P_PORT] = 1
    w = E @ X @ (np.sqrt(2 * Dpp) * ep)
    imX = (X - X.conj().T) / 2j
    FQ = 8 * np.real(np.vdot(w, -imX @ w))
    Fp = 16 * Dpp**2 * abs((X @ E @ X)[P_PORT, P_PORT]) ** 2
    return FQ, Fp


# ------------------------------------------------------------ 1. unitarity and formula vs full model
dev_unit, dev_FQ, dev_Fp = 0.0, 0.0, 0.0
for r in [10.0, 100.0, 1e3]:
    for om in np.linspace(-8, 8, 33):
        S, _ = full_S(common_aux(), r, om)
        dev_unit = max(dev_unit, np.linalg.norm(S.conj().T @ S - np.eye(S.shape[0])))
        a = fisher_full(-1.0, 1.0, r, om)
        b = fisher_chi(-1.0, 1.0, r, om)
        dev_FQ = max(dev_FQ, abs(a[0] - b[0]) / max(1e-12, abs(b[0])))
        dev_Fp = max(dev_Fp, abs(a[1] - b[1]) / max(1e-12, abs(b[1])))
out["full_model_vs_chi_formula"] = {"max ||S^dag S - 1||": dev_unit, "max rel dev F_Q": dev_FQ, "max rel dev F_p": dev_Fp}
ck.below("S(omega) unitary (all channels)", dev_unit, 1e-12)
ck.below("F_Q from full S equals chi-only formula (relative)", dev_FQ, 1e-7)
ck.below("F_p from full S equals chi-only formula (relative)", dev_Fp, 1e-7)

# ------------------------------------------------------------ 2. uniform O(1/r) convergence at the Markovian EP
m1 = common_aux()
Dpp = 3.0
nE = 0.5
dmin = 1.0
V2 = 0.5
rho_min = 1.0
R_ = np.linalg.norm(m1.B, 2) + 2 * V2 / rho_min
C_resp = 4 * V2 * (R_ + dmin) / (rho_min**2 * dmin**2)
C_F = 48 * Dpp * nE**2 * C_resp / dmin**2      # Proposition 4: |F_Q,r - F_Q,inf| <= C_F |alpha|^2 / r
C_Fp = 64 * Dpp**2 * nE**2 * C_resp / dmin**3  # same for the port Fisher information F_p
W = 30.0
grid = np.linspace(-W, W, 6001)
FQinf = np.array([fisher_chi(-1.0, 1.0, np.inf, o)[0] for o in grid])
Fpinf = np.array([fisher_chi(-1.0, 1.0, np.inf, o)[1] for o in grid])
conv = {"r": [], "r*sup|dF_Q|": [], "r*sup|dF_p|": []}
for r in [1e1, 1e2, 1e3, 1e4, 1e5]:
    FQ = np.array([fisher_chi(-1.0, 1.0, r, o)[0] for o in grid])
    Fp = np.array([fisher_chi(-1.0, 1.0, r, o)[1] for o in grid])
    conv["r"].append(r)
    conv["r*sup|dF_Q|"].append(float(r * np.max(np.abs(FQ - FQinf))))
    conv["r*sup|dF_p|"].append(float(r * np.max(np.abs(Fp - Fpinf))))
# tail: for |omega| >= W, b(omega) = 1/(|omega|-R) and ||chi_r - chi_inf|| <= 4 eps |omega| ||V||^2 b^2 / rho_min^2,
# so r|F_Q,r - F_Q,inf| <= 48 Dpp ||E||^2 b^2 * 4|omega| ||V||^2 b^2 / rho_min^2 (decreasing in |omega|), and
# r|F_p,r - F_p,inf| <= 64 Dpp^2 ||E||^2 b^3 * 4|omega| ||V||^2 b^2 / rho_min^2. Evaluated at |omega| = W:
bW = 1 / (W - R_)
tail = 48 * Dpp * nE**2 * bW**2 * 4 * W * V2 * bW**2 / rho_min**2
tail_p = 64 * Dpp**2 * nE**2 * bW**3 * 4 * W * V2 * bW**2 / rho_min**2
out["uniform_convergence_at_EP"] = {**conv, "C_F (rigorous, per |alpha|^2)": C_F, "C_Fp (rigorous, per |alpha|^2)": C_Fp,
                                    "tail bound r|dF_Q|, |omega|>=30": tail, "tail bound r|dF_p|, |omega|>=30": tail_p,
                                    "max_omega F_Q,inf": float(FQinf.max()), "max_omega F_p,inf": float(Fpinf.max())}
for i, r in enumerate(conv["r"]):
    ck.true(f"r={r:.0e}: r*sup|F_Q,r - F_Q,inf| <= C_F", conv["r*sup|dF_Q|"][i] <= C_F)
    ck.true(f"r={r:.0e}: r*sup|F_p,r - F_p,inf| <= C_Fp", conv["r*sup|dF_p|"][i] <= C_Fp)
    ck.true(f"r={r:.0e}: tail bounds for |omega|>=30 lie below the interior sup (sup is global)",
            tail < conv["r*sup|dF_Q|"][i] and tail_p < conv["r*sup|dF_p|"][i])
ck.close("r*sup|dF_Q| converges (r=1e4 vs 1e5)", conv["r*sup|dF_Q|"][-2], conv["r*sup|dF_Q|"][-1], 1e-2 * conv["r*sup|dF_Q|"][-1])

# ------------------------------------------------------------ 3. no EP enhancement: F vs distance from the EP
deltas = np.logspace(-6, -0.5, 23)
om_fine = np.linspace(-8, 8, 1601)


def maxF(d, eta, r):
    v = np.array([fisher_chi(d, eta, r, o) for o in om_fine])
    return v[:, 0].max(), v[:, 1].max()


def split(d, eta, r):
    m = common_aux(d, eta)
    A = m.A0 if r == np.inf else None
    if r == np.inf:
        ev = np.linalg.eigvals(A)
    else:
        ev = np.linalg.eigvals(m.full(r))
        ev = ev[np.argsort(abs(ev + 2.5j))][:2]
    return abs(ev[0] - ev[1])


def csplit(d):
    """Complex splitting z+ - z- = sqrt(Delta) of the Markovian generator (principal branch; continuous for d > -1)."""
    A0 = common_aux(d, 1.0).A0
    return np.sqrt(np.trace(A0) ** 2 - 4 * np.linalg.det(A0) + 0j)


enh = {"delta": deltas.tolist(), "FQmax_inf": [], "FQmax_r100_restored": [],
       "dsplit_ddelta_inf": [], "dabs_split_ddelta_inf": []}
# restored EP at r = 100 (from extensions / Sec. VI)
d_star_100, eta_star_100 = -1.0532878459734418, 1.0000629506098437
for dl in deltas:
    enh["FQmax_inf"].append(float(maxF(-1.0 + dl, 1.0, np.inf)[0]))
    enh["FQmax_r100_restored"].append(float(maxF(d_star_100 + dl, eta_star_100, 100.0)[0]))
    hh = 1e-3 * dl
    # complex splitting z+ - z- = sqrt(Delta), Delta = (tr A0)^2 - 4 det A0, on a branch that is continuous in
    # delta (Delta ~ s_inf * delta near the EP keeps a fixed argument for delta > 0); the plotted quantity is the
    # modulus of the derivative of this complex splitting, |d(z+ - z-)/d delta|, as stated in the text
    dz_p, dz_m = csplit(-1 + dl + hh), csplit(-1 + dl - hh)
    enh["dsplit_ddelta_inf"].append(float(abs((dz_p - dz_m) / (2 * hh))))
    enh["dabs_split_ddelta_inf"].append(float((split(-1 + dl + hh, 1.0, np.inf) - split(-1 + dl - hh, 1.0, np.inf)) / (2 * hh)))
FQ_at_EP = maxF(-1.0, 1.0, np.inf)[0]
FQ_bound = 16 * Dpp * nE**2 / dmin**3
enh["FQmax at EP (r=inf)"] = float(FQ_at_EP)
enh["rigorous bound 16 D_pp ||E||^2 / d_min^3"] = float(FQ_bound)
out["no_EP_enhancement"] = enh
ck.true("F_Q at the EP is finite and below the rigorous bound", FQ_at_EP <= FQ_bound)
ck.true("F_Q varies by less than 1% for delta in [1e-6, 1e-3] (no divergence as the EP is approached)",
        np.ptp(enh["FQmax_inf"][:13]) / FQ_at_EP < 1e-2)
slope = np.polyfit(np.log(deltas[:10]), np.log(np.abs(enh["dsplit_ddelta_inf"][:10])), 1)[0]
enh["loglog slope of |d(z+-z-)/ddelta|"] = float(slope)
ck.close("|d(z+-z-)/d delta| (complex splitting) diverges as delta^(-1/2)", slope, -0.5, 1e-3)
slope_abs = np.polyfit(np.log(deltas[:10]), np.log(np.abs(enh["dabs_split_ddelta_inf"][:10])), 1)[0]
enh["loglog slope of d|z+-z-|/ddelta"] = float(slope_abs)
ck.close("|d|z+-z-|/d delta| (modulus of splitting) also diverges as delta^(-1/2)", slope_abs, -0.5, 1e-3)
# consistency: the complex splitting reproduces the eigenvalue splitting magnitude
ck.below("|csplit| equals the eigenvalue splitting |z+-z-| (r = inf)",
         max(abs(abs(csplit(-1 + dl)) - split(-1 + dl, 1.0, np.inf)) for dl in deltas), 1e-9)
rel = np.max(np.abs(np.array(enh["FQmax_r100_restored"]) - np.array(enh["FQmax_inf"])) / np.array(enh["FQmax_inf"]))
enh["max rel diff F_Q (restored EP, r=100) vs Markov"] = float(rel)
ck.close("restored EP at r=100: relative change of max F_Q vs Markov (quoted as 1.01%)", rel, 0.0101, 5e-5)

ck.finish(out)
with open(os.path.join(RES, "noise_sensing.json"), "w") as fh:
    json.dump(out, fh, indent=1)

# ------------------------------------------------------------ figure 5
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6})
fig, ax = plt.subplots(1, 2, figsize=(6.8, 2.5))
oms = np.linspace(-8, 8, 1601)
ax[0].plot(oms, [fisher_chi(-1.0, 1.0, np.inf, o)[0] for o in oms], "k-", lw=1.2, label=r"$F_Q$, Markov")
for r, c in [(10.0, "C3"), (100.0, "C0")]:
    ax[0].plot(oms, [fisher_chi(-1.0, 1.0, r, o)[0] for o in oms], "--", color=c, lw=0.9, label=fr"$F_Q$, $r={int(r)}$")
ax[0].plot(oms, [fisher_chi(-1.0, 1.0, np.inf, o)[1] for o in oms], ":", color="0.4", lw=1.0, label=r"$F_p$ (port), Markov")
ax[0].set_xlabel(r"probe frequency $\omega$ ($J$)")
ax[0].set_ylabel(r"Fisher information / $|\alpha|^2$")
ax[0].legend(frameon=False, fontsize=6)
ax[0].text(0.02, 0.92, "(a)", transform=ax[0].transAxes)
ax2 = ax[1]
ax2.loglog(deltas, enh["FQmax_inf"], "k-", lw=1.2, label=r"$\max_\omega F_Q$, Markov")
ax2.loglog(deltas, enh["FQmax_r100_restored"], "C0--", lw=1.0, label=r"$\max_\omega F_Q$, restored EP, $r=100$")
ax2.loglog(deltas, np.abs(enh["dsplit_ddelta_inf"]), "C3-", lw=1.0, label=r"$|\partial_\delta(z_+-z_-)|$, Markov")
ax2.set_xlabel(r"distance from EP $\delta$")
ax2.legend(frameon=False, fontsize=6, loc="upper right")
ax2.text(0.02, 0.92, "(b)", transform=ax2.transAxes)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FIG, f"fig5_noise_sensing.{ext}"), dpi=200)
print(json.dumps({k: v for k, v in out.items() if k != "checks"}, indent=1)[:3000])
ck.exit()
