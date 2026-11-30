"""Checks for the robustness extensions (revision 4), answering six referee-style concerns.

  R1  Detuned auxiliary modes: aux block -(i/2) r P + Δ_a with a fixed detuning Δ_a.
      Prediction: κ₁ = z₀ tr(NT) - tr(NW), W = 4 V P⁻¹ Δ_a P⁻¹ V†; for a common detuning δ with a single
      correlation time, κ₁ = (z₀ - δ) tr(NT).
  R2  Uniform response bound without local loss (D = 0): if D + S ⪰ s_min > 0, then for
      r ≥ r₀ = 2(R + s_min/2)/ρ_min the bound holds with d_min → s_min/2.
  R3  Unequal channel temperatures: the displacement part of the QFI,
      F_disp = 4|α|² ∂α† (S N_ν S†)⁻¹ ∂α with N_ν = diag(2n_c + 1), equals
      4|α|² w† χ Π χ† w,  Π = 2D/ν_s + 2(-Im Σ_r(ω))/ν_a  (system channels at n_s, auxiliary at n_a),
      and depends on the bandwidth only at O(1/r).
  R4  Conditioning of pole extraction: Cramér–Rao bound for the complex discriminant Δ from the full-model
      port-1 ring-down, fitted with the exact near-EP form (z̄, Δ, a, b).
  R6  Real-axis dark modes: a zero eigenvalue of D + S does not imply an unbounded χ_∞ (counterexample).
  R5  Counter-rotating (Bloch–Siegert-type) static shift g²/ω₀ versus the memory-induced EP displacement.
Writes ../results/robustness.json.  Run: cd code && python3 robustness.py
"""
import json
import os

import numpy as np

from checks import Checker, ensure_dirs
from fbep import common_aux

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
ensure_dirs(RES)
ck = Checker("robustness")
out = {}
sx = np.array([[0, 1], [1, 0]], complex)


def full(B, V, rho, r, Da=None):
    n, m = V.shape
    A = np.zeros((n + m, n + m), complex)
    A[:n, :n] = B
    A[:n, n:] = np.sqrt(r) * V
    A[n:, :n] = np.sqrt(r) * V.conj().T
    A[n:, n:] = np.diag(-0.5j * r * np.asarray(rho)) + (np.diag(Da) if Da is not None else 0)
    return A


def slow_pair(A, z0):
    ev = np.linalg.eigvals(A)
    return ev[np.argsort(abs(ev - z0))][:2]


# ------------------------------------------------------------ R1 detuned auxiliary modes
m1 = common_aux()
z0, N, T = m1.z0, m1.N, m1.T
r1 = {}
for delta in [0.7, -1.3]:
    pred = 4 * (z0 - delta) * np.trace(N @ T)
    vals = []
    for r in [1e3, 1e4, 1e5]:
        zp, zm = slow_pair(full(m1.B, m1.V, m1.rho, r, Da=[delta]), z0)
        vals.append(complex(r * (zp - zm) ** 2))
    r1[f"common detuning {delta}"] = {"pred 4(z0-δ)tr(NT)": [pred.real, pred.imag],
                                      "r(z+-z-)^2 at r=1e3,1e4,1e5": [[v.real, v.imag] for v in vals]}
    ck.below(f"R1: common detuning δ={delta}: relative error at r=1e5", abs(vals[-1] - pred) / abs(pred), 2e-3)
# unequal detunings on E2 (independent baths)
B2 = sx - 1j * np.diag([3.0, 1.0]); rho2 = np.array([1.0, 2.0]); V2 = np.diag(np.sqrt(rho2) / 2).astype(complex)
P1 = np.diag(1 / rho2)
S2 = 2 * V2 @ P1 @ V2.conj().T; T2 = 4 * V2 @ P1 @ P1 @ V2.conj().T
A02 = B2 - 1j * S2; z02 = np.trace(A02) / 2; N2 = A02 - z02 * np.eye(2)
Da = np.array([0.5, -0.3])
W2 = 4 * V2 @ P1 @ np.diag(Da) @ P1 @ V2.conj().T
pred2 = 4 * (z02 * np.trace(N2 @ T2) - np.trace(N2 @ W2))
vals2 = []
for r in [1e3, 1e4, 1e5]:
    zp, zm = slow_pair(full(B2, V2, rho2, r, Da=Da), z02)
    vals2.append(complex(r * (zp - zm) ** 2))
r1["unequal detunings (0.5,-0.3), E2 with alpha=2"] = {"pred 4tr(N(z0T-W))": [pred2.real, pred2.imag],
                                                       "r(z+-z-)^2": [[v.real, v.imag] for v in vals2]}
ck.below("R1: unequal detunings: relative error at r=1e5", abs(vals2[-1] - pred2) / abs(pred2), 2e-3)
pred2_nodet = 4 * z02 * np.trace(N2 @ T2)
ck.true("R1: unequal detunings change κ₁ (W term is not negligible)", abs(pred2 - pred2_nodet) > 0.1 * abs(pred2_nodet))
out["R1_detuning"] = r1

# ------------------------------------------------------------ R2 response bound with D = 0
B0 = sx.copy()  # no local loss
rho0 = np.array([1.0, 2.0]); V0 = np.diag(np.sqrt(rho0) / 2).astype(complex)
S0 = 2 * V0 @ np.diag(1 / rho0) @ V0.conj().T  # = 1/2
A00 = B0 - 1j * S0
s_min = float(np.linalg.eigvalsh(S0).min())  # D + S = S here
V2n = float(np.linalg.norm(V0, 2) ** 2); rmin = float(rho0.min())
R_ = float(np.linalg.norm(B0, 2) + 2 * V2n / rmin)
dd = s_min / 2
Cp = 4 * V2n * (R_ + dd) / (rmin ** 2 * dd ** 2)
r0 = 2 * (R_ + dd) / rmin
grid = np.linspace(-40, 40, 8001)


def chi(M, om):
    return np.linalg.inv(om * np.eye(2) - M)


def sigma(V, rho, r, om, Da=None):
    Dd = np.zeros(len(rho)) if Da is None else np.asarray(Da)
    return r * V @ np.diag(1 / (om - Dd + 0.5j * r * rho)) @ V.conj().T


r2 = {"C'": Cp, "r0": r0, "s_min": s_min, "rows": []}
for r in [max(r0, 10.0), 30.0, 100.0, 1e3, 1e4]:
    e = max(np.linalg.norm(chi(B0 + sigma(V0, rho0, r, om), om) - chi(A00, om), 2) for om in grid)
    r2["rows"].append({"r": r, "r*sup": float(r * e)})
    ck.true(f"R2: D=0, r={r:.0f} ≥ r0: r*sup||chi_r-chi_inf|| ≤ C'", r * e <= Cp)
out["R2_no_local_loss"] = r2

# ------------------------------------------------------------ R3 unequal temperatures
E = np.diag([0.5, -0.5]).astype(complex)


def full_S(m, r, om):
    n, mm = 2, m.V.shape[1]
    A = m.full(r)
    Dd = -np.imag(np.diag(m.B))
    L = np.diag(np.concatenate([np.sqrt(2 * Dd), np.sqrt(r * m.rho)])).astype(complex)
    G = np.linalg.inv(om * np.eye(n + mm) - A)
    return np.eye(n + mm) - 1j * L.T @ G @ L, L


def Fdisp_full(d, eta, r, om, ns, na, h=1e-6):
    Sp, _ = full_S(common_aux(d + h, eta), r, om)
    Sm, _ = full_S(common_aux(d - h, eta), r, om)
    S0_, _ = full_S(common_aux(d, eta), r, om)
    dS = (Sp - Sm) / (2 * h)
    col = dS[:, 0]
    nu = np.array([2 * ns + 1, 2 * ns + 1, 2 * na + 1])
    Cinv = S0_ @ np.diag(1 / nu) @ S0_.conj().T          # (S N S†)⁻¹ = S N⁻¹ S†
    return float(4 * np.real(np.vdot(col, Cinv @ col)))


def Fdisp_chi(d, eta, r, om, ns, na):
    m = common_aux(d, eta)
    Dd = np.diag(-np.imag(np.diag(m.B)))
    if r == np.inf:
        X = np.linalg.inv(om * np.eye(2) - m.A0); imS = -m.S
    else:
        Sg = m.Sigma(om, r); X = np.linalg.inv(om * np.eye(2) - m.B - Sg); imS = (Sg - Sg.conj().T) / 2j
    w = E @ X @ (np.sqrt(2 * Dd[0, 0]) * np.array([1, 0], complex))
    Pi = 2 * Dd / (2 * ns + 1) + 2 * (-imS) / (2 * na + 1)
    return float(4 * np.real(np.vdot(w, X @ Pi @ X.conj().T @ w)))


ns, na = 0.0, 5.0
dev = 0.0
for r in [10.0, 100.0, 1e3]:
    for om in np.linspace(-6, 6, 25):
        a = Fdisp_full(-1.0, 1.0, r, om, ns, na); b = Fdisp_chi(-1.0, 1.0, r, om, ns, na)
        dev = max(dev, abs(a - b) / max(abs(b), 1e-12))
ck.below("R3: F_disp from full S with unequal occupations equals the χ-only formula (relative)", dev, 1e-6)
g3 = np.linspace(-30, 30, 3001)
Finf = np.array([Fdisp_chi(-1.0, 1.0, np.inf, om, ns, na) for om in g3])
conv = []
for r in [1e2, 1e3, 1e4, 1e5]:
    Fr = np.array([Fdisp_chi(-1.0, 1.0, r, om, ns, na) for om in g3])
    conv.append(float(r * np.max(np.abs(Fr - Finf))))
out["R3_unequal_temperatures"] = {"n_s": ns, "n_a": na, "max rel dev full vs chi formula": dev,
                                  "r*sup|F_disp,r - F_disp,inf| for r=1e2..1e5": conv,
                                  "max_omega F_disp,inf": float(Finf.max())}
ck.close("R3: r*sup|ΔF_disp| converges (O(1/r))", conv[-2], conv[-1], 0.02 * conv[-1])

# ------------------------------------------------------------ R4 ring-down conditioning (full model)
# Port-1 impulse response of the full (2+m)-mode model, s(t) = -2κ_p [e^{-iA_r t}]_{11}, at the nominal
# Markovian EP of E1. Near an EP the slow part is exactly e^{-i z̄ t}[a cos(√Δ t/2) + b sin(√Δ t/2)/(√Δ/2)],
# with Δ = (z+ - z-)² complex; both functions are even in √Δ, hence analytic in Δ. We fit (z̄, Δ, a, b) and
# compute the Cramér–Rao bound for complex Δ in complex white noise, per unit integrated SNR = ∫|s|²dt / S_noise.


def _C(D, t):
    return np.cos(np.sqrt(D + 0j) * t / 2)


def _Sn(D, t):
    sq = np.sqrt(D + 0j)
    return np.sin(sq * t / 2) / (sq / 2)


def _model(th, t):
    zb = th[0] + 1j * th[1]; D = th[2] + 1j * th[3]; a = th[4] + 1j * th[5]; b = th[6] + 1j * th[7]
    return np.exp(-1j * zb * t) * (a * _C(D, t) + b * _Sn(D, t))


kp = 3.0
r4 = []
for r in [30.0, 100.0]:
    A = m1.full(r); w, Vv = np.linalg.eig(A); Vi = np.linalg.inv(Vv)
    t = np.linspace(0, 12 / 2.5, 24001); dt = t[1] - t[0]
    s_full = -2 * kp * np.einsum('k,kt,k->t', Vv[0, :], np.exp(-1j * np.outer(w, t)), Vi[:, 0])
    ev = w[np.argsort(abs(w + 2.5j))][:2]; zb = ev.mean(); D = (ev[0] - ev[1]) ** 2
    mask = t >= 20 / (r / 2)
    Mb = np.stack([np.exp(-1j * zb * t) * _C(D, t), np.exp(-1j * zb * t) * _Sn(D, t)], 1)
    (a, b), *_ = np.linalg.lstsq(Mb[mask], s_full[mask], rcond=None)
    th = np.array([zb.real, zb.imag, D.real, D.imag, a.real, a.imag, b.real, b.imag])
    # Discard the fast transient before both validation and Fisher integration.
    t = t[mask]; s_full = s_full[mask]
    s0 = _model(th, t)
    fitres = float(np.sqrt(np.sum(abs(s0 - s_full) ** 2) / np.sum(abs(s_full) ** 2)))
    Jm = []
    for kk in range(8):
        hh = 1e-6 * max(1, abs(th[kk])); tp = th.copy(); tm = th.copy(); tp[kk] += hh; tm[kk] -= hh
        Jm.append((_model(tp, t) - _model(tm, t)) / (2 * hh))
    Jm = np.array(Jm)
    F = 2 * np.real(Jm.conj() @ Jm.T) * dt / (np.sum(abs(s0) ** 2) * dt)
    var_joint = np.trace(np.linalg.inv(F)[2:4, 2:4])
    var_known = np.trace(np.linalg.inv(F[2:4, 2:4]))
    snr_j = var_joint / (0.1 * abs(D)) ** 2; snr_k = var_known / (0.1 * abs(D)) ** 2
    r4.append({"r": r, "retained time window [1/J]": [float(t[0]), float(t[-1])],
               "Delta": [D.real, D.imag], "fit residual of near-EP form": fitres,
               "SNR dB, only Delta unknown": float(10 * np.log10(snr_k)),
               "SNR dB, z̄, Delta, a, b fitted jointly": float(10 * np.log10(snr_j))})
    ck.below(f"R4: r={r:.0f}: near-EP two-pole form reproduces the full-model ring-down", fitres, 1e-6)
    ck.true(f"R4: r={r:.0f}: joint fit requires more SNR than known-nuisance fit", snr_j > snr_k)
out["R4_ringdown"] = {"signal": "port-1 impulse response of the full model, E1 at nominal Markovian EP",
                      "precision target": "sqrt(var(Re Delta)+var(Im Delta)) / |Delta| = 10%",
                      "SNR convention": "retained-tail energy / circular complex noise spectral density", "rows": r4}
ck.true("R4: required SNR decreases at smaller r", r4[0]["SNR dB, only Delta unknown"] < r4[1]["SNR dB, only Delta unknown"])

# ------------------------------------------------------------ R5 counter-rotating shift
J = 1.0; w0 = 5000.0  # ω₀/2π = 5 GHz, J/2π = 1 MHz
r5 = []
for r in [30.0, 100.0, 300.0]:
    g2 = J * (r * J) / 4
    r5.append({"r": r, "Bloch-Siegert-type shift g^2/omega0 [J]": g2 / w0, "memory EP shift 5J/r [J]": 5 * J / r,
               "ratio": (g2 / w0) / (5 * J / r)})
out["R5_counter_rotating"] = {"omega0/J": w0, "rows": r5}
ck.true("R5: at r=100 the counter-rotating shift is ≤ 15% of the memory shift", r5[1]["ratio"] <= 0.15)

# ------------------------------------------------------------ R6 dark-mode criterion
A0c = np.array([[-2j, 1], [1, 0]])
evc = np.linalg.eigvals(A0c)
supc = max(np.linalg.norm(np.linalg.inv(om * np.eye(2) - A0c), 2) for om in np.linspace(-50, 50, 20001))
out["R6_dark_mode_counterexample"] = {"A0": "[[-2i,1],[1,0]] (h=σx, D+S=diag(2,0))", "eigenvalues": [[e.real, e.imag] for e in evc],
                                      "sup_omega ||chi_inf||": float(supc)}
ck.true("R6: D+S singular but no real-axis pole (both eigenvalues at -i)", all(abs(e.imag + 1) < 1e-6 for e in evc))
ck.true("R6: chi_inf bounded on the real axis", supc < 10)

ck.finish(out)
with open(os.path.join(RES, "robustness.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "checks"}, indent=1)[:4000])
ck.exit()
