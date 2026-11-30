"""Paper Fig. 1: device schematic (two resonators, a lossy auxiliary mode of finite bandwidth, ports).
Output: ../figures/fig1_schematic.{pdf,png}.
Run: cd code && MPLCONFIGDIR=.mpl python3 schematic.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle

FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.size": 8})
fig = plt.figure(figsize=(3.4, 1.55))
ax = fig.add_axes([0.0, 0.0, 0.68, 1])
ax.set_xlim(-0.25, 7.05); ax.set_ylim(0, 4.1); ax.set_aspect("equal"); ax.axis("off")


def arrow(p, q, style="<->", color="k", lw=0.9, ls="-", rad=0.0):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=7, color=color, lw=lw,
                                 linestyle=ls, connectionstyle=f"arc3,rad={rad}"))


# system resonators
for x, lab in [(1.6, "$a_1$"), (5.2, "$a_2$")]:
    ax.add_patch(Circle((x, 2.9), 0.55, fill=False, lw=1.6, color="C0"))
    ax.text(x, 2.9, lab, ha="center", va="center", fontsize=9)
arrow((2.2, 2.9), (4.6, 2.9))
ax.text(3.4, 3.05, r"$J$", ha="center", va="bottom")
# local losses
for x, lab in [(1.6, r"$D_{11}$"), (5.2, r"$D_{22}$")]:
    arrow((x, 3.45), (x, 3.95), style="->", color="0.45", ls="--")
    ax.text(x + 0.12, 3.75, lab, color="0.35", fontsize=7, va="center")
# auxiliary (pseudo)mode
ax.add_patch(Circle((3.4, 1.3), 0.45, fill=True, lw=1.4, color="C3", alpha=0.18))
ax.add_patch(Circle((3.4, 1.3), 0.45, fill=False, lw=1.4, color="C3"))
ax.text(3.4, 1.3, "$c$", ha="center", va="center", fontsize=9)
arrow((2.0, 2.45), (3.0, 1.6), color="C3")
arrow((4.8, 2.45), (3.8, 1.6), color="C3")
ax.text(2.25, 1.85, r"$g_1$", color="C3", ha="right")
ax.text(4.55, 1.85, r"$g_2$", color="C3", ha="left")
# auxiliary decay into broadband channel
ax.add_patch(Rectangle((2.2, 0.05), 2.4, 0.28, color="0.85"))
arrow((3.4, 0.85), (3.4, 0.36), style="->", color="C3", lw=1.2)
ax.text(3.55, 0.6, r"$\kappa_a=r\rho$", color="C3", fontsize=7, va="center")
ax.text(3.4, 0.19, "broadband channel", ha="center", va="center", fontsize=6)
# ports
ax.plot([0.2, 0.2], [2.0, 3.8], color="0.3", lw=1.6)
ax.plot([6.6, 6.6], [2.0, 3.8], color="0.3", lw=1.6)
arrow((0.25, 2.9), (1.02, 2.9), style="<->", color="0.3", lw=0.7)
arrow((6.55, 2.9), (5.78, 2.9), style="<->", color="0.3", lw=0.7)
ax.text(0.2, 1.9, "port 1", fontsize=6, va="top", ha="center")
ax.text(6.6, 1.9, "port 2", fontsize=6, va="top", ha="center")
ax.text(-0.2, 3.95, "(a)", fontsize=8, va="top")

# (b) reservoir spectrum
bx = fig.add_axes([0.74, 0.17, 0.245, 0.7])
w = np.linspace(-6, 6, 400)
for kap, ls, lab in [(2.0, "-", r"finite $r$"), (7.0, "--", r"larger $r$")]:
    bx.plot(w, (kap / 2) ** 2 / (w**2 + (kap / 2) ** 2), ls, color="C3", lw=1, label=lab)
bx.axhline(1, color="k", lw=0.6, ls=":")
bx.axvspan(-0.5, 0.5, color="C0", alpha=0.2)
bx.text(3.5, 1.05, "Markov", ha="center", fontsize=5.5)
bx.set_xticks([0]); bx.set_xticklabels([r"$\omega_0$"])
bx.set_yticks([])
bx.set_ylabel(r"$J_{\rm res}(\omega)$", labelpad=1)
bx.set_ylim(-0.75, 1.3)
bx.legend(frameon=False, fontsize=5, loc="lower center", handlelength=1.4)
bx.text(-0.25, 1.0, "(b)", transform=bx.transAxes, fontsize=8)
for ext in ["pdf", "png"]:
    fig.savefig(os.path.join(FIG, f"fig1_schematic.{ext}"), dpi=250)
print("[schematic] wrote figures/fig1_schematic.{pdf,png}")
