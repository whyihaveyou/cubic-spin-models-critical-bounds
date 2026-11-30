"""Figure 1: rigorous regions for Ashkin--Teller (a) and Blume--Capel windows (b)."""

from fractions import Fraction as F
from pathlib import Path
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from at_potts_windows import R_MINUS, R_PLUS, sigma_fourth, rho_fourth, edge_value, POTTS_UPPER
from bc_windows import STRIPS, ZERO_FIELD

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "Times", "STIXGeneral"],
    "mathtext.fontset": "stix", "font.size": 9.5, "axes.labelsize": 10.5,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "legend.fontsize": 8.5, "legend.frameon": False,
})
rm, rp = float(R_MINUS), float(R_PLUS)


def threshold(pred, lo, hi):
    for _ in range(50):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if pred(mid) else (mid, hi)
    return hi


fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw={"wspace": 0.3})

# (a) Ashkin--Teller in the (e^{2J}, e^{2U}) plane
s_grid = np.linspace(1.0, 10.0, 220)
sq = [threshold(lambda r: sigma_fourth(F(r), F(s)) > R_PLUS**4, 1.0, 1.7) for s in s_grid]
ed = [threshold(lambda r: edge_value(r, s) > rp, 1.0, 1.7) for s in s_grid]
r_grid = np.linspace(1.0, 1.7, 160)
r_grid = np.sort(np.append(r_grid, math.sqrt(rm)))
rho = [threshold(lambda s: rho_fourth(F(r), F(s)) > R_PLUS**4, 1.0, 1.7) for r in r_grid]
x0 = math.sqrt(rm)
ax.axvspan(1.0, x0, color="#e3edf8", lw=0)
rho_arr = np.array(rho)
mask = r_grid <= x0
ax.fill_between(r_grid[mask], rho_arr[mask], 10.0, color="#a9c6e8", lw=0)
ax.fill_betweenx(s_grid, sq, 1.7, color="#f6d2cc", lw=0)
ax.plot(sq, s_grid, color="#b2382b", lw=1.8, label=r"$\sigma$ ordered (square trace)")
ax.plot(ed, s_grid, color="#b2382b", lw=1.2, ls="--", label=r"$\sigma$ ordered (single-edge trace)")
ax.plot(r_grid, rho, color="#2f7d32", lw=1.8, label=r"$\rho$ ordered")
ax.axvline(x0, color="#2b5d9b", lw=1.4, label=r"$\sigma$ disordered")
ax.plot([1, 1.7], [1, 1.7], color="0.35", lw=1, ls=":")
vp = math.sqrt(float(POTTS_UPPER))
ax.plot([x0, vp], [x0, vp], color="k", lw=3.2, solid_capstyle="butt")
ax.annotate(r"$q=4$ Potts ($U=J$)", xy=(1.40, 1.40), xytext=(1.42, 2.4), fontsize=8.5,
            arrowprops=dict(arrowstyle="-", color="0.3", lw=0.8))
ax.text(1.12, 4.3, "$\\rho$ ordered,\n$\\sigma$ disordered", fontsize=8.5, ha="center", color="#1f4e79")
ax.text(1.12, 1.25, "$\\sigma$ disordered", fontsize=8, ha="center", color="#1f4e79")
ax.text(1.56, 4.3, "$\\sigma$ ordered", fontsize=8.5, ha="center", color="#8a2a20")
ax.set_xlim(1.0, 1.7); ax.set_ylim(1.0, 7.5); ax.set_yticks(range(1, 8))
ax.set_xlabel(r"$e^{2J}$"); ax.set_ylabel(r"$e^{2U}$")
ax.legend(loc="lower center", ncol=2, columnspacing=0.8, handlelength=1.5, fontsize=7.8, bbox_to_anchor=(0.5, 1.01), borderaxespad=0.2)
ax.text(0.025, 0.95, "(a)", transform=ax.transAxes, fontsize=10.5, va="top")

# (b) Blume--Capel: windows for the critical temperature k_B T_c / J = 1 / K_c versus D/J
lo_edges, hi_edges, xs = [], [], []
for k in sorted(STRIPS, reverse=True):
    zm, zp = STRIPS[k]
    xs.append(-(k + 1)); lo_edges.append(1 / math.log(float(zp))); hi_edges.append(1 / math.log(float(zm)))
xs.append(0); lo_edges.append(lo_edges[-1]); hi_edges.append(hi_edges[-1])
bx.fill_between(xs, lo_edges, hi_edges, step="post", color="#d9d9d9", lw=0, label="critical window")
bx.step(xs, lo_edges, where="post", color="0.25", lw=1.0)
bx.step(xs, hi_edges, where="post", color="0.25", lw=1.0)
for x in range(-5, 0):
    bx.plot([x, x], [lo_edges[x + 6], hi_edges[x + 5]], color="0.25", lw=0.6, ls=":")
zm, zp = ZERO_FIELD
bx.errorbar([0], [(1 / math.log(float(zp)) + 1 / math.log(float(zm))) / 2],
            yerr=[[(1 / math.log(float(zm)) - 1 / math.log(float(zp))) / 2]], fmt="none",
            ecolor="k", elinewidth=2.2, capsize=4, capthick=1.6, clip_on=False, zorder=5)
t_univ = 2 / math.log(rm)
bx.axhline(t_univ, color="#2b5d9b", lw=1.3, ls="--", label=r"$T_c<2/\log R_-$, all $D$")
bx.plot(0, 3.1962, "o", ms=5, mfc="white", mec="#b2382b", mew=1.4, clip_on=False, zorder=6,
        label=r"Monte Carlo, $D=0$")
bx.text(-3.0, 2.75, "ordered", fontsize=9, ha="center", color="0.3")
bx.text(-1.7, 4.45, "disordered", fontsize=9, ha="center", color="0.3")
bx.set_xlim(-6.2, 0.3); bx.set_ylim(2.6, 4.95); bx.set_yticks([3.0, 3.5, 4.0, 4.5])
bx.set_xticks(range(-6, 1)); bx.set_xlabel(r"$D/J$"); bx.set_ylabel(r"$k_BT_c/J$")
bx.legend(loc="lower center", ncol=2, columnspacing=0.8, handlelength=1.5, fontsize=7.8, bbox_to_anchor=(0.5, 1.01), borderaxespad=0.2)
bx.text(0.025, 0.95, "(b)", transform=bx.transAxes, fontsize=10.5, va="top")

out = Path(__file__).resolve().parents[1] / "paper" / "fig_phase_windows.pdf"
fig.savefig(out, bbox_inches="tight")
print(f"wrote {out.name}")
