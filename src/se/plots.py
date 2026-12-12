"""Figures for the README and the report. Plain matplotlib, no styling tricks."""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle

from . import case14, measurements as M

INK = "#1f2933"
GRID = "#d5dbe1"
REF = "#8a94a0"
EST = "#0f6fb5"
ACCENT = "#c2410c"
OK = "#166534"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "axes.titlesize": 10,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "xtick.color": INK,
    "ytick.color": INK,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})

#: Hand-placed bus coordinates (km-ish), laid out like the classic IEEE 14 figure.
BUS_XY = {
    1: (0.0, 6.2), 2: (2.2, 7.4), 3: (4.4, 7.6), 4: (3.3, 5.4), 5: (1.1, 5.0),
    6: (5.6, 5.6), 7: (5.6, 3.6), 8: (7.6, 4.4), 9: (7.4, 2.2), 10: (9.4, 3.0),
    11: (7.0, 0.6), 12: (3.2, 2.6), 13: (4.6, 1.2), 14: (9.4, 0.8),
}


def _outward(bus: int, distance: float = 1.0) -> tuple[float, float]:
    """Unit vector pointing away from the centre of the drawing, per bus."""
    xs = np.array([p[0] for p in BUS_XY.values()])
    ys = np.array([p[1] for p in BUS_XY.values()])
    x, y = BUS_XY[bus]
    dx, dy = x - xs.mean(), y - ys.mean()
    norm = np.hypot(dx, dy) or 1.0
    return dx / norm * distance, dy / norm * distance


def _draw_network(ax, meas: M.MeasurementSet | None = None, title: str = "") -> None:
    for br in case14.branches():
        x1, y1 = BUS_XY[br.fbus]
        x2, y2 = BUS_XY[br.tbus]
        if br.ratio != 1.0:
            # transformer: two touching circles, placed along the branch axis
            dx, dy = x2 - x1, y2 - y1
            length = np.hypot(dx, dy)
            ux, uy = dx / length, dy / length
            cx, cy = x1 + dx * 0.45, y1 + dy * 0.45
            r = 0.12
            ax.plot([x1, cx - r * ux], [y1, cy - r * uy], color=INK, lw=1.0, zorder=1)
            ax.plot([cx + r * ux, x2], [cy + r * uy, y2], color=INK, lw=1.0, zorder=1)
            ax.add_patch(Circle((cx - r * ux, cy - r * uy), r, fill=False, ec=INK, lw=1.0, zorder=2))
            ax.add_patch(Circle((cx + r * ux, cy + r * uy), r, fill=False, ec=INK, lw=1.0, zorder=2))
        else:
            ax.plot([x1, x2], [y1, y2], color=INK, lw=1.0, zorder=1)

    measured_v = {m.bus for m in (meas.items if meas else []) if m.kind == "V"}
    measured_inj = {m.bus for m in (meas.items if meas else []) if m.kind in ("P", "Q")}
    measured_flow = {m.branch for m in (meas.items if meas else []) if m.kind in ("Pf", "Qf", "Pt", "Qt")}

    for br in case14.branches():
        if br.index + 1 in measured_flow:
            x1, y1 = BUS_XY[br.fbus]
            x2, y2 = BUS_XY[br.tbus]
            mx, my = x1 + (x2 - x1) * 0.5, y1 + (y2 - y1) * 0.5
            ax.add_patch(Rectangle((mx - 0.09, my - 0.09), 0.18, 0.18, fc=ACCENT, ec="none", zorder=3))

    for b, (x, y) in BUS_XY.items():
        is_gen = b in [g.bus for g in case14.gens()]
        ax.add_patch(Circle((x, y), 0.22, fc="white", ec=INK, lw=1.2, zorder=4))
        ax.text(x, y - 0.03, str(b), ha="center", va="center", fontsize=7.5, zorder=5, color=INK)
        if is_gen:
            ax.plot([x - 0.13, x + 0.13], [y + 0.30, y + 0.30], color=INK, lw=1.4, zorder=4)
            ax.plot([x, x], [y + 0.22, y + 0.30], color=INK, lw=1.0, zorder=4)
        ux, uy = _outward(b)
        if b in measured_v:
            ax.plot([x + ux * 0.52], [y + uy * 0.52], marker="^", ms=4.6, color=EST, zorder=6,
                    markeredgecolor="white", markeredgewidth=0.4)
        if b in measured_inj:
            ax.add_patch(FancyArrowPatch((x + ux * 0.60, y + uy * 0.60), (x + ux * 0.24, y + uy * 0.24),
                                         arrowstyle="-|>", mutation_scale=7, color=ACCENT, lw=0.9, zorder=5))

    handles = [
        Line2D([], [], marker="^", ls="none", color=EST, ms=5, label="tension mesurée"),
        Line2D([], [], marker=">", ls="none", color=ACCENT, ms=5, label="injection P/Q mesurée"),
        Line2D([], [], marker="s", ls="none", color=ACCENT, ms=5, label="flux de branche mesuré"),
        Line2D([], [], color=INK, lw=1.0, label="ligne"),
        Line2D([], [], marker="o", ls="none", mfc="white", mec=INK, ms=6, label="transformateur (tap)"),
    ]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.02), ncol=5,
              frameon=False, fontsize=8, handletextpad=0.4, columnspacing=1.4)
    ax.set_xlim(-0.9, 10.3)
    ax.set_ylim(-0.6, 8.4)
    ax.set_aspect("equal")
    ax.axis("off")
    if title:
        ax.set_title(title, loc="left", pad=6)


def figure_network(meas: M.MeasurementSet, path: str) -> None:
    fig, ax = plt.subplots(figsize=(9.0, 6.2))
    _draw_network(ax, meas, "IEEE 14 bus - jeu de mesures SCADA (53 canaux)")
    fig.text(0.5, 0.005,
             "Données de réseau : MATPOWER case14 (IEEE 14 bus). Mesures synthétiques, bruit gaussien seedé.",
             fontsize=7.5, color="#5b6570", ha="center")
    fig.subplots_adjust(left=0.02, right=0.98, top=0.94, bottom=0.07)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def figure_estimate(vm_ref, va_ref, vm_est, va_est, path: str, noise_label: str) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(9.0, 6.4), sharex=True)
    buses = np.arange(1, 15)
    ax = axes[0]
    ax.plot(buses, vm_ref, color=REF, lw=1.6, marker="o", ms=4, label="référence (load flow)")
    ax.plot(buses, vm_est, color=EST, lw=1.2, marker="s", ms=4, label="estimé (WLS)")
    for b, r, e in zip(buses, vm_ref, vm_est):
        ax.plot([b, b], [r, e], color=EST, lw=0.8, alpha=0.5)
    ax.set_ylabel("tension [pu]")
    ax.set_title(f"Tension et angle : référence contre estimé ({noise_label})", loc="left")
    ax.grid(axis="y")
    ax.legend(frameon=False, loc="lower right", fontsize=8)

    ax = axes[1]
    va_ref_deg = np.rad2deg(va_ref)
    va_est_deg = np.rad2deg(va_est)
    ax.plot(buses, va_ref_deg, color=REF, lw=1.6, marker="o", ms=4, label="référence")
    ax.plot(buses, va_est_deg, color=EST, lw=1.2, marker="s", ms=4, label="estimé")
    ax.set_ylabel("angle [deg]")
    ax.set_xlabel("bus")
    ax.grid(axis="y")
    ax.set_xticks(buses)
    ax.legend(frameon=False, loc="lower left", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def figure_error_vs_noise(levels, rms_v, max_v, rms_th, max_th, path: str) -> None:
    levels = np.asarray(levels, dtype=float)
    rms_v, max_v = np.asarray(rms_v, dtype=float), np.asarray(max_v, dtype=float)
    rms_th, max_th = np.asarray(rms_th, dtype=float), np.asarray(max_th, dtype=float)
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.6))
    ax = axes[0]
    ax.plot(levels, max_v * 1e3, color=EST, lw=1.6, marker="o", ms=4, label="erreur max")
    ax.plot(levels, rms_v * 1e3, color=ACCENT, lw=1.4, marker="s", ms=4, label="erreur RMS")
    ax.set_xlabel("niveau de bruit (× sigma nominal)")
    ax.set_ylabel("erreur de tension [m pu]")
    ax.set_title("Tension", loc="left")
    ax.grid(axis="y")
    ax.legend(frameon=False, fontsize=8)

    ax = axes[1]
    ax.plot(levels, max_th, color=EST, lw=1.6, marker="o", ms=4, label="erreur max")
    ax.plot(levels, rms_th, color=ACCENT, lw=1.4, marker="s", ms=4, label="erreur RMS")
    ax.set_xlabel("niveau de bruit (× sigma nominal)")
    ax.set_ylabel("erreur d'angle [deg]")
    ax.set_title("Angle", loc="left")
    ax.grid(axis="y")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def figure_residuals(normalized: np.ndarray, path: str) -> None:
    fig, ax = plt.subplots(figsize=(5.4, 3.4))
    ax.hist(normalized, bins=14, density=True, color=EST, alpha=0.75, edgecolor="white", lw=0.6)
    x = np.linspace(-4, 4, 300)
    ax.plot(x, np.exp(-x**2 / 2) / np.sqrt(2 * np.pi), color=ACCENT, lw=1.4, label="N(0,1)")
    ax.set_xlabel("résidu normalisé (z - h(x)) / sigma")
    ax.set_ylabel("densité")
    ax.set_title("Résidus après estimation", loc="left")
    ax.grid(axis="y")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def figure_convergence(histories: dict[str, list[float]], path: str) -> None:
    fig, ax = plt.subplots(figsize=(5.4, 3.4))
    colors = [ACCENT, EST, OK, "#7c3aed"]
    for (label, hist), color in zip(histories.items(), colors):
        ax.semilogy(range(1, len(hist) + 1), np.maximum(hist, 1e-12), marker="o", ms=3.5,
                    lw=1.4, color=color, label=label)
    ax.set_xlabel("itération Gauss-Newton")
    ax.set_ylabel("J(x) = somme des résidus normalisés au carré")
    ax.set_title("Convergence de l'estimateur", loc="left")
    ax.grid(axis="y", which="both")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
