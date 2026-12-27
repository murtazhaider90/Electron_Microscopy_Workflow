"""Draw the diagrams of the microscopy physics page.

    python docs/figures/physics_figures.py

Writes ``docs/images/physics_*.svg`` in the style of ``math_figures.py``. The curves are
calculated from the formulas in the page.
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from math_figures import BLUE, DARK, GREY, ORANGE, OUT, arrow, canvas, label

GREEN = "#4B7F52"


def save(figure, name):
    figure.savefig(OUT / f"physics_{name}.svg", metadata={"Date": None})
    plt.close(figure)


def multislice():
    """The specimen cut into slices: transmit, propagate, repeat."""
    figure, ax = canvas(8.6, 3.7)
    rng = np.random.default_rng(3)
    for n in range(4):
        x = 1.6 + 1.7 * n
        ax.add_patch(Rectangle((x, 0), 1.7, 3, fc="none", ec="#BBBBBB", lw=1))
        ax.plot([x, x], [0, 3], color=BLUE, lw=3)
        ax.plot(x + rng.uniform(0.3, 1.4, 6), np.linspace(0.3, 2.7, 6), "o", ms=8, color=GREY, alpha=0.35, mec="none")
        label(ax, (x, 3.28), f"$t_{n + 1}$", BLUE, fontsize=12)
        arrow(ax, (x + 0.15, -0.35), (x + 1.55, -0.35), ORANGE, 1.4)
        label(ax, (x + 0.85, -0.62), "P" if n else "P(δz)", ORANGE)
    for y in np.linspace(0.4, 2.6, 5):
        arrow(ax, (0.2, y), (1.3, y), DARK, 1)
    label(ax, (0.72, 3.28), "plane wave\nor probe", DARK)
    waves = np.linspace(0.15, 2.85, 200)
    for n in range(3):
        ax.plot(8.75 + 0.3 * n + 0.07 * np.sin(5 * waves + n) + 0.05 * np.cos(11 * waves), waves, color=DARK, lw=1)
    label(ax, (9.1, 3.28), "exit wave", DARK)
    label(
        ax,
        (5, -1.02),
        "blue: the slice's whole projected potential changes the phase;  orange: free space over the slice thickness",
        GREY,
    )
    ax.set_xlim(0, 9.9)
    ax.set_ylim(-1.2, 3.65)
    save(figure, "multislice")


def transfer():
    """Transfer of the uncorrected 300 kV lens at Scherzer defocus."""
    lam, cs, spread, angular = 0.0196875, 1.2e7, 8.0, 5e-4
    defocus = np.sqrt(1.5 * cs * lam)
    k = np.linspace(0, 1.0, 4000)
    alpha = lam * k
    chi = 2 * np.pi / lam * (-defocus * alpha**2 / 2 + cs * alpha**4 / 4)
    slope = 2 * np.pi / lam * (-defocus * alpha + cs * alpha**3)
    temporal, spatial = np.exp(-((np.pi * lam * spread * k**2 / 2) ** 2)), np.exp(-((angular * slope / 2) ** 2))
    figure, ax = plt.subplots(figsize=(8.2, 3.9), layout="constrained")
    ax.axhline(0, color="#BBBBBB", lw=1)
    ax.plot(k, np.sin(chi), color="#BBBBBB", lw=1, label=r"$\sin\chi$, perfect coherence")
    ax.plot(k, np.sin(chi) * temporal * spatial, color=BLUE, lw=1.8, label=r"$E_t\,E_s\sin\chi$")
    ax.plot(k, temporal, color=GREEN, lw=1.4, ls="--", label=r"$E_t$, $\Delta$ = 8 Å")
    ax.plot(k, spatial, color=ORANGE, lw=1.4, ls="--", label=r"$E_s$, $\alpha_s$ = 0.5 mrad")
    point = (6 / (cs * lam**3)) ** 0.25
    ax.axvline(point, color=DARK, lw=1, ls=":")
    ax.text(
        point + 0.012,
        -0.93,
        "point resolution\n1/(1.98 Å)",
        color=DARK,
        va="bottom",
        bbox=dict(fc="white", ec="none", pad=1.5),
    )
    ax.set_xlim(0, 1)
    ax.set_ylim(-1.05, 1.08)
    ax.set_xlabel("Spatial frequency (1/Å)")
    ax.set_ylabel("Transfer")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
    save(figure, "transfer")


def defocus_planes():
    """Where defocus is measured from, for an image and for a probe."""
    figure, (left, right) = canvas(9.4, 4.4, 2)
    for ax, title in ((left, "Image: the lens looks at the exit face"), (right, "Probe: formed at the entrance face")):
        ax.add_patch(Rectangle((0, 0), 3, 4, fc="none", ec=DARK, lw=1.4))
        ax.add_patch(Rectangle((0.7, 1.5), 1.6, 1.3, fc=GREY, alpha=0.25, ec=GREY))
        ax.plot([-0.25, 3.25], [2.15, 2.15], color=BLUE, lw=1.4, ls="--")
        label(ax, (-0.32, 2.15), "middle of\nthe specimen", BLUE, ha="right")
        label(ax, (-0.32, 4.0), "entrance face", GREY, ha="right")
        label(ax, (-0.32, 0), "exit face", GREY, ha="right")
        arrow(ax, (-1.6, 3.6), (-1.6, 2.75), DARK, 1.2)
        label(ax, (-1.75, 3.2), "beam, +z", DARK, ha="right")
        ax.set_title(title, fontsize=11)
        ax.set_xlim(-3.2, 5.6)
        ax.set_ylim(-0.35, 4.35)
    focus = 3.15  # underfocus: the lens is focused on a plane before the middle
    left.plot([-0.05, 3.05], [focus, focus], color=ORANGE, lw=1.6)
    label(left, (4.15, focus + 0.02), "plane in focus,\nunderfocus", ORANGE)
    for x, a, b, text, colour in ((3.25, 2.15, focus, "Δf", ORANGE), (3.25, 0, 2.15, "added: d", BLUE)):
        arrow(left, (x, a), (x, b), colour, 1.2, "<|-|>")
        label(left, (x + 0.15, (a + b) / 2 - (0.12 if colour == ORANGE else 0)), text, colour, ha="left")
    focus = 1.15
    right.fill([0.35, 2.65, 1.5], [4, 4, focus], color=ORANGE, alpha=0.18, lw=0)
    right.fill([1.5, 1.07, 1.93], [focus, 0, 0], color=ORANGE, alpha=0.18, lw=0)
    right.plot(1.5, focus, "o", color=ORANGE, ms=6)
    for x, a, b, text, colour in ((3.25, 2.15, 4, "added: d", BLUE), (3.25, focus, 2.15, "Δf", ORANGE)):
        arrow(right, (x, b), (x, a), colour, 1.2, "<|-|>")
        label(right, (x + 0.15, (a + b) / 2), text, colour, ha="left")
    label(right, (1.75, focus - 0.02), "focus", ORANGE, ha="left")
    save(figure, "defocus")


if __name__ == "__main__":
    for draw in (multislice, transfer, defocus_planes):
        draw()
