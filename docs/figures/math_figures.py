"""Draw the diagrams of the mathematics and crystallography pages.

    python docs/figures/math_figures.py

Writes ``docs/images/math_*.svg``. Geometry is computed, not placed by hand,
wherever a position means something.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, Polygon, Rectangle

OUT = Path(__file__).resolve().parents[1] / "images"
BLUE, ORANGE, GREY, DARK = "#0072B2", "#B45309", "#6B6B6B", "#1F1F1F"
plt.rcParams.update(
    {
        "font.size": 10,
        "svg.hashsalt": "emw",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "mathtext.fontset": "dejavusans",
    }
)


def canvas(width, height, columns=1, **ratios):
    figure, axes = plt.subplots(1, columns, figsize=(width, height), layout="constrained", **ratios)
    for ax in np.atleast_1d(axes):
        ax.set_aspect("equal")
        ax.axis("off")
    return figure, axes


def arrow(ax, start, end, colour=DARK, width=1.6, style="-|>", **kwargs):
    ax.add_patch(
        FancyArrowPatch(
            start, end, arrowstyle=style, mutation_scale=13, color=colour, lw=width, shrinkA=0, shrinkB=0, **kwargs
        )
    )


def label(ax, position, text, colour=DARK, **kwargs):
    kwargs.setdefault("ha", "center")
    kwargs.setdefault("va", "center")
    ax.text(*position, text, color=colour, **kwargs)


def save(figure, name):
    figure.savefig(OUT / f"math_{name}.svg", metadata={"Date": None})
    plt.close(figure)


def frames():
    """Specimen frame, view frame and the beam."""
    figure, (left, right) = canvas(9, 3.9, 2)
    look = np.array([[0.93, 0.0], [0.0, 1.0], [-0.42, -0.34]])  # oblique drawing of x, y, z
    turn = np.array([[0.82, 0.44, -0.36], [-0.50, 0.86, -0.09], [0.27, 0.26, 0.93]])
    axes = np.linalg.svd(turn)
    axes = axes[0] @ axes[2]
    atoms = np.array([[0, 0, 0], [1.0, 0.25, 0.4], [-0.55, 1.0, 0.1], [0.3, -0.8, 0.9]]) * 0.62
    sizes, colours = (15, 12, 10, 8), (BLUE, ORANGE, "#4B7F52", GREY)
    for ax, points, names, title in (
        (left, atoms, ("x", "y", "z"), "Specimen frame: positions $r$"),
        (right, atoms @ axes, ("right", "up", "beam axis"), "View frame: positions $q = r\\,A$"),
    ):
        for vector, name in zip(np.eye(3), names):
            tip = 1.35 * vector @ look
            arrow(ax, (0, 0), tip, GREY, 1.2)
            label(ax, tip * 1.16 + (0, 0.02), name, GREY)
        order = np.argsort(points[:, 2])
        for index in order:
            ax.plot(*(points[index] @ look), "o", ms=sizes[index], color=colours[index], mec="white")
        ax.set_title(title, fontsize=11)
        ax.set_xlim(-1.6, 1.9)
        ax.set_ylim(-1.25, 1.75)
    save(figure, "frames")


def view_matrix():
    """The nine numbers of A and what each column does."""
    figure, ax = canvas(8.2, 2.9)
    names = (
        ("$A_{11}$", "$A_{12}$", "$A_{13}$"),
        ("$A_{21}$", "$A_{22}$", "$A_{23}$"),
        ("$A_{31}$", "$A_{32}$", "$A_{33}$"),
    )
    for i, text in enumerate(("$x$", "$y$", "$z$")):
        ax.add_patch(Rectangle((i * 0.8, 0.8), 0.8, 0.8, fill=False, ec=DARK))
        label(ax, (i * 0.8 + 0.4, 1.2), text, fontsize=12)
    label(ax, (2.78, 1.2), "×", fontsize=14)
    for column, colour in enumerate((BLUE, ORANGE, "#4B7F52")):
        ax.add_patch(Rectangle((3.15 + column * 0.95, 0), 0.95, 2.4, fc=colour, alpha=0.16, ec=colour))
        for row in range(3):
            label(ax, (3.62 + column * 0.95, 2.0 - row * 0.8), names[row][column], fontsize=12)
    label(ax, (6.35, 1.2), "=", fontsize=14)
    for column, (text, colour) in enumerate((("right", BLUE), ("up", ORANGE), ("depth", "#4B7F52"))):
        ax.add_patch(Rectangle((6.7 + column * 1.0, 0.8), 1.0, 0.8, fc=colour, alpha=0.16, ec=colour))
        label(ax, (7.2 + column, 1.2), text)
    label(ax, (1.2, 0.45), "one atom, as a row", GREY)
    label(ax, (4.57, -0.3), "columns: screen right, screen up, beam axis", GREY)
    label(ax, (8.2, 0.45), "its place on screen", GREY)
    ax.set_xlim(-0.1, 9.8)
    ax.set_ylim(-0.6, 2.6)
    save(figure, "view_matrix")


def image_array():
    """Engine array [x, y] and screen array [row, column]."""
    figure, (left, right) = canvas(8.6, 3.9, 2)
    nx, ny, atom = 5, 4, (3, 2)
    for ax, engine in ((left, True), (right, False)):
        for i in range(nx):
            for j in range(ny):
                chosen = (i, j) == atom
                ax.add_patch(
                    Rectangle(
                        (i - 0.5, j - 0.5),
                        1,
                        1,
                        fc=BLUE if chosen else "white",
                        ec="#BBBBBB",
                        alpha=0.25 if chosen else 1,
                    )
                )
                text = f"[{i},{j}]" if engine else f"[{ny - 1 - j},{i}]"
                label(ax, (i, j), text, DARK if chosen else GREY, fontsize=9, weight="bold" if chosen else None)
        ax.set_xlim(-1.6, nx)
        ax.set_ylim(-1.4, ny + 0.1)
    left.set_title("abTEM array[i, j] at (i·Δx, j·Δy)", fontsize=11)
    right.set_title("Screen image[row, column]", fontsize=11)
    arrow(left, (-0.5, -0.85), (1.2, -0.85), GREY)
    label(left, (1.75, -0.85), "x, right", GREY)
    arrow(left, (-0.85, -0.5), (-0.85, 1.2), GREY)
    label(left, (-0.95, 1.65), "y, up", GREY)
    arrow(right, (-0.5, -0.85), (1.2, -0.85), GREY)
    label(right, (1.95, -0.85), "column", GREY)
    arrow(right, (-0.85, ny - 0.5), (-0.85, ny - 2.2), GREY)
    label(right, (-0.95, ny - 2.55), "row", GREY)
    save(figure, "image_array")


def zone_and_normal():
    """[1 1 0] and the normal of (1 1 0) differ in an oblique lattice."""
    figure, ax = canvas(5.6, 4.3)
    a, b = np.array([1.0, 0]), np.array([0.62, 1.55])
    reciprocal = np.linalg.inv(np.array([a, b])).T
    for i in range(-1, 5):
        for j in range(-1, 4):
            ax.plot(*(i * a + j * b), "o", color="#BBBBBB", ms=5)
    along = (b - a) / np.linalg.norm(b - a)  # the (1 1 0) plane contains b - a
    for k in (1, 2, 3):
        middle = k * a
        ax.plot(*zip(middle - 3 * along, middle + 4.2 * along), color=ORANGE, lw=1, alpha=0.7)
    arrow(ax, (0, 0), a, DARK)
    label(ax, (0.55, -0.2), "a")
    arrow(ax, (0, 0), b, DARK)
    label(ax, (0.12, 0.95), "b")
    arrow(ax, (0, 0), a + b, BLUE, 2.2)
    label(ax, (1.98, 1.72), "direction [1 1 0]", BLUE, ha="left", bbox=dict(fc="white", ec="none", pad=1.5))
    normal = reciprocal.sum(axis=0)
    normal *= 1.95 / np.linalg.norm(normal)
    arrow(ax, (0, 0), normal, ORANGE, 2.2)
    label(
        ax,
        (normal[0] + 0.1, normal[1] - 0.02),
        "normal of (1 1 0)",
        ORANGE,
        ha="left",
        bbox=dict(fc="white", ec="none", pad=1.5),
    )
    ax.set_xlim(-0.7, 4.1)
    ax.set_ylim(-0.6, 2.9)
    save(figure, "zone_and_normal")


def commensurate():
    """A box that closes on lattice points, and one that cannot."""
    figure, (left, right) = canvas(9.2, 4.0, 2)
    a, b = np.array([1.0, 0]), np.array([-0.5, np.sqrt(3) / 2])
    points = np.array([i * a + j * b for i in range(-9, 12) for j in range(-9, 12)])
    for ax, degrees, title in (
        (left, 0, "Exact: every corner is a lattice point"),
        (right, 11, "Turned by 11°: the corners miss"),
    ):
        c, s = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
        turned = points @ np.array([[c, s], [-s, c]])
        inside = np.all((turned > (-0.75, -0.75)) & (turned < (3.6, 4.1)), axis=1)
        ax.plot(*turned[inside].T, "o", color="#BBBBBB", ms=5)
        width, height = 2.0, 2 * np.sqrt(3)
        ax.add_patch(Rectangle((0, 0), width, height, fill=False, ec=BLUE if not degrees else ORANGE, lw=2))
        for corner in ((0, 0), (width, 0), (0, height), (width, height)):
            distance = np.linalg.norm(turned - corner, axis=1).min()
            ax.plot(
                *corner,
                "o",
                ms=9,
                mfc=BLUE if distance < 1e-9 else "white",
                mec=BLUE if not degrees else ORANGE,
                mew=1.8,
            )
        ax.set_title(title, fontsize=11)
        ax.set_xlim(-0.9, 3.7)
        ax.set_ylim(-0.9, 4.2)
    save(figure, "commensurate")


def tilt_safe_box():
    """One cube holds the particle at every angle."""
    figure, axes = canvas(9.2, 3.4, 3)
    corners = np.array([[-1.5, -0.4], [1.3, -0.7], [1.5, 0.4], [0.2, 0.7], [-1.3, 0.55]])
    centre = (corners.min(axis=0) + corners.max(axis=0)) / 2
    corners = corners - centre
    radius = np.linalg.norm(corners, axis=1).max()
    vacuum = 0.4
    side = 2 * (radius + vacuum)
    for ax, degrees in zip(axes, (0, 38, 90)):
        t = np.radians(degrees)
        turned = corners @ np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])
        turned -= (turned.min(axis=0) + turned.max(axis=0)) / 2  # the program centres it again
        ax.add_patch(Rectangle((-side / 2, -side / 2), side, side, fill=False, ec=DARK, lw=1.6))
        ax.add_patch(Circle((0, 0), radius, fill=False, ec=GREY, ls="--"))
        ax.add_patch(Polygon(turned, fc=BLUE, alpha=0.25, ec=BLUE))
        ax.set_title(f"{degrees}°", fontsize=11)
        ax.set_xlim(-side / 2 - 0.5, side / 2 + 0.15)
        ax.set_ylim(-side / 2 - 0.45, side / 2 + 0.15)
    ax = axes[0]
    arrow(ax, (-side / 2, -side / 2 - 0.2), (side / 2, -side / 2 - 0.2), GREY, 1, "<|-|>")
    label(ax, (0, -side / 2 - 0.38), "side = 2R + 2v", GREY)
    save(figure, "tilt_safe_box")


def boundary_particle():
    """A particle stored across the cell boundary, before and after joining."""
    figure, (left, right) = canvas(8.8, 3.9, 2)
    side, rng = 4.0, np.array([[i * 0.42 + (j % 2) * 0.21, j * 0.36] for i in range(-3, 4) for j in range(-3, 4)])
    grain = rng[np.linalg.norm(rng, axis=1) < 1.05] + (3.7, 3.55)
    wrapped = grain % side
    for ax, points, title in (
        (left, wrapped, "As stored: four pieces, one particle"),
        (right, grain, "Joined: opened at the widest gap"),
    ):
        ax.add_patch(Rectangle((0, 0), side, side, fill=False, ec=DARK, lw=1.6))
        ax.plot(*points.T, "o", ms=9, color=BLUE, mec="white")
        ax.set_title(title, fontsize=11)
        ax.set_xlim(-0.4, 5.1)
        ax.set_ylim(-0.75, 5.0)
    ordered = np.sort(wrapped[:, 0])
    k = np.argmax(np.diff(ordered))
    left.axvspan(ordered[k], ordered[k + 1], ymin=0.13, ymax=0.825, color=ORANGE, alpha=0.15, lw=0)
    arrow(left, (ordered[k], -0.25), (ordered[k + 1], -0.25), ORANGE, 1.2, "<|-|>")
    label(left, ((ordered[k] + ordered[k + 1]) / 2, -0.55), "gap ≥ 5 Å", ORANGE)
    save(figure, "boundary_particle")


if __name__ == "__main__":
    for draw in (frames, view_matrix, image_array, zone_and_normal, commensurate, tilt_safe_box, boundary_particle):
        draw()
