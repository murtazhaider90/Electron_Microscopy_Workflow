"""Draw the application icon. Needs Pillow only; run after changing the design.

    python packaging/make_icon.py

The artwork is original: a hexagonal atom lattice seen down the beam, inside a
circular aperture. Small sizes use fewer atoms so that they stay legible.
"""
import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFilter

ROOT = Path(__file__).resolve().parents[1]
ICO = ROOT / "packaging/windows/app.ico"
PNG = ROOT / "abtem_ase_workbench/gui_qt/resources/icon.png"
ICO_SIZES = (16, 20, 24, 32, 40, 48, 64, 128, 256)
BACKGROUND_TOP, BACKGROUND_BOTTOM = (24, 45, 74), (10, 20, 36)
RING, ATOM, CENTRE = (120, 196, 236), (214, 232, 244), (255, 184, 76)


def draw_icon(size):
    n = max(size * 4, 256)  # supersample, then reduce once
    shade = Image.linear_gradient("L").resize((n, n))
    tile = Image.composite(Image.new("RGB", (n, n), BACKGROUND_BOTTOM),
                           Image.new("RGB", (n, n), BACKGROUND_TOP), shade).convert("RGBA")
    mask = Image.new("L", (n, n), 0)
    ImageDraw.Draw(mask).rounded_rectangle((0, 0, n - 1, n - 1), radius=n * 0.2, fill=255)

    small = size <= 24
    shells, spacing, radius = (1, 0.215, 0.085) if small else (2, 0.148, 0.05)
    ring = 0.40
    if not small:  # faint illumination inside the aperture
        glow = Image.new("RGBA", (n, n), RING + (0,))
        ImageDraw.Draw(glow).ellipse([n * (0.5 - 0.27), n * (0.5 - 0.27), n * (0.5 + 0.27), n * (0.5 + 0.27)],
                                     fill=RING + (80,))
        tile.alpha_composite(glow.filter(ImageFilter.GaussianBlur(n * 0.07)))
    draw = ImageDraw.Draw(tile)

    def disc(x, y, r, colour):
        draw.ellipse([n * (x - r), n * (y - r), n * (x + r), n * (y + r)], fill=colour)

    draw.ellipse([n * (0.5 - ring), n * (0.5 - ring), n * (0.5 + ring), n * (0.5 + ring)],
                 outline=RING, width=round(n * (0.07 if small else 0.045)))
    for a in range(-shells, shells + 1):
        for b in range(-shells, shells + 1):
            if abs(a + b) > shells:
                continue
            x, y = 0.5 + spacing * (a + b / 2), 0.5 + spacing * b * math.sqrt(3) / 2
            disc(x, y, radius * (1.3 if a == b == 0 else 1), CENTRE if a == b == 0 else ATOM)
    tile.putalpha(mask)
    return tile.resize((size, size), Image.Resampling.LANCZOS)


def main():
    PNG.parent.mkdir(parents=True, exist_ok=True)
    draw_icon(256).save(PNG, optimize=True)
    frames = [draw_icon(size) for size in ICO_SIZES]
    frames[-1].save(ICO, sizes=[(s, s) for s in ICO_SIZES], append_images=frames[:-1])


if __name__ == "__main__":
    main()
