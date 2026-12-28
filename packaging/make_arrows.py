"""Draw the small arrow images used by gui_qt/theme.py. Run after changing their colours."""

from pathlib import Path

from PIL import Image, ImageDraw

OUT = Path(__file__).resolve().parents[1] / "abtem_ase_workbench/gui_qt/resources"
COLOURS = {"light": "#5a6875", "dark": "#9dabb8"}

for theme, colour in COLOURS.items():
    for name, points in (("up", [(6, 36), (32, 12), (58, 36)]), ("down", [(6, 12), (32, 36), (58, 12)])):
        image = Image.new("RGBA", (256, 192), (0, 0, 0, 0))
        scaled = [(4 * x, 4 * y) for x, y in points]
        ImageDraw.Draw(image).line(scaled, fill=colour, width=36, joint="curve")
        image.resize((32, 24), Image.LANCZOS).save(OUT / f"arrow_{name}_{theme}.png")
