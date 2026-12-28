"""Tk parts of the plugin for ASE's own window. Importing this module imports tkinter."""

import tkinter as tk
from tkinter import ttk
from typing import Any

import ase.gui.ui as ui
import numpy as np

# What reading a field raises for text that is not a number. ASE's fields also
# accept arithmetic, such as "360/7", so its errors belong to the list.
NOT_A_NUMBER = (ValueError, TypeError, SyntaxError, ArithmeticError)


def number_or(field: Any, default: Any) -> Any:
    """The number in an ASE field, or ``default`` while it holds something else."""
    try:
        return float(field.value)
    except NOT_A_NUMBER:
        return default


class Panel:
    """Packs ASE ``ui`` widgets into any Tk frame (mirrors ui.Window.add)."""

    def __init__(self, frame: tk.Misc) -> None:
        self.frame = frame

    def add(self, stuff: Any, anchor: str = "w") -> Any:
        """Add a text, a widget, or a list of them in one row."""
        if isinstance(stuff, str):
            stuff = ui.Label(stuff)
        elif isinstance(stuff, list):
            stuff = ui.Row(stuff)
        stuff.pack(self.frame, anchor=anchor)
        return stuff


def make_scrollable_tab(notebook: ttk.Notebook, title: str, scrollers_sink: list) -> tuple[Panel, tk.Frame]:
    """Add a vertically-scrollable tab to a ttk.Notebook.

    Returns ``(Panel(inner), outer_frame)``. The ``(canvas, inner)`` pair is
    appended to ``scrollers_sink`` so the caller can wheel-bind every tab in
    one pass after all tabs are built.
    """
    outer = tk.Frame(notebook)
    notebook.add(outer, text=title)

    canvas = tk.Canvas(outer, borderwidth=0, highlightthickness=0)
    vbar = tk.Scrollbar(outer, orient="vertical", command=canvas.yview)
    canvas.configure(yscrollcommand=vbar.set)
    vbar.pack(side="right", fill="y")
    canvas.pack(side="left", fill="both", expand=True)

    inner = tk.Frame(canvas)
    window_id = canvas.create_window((0, 0), window=inner, anchor="nw")

    def _on_inner_configure(event, c=canvas):
        c.configure(scrollregion=c.bbox("all"))

    inner.bind("<Configure>", _on_inner_configure)

    def _on_canvas_configure(event, c=canvas, wid=window_id):
        c.itemconfigure(wid, width=event.width)

    canvas.bind("<Configure>", _on_canvas_configure)

    scrollers_sink.append((canvas, inner))
    return Panel(inner), outer


def _wheel_event(event, canvas):
    """Normalize wheel/trackpad events across platforms into canvas scroll."""
    num = getattr(event, "num", None)
    if num == 4:
        canvas.yview_scroll(-3, "units")
    elif num == 5:
        canvas.yview_scroll(3, "units")
    else:
        delta = getattr(event, "delta", 0)
        canvas.yview_scroll(-3 if delta > 0 else 3, "units")
    return "break"


def bind_wheel_recursive(widget: tk.Misc, canvas: tk.Canvas) -> None:
    """Bind wheel/trackpad scroll on a widget and all its descendants."""
    for event in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
        widget.bind(event, lambda e: _wheel_event(e, canvas))
    for child in widget.winfo_children():
        bind_wheel_recursive(child, canvas)


class PictureArea:
    """A picture inside a tab, drawn by matplotlib without pyplot, so that no second main loop starts."""

    def __init__(self, parent: tk.Misc, inches: float, pixels: int, placeholder: str) -> None:
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure

        figure = Figure(figsize=(inches, inches), dpi=90)
        self.axes = figure.add_subplot(111)
        self.axes.set(xticks=[], yticks=[])
        self.axes.text(0.5, 0.5, placeholder, ha="center", va="center", fontsize=9)
        self._canvas = FigureCanvasTkAgg(figure, master=parent)
        widget = self._canvas.get_tk_widget()
        widget.configure(width=pixels, height=pixels)
        widget.pack(anchor="w", padx=4, pady=4)
        self._canvas.draw()

    def show(self, img: np.ndarray, title: str, title_size: float = 9, **style: Any) -> None:
        """Replace the picture. ``style`` goes to matplotlib's ``imshow``; row 0 is at the top."""
        self.axes.clear()
        self.axes.imshow(img, origin="upper", **style)
        self.axes.set(xticks=[], yticks=[])
        self.axes.set_title(title, fontsize=title_size)
        self._canvas.draw()


__all__ = ["NOT_A_NUMBER", "Panel", "PictureArea", "bind_wheel_recursive", "make_scrollable_tab", "number_or"]
