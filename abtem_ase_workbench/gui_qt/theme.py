"""Colours, palette and style sheet of the application. See docs/UI_DESIGN.md.

Widgets never hard-code a colour. Painted content reads ``COLORS[theme]``; ordinary
widgets follow the palette, and a few roles below are selected by object name.
"""

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QPalette

RESOURCES = Path(__file__).resolve().parent / "resources"
THEMES = ("system", "light", "dark")

COLORS = {
    "light": dict(
        window="#f0f0f0",
        panel="#f7f7f7",
        field="#ffffff",
        text="#1c1c1c",
        muted="#575757",
        disabled="#8a8a8a",
        border="#cdcdcd",  # separators only
        control="#808080",  # outline of an input, 3:1 against its surroundings
        accent="#1b5e9b",
        on_accent="#ffffff",
        selection="#cfe0ef",
        hover="#e1e1e1",
        warning="#7a4f00",
        warning_bg="#fbf1d9",
        error="#a3231a",
        error_bg="#f9e4e2",
        viewer="#17181a",
        viewer_text="#e2e2e2",
    ),
    "dark": dict(
        window="#2b2b2b",
        panel="#313131",
        field="#1f1f1f",
        text="#e4e4e4",
        muted="#b0b0b0",
        disabled="#7d7d7d",
        border="#474747",
        control="#8c8c8c",
        accent="#74afe0",
        on_accent="#101010",
        selection="#35506a",
        hover="#3d3d3d",
        warning="#f0cd7c",
        warning_bg="#3c3420",
        error="#ffa198",
        error_bg="#45282a",
        viewer="#121314",
        viewer_text="#e2e2e2",
    ),
}
# Text and its backgrounds; the test of both themes checks each pair for WCAG AA.
TEXT_PAIRS = (
    *((text, back) for text in ("text", "muted") for back in ("window", "panel", "field")),
    ("text", "selection"),
    ("text", "hover"),
    ("accent", "window"),
    ("accent", "field"),
    ("on_accent", "accent"),
    ("warning", "warning_bg"),
    ("warning", "window"),
    ("error", "error_bg"),
    ("error", "window"),
    ("viewer_text", "viewer"),
)
OUTLINE_PAIRS = (("control", "field"), ("control", "window"), ("accent", "window"), ("accent", "field"))


def contrast_ratio(first, second):
    """WCAG 2 contrast ratio of two ``#rrggbb`` colours, 1 to 21."""

    def luminance(color):
        parts = [int(color[i : i + 2], 16) / 255 for i in (1, 3, 5)]
        r, g, b = (v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in parts)
        return 0.2126 * r + 0.7152 * g + 0.0722 * b

    low, high = sorted((luminance(first), luminance(second)))
    return (high + 0.05) / (low + 0.05)


def palette(theme):
    c, out, roles = COLORS[theme], QPalette(), QPalette.ColorRole
    for role, name in (
        (roles.Window, "window"),
        (roles.Base, "field"),
        (roles.AlternateBase, "panel"),
        (roles.Button, "window"),
        (roles.Text, "text"),
        (roles.WindowText, "text"),
        (roles.ButtonText, "text"),
        (roles.PlaceholderText, "muted"),
        (roles.ToolTipBase, "panel"),
        (roles.ToolTipText, "text"),
        (roles.Highlight, "accent"),
        (roles.HighlightedText, "on_accent"),
        (roles.Link, "accent"),
        (roles.Accent, "accent"),
    ):
        out.setColor(role, QColor(c[name]))
    for role in (roles.Text, roles.WindowText, roles.ButtonText):
        out.setColor(QPalette.ColorGroup.Disabled, role, QColor(c["disabled"]))
    return out


def stylesheet(theme):
    """Flat controls on the Fusion style. Object names in use: ``heading``, ``muted``,
    ``caution``, ``warning``, ``error``, ``section`` (collapsible title) and ``message``."""
    c = COLORS[theme]
    up, down = ((RESOURCES / f"arrow_{name}_{theme}.png").as_posix() for name in ("up", "down"))
    close, detach = ((RESOURCES / f"dock_{name}_{theme}.svg").as_posix() for name in ("close", "float"))
    check = (RESOURCES / f"check_{theme}.svg").as_posix()
    inputs = "QComboBox, QLineEdit, QAbstractSpinBox"
    return f"""
    QLabel#heading {{ font-weight: 600; }}
    QLabel#muted {{ color: {c["muted"]}; }}
    QLabel#caution {{ color: {c["warning"]}; font-weight: 600; }}
    QLabel#warning {{ color: {c["warning"]}; background: {c["warning_bg"]}; padding: 4px 6px; }}
    QLabel#error {{ color: {c["error"]}; background: {c["error_bg"]}; padding: 4px 6px; }}
    QFrame#message[level="warning"] {{ background: {c["warning_bg"]}; border-bottom: 1px solid {c["border"]}; }}
    QFrame#message[level="error"] {{ background: {c["error_bg"]}; border-bottom: 1px solid {c["border"]}; }}
    QFrame#message[level="info"] {{ background: {c["panel"]}; border-bottom: 1px solid {c["border"]}; }}
    QPushButton, {inputs} {{ border: 1px solid {c["control"]}; border-radius: 2px;
        background: {c["field"]}; color: {c["text"]}; padding: 2px 4px; selection-background-color: {c["accent"]};
        selection-color: {c["on_accent"]}; }}
    QPushButton {{ padding: 3px 10px; background: {c["panel"]}; }}
    QPushButton:hover, QComboBox:hover {{ background: {c["hover"]}; }}
    QPushButton:pressed, QPushButton:checked {{ background: {c["selection"]}; }}
    QPushButton:default {{ border-color: {c["accent"]}; }}
    QPushButton:focus, QComboBox:focus, QLineEdit:focus, QAbstractSpinBox:focus {{
        border: 2px solid {c["accent"]}; padding: 1px 3px; }}
    QPushButton:focus {{ padding: 2px 9px; }}
    QPushButton:disabled, QComboBox:disabled, QLineEdit:disabled, QAbstractSpinBox:disabled {{
        color: {c["disabled"]}; background: {c["window"]}; border-color: {c["border"]}; }}
    QAbstractSpinBox::up-button, QAbstractSpinBox::down-button {{ width: 16px; border: none; background: transparent; }}
    QAbstractSpinBox::up-button {{ subcontrol-origin: border; subcontrol-position: top right; margin: 2px 1px 0 0; }}
    QAbstractSpinBox::down-button {{ subcontrol-origin: border; subcontrol-position: bottom right; margin: 0 1px 2px 0; }}
    QAbstractSpinBox::up-button:hover, QAbstractSpinBox::down-button:hover {{ background: {c["hover"]}; }}
    QAbstractSpinBox::up-arrow {{ image: url("{up}"); width: 7px; height: 5px; }}
    QAbstractSpinBox::down-arrow {{ image: url("{down}"); width: 7px; height: 5px; }}
    QComboBox::drop-down {{ width: 16px; border: none; background: transparent; }}
    QComboBox::down-arrow {{ image: url("{down}"); width: 8px; height: 6px; }}
    QComboBox QAbstractItemView {{ background: {c["field"]}; color: {c["text"]}; border: 1px solid {c["control"]};
        selection-background-color: {c["selection"]}; selection-color: {c["text"]}; }}
    QToolButton {{ border: 1px solid transparent; border-radius: 2px; padding: 2px; color: {c["text"]};
        background: transparent; }}
    QToolButton:hover {{ background: {c["hover"]}; }}
    QToolButton:pressed {{ background: {c["selection"]}; }}
    QToolButton:checked {{ background: {c["selection"]}; border-color: {c["accent"]}; }}
    QToolButton:focus {{ border: 1px solid {c["accent"]}; outline: 1px solid {c["accent"]}; }}
    QToolButton:disabled {{ color: {c["disabled"]}; }}
    QToolButton#section {{ font-weight: 600; text-align: left; border: none; border-bottom: 1px solid {c["border"]};
        border-radius: 0; padding: 3px 2px; }}
    QToolButton#section:checked {{ background: transparent; }}
    QToolButton#section:hover {{ background: {c["hover"]}; }}
    QToolButton#section:focus {{ border: 1px solid {c["accent"]}; padding: 2px 1px 3px 1px; }}
    QToolButton::menu-button {{ border: none; width: 12px; }}
    QToolBar {{ background: {c["window"]}; border: none; spacing: 1px; padding: 1px 2px; }}
    QToolBar QToolButton {{ padding: 1px; margin: 0; }}
    QToolBar::separator {{ background: {c["border"]}; width: 1px; margin: 4px 3px; }}
    QMainWindow::separator {{ background: {c["window"]}; width: 5px; height: 5px; }}
    QMainWindow::separator:hover, QSplitter::handle:hover {{ background: {c["accent"]}; }}
    QSplitter::handle {{ background: {c["window"]}; }}
    QDockWidget {{ font-weight: 600; titlebar-close-icon: url("{close}"); titlebar-normal-icon: url("{detach}"); }}
    QDockWidget::title {{ background: {c["hover"]}; padding: 3px 6px; text-align: left; }}
    QCheckBox {{ spacing: 6px; }}
    QCheckBox::indicator {{ width: 12px; height: 12px; border: 1px solid {c["control"]}; border-radius: 1px;
        background: {c["field"]}; }}
    QCheckBox::indicator:checked {{ image: url("{check}"); }}
    QCheckBox::indicator:hover, QCheckBox::indicator:focus {{ border-color: {c["accent"]}; background: {c["selection"]}; }}
    QCheckBox::indicator:disabled {{ border-color: {c["border"]}; background: {c["window"]}; }}
    QCheckBox:focus {{ background: {c["selection"]}; }}
    QCheckBox:disabled {{ color: {c["disabled"]}; }}
    QSlider:horizontal {{ min-height: 20px; }}
    QSlider::groove:horizontal {{ height: 2px; background: {c["control"]}; }}
    QSlider::sub-page:horizontal {{ background: {c["accent"]}; }}
    QSlider::handle:horizontal {{ width: 9px; margin: -7px 0; border: 1px solid {c["control"]}; border-radius: 2px;
        background: {c["panel"]}; }}
    QSlider::handle:horizontal:hover, QSlider::handle:horizontal:focus {{ border-color: {c["accent"]};
        background: {c["selection"]}; }}
    QSlider::sub-page:horizontal:disabled, QSlider::groove:horizontal:disabled {{ background: {c["border"]}; }}
    QScrollArea {{ border: none; }}
    QTextBrowser#helpPane {{ background: {c["panel"]}; color: {c["text"]}; border: none; border-top: 1px solid {c["border"]}; }}
    QAbstractItemView, QPlainTextEdit {{ background: {c["field"]}; color: {c["text"]};
        border: 1px solid {c["border"]}; alternate-background-color: {c["panel"]}; }}
    QAbstractItemView:focus, QPlainTextEdit:focus {{ border-color: {c["accent"]}; }}
    QAbstractItemView::item:selected {{ background: {c["selection"]}; color: {c["text"]}; }}
    QHeaderView::section {{ background: {c["window"]}; color: {c["muted"]}; border: none;
        border-bottom: 1px solid {c["border"]}; border-right: 1px solid {c["border"]}; padding: 2px 4px; }}
    QMenuBar, QStatusBar {{ background: {c["window"]}; }}
    QStatusBar {{ border-top: 1px solid {c["border"]}; }}
    QStatusBar::item {{ border: none; }}
    QMenu {{ background: {c["panel"]}; color: {c["text"]}; border: 1px solid {c["control"]}; }}
    QMenu::separator {{ height: 1px; background: {c["border"]}; margin: 3px 6px; }}
    QMenuBar::item:selected, QMenu::item:selected {{ background: {c["selection"]}; color: {c["text"]}; }}
    QMenu::item:disabled {{ color: {c["disabled"]}; }}
    QToolTip {{ background: {c["panel"]}; color: {c["text"]}; border: 1px solid {c["control"]}; padding: 4px; }}
    QProgressBar {{ border: 1px solid {c["control"]}; border-radius: 0; background: {c["field"]}; max-height: 10px; }}
    QProgressBar::chunk {{ background: {c["accent"]}; }}
    """


def resolve_theme(app, theme):
    """``"light"`` or ``"dark"`` for a preference; ``"system"`` asks the desktop."""
    if theme in COLORS:
        return theme
    return "dark" if app.styleHints().colorScheme() == Qt.ColorScheme.Dark else "light"


def apply_theme(app, theme):
    """Colour the whole application. Returns the theme in use, ``"light"`` or ``"dark"``."""
    theme = resolve_theme(app, theme)
    app.setStyle("Fusion")
    app.setPalette(palette(theme))
    app.setStyleSheet(stylesheet(theme))
    app.setProperty("emwTheme", theme)
    from .icons import refresh_icons

    refresh_icons(app)
    return theme


def current_colors(app):
    return COLORS[app.property("emwTheme") or "light"]
