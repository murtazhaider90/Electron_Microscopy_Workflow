"""One palette and stylesheet for the whole application.

Widgets never hard-code colours: use ``COLORS[theme]`` for painted content and
the object names documented in :func:`stylesheet` for roles.
"""

from pathlib import Path

from PySide6.QtGui import QColor, QPalette

RESOURCES = Path(__file__).resolve().parent / "resources"

COLORS = {
    "light": dict(
        window="#f3f5f7",
        panel="#ffffff",
        field="#ffffff",
        text="#1b2530",
        muted="#5a6875",
        border="#ccd4dc",
        accent="#17629e",
        accent_hover="#0f4f82",
        on_accent="#ffffff",
        selection="#d5e6f5",
        warning_bg="#fdf1d7",
        warning_text="#6b4700",
        error="#a8261c",
        error_bg="#fbe4e1",
        viewer="#0f141a",
        viewer_text="#d4dde6",
    ),
    "dark": dict(
        window="#151a20",
        panel="#1d242c",
        field="#262f39",
        text="#e4e9ee",
        muted="#9dabb8",
        border="#37424e",
        accent="#3b8fd4",
        accent_hover="#57a4e3",
        on_accent="#08121b",
        selection="#274a68",
        warning_bg="#3d3116",
        warning_text="#f4d58a",
        error="#ff9c92",
        error_bg="#43211e",
        viewer="#0b0f14",
        viewer_text="#d4dde6",
    ),
}


def palette(theme):
    c = COLORS[theme]
    out = QPalette()
    roles = QPalette.ColorRole
    for role, name in (
        (roles.Window, "window"),
        (roles.Base, "field"),
        (roles.AlternateBase, "panel"),
        (roles.Button, "panel"),
        (roles.Text, "text"),
        (roles.WindowText, "text"),
        (roles.ButtonText, "text"),
        (roles.PlaceholderText, "muted"),
        (roles.ToolTipBase, "panel"),
        (roles.ToolTipText, "text"),
        (roles.Highlight, "accent"),
        (roles.HighlightedText, "on_accent"),
        (roles.Link, "accent"),
    ):
        out.setColor(role, QColor(c[name]))
    for role in (roles.Text, roles.WindowText, roles.ButtonText):
        out.setColor(QPalette.ColorGroup.Disabled, role, QColor(c["muted"]))
    return out


def stylesheet(theme):
    """Object-name roles: ``primary`` button, ``panel`` frame, ``sectionTitle``,
    ``muted``, ``badge``, ``warning`` and ``error`` labels, ``flat`` tool buttons."""
    c = COLORS[theme]
    up, down = ((RESOURCES / f"arrow_{name}_{theme}.png").as_posix() for name in ("up", "down"))
    return f"""
    QWidget {{ font-size: 13px; }}
    QDialogButtonBox, QMessageBox {{ dialogbuttonbox-buttons-have-icons: 0; }}
    QMainWindow, QDialog, QScrollArea, QScrollArea > QWidget > QWidget#scrollBody {{ background: {c["window"]}; }}
    QScrollArea {{ border: none; }}
    QFrame#panel {{ background: {c["panel"]}; border: 1px solid {c["border"]}; border-radius: 6px; }}
    QFrame#panel QLabel {{ background: transparent; }}
    QLabel#sectionTitle {{ font-size: 14px; font-weight: 600; }}
    QLabel#muted {{ color: {c["muted"]}; }}
    QLabel#badge {{ color: {c["text"]}; background: {c["selection"]}; border-radius: 4px; padding: 2px 7px; }}
    QLabel#warning {{ color: {c["warning_text"]}; background: {c["warning_bg"]}; border-radius: 4px; padding: 6px 8px; }}
    QLabel#error {{ color: {c["error"]}; background: {c["error_bg"]}; border-radius: 4px; padding: 6px 8px; }}
    QPushButton, QComboBox, QLineEdit, QSpinBox, QDoubleSpinBox {{
        min-height: 20px; padding: 4px 8px; border: 1px solid {c["border"]}; border-radius: 4px;
        background: {c["field"]}; color: {c["text"]}; }}
    QPushButton {{ padding: 5px 12px; }}
    QAbstractSpinBox::up-button, QAbstractSpinBox::down-button {{ width: 18px; border: none; background: transparent; }}
    QAbstractSpinBox::up-button {{ subcontrol-origin: border; subcontrol-position: top right; margin: 2px 2px 0 0; }}
    QAbstractSpinBox::down-button {{ subcontrol-origin: border; subcontrol-position: bottom right; margin: 0 2px 2px 0; }}
    QAbstractSpinBox::up-button:hover, QAbstractSpinBox::down-button:hover {{ background: {c["selection"]}; }}
    QAbstractSpinBox::up-arrow {{ image: url("{up}"); width: 8px; height: 6px; }}
    QAbstractSpinBox::down-arrow {{ image: url("{down}"); width: 8px; height: 6px; }}
    QComboBox::drop-down {{ width: 20px; border: none; background: transparent; }}
    QComboBox::down-arrow {{ image: url("{down}"); width: 9px; height: 7px; }}
    QComboBox QAbstractItemView {{ background: {c["field"]}; color: {c["text"]}; selection-background-color: {c["selection"]};
        selection-color: {c["text"]}; border: 1px solid {c["border"]}; }}
    QPushButton:hover, QComboBox:hover {{ border-color: {c["accent"]}; }}
    QPushButton:pressed {{ background: {c["selection"]}; }}
    QPushButton:checked {{ background: {c["selection"]}; border-color: {c["accent"]}; }}
    QPushButton:focus, QComboBox:focus, QLineEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus,
    QToolButton:focus, QListWidget:focus, QTableWidget:focus {{ border: 2px solid {c["accent"]}; }}
    QPushButton:focus {{ padding: 4px 11px; }}
    QPushButton:disabled, QComboBox:disabled, QLineEdit:disabled, QSpinBox:disabled,
    QDoubleSpinBox:disabled {{ color: {c["muted"]}; background: {c["window"]}; }}
    QPushButton#primary {{ background: {c["accent"]}; color: {c["on_accent"]}; border-color: {c["accent"]};
        font-size: 15px; font-weight: 600; min-height: 28px; }}
    QPushButton#primary:hover {{ background: {c["accent_hover"]}; }}
    QPushButton#primary:focus {{ border: 2px solid {c["text"]}; }}
    QPushButton#primary:disabled {{ background: {c["border"]}; border-color: {c["border"]}; color: {c["muted"]}; }}
    QToolButton {{ border: 1px solid transparent; border-radius: 4px; padding: 4px 7px; color: {c["text"]}; background: transparent; }}
    QToolButton:hover {{ background: {c["selection"]}; }}
    QToolButton:checked {{ background: {c["selection"]}; border-color: {c["accent"]}; }}
    QToolButton:disabled {{ color: {c["muted"]}; }}
    QToolButton#help {{ border: 1px solid {c["border"]}; border-radius: 9px; min-width: 16px; max-width: 16px;
        min-height: 16px; max-height: 16px; padding: 0; color: {c["muted"]}; font-size: 11px; font-weight: 600; }}
    QToolButton#help:hover, QToolButton#help:focus {{ color: {c["accent"]}; border: 1px solid {c["accent"]}; }}
    QListWidget, QTableWidget, QPlainTextEdit, QTextEdit, QTextBrowser {{ background: {c["field"]}; color: {c["text"]};
        border: 1px solid {c["border"]}; border-radius: 4px; }}
    QListWidget::item:selected, QTableWidget::item:selected {{ background: {c["selection"]}; color: {c["text"]}; }}
    QHeaderView::section {{ background: {c["panel"]}; color: {c["muted"]}; border: none;
        border-bottom: 1px solid {c["border"]}; padding: 4px 6px; }}
    QTabWidget::pane {{ border: 1px solid {c["border"]}; border-radius: 4px; }}
    QStatusBar {{ padding-left: 8px; }}
    QStatusBar::item {{ border: none; }}
    QMenuBar, QMenu, QStatusBar {{ background: {c["panel"]}; color: {c["text"]}; }}
    QMenuBar::item:selected, QMenu::item:selected {{ background: {c["selection"]}; color: {c["text"]}; }}
    QMenu::item:disabled {{ color: {c["muted"]}; }}
    QSplitter::handle {{ background: {c["window"]}; }}
    QToolTip {{ background: {c["panel"]}; color: {c["text"]}; border: 1px solid {c["border"]}; padding: 5px; }}
    QProgressBar {{ border: 1px solid {c["border"]}; border-radius: 4px; background: {c["field"]}; text-align: center; max-height: 12px; }}
    QProgressBar::chunk {{ background: {c["accent"]}; border-radius: 3px; }}
    """


def apply_theme(app, theme):
    """Apply to the whole application; unknown names fall back to light."""
    theme = theme if theme in COLORS else "light"
    app.setStyle("Fusion")
    app.setPalette(palette(theme))
    app.setStyleSheet(stylesheet(theme))
    app.setProperty("emwTheme", theme)
    return theme


def current_colors(app):
    return COLORS[app.property("emwTheme") or "light"]
