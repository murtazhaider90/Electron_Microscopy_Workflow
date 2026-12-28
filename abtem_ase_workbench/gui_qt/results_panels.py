"""The panels beside the image: list of runs, display settings and details."""

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QIcon, QPixmap
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QHeaderView,
    QTableWidget,
    QTableWidgetItem,
    QToolBar,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..application.experiment import compress_brightness
from .display_controls import BrightnessControls, ContrastControls
from .image_render import COLORMAPS, thumbnail
from .result_text import MODE_LABELS, header_text, picture_names, varied_text
from .widgets import GAP, GROUP, form_grid, labelled_row, name_buttons

THUMBNAIL = 24


class RunTree(QTreeWidget):
    """Every run, oldest first, with the pictures it holds below it."""

    run_selected = Signal(int)
    picture_selected = Signal(int, str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setAccessibleName("Results")
        self.setHeaderLabels(["Run", "Settings"])
        self.setIconSize(QSize(THUMBNAIL, THUMBNAIL))
        self.setIndentation(12)
        self.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.setContextMenuPolicy(Qt.ContextMenuPolicy.ActionsContextMenu)
        self.header().setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        self.header().setStretchLastSection(True)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setTextElideMode(Qt.TextElideMode.ElideRight)
        self.currentItemChanged.connect(self._changed)

    def sizeHint(self):
        return QSize(230, 190)

    def count(self):
        return self.topLevelItemCount()

    def currentRow(self):
        item = self.currentItem()
        return -1 if item is None else self.indexOfTopLevelItem(item.parent() or item)

    def setCurrentRow(self, row):
        self.setCurrentItem(self.topLevelItem(row))

    def _changed(self, item, _previous):
        if item is None:
            return
        if item.parent() is None:
            self.run_selected.emit(self.indexOfTopLevelItem(item))
        else:
            self.picture_selected.emit(self.currentRow(), item.data(0, Qt.ItemDataRole.UserRole))

    @staticmethod
    def icon_for(picture, brightness):
        """Thumbnail of a result as it is displayed. ``brightness`` is (compressed, decades)."""
        on, decades = brightness
        image = compress_brightness(picture.image, decades) if picture.is_reciprocal and on else picture.image
        pixmap = QPixmap.fromImage(thumbnail(image, picture.pixel_size, THUMBNAIL * 2, picture.is_reciprocal))
        icon = QIcon(pixmap)
        icon.addPixmap(pixmap, QIcon.Mode.Selected)  # otherwise Qt tints the selected image
        return icon

    def add_run(self, result, icon):
        number = self.count() + 1
        item = QTreeWidgetItem([f"{number}  {result.request.label or MODE_LABELS[result.request.mode]}"])
        item.setText(1, varied_text(result))
        item.setIcon(0, icon)
        tip = header_text(result)
        item.setToolTip(0, tip)
        item.setToolTip(1, tip)
        item.setData(
            0, Qt.ItemDataRole.AccessibleTextRole, f"Result {number}, {MODE_LABELS[result.request.mode]}, {tip}"
        )
        names = picture_names(result)
        for channel, label in names if len(names) > 1 else ():
            child = QTreeWidgetItem([label])
            child.setData(0, Qt.ItemDataRole.UserRole, channel)
            child.setToolTip(0, label)
            item.addChild(child)
        self.addTopLevelItem(item)

    def show_current(self, row, channel):
        """Select a run, or its picture, without announcing it."""
        blocked = self.blockSignals(True)
        item = self.topLevelItem(row)
        if item is not None:
            for index in range(item.childCount()):
                if item.child(index).data(0, Qt.ItemDataRole.UserRole) == channel:
                    item.setExpanded(True)
                    item = item.child(index)
                    break
        self.setCurrentItem(item)
        if item is not None:
            self.scrollToItem(item)
        self.blockSignals(blocked)


class ResultsExplorer(QWidget):
    """The list of runs and what can be done with the selected one."""

    def __init__(self, actions, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.toolbar = QToolBar("Results")
        self.toolbar.setIconSize(QSize(18, 18))
        self.tree = RunTree()
        for action in actions:
            self.toolbar.addAction(action)
            self.tree.addAction(action)
        name_buttons(self.toolbar)
        layout.addWidget(self.toolbar)
        layout.addWidget(self.tree, 1)


class DisplayPanel(QWidget):
    """Colours, contrast and brightness of the picture on screen."""

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(GROUP, GROUP, GROUP, GROUP)
        layout.setSpacing(GAP)
        grid = form_grid()
        self.colormap = QComboBox()
        for key, label in COLORMAPS:
            self.colormap.addItem(label, key)
        labelled_row(grid, "Colours", self.colormap, "contrast")
        layout.addLayout(grid)
        self.brightness = BrightnessControls()
        self.contrast = ContrastControls()
        layout.addWidget(self.brightness)
        layout.addWidget(self.contrast)
        layout.addStretch(1)
        self.setEnabled(False)


class DetailsPanel(QTableWidget):
    """Every setting and engine detail of the selected run."""

    def __init__(self, parent=None):
        super().__init__(0, 2, parent)
        self.setAccessibleName("Settings of this result")
        self.setHorizontalHeaderLabels(["Setting", "Value"])
        self.verticalHeader().hide()
        self.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.setShowGrid(False)
        self.setAlternatingRowColors(True)
        self.setTabKeyNavigation(False)
        self.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Interactive)
        self.horizontalHeader().setStretchLastSection(True)
        self.horizontalHeader().sectionResized.connect(lambda *_: self.resizeRowsToContents())

    def sizeHint(self):
        return QSize(230, 220)

    def showEvent(self, event):
        super().showEvent(event)
        self.horizontalHeader().resizeSection(0, round(self.viewport().width() * 0.46))

    def show_rows(self, rows):
        self.setRowCount(len(rows))
        for index, pair in enumerate(rows):
            for column, text in enumerate(pair):
                item = QTableWidgetItem(text)
                item.setToolTip(text)
                self.setItem(index, column, item)
        self.resizeRowsToContents()
