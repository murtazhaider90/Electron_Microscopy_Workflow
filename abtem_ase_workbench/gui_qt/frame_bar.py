"""First-to-last control for files that hold several structures."""

from PySide6.QtCore import QSignalBlocker, QSize, Qt, QTimer, Signal
from PySide6.QtWidgets import QHBoxLayout, QLabel, QSlider, QToolButton, QWidget

from .icons import set_icon
from .widgets import GAP

PLAY_INTERVAL_MS = 200


class FrameBar(QWidget):
    """Asks for a frame through ``requested``; the owner answers with :meth:`show_position`."""

    requested = Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.index, self.count = 0, 0
        row = QHBoxLayout(self)
        row.setContentsMargins(GAP, 0, GAP, 0)
        row.setSpacing(GAP)
        self.previous = self._button("previous", "Previous frame", lambda: self.requested.emit(self.index - 1))
        self.play = self._button("play", "Play", self.toggle_play)
        self.next = self._button("next", "Next frame", lambda: self.requested.emit(self.index + 1))
        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.slider.setAccessibleName("Frame")
        self.slider.setToolTip(
            "Edits stay with their frame until another file is opened. Undo covers the "
            "frame shown. A project stores the frame shown."
        )
        self.slider.valueChanged.connect(self.requested)
        self.label = QLabel()
        for widget in (self.previous, self.play, self.next):
            row.addWidget(widget)
        row.addWidget(self.slider, 1)
        row.addWidget(self.label)
        self.timer = QTimer(self, interval=PLAY_INTERVAL_MS)
        self.timer.timeout.connect(self._step)
        self.hide()

    @staticmethod
    def _button(name, text, slot):
        button = QToolButton()
        button.setIconSize(QSize(18, 18))
        set_icon(button, name)
        button.setToolTip(text)
        button.setAccessibleName(text)
        button.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        button.clicked.connect(lambda _checked=False: slot())
        return button

    def set_count(self, count):
        """Number of frames; none hides the bar and stops playing."""
        self.count = count
        self.timer.stop()
        with QSignalBlocker(self.slider):
            self.slider.setRange(0, max(0, count - 1))
        self.setVisible(count > 1)

    def show_position(self, index):
        self.index = index
        with QSignalBlocker(self.slider):
            self.slider.setValue(index)
        self.previous.setEnabled(index > 0)
        self.next.setEnabled(index < self.count - 1)
        playing = self.timer.isActive()
        set_icon(self.play, "pause" if playing else "play")
        self.play.setToolTip("Pause" if playing else "Play")
        self.play.setAccessibleName("Pause" if playing else "Play")
        self.label.setText(f"Frame {index + 1} of {self.count}")

    def toggle_play(self):
        if self.timer.isActive():
            self.timer.stop()
        elif self.count:
            if self.index == self.count - 1:
                self.requested.emit(0)
            self.timer.start()
        self.show_position(self.index)

    def _step(self):
        self.requested.emit(self.index + 1)
        if self.index >= self.count - 1:
            self.timer.stop()
            self.show_position(self.index)
