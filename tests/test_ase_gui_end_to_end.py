"""What ASE draws is what the micrograph shows, for any particle at any angle.

These tests open files in the real ASE GUI, turn the view with ASE's own
controls, press the tool's Run button and compare the micrograph with the
circles that ASE put on its Tk canvas. Canvas coordinates are the only source of
"where the atoms should be": no view matrix is applied here.

``match`` compares a micrograph with the linear phase-contrast picture of the
drawn atoms (underfocus, so atoms are dark). It must fit clearly better than the
mirrored, transposed, upside-down and 5 degree misrotated alternatives.
"""

import csv
import json
import warnings

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, mx2, nanotube
from ase.cluster import Decahedron
from ase.constraints import FixAtoms
from ase.data.s22 import create_s22_system
from ase.io import read, write
from ase.utils import irotate, rotate
from scipy.ndimage import minimum_filter
from scipy.optimize import linear_sum_assignment, minimize

pytestmark = [pytest.mark.gui, pytest.mark.slow]

KV, DEFOCUS = 300.0, 40.0
LENS = dict(
    voltage=KV,
    defocus=DEFOCUS,
    dose=1e9,
    image_size=192,
    wave_res=192,
    cs=0,
    c5=0,
    astigmatism=0,
    coma=0,
    focal_spread=2,
    angular_spread=0,
    preview_image_size=192,
    preview_wave_res=192,
)
TILT = (31, -17, 63)


# ------------------------------------------------------------------ specimens
def grain(crystal, radius, repeat=8):
    """Off-centre ellipsoid with a corner cut off: no symmetry left."""
    big = crystal.repeat(repeat)
    offset = big.positions - big.cell.array.sum(axis=0) / 2 - [0.5, 1.1, 1.7]
    keep = np.linalg.norm(offset / [1.0, 0.8, 1.25], axis=1) < radius
    keep &= offset @ [0.5, 0.6, 0.62] < 0.55 * radius
    return Atoms(big.numbers[keep], big.positions[keep])


def inp(radius=9.0):
    return grain(bulk("InP", "zincblende", a=5.87, cubic=True), radius)


def in_box(atoms, vacuum=6.0, pbc=True, cell=None):
    atoms.center(vacuum=vacuum)
    if cell is not None:
        atoms.set_cell(cell)
        atoms.center()
    atoms.pbc = pbc
    return atoms


def metal():
    """Part of a five-fold twinned particle: its lattice has no inversion centre."""
    atoms = Decahedron("Au", 5, 3, 0)
    keep = atoms.positions @ [0.8, 0.5, 0.33] < 5
    return Atoms(atoms.numbers[keep], atoms.positions[keep])


def alloy():
    atoms = grain(bulk("Ni", cubic=True, a=3.7), 8)
    atoms.numbers[np.random.default_rng(3).random(len(atoms)) < 0.4] = 78
    return in_box(atoms, vacuum=0.5, pbc=False)


def ionic():
    return in_box(
        grain(
            Atoms(
                "SrTiO3",
                cell=[3.905] * 3,
                pbc=True,
                scaled_positions=[(0, 0, 0), (0.5, 0.5, 0.5), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)],
            ),
            8,
        )
    )


def semiconductor():
    """POSCAR with selective dynamics, as relaxations leave it."""
    atoms = in_box(inp())
    atoms.set_constraint(FixAtoms(range(0, len(atoms), 2)))
    return atoms


def molecule():
    return in_box(create_s22_system("Adenine-thymine_Watson-Crick_complex"))


def tube():
    """Chiral carbon tube, periodic along its axis only, with gold on one side."""
    atoms = nanotube(6, 2, length=1, vacuum=8)
    atoms += Atoms("Au3", atoms.cell.array.sum(axis=0) / 2 + [[5.5, 0, -6], [5.5, 2.4, -4.5], [4, 4.5, -7]])
    return atoms


def flake():
    atoms = mx2("MoS2", size=(6, 6, 1))
    keep = atoms.positions @ [1, 0.35, 0] < 13
    return in_box(Atoms(atoms.numbers[keep], atoms.positions[keep]))


def across_boundary():
    atoms = in_box(inp())
    atoms.positions += atoms.cell.array.sum(axis=0) * [0.5, 0.45, 0.4]
    atoms.wrap()
    return atoms


def skewed():
    return in_box(inp(), cell=[[34, 0, 0], [9, 33, 0], [5, 7, 35]])


def core_shell():
    atoms = grain(bulk("Cu", cubic=True, a=3.9), 19, repeat=14)
    centre = atoms.positions.mean(axis=0) + [3, 2, -4]
    atoms.numbers[np.linalg.norm(atoms.positions - centre, axis=1) < 9] = 79
    return atoms


# Views avoid those where a crystal shows a single set of lattice planes: turning
# about the plane normal then hardly changes a real micrograph either.
CASES = {  # name: (specimen, file name, how the view is turned)
    "metal-xyz": (metal, "a.xyz", "mouse"),
    "ionic-cif": (ionic, "a.cif", "dialog"),
    "semiconductor-poscar": (semiconductor, "POSCAR", "fields"),
    "molecule-pdb": (molecule, "a.pdb", "mouse"),
    "alloy-extxyz-tight": (alloy, "a.extxyz", "dialog"),
    "tube-traj": (tube, "a.traj", "X"),
    "flake-cif": (flake, "a.cif", "mouse"),
    "skewed-poscar": (skewed, "POSCAR", "zone"),
    "skewed-poscar-plane": (skewed, "POSCAR", "Shift+J"),
    "core-shell-xyz": (core_shell, "a.xyz", "fields"),
}


# ----------------------------------------------------------- driving the GUI
class App:
    def __init__(self, atoms_or_path, **lens):
        from ase.gui.gui import GUI
        from ase.gui.images import Images

        if isinstance(atoms_or_path, Atoms):
            images = [atoms_or_path]
        else:
            images = Images()
            images.read([str(atoms_or_path)])
        self.gui = GUI(images)
        self.tcl_errors = []
        self.gui.window.win.report_callback_exception = lambda *error: self.tcl_errors.append(error)
        self.tool = self.gui.abtem_tem_window()
        for name, value in {**LENS, **lens}.items():
            getattr(self.tool, name).value = value
        self.update()

    def update(self):
        for _ in range(3):
            self.gui.window.win.update()

    def drag(self, start, stop):
        canvas = self.gui.window.canvas
        canvas.event_generate("<ButtonPress-3>", x=start[0], y=start[1])
        for part in (0.3, 0.7, 1):
            x, y = np.rint(np.add(start, part * np.subtract(stop, start))).astype(int)
            canvas.event_generate("<B3-Motion>", x=x, y=y)
        canvas.event_generate("<ButtonRelease-3>", x=stop[0], y=stop[1])
        self.update()

    def type_angles(self, *angles):
        self.tool._notebook.select(0)  # only a visible field takes the keyboard
        for field, angle in zip((self.tool.rx, self.tool.ry, self.tool.rz), angles):
            field.widget.focus_force()
            self.update()
            field.widget.delete(0, "end")
            field.widget.insert(0, str(angle))
            self.update()
        field.widget.event_generate("<Return>")
        self.update()
        np.testing.assert_allclose(self.gui.axes, rotate("{}x,{}y,{}z".format(*angles)), atol=1e-12)

    def turn(self, route):
        if route == "mouse":
            self.drag((200, 200), (310, 150))
            self.drag((150, 300), (190, 210))
        elif route == "dialog":
            dialog = self.gui.rotate_window()
            for field, angle in zip(dialog.rotate, (-74, 128, 11)):
                field.value = angle
            dialog.change()
        elif route == "fields":
            self.type_angles(*TILT)
        elif route == "zone":
            for field, index in zip((self.tool.uvw_u, self.tool.uvw_v, self.tool.uvw_w), (1, -2, 3)):
                field.value = index
            press(self.tool.win.win, "Set View to Zone Axis [u v w]")
        else:
            self.gui.set_view(route)
        self.update()

    def run(self):
        """Press Run; return the image as displayed, and the metadata."""
        self.tool._last_meta = None
        press(self.tool.win.win, "Run TEM / HRTEM Image")
        assert self.tool._last_meta is not None, self.tool.status.text
        return shown(self.tool._image_ax), self.tool._last_meta

    def drawn(self, *tilts):
        """Where ASE drew each visible atom: position [Å] right/up, and element.

        With ``tilts`` (about screen directions), one such pair for each tilt.
        """
        axes, window, found = self.gui.axes, self.gui.window, []
        element = {self.gui.colors[z]: z for z in set(self.gui.atoms.numbers)}
        for tilt in tilts or ("",):
            self.gui.axes = axes @ rotate(tilt)
            self.gui._do_zoom(6)  # canvas coordinates are whole pixels
            circles = visible_circles(window)
            box = np.array([window.canvas.coords(i) for i in circles])
            position = np.column_stack([box[:, 0] + box[:, 2], -box[:, 1] - box[:, 3]]) / 2 / self.gui.scale
            found.append((position, np.array([element[window.canvas.itemcget(i, "fill")] for i in circles])))
            self.gui.scale /= 6
        self.gui.axes = axes
        if hasattr(self.gui, "end_interaction"):  # ASE 3.30 and later
            self.gui.end_interaction()
        return found if tilts else found[0]


def visible_circles(window):
    """Canvas items of the drawn atoms. ASE 3.30 reuses hidden items, 3.29 redraws."""
    if hasattr(window, "_canvas_pools"):
        return [item["id"] for item in window._canvas_pools["oval"] if item["visible"]]
    return [item for item in window.canvas.find_all() if window.canvas.type(item) == "oval"]


def press(widget, text):
    """Invoke the first button with this label, as a click does."""
    stack = [widget]
    while stack:
        item = stack.pop()
        if item.winfo_class() == "Button" and item.cget("text") == text:
            return item.invoke()
        stack.extend(item.winfo_children())
    raise AssertionError(f"no button {text!r}")


def shown(axes):
    """Displayed image; also checks that it is not stretched on screen."""
    (picture,) = axes.images
    assert axes.get_aspect() == 1.0 and picture.origin == "upper"
    return np.asarray(picture.get_array())


@pytest.fixture
def app(monkeypatch):
    import ase.gui.ui as ui

    opened, messages = [], []

    def close():
        import tkinter

        while opened:
            opened[-1].tool.win.close()
            assert not opened[-1].tcl_errors
            opened.pop().gui.window.win.destroy()
            tkinter._default_root = None

    def start(specimen, **lens):
        close()
        opened.append(App(specimen, **lens))
        opened[0].messages = messages
        return opened[0]

    monkeypatch.setattr(ui, "error", lambda *text: messages.append(text))
    monkeypatch.setattr(ui, "ask_question", lambda *text: messages.append(text) or True)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        yield start
        close()
    assert not [w for w in caught if "Suppressed exception" in str(w.message)]
    assert not messages  # a test that expects a message clears it


# ---------------------------------------------------- comparing with the canvas
def picture_of(position, numbers, shape, step, defocus=DEFOCUS):
    """Linear phase contrast of atoms at ``position`` [Å], centred, atoms positive."""
    kx, ky = np.fft.fftfreq(shape[1], step[0]), -np.fft.fftfreq(shape[0], step[1])
    centred = position - (position.min(axis=0) + position.max(axis=0)) / 2
    wave = np.einsum(
        "a,ay,ax->yx",
        np.asarray(numbers, float) ** 0.8,
        np.exp(-2j * np.pi * np.outer(centred[:, 1], ky)),
        np.exp(-2j * np.pi * np.outer(centred[:, 0], kx)),
        optimize=True,
    )
    g2 = kx[None] ** 2 + ky[:, None] ** 2
    volts = KV * 1e3
    wavelength = 12.2643 / np.sqrt(volts * (1 + 0.978476e-6 * volts))
    wave *= np.exp(-2 * np.pi**2 * 0.25**2 * g2) * np.sin(np.pi * wavelength * defocus * g2)
    return np.fft.fftshift(np.fft.ifft2(wave).real)


def similarity(image, picture):
    """Highest correlation over all shifts; positive only if atoms are dark."""
    a, b = image.mean() - image, picture - picture.mean()
    both = np.fft.ifft2(np.fft.fft2(a) * np.conj(np.fft.fft2(b))).real
    return both.max() / np.sqrt((a**2).sum() * (b**2).sum())


def alternatives(app, image, meta):
    """Similarity of the drawn orientation, of its mirror images, and of 5 degree errors."""
    step = meta["actual_sampling_angstrom"]
    right = picture_of(*app.drawn(), image.shape, step)
    flipped = [right[:, ::-1], right[::-1], right[::-1, ::-1]]
    if image.shape[0] == image.shape[1]:
        flipped += [right.T, right[::-1, ::-1].T]
    tilted = [picture_of(*drawn, image.shape, step) for drawn in app.drawn("5x", "-5x", "5y", "-5y", "5z", "-5z")]
    return [max(similarity(image, p) for p in group) for group in ([right], flipped, tilted)]


def match(app, image, meta, least=0.85, margin=0.08):
    right, flipped, tilted = alternatives(app, image, meta)
    print(f"similarity {right:.3f}, flipped {flipped:.3f}, 5 degrees off {tilted:.3f}")
    assert right > least
    assert right > flipped + margin
    assert right > tilted + margin


def position_error(app, image, meta):
    """Largest atom displacement [Å] in the best linear map from canvas to micrograph."""
    position, numbers = app.drawn()
    position = position - (position.min(axis=0) + position.max(axis=0)) / 2
    step = meta["actual_sampling_angstrom"]
    target = image.mean() - image

    def misfit(p):
        mapped = position @ (np.eye(2) + p[:4].reshape(2, 2) / 20) + p[4:]
        # Keep the origin: picture_of centres what it is given.
        centre = (mapped.min(axis=0) + mapped.max(axis=0)) / 2
        picture = picture_of(mapped, numbers, image.shape, step)
        shift = np.exp(
            -2j
            * np.pi
            * (
                np.fft.fftfreq(image.shape[1], step[0])[None] * centre[0]
                - np.fft.fftfreq(image.shape[0], step[1])[:, None] * centre[1]
            )
        )
        picture = np.fft.ifft2(np.fft.fft2(picture) * shift).real
        return -np.sum(target * picture) / np.linalg.norm(target) / np.linalg.norm(picture)

    best = minimize(misfit, np.zeros(6), method="Powell", options=dict(xtol=1e-3, ftol=1e-6, maxfev=400)).x
    moved = position @ (best[:4].reshape(2, 2) / 20)
    return np.linalg.norm(moved, axis=1).max(), best[4:]


def dark_spots(image, step, count):
    """Positions [Å] right/up of the ``count`` darkest local minima, to a fraction of a pixel."""
    rows, columns = np.nonzero((image == minimum_filter(image, size=5, mode="wrap")))
    inside = (rows > 1) & (rows < image.shape[0] - 2) & (columns > 1) & (columns < image.shape[1] - 2)
    rows, columns = rows[inside], columns[inside]
    order = np.argsort(image[rows, columns])[:count]
    found = []
    for r, c in zip(rows[order], columns[order]):
        a, b, d = image[r, c - 1], image[r, c], image[r, c + 1]
        e, f = image[r - 1, c], image[r + 1, c]
        found.append(
            [(c + (a - d) / (2 * (a - 2 * b + d))) * step[0], -(r + (e - f) / (2 * (e - 2 * b + f))) * step[1]]
        )
    return np.array(found)


def spot_errors(app, image, meta):
    """Distance [Å] of every dark spot from the atom that ASE drew there (one to one)."""
    position, _ = app.drawn()
    spots = dark_spots(image, meta["actual_sampling_angstrom"], len(position))
    assert len(spots) == len(position)
    position, spots = position - position.mean(axis=0), spots - spots.mean(axis=0)
    pairs = linear_sum_assignment(np.linalg.norm(position[:, None] - spots[None], axis=2))
    difference = position[pairs[0]] - spots[pairs[1]]
    return np.linalg.norm(difference - np.median(difference, axis=0), axis=1)


def treatment(meta):
    return meta["user_metadata"]["specimen_treatment"]


# ----------------------------------------------------------------------- tests
@pytest.mark.parametrize("name", CASES)
def test_any_particle_file_at_any_angle(app, tmp_path, name):
    build, filename, route = CASES[name]
    write(tmp_path / filename, build())
    window = app(tmp_path / filename)
    before = window.gui.atoms.copy()
    window.turn(route)
    assert not np.allclose(window.gui.axes, np.eye(3))
    image, meta = window.run()
    match(window, image, meta)
    error, shift = position_error(window, image, meta)
    print(f"{name}: {len(before)} atoms, largest position error {error:.3f} Å, common offset {shift.round(3)}")
    assert error < 0.12
    assert treatment(meta)["kind"] == "isolated" and treatment(meta)["note"]
    assert meta["preparation"]["prepared_atom_count"] == len(before)
    np.testing.assert_allclose(
        meta["user_metadata"]["ase_view_angles_display_xyz"], irotate(window.gui.axes), atol=1e-3
    )
    assert window.gui.atoms == before
    assert len(window.gui.atoms.constraints) == len(before.constraints)


def test_every_spot_is_an_atom(app, tmp_path):
    """Sparse gold atoms: found in the image without knowing where to look."""
    points = [[0, 0, 0], [9, 1, 2], [3, 8, 1], [1, 3, 10], [12, 9, 5], [7, 13, 12], [14, 2, 13]]
    write(tmp_path / "a.xyz", Atoms("Au7", points))
    # A larger focal spread smooths the spots, whose darkest pixel is then their middle.
    window = app(tmp_path / "a.xyz", image_size=256, wave_res=256, focal_spread=20)
    for route in ("mouse", "dialog", "X", "Y", "Shift+X", "fields"):
        window.turn(route)
        errors = spot_errors(window, *window.run())
        position, _ = window.drawn()
        others = np.linalg.norm(position[:, None] - position[None], axis=2) + 99 * np.eye(len(position))
        alone = others.min(axis=1) > 2  # overlapping spots pull each other's minimum
        print(f"{route}: largest spot error {errors[alone].max():.3f} Å ({alone.sum()} of {len(alone)} atoms)")
        assert alone.sum() >= 5 and errors[alone].max() < 0.03 and errors.max() < 0.1


def test_single_atom(app):
    window = app(Atoms("Au"))
    window.turn("mouse")
    image, meta = window.run()
    (spot,) = dark_spots(image, meta["actual_sampling_angstrom"], 1)
    middle = np.array(meta["field_of_view_angstrom"]) / 2
    # Pixel (row, column) lies at (column, rows - 1 - row) steps from the lower left.
    step = meta["actual_sampling_angstrom"]
    assert np.allclose([spot[0], (image.shape[0] - 1) * step[1] + spot[1]], middle, atol=0.06)
    right = picture_of(*window.drawn(), image.shape, step)
    assert similarity(image, right) > 0.8


def test_crystal_repeats_at_zone_axis_and_is_shown_as_is_elsewhere(app, tmp_path):
    write(tmp_path / "POSCAR", bulk("InP", "zincblende", a=5.87, cubic=True).repeat((3, 3, 2)))
    window = app(tmp_path / "POSCAR")
    atoms = len(window.gui.atoms)
    window.turn("mouse")
    image, meta = window.run()
    assert treatment(meta)["kind"] == "isolated" and "exactly the atoms shown" in treatment(meta)["note"]
    assert meta["preparation"]["prepared_atom_count"] == atoms
    match(window, image, meta)

    # With less focal spread, ripples finer than in the comparison picture appear.
    window = app(bulk("InP", "zincblende", a=5.87, cubic=True), focal_spread=20)
    press(window.tool.win.win, "[110]")
    image, meta = window.run()
    assert treatment(meta)["kind"] == "periodic"
    assert meta["user_metadata"]["zone_axis_uvw"] == [1, 1, 0]
    dialog = window.gui.repeat_window()  # let ASE draw the neighbours as well
    for field in dialog.repeat:
        field.value = 3
    dialog.change()
    size, columns = np.array(meta["field_of_view_angstrom"]), []
    for position, number in zip(*window.drawn()):  # atom columns of the repeating image, each once
        if not any(
            number == n and np.linalg.norm((position - p + size / 2) % size - size / 2) < 0.1 for p, n in columns
        ):
            columns.append((position, number))
    assert len(columns) == 8  # four In-P pairs in 5.87 x 8.30 Å
    picture = picture_of(
        np.array([p for p, _ in columns]), [n for _, n in columns], image.shape, meta["actual_sampling_angstrom"]
    )
    assert similarity(image, picture) > 0.9
    assert similarity(image, picture) > similarity(image, picture[::-1, ::-1]) + 0.1  # In-P, not P-In

    window.drag((200, 200), (260, 230))
    _, meta = window.run()
    assert meta["user_metadata"]["zone_axis_uvw"] is None


def test_particle_stored_across_the_boundary(app, tmp_path):
    """ASE draws the pieces at opposite sides; the micrograph shows the joined particle."""
    write(tmp_path / "a.cif", across_boundary())
    window = app(tmp_path / "a.cif")
    window.turn("zone")
    image, meta = window.run()
    assert treatment(meta)["joined"] and "joined across the cell boundary" in treatment(meta)["note"]
    axes = window.gui.axes
    window = app(in_box(inp()))  # the same particle in one piece
    window.gui.axes = axes
    window.gui.draw()
    match(window, image, meta)


def test_sheet_flat_and_tilted(app):
    sheet = mx2("MoS2", size=(4, 4, 1), vacuum=8)
    sheet.pbc = [True, True, False]
    window = app(sheet)
    _, meta = window.run()
    assert treatment(meta)["kind"] == "periodic"
    window.turn("fields")
    image, meta = window.run()
    assert treatment(meta)["kind"] == "isolated"
    assert meta["preparation"]["prepared_atom_count"] == 48
    match(window, image, meta)


def test_unequal_box_is_not_stretched(app, tmp_path):
    """A repeating 8 x 13 Å box: pixels are not square, the display must be."""
    crystal = Atoms("AuCuS", cell=[8, 13, 6], pbc=True, positions=[(1, 2, 1), (4.2, 4.1, 3), (2.1, 9.3, 4)])
    window = app(crystal)
    window.tool.out_path.value = str(tmp_path / "a.png")
    image, meta = window.run()
    assert treatment(meta)["kind"] == "periodic"
    left, right, bottom, top = window.tool._image_ax.images[0].get_extent()
    assert (right - left, top - bottom) == pytest.approx((8, 13))
    right, flipped, _ = alternatives(window, image, meta)  # 3 Å thick: 5 degrees move atoms by 0.1 Å only
    assert right > 0.85 and right > flipped + 0.1
    assert "stretched" in window.tool.status.text

    particle = in_box(inp(), vacuum=2, pbc=False)
    particle.set_cell(particle.cell.lengths() + [30, 10, 20])
    window = app(particle)
    window.turn("fields")
    image, meta = window.run()
    step = meta["actual_sampling_angstrom"]
    assert step[0] == pytest.approx(step[1])  # so a saved PNG has true angles
    assert "pixels are square" in treatment(meta)["note"]
    match(window, image, meta)


def test_switching_structure_while_the_tool_is_open(app, tmp_path):
    silicon = bulk("Si", cubic=True).repeat(2)
    window = app(silicon)
    entry = type("Entry", (), dict(source="c2db", id="X1", formula="Si", name="n", metadata={"a": 1}))
    window.tool._load_structure_into_gui(silicon, entry)
    press(window.tool.win.win, "[110]")
    _, meta = window.run()
    assert meta["user_metadata"]["structure_database_id"] == "X1"

    write(tmp_path / "frames.traj", [inp(), molecule()])
    window.gui.open(filename=str(tmp_path / "frames.traj"))
    image, meta = window.run()  # at once: the view did not change, the structure did
    assert len(window.gui.atoms) == meta["preparation"]["prepared_atom_count"] == len(molecule())
    assert meta["user_metadata"]["structure_database_id"] is None
    assert meta["user_metadata"]["zone_axis_uvw"] is None
    window.turn("fields")
    match(window, *window.run())
    window.gui.step("Home")  # other frame, other number of atoms, same view
    image, meta = window.run()
    assert meta["preparation"]["prepared_atom_count"] == len(inp())
    match(window, image, meta)


def test_ase_view_repeat(app):
    """ASE repeats atoms but leaves gui.atoms.cell at one cell."""
    particle = in_box(inp(7), vacuum=3)
    window = app(particle)
    single = len(window.gui.atoms)
    dialog = window.gui.repeat_window()
    dialog.repeat[0].value = 2
    dialog.change()
    assert len(window.gui.atoms) == 2 * single and window.gui.atoms.cell[0, 0] < 25  # ASE's convention
    window.turn("fields")
    image, meta = window.run()
    match(window, image, meta)
    script = window.tool._build_repro_script()
    assert "atoms = atoms.repeat((2, 1, 1))" in script

    window = app(bulk("InP", "zincblende", a=5.87, cubic=True))
    dialog = window.gui.repeat_window()
    for field, count in zip(dialog.repeat, (3, 2, 1)):
        field.value = count
    dialog.change()
    _, meta = window.run()
    assert treatment(meta)["kind"] == "periodic"
    volume = np.prod(np.diag(meta["preparation"]["prepared_cell_angstrom"]))
    assert meta["preparation"]["prepared_atom_count"] / volume == pytest.approx(8 / 5.87**3)
    window.turn("fields")
    match(window, *window.run())
    dialog.set_unit_cell()
    window.gui.set_view("Z")
    _, meta = window.run()
    assert treatment(meta)["kind"] == "periodic" and meta["preparation"]["prepared_atom_count"] == 48

    dialog.repeat[2].value = 2
    dialog.change()
    press(window.tool.win.win, "Set as Finite Particle (no PBC)")
    assert len(window.gui.atoms) == 96 and window.gui.atoms.cell.lengths() == pytest.approx([17.61, 11.74, 11.74])
    window.turn("fields")
    match(window, *window.run())


def test_hidden_fixed_moved_and_deleted_atoms(app):
    window = app(inp())
    gui = window.gui
    count = len(gui.atoms)
    gui.atoms.set_constraint(FixAtoms(range(count)))
    window.turn("fields")
    match(window, *window.run())  # fixed atoms turn with the rest

    far = np.argsort(gui.atoms.positions @ [1, 0.3, 0.1])
    gui.set_selected_atoms(far[-30:])
    gui.really_delete_selected_atoms()
    image, meta = window.run()
    assert meta["preparation"]["prepared_atom_count"] == count - 30
    match(window, image, meta)

    far = np.argsort(gui.atoms.positions @ [0, 1, 0])
    gui.set_selected_atoms(far[-12:])
    gui.toggle_move_mode()
    gui.window.canvas.focus_force()
    for _ in range(25):
        gui.window.win.event_generate("<Right>")
    gui.toggle_move_mode()
    gui.set_selected_atoms([])
    image, meta = window.run()
    match(window, image, meta)

    gui.set_selected_atoms(range(5))
    gui.hide_selected()
    _, meta = window.run()
    assert meta["preparation"]["prepared_atom_count"] == count - 30
    assert "5 hidden atoms are included" in treatment(meta)["note"]


def test_typed_angles_are_applied_by_run(app):
    window = app(inp())
    tool = window.tool
    window.type_angles(0, 25, 10)
    window.update()
    tool.rx.widget.focus_force()
    window.update()
    tool.rx.widget.delete(0, "end")
    tool.rx.widget.insert(0, "40")  # no Enter, straight to Run
    image, meta = window.run()
    np.testing.assert_allclose(window.gui.axes, rotate("40x,25y,10z"), atol=1e-9)
    assert meta["user_metadata"]["orientation_source"] == "manual_angles"
    match(window, image, meta)
    window.drag((200, 200), (300, 260))  # the field still has the focus
    tool._refresh_view_readout()
    np.testing.assert_allclose([tool.rx.value, tool.ry.value, tool.rz.value], irotate(window.gui.axes), atol=1e-3)
    image, meta = window.run()
    np.testing.assert_allclose(
        meta["user_metadata"]["ase_view_angles_display_xyz"], irotate(window.gui.axes), atol=1e-3
    )
    match(window, image, meta)


def test_visiting_a_field_does_not_move_the_view(app):
    window = app(bulk("Si", cubic=True).repeat(2))
    press(window.tool.win.win, "[111]")
    exact = window.gui.axes.copy()
    for field in (window.tool.rx, window.tool.ry, window.tool.rx):
        field.widget.focus_force()
        window.update()
    np.testing.assert_array_equal(window.gui.axes, exact)
    _, meta = window.run()
    assert treatment(meta)["kind"] == "periodic"  # only possible at the exact zone axis
    assert meta["user_metadata"]["zone_axis_uvw"] == [1, 1, 1]


def test_preview_tab_keeps_the_microscope_settings(app):
    window = app(inp())
    tool = window.tool
    window.turn("fields")
    image, _ = window.run()
    press(tool.win.win, "Update Quick Preview")
    window.update()
    assert (tool.defocus.value, tool.dose.value, tool.focal_spread.value) == (DEFOCUS, LENS["dose"], 2)
    np.testing.assert_allclose(shown(tool._preview_ax), image, atol=0.02)
    again, _ = window.run()
    np.testing.assert_allclose(again, image, atol=0.02)
    tool._notebook.select(tool._preview_tab)
    window.update()
    scale = tool._sliders["defocus"][0]
    scale.set(-20)  # a user's move is still applied
    window.update()
    assert tool.defocus.value == -20


def test_files_sweep_export_and_script_agree_with_run(app, tmp_path, monkeypatch):
    from matplotlib import colormaps
    from matplotlib.image import imread
    from tkinter import filedialog

    write(tmp_path / "a.cif", in_box(inp()))
    window = app(tmp_path / "a.cif")
    tool = window.tool
    window.turn("mouse")
    tool.out_path.value = str(tmp_path / "a.png")
    image, meta = window.run()
    np.testing.assert_allclose(imread(tmp_path / "a.png"), colormaps["gray"](image, bytes=True) / 255, atol=1e-6)
    stored = json.loads((tmp_path / "a.json").read_text())
    assert stored["ase_view_axes"] == window.gui.axes.tolist()
    assert treatment(stored) == treatment(meta) and stored["returned_array_shape"] == [192, 192]

    tool.save_meta.var.set(False)
    tool.out_path.value = str(tmp_path / "b.png")
    window.run()
    np.testing.assert_allclose(imread(tmp_path / "b.png")[..., 0], image, atol=0.02)
    assert not (tmp_path / "b.json").exists()

    tool.bench_folder.value = str(tmp_path / "sweep")
    tool.bench_defocus.value, tool.bench_focal.value, tool.bench_angular.value = f"{DEFOCUS}, -{DEFOCUS}", "2", "0"
    press(tool.win.win, "Run Parameter Sweep")
    with open(tmp_path / "sweep" / "sweep_benchmark_index.csv") as file:
        rows = list(csv.DictReader(file))
    assert [float(row["defocus"]) for row in rows] == [DEFOCUS, -DEFOCUS]
    np.testing.assert_allclose(
        [float(rows[0][f"{axis}_rotation"]) for axis in "xyz"], irotate(window.gui.axes), atol=1e-3
    )
    sweep = [imread(tmp_path / "sweep" / row["filename"])[..., 0] for row in rows]
    np.testing.assert_allclose(sweep[0], image, atol=0.02)
    assert np.corrcoef(sweep[1].ravel(), image.ravel())[0, 1] < 0  # overfocus: bright atoms

    monkeypatch.setattr(filedialog, "asksaveasfilename", lambda **options: str(tmp_path / options["initialfile"]))
    press(tool.win.win, "Export Oriented Structure (.extxyz)")
    exported = read(tmp_path / "structure.extxyz")
    position, numbers = window.drawn()
    for element in set(numbers):  # drawing order is by depth, so compare as sets
        a = position[numbers == element] - position.mean(axis=0)
        b = exported.positions[exported.numbers == element, :2] - exported.positions[:, :2].mean(axis=0)
        distance = np.linalg.norm(a[:, None] - b[None], axis=2)
        pairs = linear_sum_assignment(distance)
        assert len(a) == len(b) and distance[pairs].max() < 0.05

    press(tool.win.win, "Export Reproducible Python Script (.py)")
    monkeypatch.chdir(tmp_path)
    scope = {"atoms": read(tmp_path / "a.cif")}
    exec((tmp_path / "reproduce_tem.py").read_text(), scope)
    np.testing.assert_allclose(scope["img"], image, atol=0.02)


def test_diffraction_has_the_orientation_on_screen(app):
    """Compared with the squared Fourier transform of the atoms that ASE drew."""
    window = app(inp())
    window.turn("mouse")
    window.tool.diff_block_direct.var.set(True)
    press(window.tool.win.win, "Run Diffraction Pattern")
    image, meta = shown(window.tool._diff_ax), window.tool._last_meta
    assert len(window.messages) == 1 and "diffuse pattern" in window.messages.pop()[1]
    assert treatment(meta)["kind"] == "isolated"
    position, numbers = window.drawn()
    step = meta["reciprocal_sampling_inverse_angstrom"]
    middle = np.array(image.shape) // 2
    ky = -(np.arange(image.shape[0]) - (image.shape[0] - 1 - middle[0])) * step[1]
    kx = (np.arange(image.shape[1]) - middle[1]) * step[0]
    wave = np.einsum(
        "a,ay,ax->yx",
        numbers.astype(float),
        np.exp(-2j * np.pi * np.outer(position[:, 1], ky)),
        np.exp(-2j * np.pi * np.outer(position[:, 0], kx)),
        optimize=True,
    )
    g = np.hypot(kx[None], ky[:, None])
    ring = (g > 0.2) & (g < 0.9)
    expected = np.abs(wave) * np.exp(-2.5 * g)

    def fit(pattern):
        return np.corrcoef(np.sqrt(image[ring]), pattern[ring])[0, 1]

    right = fit(expected)
    # The inverted pattern is the same by Friedel's law; a mirrored one is not.
    others = [fit(np.roll(expected[:, ::-1], 1, axis=1)), fit(np.roll(expected[::-1], -1, axis=0))]
    print(f"diffraction similarity {right:.3f}, mirrored {max(others):.3f}")
    assert right > 0.8 and right > max(others) + 0.3


def test_problems_are_explained(app):
    window = app(inp())
    window.tool.image_size.value = 96
    window.run()
    assert "lower left 50 %" in window.messages.pop()[1]
    atoms = inp()
    atoms.numbers[:3] = 0
    window = app(atoms)
    press(window.tool.win.win, "Run TEM / HRTEM Image")
    assert "3 atoms have no element" in window.messages.pop()[1]
    window = app(Atoms())
    press(window.tool.win.win, "Run TEM / HRTEM Image")
    assert "No structure" in window.messages.pop()[1]


def test_partly_occupied_sites_are_reported(app, tmp_path):
    from ase.spacegroup import crystal

    mixed = crystal(
        ["Au", "Cu"],
        [(0, 0, 0), (0.5, 0.5, 0.5)],
        spacegroup=221,
        cellpar=[3.1, 3.1, 3.1, 90, 90, 90],
        occupancies=[0.7, 1.0],
    )
    write(tmp_path / "a.cif", mixed)
    window = app(tmp_path / "a.cif")
    _, meta = window.run()
    assert ("Partly occupied" in treatment(meta)["note"]) == bool(window.gui.atoms.info.get("occupancy"))
    window = app(mixed)
    _, meta = window.run()
    assert "Partly occupied sites were simulated as full" in treatment(meta)["note"]
