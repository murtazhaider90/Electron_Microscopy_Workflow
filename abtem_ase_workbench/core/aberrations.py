"""Aberration coefficients in the three notations that microscopes and papers use.

All describe the same wave aberration, a length W(alpha, phi), for a ray at the angle
``alpha`` [rad] to the axis in the direction ``phi``, counted from screen right to screen up.
The phase is chi = 2 pi W / lambda.

* **abTEM, polar**: W = sum alpha^(n+1) / (n+1) C_nm cos(m (phi - phi_nm)).
* **Krivanek, a and b**: W = sum alpha^(n+1) / (n+1) (C_nm.a cos(m phi) + C_nm.b sin(m phi)).
* **Uhlemann and Haider**: W = Re[ ... ] with complex coefficients and omega = alpha exp(i phi):
  1/2 C1 w w* + 1/2 A1 w*^2 + B2 w^2 w* + 1/3 A2 w*^3 + 1/4 C3 (w w*)^2 + S3 w^3 w* + 1/4 A3 w*^4
  + B4 w^3 w*^2 + D4 w^4 w* + 1/5 A4 w*^5 + 1/6 C5 (w w*)^3 + S5 w^4 w*^2 + R5 w^5 w* + 1/6 A5 w*^6.

Two traps follow from these definitions. B2, S3, B4, D4, S5 and R5 carry no 1/(n+1), so abTEM's
magnitudes are 3, 4, 5, 5, 6 and 6 times larger. The same six multiply w, not w*, to the higher
power, so their phase counts the other way round: phi_nm = -arg / m. Tables that give the
directions in other axes, or with the image turned, need that rotation first: :func:`rotated`.

Values stay in the unit they come in (abTEM: Å). References are in docs/MICROSCOPY_PHYSICS.md.
"""

import cmath
import math

ROUND = ("C10", "C30", "C50")
# abTEM name: (Uhlemann-Haider name, abTEM magnitude / theirs, sign of their phase)
HAIDER = {
    "C10": ("C1", 1, 0),
    "C12": ("A1", 1, 1),
    "C21": ("B2", 3, -1),
    "C23": ("A2", 1, 1),
    "C30": ("C3", 1, 0),
    "C32": ("S3", 4, -1),
    "C34": ("A3", 1, 1),
    "C41": ("B4", 5, -1),
    "C43": ("D4", 5, -1),
    "C45": ("A4", 1, 1),
    "C50": ("C5", 1, 0),
    "C52": ("S5", 6, -1),
    "C54": ("R5", 6, -1),
    "C56": ("A5", 1, 1),
}
FROM_HAIDER = {theirs: ours for ours, (theirs, _, _) in HAIDER.items()}
NAMES = tuple(HAIDER)


def _fold(name):
    """The m of C_nm: how often the aberration repeats in one turn."""
    if name not in HAIDER:
        raise ValueError(f"Unknown aberration “{name}”. Known: {', '.join(NAMES)}.")
    return int(name[2])


def _polar(name, value):
    """``{C_nm: magnitude, phi_nm: degrees}`` of the complex number a + i b = C exp(i m phi)."""
    fold = _fold(name)
    if not fold:
        return {name: value.real}
    return {name: abs(value), f"phi{name[1:]}": math.degrees(cmath.phase(value) / fold)}


def _complex(polar):
    """``{C_nm: a + i b}`` of polar coefficients with directions in degrees."""
    for name in polar:
        if name.startswith("phi"):
            _fold(f"C{name[3:]}")
    return {
        name: float(value) * cmath.exp(1j * _fold(name) * math.radians(polar.get(f"phi{name[1:]}", 0.0)))
        for name, value in polar.items()
        if not name.startswith("phi")
    }


def from_krivanek(coefficients) -> dict:
    """abTEM's polar coefficients from Krivanek's, ``{"C10": .., "C12a": .., "C12b": ..}``.

    Returns magnitudes and, in degrees, directions ``phi``. Note that C10 = -defocus.
    """
    parts = {}
    for key, value in coefficients.items():
        name, axis = (key, "") if key in ROUND else (key[:-1], key[-1:])
        if axis not in ("", "a", "b") or name not in HAIDER or bool(axis) != bool(_fold(name)):
            raise ValueError(f"Unknown aberration “{key}”. Write C12a and C12b, but C10, C30 and C50 without a letter.")
        parts[name] = parts.get(name, 0) + (1j if axis == "b" else 1) * float(value)
    return {k: v for name, value in parts.items() for k, v in _polar(name, complex(value)).items()}


def to_krivanek(polar) -> dict:
    """Krivanek's a and b components of abTEM's polar coefficients (directions in degrees)."""
    out = {}
    for name, value in _complex(polar).items():
        out.update({name: value.real} if name in ROUND else {f"{name}a": value.real, f"{name}b": value.imag})
    return out


def from_haider(coefficients) -> dict:
    """abTEM's polar coefficients from the notation of Uhlemann and Haider.

    ``{"A1": complex}`` or ``{"A1": (magnitude, phase in degrees)}``. The phase is that of the
    complex coefficient. Some programs print the azimuth of the aberration instead; that is
    already abTEM's ``phi`` and must only be paired with the right magnitude.
    """
    out = {}
    for theirs, value in coefficients.items():
        if theirs not in FROM_HAIDER:
            raise ValueError(f"Unknown aberration “{theirs}”. Known: {', '.join(FROM_HAIDER)}.")
        name = FROM_HAIDER[theirs]
        _, factor, sign = HAIDER[name]
        value = cmath.rect(value[0], math.radians(value[1])) if isinstance(value, (tuple, list)) else complex(value)
        if not sign and abs(value.imag) > 1e-12 * abs(value):
            raise ValueError(f"{theirs} is a real number.")
        out.update(_polar(name, factor * (value.conjugate() if sign < 0 else value)))
    return out


def to_haider(polar) -> dict:
    """Complex coefficients of Uhlemann and Haider from abTEM's polar ones (directions in degrees)."""
    out = {}
    for name, value in _complex(polar).items():
        theirs, factor, sign = HAIDER[name]
        out[theirs] = (value.conjugate() if sign < 0 else value) / factor
    return out


def rotated(polar, degrees) -> dict:
    """The same lens described in axes that are turned by ``-degrees``: every direction grows by ``degrees``."""
    return {k: v + degrees if k.startswith("phi") else v for k, v in _with_directions(polar).items()}


def _with_directions(polar):
    out = dict(polar)
    for name in polar:
        if not name.startswith("phi") and _fold(name):
            out.setdefault(f"phi{name[1:]}", 0.0)
    return out


def microscope_settings(polar) -> dict:
    """Fields of ``MicroscopeSettings`` for polar coefficients in Å and degrees.

    ``MicroscopeSettings(voltage_kv=300, **microscope_settings(from_haider({...})))``
    """
    polar = _with_directions(polar)
    fields = {
        "C30": "cs_angstrom",
        "C50": "c5_angstrom",
        "C12": "astigmatism_angstrom",
        "phi12": "astigmatism_angle_deg",
        "C21": "coma_angstrom",
        "phi21": "coma_angle_deg",
    }
    out = {fields[k]: v for k, v in polar.items() if k in fields}
    if "C10" in polar:
        out["defocus_angstrom"] = -polar["C10"]
    out["higher_aberrations"] = {k: v for k, v in polar.items() if k not in fields and k != "C10"}
    return out
