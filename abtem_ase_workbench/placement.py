"""Projected atoms placed exactly, instead of shared between the four nearest grid points.

abTEM's default projection adds every atom to the grid by bilinear interpolation. That
multiplies its scattering by up to cos(pi k d) along each axis for a pixel ``d``, so equal
atoms scatter unequally to high angles. Here the position enters as the phase
exp(-2 pi i k r), which is exact at every spatial frequency of the grid. The scattering
factors are abTEM's own, and the class goes into ``abtem.Potential(integrator=...)``, a
public option.

Imports abTEM, so load this module only when a calculation starts.
"""

from typing import Any

import numpy as np
from abtem.core.backend import get_array_module
from abtem.core.utils import get_dtype
from abtem.integrals import ScatteringFactorProjectionIntegrals
from ase.data import chemical_symbols


class ExactPlacementIntegrals(ScatteringFactorProjectionIntegrals):
    """Infinite projection with exact atom positions.

    Costs one matrix product of ``grid x atoms x grid`` for each slice and element.
    """

    def integrate_on_grid(self, atoms, a, b, gpts, sampling, device="cpu") -> Any:
        xp = get_array_module(device)
        real, complex_ = get_dtype(complex=False), get_dtype(complex=True)
        if len(atoms) == 0:
            return xp.zeros(gpts, dtype=real)
        spectrum = xp.zeros(gpts, dtype=complex_)
        frequencies = [np.fft.fftfreq(n, d) for n, d in zip(gpts, sampling, strict=True)]
        for number in np.unique(atoms.numbers):
            places = atoms.positions[atoms.numbers == number]
            along_x, along_y = (
                xp.asarray(np.exp(-2j * np.pi * np.outer(k, places[:, axis])), dtype=complex_)
                for axis, k in enumerate(frequencies)
            )
            factor = self.get_scattering_factor(chemical_symbols[number], gpts, sampling, device)
            spectrum += (along_x @ along_y.T) * factor
        return (xp.fft.ifft2(spectrum).real / (sampling[0] * sampling[1])).astype(real)
