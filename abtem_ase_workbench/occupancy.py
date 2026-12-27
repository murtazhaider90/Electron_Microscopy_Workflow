"""Partly occupied sites: reading them, and filling them at random."""

from typing import Any

import numpy as np
from ase import Atoms
from ase.data import atomic_masses, atomic_numbers, chemical_symbols


class OccupancyError(ValueError):
    """The occupancies of a structure file cannot be used. ``args`` are what is wrong and what to do."""


def site_occupancies(atoms_or_info: Any) -> list[tuple[np.ndarray, dict[str, float]]]:
    """``[(atoms of the site kind, {element: fraction}), ...]`` for partly occupied sites.

    Read from what ASE stores: ``info["occupancy"]`` with the array ``spacegroup_kinds``
    (CIF), and the array ``occupancy`` (PDB). The fractions are those of the file; what is
    missing to 1 is empty. Sites that are full of one element are not listed.
    """
    arrays, info = atoms_or_info.arrays, atoms_or_info.info or {}
    found, table, kinds = [], info.get("occupancy"), arrays.get("spacegroup_kinds")
    if isinstance(table, dict) and kinds is not None:
        for kind in np.unique(kinds):
            site = table.get(str(kind), table.get(int(kind)))
            if not isinstance(site, dict):
                continue
            fractions = {str(k): float(v) for k, v in site.items() if v is not None and float(v) > 0}
            if fractions and (len(fractions) > 1 or min(fractions.values()) < 1 - 1e-3):
                found.append((np.flatnonzero(kinds == kind), fractions))
    column = arrays.get("occupancy")
    if column is not None and np.asarray(column).dtype.kind == "f":
        for value in np.unique(column):
            for number in np.unique(arrays["numbers"][column == value]):
                if 0 <= value < 1 - 1e-3:
                    members = np.flatnonzero((column == value) & (arrays["numbers"] == number))
                    found.append((members, {chemical_symbols[number]: float(value)}))
    return found


def check_sites(sites: list) -> None:
    """Raise :class:`OccupancyError` for unknown elements and for sites that are more than full."""
    for _, fractions in sites:
        unknown = [name for name in fractions if name not in atomic_numbers or name == "X"]
        if unknown:
            raise OccupancyError(
                f"“{unknown[0]}” on a shared site is not an element.",
                "Correct the element names in the structure file.",
            )
        total = sum(fractions.values())
        if total > 1 + 1e-2:
            raise OccupancyError(
                f"The occupancies of {'/'.join(fractions)} add up to {total:.3g}, which is more than 1.",
                "Correct them in the structure file.",
            )


def occupied_copies(atoms: Atoms, copies: int, seed: int, sites: list | None = None) -> list[Atoms]:
    """Random arrangements of a specimen with partly occupied sites.

    Every site is filled independently, with the probabilities of the file: this is a
    random alloy without short-range order. Averaging the *intensities* of many copies
    gives the sharp spots of the mean structure and the diffuse scattering between them.
    The choice is made for each atom of ``atoms``, so repeat a small cell first. Copy
    ``i`` depends on ``seed`` and ``i`` only. ``sites`` defaults to :func:`site_occupancies`.
    """
    sites = site_occupancies(atoms) if sites is None else sites
    check_sites(sites)
    out = []
    for index in range(int(copies)):
        rng = np.random.default_rng([int(seed), index])
        copy, keep = atoms.copy(), np.ones(len(atoms), bool)
        copy.set_constraint()
        for members, fractions in sites:
            symbols, values = list(fractions), np.array(list(fractions.values()))
            # Rounded thirds in a file may add up to a little more than 1.
            steps = np.cumsum(values / max(1.0, values.sum()))
            if abs(steps[-1] - 1) < 1e-2:
                steps[-1] = 1.0
            chosen = np.searchsorted(steps, rng.random(len(members)), side="right")
            keep[members] = chosen < len(symbols)
            filled = members[keep[members]]
            copy.numbers[filled] = [atomic_numbers[symbols[i]] for i in chosen[chosen < len(symbols)]]
            if copy.has("masses"):
                copy.arrays["masses"][filled] = atomic_masses[copy.numbers[filled]]
        out.append(copy[keep])
    return out
