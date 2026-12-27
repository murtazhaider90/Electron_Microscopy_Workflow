"""Unit contract between the workbench CTF parameters and abTEM."""

import numpy as np
import pytest

from abtem_ase_workbench import backend
from abtem_ase_workbench.presets import INSTRUMENT_PRESETS


def _asymmetric_particle():
    from ase import Atoms

    atoms = Atoms("AuCuSi", positions=[[0, 0, 0], [2.7, 0.6, 1.1], [-1.4, 2.9, 0.4]], cell=[16, 16, 8], pbc=False)
    atoms.center()
    return atoms


@pytest.mark.slow
def test_angular_spread_radians_reach_abtem_as_milliradians(monkeypatch):
    """1.2e-3 rad must be applied as 1.2 mrad, not as 0.0012 mrad."""
    import abtem

    seen = {}
    real = abtem.CTF

    def spy(*args, **kwargs):
        seen.update(kwargs)
        return real(*args, **kwargs)

    spy.__init__ = real.__init__
    monkeypatch.setattr(abtem, "CTF", spy)
    _, meta = backend.simulate_tem_from_atoms(
        _asymmetric_particle(), angular_spread=1.2e-3, wave_resolution=64, image_size=64
    )
    assert seen["angular_spread"] == pytest.approx(1.2, abs=1e-12)
    ctf = meta["ctf_parameters"]
    assert ctf["angular_spread"] == pytest.approx(1.2e-3)
    assert ctf["angular_spread_units"] == "rad"
    assert ctf["engine_angular_spread_mrad"] == pytest.approx(1.2)


@pytest.mark.slow
def test_tem_matches_direct_abtem_with_partial_spatial_coherence():
    """Independent oracle: the same image built directly with abTEM in mrad."""
    import abtem

    atoms = _asymmetric_particle()
    common = dict(defocus=600.0, Cs=0.0, C5=0.0, astigmatism=0.0, coma=0.0)
    image, _ = backend.simulate_tem_from_atoms(
        atoms,
        voltage=80e3,
        focal_spread=0.0,
        angular_spread=1.2e-3,
        dose=1e14,
        wave_resolution=128,
        image_size=128,
        **common,
    )
    potential = abtem.Potential(
        atoms, gpts=128, periodic=False, parametrization="lobato", projection="infinite", slice_thickness=1
    )
    exit_wave = abtem.PlaneWave(energy=80e3).multislice(potential)

    def direct(spread_mrad):
        ctf = abtem.CTF(energy=80e3, angular_spread=spread_mrad, focal_spread=0.0, **common)
        return backend.safe_normalize(exit_wave.apply_ctf(ctf).intensity().compute().array)

    np.testing.assert_allclose(image, direct(1.2), atol=2e-3)
    # The former behaviour (radians passed through) is measurably different.
    assert np.abs(image - direct(1.2e-3)).max() > 0.05


def test_presets_are_physical_illumination_angles():
    """Preset values are radians: 0.2-1.2 mrad, i.e. ordinary TEM illumination."""
    for values in INSTRUMENT_PRESETS.values():
        mrad = backend.angular_spread_to_engine(values["angular_spread"])
        assert 0.05 < mrad < 5.0
