"""ASE and abTEM: thermal diffuse scattering from molecular dynamics instead of independent vibrations.

The window's own vibration setting moves every atom independently. Real neighbours move together.
This takes snapshots of a molecular dynamics run and averages their diffraction patterns.
"""
import abtem
from ase import units
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
import numpy as np

SNAPSHOTS, STEPS_BETWEEN, TEMPERATURE = 4, 20, 300   # raise the first two for real work
grid = request.numerics.grid_points

crystal = bulk("Cu", cubic=True) * (3, 3, 3)
crystal.calc = EMT()
rng = np.random.default_rng(1)
MaxwellBoltzmannDistribution(crystal, temperature_K=TEMPERATURE, rng=rng)
dynamics = Langevin(crystal, 5 * units.fs, temperature_K=TEMPERATURE, friction=0.02 / units.fs, rng=rng)
dynamics.run(100)                                    # settle first
total, reference = None, crystal.get_positions()
for number in range(SNAPSHOTS):
    dynamics.run(STEPS_BETWEEN)
    frame = crystal.copy()
    frame.wrap()
    potential = abtem.Potential(frame, gpts=(grid, grid), slice_thickness=1.0)
    wave = abtem.PlaneWave(energy=request.microscope.voltage_kv * 1e3).multislice(potential)
    pattern = wave.diffraction_patterns(max_angle="cutoff").compute()
    total = pattern.array / SNAPSHOTS + (0 if total is None else total)
    print(f"snapshot {number + 1}: {crystal.get_temperature():.0f} K")

pattern.array[:] = total
workbench.show("Average pattern", pattern, quantity="fraction of the beam per pixel")
