"""Native abTEM: one multislice run, then images at many focus values from the same exit wave.

    emw --script examples/scripts/focal_series_native.py specimen.cif

The window needs one run per focus value. Here the wave is calculated once.
"""
import abtem
import numpy as np

run = workbench.native(request)  # oriented atoms, potential and wave
exit_wave = run.wave.multislice(run.potential).compute()

# abTEM measures focus from the exit face; the workbench measures it from the specimen's middle.
to_middle = run.preparation["specimen_centre_to_exit_face_angstrom"]
for defocus in np.linspace(-100, 100, 5):            # Å, positive is underfocus
    ctf = abtem.CTF(energy=exit_wave.energy, defocus=defocus + to_middle, Cs=request.microscope.cs_angstrom)
    image = exit_wave.apply_ctf(ctf).intensity().compute()
    print(f"defocus {defocus:+7.1f} Å   contrast {image.array.std() / image.array.mean():.4f}")
    workbench.show(f"{defocus:+.0f} Å", image, quantity="incident intensity = 1")
