---
title: 'Electron Microscopy Workbench: simulating what a transmission electron microscope shows at the angle on screen'
tags:
  - Python
  - transmission electron microscopy
  - electron diffraction
  - multislice simulation
  - atomic structure
authors:
  - name: TO BE COMPLETED BY THE AUTHORS
    affiliation: 1
affiliations:
  - name: TO BE COMPLETED BY THE AUTHORS
    index: 1
date: 28 December 2026
bibliography: paper.bib
---

<!-- Draft. Not submitted anywhere. Names, affiliations, ORCID and acknowledgements are the authors' to fill in. -->

# Summary

Electron Microscopy Workbench simulates images and diffraction patterns of an atomic model in a
transmission electron microscope. The user opens or builds a model, turns it on screen, and simulates
exactly that view. It covers conventional images, scanned images with any ring or quadrant detectors,
parallel and convergent-beam diffraction, four-dimensional data sets and exit waves. Results can be compared
with files from common microscopes: aligned, measured and subtracted. The same functions are available from Python.

# Statement of need

Multislice codes such as abTEM [@madsen2021] are scripted, while graphical tools for atomic structures such as
the one in ASE [@larsen2017] do not calculate images. Between them lie errors that are easy to
make and hard to see: another roll about the beam, a crystal strained to fit a periodic box, a
defocus measured from another plane, or units that differ by a thousand. The workbench connects the two
packages for experimentalists who do not write code. One 3 × 3 matrix describes the view on screen and in the
calculation. An orientation that would need a strained crystal is refused, and the
geometry that the engine reports is compared with the one requested before every run.

# Design

The scientific core does not depend on the window, and calculations run in a separate process. Every result keeps
its unscaled numbers with units and all settings. abTEM does the scattering; the workbench adds
an exact search for rectangular supercells by integer arithmetic, atoms placed exactly between grid points
where abTEM interpolates, random filling of shared sites, statistical errors of averages, and
registration of measured images.

# Validation

Numerical results were compared with abTEM called directly, with Bloch-wave calculations of py4DSTEM
[@savitzky2021], and with single-scattering calculations of diffsims. Published intensities, tilt series and detector
signals were used for experiment, and three public data sets were compared completely. The documentation
lists the disagreements as well, among them mean inner potentials about 50 % too high because atoms
are treated as neutral and isolated, and titanium columns in strontium titanate that are brighter than simulated.

# References
