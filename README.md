# Advanced Adaptive Optical Systems for Direct Exoplanet Imaging

### High-Contrast Imaging | Adaptive Optics | Wavefront Control | Computational Astrophysics

## Overview

Direct imaging of exoplanets is an observational challenge because the brightness of a host star can overwhelm the much weaker light reflected or emitted by an orbiting planet.

This project presents a numerical simulation of an adaptive optics system designed to improve high-contrast exoplanet imaging through wavefront correction and **Electric Field Conjugation (EFC)**.

The simulation models optical aberrations across a telescope pupil, propagates the resulting complex wavefront into the focal plane, and applies deformable mirror corrections to suppress stellar speckles within a designated dark-hole region while preserving the signal of a simulated exoplanet.

## Scientific Objectives

- Investigate the effects of optical wavefront aberrations on high-contrast imaging.
- Model phase and amplitude errors across a telescope pupil.
- Simulate focal-plane electric fields using a matrix Fourier transform.
- Implement Electric Field Conjugation for iterative wavefront correction.
- Examine stellar speckle suppression and dark-hole formation.
- Evaluate contrast reduction through iterative convergence.

## Physical and Numerical Framework

The simulation incorporates the following components:

**1. Telescope pupil model**

A circular aperture is represented on a two-dimensional computational grid to approximate the telescope entrance pupil.

**2. Optical aberrations**

Randomized spatially correlated phase and amplitude errors are introduced to represent imperfections in the optical wavefront.

**3. Coronagraphic model**

An idealized coronagraph removes the perfectly flat on-axis stellar component, providing a simplified framework for studying residual stellar speckles.

**4. Focal-plane propagation**

A matrix Fourier transform (MFT) calculates the complex electric field in the focal plane, expressed in angular coordinates of λ/D (wavelength divided by telescope aperture diameter).

**5. Deformable mirror modelling**

A grid of Gaussian actuator influence functions approximates the response of a deformable mirror to applied surface corrections.

**6. Electric Field Conjugation (EFC)**

An EFC control algorithm uses a numerically constructed Jacobian and regularized least-squares optimization to calculate deformable mirror commands. These corrections are iteratively updated to minimize the residual stellar electric field within the selected dark-hole region.

## Simulation Parameters

| Parameter | Value |
|---|---:|
| Pupil computational grid | 96 × 96 |
| Deformable mirror actuator grid | 24 × 24 |
| Wavelength | 550 nm |
| Phase aberration | 10 nm RMS |
| Amplitude aberration | 0.003 RMS |
| Planet angular separation | 6 λ/D |
| Simulated planet contrast | 10⁻⁸ |
| Dark-hole region | 3–10 λ/D |
| EFC iterations | 12 |
| Regularization | 10⁻⁵ |

## Results

The simulation produces a three-panel visualization comparing the initial and corrected focal-plane intensity distributions and the convergence of the EFC algorithm.

![Adaptive optics simulation results](e9dc48b1-bc30-4822-b23c-d1640a730450.png)

### Key Observations

- **Before correction:** Residual optical aberrations generate stellar speckles across the focal plane, limiting the visibility of a faint companion.
- **After EFC:** Iterative deformable mirror correction suppresses stellar speckles within the designated dark-hole region.
- **Planet preservation:** A simulated exoplanet at +6 λ/D with a contrast of 10⁻⁸ is included to examine companion visibility during stellar suppression.
- **Convergence:** The mean contrast in the controlled region decreases over successive iterations, reaching approximately 10⁻¹⁰ in this simulation.

## Technologies

- Python
- NumPy
- Matplotlib
- Numerical Fourier Optics
- Adaptive Optics Modelling
- Electric Field Conjugation
- Least-Squares Optimization

## Installation and Execution

Clone the repository:

```bash
git clone https://github.com/srikth/Advanced-Adaptive-Optical-Systems-for-Direct-Exoplanet-Imaging.git

cd Advanced-Adaptive-Optical-Systems-for-Direct-Exoplanet-Imaging
```

Install the dependencies:

```bash
pip install numpy matplotlib
```

Run the simulation:

```bash
python main.py
```

The simulation generates the focal-plane comparison and convergence visualization and saves the resulting figure as:

```text
exoplanet_dark_hole.png
```

## Scope and Limitations

This project is an idealized numerical demonstration of high-contrast imaging and wavefront control.

It uses a simplified coronagraphic model, a single simulated wavelength, synthetic optical aberrations, and an approximate deformable mirror response. It does not represent a complete observatory instrument model or experimental validation.

## Research Context

This work explores computational methods relevant to direct exoplanet detection, particularly the suppression of residual stellar light that limits observations of faint planetary companions.

It connects numerical optics, adaptive wavefront control, Fourier methods, and exoplanet imaging.

---

**Author:** Srikanth Shanmugam  
**Research Interests:** Astronomy, Astrophysics, Computational Physics, and Exoplanet Imaging.
