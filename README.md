# FEM Seismic Site Response (C++17)

Numerical research / educational implementation of a **1D linear-elastic SH-wave site-response FEM**. Development revision: **0.56**.

## Features

- Layered soil mesh, 2-node SH elements, tridiagonal consistent mass and stiffness assembly.
- Elastic half-space impedance (compliant base) and layerwise Rayleigh damping.
- Implicit Newmark time integration with tridiagonal LDLT solver.
- Ground-motion processing with standard and short STA/LTA, independent acceleration/velocity QC, and SHA-256 file-integrity check for a separately approved processed input.
- Surface PGA amplification, oscillator response spectra across configurable periods and damping ratios, and browser-viewable SVG plots.

## Compile

From the repository root, with a C++17 compiler:

```bash
g++ -std=c++17 -O2 -Wall -Wextra -pedantic src/*.cpp -o fem_site
```

## Run

```bash
./fem_site input/input.csv input/HEC000_RSN1787_FEM.csv input/ground_motion_processing.csv
```

**The earthquake waveform is not committed to this public repository.** Acquire an authorized copy of PEER NGA-West2 RSN 1787 HEC000 and convert it into a two-column SI CSV with header `time_s,acceleration_m_s2`. The example processing configuration contains a SHA-256 reference for one exact CSV serialization. Even equivalent numeric samples saved differently will produce a different hash. Review source metadata before updating the approved reference. Do not bypass the quality gate to force a record to `ACCEPTED`.

Outputs are written to `output/` after the record quality gate, including quality reporting, FEM histories, PGA amplification, `response_spectrum.csv`, and `response_spectrum.svg`.

## Scope and limitations

This is an **educational, not independently validated** model. Some soil densities, damping ratios, shear-wave velocities, and the `assumed_outcrop` motion interpretation are engineering assumptions, not verified site measurements. A SHA-256 match proves byte equality to a local reference, **not independent authentication of PEER processing or a true rock-outcrop record**. Mesh/time-step convergence, response-spectrum benchmark comparisons, and additional recording validation are pending.

Original MATRiSeb/Worley reports and non-redistributable technical materials are intentionally excluded from this public repository.
