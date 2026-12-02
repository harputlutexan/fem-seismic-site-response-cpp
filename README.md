# FEM Seismic Site Response (C++17)

Numerical research / educational implementation of a **1D linear-elastic SH-wave site-response FEM**. Current development revision: **0.56**.

## Numerical features

- Arbitrary layer count, two-node SH mesh, tridiagonal consistent mass and stiffness assembly.
- Elastic half-space impedance (compliant base) and layerwise Rayleigh material damping.
- Newmark average-acceleration time integration and a tridiagonal LDLT solver.
- Ground-motion processing with standard and short-window STA/LTA, separate acceleration / integrated-velocity quality checks, and an SHA-256 integrity check for an explicitly configured processed waveform.
- Surface acceleration, PGA amplification, oscillator response spectra, and SVG chart.

## Build

Requires a C++17 compiler:

```sh
g++ -std=c++17 -O2 -Wall -Wextra -pedantic src/*.cpp -o fem_site
```

## Run

```sh
./fem_site input/input.csv input/HEC000_RSN1787_FEM.csv input/ground_motion_processing.csv
```

The PEER Hector Mine waveform is **not included** in this public repository. Obtain the authorized RSN 1787 HEC000 record, convert the acceleration history to a two-column SI CSV (`time_s,acceleration_m_s2`), and compare its full-file SHA-256 with the *locally approved reference* in `input/ground_motion_processing.csv`. Reformatting a CSV changes its byte-level SHA-256 even if numbers are identical. Do not change the reference hash merely to bypass a quality failure.

The default sample input uses an explicitly labeled **assumed outcrop** interpretation; this does not establish the physical site class of the recording.

## Outputs

Successful acceptance produces files under `output/`, including the ground-motion quality report, FEM response, PGA amplification, `response_spectrum.csv`, and browser-viewable `response_spectrum.svg`. Generated outputs and binaries are Git-ignored.

## Scientific limitations

This implementation is for learning and research; it is **not a certified site-response or structural SSI solution**. Several soil material parameters are engineering assumptions. SHA-256 establishes agreement with a *declared local reference*, not independent proof of a data provider's preprocessing. Mesh and time-step convergence and independent comparisons against SHAKE2000 / PLAXIS remain pending.

Third-party earthquake waveforms and proprietary MATRiSeb / Worley reports are intentionally excluded from this **public** repository.
