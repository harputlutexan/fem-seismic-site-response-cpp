# FEM Seismic Site Response (C++17)

**Rev. 0.56**: educational and research-oriented 1D linear-elastic SH-wave site-response finite-element program. This is a starting point for further soil–structure interaction (SSI) development, not a validated 2D/3D SSI solver.

## Implemented

- Configurable layered soil profile and SH two-node elements.
- Mesh construction and consistent mass/stiffness matrices using symmetric tridiagonal storage.
- Elastic half-space impedance (compliant base), layerwise Rayleigh damping.
- Newmark average-acceleration integration with LDLT tridiagonal solve.
- Adaptive ground-motion preprocessing, standard and short-window STA/LTA; strict record-specific SHA-256 integrity gate for declared processed inputs.
- Independent acceleration and integrated-velocity quality checks before FEM acceptance.
- PGA amplification and oscillator response spectra for configurable period and damping grids, including SVG graph output.

## Compile

Requires a C++17 compiler. From the repository root:

```sh
g++ -std=c++17 -O2 -Wall -Wextra -pedantic src/*.cpp -o fem_site
```

## Run

```sh
./fem_site input/input.csv input/HEC000_RSN1787_FEM.csv input/ground_motion_processing.csv
```

The **HEC000_RSN1787_FEM.csv waveform is intentionally not bundled** in this public repository. You must obtain an authorized source recording and convert it to the expected exact two-column format:

```csv
time_s,acceleration_m_s2
0,0
0.01,0
```

The example above is *only a format illustration*, not measured earthquake data.

The `ground_motion_processing.csv` file contains an approved local reference SHA-256 of a particular CSV serialization and provenance declarations for PEER NGA-West2 RSN1787 HEC000. **Changing numeric formatting, encoding, or line endings changes the SHA-256.** Do not adjust the reference to make an arbitrary waveform pass the verification. For other earthquakes, review the origin, units, processing history, and QC parameters separately.

## Model and evidence limits

- Linear-elastic **1D SH-wave propagation only**. Not a complete 2D/3D soil–structure interaction model.
- Some density, shear-wave velocity, damping, and outcrop-motion choices are engineering assumptions, not measured properties.
- SHA-256 establishes file equality to a locally approved reference. It **does not independently authenticate a PEER processing chain** or prove a physical rock-outcrop input.
- The numerical result must still be checked with mesh/time-step convergence and independent benchmarks.
- **Not suitable for safety-critical engineering design without independent verification.**

## Repository policy

Third-party waveform data, proprietary MATRiSeb/Worley source reports, generated FEM outputs, and internal Word research documents are excluded from this public source repository.
