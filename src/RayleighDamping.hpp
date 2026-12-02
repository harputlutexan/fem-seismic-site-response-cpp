#ifndef RAYLEIGH_DAMPING_HPP
#define RAYLEIGH_DAMPING_HPP

#include "FEMAssembly.hpp"

// Rayleigh coefficients are calibrated independently for each soil layer.
// Units: alpha [1/s], beta [s]. Rock radiation damping is NOT Rayleigh damping.
struct LayerRayleighCoefficients {
    double alpha_per_s;
    double beta_s;
};

// Quarter-wave estimate is a preliminary profile descriptor, not a modal result.
struct RayleighFrequencySelection {
    double quarterWaveFrequency_Hz;
    double frequency1_Hz;
    double frequency2_Hz;
    bool automaticFromProfile;
    bool upperLimitedByMesh;
};

struct RayleighDampingResult {
    RayleighFrequencySelection frequencies;
    SymmetricTridiagonalMatrix materialDamping;  // C_material [N*s/m]
    SymmetricTridiagonalMatrix totalDamping;     // C_material + C_base
    std::vector<LayerRayleighCoefficients> perLayer;
};

// Assemble C_e = alpha_layer*M_e + beta_layer*K_e in the same shared-node
// connectivity as M/K. Both resulting matrices remain symmetric tridiagonal.
// In auto mode f0 = 1 / (4*sum(h_i/Vs_i)), f1=f0, f2=min(5*f0,fmax).
// In manual mode use the two explicit CSV values. Neither is site calibration.
RayleighDampingResult assembleLayerwiseRayleighDamping(
    const Mesh& mesh,
    const std::vector<SoilLayer>& layers,
    const std::vector<SHElementMatrices>& localMatrices,
    const AssembledSHSystem& global,
    const RayleighDampingSettings& settings,
    double meshMaxFrequency_Hz);

#endif  // RAYLEIGH_DAMPING_HPP