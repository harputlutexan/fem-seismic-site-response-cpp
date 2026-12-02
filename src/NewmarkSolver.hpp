#ifndef NEWMARK_SOLVER_HPP
#define NEWMARK_SOLVER_HPP

#include "GroundMotionCorrectionResult.hpp"
#include "RayleighDamping.hpp"

#include <cstddef>
#include <iosfwd>
#include <vector>

// Initial state is a soil column at rest. A0 is obtained from M*a0 = f(0),
// not silently assumed zero when the initial seismic force is nonzero.
// All matrices remain symmetric tridiagonal; no dense matrix is allocated.
struct NewmarkResult {
    std::size_t timeSteps = 0;
    double duration_s = 0.0;
    double peakSurfaceAbsAcceleration_m_s2 = 0.0;
    double peakBaseAbsAcceleration_m_s2 = 0.0;
    double peakAbsDisplacement_m = 0.0;
    double maxEquilibriumResidual_N = 0.0;
    double maxRelativeEquilibriumResidual = 0.0;
    // Surface acceleration only (one FEM output history) is retained for
    // response-spectrum post-processing; per-SDOF histories are never stored.
    std::vector<double> surfaceAcceleration_m_s2;
    // Final state is provided for regression tests and subsequent processing.
    std::vector<double> finalDisplacement_m;
    std::vector<double> finalVelocity_m_s;
    std::vector<double> finalAcceleration_m_s2;
};

// β=1/4, γ=1/2 Newmark average-acceleration time integration.
// Uses damping.totalDamping (C_material + C_base), NEVER C_base alone.
// Excitation: f_base(t) = A*rho_rock*Vs_rock*v_assumed_outcrop(t).
// Writes one diagnostic surface/base history row per FEM time point.
// A response spectrum is not calculated here.
NewmarkResult solveNewmarkSH(
    const AssembledSHSystem& system,
    const RayleighDampingResult& damping,
    const TimeIntegrationSettings& time,
    const FemVelocityHistory& inputVelocity,
    std::ostream& historyCsv);

#endif // NEWMARK_SOLVER_HPP