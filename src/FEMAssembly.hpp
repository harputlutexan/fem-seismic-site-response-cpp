#ifndef FEM_ASSEMBLY_HPP
#define FEM_ASSEMBLY_HPP

#include "SH2NodeElement.hpp"

#include <cstddef>
#include <vector>

// A symmetric tridiagonal matrix in O(number of nodes) storage.
// diagonal[i] = A(i,i), upper[i] = A(i,i+1) = A(i+1,i).
struct SymmetricTridiagonalMatrix {
    std::vector<double> diagonal;
    std::vector<double> upper;
};

// Dynamic FEM operators for a 1D SH soil column. Material damping and the
// Newmark solve are deliberately excluded at this stage.
struct AssembledSHSystem {
    SymmetricTridiagonalMatrix mass;           // M [kg]
    SymmetricTridiagonalMatrix stiffness;      // K [N/m]
    SymmetricTridiagonalMatrix baseDamping;    // C_base [N*s/m]
    std::size_t surfaceNodeId;                 // traction-free, node 0
    std::size_t baseNodeId;                    // impedance boundary, last node
    double bedrockImpedance_Pa_s_per_m;        // rho_rock * Vs_rock
    double baseDashpot_N_s_per_m;              // A * bedrock impedance

    // Scalar base-node equivalent excitation for an ASSUMED outcrop velocity.
    // It must be inserted only at baseNodeId in the future load vector.
    double equivalentOutcropBaseForce_N(double outcropVelocity_m_s) const;
};

// Assembles all element M_e/K_e contributions at their shared nodes and adds
// the half-space dashpot only to C_base(baseNodeId, baseNodeId). Verifies the
// exact surface/base boundary types required by this 1D SH model.
// No n-by-n dense matrices, material damping, or Newmark time stepping.
AssembledSHSystem assembleSHSystem(
    const Mesh& mesh,
    const std::vector<SoilLayer>& layers,
    const std::vector<SHElementMatrices>& localMatrices,
    const BedrockHalfSpace& bedrock,
    const std::vector<BoundaryCondition>& boundaries,
    double crossSectionArea_m2);

#endif  // FEM_ASSEMBLY_HPP