#ifndef SH2_NODE_ELEMENT_HPP
#define SH2_NODE_ELEMENT_HPP

#include "MeshBuilder.hpp"

#include <array>
#include <vector>

using SHMatrix2x2 = std::array<std::array<double, 2>, 2>;

// Two-node linear SH element. Store only the two independent coefficients;
// material data and dense 2x2 matrices need not be duplicated per element.
struct SHElementMatrices {
    double massCoefficient_kg;            // rho*A*L/6
    double stiffnessCoefficient_N_per_m;  // G*A/L, G=rho*Vs^2

    SHMatrix2x2 massMatrix() const;
    SHMatrix2x2 stiffnessMatrix() const;
};

// Returns one local M_e/K_e coefficient pair per mesh element, in element ID
// order. A is an explicit physical modeling input (initial 1D model: 1 m^2).
// Validates the complete mesh once; refuses invalid geometry or material data.
// No global matrix, damping matrix, base loading, or Newmark solver is built.
std::vector<SHElementMatrices> buildSHElementMatrices(
    const Mesh& mesh, const std::vector<SoilLayer>& layers,
    double crossSectionArea_m2);

#endif  // SH2_NODE_ELEMENT_HPP