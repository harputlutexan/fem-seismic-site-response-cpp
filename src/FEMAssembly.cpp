#include "FEMAssembly.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
SymmetricTridiagonalMatrix zeroTridiagonal(std::size_t n) {
    return {std::vector<double>(n, 0.0), std::vector<double>(n - 1, 0.0)};
}

void checkBoundaries(const std::vector<BoundaryCondition>& boundaries,
                     double impedance_Pa_s_per_m) {
    if (boundaries.size() != 2) {
        throw std::runtime_error("SH assembly: expected surface and base boundaries");
    }
    bool foundSurface = false;
    bool foundBase = false;
    for (const BoundaryCondition& boundary : boundaries) {
        if (boundary.target == "surface" && !foundSurface) {
            foundSurface = true;
            if (boundary.type != BoundaryType::Neumann || !boundary.traction ||
                *boundary.traction != 0.0 || boundary.displacement || boundary.impedance) {
                throw std::runtime_error("SH assembly: surface must have zero Neumann traction");
            }
        } else if (boundary.target == "base" && !foundBase) {
            foundBase = true;
            // ProjectConfigReader has already derived the impedance from bedrock.
            if (boundary.type != BoundaryType::Impedance || !boundary.impedance ||
                boundary.displacement || boundary.traction ||
                !std::isfinite(*boundary.impedance) ||
                std::abs(*boundary.impedance - impedance_Pa_s_per_m) >
                    1e-12 * std::max(1.0, impedance_Pa_s_per_m)) {
                throw std::runtime_error("SH assembly: base impedance does not match bedrock");
            }
        } else {
            throw std::runtime_error("SH assembly: unknown or duplicate boundary target");
        }
    }
    if (!foundSurface || !foundBase) {
        throw std::runtime_error("SH assembly: missing surface or base boundary");
    }
}

void verifyFinite(const SymmetricTridiagonalMatrix& matrix) {
    for (double x : matrix.diagonal) {
        if (!std::isfinite(x)) throw std::runtime_error("SH assembly: nonfinite diagonal");
    }
    for (double x : matrix.upper) {
        if (!std::isfinite(x)) throw std::runtime_error("SH assembly: nonfinite off-diagonal");
    }
}
} // namespace

double AssembledSHSystem::equivalentOutcropBaseForce_N(double outcropVelocity_m_s) const {
    if (!std::isfinite(outcropVelocity_m_s) ||
        !std::isfinite(baseDashpot_N_s_per_m) || baseDashpot_N_s_per_m <= 0.0) {
        throw std::runtime_error("SH assembly: invalid outcrop velocity or base dashpot");
    }
    const double force = baseDashpot_N_s_per_m * outcropVelocity_m_s;
    if (!std::isfinite(force)) {
        throw std::runtime_error("SH assembly: nonfinite outcrop excitation force");
    }
    return force;
}

AssembledSHSystem assembleSHSystem(
    const Mesh& mesh,
    const std::vector<SoilLayer>& layers,
    const std::vector<SHElementMatrices>& localMatrices,
    const BedrockHalfSpace& bedrock,
    const std::vector<BoundaryCondition>& boundaries,
    double crossSectionArea_m2) {
    validateMesh(mesh, layers);
    if (localMatrices.size() != mesh.elements.size()) {
        throw std::runtime_error("SH assembly: local-matrix and mesh element counts differ");
    }
    if (!std::isfinite(crossSectionArea_m2) || crossSectionArea_m2 <= 0.0 ||
        !std::isfinite(bedrock.density) || bedrock.density <= 0.0 ||
        !std::isfinite(bedrock.vs) || bedrock.vs <= 0.0) {
        throw std::runtime_error("SH assembly: invalid cross-section or bedrock properties");
    }
    const double impedance = bedrock.shearImpedance();
    const double baseDashpot = crossSectionArea_m2 * impedance;
    if (!std::isfinite(impedance) || impedance <= 0.0 ||
        !std::isfinite(baseDashpot) || baseDashpot <= 0.0) {
        throw std::runtime_error("SH assembly: invalid bedrock impedance or base dashpot");
    }
    checkBoundaries(boundaries, impedance);

    const std::size_t n = mesh.nodes.size();
    AssembledSHSystem result{
        zeroTridiagonal(n), zeroTridiagonal(n), zeroTridiagonal(n),
        mesh.nodes.front().id, mesh.nodes.back().id, impedance, baseDashpot};

    for (std::size_t i = 0; i < mesh.elements.size(); ++i) {
        const Element& element = mesh.elements[i];
        const double m = localMatrices[i].massCoefficient_kg;
        const double k = localMatrices[i].stiffnessCoefficient_N_per_m;
        if (!std::isfinite(m) || m <= 0.0 || !std::isfinite(2.0 * m) ||
            !std::isfinite(k) || k <= 0.0) {
            throw std::runtime_error("SH assembly: invalid element-matrix coefficient");
        }
        // validateMesh guarantees node2 == node1 + 1, so off-diagonal
        // contributions map directly to the shared node pair.
        result.mass.diagonal[element.node1] += 2.0 * m;
        result.mass.diagonal[element.node2] += 2.0 * m;
        result.mass.upper[element.node1] += m;
        result.stiffness.diagonal[element.node1] += k;
        result.stiffness.diagonal[element.node2] += k;
        result.stiffness.upper[element.node1] -= k;
    }
    // The traction-free surface contributes no applied force or constraint.
    // The elastic half-space contributes ONLY the radiation dashpot here.
    result.baseDamping.diagonal[result.baseNodeId] = baseDashpot;
    verifyFinite(result.mass);
    verifyFinite(result.stiffness);
    verifyFinite(result.baseDamping);
    return result;
}