#include "SH2NodeElement.hpp"

#include <cmath>
#include <stdexcept>

SHMatrix2x2 SHElementMatrices::massMatrix() const {
    const double m = massCoefficient_kg;
    return {{{2.0 * m, m}, {m, 2.0 * m}}};
}

SHMatrix2x2 SHElementMatrices::stiffnessMatrix() const {
    const double k = stiffnessCoefficient_N_per_m;
    return {{{k, -k}, {-k, k}}};
}

std::vector<SHElementMatrices> buildSHElementMatrices(
    const Mesh& mesh, const std::vector<SoilLayer>& layers,
    double crossSectionArea_m2) {
    if (!std::isfinite(crossSectionArea_m2) || crossSectionArea_m2 <= 0.0) {
        throw std::runtime_error("SH element: cross-sectional area must be positive and finite");
    }
    validateMesh(mesh, layers);

    std::vector<SHElementMatrices> result;
    result.reserve(mesh.elements.size());
    for (const Element& element : mesh.elements) {
        const SoilLayer& soil = layers[element.layerIndex];
        const double length = mesh.nodes[element.node2].z - mesh.nodes[element.node1].z;
        if (!std::isfinite(soil.density) || soil.density <= 0.0 ||
            !std::isfinite(length) || length <= 0.0) {
            throw std::runtime_error("SH element: invalid material density or element length");
        }
        const double shearModulus = soil.shearModulus();
        const double m = soil.density * crossSectionArea_m2 * length / 6.0;
        const double k = shearModulus * crossSectionArea_m2 / length;
        // Matrix entries involve 2*m; check their finite representability too.
        if (!std::isfinite(shearModulus) || !std::isfinite(m) ||
            !std::isfinite(2.0 * m) || !std::isfinite(k) ||
            m <= 0.0 || k <= 0.0) {
            throw std::runtime_error("SH element: nonfinite or invalid matrix coefficient");
        }
        result.push_back({m, k});
    }
    return result;
}