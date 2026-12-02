#include "MeshBuilder.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace {
constexpr std::size_t maxElementsPerLayer = 100000; // Resource guard, not a mesh target.
constexpr std::size_t maxTotalElements = 100000;    // Overall resource guard.

std::size_t countElements(const SoilLayer& layer, const MeshSettings& settings) {
    if (!std::isfinite(layer.thickness) || layer.thickness <= 0.0 ||
        !std::isfinite(layer.vs) || layer.vs <= 0.0) {
        throw std::runtime_error("Invalid thickness or shear velocity in soil layer");
    }
    // The same wavelength criterion used by the previous mesh-size summary.
    const double maxLength = layer.vs / settings.maxFrequency /
                             static_cast<double>(settings.elementsPerWavelength);
    const double count = std::ceil(layer.thickness / maxLength) *
                         static_cast<double>(settings.refinementFactor);
    if (!std::isfinite(count) || count < 1.0 ||
        count > static_cast<double>(maxElementsPerLayer)) {
        throw std::runtime_error("Invalid layer mesh element count");
    }
    return static_cast<std::size_t>(count);
}

// Floating-point coordinates are compared with a depth-relative tolerance.
bool sameDepth(double a, double b) {
    return std::isfinite(a) && std::isfinite(b) &&
        std::abs(a - b) <= 1e-10 * std::max({1.0, std::abs(a), std::abs(b)});
}
}  // namespace

void validateMesh(const Mesh& mesh, const std::vector<SoilLayer>& layers) {
    const std::size_t n = mesh.nodes.size();
    const std::size_t e = mesh.elements.size();
    if (layers.empty() || n < 2 || e != n - 1 || e > maxTotalElements ||
        mesh.layerElementCounts.size() != layers.size() ||
        mesh.interfaceNodeIds.size() != layers.size() + 1) {
        throw std::runtime_error("Mesh validation: inconsistent array sizes");
    }
    if (mesh.nodes.front().id != 0 || !sameDepth(mesh.nodes.front().z, 0.0) ||
        mesh.interfaceNodeIds.front() != 0 ||
        mesh.interfaceNodeIds.back() != mesh.nodes.back().id) {
        throw std::runtime_error("Mesh validation: invalid surface/base node");
    }
    for (std::size_t j = 0; j < n; ++j) {
        if (mesh.nodes[j].id != j || !std::isfinite(mesh.nodes[j].z) ||
            (j != 0 && !(mesh.nodes[j].z > mesh.nodes[j - 1].z))) {
            throw std::runtime_error("Mesh validation: invalid node ID or depth ordering");
        }
    }
    for (std::size_t j = 0; j < e; ++j) {
        const Element& element = mesh.elements[j];
        if (element.id != j || element.node1 != j || element.node2 != j + 1 ||
            element.layerIndex >= layers.size()) {
            throw std::runtime_error("Mesh validation: invalid element connectivity or layer index");
        }
    }

    std::size_t counted = 0;
    double expectedDepth = 0.0;
    for (std::size_t i = 0; i < layers.size(); ++i) {
        if (!std::isfinite(layers[i].thickness) || layers[i].thickness <= 0.0 ||
            !std::isfinite(layers[i].vs) || layers[i].vs <= 0.0) {
            throw std::runtime_error("Mesh validation: invalid soil-layer geometry");
        }
        const std::size_t first = mesh.interfaceNodeIds[i];
        const std::size_t last = mesh.interfaceNodeIds[i + 1];
        const std::size_t count = mesh.layerElementCounts[i];
        if (count == 0 || count > e - counted || first != counted ||
            last != counted + count || last >= n ||
            !sameDepth(mesh.nodes[first].z, expectedDepth)) {
            throw std::runtime_error("Mesh validation: inconsistent layer interface or element count");
        }
        expectedDepth += layers[i].thickness;
        if (!std::isfinite(expectedDepth) ||
            !sameDepth(mesh.nodes[last].z, expectedDepth)) {
            throw std::runtime_error("Mesh validation: layer boundary or total depth mismatch");
        }
        for (std::size_t j = first; j < last; ++j) {
            if (mesh.elements[j].layerIndex != i) {
                throw std::runtime_error("Mesh validation: element assigned to incorrect soil layer");
            }
        }
        counted = last;
    }
    if (counted != e || !sameDepth(mesh.nodes.back().z, expectedDepth)) {
        throw std::runtime_error("Mesh validation: incorrect total soil-column depth");
    }
}

Mesh buildMesh(const std::vector<SoilLayer>& layers, const MeshSettings& settings) {
    if (layers.empty() || !std::isfinite(settings.maxFrequency) ||
        settings.maxFrequency <= 0.0 || settings.elementsPerWavelength <= 0 ||
        settings.refinementFactor <= 0) {
        throw std::runtime_error("Invalid mesh inputs");
    }

    Mesh mesh;
    mesh.layerElementCounts.reserve(layers.size());
    mesh.interfaceNodeIds.reserve(layers.size() + 1);

    std::size_t totalElements = 0;
    for (const SoilLayer& layer : layers) {
        const std::size_t count = countElements(layer, settings);
        if (count > maxTotalElements - totalElements) {
            throw std::runtime_error("Mesh exceeds element resource limit");
        }
        totalElements += count;
        mesh.layerElementCounts.push_back(count);
    }

    mesh.nodes.reserve(totalElements + 1);
    mesh.elements.reserve(totalElements);
    mesh.nodes.push_back({0, 0.0});
    mesh.interfaceNodeIds.push_back(0);

    double topDepth = 0.0;
    for (std::size_t i = 0; i < layers.size(); ++i) {
        const double bottomDepth = topDepth + layers[i].thickness;
        if (!std::isfinite(bottomDepth) || bottomDepth <= topDepth) {
            throw std::runtime_error("Invalid cumulative layer depth");
        }
        const std::size_t count = mesh.layerElementCounts[i];
        for (std::size_t local = 1; local <= count; ++local) {
            // End each layer at its exact cumulative boundary; share that node
            // with the next layer rather than duplicating an interface node.
            const double z = local == count
                ? bottomDepth
                : topDepth + layers[i].thickness *
                  (static_cast<double>(local) / static_cast<double>(count));
            if (!std::isfinite(z) || z <= mesh.nodes.back().z) {
                throw std::runtime_error("Mesh node depths must be strictly increasing");
            }
            const std::size_t nodeId = mesh.nodes.size();
            mesh.nodes.push_back({nodeId, z});
            mesh.elements.push_back({mesh.elements.size(), nodeId - 1, nodeId, i});
        }
        mesh.interfaceNodeIds.push_back(mesh.nodes.size() - 1);
        topDepth = bottomDepth;
    }
    validateMesh(mesh, layers);
    return mesh;
}