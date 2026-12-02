#ifndef MESH_BUILDER_HPP
#define MESH_BUILDER_HPP

#include "ProjectConfig.hpp"

#include <cstddef>
#include <vector>

// Positive depth z points downward from the traction-free surface.
// Each node has one future horizontal SH displacement degree of freedom.
struct Node {
    std::size_t id;
    double z;  // m
};

// Connectivity only: material properties stay in InputData::layers.
struct Element {
    std::size_t id;
    std::size_t node1;
    std::size_t node2;
    std::size_t layerIndex;  // zero-based index into InputData::layers
};

struct Mesh {
    std::vector<Node> nodes;
    std::vector<Element> elements;
    std::vector<std::size_t> layerElementCounts;
    // One shared node at every layer interface, including surface and base.
    std::vector<std::size_t> interfaceNodeIds;  // layers.size() + 1 entries
};

// Independently verify connectivity, layer interfaces, and soil-column depth.
// Throws std::runtime_error on any structural inconsistency.
void validateMesh(const Mesh& mesh, const std::vector<SoilLayer>& layers);

// Recalculate sizing and physically build the mesh for arbitrary layers and
// mesh controls. The elastic bedrock half-space is NOT meshed.
// The completed mesh is validated before being returned.
Mesh buildMesh(const std::vector<SoilLayer>& layers, const MeshSettings& settings);

#endif  // MESH_BUILDER_HPP