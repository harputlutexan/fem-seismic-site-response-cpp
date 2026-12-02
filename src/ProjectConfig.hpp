#ifndef PROJECT_CONFIG_HPP
#define PROJECT_CONFIG_HPP

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

// Store material inputs for one soil layer in SI units.
struct SoilLayer {
    int id;               // Layer number (top to bottom)
    std::string name;     // Soil type
    double thickness;     // m
    double density;       // kg/m^3
    double vs;            // m/s
    double dampingRatio;  // decimal, not percent

    // Calculate G = rho * Vs^2 without modifying the layer.
    double shearModulus() const {
        return density * vs * vs;  // Pa
    }
};

// The elastic half-space below the soil column is not discretized as FEM elements.
// Its properties are used only to define the compliant-base wave impedance.
struct BedrockHalfSpace {
    double density;  // kg/m^3
    double vs;       // m/s

    double shearModulus() const { return density * vs * vs; } // Pa, diagnostic only
    double shearImpedance() const { return density * vs; }    // Pa*s/m
};

// Keep numerical mesh controls separate from material properties.
struct MeshSettings {
    double maxFrequency;           // Hz
    int elementsPerWavelength;     // Minimum elements per wavelength
    int refinementFactor;          // Integer multiplier of baseline mesh
};

// Average-acceleration Newmark parameters are fixed for this model.
// Keep them in one place for the future dynamic solver.
namespace NewmarkAverageAcceleration {
inline constexpr double beta = 0.25;
inline constexpr double gamma = 0.50;
}

// The numerical time step and total analysis duration remain configurable.
struct TimeIntegrationSettings {
    double timeStep;  // s, Newmark integration time step
    double duration;  // s, total simulation duration (resolved from recording if auto)
    bool durationFromGroundMotion = false; // true for input.csv duration=auto
};

// Use either two explicit Rayleigh anchors or derive them from the soil profile.
// The soil damping ratios themselves remain independent material inputs.
struct RayleighDampingSettings {
    double frequency1_Hz = 0.0;  // Manual mode, Hz
    double frequency2_Hz = 0.0;  // Manual mode, Hz
    bool automaticFromProfile = false; // Both CSV frequencies set to "auto"
};

// Separate response-spectrum post-processing controls; FEM beta/gamma and dt are reused.
struct ResponseSpectrumSettings {
    double periodMin_s = 0.0;
    double periodMax_s = 0.0;
    std::size_t periodCount = 0;
    std::string periodSpacing; // "log" or "linear"
    std::vector<double> dampingRatios;
};

// Identify boundary behavior without string comparisons in the FEM solver.
enum class BoundaryType {
    Dirichlet,  // Prescribed displacement
    Neumann,    // Prescribed traction
    Impedance   // Velocity-dependent absorbing boundary
};

// Store one boundary specification independently of the mesh and material data.
// Named targets will be resolved to mesh nodes in a later implementation step.
struct BoundaryCondition {
    std::string target;
    BoundaryType type;
    std::optional<double> displacement;  // m, prescribed constant value
    std::optional<double> traction;       // Pa, prescribed constant value
    std::optional<double> impedance;      // Pa*s/m, pending base properties
};

// Keep physical inputs, numerical controls, and boundaries in separate objects.
struct InputData {
    std::vector<SoilLayer> layers;
    BedrockHalfSpace bedrock;  // Elastic half-space; no mesh elements
    MeshSettings mesh;
    TimeIntegrationSettings time;
    RayleighDampingSettings rayleigh;
    ResponseSpectrumSettings spectrum;
    std::vector<BoundaryCondition> boundaries;
};

// Read and validate the five-column project configuration CSV.
InputData readInput(const std::string& path);

#endif  // PROJECT_CONFIG_HPP