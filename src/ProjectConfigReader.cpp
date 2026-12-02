#include "ProjectConfig.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

// Reject incomplete numbers, NaN and infinity.
double parseNumber(const std::string& field) {
    std::size_t used = 0;
    double value = 0.0;
    try {
        value = std::stod(field, &used);
    } catch (const std::exception&) {
        throw std::runtime_error("Invalid numeric field: " + field);
    }
    if (used != field.size() || !std::isfinite(value)) {
        throw std::runtime_error("Invalid numeric field: " + field);
    }
    return value;
}

// Convert a numeric field to a positive integer without truncation.
int parsePositiveInt(const std::string& field) {
    const double value = parseNumber(field);
    if (value < 1.0 || value > std::numeric_limits<int>::max() ||
        std::floor(value) != value) {
        throw std::runtime_error("Expected a positive integer: " + field);
    }
    return static_cast<int>(value);
}

// Check units and reject repeated parameter records.
void checkField(bool& seen, const std::string& parameter,
                const std::string& unit, const char* expectedUnit) {
    if (seen) throw std::runtime_error("Duplicate parameter: " + parameter);
    if (unit != expectedUnit) {
        throw std::runtime_error("Invalid unit for " + parameter + ": expected " + expectedUnit);
    }
    seen = true;
}

// The fifth CSV field remains the unit; spectrum damping ratios use semicolons
// inside the fourth field, preserving the five-column project input format.
std::vector<double> parseDampingRatios(const std::string& value) {
    if (value.empty() || value.front() == ';' || value.back() == ';') {
        throw std::runtime_error("Invalid spectrum damping_ratios");
    }
    std::vector<double> ratios;
    std::stringstream ss(value);
    std::string token;
    double previous = -1.0;
    while (std::getline(ss, token, ';')) {
        const double xi = parseNumber(token);
        if (xi < 0.0 || xi >= 1.0 || xi <= previous || ratios.size() == 32) {
            throw std::runtime_error("Spectrum damping_ratios must be ascending unique values in [0,1)");
        }
        ratios.push_back(xi);
        previous = xi;
    }
    if (ratios.empty()) throw std::runtime_error("Empty spectrum damping_ratios");
    return ratios;
}

// Convert CSV boundary type strings to a compact strongly typed value.
BoundaryType parseBoundaryType(const std::string& value) {
    if (value == "dirichlet") return BoundaryType::Dirichlet;
    if (value == "neumann") return BoundaryType::Neumann;
    if (value == "impedance") return BoundaryType::Impedance;
    throw std::runtime_error("Unknown boundary type: " + value);
}

// Accumulate boundary rows even if the type record appears after its parameters.
struct BoundaryDraft {
    std::optional<BoundaryType> type;
    std::optional<double> displacement;
    std::optional<double> traction;
    std::optional<double> impedance;
};

// Collect unordered soil records before creating the ordered layer vector.
struct SoilDraft {
    SoilLayer layer{};
    std::array<bool, 5> seen{};
};

}  // namespace

// Read the five-column configuration once, then build typed input objects.
InputData readInput(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot open: " + path);

    // Layer count is discovered from soil records; IDs may arrive in any order.
    InputData input{};
    std::unordered_map<int, SoilDraft> soilDrafts;
    std::array<bool, 3> meshSeen{};
    std::array<bool, 2> timeSeen{};
    std::array<bool, 2> dampingSeen{};
    std::array<bool, 5> spectrumSeen{};
    std::array<bool, 2> dampingAuto{};
    std::array<bool, 2> bedrockSeen{};

    // Named boundary targets are indexed only while parsing the CSV.
    std::unordered_map<std::string, BoundaryDraft> boundaryDrafts;
    std::vector<std::string> boundaryOrder;

    std::string line;
    std::getline(file, line);
    if (!line.empty() && line.back() == '\r') line.pop_back();
    // Strip an optional UTF-8 BOM written by spreadsheet applications.
    if (line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
    if (line != "category,target,parameter,value,unit") {
        throw std::runtime_error("Unexpected CSV header");
    }

    while (std::getline(file, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;

        // Read exactly five unquoted CSV fields without allocating a field vector.
        std::stringstream ss(line);
        std::string category, target, parameter, value, unit, extra;
        if (!std::getline(ss, category, ',') ||
            !std::getline(ss, target, ',') ||
            !std::getline(ss, parameter, ',') ||
            !std::getline(ss, value, ',') ||
            !std::getline(ss, unit, ',') ||
            std::getline(ss, extra, ',') || line.back() == ',' ||
            category.empty() || target.empty() || parameter.empty() ||
            value.empty() || unit.empty()) {
            throw std::runtime_error("Expected five CSV fields: " + line);
        }

        if (category == "mesh") {
            if (target != "global") {
                throw std::runtime_error("Mesh target must be global");
            }
            if (parameter == "max_frequency") {
                checkField(meshSeen[0], parameter, unit, "Hz");
                input.mesh.maxFrequency = parseNumber(value);
            } else if (parameter == "elements_per_wavelength") {
                checkField(meshSeen[1], parameter, unit, "-");
                input.mesh.elementsPerWavelength = parsePositiveInt(value);
            } else if (parameter == "refinement_factor") {
                checkField(meshSeen[2], parameter, unit, "-");
                input.mesh.refinementFactor = parsePositiveInt(value);
            } else {
                throw std::runtime_error("Unknown mesh parameter: " + parameter);
            }
        } else if (category == "time") {
            if (target != "global") {
                throw std::runtime_error("Time target must be global");
            }
            if (parameter == "time_step") {
                checkField(timeSeen[0], parameter, unit, "s");
                input.time.timeStep = parseNumber(value);
            } else if (parameter == "duration") {
                checkField(timeSeen[1], parameter, unit, "s");
                if (value == "auto") {
                    input.time.durationFromGroundMotion = true;
                } else {
                    input.time.duration = parseNumber(value);
                }
            } else {
                throw std::runtime_error("Unknown time parameter: " + parameter);
            }
        } else if (category == "damping") {
            if (target != "global") {
                throw std::runtime_error("Damping target must be global");
            }
            if (parameter == "rayleigh_frequency_1") {
                checkField(dampingSeen[0], parameter, unit, "Hz");
                dampingAuto[0] = value == "auto";
                if (!dampingAuto[0]) input.rayleigh.frequency1_Hz = parseNumber(value);
            } else if (parameter == "rayleigh_frequency_2") {
                checkField(dampingSeen[1], parameter, unit, "Hz");
                dampingAuto[1] = value == "auto";
                if (!dampingAuto[1]) input.rayleigh.frequency2_Hz = parseNumber(value);
            } else {
                throw std::runtime_error("Unknown damping parameter: " + parameter);
            }
        } else if (category == "spectrum") {
            if (target != "global") {
                throw std::runtime_error("Spectrum target must be global");
            }
            if (parameter == "period_min") {
                checkField(spectrumSeen[0], parameter, unit, "s");
                input.spectrum.periodMin_s = parseNumber(value);
            } else if (parameter == "period_max") {
                checkField(spectrumSeen[1], parameter, unit, "s");
                input.spectrum.periodMax_s = parseNumber(value);
            } else if (parameter == "period_count") {
                checkField(spectrumSeen[2], parameter, unit, "-");
                input.spectrum.periodCount = static_cast<std::size_t>(parsePositiveInt(value));
            } else if (parameter == "period_spacing") {
                checkField(spectrumSeen[3], parameter, unit, "-");
                input.spectrum.periodSpacing = value;
            } else if (parameter == "damping_ratios") {
                checkField(spectrumSeen[4], parameter, unit, "-");
                input.spectrum.dampingRatios = parseDampingRatios(value);
            } else {
                throw std::runtime_error("Unknown spectrum parameter: " + parameter);
            }
        } else if (category == "bedrock") {
            // The half-space is a boundary medium, not soil layer number five.
            if (target != "half_space") {
                throw std::runtime_error("Bedrock target must be half_space");
            }
            if (parameter == "density") {
                checkField(bedrockSeen[0], parameter, unit, "kg/m3");
                input.bedrock.density = parseNumber(value);
            } else if (parameter == "shear_wave_velocity") {
                checkField(bedrockSeen[1], parameter, unit, "m/s");
                input.bedrock.vs = parseNumber(value);
            } else {
                throw std::runtime_error("Unknown bedrock parameter: " + parameter);
            }
        } else if (category == "soil") {
            const int id = parsePositiveInt(target);
            // Sparse parsing avoids allocating a huge vector for a mistaken ID.
            auto [it, inserted] = soilDrafts.try_emplace(id);
            if (inserted) it->second.layer.id = id;
            SoilLayer& layer = it->second.layer;
            auto& seen = it->second.seen;
            if (parameter == "soil_name") {
                checkField(seen[0], parameter, unit, "-");
                layer.name = value;
            } else if (parameter == "thickness") {
                checkField(seen[1], parameter, unit, "m");
                layer.thickness = parseNumber(value);
            } else if (parameter == "density") {
                checkField(seen[2], parameter, unit, "kg/m3");
                layer.density = parseNumber(value);
            } else if (parameter == "shear_wave_velocity") {
                checkField(seen[3], parameter, unit, "m/s");
                layer.vs = parseNumber(value);
            } else if (parameter == "damping_ratio") {
                checkField(seen[4], parameter, unit, "-");
                layer.dampingRatio = parseNumber(value);
            } else {
                throw std::runtime_error("Unknown soil parameter: " + parameter);
            }
        } else if (category == "boundary") {
            auto [it, inserted] = boundaryDrafts.try_emplace(target);
            if (inserted) boundaryOrder.push_back(target);
            BoundaryDraft& draft = it->second;
            if (parameter == "type") {
                if (unit != "-" || draft.type) {
                    throw std::runtime_error("Duplicate type or invalid unit for " + target);
                }
                draft.type = parseBoundaryType(value);
            } else if (parameter == "traction") {
                if (unit != "Pa" || draft.traction) {
                    throw std::runtime_error("Duplicate traction or invalid unit for " + target);
                }
                draft.traction = parseNumber(value);
            } else if (parameter == "displacement") {
                if (unit != "m" || draft.displacement) {
                    throw std::runtime_error("Duplicate displacement or invalid unit for " + target);
                }
                draft.displacement = parseNumber(value);
            } else if (parameter == "impedance_coefficient") {
                if (unit != "Pa*s/m" || draft.impedance) {
                    throw std::runtime_error("Duplicate impedance or invalid unit for " + target);
                }
                const double coefficient = parseNumber(value);
                if (coefficient <= 0.0) {
                    throw std::runtime_error("Impedance coefficient must be positive");
                }
                draft.impedance = coefficient;
            } else {
                throw std::runtime_error("Unknown boundary parameter: " + parameter);
            }
        } else {
            throw std::runtime_error("Unknown input category: " + category);
        }
    }
    if (file.bad()) throw std::runtime_error("Error reading CSV");

    // Validate completeness and physical ranges before analysis.
    for (bool seen : meshSeen) {
        if (!seen) throw std::runtime_error("Missing mesh parameter");
    }
    if (input.mesh.maxFrequency <= 0.0) {
        throw std::runtime_error("Maximum frequency must be positive");
    }
    for (bool seen : timeSeen) {
        if (!seen) throw std::runtime_error("Missing time integration parameter");
    }
    if (input.time.timeStep <= 0.0 ||
        (!input.time.durationFromGroundMotion && input.time.duration <= 0.0)) {
        throw std::runtime_error("Invalid time integration setting");
    }
    // Manual durations still require a whole number of steps. The auto duration
    // is determined from the waveform only AFTER it has been loaded.
    if (!input.time.durationFromGroundMotion) {
        const double timeSteps = input.time.duration / input.time.timeStep;
        const double roundedSteps = std::round(timeSteps);
        constexpr double maxTimeSteps = 10000000.0;
        if (!std::isfinite(timeSteps) || roundedSteps < 1.0 ||
            roundedSteps > maxTimeSteps ||
            std::abs(timeSteps - roundedSteps) > 1e-9 * std::max(1.0, roundedSteps)) {
            throw std::runtime_error("Duration must contain a whole number of supported time steps");
        }
    }
    for (bool seen : dampingSeen) {
        if (!seen) throw std::runtime_error("Missing Rayleigh reference frequency");
    }
    if (dampingAuto[0] != dampingAuto[1]) {
        throw std::runtime_error("Rayleigh references must both be auto or both numeric");
    }
    input.rayleigh.automaticFromProfile = dampingAuto[0];
    if (!input.rayleigh.automaticFromProfile &&
        (input.rayleigh.frequency1_Hz <= 0.0 ||
         input.rayleigh.frequency2_Hz <= input.rayleigh.frequency1_Hz ||
         input.rayleigh.frequency2_Hz > input.mesh.maxFrequency)) {
        throw std::runtime_error("Rayleigh frequencies must satisfy 0 < f1 < f2 <= mesh max_frequency");
    }
    for (bool seen : spectrumSeen) {
        if (!seen) throw std::runtime_error("Missing spectrum post-processing parameter");
    }
    if (input.spectrum.periodMin_s <= 0.0 ||
        input.spectrum.periodMax_s <= input.spectrum.periodMin_s ||
        input.spectrum.periodCount < 2 || input.spectrum.periodCount > 10000 ||
        (input.spectrum.periodSpacing != "log" &&
         input.spectrum.periodSpacing != "linear") ||
        input.spectrum.dampingRatios.empty() ||
        input.spectrum.periodCount * input.spectrum.dampingRatios.size() > 20000) {
        throw std::runtime_error("Invalid spectrum period grid or workload");
    }
    // Both source properties are mandatory. Derive Z and G; never read them separately.
    for (bool seen : bedrockSeen) {
        if (!seen) throw std::runtime_error("Missing bedrock half-space parameter");
    }
    if (input.bedrock.density <= 0.0 || input.bedrock.vs <= 0.0 ||
        !std::isfinite(input.bedrock.shearImpedance()) ||
        !std::isfinite(input.bedrock.shearModulus())) {
        throw std::runtime_error("Invalid bedrock half-space properties");
    }
    if (soilDrafts.empty()) {
        throw std::runtime_error("At least one soil layer is required");
    }
    // Only IDs 1..N are accepted, with no missing IDs; depth is calculated.
    const std::size_t layerCount = soilDrafts.size();
    input.layers.reserve(layerCount);
    double totalThickness = 0.0;
    for (std::size_t i = 0; i < layerCount; ++i) {
        const int id = static_cast<int>(i + 1);
        const auto it = soilDrafts.find(id);
        if (it == soilDrafts.end()) {
            throw std::runtime_error("Missing consecutive soil layer ID: " + std::to_string(id));
        }
        const SoilDraft& draft = it->second;
        for (bool seen : draft.seen) {
            if (!seen) throw std::runtime_error("Missing soil parameter in layer " + std::to_string(id));
        }
        const SoilLayer& layer = draft.layer;
        if (layer.name.empty() || layer.thickness <= 0.0 ||
            layer.density <= 0.0 || layer.vs <= 0.0 ||
            layer.dampingRatio < 0.0 || layer.dampingRatio >= 1.0 ||
            !std::isfinite(layer.shearModulus())) {
            throw std::runtime_error("Invalid properties: " + layer.name);
        }
        totalThickness += layer.thickness;
        if (!std::isfinite(totalThickness)) {
            throw std::runtime_error("Total soil depth is not finite");
        }
        input.layers.push_back(layer);
    }

    // This 1D SH model requires a traction-free surface and a compliant base.
    if (boundaryDrafts.size() != 2 || boundaryDrafts.count("surface") != 1 ||
        boundaryDrafts.count("base") != 1) {
        throw std::runtime_error("Boundary targets must be exactly surface and base");
    }
    // Preserve CSV order in the final vector; validate each boundary category.
    input.boundaries.reserve(boundaryOrder.size());
    for (const std::string& target : boundaryOrder) {
        const BoundaryDraft& draft = boundaryDrafts.at(target);
        if (!draft.type) {
            throw std::runtime_error("Missing boundary type for " + target);
        }
        if (target == "surface" &&
            (*draft.type != BoundaryType::Neumann || !draft.traction ||
             *draft.traction != 0.0)) {
            throw std::runtime_error("Surface must be Neumann with zero traction");
        }
        if (target == "base" && *draft.type != BoundaryType::Impedance) {
            throw std::runtime_error("Base must use the impedance boundary type");
        }
        switch (*draft.type) {
            case BoundaryType::Dirichlet:
                if (!draft.displacement || draft.traction || draft.impedance) {
                    throw std::runtime_error("Invalid Dirichlet fields for " + target);
                }
                break;
            case BoundaryType::Neumann:
                if (!draft.traction || draft.displacement || draft.impedance) {
                    throw std::runtime_error("Invalid Neumann fields for " + target);
                }
                break;
            case BoundaryType::Impedance:
                if (target == "base" && draft.impedance) {
                    throw std::runtime_error("Base impedance is derived from bedrock; remove impedance_coefficient");
                }
                if (draft.traction || draft.displacement) {
                    throw std::runtime_error("Invalid impedance fields for " + target);
                }
                // A missing coefficient is allowed while the base formulation is pending.
                break;
        }
        // Populate the compliant-base boundary coefficient from the half-space.
        const std::optional<double> impedance =
            (target == "base" && *draft.type == BoundaryType::Impedance)
                ? std::optional<double>(input.bedrock.shearImpedance())
                : draft.impedance;
        input.boundaries.push_back({target, *draft.type, draft.displacement,
                                    draft.traction, impedance});
    }
    return input;
}
