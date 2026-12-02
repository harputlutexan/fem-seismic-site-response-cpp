#include "RayleighDamping.hpp"

#include <cmath>
#include <stdexcept>

namespace {
constexpr double pi = 3.141592653589793238462643383279502884;

RayleighFrequencySelection chooseFrequencies(
    const std::vector<SoilLayer>& layers,
    const RayleighDampingSettings& settings,
    double meshMaxFrequency_Hz) {
    if (layers.empty() || !std::isfinite(meshMaxFrequency_Hz) ||
        meshMaxFrequency_Hz <= 0.0) {
        throw std::runtime_error("Rayleigh damping: invalid soil profile or mesh frequency");
    }
    double travelTime_s = 0.0;
    for (const SoilLayer& layer : layers) {
        if (!std::isfinite(layer.thickness) || layer.thickness <= 0.0 ||
            !std::isfinite(layer.vs) || layer.vs <= 0.0) {
            throw std::runtime_error("Rayleigh damping: invalid layer thickness or Vs");
        }
        const double dt = layer.thickness / layer.vs;
        travelTime_s += dt;
        if (!std::isfinite(dt) || dt <= 0.0 ||
            !std::isfinite(travelTime_s) || travelTime_s <= 0.0) {
            throw std::runtime_error("Rayleigh damping: invalid layer travel time");
        }
    }
    const double f0 = 1.0 / (4.0 * travelTime_s);
    if (!std::isfinite(f0) || f0 <= 0.0) {
        throw std::runtime_error("Rayleigh damping: invalid quarter-wave frequency");
    }
    double f1 = settings.frequency1_Hz;
    double f2 = settings.frequency2_Hz;
    bool clipped = false;
    if (settings.automaticFromProfile) {
        f1 = f0;
        if (f1 >= meshMaxFrequency_Hz) {
            throw std::runtime_error(
                "Rayleigh damping: estimated f0 is outside the mesh frequency band; "
                "increase mesh max_frequency or choose valid manual anchors");
        }
        // Keep automatic anchors within the mesh's resolved frequency band.
        // Evaluate the comparison as 5 > fmax/f0 to avoid overflow in 5*f0.
        clipped = 5.0 > meshMaxFrequency_Hz / f0;
        f2 = clipped ? meshMaxFrequency_Hz : 5.0 * f0;
    }
    if (!std::isfinite(f1) || !std::isfinite(f2) ||
        f1 <= 0.0 || f2 <= f1 || f2 > meshMaxFrequency_Hz) {
        throw std::runtime_error("Rayleigh damping: require 0 < f1 < f2 <= mesh max_frequency");
    }
    return {f0, f1, f2, settings.automaticFromProfile, clipped};
}

void validateMatrix(const SymmetricTridiagonalMatrix& matrix, std::size_t n) {
    if (matrix.diagonal.size() != n || matrix.upper.size() != n - 1) {
        throw std::runtime_error("Rayleigh damping: incompatible tridiagonal dimensions");
    }
    for (double v : matrix.diagonal) {
        if (!std::isfinite(v)) throw std::runtime_error("Rayleigh damping: nonfinite diagonal");
    }
    for (double v : matrix.upper) {
        if (!std::isfinite(v)) throw std::runtime_error("Rayleigh damping: nonfinite off-diagonal");
    }
}
}  // namespace

RayleighDampingResult assembleLayerwiseRayleighDamping(
    const Mesh& mesh,
    const std::vector<SoilLayer>& layers,
    const std::vector<SHElementMatrices>& localMatrices,
    const AssembledSHSystem& global,
    const RayleighDampingSettings& settings,
    double meshMaxFrequency_Hz) {
    validateMesh(mesh, layers);
    const std::size_t n = mesh.nodes.size();
    if (mesh.elements.size() != localMatrices.size() ||
        global.baseNodeId != mesh.nodes.back().id || global.surfaceNodeId != 0 ||
        !std::isfinite(global.baseDashpot_N_s_per_m) ||
        global.baseDashpot_N_s_per_m <= 0.0) {
        throw std::runtime_error("Rayleigh damping: inconsistent assembled SH system");
    }
    validateMatrix(global.mass, n);
    validateMatrix(global.stiffness, n);
    validateMatrix(global.baseDamping, n);
    // C_base is independent of material damping and must remain confined to base.
    for (std::size_t i = 0; i < n; ++i) {
        const double expected = i == global.baseNodeId ? global.baseDashpot_N_s_per_m : 0.0;
        if (global.baseDamping.diagonal[i] != expected) {
            throw std::runtime_error("Rayleigh damping: invalid compliant-base contribution");
        }
    }
    for (double v : global.baseDamping.upper) {
        if (v != 0.0) {
            throw std::runtime_error("Rayleigh damping: base dashpot must be diagonal-only");
        }
    }
    const auto frequency = chooseFrequencies(layers, settings, meshMaxFrequency_Hz);
    const double sumF = frequency.frequency1_Hz + frequency.frequency2_Hz;
    if (!std::isfinite(sumF) || sumF <= 0.0) {
        throw std::runtime_error("Rayleigh damping: invalid frequency sum");
    }

    RayleighDampingResult result{
        frequency,
        {std::vector<double>(n, 0.0), std::vector<double>(n - 1, 0.0)},
        global.baseDamping, {}};
    result.perLayer.reserve(layers.size());
    for (const SoilLayer& soil : layers) {
        const double xi = soil.dampingRatio;
        if (!std::isfinite(xi) || xi < 0.0 || xi >= 1.0) {
            throw std::runtime_error("Rayleigh damping: invalid layer damping ratio");
        }
        // Equal damping xi at omega1 and omega2:
        // xi(omega) = alpha/(2*omega) + beta*omega/2.
        // alpha = 4*pi*xi*f1*f2/(f1+f2), beta = xi/(pi*(f1+f2)).
        const double alpha = (4.0 * pi * xi / sumF) *
                             frequency.frequency1_Hz * frequency.frequency2_Hz;
        const double beta = xi / (pi * sumF);
        if (!std::isfinite(alpha) || !std::isfinite(beta) ||
            alpha < 0.0 || beta < 0.0) {
            throw std::runtime_error("Rayleigh damping: nonfinite layer coefficients");
        }
        result.perLayer.push_back({alpha, beta});
    }

    for (std::size_t e = 0; e < mesh.elements.size(); ++e) {
        const Element& element = mesh.elements[e];
        const auto& coeff = result.perLayer[element.layerIndex];
        const auto& local = localMatrices[e];
        const double m = local.massCoefficient_kg;
        const double k = local.stiffnessCoefficient_N_per_m;
        if (!std::isfinite(m) || !std::isfinite(k) || m <= 0.0 || k <= 0.0) {
            throw std::runtime_error("Rayleigh damping: invalid local element coefficients");
        }
        const double am = coeff.alpha_per_s * m;
        const double bk = coeff.beta_s * k;
        const double diag = 2.0 * am + bk;
        const double off = am - bk;
        if (!std::isfinite(diag) || !std::isfinite(off)) {
            throw std::runtime_error("Rayleigh damping: nonfinite element damping");
        }
        result.materialDamping.diagonal[element.node1] += diag;
        result.materialDamping.diagonal[element.node2] += diag;
        result.materialDamping.upper[element.node1] += off;
        result.totalDamping.diagonal[element.node1] += diag;
        result.totalDamping.diagonal[element.node2] += diag;
        result.totalDamping.upper[element.node1] += off;
    }
    validateMatrix(result.materialDamping, n);
    validateMatrix(result.totalDamping, n);
    return result;
}