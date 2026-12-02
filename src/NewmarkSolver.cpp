#include "NewmarkSolver.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>

namespace {
constexpr std::size_t maxTimeSteps = 10'000'000;

void validateTridiagonal(const SymmetricTridiagonalMatrix& matrix,
                         std::size_t n, const char* name) {
    if (matrix.diagonal.size() != n || matrix.upper.size() != n - 1) {
        throw std::runtime_error(std::string("Newmark: ") + name + " dimensions mismatch");
    }
    for (double x : matrix.diagonal) {
        if (!std::isfinite(x)) {
            throw std::runtime_error(std::string("Newmark: ") + name + " nonfinite diagonal");
        }
    }
    for (double x : matrix.upper) {
        if (!std::isfinite(x)) {
            throw std::runtime_error(std::string("Newmark: ") + name + " nonfinite offdiagonal");
        }
    }
}

// Reusable LDL^T factorization for a symmetric positive-definite tridiagonal
// matrix. L has unit diagonal and only one nonzero subdiagonal.
class TridiagonalLDLT {
public:
    explicit TridiagonalLDLT(const SymmetricTridiagonalMatrix& matrix)
        : diagonal_(matrix.diagonal), lower_(matrix.upper.size(), 0.0) {
        const std::size_t n = diagonal_.size();
        if (n == 0 || matrix.upper.size() + 1 != n) {
            throw std::runtime_error("Newmark LDLT: invalid matrix shape");
        }
        for (std::size_t i = 0; i < n; ++i) {
            const double originalDiagonal = matrix.diagonal[i];
            if (i > 0) {
                lower_[i - 1] = matrix.upper[i - 1] / diagonal_[i - 1];
                diagonal_[i] -= lower_[i - 1] * matrix.upper[i - 1];
            }
            if (!std::isfinite(diagonal_[i]) ||
                diagonal_[i] <= 1e-13 * std::abs(originalDiagonal)) {
                throw std::runtime_error("Newmark LDLT: singular/nonpositive pivot at node " +
                                         std::to_string(i));
            }
        }
    }

    void solve(const std::vector<double>& rhs, std::vector<double>& answer,
               std::vector<double>& scratch) const {
        const std::size_t n = diagonal_.size();
        if (rhs.size() != n || answer.size() != n || scratch.size() != n) {
            throw std::runtime_error("Newmark LDLT: invalid vector size");
        }
        scratch[0] = rhs[0];
        for (std::size_t i = 1; i < n; ++i) {
            scratch[i] = rhs[i] - lower_[i - 1] * scratch[i - 1];
        }
        answer[n - 1] = scratch[n - 1] / diagonal_[n - 1];
        for (std::size_t i = n - 1; i-- > 0;) {
            answer[i] = scratch[i] / diagonal_[i] - lower_[i] * answer[i + 1];
        }
    }

private:
    std::vector<double> diagonal_;
    std::vector<double> lower_;
};

void validateForcing(const TimeIntegrationSettings& time,
                     const FemVelocityHistory& motion) {
    if (!std::isfinite(time.timeStep) || time.timeStep <= 0.0 ||
        !std::isfinite(time.duration) || time.duration <= 0.0) {
        throw std::runtime_error("Newmark: invalid time step or duration");
    }
    const double steps = time.duration / time.timeStep;
    const double rounded = std::round(steps);
    if (!std::isfinite(steps) || rounded < 1.0 ||
        rounded > static_cast<double>(maxTimeSteps) ||
        std::abs(steps - rounded) > 1e-9 * std::max(1.0, rounded)) {
        throw std::runtime_error("Newmark: duration must be a safe integer number of time steps");
    }
    const std::size_t expectedSize = static_cast<std::size_t>(rounded) + 1;
    if (motion.time_s.size() != expectedSize || motion.velocity_m_s.size() != expectedSize ||
        !std::isfinite(motion.duration_s) ||
        std::abs(motion.duration_s - time.duration) >
            1e-9 * std::max(1.0, time.duration)) {
        throw std::runtime_error("Newmark: input velocity does not cover FEM time grid");
    }
    for (std::size_t i = 0; i < expectedSize; ++i) {
        const double t = static_cast<double>(i) * time.timeStep;
        if (!std::isfinite(motion.time_s[i]) ||
            !std::isfinite(motion.velocity_m_s[i]) ||
            std::abs(motion.time_s[i] - t) > 1e-9 * std::max(1.0, t)) {
            throw std::runtime_error("Newmark: invalid FEM time/velocity sample at index " +
                                     std::to_string(i));
        }
    }
}

SymmetricTridiagonalMatrix effectiveStiffness(
    const SymmetricTridiagonalMatrix& m,
    const SymmetricTridiagonalMatrix& c,
    const SymmetricTridiagonalMatrix& k,
    double a0, double a1) {
    SymmetricTridiagonalMatrix result{k.diagonal, k.upper};
    for (std::size_t i = 0; i < result.diagonal.size(); ++i) {
        result.diagonal[i] += a0 * m.diagonal[i] + a1 * c.diagonal[i];
    }
    for (std::size_t i = 0; i < result.upper.size(); ++i) {
        result.upper[i] += a0 * m.upper[i] + a1 * c.upper[i];
    }
    validateTridiagonal(result, result.diagonal.size(), "effective stiffness");
    return result;
}

void addMatrixVector(const SymmetricTridiagonalMatrix& m,
                     const std::vector<double>& x,
                     double factor, std::vector<double>& output) {
    const std::size_t n = x.size();
    for (std::size_t i = 0; i < n; ++i) {
        output[i] += factor * m.diagonal[i] * x[i];
    }
    for (std::size_t i = 0; i + 1 < n; ++i) {
        const double scaled = factor * m.upper[i];
        output[i] += scaled * x[i + 1];
        output[i + 1] += scaled * x[i];
    }
}

// Audit M*a + C*v + K*u = F, using the same sparse tridiagonal operators.
void auditEquilibrium(const AssembledSHSystem& system,
                      const SymmetricTridiagonalMatrix& c,
                      const std::vector<double>& u,
                      const std::vector<double>& v,
                      const std::vector<double>& a,
                      double appliedBaseForce,
                      double& maxAbsolute, double& maxRelative) {
    const std::size_t n = u.size();
    const auto& m = system.mass;
    const auto& k = system.stiffness;
    for (std::size_t i = 0; i < n; ++i) {
        double ma = m.diagonal[i] * a[i];
        double cv = c.diagonal[i] * v[i];
        double ku = k.diagonal[i] * u[i];
        if (i > 0) {
            ma += m.upper[i-1] * a[i-1];
            cv += c.upper[i-1] * v[i-1];
            ku += k.upper[i-1] * u[i-1];
        }
        if (i+1 < n) {
            ma += m.upper[i] * a[i+1];
            cv += c.upper[i] * v[i+1];
            ku += k.upper[i] * u[i+1];
        }
        const double force = i == system.baseNodeId ? appliedBaseForce : 0.0;
        const double residual = std::abs((ma + cv + ku) - force);
        const double scale = std::abs(ma) + std::abs(cv) + std::abs(ku) +
                             std::abs(force) + 1.0; // 1 N absolute floor.
        if (!std::isfinite(residual) || !std::isfinite(scale)) {
            throw std::runtime_error("Newmark: nonfinite dynamic equilibrium residual");
        }
        maxAbsolute = std::max(maxAbsolute, residual);
        maxRelative = std::max(maxRelative, residual / scale);
    }
}

void writeHistoryRow(std::ostream& out, double t,
                     std::size_t surface, std::size_t base,
                     const std::vector<double>& u,
                     const std::vector<double>& v,
                     const std::vector<double>& a,
                     double outcropVelocity, double appliedForce) {
    out << t << ',' << u[surface] << ',' << v[surface] << ',' << a[surface]
        << ',' << u[base] << ',' << v[base] << ',' << a[base]
        << ',' << outcropVelocity << ',' << appliedForce << '\n';
    if (!out) throw std::runtime_error("Newmark: surface history CSV write failed");
}
} // namespace

NewmarkResult solveNewmarkSH(
    const AssembledSHSystem& system,
    const RayleighDampingResult& damping,
    const TimeIntegrationSettings& time,
    const FemVelocityHistory& inputVelocity,
    std::ostream& historyCsv) {
    const std::size_t n = system.mass.diagonal.size();
    if (n < 2 || system.surfaceNodeId != 0 || system.baseNodeId != n - 1 ||
        !std::isfinite(system.baseDashpot_N_s_per_m) ||
        system.baseDashpot_N_s_per_m <= 0.0) {
        throw std::runtime_error("Newmark: invalid 1D SH system or base boundary");
    }
    validateTridiagonal(system.mass, n, "mass");
    validateTridiagonal(system.stiffness, n, "stiffness");
    validateTridiagonal(system.baseDamping, n, "base damping");
    validateTridiagonal(damping.materialDamping, n, "material damping");
    validateTridiagonal(damping.totalDamping, n, "total damping");
    for (std::size_t i = 0; i < n; ++i) {
        const double base = i == system.baseNodeId ? system.baseDashpot_N_s_per_m : 0.0;
        const double expected = damping.materialDamping.diagonal[i] + base;
        const double actual = damping.totalDamping.diagonal[i];
        if (system.baseDamping.diagonal[i] != base ||
            std::abs(actual - expected) > 1e-11 * std::max(1.0, std::abs(expected))) {
            throw std::runtime_error("Newmark: total damping must include material and base damping");
        }
    }
    for (std::size_t i = 0; i + 1 < n; ++i) {
        const double expected = damping.materialDamping.upper[i];
        if (system.baseDamping.upper[i] != 0.0 ||
            std::abs(damping.totalDamping.upper[i] - expected) >
                1e-11 * std::max(1.0, std::abs(expected))) {
            throw std::runtime_error("Newmark: invalid total damping offdiagonal");
        }
    }
    validateForcing(time, inputVelocity);

    constexpr double beta = NewmarkAverageAcceleration::beta;
    constexpr double gamma = NewmarkAverageAcceleration::gamma;
    static_assert(beta == 0.25 && gamma == 0.5,
                  "Newmark solver implements average-acceleration method");
    const double dt = time.timeStep;
    const double a0 = 1.0 / (beta * dt * dt);
    const double a1 = gamma / (beta * dt);
    if (!std::isfinite(a0) || !std::isfinite(a1)) {
        throw std::runtime_error("Newmark: time step causes coefficient overflow");
    }
    const auto& c = damping.totalDamping;
    const TridiagonalLDLT massFactor(system.mass);
    const TridiagonalLDLT effectiveFactor(
        effectiveStiffness(system.mass, c, system.stiffness, a0, a1));

    std::vector<double> u(n, 0.0), v(n, 0.0), a(n, 0.0);
    std::vector<double> uNext(n), vNext(n), aNext(n), uPred(n), vPred(n);
    std::vector<double> rhs(n, 0.0), scratch(n, 0.0), cInput(n, 0.0);

    // Initial acceleration: solve M*a(0)=f(0), with u(0)=v(0)=0.
    const double initialForce =
        system.equivalentOutcropBaseForce_N(inputVelocity.velocity_m_s.front());
    rhs[system.baseNodeId] = initialForce;
    massFactor.solve(rhs, a, scratch);
    for (double x : a) {
        if (!std::isfinite(x)) throw std::runtime_error("Newmark: nonfinite initial acceleration");
    }

    NewmarkResult result;
    result.timeSteps = inputVelocity.velocity_m_s.size() - 1;
    result.duration_s = time.duration;
    result.surfaceAcceleration_m_s2.reserve(result.timeSteps + 1);
    historyCsv << "time_s,surface_displacement_m,surface_velocity_m_s,"
               << "surface_acceleration_m_s2,base_displacement_m,base_velocity_m_s,"
               << "base_acceleration_m_s2,assumed_outcrop_velocity_m_s,base_excitation_force_N\n"
               << std::setprecision(17);
    if (!historyCsv) throw std::runtime_error("Newmark: cannot open history CSV");
    auto updatePeaks = [&]() {
        result.peakSurfaceAbsAcceleration_m_s2 = std::max(
            result.peakSurfaceAbsAcceleration_m_s2, std::abs(a[system.surfaceNodeId]));
        result.peakBaseAbsAcceleration_m_s2 = std::max(
            result.peakBaseAbsAcceleration_m_s2, std::abs(a[system.baseNodeId]));
        for (double displacement : u) {
            result.peakAbsDisplacement_m = std::max(
                result.peakAbsDisplacement_m, std::abs(displacement));
        }
    };
    updatePeaks();
    result.surfaceAcceleration_m_s2.push_back(a[system.surfaceNodeId]);
    auditEquilibrium(system, c, u, v, a, initialForce,
                     result.maxEquilibriumResidual_N, result.maxRelativeEquilibriumResidual);
    writeHistoryRow(historyCsv, 0.0, system.surfaceNodeId, system.baseNodeId,
                    u, v, a, inputVelocity.velocity_m_s.front(), initialForce);

    for (std::size_t step = 1; step <= result.timeSteps; ++step) {
        for (std::size_t i = 0; i < n; ++i) {
            uPred[i] = u[i] + dt*v[i] + dt*dt*(0.5-beta)*a[i];
            vPred[i] = v[i] + dt*(1.0-gamma)*a[i];
            cInput[i] = a1*uPred[i] - vPred[i];
            rhs[i] = 0.0;
        }
        addMatrixVector(system.mass, uPred, a0, rhs);
        addMatrixVector(c, cInput, 1.0, rhs);
        const double force = system.equivalentOutcropBaseForce_N(
            inputVelocity.velocity_m_s[step]);
        rhs[system.baseNodeId] += force;
        effectiveFactor.solve(rhs, uNext, scratch);
        for (std::size_t i = 0; i < n; ++i) {
            aNext[i] = a0 * (uNext[i] - uPred[i]);
            vNext[i] = vPred[i] + gamma*dt*aNext[i];
            if (!std::isfinite(uNext[i]) || !std::isfinite(vNext[i]) ||
                !std::isfinite(aNext[i])) {
                throw std::runtime_error("Newmark: nonfinite state at time step " +
                                         std::to_string(step));
            }
        }
        u.swap(uNext);
        v.swap(vNext);
        a.swap(aNext);
        auditEquilibrium(system, c, u, v, a, force,
                         result.maxEquilibriumResidual_N,
                         result.maxRelativeEquilibriumResidual);
        updatePeaks();
        result.surfaceAcceleration_m_s2.push_back(a[system.surfaceNodeId]);
        writeHistoryRow(historyCsv, inputVelocity.time_s[step],
                        system.surfaceNodeId, system.baseNodeId,
                        u, v, a, inputVelocity.velocity_m_s[step], force);
    }

    result.finalDisplacement_m = std::move(u);
    result.finalVelocity_m_s = std::move(v);
    result.finalAcceleration_m_s2 = std::move(a);
    return result;
}