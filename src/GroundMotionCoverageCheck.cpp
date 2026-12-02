#include "AnalysisInputValidation.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

// Compare the measured time interval with the requested FEM analysis window.
void validateGroundMotionCoverage(const GroundMotionRecord& motion,
                                  const TimeIntegrationSettings& time) {
    if (motion.time_s.size() < 2) {
        throw std::runtime_error("Ground-motion record has fewer than two time samples");
    }

    const double firstTime = motion.time_s.front();
    const double lastTime = motion.time_s.back();
    const double duration = time.duration;

    // A floating-point tolerance is allowed, but not an entire missing sample.
    const double tolerance = 1e-9 * std::max({1.0, std::abs(duration),
                                              std::abs(firstTime), std::abs(lastTime)});
    if (firstTime > tolerance || lastTime < duration - tolerance) {
        std::ostringstream message;
        message << std::fixed << std::setprecision(9)
                << "Ground-motion time coverage insufficient: record ["
                << firstTime << ", " << lastTime
                << "] s; required FEM interval [0, " << duration << "] s";
        throw std::runtime_error(message.str());
    }
}

// Verify uniform timing in the observed CSV, independently of Newmark's dt.
// A tolerance permits small decimal timestamp rounding without hiding gaps.
void validateGroundMotionSampling(const GroundMotionRecord& motion) {
    if (motion.time_s.size() < 2) {
        throw std::runtime_error("Ground-motion record has fewer than two time samples");
    }

    const double recordDt = motion.time_s[1] - motion.time_s[0];
    if (!std::isfinite(recordDt) || recordDt <= 0.0) {
        throw std::runtime_error("Invalid initial ground-motion sampling interval");
    }

    // Allow at most 0.01% interval variation (or 1 ns for very small steps).
    // This is a timing quality check, not a requirement to match FEM dt.
    const double tolerance = std::max(1e-9, 1e-4 * recordDt);
    for (std::size_t i = 2; i < motion.time_s.size(); ++i) {
        const double interval = motion.time_s[i] - motion.time_s[i - 1];
        if (!std::isfinite(interval) ||
            std::abs(interval - recordDt) > tolerance) {
            std::ostringstream message;
            message << std::setprecision(12)
                    << "Irregular ground-motion sampling at sample " << i
                    << ": interval " << interval << " s; expected about "
                    << recordDt << " s (tolerance " << tolerance << " s)";
            throw std::runtime_error(message.str());
        }
    }
}