#ifndef PGA_AMPLIFICATION_HPP
#define PGA_AMPLIFICATION_HPP

#include "GroundMotionCorrectionResult.hpp"

#include <iosfwd>
#include <vector>

struct PGAAmplificationResult {
    double surfacePGA_m_s2 = 0.0;
    double inputPGA_m_s2 = 0.0;
    double amplificationFactor = 0.0;
    bool factorDefined = false; // An input PGA of zero has no meaningful ratio.
};

// Input is accepted, either corrected or unmodified after verified-source QC, under the project's explicit
// ASSUMED outcrop convention, NOT the FEM base node's solved acceleration.
PGAAmplificationResult calculatePGAAmplification(
    const std::vector<double>& femSurfaceAcceleration_m_s2,
    const GroundMotionRecord& record,
    const GroundMotionCorrectionResult& correction,
    double femDuration_s);

void writePGAAmplificationCsv(std::ostream& out, const PGAAmplificationResult& result);

#endif