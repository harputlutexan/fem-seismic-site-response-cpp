#include "PGAAmplification.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <ostream>
#include <stdexcept>

PGAAmplificationResult calculatePGAAmplification(
    const std::vector<double>& femSurfaceAcceleration_m_s2,
    const GroundMotionRecord& record,
    const GroundMotionCorrectionResult& correction,
    double femDuration_s) {
    if (correction.status != CorrectionStatus::Accepted ||
        (correction.correctionApplied &&
         correction.correctedAcceleration_m_s2.size() != record.time_s.size()) ||
        (!correction.correctionApplied &&
         !(correction.sourcePreprocessedVerified && correction.accelerationQcPassed &&
           correction.integrationQcPassed)) ||
        record.time_s.size() < 2 ||
        femSurfaceAcceleration_m_s2.empty() ||
        !std::isfinite(femDuration_s) || femDuration_s <= 0.0) {
        throw std::runtime_error("PGA amplification: invalid accepted corrected record or FEM output");
    }
    PGAAmplificationResult result;
    for (double a : femSurfaceAcceleration_m_s2) {
        if (!std::isfinite(a)) throw std::runtime_error("PGA amplification: nonfinite surface sample");
        result.surfacePGA_m_s2 = std::max(result.surfacePGA_m_s2, std::abs(a));
    }
    const auto& inputAcceleration = correction.correctionApplied
        ? correction.correctedAcceleration_m_s2 : record.recordedAcceleration_m_s2;
    std::size_t included = 0;
    for (std::size_t i = 0; i < record.time_s.size(); ++i) {
        const double t = record.time_s[i];
        const double a = inputAcceleration[i];
        if (!std::isfinite(t) || !std::isfinite(a) ||
            (i && t <= record.time_s[i-1])) {
            throw std::runtime_error("PGA amplification: invalid corrected input samples");
        }
        if (t > femDuration_s + 1e-10*std::max(1.0, femDuration_s)) break;
        result.inputPGA_m_s2 = std::max(result.inputPGA_m_s2, std::abs(a));
        ++included;
    }
    if (included < 2) throw std::runtime_error("PGA amplification: insufficient input coverage");
    if (result.inputPGA_m_s2 > 0.0) {
        result.amplificationFactor = result.surfacePGA_m_s2 / result.inputPGA_m_s2;
        result.factorDefined = std::isfinite(result.amplificationFactor);
        if (!result.factorDefined) throw std::runtime_error("PGA amplification: ratio overflow");
    }
    return result;
}

void writePGAAmplificationCsv(std::ostream& out, const PGAAmplificationResult& result) {
    out << "surface_pga_m_s2,input_pga_assumed_outcrop_m_s2,af_pga,status\n"
        << std::setprecision(17) << result.surfacePGA_m_s2 << ','
        << result.inputPGA_m_s2 << ',';
    if (result.factorDefined) out << result.amplificationFactor;
    out << ',' << (result.factorDefined ? "DEFINED" : "UNDEFINED_ZERO_INPUT") << '\n';
    if (!out) throw std::runtime_error("PGA amplification: CSV write failed");
}