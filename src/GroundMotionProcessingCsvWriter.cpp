#include "GroundMotionCorrectionResult.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

namespace {
std::string csvQuote(const std::string& text) {
    std::string out = "\"";
    for (char c : text) {
        if (c == '"') out += "\"\"";
        else if (c == '\r' || c == '\n') out += ' ';
        else out += c;
    }
    return out + '"';
}
const char* qualityLabel(bool accepted) { return accepted ? "ACCEPTED" : "REVIEW_REQUIRED"; }
const char* diagnosticQualityLabel(bool accepted, const GroundMotionCorrectionResult& r) {
    return r.sourcePreprocessedVerified ? "NOT_APPLICABLE" : qualityLabel(accepted);
}
} // namespace

void writeGroundMotionProcessingCsv(const std::string& path,
                                    const GroundMotionRecord& record,
                                    const GroundMotionCorrectionResult& result) {
    const std::size_t n = record.time_s.size();
    if (n < 2 || record.recordedAcceleration_m_s2.size() != n ||
        result.rawVelocity_m_s.size() != n)
        throw std::runtime_error("Cannot write CSV: inconsistent ground-motion vector lengths");
    if (result.correctionApplied) {
        if (result.status != CorrectionStatus::Accepted ||
            !result.onsetQuality.accepted || !result.baselineQuality.accepted ||
            result.correctedAcceleration_m_s2.size() != n ||
            result.correctedVelocity_m_s.size() != n)
            throw std::runtime_error("Cannot write CSV: invalid accepted correction vectors");
    } else if (!result.correctedAcceleration_m_s2.empty() ||
               !result.correctedVelocity_m_s.empty()) {
        throw std::runtime_error("Cannot write CSV: rejected correction has nonempty vectors");
    }
    // Validate before opening: an invalid result must not truncate an existing CSV.
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot write ground-motion output: " + path);
    out << "time_s,recorded_acceleration_m_s2,raw_velocity_m_s,corrected_acceleration_m_s2,corrected_velocity_m_s\n";
    out << std::setprecision(15);
    for (std::size_t i = 0; i < record.time_s.size(); ++i) {
        out << record.time_s.at(i) << ',' << record.recordedAcceleration_m_s2.at(i) << ',';
        if (i < result.rawVelocity_m_s.size()) out << result.rawVelocity_m_s.at(i);
        out << ',';
        if (result.correctionApplied) {
            out << result.correctedAcceleration_m_s2.at(i) << ','
                << result.correctedVelocity_m_s.at(i);
        } else {
            out << ','; // Two intentionally empty corrected columns.
        }
        out << '\n';
    }
    if (!out) throw std::runtime_error("Ground-motion output write failed: " + path);
}

void writeGroundMotionQualityCsv(const std::string& path,
                                 const GroundMotionCorrectionResult& r) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot write ground-motion quality report: " + path);
    out << "parameter,value\n" << std::setprecision(15);
    out << "status," << correctionStatusName(r.status) << '\n';
    out << "processing_mode," << csvQuote(r.processingMode) << '\n';
    out << "fallback_reason," << csvQuote(r.fallbackReason) << '\n';
    out << "baseline_method," << r.baselineMethod << '\n';
    out << "source_preprocessed_verified," << (r.sourcePreprocessedVerified ? 1 : 0) << '\n';
    out << "source_hash_matched," << (r.sourceHashMatched ? 1 : 0) << '\n';
    out << "source_sha256_expected," << csvQuote(r.sourceExpectedSha256) << '\n';
    out << "source_sha256_observed," << csvQuote(r.sourceObservedSha256) << '\n';
    out << "source_provider_declared," << csvQuote(r.sourceProvider) << '\n';
    out << "source_record_id_declared," << csvQuote(r.sourceRecordId) << '\n';
    out << "source_component_declared," << csvQuote(r.sourceComponent) << '\n';
    out << "source_processing_status_declared," << csvQuote(r.sourceProcessingStatus) << '\n';
    out << "source_provenance_status," << csvQuote(r.sourceProvenanceStatus) << '\n';
    out << "preflight_selection_reason," << csvQuote(r.preflightSelectionReason) << '\n';
    out << "preflight_quiet_prefix_s," << r.quietPrefix_s << '\n';
    out << "acceleration_qc," << (r.accelerationQcPassed ? "PASSED" : "NOT_PASSED") << '\n';
    out << "integration_qc," << (r.integrationQcPassed ? "PASSED" : "NOT_PASSED") << '\n';
    out << "terminal_velocity_ratio,";
    if (std::isfinite(r.terminalVelocityRatio)) out << r.terminalVelocityRatio;
    out << '\n';
    out << "tail_velocity_change_ratio,";
    if (std::isfinite(r.tailVelocityChangeRatio)) out << r.tailVelocityChangeRatio;
    out << '\n';
    out << "tail_acceleration_rms_fraction,";
    if (std::isfinite(r.tailAccelerationRmsFraction)) out << r.tailAccelerationRmsFraction;
    out << '\n';
    out << "tail_velocity_trend_ratio,";
    if (std::isfinite(r.tailVelocityTrendRatio)) out << r.tailVelocityTrendRatio;
    out << '\n';
    out << "reason," << csvQuote(r.reason) << '\n';
    out << "onset_quality," << diagnosticQualityLabel(r.onsetQuality.accepted, r) << '\n';
    out << "onset_quality_reason," << csvQuote(r.onsetQuality.reason) << '\n';
    out << "baseline_quality," << diagnosticQualityLabel(r.baselineQuality.accepted, r) << '\n';
    out << "baseline_quality_reason," << csvQuote(r.baselineQuality.reason) << '\n';
    out << "two_pass_completed," << (r.onsetQuality.secondPassCompleted ? 1 : 0) << '\n';
    out << "initial_noise_start_s," << r.initialNoiseStart_s << '\n';
    out << "initial_noise_end_s," << r.initialNoiseEnd_s << '\n';
    out << "refined_noise_start_s," << r.noiseStart_s << '\n';
    out << "refined_noise_end_s," << r.noiseEnd_s << '\n';
    out << "record_dt_s," << r.recordDt_s << '\n';
    out << "noise_rms_m_s2," << r.noiseRms_m_s2 << '\n';
    out << "pass1_onset_s,";
    if (std::isfinite(r.onsetQuality.firstPassOnset_s)) out << r.onsetQuality.firstPassOnset_s;
    out << '\n';
    out << "pass2_onset_s,";
    if (std::isfinite(r.onsetQuality.secondPassOnset_s)) out << r.onsetQuality.secondPassOnset_s;
    out << '\n';
    out << "estimated_onset_s,";
    if (std::isfinite(r.onset_s)) out << r.onset_s;
    out << '\n';
    out << "available_windows," << r.onsetQuality.availableWindows << '\n';
    out << "confirmed_windows," << r.onsetQuality.confirmedWindows << '\n';
    out << "supporting_windows," << r.onsetQuality.supportingWindows << '\n';
    out << "reduced_window_coverage," << (r.onsetQuality.reducedWindowCoverage ? 1 : 0) << '\n';
    out << "baseline_start_s," << r.baselineStart_s << '\n';
    out << "baseline_end_s," << r.baselineEnd_s << '\n';
    out << "initial_segment_excluded," << (r.baselineQuality.initialSegmentExcluded ? 1 : 0) << '\n';
    out << "baseline_mean_m_s2," << r.baselineMean_m_s2 << '\n';
    out << "baseline_rms_m_s2," << r.baselineRms_m_s2 << '\n';
    out << "baseline_half_rms_ratio," << r.baselineQuality.baselineHalfRmsRatio << '\n';
    out << "baseline_trend_ratio," << r.baselineQuality.baselineTrendRatio << '\n';
    out << "terminal_velocity_m_s," << r.terminalVelocity_m_s << '\n';
    out << "peak_corrected_velocity_m_s," << r.peakCorrectedVelocity_m_s << '\n';
    out << "tail_quiet," << (r.baselineQuality.tailQuiet ? 1 : 0) << '\n';
    out << "velocity_drift_assessed," << (r.baselineQuality.velocityDriftAssessed ? 1 : 0) << '\n';
    out << "velocity_drift_passed," << (r.baselineQuality.velocityDriftPassed ? 1 : 0) << '\n';
    out << "clipping_suspected," << (r.baselineQuality.clippingSuspected ? 1 : 0) << '\n';
    out << "correction_applied," << (r.correctionApplied ? 1 : 0) << '\n';
    for (std::size_t i = 0; i < r.triggers.size(); ++i) {
        const auto& w = r.triggers[i];
        const std::string prefix = "window_" + std::to_string(i+1) + "_";
        out << prefix << "sta_s," << w.sta_s << '\n';
        out << prefix << "lta_s," << w.lta_s << '\n';
        out << prefix << "available," << (w.available ? 1 : 0) << '\n';
        out << prefix << "calibration_samples," << w.calibrationSamples << '\n';
        out << prefix << "calibration_independent_windows," << w.calibrationIndependentWindows << '\n';
        out << prefix << "calibration_duration_s," << w.calibrationDuration_s << '\n';
        out << prefix << "calibration_adequate," << (w.calibrationAdequate ? 1 : 0) << '\n';
        out << prefix << "threshold," << w.calibratedThreshold << '\n';
        out << prefix << "confirmed," << (w.confirmed ? 1 : 0) << '\n';
        out << prefix << "onset_s,";
        if (std::isfinite(w.detectedTime_s)) out << w.detectedTime_s;
        out << '\n';
    }
    if (!out) throw std::runtime_error("Ground-motion quality report write failed: " + path);
}

void writeFemVelocityCsv(const std::string& path, const FemVelocityHistory& history) {
    if (history.time_s.size() < 2 ||
        history.time_s.size() != history.velocity_m_s.size()) {
        throw std::runtime_error("Cannot write FEM velocity CSV: inconsistent vector lengths");
    }
    // Validate before opening/truncating the target file.
    for (std::size_t i = 0; i < history.time_s.size(); ++i) {
        if (!std::isfinite(history.time_s[i]) ||
            !std::isfinite(history.velocity_m_s[i]) ||
            (i > 0 && history.time_s[i] <= history.time_s[i - 1])) {
            throw std::runtime_error("Cannot write FEM velocity CSV: invalid data");
        }
    }
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot open FEM velocity CSV: " + path);
    out << "time_s,fem_input_velocity_m_s\n" << std::setprecision(16);
    for (std::size_t i = 0; i < history.time_s.size(); ++i)
        out << history.time_s[i] << ',' << history.velocity_m_s[i] << '\n';
    if (!out) throw std::runtime_error("FEM velocity CSV write failed: " + path);
}