#ifndef GROUND_MOTION_CORRECTION_RESULT_HPP
#define GROUND_MOTION_CORRECTION_RESULT_HPP

#include "GroundMotionProcessingSettings.hpp"
#include "GroundMotionRecord.hpp"

#include <cstddef>
#include <limits>
#include <string>
#include <vector>

enum class CorrectionStatus { Accepted, ReviewRequired, Rejected };

inline const char* correctionStatusName(CorrectionStatus status) {
    switch (status) {
        case CorrectionStatus::Accepted: return "ACCEPTED";
        case CorrectionStatus::ReviewRequired: return "REVIEW_REQUIRED";
        case CorrectionStatus::Rejected: return "REJECTED";
    }
    return "UNKNOWN";
}

// The two quality assessments are independently auditable.
struct OnsetQuality {
    bool accepted = false;
    bool secondPassCompleted = false;
    bool reducedWindowCoverage = false;
    std::size_t availableWindows = 0;
    std::size_t confirmedWindows = 0;
    std::size_t supportingWindows = 0;
    double firstPassOnset_s = std::numeric_limits<double>::quiet_NaN();
    double secondPassOnset_s = std::numeric_limits<double>::quiet_NaN();
    std::string reason;
};

struct BaselineQuality {
    bool accepted = false;
    bool clippingSuspected = false;
    bool tailQuiet = false;
    bool velocityDriftAssessed = false;
    bool velocityDriftPassed = false;
    bool initialSegmentExcluded = false;
    double baselineHalfRmsRatio = 0.0;
    double baselineTrendRatio = 0.0;
    std::string reason;
};

struct StaLtaDiagnostic {
    double sta_s = 0.0;
    double lta_s = 0.0;
    double calibratedThreshold = 0.0;
    double detectedTime_s = std::numeric_limits<double>::quiet_NaN();
    std::size_t calibrationSamples = 0; // Overlapping, NOT independent.
    std::size_t calibrationIndependentWindows = 0;
    double calibrationDuration_s = 0.0;
    bool calibrationAdequate = false;
    bool available = false;
    bool confirmed = false;
};

struct GroundMotionCorrectionResult {
    CorrectionStatus status = CorrectionStatus::ReviewRequired;
    std::string reason;
    double recordDt_s = 0.0;
    double initialNoiseStart_s = 0.0;
    double initialNoiseEnd_s = 0.0;
    double noiseStart_s = 0.0;
    double noiseEnd_s = 0.0;
    double noiseRms_m_s2 = 0.0;
    double onset_s = std::numeric_limits<double>::quiet_NaN();
    double baselineStart_s = 0.0;
    double baselineEnd_s = 0.0;
    double baselineMean_m_s2 = 0.0;
    double baselineRms_m_s2 = 0.0;
    double baselineTrendRatio = 0.0;
    double terminalVelocity_m_s = 0.0;
    double peakCorrectedVelocity_m_s = 0.0;
    bool tailQuiet = false;
    bool clippingSuspected = false;
    bool correctionApplied = false;
    // Audit trail for automatic mode selection and separate quality gates.
    std::string processingMode = "standard_sta_lta";
    std::string fallbackReason;
    std::string baselineMethod = "none";
    bool sourcePreprocessedVerified = false; // local approved-reference match, not provider authentication
    bool sourceHashMatched = false;
    std::string sourceExpectedSha256;
    std::string sourceObservedSha256;
    std::string sourceProvider;
    std::string sourceRecordId;
    std::string sourceComponent;
    std::string sourceProcessingStatus;
    std::string sourceProvenanceStatus = "not_assessed";
    std::string preflightSelectionReason;
    double quietPrefix_s = 0.0;
    bool accelerationQcPassed = false;
    bool integrationQcPassed = false;
    double terminalVelocityRatio = std::numeric_limits<double>::quiet_NaN();
    double tailVelocityChangeRatio = std::numeric_limits<double>::quiet_NaN();
    double tailAccelerationRmsFraction = std::numeric_limits<double>::quiet_NaN();
    double tailVelocityTrendRatio = std::numeric_limits<double>::quiet_NaN();

    OnsetQuality onsetQuality;
    BaselineQuality baselineQuality;
    // Diagnostics refer to the refined (second) pass if available.
    std::vector<StaLtaDiagnostic> triggers;
    std::vector<double> rawVelocity_m_s;
    // These remain empty unless both independent quality checks succeed.
    std::vector<double> correctedAcceleration_m_s2;
    std::vector<double> correctedVelocity_m_s;
};

// FEM uses its own uniform time grid. No acceleration or velocity samples
// outside the original record are invented. The final fraction of a FEM step
// is explicitly omitted if the record endpoint is not aligned to FEM dt.
struct FemVelocityHistory {
    std::vector<double> time_s;
    std::vector<double> velocity_m_s;
    double duration_s = 0.0;
    double omittedTail_s = 0.0;
};

// Compute FEM end time from the loaded waveform, not from a fixed earthquake-specific duration.
double deriveFemDurationFromRecord(const GroundMotionRecord& record, double femDt_s);

// An ACCEPTED series may be corrected or retained unmodified after verified-source QC.
FemVelocityHistory interpolateCorrectedVelocityToFem(
    const GroundMotionRecord& record,
    const GroundMotionCorrectionResult& result,
    double femDt_s,
    double analysisDuration_s);

GroundMotionCorrectionResult processGroundMotion(
    const GroundMotionRecord& record,
    const GroundMotionProcessingSettings& settings,
    const std::string& sourcePath = "");

void writeGroundMotionProcessingCsv(const std::string& path,
                                    const GroundMotionRecord& record,
                                    const GroundMotionCorrectionResult& result);
void writeGroundMotionQualityCsv(const std::string& path,
                                 const GroundMotionCorrectionResult& result);
// Optional diagnostic export; no scientific acceptance decision is made here.
void writeFemVelocityCsv(const std::string& path, const FemVelocityHistory& history);
#endif