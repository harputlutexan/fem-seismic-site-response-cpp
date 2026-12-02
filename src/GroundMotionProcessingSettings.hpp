#ifndef GROUND_MOTION_PROCESSING_SETTINGS_HPP
#define GROUND_MOTION_PROCESSING_SETTINGS_HPP
#include <cstddef>
#include <string>
#include <vector>
struct StaLtaWindowPair { double shortWindow_s; double longWindow_s; };
struct GroundMotionProcessingSettings {
    std::vector<StaLtaWindowPair> windows;
    double stableBlock_s = 0.0;
    std::size_t noiseSeedBlocks = 0;
    double maximumInitialSkip_s = 0.0;
    double maximumNoiseSeedMadRatio = 0.0;
    double minimumNoise_s = 0.0;
    double maximumNoiseLearning_s = 0.0;
    double stableBlockRmsFactor = 0.0;
    double triggerReference = 0.0;
    double noiseRatioQuantile = 0.0;
    std::size_t minimumCalibrationIndependentWindows = 0;
    double quantileSafetyFactor = 0.0;
    double minimumAmplitudeRatio = 0.0;
    double confirmation_s = 0.0;
    double minimumActiveFraction = 0.0;
    double baselineSafety_s = 0.0;
    double onsetLookback_s = 0.0;
    double onsetRefinementWindow_s = 0.0;
    double onsetAmplitudeRatio = 0.0;
    double maximumBaselineHalfRmsRatio = 0.0;
    double maximumBaselineTrendRatio = 0.0;
    double maximumTerminalVelocityRatio = 0.0;
    double tailQuietRmsRatio = 0.0;
    double tailWindow_s = 0.0;
    std::size_t clippingMinPlateauSamples = 0;
    double clippingRelativeTolerance = 0.0;
    double clippingMinimumPeakToNoiseRatio = 0.0;
    // Optional, record-agnostic short-noise onset search.
    bool enableShortAdaptive = false;
    double shortMinimumQuiet_s = 0.0;
    double shortBlock_s = 0.0;
    double shortMaxLta_s = 0.0;
    double shortQuietContrast = 0.0;
    // Local reference identity: exact bytes + manually reviewed provenance declaration.
    // The declaration does not constitute independent verification of the provider's processing.
    bool enableVerifiedPreprocessedFallback = false;
    std::string verifiedPreprocessedFile;
    std::string verifiedPreprocessedSha256;
    std::string verifiedPreprocessedProvider;
    std::string verifiedPreprocessedRecordId;
    std::string verifiedPreprocessedComponent;
    std::string verifiedPreprocessedOriginalFormat;
    std::string verifiedPreprocessedOriginalUnits;
    std::string verifiedPreprocessedInputUnits;
    std::string verifiedPreprocessedConversion;
    std::string verifiedPreprocessedProcessingStatus;
    std::string verifiedPreprocessedOriginalSha256; // archival metadata, NOT checked against an AT2 file.
    bool verifiedPreprocessedReferenceApproved = false;
    std::size_t verifiedPreprocessedSamples = 0;
    double verifiedPreprocessedPeak_m_s2 = 0.0;
    double fallbackMaxTerminalVelocityRatio = 0.0;
    double fallbackMaxTailVelocityChangeRatio = 0.0;
    double fallbackMaxTailAccelerationRmsFraction = 0.0;
    double fallbackMaxTailVelocityTrendRatio = 0.0;

};
// Load all tunable processing parameters from the two-column settings CSV.
GroundMotionProcessingSettings readGroundMotionProcessingSettings(const std::string& path);
#endif