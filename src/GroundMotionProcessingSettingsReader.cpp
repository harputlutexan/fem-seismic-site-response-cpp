#include "GroundMotionProcessingSettings.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

namespace {
double parseDouble(const std::string& text) {
    std::size_t consumed = 0;
    double result = 0.0;
    try { result = std::stod(text, &consumed); }
    catch (const std::exception&) {
        throw std::runtime_error("Invalid processing numeric field: " + text);
    }
    if (consumed != text.size() || !std::isfinite(result))
        throw std::runtime_error("Invalid processing numeric field: " + text);
    return result;
}
std::size_t positiveCount(double value) {
    if (!(value >= 1.0) || value > 1000000.0 || std::floor(value) != value)
        throw std::runtime_error("Expected a supported positive integer processing parameter");
    return static_cast<std::size_t>(value);
}
} // namespace

GroundMotionProcessingSettings readGroundMotionProcessingSettings(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot open processing settings: " + path);
    std::string line;
    if (!std::getline(file, line)) throw std::runtime_error("Empty processing settings CSV");
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
    if (line != "parameter,value") throw std::runtime_error("Unexpected processing CSV header");
    const std::set<std::string> expected = {
        "stable_block_s", "noise_seed_blocks", "maximum_initial_skip_s",
        "maximum_noise_seed_mad_ratio", "minimum_noise_s",
        "maximum_noise_learning_s", "stable_block_rms_factor",
        "trigger_reference", "noise_ratio_quantile",
        "minimum_calibration_independent_windows", "quantile_safety_factor",
        "minimum_amplitude_ratio", "confirmation_s", "minimum_active_fraction",
        "baseline_safety_s", "onset_lookback_s", "onset_refinement_window_s",
        "onset_amplitude_ratio", "maximum_baseline_half_rms_ratio",
        "maximum_baseline_trend_ratio", "maximum_terminal_velocity_ratio",
        "tail_quiet_rms_ratio", "tail_window_s", "clipping_min_plateau_samples",
        "clipping_relative_tolerance", "clipping_minimum_peak_to_noise_ratio",
        "enable_short_adaptive", "short_minimum_quiet_s", "short_block_s",
        "short_max_lta_s", "short_quiet_contrast",
        "enable_verified_preprocessed_fallback", "verified_preprocessed_reference_approved", "verified_preprocessed_samples",
        "verified_preprocessed_peak_m_s2", "fallback_max_terminal_velocity_ratio",
        "fallback_max_tail_velocity_change_ratio",
        "fallback_max_tail_acceleration_rms_fraction",
        "fallback_max_tail_velocity_trend_ratio"
    };
    std::string verifiedFilename;
    const std::set<std::string> metadataKeys = {
        "verified_preprocessed_sha256", "verified_preprocessed_provider",
        "verified_preprocessed_record_id", "verified_preprocessed_component",
        "verified_preprocessed_original_format", "verified_preprocessed_original_units",
        "verified_preprocessed_input_units", "verified_preprocessed_conversion",
        "verified_preprocessed_processing_status", "verified_preprocessed_original_sha256"
    };
    std::map<std::string, std::string> metadata;
    std::map<std::string, double> values;
    GroundMotionProcessingSettings s;
    std::size_t row = 1;
    while (std::getline(file, line)) {
        ++row;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        const auto comma = line.find(',');
        if (comma == std::string::npos || line.find(',', comma + 1) != std::string::npos)
            throw std::runtime_error("Malformed processing CSV line " + std::to_string(row));
        const std::string key = line.substr(0, comma);
        const std::string field = line.substr(comma + 1);
        if (key == "verified_preprocessed_file") {
            if (!verifiedFilename.empty())
                throw std::runtime_error("Duplicate verified_preprocessed_file");
            verifiedFilename = field;
        } else if (metadataKeys.count(key)) {
            if (field.empty() || !metadata.emplace(key, field).second)
                throw std::runtime_error("Missing or duplicate source metadata: " + key);
        } else if (key == "sta_lta_pair") {
            const auto colon = field.find(':');
            if (colon == std::string::npos || field.find(':', colon + 1) != std::string::npos)
                throw std::runtime_error("Invalid STA/LTA window pair");
            s.windows.push_back({parseDouble(field.substr(0, colon)),
                                 parseDouble(field.substr(colon + 1))});
        } else {
            if (!expected.count(key)) throw std::runtime_error("Unknown processing parameter: " + key);
            if (!values.emplace(key, parseDouble(field)).second)
                throw std::runtime_error("Duplicate processing parameter: " + key);
        }
    }
    if (file.bad()) throw std::runtime_error("Error reading processing CSV");
    if (s.windows.size() != 3 || values.size() != expected.size() || metadata.size() != metadataKeys.size())
        throw std::runtime_error("Require three STA/LTA pairs and all processing parameters");

    auto get = [&](const char* key) { return values.at(key); };
    s.stableBlock_s = get("stable_block_s");
    s.noiseSeedBlocks = positiveCount(get("noise_seed_blocks"));
    s.maximumInitialSkip_s = get("maximum_initial_skip_s");
    s.maximumNoiseSeedMadRatio = get("maximum_noise_seed_mad_ratio");
    s.minimumNoise_s = get("minimum_noise_s");
    s.maximumNoiseLearning_s = get("maximum_noise_learning_s");
    s.stableBlockRmsFactor = get("stable_block_rms_factor");
    s.triggerReference = get("trigger_reference");
    s.noiseRatioQuantile = get("noise_ratio_quantile");
    s.minimumCalibrationIndependentWindows =
        positiveCount(get("minimum_calibration_independent_windows"));
    s.quantileSafetyFactor = get("quantile_safety_factor");
    s.minimumAmplitudeRatio = get("minimum_amplitude_ratio");
    s.confirmation_s = get("confirmation_s");
    s.minimumActiveFraction = get("minimum_active_fraction");
    s.baselineSafety_s = get("baseline_safety_s");
    s.onsetLookback_s = get("onset_lookback_s");
    s.onsetRefinementWindow_s = get("onset_refinement_window_s");
    s.onsetAmplitudeRatio = get("onset_amplitude_ratio");
    s.maximumBaselineHalfRmsRatio = get("maximum_baseline_half_rms_ratio");
    s.maximumBaselineTrendRatio = get("maximum_baseline_trend_ratio");
    s.maximumTerminalVelocityRatio = get("maximum_terminal_velocity_ratio");
    s.tailQuietRmsRatio = get("tail_quiet_rms_ratio");
    s.tailWindow_s = get("tail_window_s");
    s.clippingMinPlateauSamples = positiveCount(get("clipping_min_plateau_samples"));
    s.clippingRelativeTolerance = get("clipping_relative_tolerance");
    s.clippingMinimumPeakToNoiseRatio = get("clipping_minimum_peak_to_noise_ratio");
    auto asFlag = [&](const char* key) {
        const double value = get(key);
        if (value != 0.0 && value != 1.0)
            throw std::runtime_error(std::string("Expected 0 or 1 for ") + key);
        return value == 1.0;
    };
    s.enableShortAdaptive = asFlag("enable_short_adaptive");
    s.shortMinimumQuiet_s = get("short_minimum_quiet_s");
    s.shortBlock_s = get("short_block_s");
    s.shortMaxLta_s = get("short_max_lta_s");
    s.shortQuietContrast = get("short_quiet_contrast");
    s.enableVerifiedPreprocessedFallback = asFlag("enable_verified_preprocessed_fallback");
    s.verifiedPreprocessedFile = verifiedFilename;
    s.verifiedPreprocessedReferenceApproved = asFlag("verified_preprocessed_reference_approved");
    s.verifiedPreprocessedSha256 = metadata.at("verified_preprocessed_sha256");
    s.verifiedPreprocessedProvider = metadata.at("verified_preprocessed_provider");
    s.verifiedPreprocessedRecordId = metadata.at("verified_preprocessed_record_id");
    s.verifiedPreprocessedComponent = metadata.at("verified_preprocessed_component");
    s.verifiedPreprocessedOriginalFormat = metadata.at("verified_preprocessed_original_format");
    s.verifiedPreprocessedOriginalUnits = metadata.at("verified_preprocessed_original_units");
    s.verifiedPreprocessedInputUnits = metadata.at("verified_preprocessed_input_units");
    s.verifiedPreprocessedConversion = metadata.at("verified_preprocessed_conversion");
    s.verifiedPreprocessedProcessingStatus = metadata.at("verified_preprocessed_processing_status");
    s.verifiedPreprocessedOriginalSha256 = metadata.at("verified_preprocessed_original_sha256");
    s.verifiedPreprocessedSamples = positiveCount(get("verified_preprocessed_samples"));
    s.verifiedPreprocessedPeak_m_s2 = get("verified_preprocessed_peak_m_s2");
    s.fallbackMaxTerminalVelocityRatio = get("fallback_max_terminal_velocity_ratio");
    s.fallbackMaxTailVelocityChangeRatio = get("fallback_max_tail_velocity_change_ratio");
    s.fallbackMaxTailAccelerationRmsFraction = get("fallback_max_tail_acceleration_rms_fraction");
    s.fallbackMaxTailVelocityTrendRatio = get("fallback_max_tail_velocity_trend_ratio");


    for (const auto& w : s.windows)
        if (!(w.shortWindow_s > 0.0 && w.longWindow_s > w.shortWindow_s))
            throw std::runtime_error("STA/LTA requires 0 < STA < LTA");
    for (double v : {s.stableBlock_s, s.minimumNoise_s, s.maximumNoiseLearning_s,
                     s.stableBlockRmsFactor, s.triggerReference, s.quantileSafetyFactor,
                     s.minimumAmplitudeRatio, s.confirmation_s, s.onsetLookback_s,
                     s.onsetRefinementWindow_s, s.onsetAmplitudeRatio,
                     s.maximumBaselineHalfRmsRatio, s.maximumBaselineTrendRatio,
                     s.maximumTerminalVelocityRatio, s.tailQuietRmsRatio, s.tailWindow_s,
                     s.maximumNoiseSeedMadRatio, s.clippingRelativeTolerance,
                     s.clippingMinimumPeakToNoiseRatio})
        if (!(v > 0.0)) throw std::runtime_error("Processing settings must be positive");
    if (s.noiseSeedBlocks < 3 || s.clippingMinPlateauSamples < 3 ||
        s.maximumInitialSkip_s < 0 || s.noiseRatioQuantile <= 0.5 ||
        s.noiseRatioQuantile >= 1.0 || s.stableBlockRmsFactor <= 1.0 ||
        s.quantileSafetyFactor < 1.0 || s.minimumActiveFraction <= 0.0 ||
        s.minimumActiveFraction > 1.0 || s.minimumNoise_s < static_cast<double>(s.noiseSeedBlocks) * s.stableBlock_s ||
        s.maximumNoiseLearning_s < s.minimumNoise_s || s.maximumBaselineHalfRmsRatio <= 1.0 ||
        s.minimumCalibrationIndependentWindows < 2 || s.clippingRelativeTolerance >= 0.1)
        throw std::runtime_error("Inconsistent processing settings");
    const auto validHash = [](const std::string& h) {
        return h.size() == 64 && std::all_of(h.begin(), h.end(), [](unsigned char c) {
            return std::isxdigit(c) != 0;
        });
    };
    if (!validHash(s.verifiedPreprocessedSha256) ||
        !validHash(s.verifiedPreprocessedOriginalSha256))
        throw std::runtime_error("Preprocessed SHA-256 metadata must contain 64 hexadecimal characters");
    if (s.verifiedPreprocessedInputUnits != "m/s2" ||
        s.verifiedPreprocessedOriginalUnits != "g" ||
        s.verifiedPreprocessedOriginalFormat != "AT2" ||
        s.verifiedPreprocessedConversion != "g_to_m_s2_x_9.80665")
        throw std::runtime_error("Unsupported verified-preprocessed source units or conversion");
    if (s.verifiedPreprocessedPeak_m_s2 <= 0 ||
        !std::isfinite(s.verifiedPreprocessedPeak_m_s2))
        throw std::runtime_error("Invalid declared preprocessed PGA");
    if (s.shortBlock_s <= 0 || s.shortMinimumQuiet_s <= 0 ||
        s.shortMaxLta_s <= 0 || s.shortQuietContrast <= 1.0 ||
        s.fallbackMaxTerminalVelocityRatio <= 0 || s.fallbackMaxTerminalVelocityRatio > 1 ||
        s.fallbackMaxTailVelocityChangeRatio <= 0 || s.fallbackMaxTailVelocityChangeRatio > 1 ||
        s.fallbackMaxTailAccelerationRmsFraction <= 0 ||
        s.fallbackMaxTailAccelerationRmsFraction > 1 ||
        s.fallbackMaxTailVelocityTrendRatio <= 0 || s.fallbackMaxTailVelocityTrendRatio > 1 ||
        (s.enableVerifiedPreprocessedFallback &&
         (!s.verifiedPreprocessedReferenceApproved || s.verifiedPreprocessedFile.empty() ||
          s.verifiedPreprocessedFile == "none")))
        throw std::runtime_error("Inconsistent early-event processing settings");
    return s;
}