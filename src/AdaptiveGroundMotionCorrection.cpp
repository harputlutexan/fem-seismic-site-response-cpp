#include "GroundMotionCorrectionResult.hpp"
#include "FileSHA256.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

struct Stats { double mean = 0.0; double sd = 0.0; };

Stats stats(const std::vector<double>& a, std::size_t from, std::size_t to) {
    if (to <= from) return {};
    double mean = 0.0;
    for (std::size_t i = from; i < to; ++i) mean += a[i];
    mean /= static_cast<double>(to - from);
    double sq = 0.0;
    for (std::size_t i = from; i < to; ++i) {
        const double difference = a[i] - mean;
        sq += difference * difference;
    }
    return {mean, std::sqrt(sq / static_cast<double>(to - from))};
}

std::size_t countSamples(double seconds, double dt) {
    const double count = std::round(seconds / dt);
    if (!std::isfinite(count) || count < 1.0 || count > 100000000.0)
        throw std::runtime_error("Invalid ground-motion processing window");
    return static_cast<std::size_t>(count);
}

struct NoiseModel {
    bool valid = false;
    std::size_t start = 0;
    std::size_t end = 0; // exclusive
    double mean = 0.0;
    double rms = 0.0; // SD about the reference mean
    std::string reason;
};

double median(std::vector<double> values) {
    if (values.empty()) return std::numeric_limits<double>::quiet_NaN();
    const std::size_t mid = values.size() / 2;
    std::nth_element(values.begin(), values.begin() + mid, values.end());
    const double upper = values[mid];
    if (values.size() % 2 != 0) return upper;
    std::nth_element(values.begin(), values.begin() + mid - 1, values.begin() + mid);
    return 0.5 * (upper + values[mid - 1]);
}

// Two-pass noise learning uses a robust multi-block seed, not the first block.
// The earliest sufficiently long stable run is selected; a discarded prefix is
// flagged separately because it might conceal an earthquake already underway.
NoiseModel learnNoise(const std::vector<double>& samples, double dt,
                      const GroundMotionProcessingSettings& s, double limit_s) {
    NoiseModel out;
    const std::size_t block = countSamples(s.stableBlock_s, dt);
    const std::size_t minimum = countSamples(s.minimumNoise_s, dt);
    const std::size_t maximum = std::min(samples.size(), countSamples(limit_s, dt));
    const std::size_t blocks = maximum / block;
    if (minimum < 2 * block || blocks < s.noiseSeedBlocks || maximum < minimum) {
        out.reason = "Insufficient pre-event samples for robust noise estimation";
        return out;
    }
    std::vector<Stats> firstBlocks;
    std::vector<double> means, deviations;
    firstBlocks.reserve(s.noiseSeedBlocks);
    for (std::size_t j = 0; j < s.noiseSeedBlocks; ++j) {
        const Stats value = stats(samples, j * block, (j + 1) * block);
        firstBlocks.push_back(value);
        means.push_back(value.mean);
        deviations.push_back(value.sd);
    }
    const double referenceMean = median(std::move(means));
    const double referenceRms = median(deviations);
    if (!(referenceRms > 0.0) || !std::isfinite(referenceRms)) {
        out.reason = "Initial noise blocks do not contain measurable finite fluctuations";
        return out;
    }
    std::vector<double> absoluteDeviations;
    for (double sd : deviations) absoluteDeviations.push_back(std::abs(sd - referenceRms));
    const double normalizedMad = 1.4826 * median(std::move(absoluteDeviations)) / referenceRms;
    if (normalizedMad > s.maximumNoiseSeedMadRatio) {
        out.reason = "Initial noise RMS is not stable across robust seed blocks";
        return out;
    }
    auto isStable = [&](std::size_t index) {
        const Stats x = stats(samples, index, index + block);
        const double ratio = x.sd / referenceRms;
        return std::isfinite(ratio) && ratio >= 1.0 / s.stableBlockRmsFactor &&
               ratio <= s.stableBlockRmsFactor &&
               std::abs(x.mean - referenceMean) <=
                   2.0 * s.stableBlockRmsFactor * referenceRms;
    };
    const std::size_t maxSkip = std::min(blocks - 1,
                                          static_cast<std::size_t>(s.maximumInitialSkip_s / s.stableBlock_s));
    std::size_t bestStart = 0, bestEnd = 0;
    for (std::size_t first = 0; first <= maxSkip; ++first) {
        std::size_t end = first * block;
        for (std::size_t j = first; j < blocks && isStable(j * block); ++j)
            end = (j + 1) * block;
        if (end - first * block >= minimum) {
            bestStart = first * block;
            bestEnd = end;
            break;
        }
    }
    if (bestEnd == bestStart) {
        out.reason = "No sufficiently long stable pre-event block sequence";
        return out;
    }
    const Stats final = stats(samples, bestStart, bestEnd);
    out.valid = final.sd > 0.0;
    out.start = bestStart;
    out.end = bestEnd;
    out.mean = final.mean;
    out.rms = final.sd;
    if (!out.valid) out.reason = "Learned noise model is degenerate";
    return out;
}

class WindowEnergy {
public:
    WindowEnergy(const std::vector<double>& data, double offset) {
        prefix_.reserve(data.size() + 1);
        prefix_.push_back(0.0);
        for (double x : data) {
            const double difference = x - offset;
            prefix_.push_back(prefix_.back() + difference * difference);
        }
    }
    double rms(std::size_t first, std::size_t last) const {
        if (first >= last) return 0.0;
        return std::sqrt(std::max(0.0, prefix_[last] - prefix_[first]) /
                         static_cast<double>(last - first));
    }
private:
    std::vector<double> prefix_;
};

double quantile(std::vector<double> values, double level) {
    if (values.empty()) return std::numeric_limits<double>::quiet_NaN();
    std::sort(values.begin(), values.end());
    const double index = level * static_cast<double>(values.size() - 1);
    const auto low = static_cast<std::size_t>(index);
    const auto high = std::min(low + 1, values.size() - 1);
    return values[low] + (index - static_cast<double>(low)) *
                              (values[high] - values[low]);
}

struct Detection {
    OnsetQuality quality;
    std::vector<StaLtaDiagnostic> diagnostics;
    double firstConsensusTime_s = std::numeric_limits<double>::quiet_NaN();
};

Detection detectOnset(const GroundMotionRecord& record, const NoiseModel& noise,
                      const GroundMotionProcessingSettings& settings, double dt) {
    Detection detection;
    const auto& a = record.recordedAcceleration_m_s2;
    const WindowEnergy energy(a, noise.mean);
    const std::size_t confirmation = countSamples(settings.confirmation_s, dt);
    const std::size_t n = a.size();
    std::vector<double> confirmed;

    for (const auto& pair : settings.windows) {
        StaLtaDiagnostic diagnostic;
        diagnostic.sta_s = pair.shortWindow_s;
        diagnostic.lta_s = pair.longWindow_s;
        const std::size_t sta = countSamples(pair.shortWindow_s, dt);
        const std::size_t lta = countSamples(pair.longWindow_s, dt);
        // Calibrate from approximately LTA-separated windows. Overlapping
        // STA/LTA samples are NOT treated as independent evidence.
        const std::size_t firstRight = noise.start + sta + lta;
        if (firstRight >= n || firstRight > noise.end) {
            detection.diagnostics.push_back(diagnostic);
            continue;
        }
        diagnostic.calibrationDuration_s = static_cast<double>(noise.end - firstRight) * dt;
        diagnostic.calibrationSamples = noise.end - firstRight + 1;
        std::vector<double> separatedRatios;
        for (std::size_t right = firstRight; right <= noise.end; ) {
            const double shortRms = energy.rms(right - sta, right);
            const double longRms = energy.rms(right - sta - lta, right - sta);
            separatedRatios.push_back(shortRms / std::max(longRms, 0.1 * noise.rms));
            if (noise.end - right < lta) break; // no unsigned overflow
            right += lta;
        }
        diagnostic.calibrationIndependentWindows = separatedRatios.size();
        diagnostic.calibrationAdequate = separatedRatios.size() >=
                                        settings.minimumCalibrationIndependentWindows;
        if (!diagnostic.calibrationAdequate) {
            detection.diagnostics.push_back(diagnostic);
            continue; // Not declared calibrated; does not vote for acceptance.
        }
        diagnostic.available = true;
        diagnostic.calibratedThreshold = std::max(
            settings.triggerReference,
            quantile(std::move(separatedRatios), settings.noiseRatioQuantile) *
                settings.quantileSafetyFactor);
        ++detection.quality.availableWindows;

        // Precompute active counts to reject a single impulse that remains
        // inside a sliding RMS for 0.2 seconds. O(N) for every window pair.
        std::vector<std::size_t> active(n + 1, 0);
        for (std::size_t i = 0; i < n; ++i) {
            active[i + 1] = active[i] +
                (std::abs(a[i] - noise.mean) >= settings.minimumAmplitudeRatio * noise.rms ? 1u : 0u);
        }
        std::size_t persistence = 0;
        for (std::size_t right = sta + lta; right <= n; ++right) {
            const double shortRms = energy.rms(right - sta, right);
            const double longRms = energy.rms(right - sta - lta, right - sta);
            const double ratio = shortRms / std::max(longRms, 0.1 * noise.rms);
            const bool hit = ratio >= diagnostic.calibratedThreshold &&
                shortRms >= settings.minimumAmplitudeRatio * noise.rms;
            persistence = hit ? persistence + 1 : 0;
            if (persistence < confirmation) continue;
            const std::size_t onSamples = active[right] - active[right - confirmation];
            if (static_cast<double>(onSamples) <
                settings.minimumActiveFraction * static_cast<double>(confirmation)) continue;
            const std::size_t first = right - persistence;
            diagnostic.detectedTime_s = record.time_s[first];
            diagnostic.confirmed = true;
            confirmed.push_back(diagnostic.detectedTime_s);
            break;
        }
        detection.diagnostics.push_back(diagnostic);
    }
    detection.quality.confirmedWindows = confirmed.size();
    detection.quality.reducedWindowCoverage =
        detection.quality.availableWindows < settings.windows.size();
    if (detection.quality.availableWindows == 0) {
        detection.quality.reason = "No STA/LTA window has enough stable-noise calibration history";
        return detection;
    }
    if (confirmed.empty()) {
        detection.quality.reason = "No window confirmed earthquake onset";
        return detection;
    }
    std::sort(confirmed.begin(), confirmed.end());
    // A single early, unsupported trigger must not conceal a later consensus.
    // Preserve its time as a diagnostic if no pair achieves agreement.
    std::size_t supporting = 0;
    double consensus = confirmed.front();
    for (double candidate : confirmed) {
        std::size_t current = 0;
        for (double time : confirmed)
            if (time >= candidate && time - candidate <= settings.onsetLookback_s) ++current;
        if (current > supporting) {
            supporting = current;
            consensus = candidate;
        }
        if (current >= 2) break;
    }
    detection.quality.supportingWindows = supporting;
    detection.firstConsensusTime_s = consensus;
    if (detection.quality.availableWindows == 1) {
        detection.quality.reason = "One calibrated window only: onset requires manual review";
    } else if (supporting < 2) {
        detection.quality.reason = "Insufficient agreement between independent STA/LTA windows";
    } else {
        detection.quality.accepted = true;
        detection.quality.reason = detection.quality.reducedWindowCoverage
            ? "Onset confirmed by two windows; third window unavailable"
            : "Onset confirmed by multiple independent STA/LTA windows";
    }
    return detection;
}

double refineOnset(const GroundMotionRecord& record, const NoiseModel& noise,
                   const GroundMotionProcessingSettings& settings, double trigger_s,
                   double dt) {
    const auto& time = record.time_s;
    const auto& a = record.recordedAcceleration_m_s2;
    const WindowEnergy energy(a, noise.mean);
    const auto at = std::lower_bound(time.begin(), time.end(), trigger_s);
    const std::size_t right = std::min(a.size(), static_cast<std::size_t>(at - time.begin()) + 1);
    const std::size_t lookback = countSamples(settings.onsetLookback_s, dt);
    const std::size_t small = std::max<std::size_t>(1, countSamples(settings.onsetRefinementWindow_s, dt));
    const std::size_t start = right > lookback ? right - lookback : 0;
    for (std::size_t i = std::max(start, small); i < right; ++i)
        if (energy.rms(i - small, i) >= settings.onsetAmplitudeRatio * noise.rms)
            return time[i - 1];
    return trigger_s;
}

std::vector<double> velocity(const std::vector<double>& times,
                             const std::vector<double>& a, double offset) {
    std::vector<double> values(times.size(), 0.0);
    for (std::size_t i = 1; i < times.size(); ++i) {
        const double h = times[i] - times[i - 1];
        values[i] = values[i - 1] +
            0.5 * h * ((a[i - 1] - offset) + (a[i] - offset));
    }
    return values;
}

// This is only a plateau-based *suspicion*, never proof of ADC clipping.
// A non-suspect result does not establish absence of clipping.
bool hasClippingPlateau(const std::vector<double>& a, double noiseRms,
                        const GroundMotionProcessingSettings& settings) {
    if (a.empty() || noiseRms <= 0) return false;
    const auto extrema = std::minmax_element(a.begin(), a.end());
    const double minVal = *extrema.first, maxVal = *extrema.second;
    const double peak = std::max(std::abs(minVal), std::abs(maxVal));
    if (peak < settings.clippingMinimumPeakToNoiseRatio * noiseRms) return false;
    const double tolerance = settings.clippingRelativeTolerance * peak;
    std::size_t atMin = 0, atMax = 0;
    for (double x : a) {
        atMin = std::abs(x - minVal) <= tolerance ? atMin + 1 : 0;
        atMax = std::abs(x - maxVal) <= tolerance ? atMax + 1 : 0;
        if (atMin >= settings.clippingMinPlateauSamples ||
            atMax >= settings.clippingMinPlateauSamples) return true;
    }
    return false;
}

double trendRatio(const std::vector<double>& a, std::size_t begin,
                  std::size_t end, double sd) {
    if (end - begin < 3 || !(sd > 0)) return std::numeric_limits<double>::infinity();
    const double meanTime = 0.5 * static_cast<double>(begin + end - 1);
    const double meanValue = stats(a, begin, end).mean;
    double cross = 0.0, variance = 0.0;
    for (std::size_t i = begin; i < end; ++i) {
        const double index = static_cast<double>(i) - meanTime;
        cross += index * (a[i] - meanValue);
        variance += index * index;
    }
    return std::abs(cross / variance) * static_cast<double>(end - begin - 1) / sd;
}

double rmsAbout(const std::vector<double>& a, std::size_t from,
                std::size_t to, double mean) {
    if (from >= to) return 0.0;
    double sq = 0.0;
    for (std::size_t i = from; i < to; ++i) {
        const double v = a[i] - mean;
        sq += v * v;
    }
    return std::sqrt(sq / static_cast<double>(to - from));
}

void evaluateBaseline(const GroundMotionRecord& record,
                      const GroundMotionProcessingSettings& settings,
                      const NoiseModel& noise, GroundMotionCorrectionResult& out,
                      double dt) {
    const auto& a = record.recordedAcceleration_m_s2;
    const auto& t = record.time_s;
    auto& quality = out.baselineQuality;
    if (!out.onsetQuality.accepted || !std::isfinite(out.onset_s) ||
        out.onset_s <= settings.baselineSafety_s) {
        quality.reason = "Onset is not sufficiently reliable for baseline selection";
        return;
    }
    const std::size_t block = countSamples(settings.stableBlock_s, dt);
    const std::size_t minimum = countSamples(settings.minimumNoise_s, dt);
    const double baselineCutoff = out.onset_s - settings.baselineSafety_s;
    const std::size_t allowed = static_cast<std::size_t>(
        std::upper_bound(t.begin(), t.end(), baselineCutoff) - t.begin());
    const std::size_t baselineStart = noise.start;
    std::size_t baselineEnd = baselineStart;
    for (std::size_t i = baselineStart; i + block <= allowed; i += block) {
        const auto sample = stats(a, i, i + block);
        const double ratio = sample.sd / noise.rms;
        if (!std::isfinite(ratio) || ratio > settings.stableBlockRmsFactor ||
            ratio < 1.0 / settings.stableBlockRmsFactor ||
            std::abs(sample.mean - noise.mean) >
                2.0 * settings.stableBlockRmsFactor * noise.rms) break;
        baselineEnd = i + block;
    }
    if (baselineEnd - baselineStart < minimum) {
        quality.reason = "Insufficient stable pre-event baseline";
        return;
    }
    out.baselineStart_s = t[baselineStart];
    out.baselineEnd_s = t[baselineEnd - 1];
    // Excluded initial samples might contain a true early event. Never silently
    // classify such a record as fully quality-assured.
    quality.initialSegmentExcluded = baselineStart > 0;
    const Stats baseline = stats(a, baselineStart, baselineEnd);
    out.baselineMean_m_s2 = baseline.mean;
    out.baselineRms_m_s2 = baseline.sd;
    quality.baselineTrendRatio = trendRatio(a, baselineStart, baselineEnd, baseline.sd);
    out.baselineTrendRatio = quality.baselineTrendRatio;
    const std::size_t half = baselineStart + (baselineEnd - baselineStart) / 2;
    const double sd1 = stats(a, baselineStart, half).sd;
    const double sd2 = stats(a, half, baselineEnd).sd;
    quality.baselineHalfRmsRatio = std::max(sd1, sd2) /
                                   std::max(std::min(sd1, sd2), 1e-30);
    quality.clippingSuspected = hasClippingPlateau(a, noise.rms, settings);
    out.clippingSuspected = quality.clippingSuspected;
    if (quality.clippingSuspected) {
        quality.reason = "Possible instrument clipping/peak plateau (not proven)";
        return;
    }
    if (quality.initialSegmentExcluded) {
        quality.reason = "Pre-event data excluded from start; early motion cannot be ruled out";
        return;
    }
    if (quality.baselineHalfRmsRatio > settings.maximumBaselineHalfRmsRatio ||
        quality.baselineTrendRatio > settings.maximumBaselineTrendRatio) {
        quality.reason = "Unstable pre-event variance or baseline trend";
        return;
    }

    // Provisional integration only. Never force the terminal velocity to zero.
    const auto preview = velocity(t, a, baseline.mean);
    out.terminalVelocity_m_s = preview.back();
    for (double v : preview)
        out.peakCorrectedVelocity_m_s = std::max(out.peakCorrectedVelocity_m_s, std::abs(v));
    const std::size_t tail = std::min(a.size(), countSamples(settings.tailWindow_s, dt));
    quality.tailQuiet = rmsAbout(a, a.size() - tail, a.size(), baseline.mean) <=
                         settings.tailQuietRmsRatio * noise.rms;
    out.tailQuiet = quality.tailQuiet;
    quality.velocityDriftAssessed = quality.tailQuiet;
    if (!quality.velocityDriftAssessed) {
        quality.reason = "Velocity drift unassessable: motion continues at record end";
        return; // Strict QC: never ACCEPT an incomplete velocity assessment.
    }
    if (quality.velocityDriftAssessed) {
        quality.velocityDriftPassed = out.peakCorrectedVelocity_m_s <= 1e-12 ||
            std::abs(out.terminalVelocity_m_s) <=
                settings.maximumTerminalVelocityRatio * out.peakCorrectedVelocity_m_s;
        if (!quality.velocityDriftPassed) {
            quality.reason = "Excessive residual velocity after a quiet tail";
            return;
        }
    }
    quality.accepted = true;
    quality.reason = "Baseline and assessable terminal-velocity checks passed";
}

} // namespace

static GroundMotionCorrectionResult processStandardGroundMotion(
    const GroundMotionRecord& record,
    const GroundMotionProcessingSettings& settings) {
    GroundMotionCorrectionResult result;
    const auto& t = record.time_s;
    const auto& a = record.recordedAcceleration_m_s2;
    if (t.size() < 2 || t.size() != a.size()) {
        result.status = CorrectionStatus::Rejected;
        result.reason = "Invalid or inconsistent ground-motion record";
        return result;
    }
    const double dt = t[1] - t[0];
    if (!(dt > 0.0) || !std::isfinite(dt)) {
        result.status = CorrectionStatus::Rejected;
        result.reason = "Invalid record sampling interval";
        return result;
    }
    result.recordDt_s = dt;
    for (std::size_t i = 0; i < t.size(); ++i) {
        if (!std::isfinite(t[i]) || !std::isfinite(a[i]) ||
            (i > 0 && std::abs((t[i] - t[i-1]) - dt) >
                           std::max(1e-9, 1e-4 * dt))) {
            result.status = CorrectionStatus::Rejected;
            result.reason = "Invalid, nonfinite, or irregular ground-motion sampling";
            return result;
        }
    }
    result.rawVelocity_m_s = velocity(t, a, 0.0);

    const NoiseModel initialNoise = learnNoise(a, dt, settings,
                                             settings.maximumNoiseLearning_s);
    if (!initialNoise.valid) {
        result.reason = "Pass 1 noise learning: " + initialNoise.reason;
        result.baselineQuality.reason = "Not evaluated: onset quality insufficient";
        result.onsetQuality.reason = result.reason;
        return result;
    }
    result.initialNoiseStart_s = t[initialNoise.start];
    result.initialNoiseEnd_s = t[initialNoise.end - 1];
    // Retain pass-1 diagnostics even when no onset can be confirmed.
    result.noiseStart_s = result.initialNoiseStart_s;
    result.noiseEnd_s = result.initialNoiseEnd_s;
    result.noiseRms_m_s2 = initialNoise.rms;
    Detection pass1 = detectOnset(record, initialNoise, settings, dt);
    result.triggers = pass1.diagnostics;
    result.onsetQuality = pass1.quality;
    // Keep provisional onset even if only one window is usable; review manually.
    if (std::isfinite(pass1.firstConsensusTime_s))
        result.onsetQuality.firstPassOnset_s =
            refineOnset(record, initialNoise, settings,
                        pass1.firstConsensusTime_s, dt);
    if (!pass1.quality.accepted) {
        result.reason = "Pass 1 onset: " + pass1.quality.reason;
        result.baselineQuality.reason = "Not evaluated: onset quality insufficient";
        return result;
    }
    const double firstOnset = result.onsetQuality.firstPassOnset_s;

    // Use the first-pass onset only to set a conservative upper bound.
    // Pass 2 must re-learn stable blocks; it cannot silently reuse event samples.
    const double beforeEvent = firstOnset - settings.baselineSafety_s;
    if (beforeEvent < settings.minimumNoise_s) {
        result.reason = "No reliable pre-event region before provisional onset";
        result.baselineQuality.reason = "Not evaluated: onset quality insufficient";
        result.onsetQuality.accepted = false;
        result.onsetQuality.reason = result.reason;
        return result;
    }
    const NoiseModel refinedNoise = learnNoise(a, dt, settings, beforeEvent);
    if (!refinedNoise.valid) {
        result.reason = "Pass 2 noise learning: " + refinedNoise.reason;
        result.baselineQuality.reason = "Not evaluated: onset quality insufficient";
        result.onsetQuality.accepted = false;
        result.onsetQuality.reason = result.reason;
        return result;
    }
    result.noiseStart_s = t[refinedNoise.start];
    result.noiseEnd_s = t[refinedNoise.end - 1];
    result.noiseRms_m_s2 = refinedNoise.rms;
    Detection pass2 = detectOnset(record, refinedNoise, settings, dt);
    result.triggers = pass2.diagnostics;
    result.onsetQuality = pass2.quality;
    result.onsetQuality.firstPassOnset_s = firstOnset;
    result.onsetQuality.secondPassCompleted = true;
    if (std::isfinite(pass2.firstConsensusTime_s))
        result.onsetQuality.secondPassOnset_s =
            refineOnset(record, refinedNoise, settings,
                        pass2.firstConsensusTime_s, dt);
    if (!pass2.quality.accepted) {
        result.reason = "Pass 2 onset: " + pass2.quality.reason;
        result.baselineQuality.reason = "Not evaluated: onset quality insufficient";
        return result;
    }
    const double secondOnset = result.onsetQuality.secondPassOnset_s;
    if (std::abs(firstOnset - secondOnset) > settings.onsetLookback_s) {
        result.onsetQuality.accepted = false;
        result.onsetQuality.reason = "Onset changed excessively between noise-learning passes";
        result.reason = result.onsetQuality.reason;
        result.baselineQuality.reason = "Not evaluated: onset quality insufficient";
        return result;
    }
    result.onset_s = secondOnset;
    evaluateBaseline(record, settings, refinedNoise, result, dt);
    if (!result.baselineQuality.accepted) {
        result.reason = "Baseline QC: " + result.baselineQuality.reason;
        return result;
    }
    result.correctedAcceleration_m_s2.reserve(a.size());
    for (double x : a) result.correctedAcceleration_m_s2.push_back(x - result.baselineMean_m_s2);
    result.correctedVelocity_m_s = velocity(t, a, result.baselineMean_m_s2);
    result.correctionApplied = true;
    result.baselineMethod = "pre_event_mean";
    result.accelerationQcPassed = true;
    result.integrationQcPassed = true;
    result.status = CorrectionStatus::Accepted;
    result.reason = "Two-pass onset and baseline quality accepted; no automatic filter or velocity endpoint constraint";
    return result;
}


namespace {
// Conservative quiet-prefix estimate. Short-window detection is NEVER used
// when the earliest blocks already show developing seismic motion.
double shortQuietPrefix(const GroundMotionRecord& record,
                        const GroundMotionProcessingSettings& s, double dt) {
    const auto& a = record.recordedAcceleration_m_s2;
    const std::size_t block = countSamples(s.shortBlock_s, dt);
    const std::size_t seeds = std::max<std::size_t>(4, s.noiseSeedBlocks);
    if (block < 4 || a.size() < (seeds + 2) * block) return 0.0;
    std::vector<double> noiseLevels;
    std::vector<double> noiseMeans;
    for (std::size_t j = 0; j < seeds; ++j) {
        const auto z = stats(a, j * block, (j + 1) * block);
        noiseLevels.push_back(z.sd);
        noiseMeans.push_back(z.mean);
    }
    const double ref = median(noiseLevels);
    const double refMean = median(noiseMeans);
    if (!(ref > 1e-12) || !std::isfinite(ref)) return 0.0;
    for (std::size_t j = 0; j < seeds; ++j) {
        if (noiseLevels[j] < 0.5 * ref || noiseLevels[j] > 2.0 * ref ||
            std::abs(noiseMeans[j] - refMean) > 3.0 * ref) return 0.0;
    }
    std::size_t end = seeds * block;
    for (std::size_t i = end; i + block <= a.size(); i += block) {
        const auto z = stats(a, i, i + block);
        if (z.sd > s.shortQuietContrast * ref ||
            std::abs(z.mean - refMean) > s.shortQuietContrast * ref) break;
        end = i + block;
    }
    // No measurable onset in the record: do not pretend we learned an event.
    if (end + block > a.size()) return 0.0;
    return static_cast<double>(end) * dt;
}

GroundMotionProcessingSettings adaptShortSettings(
        const GroundMotionProcessingSettings& s, double quiet_s, double dt) {
    auto shortS = s;
    shortS.stableBlock_s = s.shortBlock_s;
    shortS.noiseSeedBlocks = std::max<std::size_t>(4, s.noiseSeedBlocks);
    shortS.minimumNoise_s = std::max(s.shortMinimumQuiet_s,
                                    shortS.stableBlock_s * shortS.noiseSeedBlocks);
    shortS.maximumNoiseLearning_s = std::min(s.maximumNoiseLearning_s, quiet_s);
    shortS.maximumInitialSkip_s = 0.0;
    shortS.baselineSafety_s = std::min(s.baselineSafety_s, std::max(0.20, 5.0 * dt));
    shortS.onsetLookback_s = std::min(s.onsetLookback_s, 0.6);
    shortS.confirmation_s = std::min(s.confirmation_s, std::max(0.05, 3.0 * dt));
    shortS.onsetRefinementWindow_s = std::min(s.onsetRefinementWindow_s,
                                             std::max(0.02, 2.0 * dt));
    const double maximumLta = std::min(s.shortMaxLta_s,
         quiet_s / (static_cast<double>(s.minimumCalibrationIndependentWindows) + 2.0));
    if (maximumLta <= 4.0 * dt) return shortS; // Core will report short calibration failure.
    shortS.windows.clear();
    for (double scale : {0.55, 0.75, 1.0}) {
        const double lta = std::max(4.0 * dt, maximumLta * scale);
        const double sta = std::max(dt, lta * 0.25);
        shortS.windows.push_back({sta, lta});
    }
    return shortS;
}

// A suspiciously flat extremum is an ADC-clipping clue, not proof of clipping.
bool suspiciousClipping(const std::vector<double>& a,
                        const GroundMotionProcessingSettings& s) {
    const auto extrema = std::minmax_element(a.begin(), a.end());
    if (extrema.first == a.end()) return false;
    const double magnitude = std::max(std::abs(*extrema.first), std::abs(*extrema.second));
    if (!(magnitude > 1e-12)) return false;
    return hasClippingPlateau(a,
        magnitude / (2.0 * s.clippingMinimumPeakToNoiseRatio), s);
}

// Preprocessed inputs have NO inferred pre-event mean. Preserve original a(t).
GroundMotionCorrectionResult checkVerifiedPreprocessed(
    const GroundMotionRecord& record, const GroundMotionProcessingSettings& s,
    GroundMotionCorrectionResult result) {
    const auto& a = record.recordedAcceleration_m_s2;
    const auto& t = record.time_s;
    const auto& v = result.rawVelocity_m_s;
    result.processingMode = "verified_preprocessed";
    result.baselineMethod = "none";
    result.sourcePreprocessedVerified = true; // Explicit file-specific declaration.
    if (a.size() < 3 || v.size() != a.size()) {
        result.status = CorrectionStatus::Rejected;
        result.reason = "Malformed preprocessed waveform";
        return result;
    }
    result.clippingSuspected = suspiciousClipping(a, s);
    result.baselineQuality.clippingSuspected = result.clippingSuspected;
    const double dt = t[1] - t[0];
    const std::size_t tailN = std::max<std::size_t>(2,
        std::min(a.size(), countSamples(s.tailWindow_s, dt)));
    const std::size_t start = a.size() - tailN;
    const double tailRms = rmsAbout(a, start, a.size(), 0.0);
    const std::size_t block = std::max<std::size_t>(2, countSamples(1.0, dt));
    double peakWindowRms = 0.0;
    for (std::size_t i = 0; i < a.size(); i += block)
        peakWindowRms = std::max(peakWindowRms,
            rmsAbout(a, i, std::min(i + block, a.size()), 0.0));
    result.tailAccelerationRmsFraction =
        peakWindowRms > 0.0 ? tailRms / peakWindowRms :
            std::numeric_limits<double>::infinity();
    result.accelerationQcPassed = !result.clippingSuspected &&
        peakWindowRms > 1e-12 && std::isfinite(result.tailAccelerationRmsFraction) &&
        result.tailAccelerationRmsFraction <= s.fallbackMaxTailAccelerationRmsFraction;
    if (!result.accelerationQcPassed) {
        result.reason = result.clippingSuspected
            ? "Early-event acceleration QC: clipping plateau suspected"
            : "Early-event acceleration QC: record tail remains too energetic or signal degenerate";
        result.baselineQuality.reason = result.reason;
        return result;
    }
    result.terminalVelocity_m_s = v.back();
    for (double value : v) {
        if (!std::isfinite(value)) {
            result.status = CorrectionStatus::Rejected;
            result.reason = "Nonfinite integrated velocity";
            return result;
        }
        result.peakCorrectedVelocity_m_s = std::max(result.peakCorrectedVelocity_m_s,
                                                   std::abs(value));
    }
    const double peak = result.peakCorrectedVelocity_m_s;
    if (peak <= 1e-12) {
        result.reason = "Early-event velocity QC: degenerate input velocity";
        return result;
    }
    result.terminalVelocityRatio = std::abs(v.back()) / peak;
    result.tailVelocityChangeRatio = std::abs(v.back() - v[start]) / peak;
    // Dimensionless linear trend over tail, normalized by peak velocity.
    const double meanT = 0.5 * (t[start] + t.back());
    double sumT = 0.0, sumV = 0.0;
    for (std::size_t i = start; i < v.size(); ++i) {
        sumT += (t[i] - meanT) * (t[i] - meanT);
        sumV += (t[i] - meanT) * v[i];
    }
    const double slope = sumT > 0.0 ? sumV / sumT : 0.0;
    result.tailVelocityTrendRatio = std::abs(slope) * (t.back() - t[start]) / peak;
    result.integrationQcPassed =
        std::isfinite(result.terminalVelocityRatio) &&
        result.terminalVelocityRatio <= s.fallbackMaxTerminalVelocityRatio &&
        result.tailVelocityChangeRatio <= s.fallbackMaxTailVelocityChangeRatio &&
        result.tailVelocityTrendRatio <= s.fallbackMaxTailVelocityTrendRatio;
    result.baselineQuality.velocityDriftAssessed = true;
    result.baselineQuality.velocityDriftPassed = result.integrationQcPassed;
    result.baselineQuality.tailQuiet = true; // Relative to peak-window RMS, NOT pre-event noise.
    result.tailQuiet = true;
    if (!result.integrationQcPassed) {
        result.reason = "Early-event velocity QC: terminal residual, tail change or tail trend too high";
        result.baselineQuality.reason = result.reason;
        return result;
    }
    result.baselineQuality.reason = "Baseline NOT re-estimated; preprocessed provenance declared";
    result.onsetQuality.reason = "Onset not required for a verified preprocessed input";
    result.reason = "Preprocessed source matched; acceleration and velocity QC passed; no automatic baseline/filter";
    result.status = CorrectionStatus::Accepted;
    // Leave corrected... arrays EMPTY. Use the immutable raw acceleration and
    // its trapezoidal integral through the accepted-data path.
    return result;
}
} // namespace

// Common numerical input validation must precede any method selection.
// Lack of pre-event samples is not a numerical data error.
GroundMotionCorrectionResult preflightGroundMotion(const GroundMotionRecord& record) {
    GroundMotionCorrectionResult out;
    const auto& t = record.time_s;
    const auto& a = record.recordedAcceleration_m_s2;
    if (t.size() < 2 || t.size() != a.size()) {
        out.status = CorrectionStatus::Rejected;
        out.reason = "Invalid or inconsistent ground-motion record";
        return out;
    }
    const double dt = t[1] - t[0];
    if (!(dt > 0.0) || !std::isfinite(dt) || !std::isfinite(t[0]) ||
        std::abs(t[0]) > 1e-9) {
        out.status = CorrectionStatus::Rejected;
        out.reason = "Invalid ground-motion time origin or sample spacing";
        return out;
    }
    for (std::size_t i = 0; i < t.size(); ++i) {
        if (!std::isfinite(t[i]) || !std::isfinite(a[i]) ||
            (i && std::abs((t[i]-t[i-1])-dt) > std::max(1e-9,1e-4*dt))) {
            out.status = CorrectionStatus::Rejected;
            out.reason = "Invalid, nonfinite, or irregular ground-motion sampling";
            return out;
        }
    }
    out.recordDt_s = dt;
    out.rawVelocity_m_s = velocity(t, a, 0.0);
    for (double v : out.rawVelocity_m_s) {
        if (!std::isfinite(v)) {
            out.status = CorrectionStatus::Rejected;
            out.reason = "Nonfinite ground-motion integrated velocity";
            return out;
        }
    }
    return out;
}

GroundMotionCorrectionResult processGroundMotion(
    const GroundMotionRecord& record,
    const GroundMotionProcessingSettings& settings,
    const std::string& sourcePath) {
    GroundMotionCorrectionResult preliminary = preflightGroundMotion(record);
    if (preliminary.status == CorrectionStatus::Rejected) return preliminary;
    const double dt = preliminary.recordDt_s;
    const std::string name = std::filesystem::path(sourcePath).filename().string();
    const bool declaredSource = settings.enableVerifiedPreprocessedFallback &&
        !name.empty() && name == settings.verifiedPreprocessedFile;
    if (declaredSource) {
        preliminary.sourceProvider = settings.verifiedPreprocessedProvider;
        preliminary.sourceRecordId = settings.verifiedPreprocessedRecordId;
        preliminary.sourceComponent = settings.verifiedPreprocessedComponent;
        preliminary.sourceProcessingStatus = settings.verifiedPreprocessedProcessingStatus;
        preliminary.sourceExpectedSha256 = settings.verifiedPreprocessedSha256;
        preliminary.sourceObservedSha256 = sha256File(sourcePath);
        preliminary.sourceHashMatched =
            preliminary.sourceObservedSha256 == preliminary.sourceExpectedSha256;
        // File equality is not independent proof of the provider's processing.
        preliminary.sourceProvenanceStatus = preliminary.sourceHashMatched
            ? "approved_local_reference_match_provider_metadata_declared"
            : "reference_sha256_mismatch";
        double pga = 0.0;
        for (double a : record.recordedAcceleration_m_s2)
            pga = std::max(pga, std::abs(a));
        const bool auxiliaryMatch = settings.verifiedPreprocessedReferenceApproved &&
            record.time_s.size() == settings.verifiedPreprocessedSamples &&
            std::abs(pga - settings.verifiedPreprocessedPeak_m_s2) <=
                1e-6 * std::max(1.0,settings.verifiedPreprocessedPeak_m_s2);
        if (!preliminary.sourceHashMatched || !auxiliaryMatch) {
            preliminary.processingMode = "source_integrity_failed";
            preliminary.reason = "Configured preprocessed source differs from approved SHA-256/sample/PGA reference";
            preliminary.fallbackReason = preliminary.reason;
            return preliminary; // REVIEW_REQUIRED; NEVER try STA/LTA to bypass tampering.
        }
        preliminary.sourcePreprocessedVerified = true;
    }

    preliminary.quietPrefix_s = shortQuietPrefix(record, settings, dt);
    if (suspiciousClipping(record.recordedAcceleration_m_s2, settings)) {
        preliminary.processingMode = "preflight_qc_failed";
        preliminary.clippingSuspected = true;
        preliminary.baselineQuality.clippingSuspected = true;
        preliminary.reason = "Common preflight QC: possible clipping plateau";
        return preliminary;
    }

    // Respect a reviewed, byte-matched preprocessed waveform without changing
    // its acceleration, even if the record happens to include a quiet prefix.
    if (declaredSource) {
        preliminary.preflightSelectionReason =
            "Approved file SHA-256 matched; keep original processed accelerations";
        return checkVerifiedPreprocessed(record, settings, std::move(preliminary));
    }

    const std::size_t minIndependent = settings.minimumCalibrationIndependentWindows;
    std::vector<double> required;
    for (const auto& w : settings.windows)
        required.push_back(w.shortWindow_s +
                           static_cast<double>(minIndependent)*w.longWindow_s);
    std::sort(required.begin(), required.end());
    // Two independently calibrated STA/LTA pairs, plus pass-2 safety gap.
    const double longQuietRequired = std::max(settings.minimumNoise_s,
                                             required.at(1)) + settings.baselineSafety_s;
    if (preliminary.quietPrefix_s >= longQuietRequired) {
        auto standard = processStandardGroundMotion(record, settings);
        standard.processingMode = "standard_sta_lta";
        standard.quietPrefix_s = preliminary.quietPrefix_s;
        standard.preflightSelectionReason = "Quiet prefix supports two standard STA/LTA calibrations";
        return standard; // A QC failure is NEVER bypassed by another mode.
    }
    if (settings.enableShortAdaptive &&
        preliminary.quietPrefix_s >= settings.shortMinimumQuiet_s) {
        const auto adjusted = adaptShortSettings(settings, preliminary.quietPrefix_s, dt);
        auto result = processStandardGroundMotion(record, adjusted);
        result.processingMode = "short_sta_lta";
        result.quietPrefix_s = preliminary.quietPrefix_s;
        result.preflightSelectionReason =
            "Quiet prefix too short for standard two-window calibration; short-window mode selected";
        return result;
    }
    preliminary.processingMode = "unverified_early_event";
    preliminary.preflightSelectionReason =
        "No reliably measurable pre-event noise and no approved byte-matched source";
    preliminary.reason = "Early-event/noise onset uncalibratable: source review required";
    return preliminary;
}

// Automatic FEM duration: largest FULL FEM step not beyond the recording end.
// The user is informed about the unused fraction; no extrapolation is permitted.
double deriveFemDurationFromRecord(const GroundMotionRecord& record, double femDt_s) {
    if (!(femDt_s > 0.0) || !std::isfinite(femDt_s)) {
        throw std::runtime_error("FEM time step must be finite and positive");
    }
    if (record.time_s.size() < 2 || record.time_s.size() != record.recordedAcceleration_m_s2.size() ||
        !std::isfinite(record.time_s.front()) || !std::isfinite(record.time_s.back()) ||
        std::abs(record.time_s.front()) > 1e-9 || record.time_s.back() <= 0.0) {
        throw std::runtime_error("FEM duration requires a valid ground-motion record starting at 0 s");
    }
    const double last = record.time_s.back();
    const double nominalSteps = last / femDt_s;
    if (!std::isfinite(nominalSteps) || nominalSteps < 1.0 || nominalSteps > 10000000.0) {
        throw std::runtime_error("Automatic FEM duration exceeds supported step range");
    }
    double steps = std::floor(nominalSteps);
    // Accept a decimal endpoint that differs from a nominal grid point by
    // only floating-point representation error, not a substantial fraction of dt.
    const double closest = std::round(nominalSteps);
    if (std::abs(closest * femDt_s - last) <=
        8.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, last)) {
        steps = closest;
    }
    if (!(steps >= 1.0)) throw std::runtime_error("Ground-motion record is shorter than one FEM step");
    return steps * femDt_s;
}

// O(Nrecord + Nfem) streaming linear interpolation of the already integrated
// corrected OUTCROP velocity. Original samples remain unchanged.
FemVelocityHistory interpolateCorrectedVelocityToFem(
    const GroundMotionRecord& record,
    const GroundMotionCorrectionResult& result,
    double femDt_s,
    double analysisDuration_s) {
    if (result.status != CorrectionStatus::Accepted ||
        (result.correctionApplied &&
         (!result.onsetQuality.accepted || !result.baselineQuality.accepted)) ||
        (!result.correctionApplied &&
         !(result.sourcePreprocessedVerified && result.accelerationQcPassed &&
           result.integrationQcPassed))) {
        throw std::runtime_error("Cannot interpolate unaccepted ground-motion correction");
    }
    const auto& t = record.time_s;
    const auto& v = result.correctionApplied ? result.correctedVelocity_m_s
                                             : result.rawVelocity_m_s;
    if (t.size() < 2 || v.size() != t.size() ||
        record.recordedAcceleration_m_s2.size() != t.size()) {
        throw std::runtime_error("Ground-motion interpolation requires consistent time and velocity vectors");
    }
    const double maximumDuration = deriveFemDurationFromRecord(record, femDt_s);
    const double tolerance = 8.0 * std::numeric_limits<double>::epsilon() *
                             std::max(1.0, t.back());
    if (!std::isfinite(analysisDuration_s) || analysisDuration_s <= 0.0 ||
        analysisDuration_s > maximumDuration + tolerance) {
        throw std::runtime_error("Requested FEM duration is outside the recorded time range");
    }
    const double approximateSteps = analysisDuration_s / femDt_s;
    const double roundedSteps = std::round(approximateSteps);
    if (roundedSteps < 1.0 || roundedSteps > 10000000.0 ||
        std::abs(approximateSteps - roundedSteps) >
          1e-9 * std::max(1.0, roundedSteps)) {
        throw std::runtime_error("FEM duration must contain an integer number of time steps");
    }
    const auto nSteps = static_cast<std::size_t>(roundedSteps);
    FemVelocityHistory out;
    out.time_s.reserve(nSteps + 1);
    out.velocity_m_s.reserve(nSteps + 1);
    out.duration_s = static_cast<double>(nSteps) * femDt_s;
    out.omittedTail_s = std::max(0.0, t.back() - out.duration_s);
    std::size_t cursor = 0;
    for (std::size_t i = 0; i <= nSteps; ++i) {
        const double query = static_cast<double>(i) * femDt_s;
        if (query > t.back() + tolerance || query < t.front() - tolerance)
            throw std::runtime_error("FEM interpolation would extrapolate ground motion");
        while (cursor + 1 < t.size() && t[cursor + 1] < query) ++cursor;
        double sample = 0.0;
        if (query >= t.back() - tolerance) {
            sample = v.back();  // Exact endpoint, up to floating-point roundoff.
        } else {
            if (cursor + 1 >= t.size() || t[cursor + 1] <= t[cursor])
                throw std::runtime_error("Invalid interpolation interval");
            const double fraction = (query - t[cursor]) / (t[cursor + 1] - t[cursor]);
            if (fraction < -1e-12 || fraction > 1.0 + 1e-12)
                throw std::runtime_error("Interpolation would leave a recorded sample interval");
            sample = v[cursor] + fraction * (v[cursor + 1] - v[cursor]);
        }
        if (!std::isfinite(sample)) throw std::runtime_error("Nonfinite interpolated FEM velocity");
        out.time_s.push_back(query);
        out.velocity_m_s.push_back(sample);
    }
    return out;
}