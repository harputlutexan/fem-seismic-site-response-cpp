#ifndef ANALYSIS_INPUT_VALIDATION_HPP
#define ANALYSIS_INPUT_VALIDATION_HPP

#include "GroundMotionRecord.hpp"
#include "ProjectConfig.hpp"

// Check whether the observed record covers the complete FEM time window.
// No signal modification, resampling, or extrapolation is performed.
void validateGroundMotionCoverage(const GroundMotionRecord& motion,
                                  const TimeIntegrationSettings& time);

// Check the record's OWN sample spacing, independently of the FEM time step.
// Reject missing or irregularly spaced samples; do not resample the record.
void validateGroundMotionSampling(const GroundMotionRecord& motion);

#endif  // ANALYSIS_INPUT_VALIDATION_HPP