#ifndef GROUND_MOTION_RECORD_HPP
#define GROUND_MOTION_RECORD_HPP

#include <string>
#include <vector>

// Store the original, unprocessed time and acceleration samples in SI units.
// These are measured input samples, NOT Newmark nodal accelerations.
struct GroundMotionRecord {
    std::vector<double> time_s;
    std::vector<double> recordedAcceleration_m_s2;
};

// Read a two-column CSV: time_s,acceleration_m_s2.
// Only loading and validation are performed. No baseline correction or integration.
GroundMotionRecord readGroundMotionCsv(const std::string& path);

#endif  // GROUND_MOTION_RECORD_HPP