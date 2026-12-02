#include "GroundMotionRecord.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

// Read a ground-motion acceleration record exactly once and validate each sample.
GroundMotionRecord readGroundMotionCsv(const std::string& path) {
    std::ifstream file(path);
    if (!file) {
        throw std::runtime_error("Cannot open ground-motion CSV: " + path);
    }

    std::string line;
    if (!std::getline(file, line)) {
        throw std::runtime_error("Empty ground-motion CSV: " + path);
    }
    if (!line.empty() && line.back() == '\r') line.pop_back();
    // Strip an optional UTF-8 BOM written by spreadsheet applications.
    if (line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
    if (line != "time_s,acceleration_m_s2") {
        throw std::runtime_error("Unexpected ground-motion CSV header: " + line);
    }

    GroundMotionRecord record;
    std::size_t lineNumber = 1;
    while (std::getline(file, line)) {
        ++lineNumber;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;

        std::stringstream fields(line);
        std::string timeText, accelerationText, extra;
        if (!std::getline(fields, timeText, ',') ||
            !std::getline(fields, accelerationText, ',') ||
            std::getline(fields, extra, ',') ||
            timeText.empty() || accelerationText.empty() || line.back() == ',') {
            throw std::runtime_error("Invalid ground-motion CSV fields at line " + std::to_string(lineNumber));
        }

        std::size_t timeUsed = 0, accelerationUsed = 0;
        double time = 0.0, acceleration = 0.0;
        try {
            time = std::stod(timeText, &timeUsed);
            acceleration = std::stod(accelerationText, &accelerationUsed);
        } catch (const std::exception&) {
            throw std::runtime_error("Invalid ground-motion number at line " + std::to_string(lineNumber));
        }
        if (timeUsed != timeText.size() || accelerationUsed != accelerationText.size() ||
            !std::isfinite(time) || !std::isfinite(acceleration) || time < 0.0) {
            throw std::runtime_error("Invalid ground-motion value at line " + std::to_string(lineNumber));
        }
        if (!record.time_s.empty() && time <= record.time_s.back()) {
            throw std::runtime_error("Ground-motion times must strictly increase at line " + std::to_string(lineNumber));
        }
        record.time_s.push_back(time);
        record.recordedAcceleration_m_s2.push_back(acceleration);
    }

    if (file.bad()) {
        throw std::runtime_error("Error reading ground-motion CSV: " + path);
    }
    if (record.time_s.size() < 2) {
        throw std::runtime_error("Ground-motion CSV must contain at least two samples");
    }
    return record;
}