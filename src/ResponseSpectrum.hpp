#ifndef RESPONSE_SPECTRUM_HPP
#define RESPONSE_SPECTRUM_HPP

#include "ProjectConfig.hpp"

#include <cstddef>
#include <iosfwd>
#include <vector>

// Spectra are computed from the FEM *surface* acceleration (horizontal m/s^2).
// Every oscillator is independent; no SDOF time histories are retained.
struct ResponseSpectrumRow {
    double period_s = 0.0;
    double dampingRatio = 0.0;
    double sd_m = 0.0;              // max |relative displacement|
    double sv_m_s = 0.0;            // max |relative velocity| (not pseudo-velocity)
    double saAbsolute_m_s2 = 0.0;   // max |relative acceleration + ground acceleration|
    double psa_m_s2 = 0.0;          // omega^2 * Sd
    double psv_m_s = 0.0;           // omega * Sd
};

// Sampling and numerical solver settings come from the existing input.csv.
// Newmark beta/gamma and dt are shared with the FEM solver, never duplicated here.
std::vector<double> makeSpectrumPeriods(const ResponseSpectrumSettings& settings);
std::vector<ResponseSpectrumRow> calculateResponseSpectrum(
    const std::vector<double>& surfaceAcceleration_m_s2,
    double femTimeStep_s,
    const ResponseSpectrumSettings& settings);

// Caller is responsible for opening a temporary file and publishing it atomically.
void writeResponseSpectrumCsv(std::ostream& out,
                              const std::vector<ResponseSpectrumRow>& spectrum);

// Dependency-free SVG chart of absolute spectral acceleration versus period.
// One curve per damping ratio; logarithmic T axis. No SDOF state histories.
void writeResponseSpectrumSvg(std::ostream& out,
                              const std::vector<ResponseSpectrumRow>& spectrum);

#endif