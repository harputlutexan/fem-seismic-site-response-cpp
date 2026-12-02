#include "ResponseSpectrum.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <ostream>
#include <stdexcept>

namespace {
constexpr double pi = 3.14159265358979323846264338327950288;

void validateSpectrumSettings(const ResponseSpectrumSettings& settings) {
    if (!std::isfinite(settings.periodMin_s) || settings.periodMin_s <= 0.0 ||
        !std::isfinite(settings.periodMax_s) ||
        settings.periodMax_s <= settings.periodMin_s ||
        settings.periodCount < 2 || settings.periodCount > 10000 ||
        (settings.periodSpacing != "log" && settings.periodSpacing != "linear") ||
        settings.dampingRatios.empty() || settings.dampingRatios.size() > 32 ||
        settings.dampingRatios.size() * settings.periodCount > 20000) {
        throw std::runtime_error("Response spectrum: invalid sampling settings");
    }
    double previous = -1.0;
    for (double damping : settings.dampingRatios) {
        if (!std::isfinite(damping) || damping < 0.0 || damping >= 1.0 ||
            damping <= previous) {
            throw std::runtime_error("Response spectrum: damping ratios must be ascending, unique, in [0,1)");
        }
        previous = damping;
    }
}
} // namespace

std::vector<double> makeSpectrumPeriods(const ResponseSpectrumSettings& settings) {
    validateSpectrumSettings(settings);
    std::vector<double> periods;
    periods.reserve(settings.periodCount);
    const bool logarithmic = settings.periodSpacing == "log";
    const double lo = logarithmic ? std::log(settings.periodMin_s) : settings.periodMin_s;
    const double hi = logarithmic ? std::log(settings.periodMax_s) : settings.periodMax_s;
    for (std::size_t i = 0; i < settings.periodCount; ++i) {
        const double fraction = static_cast<double>(i) / (settings.periodCount - 1);
        const double period = logarithmic ? std::exp(lo + fraction * (hi-lo))
                                          : lo + fraction * (hi-lo);
        if (!std::isfinite(period) || period <= 0.0 ||
            (!periods.empty() && period <= periods.back())) {
            throw std::runtime_error("Response spectrum: invalid period grid");
        }
        periods.push_back(period);
    }
    // Exact endpoints avoid surprises when comparing against a configured range.
    periods.front() = settings.periodMin_s;
    periods.back() = settings.periodMax_s;
    return periods;
}

std::vector<ResponseSpectrumRow> calculateResponseSpectrum(
    const std::vector<double>& surfaceAcceleration_m_s2,
    double femTimeStep_s,
    const ResponseSpectrumSettings& settings) {
    const auto periods = makeSpectrumPeriods(settings);
    if (surfaceAcceleration_m_s2.size() < 2 ||
        !std::isfinite(femTimeStep_s) || femTimeStep_s <= 0.0) {
        throw std::runtime_error("Response spectrum: invalid FEM acceleration history/time step");
    }
    for (double ag : surfaceAcceleration_m_s2) {
        if (!std::isfinite(ag)) {
            throw std::runtime_error("Response spectrum: nonfinite FEM acceleration sample");
        }
    }
    // Same numerical parameters used in the FEM Newmark solver.
    constexpr double beta = NewmarkAverageAcceleration::beta;
    constexpr double gamma = NewmarkAverageAcceleration::gamma;
    static_assert(beta == 0.25 && gamma == 0.50,
                  "Spectrum uses Newmark average-acceleration method");
    const double dt = femTimeStep_s;
    const double dt2 = dt * dt;
    if (!std::isfinite(dt2) || dt2 <= 0.0) {
        throw std::runtime_error("Response spectrum: time step outside numerical range");
    }

    std::vector<ResponseSpectrumRow> rows;
    rows.reserve(periods.size() * settings.dampingRatios.size());
    for (double period : periods) {
        const double omega = 2.0 * pi / period;
        const double stiffness = omega * omega; // unit oscillator mass m=1
        for (double xi : settings.dampingRatios) {
            const double viscous = 2.0 * xi * omega;
            const double denominator = 1.0 + gamma * dt * viscous + beta * dt2 * stiffness;
            if (!std::isfinite(stiffness) || !std::isfinite(denominator) ||
                denominator <= 0.0) {
                throw std::runtime_error("Response spectrum: invalid oscillator coefficients");
            }
            // Relative displacement and relative velocity start at rest.
            // Initial relative acceleration follows the physical SDOF equation.
            double u = 0.0;
            double v = 0.0;
            double a = -surfaceAcceleration_m_s2.front();
            double sd = 0.0;
            double sv = 0.0;
            double saAbs = std::abs(a + surfaceAcceleration_m_s2.front());
            for (std::size_t n = 1; n < surfaceAcceleration_m_s2.size(); ++n) {
                const double uPred = u + dt * v + dt2 * (0.5 - beta) * a;
                const double vPred = v + dt * (1.0 - gamma) * a;
                const double ag = surfaceAcceleration_m_s2[n];
                const double aNext = (-ag - viscous*vPred - stiffness*uPred) / denominator;
                u = uPred + beta*dt2*aNext;
                v = vPred + gamma*dt*aNext;
                a = aNext;
                if (!std::isfinite(u) || !std::isfinite(v) || !std::isfinite(a)) {
                    throw std::runtime_error("Response spectrum: nonfinite oscillator response");
                }
                sd = std::max(sd, std::abs(u));
                sv = std::max(sv, std::abs(v));
                saAbs = std::max(saAbs, std::abs(a + ag));
            }
            const double psa = stiffness * sd;
            const double psv = omega * sd;
            if (!std::isfinite(psa) || !std::isfinite(psv)) {
                throw std::runtime_error("Response spectrum: nonfinite spectral peak");
            }
            rows.push_back({period, xi, sd, sv, saAbs, psa, psv});
        }
    }
    return rows;
}

void writeResponseSpectrumCsv(std::ostream& out,
                              const std::vector<ResponseSpectrumRow>& spectrum) {
    if (spectrum.empty()) throw std::runtime_error("Response spectrum: empty output");
    out << "period_s,damping_ratio,sd_m,sv_m_s,sa_abs_m_s2,psa_m_s2,psv_m_s\n"
        << std::setprecision(17);
    for (const auto& row : spectrum) {
        out << row.period_s << ',' << row.dampingRatio << ',' << row.sd_m << ','
            << row.sv_m_s << ',' << row.saAbsolute_m_s2 << ','
            << row.psa_m_s2 << ',' << row.psv_m_s << '\n';
    }
    if (!out) throw std::runtime_error("Response spectrum: CSV write failed");
}


// Standalone browser-viewable chart. The input is the period-major sequence
// returned by calculateResponseSpectrum(): [T1: xi1..xiN, T2: xi1..xiN, ...].
void writeResponseSpectrumSvg(std::ostream& out,
                              const std::vector<ResponseSpectrumRow>& spectrum) {
    if (spectrum.empty()) throw std::runtime_error("Response spectrum SVG: empty output");
    const double firstPeriod = spectrum.front().period_s;
    if (!std::isfinite(firstPeriod) || firstPeriod <= 0.0)
        throw std::runtime_error("Response spectrum SVG: invalid first period");
    std::size_t nDamping = 0;
    while (nDamping < spectrum.size() &&
           spectrum[nDamping].period_s == firstPeriod) ++nDamping;
    if (nDamping == 0 || spectrum.size() % nDamping != 0)
        throw std::runtime_error("Response spectrum SVG: nonrectangular input");
    const std::size_t nPeriod = spectrum.size() / nDamping;
    if (nPeriod < 2) throw std::runtime_error("Response spectrum SVG: too few periods");
    std::vector<double> periods;
    std::vector<double> damping;
    periods.reserve(nPeriod);
    damping.reserve(nDamping);
    for (std::size_t j = 0; j < nDamping; ++j) {
        const auto& row = spectrum[j];
        if (!std::isfinite(row.dampingRatio) || row.dampingRatio < 0.0 ||
            row.dampingRatio >= 1.0 ||
            (j > 0 && row.dampingRatio <= damping.back()))
            throw std::runtime_error("Response spectrum SVG: invalid damping series");
        damping.push_back(row.dampingRatio);
    }
    double peak = 0.0;
    for (std::size_t i = 0; i < nPeriod; ++i) {
        const double t = spectrum[i * nDamping].period_s;
        if (!std::isfinite(t) || t <= 0.0 ||
            (i > 0 && t <= periods.back()))
            throw std::runtime_error("Response spectrum SVG: periods must increase");
        periods.push_back(t);
        for (std::size_t j = 0; j < nDamping; ++j) {
            const auto& row = spectrum[i * nDamping + j];
            if (row.period_s != t || row.dampingRatio != damping[j] ||
                !std::isfinite(row.saAbsolute_m_s2) || row.saAbsolute_m_s2 < 0.0)
                throw std::runtime_error("Response spectrum SVG: inconsistent/nonfinite data");
            peak = std::max(peak, row.saAbsolute_m_s2);
        }
    }
    const double xmin = std::log(periods.front());
    const double xmax = std::log(periods.back());
    if (!(xmax > xmin)) throw std::runtime_error("Response spectrum SVG: invalid T range");
    // Keep the graph visible for the physically valid zero-input case.
    const double ymax = peak > 0.0 ? peak * 1.1 : 1.0;
    if (!std::isfinite(ymax)) throw std::runtime_error("Response spectrum SVG: ordinate overflow");

    constexpr double left = 116.0, right = 900.0, top = 95.0, bottom = 582.0;
    const auto x = [&](double t) { return left + (std::log(t) - xmin) / (xmax - xmin) * (right-left); };
    const auto y = [&](double sa) { return bottom - sa/ymax * (bottom-top); };
    const auto fmt = [](double v) {
        std::ostringstream s;
        s.imbue(std::locale::classic());
        if (v != 0 && (std::abs(v) >= 10000.0 || std::abs(v) < 0.001))
            s << std::scientific << std::setprecision(2) << v;
        else
            s << std::setprecision(4) << std::defaultfloat << v;
        return s.str();
    };
    const char* colors[] = {"#1769aa", "#df7a18", "#199675", "#c13d50",
                            "#7659aa", "#8a6d3b", "#455a64", "#a03d90",
                            "#258bba", "#63871d"};
    constexpr std::size_t nColors = sizeof(colors)/sizeof(colors[0]);
    out.imbue(std::locale::classic());
    out << std::fixed << std::setprecision(2)
        << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
        << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1200\" height=\"700\" viewBox=\"0 0 1200 700\" role=\"img\" aria-label=\"Response spectrum, absolute spectral acceleration by damping ratio\">\n"
        << "<rect width=\"1200\" height=\"700\" fill=\"#fff\"/>\n"
        << "<text x=\"116\" y=\"41\" font-size=\"23\" font-weight=\"700\" fill=\"#162c3a\" font-family=\"Arial,sans-serif\">Response Spectrum | Absolute Spectral Acceleration</text>\n"
        << "<text x=\"116\" y=\"65\" font-size=\"13\" fill=\"#516273\" font-family=\"Arial,sans-serif\">FEM surface motion | SDOF Newmark | logarithmic period axis</text>\n";
    // Horizontal grid lines at 0, 20%, ... 100% of the chart ordinate.
    for (int i = 0; i <= 5; ++i) {
        const double val = ymax * i / 5.0;
        out << "<line x1=\"" << left << "\" y1=\"" << y(val)
            << "\" x2=\"" << right << "\" y2=\"" << y(val)
            << "\" stroke=\"#e3eaf0\" stroke-width=\"1\"/>\n"
            << "<text x=\"" << left-12 << "\" y=\"" << y(val)+4
            << "\" text-anchor=\"end\" font-size=\"12\" fill=\"#536477\" font-family=\"Arial,sans-serif\">"
            << fmt(val) << "</text>\n";
    }
    // 1/2/5 decade ticks, automatically sized to the requested period range.
    const int low = static_cast<int>(std::floor(std::log10(periods.front())));
    const int high = static_cast<int>(std::ceil(std::log10(periods.back())));
    const int span = high-low;
    const int decadeStride = std::max(1, (span+1)/12);
    for (int exponent = low; exponent <= high; exponent += decadeStride) {
        const double decade = std::pow(10.0, exponent);
        for (const double multiplier : {1.0, 2.0, 5.0}) {
            if (decadeStride > 1 && multiplier != 1.0) continue;
            const double t = multiplier*decade;
            if (t < periods.front()*(1.0-1e-10) ||
                t > periods.back()*(1.0+1e-10)) continue;
            const double px = x(t);
            out << "<line x1=\"" << px << "\" y1=\"" << top
                << "\" x2=\"" << px << "\" y2=\"" << bottom
                << "\" stroke=\"#e3eaf0\" stroke-width=\"1\"/>\n"
                << "<text x=\"" << px << "\" y=\"" << bottom+23
                << "\" text-anchor=\"middle\" font-size=\"12\" fill=\"#536477\" font-family=\"Arial,sans-serif\">"
                << fmt(t) << "</text>\n";
        }
    }
    out << "<rect x=\"" << left << "\" y=\"" << top << "\" width=\"" << right-left
        << "\" height=\"" << bottom-top << "\" fill=\"none\" stroke=\"#607386\" stroke-width=\"1.3\"/>\n"
        << "<text x=\"" << (left+right)/2 << "\" y=\"645\" text-anchor=\"middle\" font-size=\"16\" fill=\"#25384b\" font-family=\"Arial,sans-serif\">Natural period T (s)</text>\n"
        << "<text transform=\"translate(30 " << (top+bottom)/2 << ") rotate(-90)\" text-anchor=\"middle\" font-size=\"16\" fill=\"#25384b\" font-family=\"Arial,sans-serif\">Absolute Sa (m/s&#178;)</text>\n"
        << "<text x=\"940\" y=\"119\" font-size=\"17\" font-weight=\"700\" fill=\"#25384b\" font-family=\"Arial,sans-serif\">Damping ratio</text>\n";
    for (std::size_t j=0; j<nDamping; ++j) {
        const char* color = colors[j % nColors];
        out << "<polyline fill=\"none\" stroke=\"" << color
            << "\" stroke-width=\"2.1\" stroke-linejoin=\"round\" stroke-linecap=\"round\" points=\"";
        for (std::size_t i=0; i<nPeriod; ++i) {
            if (i) out << ' ';
            out << x(periods[i]) << ',' << y(spectrum[i*nDamping+j].saAbsolute_m_s2);
        }
        out << "\"/>\n";
        // More than twelve damping curves wrap to additional legend columns.
        const double lx = 940.0 + 86.0 * (j / 12);
        const double ly = 152.0 + 35.0 * (j % 12);
        out << "<line x1=\"" << lx << "\" y1=\"" << ly << "\" x2=\"" << lx+25
            << "\" y2=\"" << ly << "\" stroke=\"" << color
            << "\" stroke-width=\"3\"/>\n"
            << "<text x=\"" << lx+32 << "\" y=\"" << ly+5
            << "\" font-size=\"14\" fill=\"#25384b\" font-family=\"Arial,sans-serif\">"
            << fmt(100.0*damping[j]) << "%</text>\n";
    }
    out << "<text x=\"940\" y=\"" << std::max(430.0, 163.0+35.0*nDamping)
        << "\" font-size=\"12\" fill=\"#516273\" font-family=\"Arial,sans-serif\">"
        << nPeriod << " periods, " << nDamping << " damping ratios</text>\n"
        << "<text x=\"116\" y=\"681\" font-size=\"12\" fill=\"#66798a\" font-family=\"Arial,sans-serif\">"
        << "Absolute Sa is distinct from PSA. Educational 1D SH/FEM model; verification required.</text>\n"
        << "</svg>\n";
    if (!out) throw std::runtime_error("Response spectrum SVG: write failed");
}