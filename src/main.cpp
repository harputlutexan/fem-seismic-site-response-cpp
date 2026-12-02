#include "AnalysisInputValidation.hpp"
#include "GroundMotionCorrectionResult.hpp"
#include "GroundMotionProcessingSettings.hpp"
#include "GroundMotionRecord.hpp"
#include "MeshBuilder.hpp"
#include "ProjectConfig.hpp"
#include "SH2NodeElement.hpp"
#include "FEMAssembly.hpp"
#include "RayleighDamping.hpp"
#include "NewmarkSolver.hpp"
#include "ResponseSpectrum.hpp"
#include "PGAAmplification.hpp"

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>

namespace {
void printSoilAndMeshSummary(const InputData& input, const Mesh& mesh) {
    std::cout << "Soil layers: " << input.layers.size() << '\n';
    for (std::size_t i = 0; i < input.layers.size(); ++i) {
        const auto& layer = input.layers[i];
        std::cout << "  Layer " << layer.id << ": " << layer.name
                  << ", G=" << layer.shearModulus() / 1e6 << " MPa"
                  << ", elements=" << mesh.layerElementCounts[i]
                  << ", interface nodes=" << mesh.interfaceNodeIds[i]
                  << ".." << mesh.interfaceNodeIds[i + 1] << '\n';
    }
    std::cout << "Total depth: " << mesh.nodes.back().z << " m"
              << "; mesh elements: " << mesh.elements.size()
              << "; mesh nodes: " << mesh.nodes.size() << '\n';
    std::cout << "Bedrock impedance: " << input.bedrock.shearImpedance()
              << " Pa*s/m (half-space, not meshed)\n";
}
}

int main(int argc, char* argv[]) {
    try {
        // Invalidate any prior FEM forcing before a new seismic processing attempt.
        // A failure while reading configuration or waveform must not leave stale input.
        if (argc >= 3) {
            std::filesystem::create_directories("output");
            // Never leave a previous ACCEPTED quality report behind if config loading fails.
            std::filesystem::remove("output/ground_motion_quality.csv");
            std::filesystem::remove("output/ground_motion_processed.csv");
            std::filesystem::remove("output/fem_velocity.csv");
            std::filesystem::remove("output/fem_velocity.csv.tmp");
            std::filesystem::remove("output/fem_surface_history.csv");
            std::filesystem::remove("output/fem_surface_history.csv.tmp");
            std::filesystem::remove("output/response_spectrum.csv");
            std::filesystem::remove("output/response_spectrum.csv.tmp");
            std::filesystem::remove("output/response_spectrum.svg");
            std::filesystem::remove("output/response_spectrum.svg.tmp");
            std::filesystem::remove("output/pga_amplification.csv");
            std::filesystem::remove("output/pga_amplification.csv.tmp");
        }
        const std::string inputPath = argc > 1 ? argv[1] : "input/input.csv";
        InputData input = readInput(inputPath);
        const Mesh mesh = buildMesh(input.layers, input.mesh);
        printSoilAndMeshSummary(input, mesh);
        // Build SH local matrices, then global M/K, compliant base and Rayleigh C.
        // Dynamic Newmark stepping follows only after an ACCEPTED input record.
        constexpr double crossSectionArea_m2 = 1.0; // Initial 1D model assumption.
        const auto localMatrices = buildSHElementMatrices(
            mesh, input.layers, crossSectionArea_m2);
        std::cout << "Local SH element matrices: " << localMatrices.size()
                  << " elements; A=" << crossSectionArea_m2 << " m^2\n";
        if (!localMatrices.empty()) {
            const auto mass = localMatrices.front().massMatrix();
            const auto stiffness = localMatrices.front().stiffnessMatrix();
            std::cout << "First M_e [kg]: [[" << mass[0][0] << ", "
                      << mass[0][1] << "], [" << mass[1][0] << ", "
                      << mass[1][1] << "]]\n"
                      << "First K_e [N/m]: [[" << stiffness[0][0] << ", "
                      << stiffness[0][1] << "], [" << stiffness[1][0]
                      << ", " << stiffness[1][1] << "]]\n";
        }

        // Assemble 1D global tridiagonal M/K and compliant-base C_base.
        const auto global = assembleSHSystem(mesh, input.layers, localMatrices,
            input.bedrock, input.boundaries, crossSectionArea_m2);
        std::cout << "Global SH matrices: " << global.mass.diagonal.size()
                  << " DOFs (symmetric tridiagonal M, K, C_base)\n"
                  << "Base node: " << global.baseNodeId
                  << "; impedance: " << global.bedrockImpedance_Pa_s_per_m
                  << " Pa*s/m; dashpot: " << global.baseDashpot_N_s_per_m
                  << " N*s/m\n";

        // Assemble per-layer Rayleigh C_material for Newmark integration.
        // C_total = C_material + C_base, all stored as symmetric tridiagonal.
        const auto damping = assembleLayerwiseRayleighDamping(
            mesh, input.layers, localMatrices, global, input.rayleigh,
            input.mesh.maxFrequency);
        std::cout << "Layered quarter-wave estimate: f0="
                  << damping.frequencies.quarterWaveFrequency_Hz << " Hz\n"
                  << "Layerwise Rayleigh: "
                  << (damping.frequencies.automaticFromProfile ? "auto" : "manual")
                  << ", f1=" << damping.frequencies.frequency1_Hz
                  << " Hz, f2=" << damping.frequencies.frequency2_Hz
                  << " Hz (preliminary, not site-calibrated)"
                  << (damping.frequencies.upperLimitedByMesh
                      ? " [f2 limited by mesh max_frequency]" : "") << '\n';
        for (std::size_t i = 0; i < damping.perLayer.size(); ++i) {
            std::cout << "  Layer " << input.layers[i].id
                      << ": xi=" << input.layers[i].dampingRatio
                      << ", alpha=" << damping.perLayer[i].alpha_per_s
                      << " 1/s, beta=" << damping.perLayer[i].beta_s << " s\n";
        }
        std::cout << "Total damping: symmetric tridiagonal C_material + C_base, "
                  << damping.totalDamping.diagonal.size()
                  << " DOFs (Newmark input)\n";

        if (argc < 3) {
            if (input.time.durationFromGroundMotion) {
                throw std::runtime_error(
                    "time.duration=auto requires a ground-motion CSV as the second argument");
            }
            std::cout << "Manual FEM duration: " << input.time.duration
                      << " s. No ground-motion file supplied.\n";
            return 0;
        }

        // Read, assess and interpolate a recording before the FEM solver.
        const GroundMotionRecord record = readGroundMotionCsv(argv[2]);
        validateGroundMotionSampling(record);
        const double recordDt = record.time_s[1] - record.time_s[0];
        if (input.time.timeStep > recordDt * (1.0 + 1e-9)) {
            std::cout << "Warning: FEM dt exceeds recording dt; time resolution may be lost.\n";
        }
        if (input.time.durationFromGroundMotion) {
            input.time.duration = deriveFemDurationFromRecord(record, input.time.timeStep);
        }
        validateGroundMotionCoverage(record, input.time);

        const std::string settingsPath = argc > 3 ? argv[3]
                                                       : "input/ground_motion_processing.csv";
        const auto settings = readGroundMotionProcessingSettings(settingsPath);
        const auto correction = processGroundMotion(record, settings, argv[2]);

        std::filesystem::create_directories("output");
        // Always preserve the quality decision before attempting a processed data CSV.
        writeGroundMotionQualityCsv("output/ground_motion_quality.csv", correction);
        // REJECTED inputs can lack the raw velocity history needed for the data CSV.
        // Do not suppress writing errors; skip only when that history is unavailable.
        if (correction.rawVelocity_m_s.size() == record.time_s.size()) {
            writeGroundMotionProcessingCsv("output/ground_motion_processed.csv", record, correction);
        } else {
            std::cerr << "Processed motion CSV not written: no valid raw velocity history.\n";
        }

        std::cout << std::setprecision(12)
                  << "Record: " << record.time_s.size() << " samples; end="
                  << record.time_s.back() << " s\n"
                  << "Recording time step: " << recordDt << " s\n"
                  << "FEM time step: " << input.time.timeStep << " s\n"
                  << "Newmark fixed parameters: beta="
                  << NewmarkAverageAcceleration::beta << ", gamma="
                  << NewmarkAverageAcceleration::gamma << '\n'
                  << "FEM duration: " << input.time.duration << " s"
                  << (input.time.durationFromGroundMotion ? " (automatic)" : " (manual)") << '\n'
                  << "Ground-motion processing mode: " << correction.processingMode
                  << "; baseline: " << correction.baselineMethod << '\n'
                  << "Ground-motion correction: " << correctionStatusName(correction.status)
                  << " (" << correction.reason << ")\n";

        if (correction.status == CorrectionStatus::Accepted) {
            const auto fem = interpolateCorrectedVelocityToFem(
                record, correction, input.time.timeStep, input.time.duration);
            // A partial write cannot be mistaken for a valid FEM forcing file.
            writeFemVelocityCsv("output/fem_velocity.csv.tmp", fem);
            std::filesystem::rename("output/fem_velocity.csv.tmp", "output/fem_velocity.csv");
            std::cout << "FEM velocity: " << fem.velocity_m_s.size()
                      << " samples; omitted recording tail: " << fem.omittedTail_s
                      << " s; written to output/fem_velocity.csv\n";
            // Solve M*a + C_total*v + K*u = F_inc(t) with a reusable tridiagonal
            // LDLT factorization. The temporary CSV is published only on success.
            std::ofstream surfaceOut("output/fem_surface_history.csv.tmp");
            if (!surfaceOut) {
                throw std::runtime_error("Cannot create FEM surface history CSV");
            }
            const auto result = solveNewmarkSH(
                global, damping, input.time, fem, surfaceOut);
            surfaceOut.close();
            if (!surfaceOut) {
                throw std::runtime_error("FEM surface history CSV close/write failed");
            }
            std::filesystem::rename("output/fem_surface_history.csv.tmp",
                                    "output/fem_surface_history.csv");
            // Post-process ONLY the FEM surface acceleration. No SDOF state
            // histories are retained; the existing FEM time step is reused.
            const auto spectra = calculateResponseSpectrum(
                result.surfaceAcceleration_m_s2, input.time.timeStep, input.spectrum);
            const auto pga = calculatePGAAmplification(
                result.surfaceAcceleration_m_s2, record, correction, input.time.duration);
            {
                std::ofstream out("output/response_spectrum.csv.tmp");
                if (!out) throw std::runtime_error("Cannot create response spectrum CSV");
                writeResponseSpectrumCsv(out, spectra);
                out.close();
                if (!out) throw std::runtime_error("Cannot finish response spectrum CSV");
            }
            {
                std::ofstream out("output/response_spectrum.svg.tmp");
                if (!out) throw std::runtime_error("Cannot create response spectrum SVG");
                writeResponseSpectrumSvg(out, spectra);
                out.close();
                if (!out) throw std::runtime_error("Cannot finish response spectrum SVG");
            }
            {
                std::ofstream out("output/pga_amplification.csv.tmp");
                if (!out) throw std::runtime_error("Cannot create PGA amplification CSV");
                writePGAAmplificationCsv(out, pga);
                out.close();
                if (!out) throw std::runtime_error("Cannot finish PGA amplification CSV");
            }
            std::filesystem::rename("output/response_spectrum.csv.tmp",
                                    "output/response_spectrum.csv");
            std::filesystem::rename("output/response_spectrum.svg.tmp",
                                    "output/response_spectrum.svg");
            std::filesystem::rename("output/pga_amplification.csv.tmp",
                                    "output/pga_amplification.csv");
            std::cout << "Response spectrum: " << spectra.size()
                      << " SDOF cases; output/response_spectrum.csv and "
                      << "output/response_spectrum.svg\n"
                      << "PGA amplification: surface=" << pga.surfacePGA_m_s2
                      << " m/s^2, assumed-outcrop input=" << pga.inputPGA_m_s2
                      << " m/s^2, AF=";
            if (pga.factorDefined) std::cout << pga.amplificationFactor;
            else std::cout << "undefined (zero input PGA)";
            std::cout << "; output/pga_amplification.csv\n";
            std::cout << "Newmark: " << result.timeSteps << " steps; surface peak |a|="
                      << result.peakSurfaceAbsAcceleration_m_s2
                      << " m/s^2; base peak |a|="
                      << result.peakBaseAbsAcceleration_m_s2
                      << " m/s^2; maximum relative balance residual="
                      << result.maxRelativeEquilibriumResidual
                      << "; written to output/fem_surface_history.csv\n";
        } else {
            // A review-required recording is never used silently as an FEM input.
            std::cout << "FEM velocity interpolation withheld: processing not ACCEPTED.\n";
            return 2;
        }
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
    return 0;
}