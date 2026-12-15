#include <iostream>
#include <fstream>
#include <iomanip>
#include <streambuf>
#include <string>
#include <vector>
#include <cmath>
#include <algorithm>

#include "Garfield/ComponentParallelPlate.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
#include "Garfield/AvalancheGrid.hh"

using namespace Garfield;

// Mutes internal Garfield++ console messages while active (RAII-safe).
struct NullBuffer : std::streambuf {
    int overflow(int c) override { return c; }
};

class OutputSilencer {
public:
    OutputSilencer() : oldCout_(nullptr), oldCerr_(nullptr), muted_(false) {}
    ~OutputSilencer() { Unmute(); }

    void Mute() {
        if (!muted_) {
            oldCout_ = std::cout.rdbuf(&nullBuf_);
            oldCerr_ = std::cerr.rdbuf(&nullBuf_);
            muted_ = true;
        }
    }

    void Unmute() {
        if (muted_) {
            std::cout.rdbuf(oldCout_);
            std::cerr.rdbuf(oldCerr_);
            muted_ = false;
        }
    }

private:
    NullBuffer nullBuf_;
    std::streambuf* oldCout_;
    std::streambuf* oldCerr_;
    bool muted_;
};

struct GasConfig {
    std::string name;
    std::string filename;
};

int main(int argc, char* argv[]) {

    // ------------------------------------------------
    // 1. SIMULATION SETTINGS
    //    Usage: ./RPC_Gain_Y [nPhotons] [printMisses: 0 or 1]
    //    Default: nPhotons = 10000 fired per voltage point
    //             printMisses = auto-on if nPhotons <= 100, else off
    // ------------------------------------------------
    int nPhotons = 10000;
    if (argc > 1) {
        nPhotons = std::stoi(argv[1]);
        if (nPhotons <= 0) {
            std::cerr << "ERROR: nPhotons must be positive.\n";
            return 1;
        }
    }

    bool printMisses = (nPhotons <= 100);
    if (argc > 2) {
        printMisses = (std::stoi(argv[2]) != 0);
    }

    const std::string tag = "_N" + std::to_string(nPhotons);
    const int eventWidth  = static_cast<int>(std::to_string(nPhotons).size());
    const double gridCap  = 1.6e7; // Space-charge saturation cap (~2.56 pC)

    const std::vector<double> voltages_kV = {
        10.0, 10.2, 10.4, 10.6, 10.8,
        11.0, 11.2, 11.4, 11.6, 11.8,
        12.0, 12.2, 12.4, 12.6, 12.8,
        13.0
    };

    // 55Fe K-alpha X-ray source settings
    // Garfield++ expects photon energy in eV: 5.9 keV = 5900 eV
    const double eGamma_eV = 5900.0;

    // Normal incidence straight across the 2 mm gas gap (toward bottom anode).
    // To match your muon tilt instead, change to dx = 0.2, dy = -0.98, dz = 0.0.
    const double dx = 0.0;
    const double dy = -1.0;
    const double dz = 0.0;

    // Glass RPC geometry (3 mm glass / 2 mm gas / 3 mm glass), all in cm
    const double dGlass  = 0.3;
    const double dGas    = 0.2;
    const double dTotal  = 2.0 * dGlass + dGas; // 0.8 cm
    const double yGasMax = dGlass + dGas;       // 0.5 cm
    const double epGlass = 11.0;
    const double epGas   = 1.0;

    // Transverse AvalancheGrid half-width (widened vs. muon script to contain
    // ~200-300 um photoelectron + Auger tracks from 5.9 keV X-rays)
    const double gridXY = 0.25; // cm  -> spans [-0.25, +0.25] cm (5 mm)
    const int nXZ       = 26;   // grid points -> 0.02 cm (200 um) spacing
    const double dY     = 1.e-4; // cm (1 um drift step)
    const int nY        = static_cast<int>(std::lround(dTotal / dY)); // 8000 points

    const std::string gasDirectory =
        "/home/shubham/root/garfieldpp/Examples/GasFile/";

    const std::vector<GasConfig> mixtures = {
        {"Standard", gasDirectory + "rpc_standard_new.gas"},
        {"CO2_10",   gasDirectory + "rpc_co2_10_new.gas"},
        {"CO2_15",   gasDirectory + "rpc_co2_15_new.gas"},
        {"HFO_10",   gasDirectory + "rpc_hfo_10_new.gas"},
        {"HFO_15",   gasDirectory + "rpc_hfo_15_new.gas"}
    };

    OutputSilencer silencer;
    std::cout << "Running RPC_Gain_Y (55Fe, E_gamma = "
              << std::fixed << std::setprecision(1) << (eGamma_eV * 1.e-3)
              << " keV) with nPhotons = " << nPhotons
              << " per voltage point (output tag: " << tag << ")\n";

    // ------------------------------------------------
    // 2. LOOP OVER GAS MIXTURES
    // ------------------------------------------------
    for (const auto& config : mixtures) {

        std::cout << "\n==================================================================\n"
                  << "Gas Mixture: " << config.name
                  << " | Source: 55Fe (5.9 keV)"
                  << " | Photons/point: " << nPhotons << "\n"
                  << "==================================================================\n";

        silencer.Mute();
        MediumMagboltz gas;
        const bool gasOK = gas.LoadGasFile(config.filename);
        silencer.Unmute();

        if (!gasOK) {
            std::cerr << "ERROR: Cannot load gas file: " << config.filename << "\n";
            return 1;
        }

        const std::string csvName = "GainVsVoltage_Fe55_" + config.name + tag + ".csv";
        std::ofstream csv(csvName);
        if (!csv) {
            std::cerr << "ERROR: Cannot create " << csvName << "\n";
            return 1;
        }

        // First 7 columns match RPC_Gain.C column-for-column for PlotGain compatibility.
        csv << std::setprecision(10);
        csv << "Voltage_kV,Egas_Vcm,MeanGain,GainErr,MeanPrimary,MeanFinal,"
            << "ValidEvents,FiredPhotons,InteractedPhotons,"
            << "Efficiency_pct,EffErr_pct,SurvivingAvalanches,DroppedElectrons\n";

        // Pooled counters across all voltages for high-statistics conversion efficiency
        // (photoabsorption in TrackHeed is independent of the applied electric field).
        long long poolFired      = 0;
        long long poolInteracted = 0;
        long long poolValid      = 0;
        long long poolSurviving  = 0;
        long long poolDropped    = 0;

        // ------------------------------------------------
        // 3. VOLTAGE SCAN LOOP (10.0 - 13.0 kV, step 0.2 kV)
        // ------------------------------------------------
        for (double v_kV : voltages_kV) {

            const double voltageV = v_kV * 1.e3;
            const double Egas = voltageV / (dGas + 2.0 * dGlass / epGlass);

            std::cout << "\nVoltage: " << std::fixed << std::setprecision(1) << v_kV
                      << " kV (E_gas = " << std::setprecision(0) << Egas << " V/cm)\n";

            silencer.Mute();

            std::vector<double> eps       = {epGlass, epGas, epGlass};
            std::vector<double> thickness = {dGlass, dGas, dGlass};

            ComponentParallelPlate rpc;
            rpc.Setup(eps.size(), eps, thickness, -voltageV);
            const std::string label = "ReadoutPlane";
            rpc.AddPlane(label);
            rpc.SetMedium(&gas);

            Sensor sensor(&rpc);
            sensor.AddElectrode(&rpc, label);
            sensor.SetTimeWindow(0., 0.05, 600); // 0 to 30 ns in 50 ps steps

            TrackHeed track(&sensor);
            track.EnableElectricField();

            silencer.Unmute();

            // Launch 1 um strictly inside the top (cathode) boundary of the gas gap
            // so TrackHeed begins directly inside the active ionisable gas medium.
            const double y0 = yGasMax - 1.e-4; // 0.4999 cm

            std::vector<double> primaries;
            std::vector<double> finals;

            int interactedPhotons   = 0; // photons with ne > 0 (photoabsorption occurred)
            int survivingAvalanches = 0; // valid events reaching finalElectrons > 0
            long long droppedInGap  = 0; // gas-gap electrons clipped outside [-gridXY, +gridXY]

            // ------------------------------------------------
            // 4. PHOTON EVENT LOOP
            // ------------------------------------------------
            for (int event = 0; event < nPhotons; ++event) {

                int ne = 0;
                int primaryElectrons = 0;
                double sumYPos = 0.0;
                double finalElectrons = 0.0;
                double eventGain = 0.0;

                silencer.Mute();

                sensor.ClearSignal();
                track.TransportPhoton(0., y0, 0., 0., eGamma_eV, dx, dy, dz, ne);

                if (ne > 0) {
                    ++interactedPhotons;

                    AvalancheGrid avalgrid(&sensor);
                    avalgrid.SetGrid(-gridXY, gridXY, nXZ,
                                     0., dTotal, nY,
                                     -gridXY, gridXY, nXZ);
                    avalgrid.SetMaxAvalancheSize(gridCap);

                    for (int k = 0; k < ne; ++k) {
                        double xe = 0., ye = 0., ze = 0., te = 0.;
                        double ee = 0., dxe = 0., dye = 0., dze = 0.;
                        track.GetElectron(static_cast<unsigned int>(k),
                                          xe, ye, ze, te, ee, dxe, dye, dze);

                        if (ye > dGlass && ye < yGasMax) {
                            if (std::abs(xe) <= gridXY && std::abs(ze) <= gridXY) {
                                ++primaryElectrons;
                                sumYPos += ye;
                                avalgrid.AddElectron(xe, ye, ze, te, 1);
                            } else {
                                ++droppedInGap;
                            }
                        }
                    }

                    if (primaryElectrons > 0) {
                        avalgrid.StartGridAvalanche();
                        const int gridSize = avalgrid.GetAvalancheSize();
                        finalElectrons = (gridSize >= 0) ? static_cast<double>(gridSize) : gridCap;
                        eventGain = finalElectrons / static_cast<double>(primaryElectrons);
                    }
                }

                silencer.Unmute();

                if (primaryElectrons > 0) {
                    primaries.push_back(static_cast<double>(primaryElectrons));
                    finals.push_back(finalElectrons);
                    if (finalElectrons > 0.0) {
                        ++survivingAvalanches;
                    }

                    const double yAvg = sumYPos / static_cast<double>(primaryElectrons);
                    std::cout << "  Photon " << std::setw(eventWidth) << (event + 1) << "/" << nPhotons
                              << " (Hit #" << std::setw(4) << interactedPhotons << ")"
                              << " | y_avg: " << std::fixed << std::setprecision(4) << yAvg << " cm"
                              << " | Primary: " << std::setw(3) << primaryElectrons
                              << " | Final: "   << std::setw(10) << std::scientific << std::setprecision(3) << finalElectrons
                              << " | Gain: "    << std::setw(10) << eventGain
                              << "\n";
                } else if (printMisses) {
                    std::cout << "  Photon " << std::setw(eventWidth) << (event + 1) << "/" << nPhotons
                              << " | No interaction in gas gap\n";
                }
            }

            // ------------------------------------------------
            // 5. INTERACTION EFFICIENCY & BINOMIAL ERROR
            // ------------------------------------------------
            const double effFrac = static_cast<double>(interactedPhotons)
                                 / static_cast<double>(nPhotons);
            const double effPct    = 100.0 * effFrac;
            const double effErrPct = 100.0 * std::sqrt(
                effFrac * (1.0 - effFrac) / static_cast<double>(nPhotons)
            );

            // ------------------------------------------------
            // 6. WEIGHTED GAIN G(V) = sum(Final) / sum(Primary)
            //    WITH CORRELATED RATIO ERROR PROPAGATION
            // ------------------------------------------------
            const int nValid = static_cast<int>(primaries.size());
            double meanPrimary  = 0.0;
            double meanFinal    = 0.0;
            double weightedGain = 0.0;
            double gainErr      = 0.0;

            if (nValid > 0) {
                double sumX = 0.0;
                double sumY = 0.0;
                for (int k = 0; k < nValid; ++k) {
                    sumX += primaries[k];
                    sumY += finals[k];
                }

                meanPrimary  = sumX / nValid;
                meanFinal    = sumY / nValid;
                weightedGain = (sumX > 0.0) ? (sumY / sumX) : 0.0;

                if (nValid > 1 && meanPrimary > 0.0 && meanFinal > 0.0) {
                    double sX2 = 0.0;
                    double sY2 = 0.0;
                    double sXY = 0.0;

                    for (int k = 0; k < nValid; ++k) {
                        const double dx_i = primaries[k] - meanPrimary;
                        const double dy_i = finals[k]    - meanFinal;
                        sX2 += dx_i * dx_i;
                        sY2 += dy_i * dy_i;
                        sXY += dx_i * dy_i;
                    }

                    const double denom = static_cast<double>(nValid - 1) * nValid;
                    const double seX2  = sX2 / denom;
                    const double seY2  = sY2 / denom;
                    const double covXY = sXY / denom;

                    const double relVar =
                        (seY2 / (meanFinal * meanFinal)) +
                        (seX2 / (meanPrimary * meanPrimary)) -
                        (2.0 * covXY / (meanPrimary * meanFinal));

                    gainErr = weightedGain * std::sqrt(std::max(0.0, relVar));
                }
            }

            poolFired      += nPhotons;
            poolInteracted += interactedPhotons;
            poolValid      += nValid;
            poolSurviving  += survivingAvalanches;
            poolDropped    += droppedInGap;

            csv << v_kV << "," << Egas << ","
                << weightedGain << "," << gainErr << ","
                << meanPrimary << "," << meanFinal << ","
                << nValid << "," << nPhotons << "," << interactedPhotons << ","
                << effPct << "," << effErrPct << ","
                << survivingAvalanches << "," << droppedInGap << "\n";
            csv.flush();

            std::cout << "  --> [" << config.name << " @ "
                      << std::fixed << std::setprecision(1) << v_kV << " kV]"
                      << " Fired: " << nPhotons
                      << " | Interacted: " << interactedPhotons
                      << " (" << std::setprecision(2) << effPct << " +/- " << effErrPct << "%)"
                      << " | Surviving: " << survivingAvalanches
                      << " | Gain = " << std::scientific << std::setprecision(3)
                      << weightedGain << " +/- " << gainErr
                      << " -> saved to " << csvName << "\n";

            if (droppedInGap > 0) {
                std::cout << "      [NOTE] " << droppedInGap
                          << " primary electron(s) exceeded |x|,|z| <= "
                          << std::fixed << std::setprecision(2) << gridXY
                          << " cm and were excluded. Consider increasing gridXY.\n";
            }
        }

        csv.close();

        // Print pooled photoabsorption efficiency across the full voltage scan
        const double poolEffFrac = static_cast<double>(poolInteracted)
                                 / static_cast<double>(poolFired);
        const double poolEffPct    = 100.0 * poolEffFrac;
        const double poolEffErrPct = 100.0 * std::sqrt(
            poolEffFrac * (1.0 - poolEffFrac) / static_cast<double>(poolFired)
        );

        std::cout << "\n------------------------------------------------------------------\n"
                  << "Pooled Summary [" << config.name << " | 55Fe 5.9 keV]\n"
                  << "  Total Photons Fired      : " << poolFired << "\n"
                  << "  Total Interacted (ne > 0): " << poolInteracted << "\n"
                  << "  Total Valid Events       : " << poolValid << "\n"
                  << "  Total Surviving          : " << poolSurviving << "\n"
                  << "  Conversion Efficiency    : " << std::fixed << std::setprecision(3)
                  << poolEffPct << " +/- " << poolEffErrPct << " %\n"
                  << "  Dropped Out-of-Grid e-   : " << poolDropped << "\n"
                  << "------------------------------------------------------------------\n";
    }

    std::cout << "\nAll five gas mixtures completed for nPhotons = " << nPhotons
              << " per voltage point.\n";
    return 0;
}

//compilation
 g++ -std=c++17 -O2 RPC_Gain_Y.C $(root-config --cflags --libs)     -I$GARFIELD_INSTALL/include -L$GARFIELD_INSTALL/lib -lGarfield     -o RPC_Gain_Y
