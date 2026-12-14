#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumMagboltz.hh"

using namespace Garfield;

int main(int argc, char* argv[]) {
  if (argc < 2) {
    std::cerr << "Usage: ./generate_hfo <hfo_percent> [ncoll]\n";
    return 1;
  }

  const std::string hfoTag = argv[1];
  const double fHFO        = std::stod(hfoTag);
  const int ncoll          = (argc > 2) ? std::stoi(argv[2]) : 20;
  const double fIsobutane  = 4.5;
  const double fSF6        = 0.5;
  const double fR134a      = 100.0 - fIsobutane - fSF6 - fHFO;

  if (fHFO <= 0.0 || fR134a <= 0.0 || ncoll <= 0) {
    std::cerr << "ERROR: Invalid HFO percentage (" << fHFO << ") or ncoll (" << ncoll << ").\n";
    return 1;
  }

  const double pressure    = AtmosphericPressure;
  const double temperature = 293.15;
  const size_t nE          = 35;
  const double emin        = 1000.;
  const double emax        = 100000.;

  const std::string gasFile = "rpc_hfo_" + hfoTag + "_new.gas";
  const std::string csvFile = "rpc_transport_HFO_" + hfoTag + ".csv";

  std::cout << "\n======================================================\n"
            << "HFO Mixture : " << hfoTag << "% C3H2F4\n"
            << "Composition : C2H2F4=" << fR134a << "%, iC4H10=" << fIsobutane
            << "%, SF6=" << fSF6 << "%, C3H2F4=" << fHFO << "%\n"
            << "Conditions  : T=" << temperature << " K, P=1 atm, E="
            << emin << "-" << emax << " V/cm (log, nE=" << nE << "), ncoll=" << ncoll << "\n"
            << "Outputs     : " << gasFile << " AND " << csvFile << "\n"
            << "======================================================\n";

  // 1. Run 35-point field sweep with RunMagboltz to write CSV with statistical errors
  MediumMagboltz gasCsv;
  gasCsv.SetComposition("C2H2F4", fR134a,
                        "iC4H10", fIsobutane,
                        "SF6",    fSF6,
                        "C3H2F4", fHFO);
  if (gasCsv.GetNumberOfComponents() != 4) {
    std::cerr << "ERROR: C3H2F4 not recognised on gasCsv. Source garfieldpp_hfo/install first.\n";
    return 1;
  }
  gasCsv.SetTemperature(temperature);
  gasCsv.SetPressure(pressure);

  std::ofstream csv(csvFile);
  if (!csv.is_open()) {
    std::cerr << "ERROR: Cannot open " << csvFile << " for writing.\n";
    return 1;
  }

  csv << std::setprecision(10);
  csv << "E_Vcm,"
      << "Velocity,VelocityErr,VelocityErrPercent,"
      << "Alpha,AlphaErr,AlphaErrPercent,"
      << "Eta,EtaErr,EtaErrPercent,"
      << "EffectiveTownsend,EffectiveErr,"
      << "AlphaTOF,"
      << "DiffusionL,DiffusionLErr,DiffusionLErrPercent,"
      << "DiffusionT,DiffusionTErr,DiffusionTErrPercent\n";

  for (size_t i = 0; i < nE; ++i) {
    const double E = emin * std::pow(emax / emin, static_cast<double>(i) / (nE - 1));

    double vx = 0., vy = 0., vz = 0., wv = 0., wr = 0.;
    double dl = 0., dt = 0., alpha = 0., eta = 0.;
    double riontof = 0., ratttof = 0., lor = 0.;

    double vxerr = 0., vyerr = 0., vzerr = 0., wverr = 0., wrerr = 0.;
    double dlerr = 0., dterr = 0., alphaerr = 0., etaerr = 0.;
    double riontoferr = 0., ratttoferr = 0., lorerr = 0.;
    double alphatof = 0.;
    std::array<double, 6> difftens{};

    gasCsv.RunMagboltz(
        E, 0., 0., ncoll, false,
        vx, vy, vz, wv, wr,
        dl, dt, alpha, eta,
        riontof, ratttof, lor,
        vxerr, vyerr, vzerr, wverr, wrerr,
        dlerr, dterr, alphaerr, etaerr,
        riontoferr, ratttoferr, lorerr,
        alphatof, difftens
    );

    const double velocity = std::sqrt(vx * vx + vy * vy + vz * vz);
    const double sigmaVx  = std::abs(vx) * vxerr / 100.;
    const double sigmaVy  = std::abs(vy) * vyerr / 100.;
    const double sigmaVz  = std::abs(vz) * vzerr / 100.;

    double velocityErr = 0.;
    if (velocity > 0.) {
      velocityErr = std::sqrt(
          vx * vx * sigmaVx * sigmaVx +
          vy * vy * sigmaVy * sigmaVy +
          vz * vz * sigmaVz * sigmaVz
      ) / velocity;
    }
    const double velocityErrPercent =
        (velocity > 0.) ? (100. * velocityErr / velocity) : 0.;

    const double alphaErr = std::abs(alpha) * alphaerr / 100.;
    const double etaErr   = std::abs(eta)   * etaerr   / 100.;

    const double effective    = alpha - eta;
    const double effectiveErr = std::sqrt(alphaErr * alphaErr + etaErr * etaErr);

    const double diffusionLErr = std::abs(dl) * dlerr / 100.;
    const double diffusionTErr = std::abs(dt) * dterr / 100.;

    csv << E << ","
        << velocity      << "," << velocityErr   << "," << velocityErrPercent << ","
        << alpha         << "," << alphaErr      << "," << alphaerr           << ","
        << eta           << "," << etaErr        << "," << etaerr             << ","
        << effective     << "," << effectiveErr  << ","
        << alphatof      << ","
        << dl            << "," << diffusionLErr << "," << dlerr              << ","
        << dt            << "," << diffusionTErr << "," << dterr              << "\n";
    csv.flush();

    std::cout << "[HFO " << hfoTag << "% CSV] " << (i + 1) << "/" << nE
              << " | E = " << std::fixed << std::setprecision(1) << E << " V/cm"
              << " | v = " << std::setprecision(4) << velocity << " +/- " << velocityErr
              << " | DL = " << std::setprecision(5) << dl << " +/- " << diffusionLErr
              << " (" << std::setprecision(2) << dlerr << "%)\n";
  }
  csv.close();
  std::cout << "Saved CSV: " << csvFile << "\n\n";

  // 2. Generate the .gas table using the exact same grid and ncoll
  std::cout << "Generating gas table: " << gasFile << " (nE=" << nE << ", ncoll=" << ncoll << ")...\n";
  MediumMagboltz gasTable("C2H2F4", fR134a,
                          "iC4H10", fIsobutane,
                          "SF6",    fSF6,
                          "C3H2F4", fHFO);
  if (gasTable.GetNumberOfComponents() != 4) {
    std::cerr << "ERROR: C3H2F4 not recognised on gasTable.\n";
    return 1;
  }
  gasTable.SetTemperature(temperature);
  gasTable.SetPressure(pressure);
  gasTable.SetFieldGrid(emin, emax, nE, true);
  gasTable.GenerateGasTable(ncoll);
  gasTable.WriteGasFile(gasFile);

  std::cout << "DONE! Created both " << gasFile << " and " << csvFile << "\n";
  return 0;
}
