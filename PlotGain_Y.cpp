#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TMultiGraph.h"
#include "TAxis.h"
#include "TLegend.h"
#include "TStyle.h"

bool LoadGainCSV(const std::string& filename,
                 bool useLogY,
                 std::vector<double>& v,
                 std::vector<double>& gain,
                 std::vector<double>& err) {
    std::ifstream file(filename);
    if (!file) {
        std::cerr << "ERROR: Cannot open " << filename << "\n";
        return false;
    }

    std::string line;
    std::getline(file, line); // skip header

    while (std::getline(file, line)) {
        if (line.empty()) continue;
        std::stringstream ss(line);
        std::string item;
        std::vector<double> cols;

        while (std::getline(ss, item, ',')) {
            if (!item.empty()) {
                cols.push_back(std::stod(item));
            }
        }

        // Columns: 0=Voltage_kV, 2=MeanGain, 3=GainErr, 6=ValidEvents
        if (cols.size() >= 7) {
            const double validEvents = cols[6];
            const double meanGain    = cols[2];

            if (validEvents <= 0.0) continue;         // skip voltages with zero photon hits
            if (useLogY && meanGain <= 0.0) continue; // log axis cannot plot non-positive values

            v.push_back(cols[0]);
            gain.push_back(meanGain);
            err.push_back(cols[3]);
        }
    }
    return true;
}

int main(int argc, char* argv[]) {

    // Usage: ./PlotGain_Y [nPhotons] [logY: 0 or 1]
    // Examples:
    //   ./PlotGain_Y 10000    -> linear plot saved as rpc_gain_vs_voltage_Fe55_N10000.png
    //   ./PlotGain_Y 10000 1  -> log-Y plot saved as rpc_gain_vs_voltage_Fe55_N10000_log.png
    int nPhotons = 10000;
    bool useLogY = false;

    if (argc > 1) {
        nPhotons = std::stoi(argv[1]);
        if (nPhotons <= 0) {
            std::cerr << "ERROR: nPhotons must be positive.\n";
            return 1;
        }
    }
    if (argc > 2) {
        useLogY = (std::stoi(argv[2]) != 0);
    }

    const std::string countTag = "_N" + std::to_string(nPhotons);
    const std::string outTag   = "_Fe55_N" + std::to_string(nPhotons);

    struct Series {
        std::string fileTag;
        std::string legendLabel;
        int color;
        int marker;
    };

    const std::vector<Series> seriesList = {
        {"Standard", "Standard",   kBlue + 1,   20},
        {"CO2_10",   "CO_{2} 10%", kRed + 1,    25},
        {"CO2_15",   "CO_{2} 15%", kGreen + 2,  26},
        {"HFO_10",   "HFO 10%",    kViolet + 1, 21},
        {"HFO_15",   "HFO 15%",    kOrange + 7, 22}
    };

    gStyle->SetOptStat(0);

    TCanvas* c1 = new TCanvas("c1", "Fe-55 RPC Gain vs Voltage", 1200, 720);
    c1->SetLeftMargin(0.12);
    c1->SetRightMargin(0.04);
    c1->SetBottomMargin(0.12);
    c1->SetTopMargin(0.10);
    c1->SetGridx();
    c1->SetGridy();
    c1->SetTickx(1);
    c1->SetTicky(1);
    if (useLogY) c1->SetLogy();

    TMultiGraph* mg = new TMultiGraph();
    const std::string plotTitle =
        "^{55}Fe (5.9 keV) Gain vs. Voltage (N = "
        + std::to_string(nPhotons)
        + " photons);Applied Voltage (kV);Mean Avalanche Gain";
    mg->SetTitle(plotTitle.c_str());

    // Place legend bottom-right on log scale so it stays clear of the rising curves
    TLegend* leg = useLogY
        ? new TLegend(0.70, 0.16, 0.92, 0.39)
        : new TLegend(0.15, 0.67, 0.36, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.034);

    int plottedSeries = 0;
    for (const auto& s : seriesList) {
        const std::string csvFile = "GainVsVoltage_Fe55_" + s.fileTag + countTag + ".csv";
        std::vector<double> v, gain, err;

        if (!LoadGainCSV(csvFile, useLogY, v, gain, err)) {
            return 1;
        }
        if (v.empty()) {
            std::cerr << "WARNING: No valid interacting events to plot in " << csvFile << "\n";
            continue;
        }

        TGraphErrors* gr = new TGraphErrors(
            static_cast<int>(v.size()), v.data(), gain.data(), nullptr, err.data()
        );
        gr->SetLineColor(s.color);
        gr->SetMarkerColor(s.color);
        gr->SetMarkerStyle(s.marker);
        gr->SetMarkerSize(1.0);
        gr->SetLineWidth(2);

        mg->Add(gr, "LP");
        leg->AddEntry(gr, s.legendLabel.c_str(), "lp");
        ++plottedSeries;
    }

    if (plottedSeries == 0) {
        std::cerr << "ERROR: None of the CSV files had valid points to plot.\n";
        return 1;
    }

    mg->Draw("A");
    mg->GetXaxis()->SetTitleSize(0.044);
    mg->GetXaxis()->SetLabelSize(0.038);
    mg->GetYaxis()->SetTitleSize(0.044);
    mg->GetYaxis()->SetLabelSize(0.038);
    mg->GetYaxis()->SetTitleOffset(1.25);

    leg->Draw();
    c1->Update();

    const std::string baseOut = "rpc_gain_vs_voltage" + outTag + (useLogY ? "_log" : "");
    c1->SaveAs((baseOut + ".png").c_str());

    std::cout << "Saved " << baseOut << ".png\n";
    return 0;
}



// compiling and running 
g++ -std=c++17 -O2 plot_transport.C $(root-config --cflags --libs) -o plot_transport
./plot_transport
