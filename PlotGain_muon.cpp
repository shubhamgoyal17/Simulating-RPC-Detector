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
            cols.push_back(std::stod(item));
        }

        if (cols.size() >= 4) {
            v.push_back(cols[0]);    // Voltage_kV
            gain.push_back(cols[2]); // MeanGain
            err.push_back(cols[3]);  // GainErr
        }
    }
    return !v.empty();
}

int main(int argc, char* argv[]) {

    // Usage: ./plot_gain [nEvents] [logY: 0 or 1]
    // Examples:
    //   ./plot_gain 10000      -> linear plot saved as rpc_gain_vs_voltage_N10000.png
    //   ./plot_gain 10000 1    -> log-Y plot saved as rpc_gain_vs_voltage_N10000_log.png
    int nEvents = 10000;
    bool useLogY = false;

    if (argc > 1) nEvents = std::stoi(argv[1]);
    if (argc > 2) useLogY = (std::stoi(argv[2]) != 0);

    const std::string tag = "_N" + std::to_string(nEvents);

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

    TCanvas* c1 = new TCanvas("c1", "RPC Gain vs Voltage", 1200, 720);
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
    std::string plotTitle = "Avalanche Gain vs. Applied Voltage (N = "
                          + std::to_string(nEvents)
                          + " events);Applied Voltage (kV);Mean Avalanche Gain";
    mg->SetTitle(plotTitle.c_str());

    TLegend* leg = new TLegend(0.15, 0.67, 0.36, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.034);

    for (const auto& s : seriesList) {
        const std::string csvFile = "GainVsVoltage_" + s.fileTag + tag + ".csv";
        std::vector<double> v, gain, err;

        if (!LoadGainCSV(csvFile, v, gain, err)) {
            return 1;
        }

        TGraphErrors* gr = new TGraphErrors(v.size(), v.data(), gain.data(), nullptr, err.data());
        gr->SetLineColor(s.color);
        gr->SetMarkerColor(s.color);
        gr->SetMarkerStyle(s.marker);
        gr->SetMarkerSize(1.0);
        gr->SetLineWidth(2);

        mg->Add(gr, "LP");
        leg->AddEntry(gr, s.legendLabel.c_str(), "lp");
    }

    mg->Draw("A");
    mg->GetXaxis()->SetTitleSize(0.044);
    mg->GetXaxis()->SetLabelSize(0.038);
    mg->GetYaxis()->SetTitleSize(0.044);
    mg->GetYaxis()->SetLabelSize(0.038);
    mg->GetYaxis()->SetTitleOffset(1.25);

    leg->Draw();
    c1->Update();

    const std::string baseOut = "rpc_gain_vs_voltage" + tag + (useLogY ? "_log" : "");
    c1->SaveAs((baseOut + ".png").c_str());

    std::cout << "Saved " << baseOut << ".png\n";
    return 0;
}

//compilation
g++ -std=c++17 -O2 PlotGain.C $(root-config --cflags --libs) -o PlotGain
