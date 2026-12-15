#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <vector>
#include <string>
#include <cmath>
#include <cstddef>

#include <TApplication.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TColor.h>
#include <TLine.h>
#include <TStyle.h>

struct TransportData {
    std::string name;

    std::vector<double> Efield;
    std::vector<double> EN;

    std::vector<double> velocity;
    std::vector<double> alpha;
    std::vector<double> eta;
    std::vector<double> effective;
    std::vector<double> diffusionL;
    std::vector<double> diffusionT;

    std::vector<double> velocityErr;
    std::vector<double> alphaErr;
    std::vector<double> etaErr;
    std::vector<double> effectiveErr;
    std::vector<double> diffusionLErr;
    std::vector<double> diffusionTErr;
};

struct InsetConfig {
    bool enabled = false;
    // Pad position on canvas in NDC [0..1]
    double padX1 = 0.0, padY1 = 0.0, padX2 = 0.0, padY2 = 0.0;
    // Zoomed linear axis range inside the inset
    double xMin = 0.0, xMax = 0.0;
    double yMin = 0.0, yMax = 0.0;
    std::string title = "";
};

// Read all transport values and statistical uncertainties from CSV.
bool ReadCSV(
    const std::string& filename,
    TransportData& data,
    const double numberDensity) {

    std::ifstream file(filename);

    if (!file.is_open()) {
        std::cerr << "Cannot open CSV file: "
                  << filename << std::endl;
        return false;
    }

    std::string line;
    std::getline(file, line); // Skip CSV header.

    std::size_t nonZeroErrorCount = 0;

    while (std::getline(file, line)) {

        if (line.empty()) continue;

        std::stringstream ss(line);
        std::string field;
        std::vector<double> values;

        while (std::getline(ss, field, ',')) {
            try {
                values.push_back(std::stod(field));
            }
            catch (...) {
                std::cerr << "Invalid CSV value in "
                          << filename << std::endl;
                return false;
            }
        }

        if (values.size() < 19) {
            std::cerr << "Incorrect number of columns in "
                      << filename << std::endl;
            return false;
        }

        const double E = values[0];
        const double EN = (100. * E / numberDensity) * 1.e21;

        data.Efield.push_back(E);
        data.EN.push_back(EN);

        data.velocity.push_back(values[1]);
        data.alpha.push_back(values[4]);
        data.eta.push_back(values[7]);
        data.effective.push_back(values[10]);
        data.diffusionL.push_back(values[13]);
        data.diffusionT.push_back(values[16]);

        data.velocityErr.push_back(values[2]);
        data.alphaErr.push_back(values[5]);
        data.etaErr.push_back(values[8]);
        data.effectiveErr.push_back(values[11]);
        data.diffusionLErr.push_back(values[14]);
        data.diffusionTErr.push_back(values[17]);

        if (values[2] > 0. || values[5] > 0. || values[8] > 0. ||
            values[14] > 0. || values[17] > 0.) {
            ++nonZeroErrorCount;
        }
    }

    file.close();

    std::cout << "Loaded " << data.Efield.size()
              << " points from " << filename
              << " (rows with non-zero errors: " << nonZeroErrorCount << ")"
              << std::endl;

    return !data.Efield.empty();
}

// Draw full-range linear graph (every point included) + optional inset zoom box.
void PlotComparison(
    const std::vector<TransportData>& gases,
    const std::string& title,
    const std::string& yTitle,
    const std::string& filename,
    int quantity,
    const InsetConfig& inset = InsetConfig{}) {

    TCanvas* canvas =
        new TCanvas(filename.c_str(), title.c_str(), 1500, 880);

    canvas->SetLeftMargin(0.12);
    canvas->SetRightMargin(0.04);
    canvas->SetBottomMargin(0.13);
    canvas->SetTopMargin(0.09);

    TMultiGraph* mg = new TMultiGraph();

    // Place legend in an open corner clear of both main curves and inset pads.
    TLegend* legend = nullptr;
    if (quantity == 0 || quantity == 1) {
        // Drift Velocity & Townsend: Top-left
        legend = new TLegend(0.145, 0.735, 0.315, 0.895);
    } else if (quantity == 3) {
        // Effective Townsend: Bottom-right
        legend = new TLegend(0.775, 0.155, 0.945, 0.315);
    } else {
        // Attachment & Diffusions: Top-right
        legend = new TLegend(0.775, 0.735, 0.945, 0.895);
    }

    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextSize(0.028);
    legend->SetMargin(0.22);

    // Distinct high-contrast colours & marker styles for 5 mixtures.
    const int colors[] = {
        TColor::GetColor("#2B7BBA"),  // Standard: Clear blue
        TColor::GetColor("#D9534F"),  // CO2 10%: Clear red/coral
        TColor::GetColor("#3B9C55"),  // CO2 15%: Clear green
        TColor::GetColor("#8E44AD"),  // HFO 10%: Purple
        TColor::GetColor("#E67E22")   // HFO 15%: Amber/orange
    };
    const int markerStyles[] = {20, 25, 26, 21, 22};

    std::vector<TGraphErrors*> mainGraphs;

    for (std::size_t j = 0; j < gases.size(); ++j) {

        const TransportData& d = gases[j];

        const std::vector<double>* y = nullptr;
        const std::vector<double>* yErrors = nullptr;

        switch (quantity) {
            case 0: y = &d.velocity;   yErrors = &d.velocityErr;   break;
            case 1: y = &d.alpha;      yErrors = &d.alphaErr;      break;
            case 2: y = &d.eta;        yErrors = &d.etaErr;        break;
            case 3: y = &d.effective;  yErrors = &d.effectiveErr;  break;
            case 4: y = &d.diffusionL; yErrors = &d.diffusionLErr; break;
            case 5: y = &d.diffusionT; yErrors = &d.diffusionTErr; break;
        }

        const std::vector<double>& xValues =
            (quantity == 4 || quantity == 5)
            ? d.Efield : d.EN;

        std::vector<double> xErrors(xValues.size(), 0.0);

        TGraphErrors* graph = new TGraphErrors(
            static_cast<int>(xValues.size()),
            xValues.data(),
            y->data(),
            xErrors.data(),
            yErrors->data()
        );

        const int cIdx = static_cast<int>(j % 5);
        graph->SetLineColor(colors[cIdx]);
        graph->SetLineWidth(2);
        graph->SetLineStyle(1); // All solid lines

        graph->SetMarkerColor(colors[cIdx]);
        graph->SetMarkerStyle(markerStyles[cIdx]);
        graph->SetMarkerSize(0.75);

        mg->Add(graph, "LPE");
        legend->AddEntry(graph, d.name.c_str(), "lpe");
        mainGraphs.push_back(graph);
    }

    std::string xTitle = "Reduced Electric Field E/N (Td)";
    if (quantity == 4 || quantity == 5) {
        xTitle = "Electric Field (V/cm)";
    }

    mg->SetTitle((title + ";" + xTitle + ";" + yTitle).c_str());
    mg->Draw("A");

    mg->GetXaxis()->SetNdivisions(510);
    mg->GetYaxis()->SetNdivisions(510);
    mg->GetXaxis()->SetTitleSize(0.044);
    mg->GetYaxis()->SetTitleSize(0.044);
    mg->GetXaxis()->SetLabelSize(0.036);
    mg->GetYaxis()->SetLabelSize(0.036);
    mg->GetXaxis()->SetTitleOffset(1.15);
    mg->GetYaxis()->SetTitleOffset(1.22);

    legend->Draw();

    canvas->SetGrid(1, 1);
    canvas->SetTicks(1, 1);

    // Optional zoomed inset pad inside the empty white space of the canvas.
    if (inset.enabled) {
        TPad* insetPad = new TPad(
            ("inset_" + filename).c_str(),
            inset.title.c_str(),
            inset.padX1, inset.padY1, inset.padX2, inset.padY2
        );
        insetPad->SetFillColor(kWhite);
        insetPad->SetFillStyle(1001);
        insetPad->SetLeftMargin(0.18);
        insetPad->SetRightMargin(0.05);
        insetPad->SetBottomMargin(0.16);
        insetPad->SetTopMargin(0.12);
        insetPad->SetGrid(1, 1);
        insetPad->SetTicks(1, 1);
        insetPad->Draw();
        insetPad->cd();

        TMultiGraph* mgInset = new TMultiGraph();
        for (TGraphErrors* g : mainGraphs) {
            TGraphErrors* gClone = static_cast<TGraphErrors*>(g->Clone());
            gClone->SetMarkerSize(0.85);
            gClone->SetLineWidth(2);
            mgInset->Add(gClone, "LPE");
        }

        mgInset->SetTitle((inset.title + ";" + xTitle + ";" + yTitle).c_str());
        mgInset->SetMinimum(inset.yMin);
        mgInset->SetMaximum(inset.yMax);
        mgInset->Draw("A");
        mgInset->GetXaxis()->SetLimits(inset.xMin, inset.xMax);

        mgInset->GetXaxis()->SetNdivisions(506);
        mgInset->GetYaxis()->SetNdivisions(506);
        mgInset->GetXaxis()->SetLabelSize(0.052);
        mgInset->GetYaxis()->SetLabelSize(0.052);
        mgInset->GetXaxis()->SetTitleSize(0.054);
        mgInset->GetYaxis()->SetTitleSize(0.054);
        mgInset->GetXaxis()->SetTitleOffset(1.15);
        mgInset->GetYaxis()->SetTitleOffset(1.35);

        // Draw dashed y = 0 reference line inside Effective Townsend inset.
        if (quantity == 3 && inset.yMin < 0.0 && inset.yMax > 0.0) {
            TLine* zeroLine = new TLine(inset.xMin, 0.0, inset.xMax, 0.0);
            zeroLine->SetLineColor(kGray + 2);
            zeroLine->SetLineStyle(2);
            zeroLine->SetLineWidth(1);
            zeroLine->Draw("SAME");
        }

        insetPad->Modified();
        insetPad->Update();
        canvas->cd(); // Return focus to full canvas before saving.
    }

    canvas->Modified();
    canvas->Update();
    canvas->SaveAs((filename + ".png").c_str());
}

int main(int argc, char* argv[]) {

    TApplication app("app", &argc, argv);

    gStyle->SetOptStat(0);
    gStyle->SetEndErrorSize(4);

    const double kB = 1.380649e-23;
    const double pressure = 101325.;
    const double temperature = 293.15;
    const double numberDensity = pressure / (kB * temperature);

    std::vector<TransportData> gases(5);
    gases[0].name = "Standard";
    gases[1].name = "CO_{2} 10%";
    gases[2].name = "CO_{2} 15%";
    gases[3].name = "HFO 10%";
    gases[4].name = "HFO 15%";

    if (!ReadCSV("rpc_transport_Standard.csv", gases[0], numberDensity)) return 1;
    if (!ReadCSV("rpc_transport_CO2_10.csv",   gases[1], numberDensity)) return 1;
    if (!ReadCSV("rpc_transport_CO2_15.csv",   gases[2], numberDensity)) return 1;
    if (!ReadCSV("rpc_transport_HFO_10.csv",   gases[3], numberDensity)) return 1;
    if (!ReadCSV("rpc_transport_HFO_15.csv",   gases[4], numberDensity)) return 1;

    std::cout << "\nAll five CSV files loaded successfully.\n";

    // 1. Drift Velocity (full range, no inset needed)
    PlotComparison(
        gases,
        "Electron Drift Velocity",
        "Drift Velocity v_{d} (cm/ns)",
        "rpc_velocity",
        0
    );

    // 2. Electron Townsend Coefficient (full range + inset on 140 - 220 Td)
    InsetConfig townsendInset;
    townsendInset.enabled = true;
    townsendInset.padX1 = 0.15; townsendInset.padY1 = 0.31;
    townsendInset.padX2 = 0.54; townsendInset.padY2 = 0.69;
    townsendInset.xMin  = 140.0; townsendInset.xMax = 220.0;
    townsendInset.yMin  = 0.0;   townsendInset.yMax = 250.0;
    townsendInset.title = "Zoom: 140 - 220 Td";

    PlotComparison(
        gases,
        "Electron Townsend Coefficient",
        "Townsend Coefficient #alpha (cm^{-1})",
        "rpc_townsend",
        1,
        townsendInset
    );

    // 3. Electron Attachment Coefficient (full range + inset on 10 - 65 Td)
    InsetConfig attachmentInset;
    attachmentInset.enabled = true;
    attachmentInset.padX1 = 0.34; attachmentInset.padY1 = 0.23;
    attachmentInset.padX2 = 0.76; attachmentInset.padY2 = 0.69;
    attachmentInset.xMin  = 10.0; attachmentInset.xMax = 65.0;
    attachmentInset.yMin  = 0.0;  attachmentInset.yMax = 36000.0;
    attachmentInset.title = "Zoom: 10 - 65 Td";

    PlotComparison(
        gases,
        "Electron Attachment Coefficient",
        "Attachment Coefficient #eta (cm^{-1})",
        "rpc_attachment",
        2,
        attachmentInset
    );

    // 4. Effective Townsend Coefficient (full range + inset on 90 - 250 Td)
    InsetConfig effInset;
    effInset.enabled = true;
    effInset.padX1 = 0.34; effInset.padY1 = 0.35;
    effInset.padX2 = 0.76; effInset.padY2 = 0.81;
    effInset.xMin  = 90.0;  effInset.xMax = 250.0;
    effInset.yMin  = -400.0; effInset.yMax = 380.0;
    effInset.title = "Zoom: 90 - 250 Td (Operating Region)";

    PlotComparison(
        gases,
        "Effective Townsend Coefficient",
        "Effective Townsend #alpha - #eta (cm^{-1})",
        "rpc_effective_townsend",
        3,
        effInset
    );

    // 5. Longitudinal Diffusion (full range, no inset needed)
    PlotComparison(
        gases,
        "Longitudinal Electron Diffusion",
        "Longitudinal Diffusion D_{L} (#sqrt{cm})",
        "rpc_diffusion_longitudinal",
        4
    );

    // 6. Transverse Diffusion (full range, no inset needed)
    PlotComparison(
        gases,
        "Transverse Electron Diffusion",
        "Transverse Diffusion D_{T} (#sqrt{cm})",
        "rpc_diffusion_transverse",
        5
    );

    std::cout << "\nAll six comparison plots (.png) generated.\n";

    app.Run(true);

    return 0;
}

//compiling and plotting
g++ -std=c++17 -O2 plot_transport.C $(root-config --cflags --libs) -o plot_transport
./plot_transport
