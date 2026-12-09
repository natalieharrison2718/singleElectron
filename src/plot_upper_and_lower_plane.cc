#include <TBox.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TNamed.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "EventNtuple/inc/CrvHitInfoReco.hh"

namespace UpperLowerPlane {

bool finite3(double x, double y, double z)
{
    return std::isfinite(x) &&
           std::isfinite(y) &&
           std::isfinite(z);
}

struct Range {
    double low;
    double high;

    void include(double value)
    {
        low = std::min(low, value);
        high = std::max(high, value);
    }

    void pad()
    {
        const double margin =
            std::max(10.0, 0.02 * (high - low));

        low -= margin;
        high += margin;
    }
};

} // namespace UpperLowerPlane


using namespace mu2e;
using namespace UpperLowerPlane;

int main(int argc, char* argv[])
{
    if (argc < 2 || argc > 3) {
        std::cerr
            << "Usage: " << argv[0]
            << " INPUT.root [OUTPUT_PREFIX]\n";
        return 1;
    }

    if (gSystem->Load("libeventntuple_dict") < 0) {
        std::cerr << "Error: could not load the EventNtuple ROOT dictionary.\n";
        return 1;
    }

    const char* inputFile = argv[1];

    const double lowerY = 2653.0;
    const double planeTolerance = 1.0;
    const double upperYmin = 4736.0;
    const double upperYmax = 4843.775;
    const int upperSectorType = 1;

    const char* outputPrefix =
        argc == 3 ? argv[2] : "upper_and_lower_plane";

    const char* treeName = "outTree";
    const bool logZ = false;
    const bool shiftedFrame = true;
    const bool printTiming = true;


    if (!std::isfinite(lowerY) ||
        !std::isfinite(planeTolerance) ||
        planeTolerance <= 0 ||
        !std::isfinite(upperYmin) ||
        !std::isfinite(upperYmax) ||
        upperYmin >= upperYmax) {
        throw std::runtime_error(
            "Invalid plane/window parameters");
    }

    // Supplied run1a geometry: 17 T1 and 3 T2 modules.
    // Transform only geometry; ntuple coordinates are already in this frame.
    const double dx = shiftedFrame ? 3904.0 : 0.0;
    const double dz = shiftedFrame ? -10171.0 : 0.0;

    const double topXmin = -6904.0 + dx;
    const double topXmax =  -904.0 + dx;
    const double topZmin =  3962.40 + dz;
    const double topZmax = 20614.74 + dz;

    std::unique_ptr<TFile> input(
        TFile::Open(inputFile, "READ"));

    if (!input || input->IsZombie())
        throw std::runtime_error("Cannot open input ROOT file");

    auto* tree = dynamic_cast<TTree*>(input->Get(treeName));

    if (!tree)
        throw std::runtime_error("Cannot find requested TTree");

    if (tree->GetEntries() == 0)
        throw std::runtime_error("Input tree is empty");

    for (const char* name : {
             "plane_pos_x", "plane_pos_y", "plane_pos_z",
             "trkfit_time", "crvcoincs_reco"}) {
        if (!tree->GetBranch(name)) {
            throw std::runtime_error(
                std::string("Missing branch: ") + name);
        }
    }

    TTreeReader reader(tree);

    TTreeReaderValue<Float_t> px(reader, "plane_pos_x");
    TTreeReaderValue<Float_t> py(reader, "plane_pos_y");
    TTreeReaderValue<Float_t> pz(reader, "plane_pos_z");
    TTreeReaderValue<Float_t> trackTime(reader, "trkfit_time");

    TTreeReaderValue<std::vector<mu2e::CrvHitInfoReco>>
        crvcoincs(reader, "crvcoincs_reco");

    std::unique_ptr<TTreeReaderValue<Bool_t>> planeValid;

    if (tree->GetBranch("plane_valid")) {
        planeValid.reset(
            new TTreeReaderValue<Bool_t>(reader, "plane_valid"));
    }

    auto validate = [&]() {
        if (px.GetSetupStatus() < 0 ||
            py.GetSetupStatus() < 0 ||
            pz.GetSetupStatus() < 0 ||
            trackTime.GetSetupStatus() < 0 ||
            crvcoincs.GetSetupStatus() < 0 ||
            (planeValid && planeValid->GetSetupStatus() < 0)) {
            throw std::runtime_error(
                "ROOT branch setup/type mismatch. "
                "Check the CrvHitInfoReco header/dictionary.");
        }
    };

    auto available = [&]() {
        return finite3(*px, *py, *pz) &&
               (!planeValid || **planeValid);
    };

    auto onPlane = [&]() {
        return available() &&
               std::abs(*py - lowerY) <= planeTolerance;
    };

    auto isUpper = [&](const mu2e::CrvHitInfoReco& coinc) {
        return finite3(
                   coinc.pos.X(),
                   coinc.pos.Y(),
                   coinc.pos.Z()) &&
               coinc.pos.Y() >= upperYmin &&
               coinc.pos.Y() <= upperYmax &&
               (upperSectorType < 0 ||
                coinc.sectorType == upperSectorType);
    };

    // Evaluate ALL coincidence times before deciding which objects to plot.
    auto eventVeto = [&](bool print) {
        if (!std::isfinite(*trackTime)) {
            throw std::runtime_error(
                "Nonfinite trkfit_time at entry " +
                std::to_string(reader.GetCurrentEntry()));
        }

        bool veto = false;
        std::size_t index = 0;

        for (const mu2e::CrvHitInfoReco& coinc : *crvcoincs) {
            const double dt =
                double(*trackTime) - double(coinc.time);

            if (!std::isfinite(dt)) {
                throw std::runtime_error(
                    "Nonfinite coincidence time difference at entry " +
                    std::to_string(reader.GetCurrentEntry()) +
                    ", coincidence " + std::to_string(index));
            }

            const bool matches = dt > 0.0 && dt < 150.0;
            veto = veto || matches;

            if (print) {
                std::cout
                    << "Entry " << reader.GetCurrentEntry()
                    << " | coincidence " << index
                    << " | trkfit_time = " << *trackTime
                    << " | coinc.time = " << coinc.time
                    << " | dt = " << dt
                    << " | match = " << matches
                    << " | sectorType = " << coinc.sectorType
                    << " | position = ("
                    << coinc.pos.X() << ", "
                    << coinc.pos.Y() << ", "
                    << coinc.pos.Z() << ")\n";
            }

            ++index;
        }

        if (print) {
            std::cout
                << "Entry " << reader.GetCurrentEntry()
                << " | coincidences = " << crvcoincs->size()
                << " | event veto = " << veto << '\n';
        }

        // Empty collections leave veto=false.
        return veto;
    };

    Range lowerX{topXmin, topXmax};
    Range lowerZ{topZmin, topZmax};
    Range upperX{topXmin, topXmax};
    Range upperZ{topZmin, topZmax};

    const double inf = std::numeric_limits<double>::infinity();
    Range observedLowerY{inf, -inf};
    Range observedRecoY{inf, -inf};

    // First pass: determine histogram ranges.
    while (reader.Next()) {
        validate();
        const bool veto = eventVeto(false);

        if (available())
            observedLowerY.include(*py);

        if (onPlane()) {
            lowerX.include(*px);
            lowerZ.include(*pz);
        }

        for (const mu2e::CrvHitInfoReco& coinc : *crvcoincs) {
            if (std::isfinite(coinc.pos.Y()))
                observedRecoY.include(coinc.pos.Y());

            if (veto && isUpper(coinc)) {
                upperX.include(coinc.pos.X());
                upperZ.include(coinc.pos.Z());
            }
        }
    }

    if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd)
        throw std::runtime_error("ROOT read failed during range scan");

    lowerX.pad();
    lowerZ.pad();
    upperX.pad();
    upperZ.pad();

    TH2D all(
        "lower_all_work",
        "All lower-plane truth crossings;z [mm];x [mm]",
        160, lowerZ.low, lowerZ.high,
        120, lowerX.low, lowerX.high);

    TH2D remaining(
        "lower_remaining_work",
        "Lower crossings after removing timing-vetoed events;"
        "z [mm];x [mm]",
        160, lowerZ.low, lowerZ.high,
        120, lowerX.low, lowerX.high);

    TH1D lowerYhist(
        "lower_y_work",
        "Remaining lower-plane y coordinates;y [mm];Entries / bin",
        100,
        lowerY - 1.1 * planeTolerance,
        lowerY + 1.1 * planeTolerance);

    TH2D upper(
        "upper_work",
        "Upper coincidences in timing-vetoed events;z [mm];x [mm]",
        160, upperZ.low, upperZ.high,
        120, upperX.low, upperX.high);

    TH1D upperYhist(
        "upper_y_work",
        "Upper coincidence y in timing-vetoed events;"
        "y [mm];Coincidences / bin",
        100, upperYmin - 5.0, upperYmax + 5.0);

    for (TH1* h : std::vector<TH1*>{
             &all, &remaining, &lowerYhist, &upper, &upperYhist}) {
        h->SetDirectory(nullptr);
    }

    Long64_t entries = 0;
    Long64_t unavailable = 0;
    Long64_t offPlane = 0;
    Long64_t nLower = 0;
    Long64_t removed = 0;
    Long64_t kept = 0;
    Long64_t rawCoincidences = 0;
    Long64_t rawUpperCoincidences = 0;
    Long64_t plottedUpperCoincidences = 0;
    Long64_t plottedUpperEvents = 0;
    Long64_t timingEvents = 0;
    Long64_t emptyEvents = 0;

    reader.Restart();

    // Second pass: fill histograms.
    while (reader.Next()) {
        validate();
        ++entries;

        const bool veto = eventVeto(printTiming);
        timingEvents += veto;

        if (crvcoincs->empty())
            ++emptyEvents;

        bool plottedUpper = false;

        for (const mu2e::CrvHitInfoReco& coinc : *crvcoincs) {
            ++rawCoincidences;

            if (!isUpper(coinc))
                continue;

            ++rawUpperCoincidences;

            // Plot upper objects only if ANY coincidence in this event
            // passed timing. This object's own time need not pass.
            if (!veto)
                continue;

            plottedUpper = true;
            ++plottedUpperCoincidences;

            upper.Fill(coinc.pos.Z(), coinc.pos.X());
            upperYhist.Fill(coinc.pos.Y());
        }

        plottedUpperEvents += plottedUpper;

        // Upper histograms are independent of lower-coordinate availability.
        if (!available()) {
            ++unavailable;
            continue;
        }

        if (!onPlane()) {
            ++offPlane;
            continue;
        }

        ++nLower;
        all.Fill(*pz, *px);

        if (veto) {
            ++removed;
        } else {
            ++kept;
            remaining.Fill(*pz, *px);
            lowerYhist.Fill(*py);
        }
    }

    if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd)
        throw std::runtime_error("ROOT read failed while filling histograms");

    const std::string base = outputPrefix;

    std::unique_ptr<TFile> output(
        TFile::Open((base + ".root").c_str(), "CREATE"));

    if (!output || output->IsZombie()) {
        throw std::runtime_error(
            "Cannot create output ROOT file; use a fresh outputPrefix");
    }

    // Detached clones keep the canvas usable after this function returns.
    auto* hAll =
        static_cast<TH2D*>(all.Clone("lower_all"));

    auto* hRemaining =
        static_cast<TH2D*>(
            remaining.Clone("lower_without_timing_veto"));

    auto* hLowerY =
        static_cast<TH1D*>(
            lowerYhist.Clone("remaining_plane_y"));

    auto* hUpper =
        static_cast<TH2D*>(
            upper.Clone("upper_hatch_vetoed_events"));

    auto* hUpperY =
        static_cast<TH1D*>(
            upperYhist.Clone("upper_hatch_y_vetoed_events"));

    for (TH1* h : std::vector<TH1*>{
             hAll, hRemaining, hLowerY, hUpper, hUpperY}) {
        h->SetDirectory(nullptr);
    }

    gStyle->SetOptStat(0);
    gStyle->SetPalette(kViridis);

    const double lowerMax = std::max(1.0, hAll->GetMaximum());
    hAll->SetMaximum(lowerMax);
    hRemaining->SetMaximum(lowerMax);

    for (TH2D* h : {hAll, hRemaining, hUpper}) {
        h->GetXaxis()->SetNdivisions(505);
        h->GetYaxis()->SetNdivisions(505);
        h->GetZaxis()->SetTitle(
            h == hUpper ? "Coincidences / bin" : "Entries / bin");

        if (logZ) {
            h->SetMinimum(0.5);
            if (h->GetMaximum() <= 0.5)
                h->SetMaximum(1.0);
        }
    }

    auto* canvas = new TCanvas(
        "upper_lower_canvas", "Upper and lower planes", 1800, 1100);

    canvas->Divide(3, 2);

    auto rectangle = [](
        double zlo, double xlo,
        double zhi, double xhi,
        int style)
    {
        auto* box = new TBox(zlo, xlo, zhi, xhi);
        box->SetFillStyle(0);
        box->SetLineColor(kGray + 1);
        box->SetLineStyle(style);
        box->SetLineWidth(2);
        box->Draw("SAME");
    };

    for (int panel = 1; panel <= 2; ++panel) {
        auto* pad = canvas->cd(panel);
        pad->SetRightMargin(0.17);
        if (logZ)
            pad->SetLogz();

        (panel == 1 ? hAll : hRemaining)->Draw("COLZ");

        // Reference outline only: no lower-module acceptance cut.
        rectangle(topZmin, topXmin, topZmax, topXmax, 2);
    }

    canvas->cd(3);
    hLowerY->Draw("HIST");

    auto* upperPad = canvas->cd(4);
    upperPad->SetRightMargin(0.17);
    if (logZ)
        upperPad->SetLogz();

    hUpper->Draw("COLZ");

    // Twenty projected scintillator envelopes, including layer staggering.
    for (int module = 0; module < 20; ++module) {
        const double firstZ = 4114.07 + 826.50 * module + dz;

        rectangle(
            firstZ - 151.67, topXmin,
            firstZ + 797.17, topXmax,
            1);
    }

    canvas->cd(5);
    hUpperY->Draw("HIST");

    canvas->cd(6);
    auto* text = new TLatex();
    text->SetNDC();
    text->SetTextSize(0.034);

    double lineY = 0.92;
    auto line = [&](const std::string& value) {
        text->DrawLatex(0.05, lineY, value.c_str());
        lineY -= 0.082;
    };

    line("Snapshot entries: " + std::to_string(entries));
    line("Valid lower crossings: " + std::to_string(nLower));
    line("Removed lower crossings: " + std::to_string(removed));
    line("Remaining lower crossings: " + std::to_string(kept));
    line("Upper coincidences plotted: " +
         std::to_string(plottedUpperCoincidences));
    line("No lower-module cuts applied");
    line("Veto: ANY coincidence with 0 < track time - time < 150");
    line("Upper plots require the event veto");
    line("Dashed outline: projected upper-module footprint");

    canvas->Modified();
    canvas->Update();

    output->cd();

    for (TH1* h : std::vector<TH1*>{
             hAll, hRemaining, hLowerY, hUpper, hUpperY}) {
        h->Write();
    }

    canvas->Write();

    std::ostringstream settings;
    settings
        << "lowerY=" << lowerY
        << "; planeTolerance=" << planeTolerance
        << "; upperYmin=" << upperYmin
        << "; upperYmax=" << upperYmax
        << "; upperSectorType=" << upperSectorType
        << "; shiftedFrame=" << shiftedFrame
        << "; geometry=crv_counters_run1a_v01"
        << "; veto=ANY coincidence with 0<trkfit_time-coinc.time<150"
        << "; upperPlots=upper-region objects in vetoed events";

    TNamed metadata("configuration", settings.str().c_str());
    metadata.Write();
    output->Close();

    canvas->SaveAs((base + ".png").c_str());
    canvas->SaveAs((base + ".pdf").c_str());

    std::cout
        << "\n===== Summary ====="
        << "\nSnapshot entries: " << entries
        << "\nEntries with no coincidences: " << emptyEvents
        << "\nRaw coincidences: " << rawCoincidences
        << "\nUpper-region coincidences before timing: "
        << rawUpperCoincidences
        << "\nUpper coincidences plotted in vetoed events: "
        << plottedUpperCoincidences
        << "\nEvents contributing to upper plots: "
        << plottedUpperEvents
        << "\nEvents with any timing match: " << timingEvents
        << "\nUnavailable/nonfinite plane coordinates: " << unavailable
        << "\nAvailable crossings outside lower y window: " << offPlane
        << "\nValid lower crossings: " << nLower
        << "\nRemoved lower crossings: " << removed
        << "\nRemaining lower crossings: " << kept
        << "\nCheck: " << nLower << " = "
        << removed << " + " << kept << '\n';

    if (std::isfinite(observedLowerY.low)) {
        std::cout
            << "Available plane_pos_y range: ["
            << observedLowerY.low << ", "
            << observedLowerY.high << "] mm\n";
    }

    if (std::isfinite(observedRecoY.low)) {
        std::cout
            << "All finite reconstructed coincidence y range: ["
            << observedRecoY.low << ", "
            << observedRecoY.high << "] mm\n";
    }

    if (!nLower) {
        std::cerr
            << "WARNING: no valid lower crossings at requested y.\n";
    }

    if (!rawUpperCoincidences) {
        std::cerr
            << "WARNING: no coincidences pass the upper y/sector selection.\n";
    } else if (!plottedUpperCoincidences) {
        std::cerr
            << "WARNING: upper coincidences exist, but none belong "
            << "to timing-vetoed events.\n";
    }

    std::cout
        << "Timing checks all coincidences, regardless of region.\n"
        << "Empty coincidence collections do not veto an event.\n"
        << "Upper plots use event-level timing, not per-object timing.\n"
        << "Counts are per snapshot entry, not deduplicated muons.\n"
        << "plane_valid indicates availability, not truth association.\n"
        << "Saved " << base << ".root, .png and .pdf\n";

    return 0;
}
