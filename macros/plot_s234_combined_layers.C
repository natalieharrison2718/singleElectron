// plot_s234_combined_layers.C
//
// Self-contained ROOT macro: S1 inefficiency vs PE threshold for the combined
// (side 0 OR side 1) response of each individual S1 layer (0..3) plus the
// ">= MIN_LAYERS of N" reference, read from an <prefix>_inefficiencyVsPE.root
// file written by src/efficiencyMTMulti.cc.
//
// Usage (batch):
//   root -l -b -q 'macros/plot_s234_combined_layers.C("plots/efficiency/S234_inefficiencyVsPE.root")'
//   root -l -b -q 'macros/plot_s234_combined_layers.C("plots/efficiency/S234_distanceLT100mm_inefficiencyVsPE.root", "out/S234_dLT100_layers")'
//
// Arguments:
//   inputPath              ROOT file (not a directory) containing tree "inefficiency".
//   outputStem             Optional. Default: input path without ".root" plus
//                          "_combinedLayers". Writes <stem>.pdf and <stem>.png.
//   selectionLabelOverride Optional. Used ONLY for legacy files without the
//                          "sampleSelection" metadata tree; ignored otherwise.
//   showDetails            Optional (default true): denominator / confidence line.
//
// Nothing is hardcoded about the sample: the graph prefix, denominator, PE
// thresholds, layer count and confidence level come from the file. Files with
// metadata are labelled from it. Legacy files (no metadata) are labelled
// "selection unknown" unless the caller supplies a label: before the metadata
// was added, S234_inefficiencyVsPE.root held the inclusive d <= 100 mm sample,
// so such a file must never be presented as "no cut".
//
// Plotted values are the stored counts and stored Clopper-Pearson endpoints;
// zero-failure points are drawn as open down-triangles at the stored upper
// limit (never as zeros on the log axis). Returns 0 on success, 1 on error.

#include <TAxis.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace s234plot {

using ReaderValues = std::initializer_list<const ROOT::Internal::TTreeReaderValueBase*>;

struct Row {
    std::string mode, selectionType;
    int requiredLayers = 0, layerIndex = -1, sideIndex = -1, peThreshold = 0;
    long long total = 0, passes = 0, failures = 0;
    double inefficiency = 0, lower = 0, upper = 0, confidence = 0;
};

struct Metadata {
    bool present = false;
    std::string prefix, label, tag;
    bool cutEnabled = false, cutInclusive = false;
    bool qCut = false, timingCut = false, s1Required = false;
    double cutMM = std::numeric_limits<double>::quiet_NaN();
    double confidence = std::numeric_limits<double>::quiet_NaN();
    long long total = -1;
    int firstPE = -1, lastPE = -1, nThresholds = -1, minLayers = -1, nLayers = -1;
};

struct Series {
    std::string label;
    int layer = -1; // -1 = multiplicity reference
    std::vector<Row> rows;
};

inline std::string number(double value)
{
    std::ostringstream text;
    text.precision(10);
    text << value;
    return text.str();
}

inline bool sameDouble(double a, double b)
{
    return std::fabs(a - b) <= 1e-12 * std::max(1.0, std::fabs(a));
}

inline bool checkSetup(ReaderValues values, const char* tree, std::string& error)
{
    for (const auto* value : values) {
        if (value->GetSetupStatus() < 0) {
            error = std::string(tree) + " branch missing or mistyped: " +
                    value->GetBranchName();
            return false;
        }
    }
    return true;
}

// Reads the optional one-entry "sampleSelection" tree.
inline bool readMetadata(TFile& file, Metadata& meta, std::string& error)
{
    auto* tree = dynamic_cast<TTree*>(file.Get("sampleSelection"));
    if (!tree) return true; // legacy file: absence is not an error
    if (tree->GetEntries() != 1) {
        error = "sampleSelection must have exactly one entry";
        return false;
    }
    TTreeReader reader(tree);
    TTreeReaderValue<std::string> prefix(reader, "samplePrefix");
    TTreeReaderValue<std::string> label(reader, "selectionLabel");
    TTreeReaderValue<std::string> tag(reader, "selectionTag");
    TTreeReaderValue<bool> cutEnabled(reader, "distanceCutEnabled");
    TTreeReaderValue<bool> cutInclusive(reader, "distanceCutInclusive");
    TTreeReaderValue<double> cutMM(reader, "distanceCutMM");
    TTreeReaderValue<bool> qCut(reader, "lineFitQCutApplied");
    TTreeReaderValue<bool> timingCut(reader, "timingFitCutApplied");
    TTreeReaderValue<bool> s1Required(reader, "s1RequiredInDenominator");
    TTreeReaderValue<Long64_t> total(reader, "totalCandidates");
    TTreeReaderValue<double> confidence(reader, "confidenceLevel");
    TTreeReaderValue<int> firstPE(reader, "firstPEThreshold");
    TTreeReaderValue<int> lastPE(reader, "lastPEThreshold");
    TTreeReaderValue<int> nThresholds(reader, "nThresholds");
    TTreeReaderValue<int> minLayers(reader, "minLayers");
    TTreeReaderValue<int> nLayers(reader, "nLayers");
    const ReaderValues values{&prefix, &label, &tag, &cutEnabled, &cutInclusive, &cutMM,
                              &qCut, &timingCut, &s1Required, &total, &confidence,
                              &firstPE, &lastPE, &nThresholds, &minLayers, &nLayers};
    const bool read = reader.Next();
    if (!checkSetup(values, "sampleSelection", error)) return false;
    if (!read || reader.GetEntryStatus() != TTreeReader::kEntryValid) {
        error = "cannot read sampleSelection metadata";
        return false;
    }
    meta.present = true;
    meta.prefix = *prefix;
    meta.label = *label;
    meta.tag = *tag;
    meta.cutEnabled = *cutEnabled;
    meta.cutInclusive = *cutInclusive;
    meta.cutMM = *cutMM;
    meta.qCut = *qCut;
    meta.timingCut = *timingCut;
    meta.s1Required = *s1Required;
    meta.total = *total;
    meta.confidence = *confidence;
    meta.firstPE = *firstPE;
    meta.lastPE = *lastPE;
    meta.nThresholds = *nThresholds;
    meta.minLayers = *minLayers;
    meta.nLayers = *nLayers;
    if (meta.cutEnabled && !(std::isfinite(meta.cutMM) && meta.cutMM > 0.0)) {
        error = "sampleSelection: distance cut enabled with an invalid value";
        return false;
    }
    return true;
}

inline bool readRows(TFile& file, std::vector<Row>& rows, std::string& error)
{
    auto* tree = dynamic_cast<TTree*>(file.Get("inefficiency"));
    if (!tree) {
        error = "no TTree 'inefficiency' (not an *_inefficiencyVsPE.root file?)";
        return false;
    }
    TTreeReader reader(tree);
    TTreeReaderValue<std::string> mode(reader, "mode");
    TTreeReaderValue<std::string> selectionType(reader, "selectionType");
    TTreeReaderValue<int> requiredLayers(reader, "requiredLayers");
    TTreeReaderValue<int> layerIndex(reader, "layerIndex");
    TTreeReaderValue<int> sideIndex(reader, "sideIndex");
    TTreeReaderValue<int> peThreshold(reader, "peThreshold");
    TTreeReaderValue<Long64_t> total(reader, "total");
    TTreeReaderValue<Long64_t> passes(reader, "passes");
    TTreeReaderValue<Long64_t> failures(reader, "failures");
    TTreeReaderValue<double> inefficiency(reader, "inefficiency");
    TTreeReaderValue<double> lower(reader, "inefficiencyLower");
    TTreeReaderValue<double> upper(reader, "inefficiencyUpper");
    TTreeReaderValue<double> confidence(reader, "confidenceLevel");
    const ReaderValues values{&mode, &selectionType, &requiredLayers, &layerIndex,
                              &sideIndex, &peThreshold, &total, &passes, &failures,
                              &inefficiency, &lower, &upper, &confidence};
    while (reader.Next()) {
        if (!checkSetup(values, "inefficiency", error)) return false;
        if (reader.GetEntryStatus() != TTreeReader::kEntryValid) {
            error = "cannot read tree 'inefficiency'";
            return false;
        }
        Row row;
        row.mode = *mode;
        row.selectionType = *selectionType;
        row.requiredLayers = *requiredLayers;
        row.layerIndex = *layerIndex;
        row.sideIndex = *sideIndex;
        row.peThreshold = *peThreshold;
        row.total = *total;
        row.passes = *passes;
        row.failures = *failures;
        row.inefficiency = *inefficiency;
        row.lower = *lower;
        row.upper = *upper;
        row.confidence = *confidence;
        rows.push_back(row);
    }
    if (!checkSetup(values, "inefficiency", error)) return false;
    if (rows.empty() || tree->GetEntries() != static_cast<Long64_t>(rows.size())) {
        error = "tree 'inefficiency' is empty or unreadable";
        return false;
    }
    return true;
}

// Per-row accounting and interval sanity; the denominator must be fixed.
inline bool validateRows(const std::vector<Row>& rows, std::string& error)
{
    const Row& first = rows.front();
    for (const auto& row : rows) {
        if (row.mode != first.mode) { error = "mixed 'mode' values"; return false; }
        if (row.total != first.total) {
            error = "denominator differs between rows (expected one fixed N_cand)";
            return false;
        }
        if (!sameDouble(row.confidence, first.confidence) ||
            !(row.confidence > 0.0 && row.confidence < 1.0)) {
            error = "inconsistent or invalid confidence level";
            return false;
        }
        if (row.total < 0 || row.passes < 0 || row.failures < 0 ||
            row.passes + row.failures != row.total) {
            error = "pass + fail != total";
            return false;
        }
        if (row.total == 0) continue; // undefined inefficiency, nothing drawn
        const double expected = static_cast<double>(row.failures) / row.total;
        if (!std::isfinite(row.inefficiency) || !std::isfinite(row.lower) ||
            !std::isfinite(row.upper) || !sameDouble(row.inefficiency, expected) ||
            row.lower < 0.0 || row.upper > 1.0 + 1e-12 ||
            row.lower > row.inefficiency + 1e-12 || row.inefficiency > row.upper + 1e-12) {
            error = "inefficiency or stored interval inconsistent with counts";
            return false;
        }
        if (row.failures == 0 && !(row.upper > 0.0)) {
            error = "zero-failure row without a positive stored upper limit";
            return false;
        }
    }
    return true;
}

inline std::string metadataLabel(const Metadata& meta)
{
    std::string text = !meta.cutEnabled
        ? "No distance cut: all valid unambiguous S2/S3/S4 candidates"
        : "S3 distance from S2-S4 line d " +
              std::string(meta.cutInclusive ? "#leq " : "< ") + number(meta.cutMM) +
              " mm" + (meta.cutInclusive ? "" : " (strict)");
    if (!meta.qCut && !meta.timingCut) {
        text += "; no Q or timing-fit cut";
    } else {
        text += std::string("; ") + (meta.qCut ? "Q cut applied" : "") +
                (meta.qCut && meta.timingCut ? ", " : "") +
                (meta.timingCut ? "timing-fit cut applied" : "");
    }
    return text;
}

inline bool endsWith(const std::string& text, const std::string& suffix)
{
    return text.size() > suffix.size() &&
           text.compare(text.size() - suffix.size(), suffix.size(), suffix) == 0;
}

inline std::string defaultStem(std::string input)
{
    if (endsWith(input, ".root")) input.erase(input.size() - 5);
    return input + "_combinedLayers";
}

inline std::string stripImageExtension(std::string stem)
{
    if (endsWith(stem, ".pdf") || endsWith(stem, ".png")) stem.erase(stem.size() - 4);
    return stem;
}

} // namespace s234plot

int plot_s234_combined_layers(const char* inputPath, const char* outputStem = "",
                              const char* selectionLabelOverride = "",
                              bool showDetails = true)
{
    using namespace s234plot;
    const auto failWith = [](const std::string& what) {
        std::cerr << "plot_s234_combined_layers: ERROR: " << what << '\n';
        return 1;
    };
    const std::string input = inputPath ? inputPath : "";
    if (input.empty()) return failWith("no input ROOT file given");
    Long_t id = 0, flags = 0, modified = 0;
    Long64_t size = 0;
    if (gSystem->GetPathInfo(input.c_str(), &id, &size, &flags, &modified) != 0) {
        return failWith("input file does not exist: " + input);
    }
    if (flags & 2) return failWith("input is a directory, expected a ROOT file: " + input);

    // Read everything, then close the file before drawing.
    std::vector<Row> rows;
    Metadata meta;
    {
        std::unique_ptr<TFile> file(TFile::Open(input.c_str(), "READ"));
        if (!file || file->IsZombie()) return failWith("cannot open " + input);
        std::string error;
        if (!readRows(*file, rows, error) || !readMetadata(*file, meta, error)) {
            return failWith(error + " in " + input);
        }
        file->Close();
    }
    gROOT->cd();
    std::string error;
    if (!validateRows(rows, error)) return failWith(error + " in " + input);

    // Combined (side 0 OR side 1) series: single layers + multiplicity reference.
    std::map<int, Series> layers;
    Series reference;
    std::set<std::string> referenceTypes;
    for (const auto& row : rows) {
        if (row.sideIndex != 0) continue;
        if (row.selectionType == "single_layer" && row.layerIndex >= 0) {
            auto& series = layers[row.layerIndex];
            series.layer = row.layerIndex;
            series.label = "layer " + std::to_string(row.layerIndex);
            series.rows.push_back(row);
        } else if (row.selectionType.rfind("nominal_at_least_", 0) == 0 &&
                   row.layerIndex == -1) {
            referenceTypes.insert(row.selectionType);
            reference.rows.push_back(row);
        }
    }
    if (referenceTypes.size() != 1) {
        return failWith("expected exactly one nominal_at_least_M_of_N reference series");
    }
    if (layers.empty()) return failWith("no single_layer combined series found");
    const int nLayers = static_cast<int>(layers.size());
    if (layers.begin()->first != 0 || layers.rbegin()->first != nLayers - 1) {
        return failWith("single-layer indices are not contiguous from 0");
    }
    const int minLayers = reference.rows.front().requiredLayers;
    reference.label = "#geq" + std::to_string(minLayers) + " of " +
                      std::to_string(nLayers) + " layers";

    std::vector<Series*> allSeries;
    for (auto& entry : layers) allSeries.push_back(&entry.second);
    allSeries.push_back(&reference);
    std::vector<int> thresholds;
    for (auto* series : allSeries) {
        auto& seriesRows = series->rows;
        std::sort(seriesRows.begin(), seriesRows.end(),
                  [](const Row& a, const Row& b) { return a.peThreshold < b.peThreshold; });
        std::vector<int> seriesThresholds;
        for (std::size_t i = 0; i < seriesRows.size(); ++i) {
            seriesThresholds.push_back(seriesRows[i].peThreshold);
            if (i > 0 && seriesRows[i].peThreshold == seriesRows[i - 1].peThreshold) {
                return failWith("duplicate PE threshold in series " + series->label);
            }
            if (i > 0 && seriesRows[i].failures < seriesRows[i - 1].failures) {
                return failWith("failures decrease with PE threshold in " + series->label);
            }
        }
        if (thresholds.empty()) {
            thresholds = seriesThresholds;
        } else if (seriesThresholds != thresholds) {
            return failWith("series have different PE threshold grids");
        }
    }
    const long long total = rows.front().total;
    const double confidence = rows.front().confidence;

    std::string selection;
    if (meta.present) {
        if (meta.prefix != rows.front().mode || meta.total != total ||
            !sameDouble(meta.confidence, confidence) ||
            meta.nThresholds != static_cast<int>(thresholds.size()) ||
            meta.firstPE != thresholds.front() || meta.lastPE != thresholds.back() ||
            meta.minLayers != minLayers || meta.nLayers != nLayers) {
            return failWith("sampleSelection metadata disagrees with tree 'inefficiency'");
        }
        if (meta.s1Required) return failWith("unexpected S1 requirement in the denominator");
        selection = metadataLabel(meta);
        if (selectionLabelOverride && *selectionLabelOverride) {
            std::cerr << "plot_s234_combined_layers: WARNING: file has selection metadata; "
                         "ignoring the caller label override.\n";
        }
    } else {
        std::cerr << "plot_s234_combined_layers: WARNING: " << input
                  << " has no sampleSelection metadata (legacy file). Sample selection is "
                     "UNKNOWN: older S234_inefficiencyVsPE.root files held the inclusive "
                     "d <= 100 mm sample, not a no-cut sample. Rerun efficiencyMTMulti or "
                     "pass an explicit selection label.\n";
        selection = selectionLabelOverride && *selectionLabelOverride
            ? std::string(selectionLabelOverride) + " (label supplied by caller)"
            : "Sample selection unknown (legacy file without selection metadata)";
    }

    // Log-y range from stored positive values only (no fake zeros).
    double yMin = std::numeric_limits<double>::infinity(), yMax = 0.0;
    if (total > 0) {
        for (const auto* series : allSeries) {
            for (const auto& row : series->rows) {
                for (double value : {row.lower, row.inefficiency, row.upper}) {
                    if (std::isfinite(value) && value > 0.0) {
                        yMin = std::min(yMin, value);
                        yMax = std::max(yMax, value);
                    }
                }
            }
        }
    }
    if (!std::isfinite(yMin) || !(yMax > 0.0)) {
        yMin = 1e-4;
        yMax = 1.0;
    }
    yMin *= 0.5;
    // Data occupy the lower 82% of the log axis; the compact legend sits above.
    const double logLow = std::log10(yMin);
    const double logHigh = std::max(std::log10(yMax) + std::log10(2.0), logLow + 1.0);
    yMax = std::pow(10.0, logLow + (logHigh - logLow) / 0.82);

    int step = 1;
    for (std::size_t i = 1; i < thresholds.size(); ++i) {
        const int difference = thresholds[i] - thresholds[i - 1];
        if (i == 1 || difference < step) step = difference;
    }
    const double xMin = thresholds.front() - step;
    const double xMax = thresholds.back() + step;

    const std::string stem = outputStem && *outputStem ? stripImageExtension(outputStem)
                                                        : defaultStem(input);
    const TString directory = gSystem->GetDirName(stem.c_str());
    if (directory.Length() > 0 && gSystem->AccessPathName(directory.Data()) &&
        gSystem->mkdir(directory.Data(), kTRUE) != 0) {
        return failWith(std::string("cannot create output directory ") + directory.Data());
    }

    // Grid appearance is read from gStyle when painting; restored after saving.
    const Color_t gridColor = gStyle->GetGridColor();
    const Style_t gridStyle = gStyle->GetGridStyle();
    const Width_t gridWidth = gStyle->GetGridWidth();
    gStyle->SetGridColor(kGray);
    gStyle->SetGridStyle(3);
    gStyle->SetGridWidth(1);

    // Graphs and legend are owned here and outlive the canvas (reset below).
    std::vector<std::unique_ptr<TObject>> keep;
    auto canvas = std::make_unique<TCanvas>("cS234CombinedLayers", "", 1000, 800);
    canvas->SetLeftMargin(0.13);
    canvas->SetRightMargin(0.04);
    canvas->SetTopMargin(0.17);
    canvas->SetBottomMargin(0.12);
    canvas->SetLogy();
    canvas->SetGridx();
    canvas->SetGridy();
    TH1F* frame = canvas->DrawFrame(xMin, yMin, xMax, yMax, "");
    frame->SetStats(false);
    frame->GetXaxis()->SetTitle("S1 PE threshold (PE)");
    frame->GetYaxis()->SetTitle("Inefficiency");
    for (TAxis* axis : {frame->GetXaxis(), frame->GetYaxis()}) {
        axis->SetTitleSize(0.045);
        axis->SetLabelSize(0.04);
    }
    frame->GetXaxis()->SetTitleOffset(1.15);
    frame->GetYaxis()->SetTitleOffset(1.35);

    const int colors[] = {kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1,
                          kOrange + 7, kCyan + 2, kViolet + 1, kGray + 2};
    const int markers[] = {20, 21, 22, 33, 34, 29, 23, 47};
    auto* legend = new TLegend(0.16, 0.74, 0.62, 0.82);
    keep.emplace_back(legend);
    legend->SetNColumns(3);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextSize(0.028);
    for (std::size_t s = 0; s < allSeries.size(); ++s) {
        const Series& series = *allSeries[s];
        const bool isReference = series.layer < 0;
        const int color = isReference ? static_cast<int>(kBlack) : colors[s % 8];
        const int marker = isReference ? 25 : markers[s % 8];
        auto* measured = new TGraphAsymmErrors();
        auto* limits = new TGraph();
        keep.emplace_back(measured);
        keep.emplace_back(limits);
        if (total > 0) {
            for (const auto& row : series.rows) {
                if (row.failures == 0) {
                    limits->SetPoint(limits->GetN(), row.peThreshold, row.upper);
                    continue;
                }
                const int n = measured->GetN();
                measured->SetPoint(n, row.peThreshold, row.inefficiency);
                measured->SetPointError(n, 0.0, 0.0, row.inefficiency - row.lower,
                                        row.upper - row.inefficiency);
            }
        }
        measured->SetMarkerStyle(marker);
        measured->SetMarkerSize(1.0);
        measured->SetMarkerColor(color);
        measured->SetLineColor(color);
        limits->SetMarkerStyle(32);
        limits->SetMarkerSize(1.1);
        limits->SetMarkerColor(color);
        if (measured->GetN() > 0) measured->Draw("P SAME");
        if (limits->GetN() > 0) limits->Draw("P SAME");
        legend->AddEntry(measured, series.label.c_str(), "lep");
    }
    legend->Draw();
    canvas->RedrawAxis();

    TLatex text;
    text.SetNDC();
    text.SetTextFont(62);
    text.SetTextSize(0.055);
    text.DrawLatex(0.13, 0.925,
                   (rows.front().mode + ": S1 inefficiency, side 0 OR side 1").c_str());
    text.SetTextFont(42);
    text.SetTextSize(0.032);
    text.DrawLatex(0.13, 0.875, selection.c_str());
    if (showDetails) {
        text.SetTextSize(0.027);
        const std::string details = total > 0
            ? "N_{cand} = " + std::to_string(total) + " (fixed denominator); " +
                  number(std::round(confidence * 10000.0) / 100.0) +
                  "% Clopper-Pearson; #nabla = upper limit (no failures)"
            : "No candidates in this sample: inefficiency undefined";
        text.DrawLatex(0.13, 0.84, details.c_str());
    }
    if (total <= 0) {
        text.SetTextSize(0.04);
        text.DrawLatex(0.25, 0.45, "No candidates: nothing to plot");
    }

    canvas->Update();
    canvas->SaveAs((stem + ".pdf").c_str());
    canvas->SaveAs((stem + ".png").c_str());
    canvas.reset();
    gStyle->SetGridColor(gridColor);
    gStyle->SetGridStyle(gridStyle);
    gStyle->SetGridWidth(gridWidth);

    std::cout << "plot_s234_combined_layers: " << selection << "; N_cand = " << total
              << "; wrote " << stem << ".{pdf,png}\n";
    return 0;
}
