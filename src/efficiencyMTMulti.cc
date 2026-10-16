#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TChain.h>
#include <TEfficiency.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "mu2e_namespace.hh"

// ==========================
// CONFIGURATION
// ==========================
constexpr int MIN_PE_THRESHOLD = 8;
constexpr int MAX_PE_THRESHOLD = 201;
constexpr int STEP_PE = 2;
constexpr int N_KEYS =
    (MAX_PE_THRESHOLD - MIN_PE_THRESHOLD) / STEP_PE + 1;

constexpr int N_LAYERS = 4;
constexpr int MIN_LAYERS = 3;

constexpr float MAX_TIME_DIFF_S2S3 = 25.0f;
constexpr float MAX_TIME_DIFF_S234 = 25.0f;
constexpr float MAX_TIME_DIFF_S1 = 50.0f;

constexpr bool DO_S23 = true;
constexpr bool DO_S234 = true;

// Analysis choices, not detector-calibrated or user-supplied values.
// Positions and perpendicular distances are in mm; the line is infinite.
constexpr double NOMINAL_S234_DISTANCE_MM = 100.0;
constexpr std::array<double, 10> S234_DISTANCE_SCAN_MM{
    10, 20, 30, 50, 75, 100, 150, 200, 300, 500};
static_assert(NOMINAL_S234_DISTANCE_MM > 0.0);
static_assert([] {
    double previous = 0.0;
    for (double edge : S234_DISTANCE_SCAN_MM) {
        if (!(edge > previous)) return false;
        previous = edge;
    }
    return true;
}(), "Distance scan edges must be positive and strictly increasing");

// Unweighted three-point orthogonal-fit sum of squared residuals, in mm^2.
// Relative track quality only: no position uncertainties or chi-square calibration.
constexpr std::array<double, 10> S234_LINE_FIT_Q_SCAN_MM2{
    10, 50, 100, 500, 1000, 5000, 10000, 50000, 100000, 500000};
static_assert([] {
    double previous = 0.0;
    for (double edge : S234_LINE_FIT_Q_SCAN_MM2) {
        if (!(edge > previous)) return false;
        previous = edge;
    }
    return true;
}(), "Line-fit Q scan edges must be positive and strictly increasing");

// Time-consistency diagnostic, separate from the spatial metrics. The three
// coincidences are projected onto their orthogonal best-fit line (arc length s
// from the centroid, mm) and an unweighted t = t0 + k*s is fit with the
// effective slowness k free (no particle speed assumed). Cuts are on the RMS
// time residual, in crvcoincs time units. No per-point timing uncertainties are
// available, so this is relative/diagnostic only, not a calibrated chi-square.
constexpr std::array<double, 10> S234_TIME_RMS_SCAN{
    0.5, 1, 1.5, 2, 3, 4, 5, 7.5, 10, 15};
static_assert([] {
    double previous = 0.0;
    for (double edge : S234_TIME_RMS_SCAN) {
        if (!(edge > previous)) return false;
        previous = edge;
    }
    return true;
}(), "Time-residual scan edges must be positive and strictly increasing");
// Timing diagnostics assume crvcoincs positions in mm and times in ns.
constexpr double SPEED_OF_LIGHT_MM_PER_NS = 299.792458;
// Diagnostic comparison tolerance in existing time units, not a timing resolution.
constexpr double S234_DELTA_RMS_NEAR_ZERO = 0.5;
constexpr double INEFFICIENCY_CL = 0.682689492137;
constexpr double BAR_SIGMA_TRANS_MM = 10.0;
constexpr double BAR_SIGMA_LONG_MM = 137.0;

// Failure-composition diagnostic: S1 response threshold and the independent
// weighted spatial chi2/ndof scan points (ndof = 2 for S234). The scan points
// are diagnostic only, not validated working points; the weighted fit uses the
// assumed BAR_SIGMA_* resolutions and requires all three explicit long axes.
constexpr int FAILURE_COMPOSITION_PE = 8;
constexpr std::array<double, 10> S234_WEIGHTED_CHI2NDOF_SCAN{
    0.5, 1, 2, 3, 5, 10, 20, 50, 100, 1000};
static_assert([] {
    double previous = 0.0;
    for (double edge : S234_WEIGHTED_CHI2NDOF_SCAN) {
        if (!(edge > previous)) return false;
        previous = edge;
    }
    return true;
}(), "Weighted chi2/ndof scan edges must be positive and strictly increasing");

// Disable for timing runs if you do not need failure dumps.
constexpr bool WRITE_DEBUG_FAILS = true;

// Zero lets ROOT choose the thread count.
constexpr unsigned int N_THREADS = 0;

constexpr const char* INPUT_FILE_LIST = "ntuples125026.txt";
constexpr const char* PLOT_DIR = "../../plots/efficiency";

using Axis = std::array<double, 3>;

struct SelectionOptions {
    std::optional<double> distanceMM;
    std::optional<double> freeRMS;
    std::optional<double> deltaRMS;
    std::optional<double> spatialChi2NDoF;
    std::optional<Axis> s2LongAxis, s3LongAxis, s4LongAxis;
    std::string outputDir = PLOT_DIR;
    std::string commandLine;
};

SelectionOptions selectionOptions;

static double parseCutValue(const std::string& text, const std::string& option)
{
    std::size_t consumed = 0;
    double value = 0.0;
    try {
        value = std::stod(text, &consumed);
    } catch (const std::exception&) {
        throw std::invalid_argument(option + ": expected a numeric value");
    }
    if (consumed != text.size() || !std::isfinite(value) || value < 0.0) {
        throw std::invalid_argument(option + ": value must be finite and nonnegative");
    }
    return value;
}

static Axis parseAxis(const std::string& text, const std::string& option)
{
    if (text == "x") return {1.0, 0.0, 0.0};
    if (text == "y") return {0.0, 1.0, 0.0};
    if (text == "z") return {0.0, 0.0, 1.0};
    throw std::invalid_argument(option + ": expected x, y, or z in global coordinates");
}

static void printUsage(const char* executable)
{
    std::cout
        << "Usage: " << executable << " [options]\n"
        << "  --distance-mm VALUE       Require legacy S3 residual <= VALUE mm\n"
        << "  --free-rms VALUE          Require legacy free-slope timing RMS <= VALUE\n"
        << "  --delta-rms VALUE         Require fixed-best RMS - free RMS <= VALUE\n"
        << "  --spatial-chi2-ndof VALUE Require weighted spatial chi2/ndof <= VALUE\n"
        << "  --s2-long-axis x|y|z      Set S2 global bar-length axis\n"
        << "  --s3-long-axis x|y|z      Set S3 global bar-length axis\n"
        << "  --s4-long-axis x|y|z      Set S4 global bar-length axis\n"
        << "  --output-dir PATH         Write outputs under PATH\n"
        << "  --help                    Print this help and exit\n"
        << "Weighted fitting requires all three explicit axes; axes are not inferred "
           "from detector images.\n"
        << "The assumed coincidence-position resolutions are sigmaLong=137 mm and "
           "sigmaTrans=10 mm (not detector calibration).\n"
        << "The distance, timing, and spatial cuts are combined with AND in the S234 "
           "failure-composition diagnostics and in the separately labeled trkQual "
           "normalized-inefficiency families. With no quality cuts configured, trkQual "
           "defaults to distance <= 100 mm. Configured cuts replace that default distance "
           "and do not change legacy S234 selection or S1 association.\n";
}

static bool parseArguments(int argc, char** argv)
{
    selectionOptions = SelectionOptions{};
    for (int i = 0; i < argc; ++i) {
        if (i) selectionOptions.commandLine += ' ';
        selectionOptions.commandLine += argv[i];
    }
    std::array<bool, 8> seen{};
    const std::array<std::string, 8> names{
        "--distance-mm", "--free-rms", "--delta-rms", "--spatial-chi2-ndof",
        "--s2-long-axis", "--s3-long-axis", "--s4-long-axis", "--output-dir"};
    for (int i = 1; i < argc; ++i) {
        const std::string option = argv[i];
        if (option == "--help" || option == "-h") {
            printUsage(argv[0]);
            return false;
        }
        const auto found = std::find(names.begin(), names.end(), option);
        if (found == names.end()) throw std::invalid_argument("Unknown argument: " + option);
        const auto index = static_cast<std::size_t>(found - names.begin());
        if (seen[index]) throw std::invalid_argument("Repeated argument: " + option);
        seen[index] = true;
        if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + option);
        const std::string value = argv[++i];
        if (index == 7) {
            if (value.empty() || value.rfind("--", 0) == 0)
                throw std::invalid_argument("--output-dir requires a nonempty path");
            selectionOptions.outputDir = value;
        } else if (index < 4) {
            const double cut = parseCutValue(value, option);
            if (index == 0) selectionOptions.distanceMM = cut;
            else if (index == 1) selectionOptions.freeRMS = cut;
            else if (index == 2) selectionOptions.deltaRMS = cut;
            else selectionOptions.spatialChi2NDoF = cut;
        } else {
            const Axis axis = parseAxis(value, option);
            if (index == 4) selectionOptions.s2LongAxis = axis;
            else if (index == 5) selectionOptions.s3LongAxis = axis;
            else selectionOptions.s4LongAxis = axis;
        }
    }
    const bool anyAxis = selectionOptions.s2LongAxis ||
                         selectionOptions.s3LongAxis ||
                         selectionOptions.s4LongAxis;
    const bool allAxes = selectionOptions.s2LongAxis &&
                         selectionOptions.s3LongAxis &&
                         selectionOptions.s4LongAxis;
    if (anyAxis && !allAxes)
        throw std::invalid_argument("Specify all of --s2-long-axis, --s3-long-axis, and --s4-long-axis");
    if (selectionOptions.spatialChi2NDoF && !allAxes)
        throw std::invalid_argument("--spatial-chi2-ndof requires all three explicit long axes");
    return true;
}

static std::string selectedSampleDescription()
{
    std::ostringstream text;
    text << std::setprecision(12) << "S2/S3/S4 (valid unambiguous";
    if (selectionOptions.distanceMM) text << ", legacy distance <= " << *selectionOptions.distanceMM << " mm";
    if (selectionOptions.freeRMS) text << ", legacy free RMS <= " << *selectionOptions.freeRMS;
    if (selectionOptions.deltaRMS) text << ", legacy delta RMS <= " << *selectionOptions.deltaRMS;
    if (selectionOptions.spatialChi2NDoF)
        text << ", weighted spatial chi2/ndof <= " << *selectionOptions.spatialChi2NDoF;
    if (!selectionOptions.distanceMM && !selectionOptions.freeRMS &&
        !selectionOptions.deltaRMS && !selectionOptions.spatialChi2NDoF)
        text << ", no additional cuts";
    return text.str() + ")";
}

static_assert(STEP_PE > 0);
static_assert(MAX_PE_THRESHOLD >= MIN_PE_THRESHOLD);
static_assert(MIN_LAYERS >= 1 && MIN_LAYERS <= N_LAYERS);

const std::string GREEN = "\033[32m";
const std::string RED = "\033[31m";
const std::string RESET = "\033[0m";

using Hits = std::vector<mu2e::CrvHitInfoReco>;
using Counts = std::array<long long, N_KEYS>;

std::array<int, N_KEYS> keyList{};

static void initializeThresholds()
{
    for (int i = 0; i < N_KEYS; ++i) {
        keyList[i] = MIN_PE_THRESHOLD + i * STEP_PE;
    }
}

std::atomic<long long> totalEvents{0};

std::mutex hMutex;

static std::string plotPath(const std::string& filename)
{
    return (std::filesystem::path(selectionOptions.outputDir) / filename).string();
}

// ==========================
// HISTOGRAMS
// ==========================
TH1D* hS1PEs = nullptr;
TH1D* hS1SidePEs = nullptr;
TH1D* hS1SidePEsZoom = nullptr;
TH1D* hEachS1SidePEs[N_LAYERS][2]{};
TH1D* hEachS1SidePEsZoom[N_LAYERS][2]{};

// Branch buffers are used only during post-loop output.
Long64_t tRun = 0, tSubrun = 0, tEvent = 0;
Int_t tSectorType = 0;
Double_t tTime = 0.0, tPE = 0.0;
Double_t tSidePE[8]{};
Int_t tCandidateIndex = -1, tHitIndex = -1;
Int_t tS2Index = -1, tS3Index = -1, tS4Index = -1;
Double_t tResidualMM = std::numeric_limits<double>::quiet_NaN();
Double_t tNominalDistanceMM = NOMINAL_S234_DISTANCE_MM;
Double_t tTimeResidualRMS = std::numeric_limits<double>::quiet_NaN();
Double_t tFixedSpeedBestRMS = std::numeric_limits<double>::quiet_NaN();
Double_t tDeltaRMS = std::numeric_limits<double>::quiet_NaN();
Int_t tFixedSpeedDirection = 0;
Double_t tInverseBetaEff = std::numeric_limits<double>::quiet_NaN();
Int_t tTimeOrderMonotonic = -1;
std::string tS1Outcome;
Long64_t tS1Coincidences = 0, tTimeCompatibleS1 = 0;

// Unified ROOT-output layout.
TTree* tCandidate = nullptr;
TTree* tSelection = nullptr;
TTree* tInefficiency = nullptr;
TTree* tAnalysisConfig = nullptr;

// Candidate tree buffers.
ULong64_t tCandidateId = 0;
Int_t tQualityStatus = 0;
Bool_t tInReference = false;
Bool_t tPassesNominalDistance = false;
Bool_t tLineFitValid = false;
Bool_t tTimeFitValid = false;
Double_t tCandidateTMin = std::numeric_limits<double>::quiet_NaN();
Double_t tCandidateTMax = std::numeric_limits<double>::quiet_NaN();
Double_t tLineFitQMM2 = std::numeric_limits<double>::quiet_NaN();
Double_t tTimeT0 = std::numeric_limits<double>::quiet_NaN();
Double_t tTimeSlowness = std::numeric_limits<double>::quiet_NaN();
Double_t tTimeSumSquares = std::numeric_limits<double>::quiet_NaN();

// Selection/config buffers.
Int_t tSelectionId = 0;
std::string tSelectionName;
std::string tSelectionType;
Bool_t tUseResidualCut = false;
Bool_t tUseLineFitCut = false;
Bool_t tUseTimeCut = false;
Bool_t tRequireMonotonicTime = false;
Double_t tResidualCutMM = std::numeric_limits<double>::quiet_NaN();
Double_t tLineFitCutMM2 = std::numeric_limits<double>::quiet_NaN();
Double_t tTimeRmsCut = std::numeric_limits<double>::quiet_NaN();
Int_t tSchemaVersion = 1;

// Inefficiency buffers.
std::string tResponseType;
Int_t tLayerIndex = -1;
Int_t tSideIndex = 0;
Long64_t tTotal = 0;
Long64_t tPasses = 0;
Long64_t tFailures = 0;
Double_t tEfficiency = std::numeric_limits<double>::quiet_NaN();
Double_t tInefficiencyValue = std::numeric_limits<double>::quiet_NaN();
Double_t tInefficiencyLower = std::numeric_limits<double>::quiet_NaN();
Double_t tInefficiencyUpper = std::numeric_limits<double>::quiet_NaN();
Double_t tConfidenceLevel = INEFFICIENCY_CL;

// Analysis config buffers.
Int_t tMinPEThreshold = MIN_PE_THRESHOLD;
Int_t tMaxPEThreshold = MAX_PE_THRESHOLD;
Int_t tStepPE = STEP_PE;
Int_t tMinLayers = MIN_LAYERS;
Int_t tNLayers = N_LAYERS;
Float_t tMaxTimeDiffS1 = MAX_TIME_DIFF_S1;
Float_t tMaxTimeDiffS234 = MAX_TIME_DIFF_S234;
Double_t tNominalDistanceMMConfig = NOMINAL_S234_DISTANCE_MM;

struct ResponseCounts {
    long long totalCandidates = 0;

    Counts passCombined{};
    Counts passSide0{};
    Counts passSide1{};

    Counts failCombined{};
    Counts failSide0{};
    Counts failSide1{};

    // Same candidate denominator as above. Index 0 = combined (side0 OR side1),
    // 1 = side0, 2 = side1. Layers are 0-based.
    std::array<std::array<Counts, 3>, N_LAYERS> passLayer{};
    std::array<Counts, 3> passAtLeastOne{};
};

struct AnalysisMode : ResponseCounts {
    std::string prefix;
    std::string description;
    std::string provenance;
    long long retentionBaseline = 0;
    long long totalInputEvents = 0;
    long long selectedEvents = 0;
    long long ambiguousMergedComponents = 0;
    bool aggregateOnly = false;

    TH1D* tracksPerEvent = nullptr;

    std::unique_ptr<TFile> debugFile;
    TTree* debugTree = nullptr;
    std::ofstream debugText;

    AnalysisMode(const char* p, const char* d, bool aggregate = false)
        : prefix(p), description(d), aggregateOnly(aggregate)
    {}
};

AnalysisMode modeS23("S23", "S2/S3");
AnalysisMode modeS234("S234", "S2/S3/S4 (unambiguous, valid, nominal distance cut)");
AnalysisMode modeS23All("S23_allCombinations", "S23 all time-compatible pairs", true);
AnalysisMode modeS234All("S234_allCombinations", "S234 all time-compatible triplets (no quality cuts)", true);
AnalysisMode modeS234AllNominal("S234_allCombinations_nominal", "S234 all triplets (valid distance <=100 mm)", true);
AnalysisMode modeS234Merged("S234_mergedTimeOnly", "S234 merged components (no quality cuts)", true);
AnalysisMode modeS234NoTrkQual("S234_noTrkQual",
    "S234 merged components; time-compatible, including ambiguous components; no quality cuts", true);
AnalysisMode modeS234AllNoTrkQual("S234_allCombinations_noTrkQual",
    "S234 raw time-compatible tuples; no geometry or quality cuts", true);
AnalysisMode modeS234TrkQual("S234_trkQual",
    "S234 merged components; valid unambiguous geometry and configured track quality", true);
AnalysisMode modeS234AllTrkQual("S234_allCombinations_trkQual",
    "S234 raw tuples; valid geometry and configured track quality per tuple", true);

static long long modeTotalInputEvents(const AnalysisMode& mode)
{
    if (!mode.provenance.empty()) return mode.totalInputEvents;
    return mode.tracksPerEvent
        ? static_cast<long long>(std::llround(mode.tracksPerEvent->GetEntries())) : -1;
}

static long long modeSelectedEvents(const AnalysisMode& mode)
{
    if (!mode.provenance.empty()) return mode.selectedEvents;
    if (!mode.tracksPerEvent) return -1;
    long long selected = 0;
    for (int bin = 2; bin <= mode.tracksPerEvent->GetNbinsX() + 1; ++bin)
        selected += static_cast<long long>(std::llround(
            mode.tracksPerEvent->GetBinContent(bin)));
    return selected;
}

// ==========================
// CANDIDATE BUILDING
// ==========================
struct Candidate {
    std::vector<int> s2Indices;
    std::vector<int> s3Indices;
    std::vector<int> s4Indices;
    float tMin;
    float tMax;
};

static bool withinTimeWindow(float a, float b, float window)
{
    return std::isfinite(a) && std::isfinite(b) && std::fabs(a - b) <= window;
}

static std::vector<std::vector<int>>
buildConnectedComponents(const std::vector<std::vector<int>>& adj)
{
    std::vector<std::vector<int>> components;
    std::vector<char> visited(adj.size(), 0);

    for (int i = 0; i < static_cast<int>(adj.size()); ++i) {
        if (visited[i]) continue;

        std::vector<int> component;
        std::queue<int> pending;

        visited[i] = 1;
        pending.push(i);

        while (!pending.empty()) {
            const int u = pending.front();
            pending.pop();
            component.push_back(u);

            for (const int v : adj[u]) {
                if (!visited[v]) {
                    visited[v] = 1;
                    pending.push(v);
                }
            }
        }

        components.push_back(std::move(component));
    }

    return components;
}

static void sortUnique(std::vector<int>& indices)
{
    std::sort(indices.begin(), indices.end());
    indices.erase(
        std::unique(indices.begin(), indices.end()),
        indices.end());
}

// A pair uses N=2; a triplet uses N=3.
template <std::size_t N>
struct Coincidence {
    std::array<int, N> indices;
    std::array<float, N> times;
};

// Preserves the original connectivity rule:
// shared hit OR close times in any corresponding sector.
template <std::size_t N>
static std::vector<Candidate>
mergeCoincidences(const std::vector<Coincidence<N>>& coincidences,
                  float mergeWindow)
{
    if (coincidences.empty()) return {};

    const int n = static_cast<int>(coincidences.size());
    std::vector<std::vector<int>> adjacency(n);

    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            bool connected = false;

            for (std::size_t sector = 0; sector < N; ++sector) {
                if (coincidences[i].indices[sector] ==
                        coincidences[j].indices[sector] ||
                    withinTimeWindow(
                        coincidences[i].times[sector],
                        coincidences[j].times[sector],
                        mergeWindow)) {
                    connected = true;
                    break;
                }
            }

            if (connected) {
                adjacency[i].push_back(j);
                adjacency[j].push_back(i);
            }
        }
    }

    const auto components = buildConnectedComponents(adjacency);

    std::vector<Candidate> candidates;
    candidates.reserve(components.size());

    for (const auto& component : components) {
        Candidate candidate;
        candidate.tMin = std::numeric_limits<float>::infinity();
        candidate.tMax = -std::numeric_limits<float>::infinity();

        for (const int index : component) {
            const auto& coincidence = coincidences[index];

            candidate.s2Indices.push_back(coincidence.indices[0]);
            candidate.s3Indices.push_back(coincidence.indices[1]);

            if constexpr (N == 3) {
                candidate.s4Indices.push_back(coincidence.indices[2]);
            }

            for (const float time : coincidence.times) {
                candidate.tMin = std::min(candidate.tMin, time);
                candidate.tMax = std::max(candidate.tMax, time);
            }
        }

        sortUnique(candidate.s2Indices);
        sortUnique(candidate.s3Indices);
        sortUnique(candidate.s4Indices);

        candidates.push_back(std::move(candidate));
    }

    return candidates;
}

static std::vector<Coincidence<2>> enumerateS23(const Hits& hits)
{
    std::vector<int> s2, s3;

    for (int i = 0; i < static_cast<int>(hits.size()); ++i) {
        if (hits[i].sectorType == 2) s2.push_back(i);
        if (hits[i].sectorType == 3) s3.push_back(i);
    }

    std::vector<Coincidence<2>> pairs;

    for (const int i2 : s2) {
        for (const int i3 : s3) {
            const float t2 = hits[i2].time;
            const float t3 = hits[i3].time;

            if (withinTimeWindow(t2, t3, MAX_TIME_DIFF_S2S3)) {
                pairs.push_back({{i2, i3}, {t2, t3}});
            }
        }
    }

    return pairs;
}

static std::vector<Coincidence<3>> enumerateS234(const Hits& hits)
{
    std::vector<int> s2, s3, s4;

    for (int i = 0; i < static_cast<int>(hits.size()); ++i) {
        if (hits[i].sectorType == 2) s2.push_back(i);
        if (hits[i].sectorType == 3) s3.push_back(i);
        if (hits[i].sectorType == 4) s4.push_back(i);
    }

    std::vector<Coincidence<3>> triplets;

    for (const int i2 : s2) {
        for (const int i3 : s3) {
            const float t2 = hits[i2].time;
            const float t3 = hits[i3].time;

            if (!withinTimeWindow(t2, t3, MAX_TIME_DIFF_S2S3)) {
                continue;
            }

            for (const int i4 : s4) {
                const float t4 = hits[i4].time;
                // std::min/max can hide a NaN in the third argument.
                if (!std::isfinite(t4)) continue;
                const float tMin = std::min({t2, t3, t4});
                const float tMax = std::max({t2, t3, t4});

                if (tMax - tMin <= MAX_TIME_DIFF_S234) {
                    triplets.push_back({{i2, i3, i4}, {t2, t3, t4}});
                }
            }
        }
    }

    return triplets;
}

static std::vector<Coincidence<4>> enumerateS1234(
    const std::vector<Coincidence<3>>& triplets, const Hits& hits)
{
    std::vector<Coincidence<4>> quads;
    std::set<std::array<int, 4>> identities;
    for (const auto& triplet : triplets) {
        const float tMin = *std::min_element(triplet.times.begin(), triplet.times.end());
        const float tMax = *std::max_element(triplet.times.begin(), triplet.times.end());
        for (int s1 = 0; s1 < static_cast<int>(hits.size()); ++s1) {
            if (hits[s1].sectorType != 1 ||
                !withinTimeWindow(hits[s1].time, tMin, MAX_TIME_DIFF_S1) ||
                !withinTimeWindow(hits[s1].time, tMax, MAX_TIME_DIFF_S1)) continue;
            const std::array<int, 4> identity{
                s1, triplet.indices[0], triplet.indices[1], triplet.indices[2]};
            if (identities.insert(identity).second)
                quads.push_back({identity, {hits[s1].time, triplet.times[0],
                                           triplet.times[1], triplet.times[2]}});
        }
    }
    return quads;
}

// Members are raw-quad indices, so every quad belongs to exactly one component.
// Do not use mergeCoincidences<4>, whose Candidate represents only S2/S3/S4.
static std::vector<std::vector<int>> mergeS1234(
    const std::vector<Coincidence<4>>& quads)
{
    std::vector<std::vector<int>> adjacency(quads.size());
    for (int i = 0; i < static_cast<int>(quads.size()); ++i) {
        for (int j = i + 1; j < static_cast<int>(quads.size()); ++j) {
            for (std::size_t sector = 0; sector < 4; ++sector) {
                if (quads[i].indices[sector] == quads[j].indices[sector] ||
                    withinTimeWindow(quads[i].times[sector], quads[j].times[sector],
                                     MAX_TIME_DIFF_S234)) {
                    adjacency[i].push_back(j);
                    adjacency[j].push_back(i);
                    break;
                }
            }
        }
    }
    return buildConnectedComponents(adjacency);
}

static std::vector<Candidate> buildCandidatesS23(const Hits& hits)
{
    return mergeCoincidences(enumerateS23(hits), MAX_TIME_DIFF_S2S3);
}

static std::vector<Candidate> buildCandidatesS234(const Hits& hits)
{
    return mergeCoincidences(enumerateS234(hits), MAX_TIME_DIFF_S234);
}

template <std::size_t N>
static Candidate tupleCandidate(const Coincidence<N>& tuple)
{
    Candidate candidate{{tuple.indices[0]}, {tuple.indices[1]}, {},
                        *std::min_element(tuple.times.begin(), tuple.times.end()),
                        *std::max_element(tuple.times.begin(), tuple.times.end())};
    if constexpr (N == 3) candidate.s4Indices = {tuple.indices[2]};
    return candidate;
}

static bool isUnambiguousS234(const Candidate& candidate)
{
    return candidate.s2Indices.size() == 1 &&
           candidate.s3Indices.size() == 1 &&
           candidate.s4Indices.size() == 1;
}

// |(S3-S2) x (S4-S2)| / |S4-S2|, with no segment-end clamping.
// Double arithmetic also avoids overflow for finite float coordinates.
static double perpendicularDistanceMM(
    const std::array<double, 3>& a,
    const std::array<double, 3>& b,
    const std::array<double, 3>& c)
{
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (!std::isfinite(a[i]) || !std::isfinite(b[i]) ||
            !std::isfinite(c[i])) {
            return std::numeric_limits<double>::quiet_NaN();
        }
    }
    const std::array<double, 3> v{c[0]-a[0], c[1]-a[1], c[2]-a[2]};
    const std::array<double, 3> w{b[0]-a[0], b[1]-a[1], b[2]-a[2]};
    const double length = std::hypot(v[0], v[1], v[2]);
    if (!(length > 0.0) || !std::isfinite(length)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return std::hypot(w[1]*v[2] - w[2]*v[1],
                      w[2]*v[0] - w[0]*v[2],
                      w[0]*v[1] - w[1]*v[0]) / length;
}

static double s234ResidualMM(const Candidate& candidate, const Hits& hits)
{
    const auto& p2 = hits.at(candidate.s2Indices.front()).pos;
    const auto& p3 = hits.at(candidate.s3Indices.front()).pos;
    const auto& p4 = hits.at(candidate.s4Indices.front()).pos;
    return perpendicularDistanceMM(
        {p2.x(), p2.y(), p2.z()},
        {p3.x(), p3.y(), p3.z()},
        {p4.x(), p4.y(), p4.z()});
}

// The centroid scatter matrix has rank <= 2 for three points. Its smaller
// nonzero eigenvalue is the minimum sum of squared perpendicular distances
// to a free 3D line. Compute it as determinant/lambda_max to avoid subtracting
// nearly equal eigenvalues for straight tracks. Reuse the existing residual:
// eigenvalue product = |(S3-S2) x (S4-S2)|^2 / 3.
static double s234LineFitQMM2(const Candidate& candidate, const Hits& hits,
                             double residualMM)
{
    const auto& p2 = hits.at(candidate.s2Indices.front()).pos;
    const auto& p3 = hits.at(candidate.s3Indices.front()).pos;
    const auto& p4 = hits.at(candidate.s4Indices.front()).pos;
    const std::array<double, 3> u{
        double(p3.x()) - p2.x(), double(p3.y()) - p2.y(), double(p3.z()) - p2.z()};
    const std::array<double, 3> v{
        double(p4.x()) - p2.x(), double(p4.y()) - p2.y(), double(p4.z()) - p2.z()};
    double trace = 0.0, baselineSquared = 0.0;
    for (std::size_t i = 0; i < u.size(); ++i) {
        trace += u[i]*u[i] + v[i]*v[i] + (u[i]-v[i])*(u[i]-v[i]);
        baselineSquared += v[i]*v[i];
    }
    trace /= 3.0;
    const double product = residualMM * residualMM * baselineSquared / 3.0;
    const double largest = 0.5 *
        (trace + std::sqrt(std::max(0.0, trace*trace - 4.0*product)));
    return largest > 0.0 ? product / largest
                        : std::numeric_limits<double>::quiet_NaN();
}

using Matrix3 = std::array<std::array<double, 3>, 3>;

enum class SpatialFitStatus {
    notConfigured, valid, invalidCoordinates, invalidAxes,
    invalidCovariance, degenerate, noConvergence
};

struct WeightedSpatialFit {
    SpatialFitStatus status = SpatialFitStatus::notConfigured;
    bool valid = false;
    bool converged = false;
    double chi2 = std::numeric_limits<double>::quiet_NaN();
    double ndof = std::numeric_limits<double>::quiet_NaN();
    double chi2NDoF = std::numeric_limits<double>::quiet_NaN();
    Axis anchor{
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::quiet_NaN()};
    Axis direction = anchor;
    std::array<double, 3> projections{
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::quiet_NaN()};
};

static const char* spatialFitStatusName(SpatialFitStatus status)
{
    switch (status) {
    case SpatialFitStatus::notConfigured: return "not_configured";
    case SpatialFitStatus::valid: return "valid";
    case SpatialFitStatus::invalidCoordinates: return "invalid_coordinates";
    case SpatialFitStatus::invalidAxes: return "invalid_axes";
    case SpatialFitStatus::invalidCovariance: return "invalid_covariance";
    case SpatialFitStatus::degenerate: return "degenerate";
    case SpatialFitStatus::noConvergence: return "no_convergence";
    }
    return "unknown";
}

static double dot3(const Axis& a, const Axis& b)
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

static Axis add3(const Axis& a, const Axis& b)
{
    return {a[0]+b[0], a[1]+b[1], a[2]+b[2]};
}

static Axis subtract3(const Axis& a, const Axis& b)
{
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}

static Axis scale3(const Axis& a, double scale)
{
    return {a[0]*scale, a[1]*scale, a[2]*scale};
}

static double norm3(const Axis& a)
{
    return std::hypot(a[0], a[1], a[2]);
}

static Axis multiply3(const Matrix3& matrix, const Axis& vector)
{
    Axis result{};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            result[i] += matrix[i][j] * vector[j];
    return result;
}

static bool buildInverseCovariance(const Axis& longAxis, Matrix3& inverse)
{
    const double length = norm3(longAxis);
    if (!(length > 0.0) || !std::isfinite(length) ||
        !(BAR_SIGMA_TRANS_MM > 0.0) || !(BAR_SIGMA_LONG_MM > 0.0) ||
        !std::isfinite(BAR_SIGMA_TRANS_MM) || !std::isfinite(BAR_SIGMA_LONG_MM))
        return false;
    const Axis unit = scale3(longAxis, 1.0 / length);
    const double transPrecision = 1.0 / (BAR_SIGMA_TRANS_MM * BAR_SIGMA_TRANS_MM);
    const double longitudinalCorrection =
        1.0 / (BAR_SIGMA_LONG_MM * BAR_SIGMA_LONG_MM) - transPrecision;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            inverse[i][j] = (i == j ? transPrecision : 0.0) +
                            longitudinalCorrection * unit[i] * unit[j];
            if (!std::isfinite(inverse[i][j])) return false;
        }
    }
    return true;
}

struct ProfiledDirection {
    bool valid = false;
    double objective = std::numeric_limits<double>::infinity();
    Axis anchor{};
    std::array<double, 3> projections{};
};

static ProfiledDirection profileDirection(
    const Axis& direction, const std::array<Axis, 3>& points,
    const std::array<Matrix3, 3>& precision)
{
    ProfiledDirection result;
    const double directionNorm = norm3(direction);
    if (!(directionNorm > 0.0) || !std::isfinite(directionNorm)) return result;
    const Axis u = scale3(direction, 1.0 / directionNorm);
    Axis center{};
    for (const auto& point : points) center = add3(center, scale3(point, 1.0 / 3.0));

    const Axis reference = std::fabs(u[0]) < std::fabs(u[1])
        ? (std::fabs(u[0]) < std::fabs(u[2]) ? Axis{1, 0, 0} : Axis{0, 0, 1})
        : (std::fabs(u[1]) < std::fabs(u[2]) ? Axis{0, 1, 0} : Axis{0, 0, 1});
    Axis e1{
        u[1]*reference[2] - u[2]*reference[1],
        u[2]*reference[0] - u[0]*reference[2],
        u[0]*reference[1] - u[1]*reference[0]};
    const double e1Norm = norm3(e1);
    if (!(e1Norm > 0.0) || !std::isfinite(e1Norm)) return result;
    e1 = scale3(e1, 1.0 / e1Norm);
    const Axis e2{
        u[1]*e1[2] - u[2]*e1[1],
        u[2]*e1[0] - u[0]*e1[2],
        u[0]*e1[1] - u[1]*e1[0]};

    std::array<Matrix3, 3> projected{};
    Matrix3 summed{};
    Axis summedOffset{};
    for (std::size_t i = 0; i < 3; ++i) {
        const Axis wu = multiply3(precision[i], u);
        const double denominator = dot3(u, wu);
        if (!(denominator > 0.0) || !std::isfinite(denominator)) return result;
        for (std::size_t r = 0; r < 3; ++r) {
            for (std::size_t c = 0; c < 3; ++c) {
                projected[i][r][c] = precision[i][r][c] - wu[r] * wu[c] / denominator;
                summed[r][c] += projected[i][r][c];
            }
        }
        const Axis offset = subtract3(points[i], center);
        summedOffset = add3(summedOffset, multiply3(projected[i], offset));
    }

    const Axis summedE1 = multiply3(summed, e1);
    const Axis summedE2 = multiply3(summed, e2);
    const double m00 = dot3(e1, summedE1), m01 = dot3(e1, summedE2);
    const double m11 = dot3(e2, summedE2);
    const double r0 = dot3(e1, summedOffset), r1 = dot3(e2, summedOffset);
    const double determinant = m00*m11 - m01*m01;
    if (!(determinant > 0.0) || !std::isfinite(determinant)) return result;
    const double alpha = (r0*m11 - r1*m01) / determinant;
    const double beta = (r1*m00 - r0*m01) / determinant;
    const Axis anchor = add3(center, add3(scale3(e1, alpha), scale3(e2, beta)));

    double objective = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        const Axis offset = subtract3(points[i], anchor);
        const Axis wOffset = multiply3(precision[i], offset);
        const Axis wDirection = multiply3(precision[i], u);
        const double denominator = dot3(u, wDirection);
        const double projection = dot3(u, wOffset) / denominator;
        const Axis residual = subtract3(offset, scale3(u, projection));
        objective += dot3(residual, multiply3(precision[i], residual));
        result.projections[i] = projection;
    }
    if (!std::isfinite(objective) || objective < -1e-10) return result;
    result.valid = true;
    result.objective = std::max(0.0, objective);
    result.anchor = anchor;
    return result;
}

struct DirectionMinimum {
    bool converged = false;
    double value = std::numeric_limits<double>::infinity();
    double x = 0.0, y = 0.0;
};

static DirectionMinimum minimizeDirectionChart(
    const Axis& seed, const std::array<Axis, 3>& points,
    const std::array<Matrix3, 3>& precision)
{
    const Axis reference = std::fabs(seed[0]) < std::fabs(seed[1])
        ? (std::fabs(seed[0]) < std::fabs(seed[2]) ? Axis{1, 0, 0} : Axis{0, 0, 1})
        : (std::fabs(seed[1]) < std::fabs(seed[2]) ? Axis{0, 1, 0} : Axis{0, 0, 1});
    Axis e1{
        seed[1]*reference[2] - seed[2]*reference[1],
        seed[2]*reference[0] - seed[0]*reference[2],
        seed[0]*reference[1] - seed[1]*reference[0]};
    e1 = scale3(e1, 1.0 / norm3(e1));
    const Axis e2{
        seed[1]*e1[2] - seed[2]*e1[1],
        seed[2]*e1[0] - seed[0]*e1[2],
        seed[0]*e1[1] - seed[1]*e1[0]};
    const auto evaluate = [&](double x, double y) {
        const Axis trial = add3(seed, add3(scale3(e1, x), scale3(e2, y)));
        const auto profiled = profileDirection(trial, points, precision);
        return profiled.valid ? profiled.objective : std::numeric_limits<double>::infinity();
    };

    struct Vertex { double x, y, value; };
    std::array<Vertex, 3> simplex{{{0, 0, evaluate(0, 0)},
                                    {0.2, 0, evaluate(0.2, 0)},
                                    {0, 0.2, evaluate(0, 0.2)}}};
    for (int iteration = 0; iteration < 800; ++iteration) {
        std::sort(simplex.begin(), simplex.end(),
                  [](const Vertex& a, const Vertex& b) { return a.value < b.value; });
        const double diameter = std::max({
            std::hypot(simplex[0].x-simplex[1].x, simplex[0].y-simplex[1].y),
            std::hypot(simplex[0].x-simplex[2].x, simplex[0].y-simplex[2].y)});
        const double spread = simplex[2].value - simplex[0].value;
        if (std::isfinite(simplex[0].value) && diameter < 1e-8 &&
            spread < 1e-10 * (1.0 + std::fabs(simplex[0].value))) {
            return {true, simplex[0].value, simplex[0].x, simplex[0].y};
        }
        const double cx = 0.5 * (simplex[0].x + simplex[1].x);
        const double cy = 0.5 * (simplex[0].y + simplex[1].y);
        const Vertex reflected{2*cx-simplex[2].x, 2*cy-simplex[2].y,
                               evaluate(2*cx-simplex[2].x, 2*cy-simplex[2].y)};
        if (reflected.value < simplex[0].value) {
            const Vertex expanded{cx+2*(reflected.x-cx), cy+2*(reflected.y-cy),
                evaluate(cx+2*(reflected.x-cx), cy+2*(reflected.y-cy))};
            simplex[2] = expanded.value < reflected.value ? expanded : reflected;
        } else if (reflected.value < simplex[1].value) {
            simplex[2] = reflected;
        } else {
            const bool outside = reflected.value < simplex[2].value;
            const double cx2 = outside ? cx + 0.5*(reflected.x-cx)
                                       : cx + 0.5*(simplex[2].x-cx);
            const double cy2 = outside ? cy + 0.5*(reflected.y-cy)
                                       : cy + 0.5*(simplex[2].y-cy);
            const Vertex contracted{cx2, cy2, evaluate(cx2, cy2)};
            if (contracted.value < (outside ? reflected.value : simplex[2].value)) {
                simplex[2] = contracted;
            } else {
                for (std::size_t i = 1; i < simplex.size(); ++i) {
                    simplex[i].x = simplex[0].x + 0.5*(simplex[i].x-simplex[0].x);
                    simplex[i].y = simplex[0].y + 0.5*(simplex[i].y-simplex[0].y);
                    simplex[i].value = evaluate(simplex[i].x, simplex[i].y);
                }
            }
        }
    }
    return {};
}

static WeightedSpatialFit fitS234WeightedLine(
    const Candidate& candidate, const Hits& hits)
{
    WeightedSpatialFit result;
    if (!selectionOptions.s2LongAxis || !selectionOptions.s3LongAxis ||
        !selectionOptions.s4LongAxis) return result;
    const std::array<int, 3> indices{
        candidate.s2Indices.front(), candidate.s3Indices.front(), candidate.s4Indices.front()};
    const std::array<Axis, 3> axes{
        *selectionOptions.s2LongAxis, *selectionOptions.s3LongAxis, *selectionOptions.s4LongAxis};
    std::array<Axis, 3> points{};
    std::array<Matrix3, 3> precision{};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& hit = hits.at(indices[i]);
        if (hit.sectorType != static_cast<int>(i + 2)) {
            result.status = SpatialFitStatus::invalidAxes;
            return result;
        }
        points[i] = {hit.pos.x(), hit.pos.y(), hit.pos.z()};
        for (const double coordinate : points[i]) {
            if (!std::isfinite(coordinate)) {
                result.status = SpatialFitStatus::invalidCoordinates;
                return result;
            }
        }
        if (!buildInverseCovariance(axes[i], precision[i])) {
            result.status = SpatialFitStatus::invalidCovariance;
            return result;
        }
    }
    const Axis baseline = subtract3(points[2], points[0]);
    if (!(norm3(baseline) > 1e-9) || !std::isfinite(norm3(baseline))) {
        result.status = SpatialFitStatus::degenerate;
        return result;
    }
    const Axis p31 = subtract3(points[1], points[0]);
    const Axis p43 = subtract3(points[2], points[1]);
    const std::array<Axis, 6> seeds{
        baseline, p31, p43, Axis{1,0,0}, Axis{0,1,0}, Axis{0,0,1}};
    const auto seedFit = profileDirection(baseline, points, precision);
    if (!seedFit.valid) {
        result.status = SpatialFitStatus::invalidCovariance;
        return result;
    }
    double best = std::numeric_limits<double>::infinity();
    ProfiledDirection bestFit;
    bool converged = false;
    for (const auto& rawSeed : seeds) {
        const double length = norm3(rawSeed);
        if (!(length > 1e-12) || !std::isfinite(length)) continue;
        const Axis seed = scale3(rawSeed, 1.0 / length);
        const auto minimum = minimizeDirectionChart(seed, points, precision);
        if (!minimum.converged) continue;
        const Axis localE1 = [&] {
            const Axis reference = std::fabs(seed[0]) < std::fabs(seed[1])
                ? (std::fabs(seed[0]) < std::fabs(seed[2]) ? Axis{1,0,0} : Axis{0,0,1})
                : (std::fabs(seed[1]) < std::fabs(seed[2]) ? Axis{0,1,0} : Axis{0,0,1});
            Axis e{seed[1]*reference[2]-seed[2]*reference[1],
                   seed[2]*reference[0]-seed[0]*reference[2],
                   seed[0]*reference[1]-seed[1]*reference[0]};
            return scale3(e, 1.0 / norm3(e));
        }();
        const Axis localE2{
            seed[1]*localE1[2]-seed[2]*localE1[1],
            seed[2]*localE1[0]-seed[0]*localE1[2],
            seed[0]*localE1[1]-seed[1]*localE1[0]};
        Axis direction = add3(seed, add3(scale3(localE1, minimum.x),
                                         scale3(localE2, minimum.y)));
        direction = scale3(direction, 1.0 / norm3(direction));
        if (dot3(direction, baseline) < 0.0) direction = scale3(direction, -1.0);
        auto fitted = profileDirection(direction, points, precision);
        if (fitted.valid && fitted.objective < best) {
            best = fitted.objective;
            bestFit = fitted;
            result.direction = direction;
            converged = true;
        }
    }
    const double tolerance = 1e-9 * (1.0 + seedFit.objective);
    if (!converged || best > seedFit.objective + tolerance) {
        result.status = SpatialFitStatus::noConvergence;
        return result;
    }
    result.status = SpatialFitStatus::valid;
    result.valid = result.converged = true;
    result.anchor = bestFit.anchor;
    result.projections = bestFit.projections;
    result.chi2 = best;
    result.ndof = 2.0;
    result.chi2NDoF = best / result.ndof;
    return result;
}

// Time-consistency / track-quality diagnostic only; never used for selection.
// slowness is the fitted dt/ds in time units per mm, signed so that positive
// means times increase from S2 toward S4 along the line. t0 is the fitted time
// at the centroid projection. With three points and two parameters there is one
// degree of freedom; sumSquares is unweighted and therefore not a chi-square.
struct TimeConsistency {
    bool valid = false;
    double t0 = std::numeric_limits<double>::quiet_NaN();
    double slowness = std::numeric_limits<double>::quiet_NaN();
    double sumSquares = std::numeric_limits<double>::quiet_NaN();
    double rms = std::numeric_limits<double>::quiet_NaN();
    // Time ordered monotonically (ties allowed) in arc length; -1 if invalid.
    int monotonic = -1;
    bool fixedSpeedValid = false;
    // Hypotheses indexed as +1, -1 along the same fitted line.
    std::array<double, 2> fixedSpeedT0{}, fixedSpeedSumSquares{}, fixedSpeedRMS{};
    double fixedSpeedBestRMS = std::numeric_limits<double>::quiet_NaN();
    double deltaRMS = std::numeric_limits<double>::quiet_NaN();
    int fixedSpeedDirection = 0; // 0 = invalid; ties choose +1.

    // Effective, assumption-labeled quantities derived from slowness.
    double inverseBetaEff() const { return slowness * SPEED_OF_LIGHT_MM_PER_NS; }
    double speedMMPerTime() const { return 1.0 / slowness; }
};

static TimeConsistency s234TimeConsistency(const Candidate& candidate, const Hits& hits)
{
    TimeConsistency result;
    const std::array<int, 3> indices{
        candidate.s2Indices.front(), candidate.s3Indices.front(),
        candidate.s4Indices.front()};
    std::array<std::array<double, 3>, 3> points{};
    std::array<double, 3> times{};
    std::array<double, 3> centroid{};
    for (std::size_t i = 0; i < indices.size(); ++i) {
        const auto& hit = hits.at(indices[i]);
        points[i] = {hit.pos.x(), hit.pos.y(), hit.pos.z()};
        times[i] = hit.time;
        if (!std::isfinite(times[i])) return result;
        for (std::size_t a = 0; a < 3; ++a) {
            if (!std::isfinite(points[i][a])) return result;
            centroid[a] += points[i][a] / 3.0;
        }
    }

    std::array<std::array<double, 3>, 3> offsets{};
    std::array<std::array<double, 3>, 3> scatter{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t a = 0; a < 3; ++a) offsets[i][a] = points[i][a] - centroid[a];
        for (std::size_t a = 0; a < 3; ++a) {
            for (std::size_t b = 0; b < 3; ++b) scatter[a][b] += offsets[i][a] * offsets[i][b];
        }
    }
    const auto dot = [](const std::array<double, 3>& u, const std::array<double, 3>& v) {
        return u[0]*v[0] + u[1]*v[1] + u[2]*v[2];
    };
    const std::array<double, 3> baseline{
        points[2][0] - points[0][0], points[2][1] - points[0][1],
        points[2][2] - points[0][2]};

    // Orthogonal best-fit direction: dominant eigenvector of the scatter
    // matrix, by power iteration seeded with the S2->S4 direction.
    std::array<double, 3> direction = baseline;
    double norm = std::sqrt(dot(direction, direction));
    if (!(norm > 0.0) || !std::isfinite(norm)) return result;
    for (auto& value : direction) value /= norm;
    for (int iteration = 0; iteration < 100; ++iteration) {
        std::array<double, 3> next{};
        for (std::size_t a = 0; a < 3; ++a) next[a] = dot(scatter[a], direction);
        norm = std::sqrt(dot(next, next));
        if (!(norm > 0.0) || !std::isfinite(norm)) return result;
        double change = 0.0;
        for (std::size_t a = 0; a < 3; ++a) {
            next[a] /= norm;
            change = std::max(change, std::fabs(next[a] - direction[a]));
        }
        direction = next;
        if (change < 1e-14) break;
    }
    if (dot(direction, baseline) < 0.0) {
        for (auto& value : direction) value = -value;
    }

    // Unweighted least squares t = t0 + slowness * s, with s from the centroid.
    std::array<double, 3> arc{};
    double meanS = 0.0, meanT = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        arc[i] = dot(offsets[i], direction);
        meanS += arc[i] / 3.0;
        meanT += times[i] / 3.0;
    }
    double sss = 0.0, sst = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        sss += (arc[i] - meanS) * (arc[i] - meanS);
        sst += (arc[i] - meanS) * (times[i] - meanT);
    }
    if (!(sss > 0.0) || !std::isfinite(sss)) return result;
    const double slowness = sst / sss;
    double sumSquares = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        const double residual = times[i] - meanT - slowness * (arc[i] - meanS);
        sumSquares += residual * residual;
    }

    std::array<std::size_t, 3> order{0, 1, 2};
    std::sort(order.begin(), order.end(),
              [&](std::size_t a, std::size_t b) { return arc[a] < arc[b]; });
    const double first = times[order[0]], middle = times[order[1]], last = times[order[2]];
    const bool monotonic = (first <= middle && middle <= last) ||
                           (first >= middle && middle >= last);

    result.t0 = meanT - slowness * meanS;
    result.slowness = slowness;
    result.sumSquares = sumSquares;
    result.rms = std::sqrt(sumSquares / 3.0);
    result.monotonic = monotonic ? 1 : 0;
    result.valid = std::isfinite(result.t0) && std::isfinite(result.slowness) &&
                   std::isfinite(result.rms);
    if (result.valid) {
        for (std::size_t h = 0; h < 2; ++h) {
            const int sign = h == 0 ? 1 : -1;
            double intercept = 0.0, squares = 0.0;
            for (std::size_t i = 0; i < 3; ++i)
                intercept += (times[i] - sign * arc[i] / SPEED_OF_LIGHT_MM_PER_NS) / 3.0;
            for (std::size_t i = 0; i < 3; ++i) {
                const double residual =
                    times[i] - intercept - sign * arc[i] / SPEED_OF_LIGHT_MM_PER_NS;
                squares += residual * residual;
            }
            result.fixedSpeedT0[h] = intercept;
            result.fixedSpeedSumSquares[h] = squares;
            result.fixedSpeedRMS[h] = std::sqrt(squares / 3.0);
        }
        const std::size_t best = result.fixedSpeedRMS[0] <= result.fixedSpeedRMS[1] ? 0 : 1;
        result.fixedSpeedBestRMS = result.fixedSpeedRMS[best];
        result.fixedSpeedDirection = best == 0 ? 1 : -1;
        result.deltaRMS = result.fixedSpeedBestRMS - result.rms;
        result.fixedSpeedValid = std::isfinite(result.deltaRMS);
        for (std::size_t h = 0; h < 2; ++h) {
            result.fixedSpeedValid = result.fixedSpeedValid &&
                std::isfinite(result.fixedSpeedT0[h]) &&
                std::isfinite(result.fixedSpeedSumSquares[h]) &&
                std::isfinite(result.fixedSpeedRMS[h]);
        }
        if (!result.fixedSpeedValid) result.fixedSpeedDirection = 0;
    }
    return result.valid ? result : TimeConsistency{};
}

// ==========================
// S1 CACHE: BUILT ONCE/EVENT
// ==========================
struct S1CachedHit {
    float time;

    // Highest passing PE threshold for each side.
    float limitSide0;
    float limitSide1;

    // sidePEsPerLayer[2 * layer + side], NaN replaced by -infinity.
    std::array<float, 2 * N_LAYERS> layerSide;
};

static float sanitizedPE(float pe)
{
    return std::isnan(pe) ? -std::numeric_limits<float>::infinity() : pe;
}

// At least MIN_LAYERS pass threshold T exactly when
// the MIN_LAYERS-th largest layer PE is >= T.
static float sideThresholdLimit(const mu2e::CrvHitInfoReco& hit,
                                int side)
{
    std::array<float, N_LAYERS> values{};

    for (int layer = 0; layer < N_LAYERS; ++layer) {
        const float pe = hit.sidePEsPerLayer[2 * layer + side];

        // NaN never passes the original "PE >= threshold" check.
        // Replace it before sorting to preserve that behavior.
        values[layer] = sanitizedPE(pe);
    }

    std::sort(values.begin(), values.end(), std::greater<float>());
    return values[MIN_LAYERS - 1];
}

static std::vector<S1CachedHit> buildS1Cache(const Hits& hits)
{
    std::vector<S1CachedHit> cache;
    cache.reserve(hits.size());

    for (const auto& hit : hits) {
        if (hit.sectorType != 1) continue;

        S1CachedHit cached{
            hit.time,
            sideThresholdLimit(hit, 0),
            sideThresholdLimit(hit, 1),
            {}
        };
        for (int j = 0; j < 2 * N_LAYERS; ++j) {
            cached.layerSide[j] = sanitizedPE(hit.sidePEsPerLayer[j]);
        }
        cache.push_back(cached);
    }

    return cache;
}

constexpr std::array<float, 2 * N_LAYERS> NO_LAYER_RESPONSE = [] {
    std::array<float, 2 * N_LAYERS> values{};
    for (auto& value : values) value = -std::numeric_limits<float>::infinity();
    return values;
}();

struct CandidateResponse {
    // Max over compatible coincidences of each coincidence's MIN_LAYERS-th
    // largest layer PE: multiplicity is never pooled across coincidences.
    float side0 = -std::numeric_limits<float>::infinity();
    float side1 = -std::numeric_limits<float>::infinity();
    // Max over compatible coincidences of sidePEsPerLayer[2 * layer + side].
    std::array<float, 2 * N_LAYERS> layerSide = NO_LAYER_RESPONSE;
    long long s1Coincidences = 0;
    long long timeCompatibleS1 = 0;
};

constexpr std::array<double, 7> S234_S1_WINDOW_SCAN{
    MAX_TIME_DIFF_S1, 60, 75, 100, 150, 200, 300};

struct NearestS1Timing {
    bool candidateTimeFinite = false;
    bool hasS1 = false;
    bool hasFiniteS1 = false;
    bool valid = false;
    int cacheIndex = -1;
    double time = std::numeric_limits<double>::quiet_NaN();
    double dtMin = std::numeric_limits<double>::quiet_NaN();
    double dtMax = std::numeric_limits<double>::quiet_NaN();
    double absDtMin = std::numeric_limits<double>::quiet_NaN();
    double absDtMax = std::numeric_limits<double>::quiet_NaN();
    double midpointOffset = std::numeric_limits<double>::quiet_NaN();
    double requiredWindow = std::numeric_limits<double>::quiet_NaN();
};

static NearestS1Timing nearestS1Timing(
    const Candidate& candidate, const std::vector<S1CachedHit>& cache)
{
    NearestS1Timing result;
    result.candidateTimeFinite = std::isfinite(candidate.tMin) && std::isfinite(candidate.tMax);
    result.hasS1 = !cache.empty();
    for (std::size_t i = 0; i < cache.size(); ++i) {
        if (!std::isfinite(cache[i].time)) continue;
        result.hasFiniteS1 = true;
        if (!result.candidateTimeFinite) continue;
        const double dtMin = double(cache[i].time) - candidate.tMin;
        const double dtMax = double(cache[i].time) - candidate.tMax;
        const double required = std::max(std::fabs(dtMin), std::fabs(dtMax));
        // Strict improvement preserves the first cache entry on an exact tie.
        if (result.valid && required >= result.requiredWindow) continue;
        result.valid = true;
        result.cacheIndex = static_cast<int>(i);
        result.time = cache[i].time;
        result.dtMin = dtMin;
        result.dtMax = dtMax;
        result.absDtMin = std::fabs(dtMin);
        result.absDtMax = std::fabs(dtMax);
        result.midpointOffset = double(cache[i].time) -
            (double(candidate.tMin) + candidate.tMax) / 2.0;
        result.requiredWindow = required;
    }
    return result;
}

struct S1WindowResponse {
    long long timeCompatibleS1 = 0;
};

static std::array<S1WindowResponse, S234_S1_WINDOW_SCAN.size()> s1WindowResponses(
    const Candidate& candidate, const std::vector<S1CachedHit>& cache)
{
    std::array<S1WindowResponse, S234_S1_WINDOW_SCAN.size()> result{};
    for (std::size_t w = 0; w < result.size(); ++w) {
        auto& response = result[w];
        for (const auto& hit : cache) {
            if (!withinTimeWindow(hit.time, candidate.tMin, S234_S1_WINDOW_SCAN[w]) ||
                !withinTimeWindow(hit.time, candidate.tMax, S234_S1_WINDOW_SCAN[w])) continue;
            ++response.timeCompatibleS1;
        }
    }
    return result;
}

enum class S1Outcome : std::size_t {
    no_s1_coincidence,
    no_time_compatible_s1,
    insufficient_layers_above_threshold,
    pass
};

constexpr std::array<const char*, 4> S1_OUTCOME_NAMES{
    "no_s1_coincidence", "no_time_compatible_s1",
    "insufficient_layers_above_threshold", "pass"};
using OutcomeCounts = std::array<std::array<long long, S1_OUTCOME_NAMES.size()>, N_KEYS>;

static S1Outcome classifyS1(const CandidateResponse& response, int threshold)
{
    if (response.s1Coincidences == 0) return S1Outcome::no_s1_coincidence;
    if (response.timeCompatibleS1 == 0) return S1Outcome::no_time_compatible_s1;
    return response.side0 >= threshold || response.side1 >= threshold
        ? S1Outcome::pass : S1Outcome::insufficient_layers_above_threshold;
}

// Side index as RESPONSE_SIDE_NAMES: 0 = combined (side0 OR side1), 1 = side0,
// 2 = side1. S1 existence/time compatibility are side independent; the pass
// decision uses only the requested side's own response. Side 0 equals classifyS1.
static S1Outcome classifyS1Side(const CandidateResponse& response, int side, int threshold)
{
    if (response.s1Coincidences == 0) return S1Outcome::no_s1_coincidence;
    if (response.timeCompatibleS1 == 0) return S1Outcome::no_time_compatible_s1;
    const bool pass0 = response.side0 >= threshold;
    const bool pass1 = response.side1 >= threshold;
    const bool pass = side == 0 ? (pass0 || pass1) : side == 1 ? pass0 : pass1;
    return pass ? S1Outcome::pass : S1Outcome::insufficient_layers_above_threshold;
}

// Scans cached S1 hits once per candidate, independent of N_KEYS.
static CandidateResponse evaluateCandidate(
    const Candidate& candidate,
    const std::vector<S1CachedHit>& cache)
{
    CandidateResponse response;
    response.s1Coincidences = static_cast<long long>(cache.size());

    for (const auto& hit : cache) {
        if (!std::isfinite(hit.time) || !std::isfinite(candidate.tMin) ||
            !std::isfinite(candidate.tMax)) continue;
        // Same time selection as the original implementation.
        if (std::fabs(hit.time - candidate.tMin) > MAX_TIME_DIFF_S1) {
            continue;
        }
        if (std::fabs(hit.time - candidate.tMax) > MAX_TIME_DIFF_S1) {
            continue;
        }

        ++response.timeCompatibleS1;
        response.side0 = std::max(response.side0, hit.limitSide0);
        response.side1 = std::max(response.side1, hit.limitSide1);
        for (int j = 0; j < 2 * N_LAYERS; ++j) {
            response.layerSide[j] = std::max(response.layerSide[j], hit.layerSide[j]);
        }
    }

    return response;
}

// Fixed layer, one side (0 or 1): some compatible coincidence has PE >= T.
static bool layerSidePasses(const CandidateResponse& response,
                            int layer, int side, int threshold)
{
    return response.layerSide[2 * layer + side] >= threshold;
}

// At least 1 of N_LAYERS on one side (0 or 1) of one compatible coincidence.
static bool atLeastOneLayerPasses(const CandidateResponse& response,
                                  int side, int threshold)
{
    for (int layer = 0; layer < N_LAYERS; ++layer) {
        if (layerSidePasses(response, layer, side, threshold)) return true;
    }
    return false;
}

struct StabilityCounts {
    long long retained = 0;
    // Combined (side0 OR side1), side0, side1 at MIN_PE_THRESHOLD.
    std::array<long long, 3> pass{};
    OutcomeCounts outcomes{};

    void add(const CandidateResponse& response)
    {
        const bool p0 = response.side0 >= MIN_PE_THRESHOLD;
        const bool p1 = response.side1 >= MIN_PE_THRESHOLD;
        ++retained;
        pass[0] += p0 || p1;
        pass[1] += p0;
        pass[2] += p1;
        for (int i = 0; i < N_KEYS; ++i) {
            ++outcomes[i][static_cast<std::size_t>(classifyS1(response, keyList[i]))];
        }
    }

    void merge(const StabilityCounts& other)
    {
        retained += other.retained;
        for (std::size_t i = 0; i < pass.size(); ++i) pass[i] += other.pass[i];
        for (int i = 0; i < N_KEYS; ++i) {
            for (std::size_t outcome = 0; outcome < S1_OUTCOME_NAMES.size(); ++outcome) {
                outcomes[i][outcome] += other.outcomes[i][outcome];
            }
        }
    }
};

// S234 track-quality acceptance: valid unambiguous S2/S3/S4 triplets whose
// S3 residual from the infinite S2/S4 line passes each cut. Independent of S1;
// geometric and observational only, not particle identification.
struct TrackQualityCounts {
    long long total = 0;
    std::array<long long, S234_DISTANCE_SCAN_MM.size()> passScan{};
    long long passNominal = 0;

    void add(double residualMM, bool nominalSelected)
    {
        ++total;
        for (std::size_t i = 0; i < passScan.size(); ++i) {
            passScan[i] += residualMM <= S234_DISTANCE_SCAN_MM[i];
        }
        passNominal += nominalSelected;
    }
};

struct S234Stability {
    long long built = 0, ambiguous = 0;
    long long invalidCoordinates = 0, degenerateEndpoints = 0, invalidMetric = 0;
    StabilityCounts reference;
    std::array<StabilityCounts, S234_DISTANCE_SCAN_MM.size()> scan{};
    std::array<StabilityCounts, S234_DISTANCE_SCAN_MM.size() + 1> bands{};
    std::array<StabilityCounts, S234_LINE_FIT_Q_SCAN_MM2.size()> lineFitScan{};
    std::array<StabilityCounts, S234_LINE_FIT_Q_SCAN_MM2.size() + 1> lineFitBands{};
    long long invalidLineFit = 0;
    TrackQualityCounts trackQuality;
    // Time-consistency diagnostic: same reference population, never a selection.
    std::array<StabilityCounts, S234_TIME_RMS_SCAN.size()> timeScan{};
    std::array<StabilityCounts, S234_TIME_RMS_SCAN.size() + 1> timeBands{};
    std::array<StabilityCounts, 2> timeOrder{}; // 0 = not monotonic, 1 = monotonic
    long long invalidTime = 0;
    // Created and filled only post-loop, in aggregateDiagnostics().
    std::unique_ptr<TH1D> hTimeRMS, hInverseBetaEff;
    std::unique_ptr<TH2D> hTimeRMSVsResidual, hTimeRMSVsLog10Q;
};

S234Stability s234Stability; // Populated only after ForeachSlot returns.

enum class CandidateQuality {
    valid, ambiguous, invalidCoordinates, degenerateEndpoints, invalidMetric
};

struct DebugHit {
    int index, sectorType;
    float time, pe;
    std::array<float, 2 * N_LAYERS> sidePE;
};

struct FailureDetails {
    float tMin, tMax;
    std::array<int, 3> sectorIndices;
    std::vector<DebugHit> hits;
};

struct CandidateDiagnostic {
    int run, subrun, event, candidateIndex;
    CandidateQuality quality = CandidateQuality::valid;
    double residualMM = std::numeric_limits<double>::quiet_NaN();
    double lineFitQMM2 = std::numeric_limits<double>::quiet_NaN();
    TimeConsistency time;
    CandidateResponse response;
    // Weighted spatial fit, captured for every valid candidate (diagnostic only).
    SpatialFitStatus weightedStatus = SpatialFitStatus::notConfigured;
    double weightedChi2NDoF = std::numeric_limits<double>::quiet_NaN();
    bool trackQualityPass = false;
    // Only nominal failures retain hit-level data, and only when requested.
    std::unique_ptr<FailureDetails> failure;
    int referenceCandidateIndex = -1;
    double candidateTMin = std::numeric_limits<double>::quiet_NaN();
    double candidateTMax = std::numeric_limits<double>::quiet_NaN();
    std::array<int, 3> timingSectorIndices{{-1, -1, -1}};
    NearestS1Timing nearestS1;
    std::array<S1WindowResponse, S234_S1_WINDOW_SCAN.size()> windowResponses{};
    // Shared only among timing-failing reference candidates in this event.
    std::shared_ptr<const Hits> timingFailureHits;
};

struct SlotDiagnostics {
    std::vector<CandidateDiagnostic> s23, s234;
    ResponseCounts s234TupleTrkQual;
    long long noQualityMergedEvents = 0;
    long long noQualityTupleEvents = 0;
    long long trackQualityTupleEvents = 0;
};

std::vector<SlotDiagnostics> slotDiagnostics;

static bool hasExplicitTrackQualityCuts()
{
    return selectionOptions.distanceMM || selectionOptions.freeRMS ||
           selectionOptions.deltaRMS || selectionOptions.spatialChi2NDoF;
}

static bool passesConfiguredTrackQuality(const CandidateDiagnostic& record)
{
    if (!std::isfinite(record.residualMM) || record.residualMM < 0.0) return false;
    if (selectionOptions.distanceMM) {
        if (!std::isfinite(record.residualMM) ||
            record.residualMM > *selectionOptions.distanceMM) return false;
    } else if (!hasExplicitTrackQualityCuts() &&
               record.residualMM > NOMINAL_S234_DISTANCE_MM) {
        return false;
    }
    if (selectionOptions.freeRMS &&
        (!record.time.valid || !std::isfinite(record.time.rms) ||
         record.time.rms > *selectionOptions.freeRMS)) return false;
    if (selectionOptions.deltaRMS &&
        (!record.time.fixedSpeedValid || !std::isfinite(record.time.deltaRMS) ||
         record.time.deltaRMS > *selectionOptions.deltaRMS)) return false;
    if (selectionOptions.spatialChi2NDoF &&
        (record.weightedStatus != SpatialFitStatus::valid ||
         !std::isfinite(record.weightedChi2NDoF) ||
         record.weightedChi2NDoF > *selectionOptions.spatialChi2NDoF)) return false;
    return true;
}

static bool validS234Geometry(const Candidate& candidate, const Hits& hits,
                              double& distance)
{
    if (candidate.s2Indices.empty() || candidate.s3Indices.empty() ||
        candidate.s4Indices.empty()) return false;
    const auto& p2 = hits.at(candidate.s2Indices.front()).pos;
    const auto& p3 = hits.at(candidate.s3Indices.front()).pos;
    const auto& p4 = hits.at(candidate.s4Indices.front()).pos;
    const auto finite = [](const auto& p) {
        return std::isfinite(p.x()) && std::isfinite(p.y()) && std::isfinite(p.z());
    };
    if (!finite(p2) || !finite(p3) || !finite(p4) ||
        (p2.x() == p4.x() && p2.y() == p4.y() && p2.z() == p4.z())) return false;
    distance = s234ResidualMM(candidate, hits);
    return std::isfinite(distance) && distance >= 0.0;
}

static CandidateDiagnostic configuredTrackQualityRecord(
    const Candidate& candidate, const Hits& hits, const CandidateResponse& response)
{
    CandidateDiagnostic record{};
    record.response = response;
    if (!validS234Geometry(candidate, hits, record.residualMM)) return record;
    if (selectionOptions.freeRMS || selectionOptions.deltaRMS)
        record.time = s234TimeConsistency(candidate, hits);
    if (selectionOptions.spatialChi2NDoF) {
        const auto fit = fitS234WeightedLine(candidate, hits);
        record.weightedStatus = fit.status;
        record.weightedChi2NDoF = fit.chi2NDoF;
    }
    record.trackQualityPass = passesConfiguredTrackQuality(record);
    return record;
}

static std::string trackQualityPolicyDescription()
{
    const auto value = [](const std::optional<double>& cut, const char* units = "") {
        if (!cut) return std::string("off");
        std::ostringstream text;
        text << std::setprecision(12) << "<= " << *cut << units;
        return text.str();
    };
    std::ostringstream text;
    text << "Cuts: distance " <<
        (selectionOptions.distanceMM ? value(selectionOptions.distanceMM, " mm") :
         hasExplicitTrackQualityCuts() ? "off" :
         "<= " + std::to_string(NOMINAL_S234_DISTANCE_MM) + " mm (default)")
         << ", free-slope RMS " << value(selectionOptions.freeRMS)
         << ", delta RMS " << value(selectionOptions.deltaRMS)
         << ", weighted chi2/ndof " << value(selectionOptions.spatialChi2NDoF)
         << "; all active cuts AND; timing fit "
         << (selectionOptions.freeRMS || selectionOptions.deltaRMS ? "required" : "off");
    return text.str();
}

struct DenominatorStages {
    long long raw = 0, merged = 0, unique = 0, matched = 0;

    void add(const DenominatorStages& other)
    {
        raw += other.raw;
        merged += other.merged;
        unique += other.unique;
        matched += other.matched;
    }
    bool differs() const
    {
        return raw != merged || merged != unique || matched != unique || raw != matched;
    }
};

struct DenominatorEvent {
    int run, subrun, event, analysis;
    DenominatorStages counts;
};

struct S1234Event {
    int run, subrun, event;
    // noTrkQual, trkQual; each stores all combinations, unique components.
    std::array<std::array<long long, 2>, 2> counts{};
};

struct S1234Multiplicity {
    // Families, all/unique, visible multiplicities 0..19 plus overflow >=20.
    std::array<std::array<std::array<long long, 21>, 2>, 2> bins{};
    std::vector<S1234Event> events;
};

struct CombinationSlot {
    // S23 raw, S234 raw, S234 nominal all, S234 merged before quality.
    std::array<ResponseCounts, 4> responses{};
    // Visible bins 0..19 and overflow; one entry for every event, including zero.
    std::array<std::array<long long, 21>, 4> multiplicity{};
    std::array<DenominatorStages, 2> totals{};
    std::array<long long, 2> events{}, mismatches{}, rawMergedMismatches{}, matchedUniqueMismatches{};
    std::vector<DenominatorEvent> differences;
    S1234Multiplicity s1234;
};

std::vector<CombinationSlot> combinationSlots;

static void recordS1234(
    S1234Multiplicity& output, int run, int subrun, int event, const Hits& hits,
    const std::vector<Coincidence<3>>& triplets,
    const std::vector<Coincidence<3>>& qualifiedTriplets)
{
    S1234Event row{run, subrun, event};
    for (int family = 0; family < 2; ++family) {
        const auto quads = enumerateS1234(family == 0 ? triplets : qualifiedTriplets, hits);
        row.counts[family] = {static_cast<long long>(quads.size()),
                            static_cast<long long>(mergeS1234(quads).size())};
        for (int mode = 0; mode < 2; ++mode)
            ++output.bins[family][mode][std::min(row.counts[family][mode], 20LL)];
    }
    output.events.push_back(row);
}

static void recordDenominators(CombinationSlot& slot, int run, int subrun, int event,
                               int analysis, const DenominatorStages& counts)
{
    slot.totals[analysis].add(counts);
    ++slot.events[analysis];
    slot.rawMergedMismatches[analysis] += counts.raw != counts.merged;
    slot.matchedUniqueMismatches[analysis] += counts.matched != counts.unique;
    if (counts.differs()) {
        ++slot.mismatches[analysis];
        slot.differences.push_back({run, subrun, event, analysis, counts});
    }
}

static void captureFailure(CandidateDiagnostic& record,
                           const Candidate& candidate, const Hits& hits)
{
    if (!WRITE_DEBUG_FAILS ||
        classifyS1(record.response, MIN_PE_THRESHOLD) == S1Outcome::pass) return;

    record.failure = std::make_unique<FailureDetails>();
    auto& details = *record.failure;
    details.tMin = candidate.tMin;
    details.tMax = candidate.tMax;
    details.sectorIndices = {
        candidate.s2Indices.front(), candidate.s3Indices.front(),
        candidate.s4Indices.empty() ? -1 : candidate.s4Indices.front()};

    std::vector<int> indices = candidate.s2Indices;
    indices.insert(indices.end(), candidate.s3Indices.begin(), candidate.s3Indices.end());
    indices.insert(indices.end(), candidate.s4Indices.begin(), candidate.s4Indices.end());
    sortUnique(indices);
    details.hits.reserve(indices.size());
    for (const int index : indices) {
        const auto& hit = hits.at(index);
        DebugHit saved{index, hit.sectorType, hit.time, hit.PEs, {}};
        std::copy(hit.sidePEsPerLayer.begin(), hit.sidePEsPerLayer.end(),
                  saved.sidePE.begin());
        details.hits.push_back(saved);
    }
}

// ==========================
// INITIALIZATION
// ==========================
static void initializeMode(AnalysisMode& mode)
{
    mode.tracksPerEvent = new TH1D(
        ("hTracksPerEvent" + mode.prefix).c_str(),
        (mode.description +
         " Candidates per Event;N_{cand};Events").c_str(),
        20, -0.5, 19.5);
    if (&mode == &modeS234) {
        mode.tracksPerEvent->SetTitle(
            ("Nominal S234: exactly one S2/S3/S4, valid distance #leq " +
             std::to_string(NOMINAL_S234_DISTANCE_MM) +
             " mm;N_{selected candidates};Events").c_str());
    }

    if (!WRITE_DEBUG_FAILS || mode.aggregateOnly) return;

    const std::string stem = plotPath("ineffEvents_" + mode.prefix);
    mode.debugText.open(stem + ".txt");

    if (!mode.debugText) {
        throw std::runtime_error("Cannot open " + stem + ".txt");
    }

    mode.debugFile = std::make_unique<TFile>(
        (stem + ".root").c_str(), "RECREATE");

    if (mode.debugFile->IsZombie()) {
        throw std::runtime_error("Cannot open " + stem + ".root");
    }


    
    mode.debugFile->cd();

    mode.debugTree = new TTree(
        ("ineffEvents" + mode.prefix).c_str(),
        ("Failed " + mode.description + " candidates at " +
         std::to_string(MIN_PE_THRESHOLD) + " PE (data only)").c_str());
    mode.debugTree->SetDirectory(mode.debugFile.get());
    mode.debugTree->Branch("run", &tRun, "run/L");
    mode.debugTree->Branch("subrun", &tSubrun, "subrun/L");
    mode.debugTree->Branch("event", &tEvent, "event/L");
    mode.debugTree->Branch("sectorType", &tSectorType, "sectorType/I");
    mode.debugTree->Branch("time", &tTime, "time/D");
    mode.debugTree->Branch("pe", &tPE, "pe/D");
    mode.debugTree->Branch("sidePE", tSidePE, "sidePE[8]/D");
    if (&mode == &modeS234) {
        mode.debugTree->Branch("candidateIndex", &tCandidateIndex, "candidateIndex/I");
        mode.debugTree->Branch("hitIndex", &tHitIndex, "hitIndex/I");
        mode.debugTree->Branch("s2Index", &tS2Index, "s2Index/I");
        mode.debugTree->Branch("s3Index", &tS3Index, "s3Index/I");
        mode.debugTree->Branch("s4Index", &tS4Index, "s4Index/I");
        mode.debugTree->Branch("residualMM", &tResidualMM, "residualMM/D");
        mode.debugTree->Branch("nominalDistanceMM", &tNominalDistanceMM, "nominalDistanceMM/D");
        mode.debugTree->Branch("s1Outcome", &tS1Outcome);
        mode.debugTree->Branch("s1Coincidences", &tS1Coincidences, "s1Coincidences/L");
        mode.debugTree->Branch("timeCompatibleS1", &tTimeCompatibleS1, "timeCompatibleS1/L");
        mode.debugTree->Branch("timeResidualRMS", &tTimeResidualRMS, "timeResidualRMS/D");
        mode.debugTree->Branch("lineFitQMM2", &tLineFitQMM2, "lineFitQMM2/D");
        mode.debugTree->Branch("fixedSpeedBestRMS", &tFixedSpeedBestRMS, "fixedSpeedBestRMS/D");
        mode.debugTree->Branch("fixedSpeedDirection", &tFixedSpeedDirection, "fixedSpeedDirection/I");
        mode.debugTree->Branch("deltaRMS", &tDeltaRMS, "deltaRMS/D");
        mode.debugTree->Branch("inverseBetaEff", &tInverseBetaEff, "inverseBetaEff/D");
        mode.debugTree->Branch("timeOrderMonotonic", &tTimeOrderMonotonic, "timeOrderMonotonic/I");
    }

    gROOT->cd();


}

static void initializeS1Histograms()
{
    hS1PEs = new TH1D(
        "hS1PEs", "All PEs in Sector 1;PE;Counts", 200, 0, 1000);

    hS1SidePEs = new TH1D(
        "hS1SidePEs", ";PE;Counts", 200, 0, 500);

    hS1SidePEsZoom = new TH1D(
        "hS1SidePEsZoom", ";PE;Counts", 200, 0, 50);

    for (int layer = 0; layer < N_LAYERS; ++layer) {
        for (int side = 0; side < 2; ++side) {
            hEachS1SidePEs[layer][side] = new TH1D(
                Form("hLayer%dSide%d", layer, side),
                Form("Layer %d Side %d;PE;Counts", layer, side),
                200, 0, 500);

            hEachS1SidePEsZoom[layer][side] = new TH1D(
                Form("hLayer%dSide%dZoom", layer, side),
                Form("Layer %d Side %d Zoom;PE;Counts", layer, side),
                200, 0, 50);
        }
    }
}

// ==========================
// DEBUG OUTPUT
// ==========================
static void dumpFailures(
    AnalysisMode& mode,
    const CandidateDiagnostic& record)
{
    if (!record.failure) return;
    const auto& details = *record.failure;

    mode.debugText
        << "RUN " << record.run
        << ", SUBRUN " << record.subrun
        << ", EVENT " << record.event
        << " [" << mode.prefix << "]\n"
        << "\tTIME WINDOW: ["
        << details.tMin << ", " << details.tMax << "]\n";

    if (&mode == &modeS234) {
        tCandidateIndex = record.candidateIndex;
        tResidualMM = record.residualMM;
        tS2Index = details.sectorIndices[0];
        tS3Index = details.sectorIndices[1];
        tS4Index = details.sectorIndices[2];
        const auto& response = record.response;
        tS1Outcome = S1_OUTCOME_NAMES[static_cast<std::size_t>(
            classifyS1(response, MIN_PE_THRESHOLD))];
        tS1Coincidences = response.s1Coincidences;
        tTimeCompatibleS1 = response.timeCompatibleS1;
        tTimeResidualRMS = record.time.rms;
        tLineFitQMM2 = record.lineFitQMM2;
        tFixedSpeedBestRMS = record.time.fixedSpeedBestRMS;
        tFixedSpeedDirection = record.time.fixedSpeedDirection;
        tDeltaRMS = record.time.deltaRMS;
        tInverseBetaEff = record.time.valid ? record.time.inverseBetaEff()
                                            : std::numeric_limits<double>::quiet_NaN();
        tTimeOrderMonotonic = record.time.monotonic;
        mode.debugText << "\tCANDIDATE " << tCandidateIndex
                       << ", S2/S3/S4 INDICES: " << tS2Index << '/'
                       << tS3Index << '/' << tS4Index
                       << ", RESIDUAL_MM: " << tResidualMM
                       << ", S1_OUTCOME: " << tS1Outcome
                       << ", S1_COINCIDENCES: " << tS1Coincidences
                       << ", TIME_COMPATIBLE_S1: " << tTimeCompatibleS1
                       << ", LINE_FIT_Q_MM2: " << tLineFitQMM2
                       << ", FREE_SLOPE_RMS: " << tTimeResidualRMS
                       << ", FIXED_SPEED_BEST_RMS: " << tFixedSpeedBestRMS
                       << ", FIXED_SPEED_DIRECTION: " << tFixedSpeedDirection
                       << ", DELTA_RMS: " << tDeltaRMS << '\n';
    }

    for (const auto& hit : details.hits) {
        tRun = record.run;
        tSubrun = record.subrun;
        tEvent = record.event;
        tSectorType = hit.sectorType;
        tTime = hit.time;
        tPE = hit.pe;
        tHitIndex = hit.index;

        std::copy(
            hit.sidePE.begin(),
            hit.sidePE.end(),
            tSidePE);

        if (mode.debugTree->Fill() < 0) {
            throw std::runtime_error(
                "Failed to fill debug tree for " + mode.prefix);
        }

        mode.debugText
            << "\t SECTOR TYPE: " << hit.sectorType
            << ", TIME: " << hit.time
            << ", PE: " << hit.pe
            << ", SIDEPEsPERLAYER: [";

        for (int j = 0; j < 8; ++j) {
            if (j != 0) mode.debugText << ", ";
            mode.debugText << hit.sidePE[j];
        }

        // Do not flush after every line.
        mode.debugText << "]\n";
    }
}

// ==========================
// DEFERRED DIAGNOSTIC AGGREGATION
// ==========================
static void accumulateResponse(ResponseCounts& mode, const CandidateResponse& response)
{
    ++mode.totalCandidates;
    for (int i = 0; i < N_KEYS; ++i) {
        const bool pass0 = response.side0 >= keyList[i];
        const bool pass1 = response.side1 >= keyList[i];
        mode.passSide0[i] += pass0;
        mode.passSide1[i] += pass1;
        mode.passCombined[i] += pass0 || pass1;
        mode.failSide0[i] += !pass0;
        mode.failSide1[i] += !pass1;
        mode.failCombined[i] += !(pass0 || pass1);

        for (int layer = 0; layer < N_LAYERS; ++layer) {
            const bool layer0 = layerSidePasses(response, layer, 0, keyList[i]);
            const bool layer1 = layerSidePasses(response, layer, 1, keyList[i]);
            mode.passLayer[layer][0][i] += layer0 || layer1;
            mode.passLayer[layer][1][i] += layer0;
            mode.passLayer[layer][2][i] += layer1;
        }
        const bool any0 = atLeastOneLayerPasses(response, 0, keyList[i]);
        const bool any1 = atLeastOneLayerPasses(response, 1, keyList[i]);
        mode.passAtLeastOne[0][i] += any0 || any1;
        mode.passAtLeastOne[1][i] += any0;
        mode.passAtLeastOne[2][i] += any1;
    }

}

static void processCandidates(AnalysisMode& mode, const CandidateDiagnostic& record)
{
    accumulateResponse(mode, record.response);
    dumpFailures(mode, record);
}

static std::size_t selectS234(
    const std::vector<Candidate>& built,
    const Hits& hits, const std::vector<S1CachedHit>& cache,
    int run, int subrun, int event,
    std::vector<CandidateDiagnostic>& records)
{
    std::size_t selected = 0;
    std::shared_ptr<const Hits> timingFailureHits;
    int referenceCandidateIndex = 0;
    for (const auto& candidate : built) {
        records.push_back({run, subrun, event, -1});
        auto& record = records.back();
        record.referenceCandidateIndex = referenceCandidateIndex++;
        if (!isUnambiguousS234(candidate)) {
            record.quality = CandidateQuality::ambiguous;
            continue;
        }
        double distance = std::numeric_limits<double>::quiet_NaN();
        if (!validS234Geometry(candidate, hits, distance)) {
            const auto& p2 = hits.at(candidate.s2Indices.front()).pos;
            const auto& p3 = hits.at(candidate.s3Indices.front()).pos;
            const auto& p4 = hits.at(candidate.s4Indices.front()).pos;
            const auto finite = [](const auto& p) {
                return std::isfinite(p.x()) && std::isfinite(p.y()) &&
                       std::isfinite(p.z());
            };
            record.quality = !finite(p2) || !finite(p3) || !finite(p4)
                ? CandidateQuality::invalidCoordinates
                : p2.x() == p4.x() && p2.y() == p4.y() && p2.z() == p4.z()
                    ? CandidateQuality::degenerateEndpoints
                    : CandidateQuality::invalidMetric;
            continue;
        }
        // One S1 scan per valid S234 candidate, reused for every selection.
        record.response = evaluateCandidate(candidate, cache);
        record.candidateTMin = candidate.tMin;
        record.candidateTMax = candidate.tMax;
        record.timingSectorIndices = {candidate.s2Indices.front(), candidate.s3Indices.front(),
                                      candidate.s4Indices.front()};
        record.nearestS1 = nearestS1Timing(candidate, cache);
        record.windowResponses = s1WindowResponses(candidate, cache);
        if (record.response.timeCompatibleS1 == 0) {
            if (!timingFailureHits) timingFailureHits = std::make_shared<const Hits>(hits);
            record.timingFailureHits = timingFailureHits;
        }
        record.residualMM = distance;
        record.lineFitQMM2 = s234LineFitQMM2(candidate, hits, distance);
        record.time = s234TimeConsistency(candidate, hits);
        // Returns notConfigured immediately unless all three long axes are set.
        const auto weighted = fitS234WeightedLine(candidate, hits);
        record.weightedStatus = weighted.status;
        record.weightedChi2NDoF = weighted.chi2NDoF;
        record.trackQualityPass = passesConfiguredTrackQuality(record);
        if (distance <= NOMINAL_S234_DISTANCE_MM) {
            record.candidateIndex = static_cast<int>(selected++);
            captureFailure(record, candidate, hits);
        }
    }
    return selected;
}

static void writeS234TimingComparison();
static void writeS234TimingRegions();
static void writeS234FailureComposition();
static void writeS234TimingQualitySlices();
static void writeS234TimeWindowDiagnostics();
static void mergeResponseCounts(ResponseCounts& target, const ResponseCounts& source);

static void aggregateTrackQualityModes()
{
    static_cast<ResponseCounts&>(modeS234TrkQual) = ResponseCounts{};
    static_cast<ResponseCounts&>(modeS234AllTrkQual) = ResponseCounts{};
    std::set<std::tuple<int, int, int>> qualityMergedEvents;
    long long mergedEvents = 0, tupleEvents = 0, qualityTupleEvents = 0;
    long long ambiguousExcluded = 0;
    for (const auto& slot : slotDiagnostics) {
        for (const auto& record : slot.s234) {
            if (record.quality == CandidateQuality::ambiguous) ++ambiguousExcluded;
            if (!record.trackQualityPass) continue;
            accumulateResponse(modeS234TrkQual, record.response);
            qualityMergedEvents.emplace(record.run, record.subrun, record.event);
        }
        mergeResponseCounts(modeS234AllTrkQual, slot.s234TupleTrkQual);
        mergedEvents += slot.noQualityMergedEvents;
        tupleEvents += slot.noQualityTupleEvents;
        qualityTupleEvents += slot.trackQualityTupleEvents;
    }
    modeS234NoTrkQual.selectedEvents = mergedEvents;
    modeS234TrkQual.selectedEvents =
        static_cast<long long>(qualityMergedEvents.size());
    modeS234AllNoTrkQual.selectedEvents = tupleEvents;
    modeS234AllTrkQual.selectedEvents = qualityTupleEvents;
    modeS234TrkQual.ambiguousMergedComponents = ambiguousExcluded;
    modeS234AllTrkQual.ambiguousMergedComponents = 0;
    for (auto* mode : {&modeS234NoTrkQual, &modeS234AllNoTrkQual,
                       &modeS234TrkQual, &modeS234AllTrkQual})
        mode->totalInputEvents = totalEvents.load(std::memory_order_relaxed);
}

static void aggregateDiagnostics()
{
    aggregateTrackQualityModes();
    // Single-threaded, post-loop: safe to create and fill ROOT histograms.
    auto& stability = s234Stability;
    stability.hTimeRMS = std::make_unique<TH1D>(
        "hS234TimeResidualRMS",
        "S234 time-consistency (unweighted, diagnostic);RMS time residual (time units);"
        "Valid unambiguous candidates", 150, 0.0, 15.0);
    stability.hInverseBetaEff = std::make_unique<TH1D>(
        "hS234InverseBetaEff",
        "S234 effective 1/#beta = c #times fitted dt/ds (assumes mm and ns, signed, + = S2#rightarrowS4);"
        "Effective 1/#beta;Valid unambiguous candidates", 200, -10.0, 10.0);
    stability.hTimeRMSVsResidual = std::make_unique<TH2D>(
        "hS234TimeRMSVsResidual",
        "S234 space vs time consistency;S3 residual from S2/S4 line (mm);"
        "RMS time residual (time units)", 100, 0.0, 500.0, 75, 0.0, 15.0);
    stability.hTimeRMSVsLog10Q = std::make_unique<TH2D>(
        "hS234TimeRMSVsLog10Q",
        "S234 line-fit vs time consistency;log_{10}(Q / mm^{2});"
        "RMS time residual (time units)", 70, -1.0, 6.0, 75, 0.0, 15.0);


    for (auto& slot : slotDiagnostics) {
        for (const auto& record : slot.s23) processCandidates(modeS23, record);
        for (const auto& record : slot.s234) {
            ++s234Stability.built;
            switch (record.quality) {
            case CandidateQuality::ambiguous:
                ++s234Stability.ambiguous;
                continue;
            case CandidateQuality::invalidCoordinates:
                ++s234Stability.invalidCoordinates;
                continue;
            case CandidateQuality::degenerateEndpoints:
                ++s234Stability.degenerateEndpoints;
                continue;
            case CandidateQuality::invalidMetric:
                ++s234Stability.invalidMetric;
                continue;
            case CandidateQuality::valid:
                break;
            }

 s234Stability.reference.add(record.response);
            const auto edge = std::lower_bound(
                S234_DISTANCE_SCAN_MM.begin(), S234_DISTANCE_SCAN_MM.end(), record.residualMM);
            s234Stability.bands[edge - S234_DISTANCE_SCAN_MM.begin()].add(record.response);
            s234Stability.trackQuality.add(record.residualMM, record.candidateIndex >= 0);
            if (std::isfinite(record.lineFitQMM2) && record.lineFitQMM2 >= 0.0) {
                const auto fitEdge = std::lower_bound(
                    S234_LINE_FIT_Q_SCAN_MM2.begin(), S234_LINE_FIT_Q_SCAN_MM2.end(),
                    record.lineFitQMM2);
                s234Stability.lineFitBands[fitEdge - S234_LINE_FIT_Q_SCAN_MM2.begin()]
                    .add(record.response);
            } else {
                ++s234Stability.invalidLineFit;
            }

 if (record.time.valid) {
                const auto timeEdge = std::lower_bound(
                    S234_TIME_RMS_SCAN.begin(), S234_TIME_RMS_SCAN.end(), record.time.rms);
                s234Stability.timeBands[timeEdge - S234_TIME_RMS_SCAN.begin()]
                    .add(record.response);
                s234Stability.timeOrder[record.time.monotonic == 1].add(record.response);
                stability.hTimeRMS->Fill(record.time.rms);
                if (std::isfinite(record.time.inverseBetaEff()))
                    stability.hInverseBetaEff->Fill(record.time.inverseBetaEff());
                stability.hTimeRMSVsResidual->Fill(record.residualMM, record.time.rms);
                if (record.lineFitQMM2 > 0.0 && std::isfinite(record.lineFitQMM2)) {
                    stability.hTimeRMSVsLog10Q->Fill(std::log10(record.lineFitQMM2),
                                                     record.time.rms);
                }

 } else {
                ++s234Stability.invalidTime;
            }
            if (record.candidateIndex >= 0) processCandidates(modeS234, record);
        }
        slot.s23.clear();
    }

    
    
    // Cumulative cuts are sums of disjoint bands; classify each response only
    // for the reference and its band, not again for every distance cut.
    StabilityCounts cumulative;
    for (std::size_t i = 0; i < s234Stability.scan.size(); ++i) {
        cumulative.merge(s234Stability.bands[i]);
        s234Stability.scan[i] = cumulative;
    }
    StabilityCounts fitCumulative;
    for (std::size_t i = 0; i < s234Stability.lineFitScan.size(); ++i) {
        fitCumulative.merge(s234Stability.lineFitBands[i]);
        s234Stability.lineFitScan[i] = fitCumulative;
    }
    StabilityCounts timeCumulative;
    for (std::size_t i = 0; i < s234Stability.timeScan.size(); ++i) {
        timeCumulative.merge(s234Stability.timeBands[i]);
        s234Stability.timeScan[i] = timeCumulative;
    }
    if (DO_S234) {
        writeS234TimingComparison();
        // These writers need the candidate records, before diagnostic cleanup.
        writeS234TimingRegions();
        writeS234FailureComposition();
        writeS234TimingQualitySlices();
        writeS234TimeWindowDiagnostics();
    }
    slotDiagnostics.clear();
}

// ==========================
// EVENT LOOP
// ==========================
static void efficiency(
    unsigned int slot,
    const int& event,
    const int& run,
    const int& subrun,
    const Hits& recoHits)
{
    totalEvents.fetch_add(1, std::memory_order_relaxed);

    {
        std::lock_guard<std::mutex> lock(hMutex);

        for (const auto& hit : recoHits) {
            if (hit.sectorType != 1) continue;

            hS1PEs->Fill(hit.PEs);

            for (int j = 0; j < 8; ++j) {
                const float pe = hit.sidePEsPerLayer[j];

                hS1SidePEs->Fill(pe);
                hS1SidePEsZoom->Fill(pe);
                hEachS1SidePEs[j / 2][j % 2]->Fill(pe);
                hEachS1SidePEsZoom[j / 2][j % 2]->Fill(pe);
            }
        }
    }

    std::vector<Candidate> candidatesS23;
    std::vector<Candidate> builtS234;
    auto& records = slotDiagnostics.at(slot);
    std::size_t selectedS234 = 0;

    // Exactly one cache, shared by both analyses for this event.
    const auto cache = buildS1Cache(recoHits);
    auto& combinations = combinationSlots.at(slot);
    std::array<long long, 4> eventMultiplicity{};
    if (DO_S23) {
        const auto pairs = enumerateS23(recoHits);
        candidatesS23 = mergeCoincidences(pairs, MAX_TIME_DIFF_S2S3);
        for (const auto& pair : pairs)
            accumulateResponse(combinations.responses[0],
                               evaluateCandidate(tupleCandidate(pair), cache));
        eventMultiplicity[0] = static_cast<long long>(pairs.size());
        const auto merged = static_cast<long long>(candidatesS23.size());
        recordDenominators(combinations, run, subrun, event, 0,
                           {eventMultiplicity[0], merged, merged, eventMultiplicity[0]});
    }
    if (DO_S234) {
        const auto triplets = enumerateS234(recoHits);
        std::vector<Coincidence<3>> qualifiedTriplets;
        builtS234 = mergeCoincidences(triplets, MAX_TIME_DIFF_S234);
        if (!builtS234.empty()) ++records.noQualityMergedEvents;
        if (!triplets.empty()) ++records.noQualityTupleEvents;
        bool hasQualifiedTuple = false;
        for (const auto& triplet : triplets) {
            const auto candidate = tupleCandidate(triplet);
            const auto response = evaluateCandidate(candidate, cache);
            accumulateResponse(combinations.responses[1], response);
            const auto qualityRecord =
                configuredTrackQualityRecord(candidate, recoHits, response);
            const double distance = qualityRecord.residualMM;
            const bool validGeometry = std::isfinite(distance) && distance >= 0.0;
            // No component-ambiguity requirement on raw tuples. Legacy nominal
            // matching retains its finite distance <=100 mm definition.
            if (validGeometry &&
                distance <= NOMINAL_S234_DISTANCE_MM) {
                accumulateResponse(combinations.responses[2], response);
                ++eventMultiplicity[2];
            }
            if (validGeometry) {
                if (qualityRecord.trackQualityPass) {
                    qualifiedTriplets.push_back(triplet);
                    accumulateResponse(records.s234TupleTrkQual, response);
                    hasQualifiedTuple = true;
                }
            }
        }
        recordS1234(combinations.s1234, run, subrun, event, recoHits,
                    triplets, qualifiedTriplets);
        if (hasQualifiedTuple) ++records.trackQualityTupleEvents;
        for (const auto& candidate : builtS234)
            accumulateResponse(combinations.responses[3], evaluateCandidate(candidate, cache));
        eventMultiplicity[1] = static_cast<long long>(triplets.size());
        eventMultiplicity[3] = static_cast<long long>(builtS234.size());
        selectedS234 = selectS234(builtS234, recoHits, cache, run, subrun, event,
                                 records.s234);
        recordDenominators(combinations, run, subrun, event, 1,
                           {eventMultiplicity[1], eventMultiplicity[3],
                            static_cast<long long>(selectedS234), eventMultiplicity[2]});
    }
    for (std::size_t mode = 0; mode < eventMultiplicity.size(); ++mode) {
        if ((mode == 0 && !DO_S23) || (mode != 0 && !DO_S234)) continue;
        ++combinations.multiplicity[mode][std::min(eventMultiplicity[mode], 20LL)];
    }

    {
        std::lock_guard<std::mutex> lock(hMutex);

        if (DO_S23) {
            modeS23.tracksPerEvent->Fill(candidatesS23.size());
        }
        if (DO_S234) {
            modeS234.tracksPerEvent->Fill(selectedS234);
        }
    }

    if (DO_S23) {
        for (std::size_t i = 0; i < candidatesS23.size(); ++i) {
            const auto& candidate = candidatesS23[i];
            records.s23.push_back({run, subrun, event, static_cast<int>(i)});
            auto& record = records.s23.back();
            record.response = evaluateCandidate(candidate, cache);
            captureFailure(record, candidate, recoHits);
        }
    }
}

// ==========================
// SUMMARIES AND PLOTS
// ==========================
static int annotation8Index()
{
    const auto found = std::find(keyList.begin(), keyList.end(), 8);
    return found == keyList.end() ? -1 : static_cast<int>(found - keyList.begin());
}

static std::string quotedCSVField(const std::string& value)
{
    std::string escaped = "\"";
    for (const char character : value) {
        if (character == '"') escaped += '"';
        escaped += character;
    }
    return escaped + '"';
}

static std::string format5(double value)
{
    std::ostringstream text;
    text << std::defaultfloat << std::setprecision(5) << value;
    return text.str();
}

static void addEfficiencyPoint(TGraphAsymmErrors& graph, double x,
                               long long passes, long long total)
{
    if (total <= 0) return;
    const double efficiency = static_cast<double>(passes) / total;
    const double lower = TEfficiency::ClopperPearson(total, passes, INEFFICIENCY_CL, false);
    const double upper = TEfficiency::ClopperPearson(total, passes, INEFFICIENCY_CL, true);
    const int point = graph.GetN();
    graph.SetPoint(point, x, efficiency);
    graph.SetPointError(point, 0, 0, efficiency - lower, upper - efficiency);
}

static std::string count8Label(const std::string& label, long long passes,
                              long long denominator, bool available = true)
{
    const std::string counts = label + ": N_{pass}(8 PE)/D = " +
        (available ? std::to_string(passes) : "NA") + "/" +
        std::to_string(denominator);
    if (!available || denominator <= 0) return counts + "; #epsilon = NA";
    const double efficiency = static_cast<double>(passes) / denominator;
    const double lower = TEfficiency::ClopperPearson(
        denominator, passes, INEFFICIENCY_CL, false);
    const double upper = TEfficiency::ClopperPearson(
        denominator, passes, INEFFICIENCY_CL, true);
    return counts + "; #epsilon = " + format5(efficiency) + "^{+" +
        format5(upper - efficiency) + "}_{-" + format5(efficiency - lower) + "}";
}

static std::string count8Label(const std::string& label, const Counts& passes,
                              long long denominator)
{
    const int index = annotation8Index();
    return count8Label(label, index >= 0 ? passes[index] : 0, denominator, index >= 0);
}

// DrawLatex returns pad-owned copies, not references to this stack object.
static void plotNotes(const std::vector<std::string>& lines)
{
    gPad->SetTopMargin(std::max(0.25, 0.08 + 0.045 * lines.size()));
    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);
    text.SetTextSize(0.028);
    for (std::size_t i = 0; i < lines.size(); ++i) {
        text.DrawLatex(0.11, 0.94 - 0.043 * i, lines[i].c_str());
    }
}

static void histogramNotes(TH1& histogram,
                           const std::vector<std::string>& extra = {})
{
    histogram.SetStats(false);
    std::vector<std::string> lines{
        "S1 N_{pass}(8 PE)/D: N/A (histogram only)",
        "Entries = " + std::to_string(static_cast<long long>(histogram.GetEntries())) +
        "; processed events = " + std::to_string(totalEvents.load())};
    lines.insert(lines.end(), extra.begin(), extra.end());
    plotNotes(lines);
}

struct PlotCount8 {
    std::string selection, side;
    long long passes, total;
    bool available;
};

static void appendCount8(std::vector<PlotCount8>& rows, const std::string& selection,
                         const StabilityCounts& counts)
{
    const int index = annotation8Index();
    const std::array<const char*, 3> sides{"combined_OR", "side0", "side1"};
    for (int side = 0; side < 3; ++side) {
        const bool available = index >= 0 && (side == 0 || MIN_PE_THRESHOLD == 8);
        const long long passes = !available ? -1 : side == 0
            ? counts.outcomes[index][static_cast<std::size_t>(S1Outcome::pass)]
            : counts.pass[side];
        rows.push_back({selection, sides[side], passes, counts.retained, available});
    }
}

static void persistCount8(const std::string& stem, const std::vector<PlotCount8>& rows)
{
    std::ofstream csv(stem + "_8PECounts.csv");
    if (!csv) throw std::runtime_error("Cannot open 8 PE count CSV: " + stem);
    csv << "selection,side,pe_threshold,passes,total,available,defined\n";
    TFile output((stem + "_8PECounts.root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot open 8 PE count ROOT: " + stem);
    TTree tree("counts8PE", "Integer counts; passes=-1 when unavailable; defined requires D>0");
    tree.SetDirectory(nullptr);
    std::string selection, side;
    Long64_t passes = 0, total = 0;
    Int_t threshold = 8;
    Bool_t available = false, defined = false;
    tree.Branch("selection", &selection);
    tree.Branch("side", &side);
    tree.Branch("peThreshold", &threshold, "peThreshold/I");
    tree.Branch("passes", &passes, "passes/L");
    tree.Branch("total", &total, "total/L");
    tree.Branch("available", &available, "available/O");
    tree.Branch("defined", &defined, "defined/O");
    for (const auto& row : rows) {
        selection = row.selection;
        side = row.side;
        passes = row.passes;
        total = row.total;
        available = row.available;
        defined = available && total > 0;
        csv << selection << ',' << side << ",8,";
        if (available) csv << passes; else csv << "NA";
        csv << ',' << total << ',' << available << ',' << defined << '\n';
        if (tree.Fill() < 0) throw std::runtime_error("Cannot fill 8 PE count tree");
    }
    csv.close();
    if (!csv || tree.Write() <= 0) throw std::runtime_error("Cannot write 8 PE counts");
    output.Close();
    gROOT->cd();
}

static std::vector<std::string> count8Table(const std::vector<PlotCount8>& rows)
{
    std::vector<std::string> lines;
    for (const auto& row : rows) {
        lines.push_back(count8Label(row.selection + " / " + row.side,
                                   row.passes, row.total, row.available));
    }
    return lines;
}

// Tables are additional pages in the same PDF, so every varying denominator is
// visible without squeezing dozens of cut/bin counts into the response panel.
static void saveWithCountTable(TCanvas& canvas, const std::string& filename,
                               const std::vector<std::string>& lines)
{
    canvas.Print((filename + "[").c_str());
    canvas.Print(filename.c_str());
    constexpr std::size_t perPage = 22;
    for (std::size_t begin = 0; begin < lines.size(); begin += perPage) {
        TCanvas table("cCount8Table", "", 1200, 900);
        TLatex text;
        text.SetNDC();
        text.SetTextFont(42);
        text.SetTextSize(0.026);
        text.DrawLatex(0.05, 0.95, "Integer counts (candidates, not independent events)");
        for (std::size_t i = begin; i < std::min(begin + perPage, lines.size()); ++i) {
            text.DrawLatex(0.05, 0.89 - 0.037 * (i - begin), lines[i].c_str());
        }
        table.Print(filename.c_str());
    }
    canvas.Print((filename + "]").c_str());
}

static void printSummary(const AnalysisMode& mode)
{
    const double denominator =
        static_cast<double>(mode.totalCandidates);

    std::cout << "\n===== S1 GIVEN " << mode.description << " =====\n";

    for (int i = 0; i < N_KEYS; ++i) {
        const auto printSide =
            [&](const char* label, long long passes) {
                const double efficiency =
                    denominator > 0.0 ? passes / denominator : 0.0;

                std::cout
                    << '\t' << label << '\n'
                    << '\t' << GREEN << "PASSES: " << passes << RESET
                    << ", " << RED << "EFFICIENCY: "
                    << format5(efficiency) << RESET << '\n';
            };

        std::cout << "---- KEY " << keyList[i] << " PE ----\n";
        printSide("SIDE 0", mode.passSide0[i]);
        printSide("SIDE 1", mode.passSide1[i]);
        printSide("COMBINED", mode.passCombined[i]);

        std::cout << "\tFAILED CANDIDATES: "
                  << mode.failCombined[i] << "\n\n";
    }

    std::cout << "Total " << mode.description
              << " candidates: " << mode.totalCandidates << '\n';
}

static void makeEfficiencyPlot(const AnalysisMode& mode)
{
    const std::string& prefix = mode.prefix;

    // Center every bin on its actual threshold.
    const double xmin = keyList.front() - 0.5 * STEP_PE;
    const double xmax = keyList.back() + 0.5 * STEP_PE;

    TH1D passedC(
        (prefix + "_hPassCombined").c_str(), "",
        N_KEYS, xmin, xmax);
    TH1D passed0(
        (prefix + "_hPassSide0").c_str(), "",
        N_KEYS, xmin, xmax);
    TH1D passed1(
        (prefix + "_hPassSide1").c_str(), "",
        N_KEYS, xmin, xmax);
    TH1D total(
        (prefix + "_hTotal").c_str(), "",
        N_KEYS, xmin, xmax);

    for (int i = 0; i < N_KEYS; ++i) {
        passedC.SetBinContent(i + 1, mode.passCombined[i]);
        passed0.SetBinContent(i + 1, mode.passSide0[i]);
        passed1.SetBinContent(i + 1, mode.passSide1[i]);
        total.SetBinContent(i + 1, mode.totalCandidates);
    }

    TEfficiency combined(passedC, total);
    TEfficiency side0(passed0, total);
    TEfficiency side1(passed1, total);

    combined.SetStatisticOption(TEfficiency::kFCP);
    side0.SetStatisticOption(TEfficiency::kFCP);
    side1.SetStatisticOption(TEfficiency::kFCP);
    combined.SetConfidenceLevel(INEFFICIENCY_CL);
    side0.SetConfidenceLevel(INEFFICIENCY_CL);
    side1.SetConfidenceLevel(INEFFICIENCY_CL);

    const auto style =
        [](TEfficiency& efficiency, int color, int marker) {
            efficiency.SetLineColor(color);
            efficiency.SetMarkerColor(color);
            efficiency.SetMarkerStyle(marker);
            efficiency.SetMarkerSize(0.7);
        };

    style(combined, kBlack, 20);
    style(side0, kBlue, 21);
    style(side1, kRed, 22);

    const std::array<const char*, 3> names{"combined_OR", "side0", "side1"};
    const std::array<TEfficiency*, 3> efficiencies{&combined, &side0, &side1};
    const std::array<const Counts*, 3> passes{
        &mode.passCombined, &mode.passSide0, &mode.passSide1};
    // Separate sides keep intervals and count annotations readable.
    for (int side = 0; side < 3; ++side) {
        auto& efficiency = *efficiencies[side];
        efficiency.SetTitle((prefix + " / " + names[side] +
                             ";Threshold (PE);Efficiency").c_str());
        TLegend legend(0.65, 0.15, 0.9, 0.25);
        TCanvas canvas(("c_" + prefix + "_" + names[side]).c_str(), "", 1000, 700);
        efficiency.Draw("AP");
        canvas.Update();
        legend.AddEntry(&efficiency, names[side], "lep");
        legend.Draw();
        plotNotes({count8Label(names[side], *passes[side], mode.totalCandidates),
                   "S1 response: #geq" + std::to_string(MIN_LAYERS) + " of " +
                   std::to_string(N_LAYERS) + " layers in one coincidence; 68.27% CP"});
        canvas.SaveAs(plotPath(prefix + "_thresholdEff_" + names[side] + ".pdf").c_str());
    }
}

static void makeFailurePlot(const AnalysisMode& mode)
{
    std::array<double, N_KEYS> x{}, yC{}, y0{}, y1{};

    for (int i = 0; i < N_KEYS; ++i) {
        x[i] = keyList[i];
        yC[i] = mode.failCombined[i];
        y0[i] = mode.failSide0[i];
        y1[i] = mode.failSide1[i];
    }

    TGraph combined(N_KEYS, x.data(), yC.data());
    TGraph side0(N_KEYS, x.data(), y0.data());
    TGraph side1(N_KEYS, x.data(), y1.data());

    combined.SetTitle(
        (mode.prefix +
         " Failed Candidates (raw counts, not normalized; at least " +
         std::to_string(MIN_LAYERS) + " of " + std::to_string(N_LAYERS) +
         " layers);Threshold (PE);Failed Candidates").c_str());

    const auto style = [](TGraph& graph, int color, int marker) {
        graph.SetLineColor(color);
        graph.SetMarkerColor(color);
        graph.SetMarkerStyle(marker);
    };

    style(combined, kBlack, 20);
    style(side0, kBlue, 21);
    style(side1, kRed, 22);

    TCanvas canvas(
        ("cFail_" + mode.prefix).c_str(), "", 1200, 600);
    canvas.SetLogy();

    // Include all three series in the plotted vertical range.
    const double maximum = std::max({
        *std::max_element(yC.begin(), yC.end()),
        *std::max_element(y0.begin(), y0.end()),
        *std::max_element(y1.begin(), y1.end())
    });

    combined.SetMinimum(0.5);
    combined.SetMaximum(std::max(1.0, 1.5 * maximum));

    combined.Draw("AP");
    side0.Draw("P SAME");
    side1.Draw("P SAME");

    TLegend legend(0.65, 0.5, 0.9, 0.68);
    legend.AddEntry(&combined, "Combined", "lep");
    legend.AddEntry(&side0, "Side 0", "lep");
    legend.AddEntry(&side1, "Side 1", "lep");
    legend.Draw();

    plotNotes({count8Label("Combined", mode.passCombined, mode.totalCandidates),
               count8Label("Side 0", mode.passSide0, mode.totalCandidates),
               count8Label("Side 1", mode.passSide1, mode.totalCandidates),
               "Graph shows N_{fail}; annotations explicitly show N_{pass}"});
    canvas.SaveAs(
        plotPath(mode.prefix + "_thresholdFailedEvents.pdf").c_str());
}

static void makeTracksPlot(const AnalysisMode& mode)
{
    const std::string stem = plotPath("uniqueTracksPerEvent_" + mode.prefix);
    const std::string analysis = mode.prefix.substr(0, mode.prefix.find('_'));
    std::ofstream csv(stem + ".csv");
    if (!csv) throw std::runtime_error("Cannot open track multiplicity CSV: " + stem);
    csv << "analysis,mode,policy,bin_index,lower_multiplicity,upper_multiplicity,"
           "is_underflow,is_overflow,events,total_events,total_candidates\n"
        << std::setprecision(17);
    TFile output((stem + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot open track multiplicity ROOT: " + stem);
    TTree bins("trackMultiplicity", "Integer event counts including underflow and overflow");
    bins.SetDirectory(nullptr);
    std::string analysisName = analysis, modeName = mode.prefix, policy = mode.description;
    Int_t binIndex = 0;
    Double_t lowerMultiplicity = 0, upperMultiplicity = 0;
    Bool_t underflow = false, overflow = false;
    Long64_t events = 0, totalEventCount = static_cast<Long64_t>(mode.tracksPerEvent->GetEntries());
    Long64_t candidates = mode.totalCandidates;
    bins.Branch("analysis", &analysisName);
    bins.Branch("mode", &modeName);
    bins.Branch("policy", &policy);
    bins.Branch("binIndex", &binIndex, "binIndex/I");
    bins.Branch("lowerMultiplicity", &lowerMultiplicity, "lowerMultiplicity/D");
    bins.Branch("upperMultiplicity", &upperMultiplicity, "upperMultiplicity/D");
    bins.Branch("isUnderflow", &underflow, "isUnderflow/O");
    bins.Branch("isOverflow", &overflow, "isOverflow/O");
    bins.Branch("events", &events, "events/L");
    bins.Branch("totalEvents", &totalEventCount, "totalEvents/L");
    bins.Branch("totalCandidates", &candidates, "totalCandidates/L");
    const int binCount = mode.tracksPerEvent->GetNbinsX();
    for (binIndex = 0; binIndex <= binCount + 1; ++binIndex) {
        underflow = binIndex == 0;
        overflow = binIndex == binCount + 1;
        lowerMultiplicity = underflow ? -std::numeric_limits<double>::infinity()
            : mode.tracksPerEvent->GetXaxis()->GetBinLowEdge(binIndex);
        upperMultiplicity = overflow ? std::numeric_limits<double>::infinity()
            : mode.tracksPerEvent->GetXaxis()->GetBinUpEdge(binIndex);
        events = static_cast<Long64_t>(mode.tracksPerEvent->GetBinContent(binIndex));
        csv << analysis << ',' << mode.prefix << ',' << quotedCSVField(mode.description) << ','
            << binIndex << ',' << lowerMultiplicity << ',' << upperMultiplicity << ','
            << underflow << ',' << overflow << ',' << events << ',' << totalEventCount
            << ',' << candidates << '\n';
        if (bins.Fill() < 0) throw std::runtime_error("Cannot fill track multiplicity tree");
    }
    csv.close();
    if (!csv || bins.Write() <= 0 || mode.tracksPerEvent->Write() <= 0) {
        throw std::runtime_error("Cannot write track multiplicity counts: " + stem);
    }
    output.Close();
    gROOT->cd();

    TCanvas canvas(
        ("cTracksPerEvent" + mode.prefix).c_str(), "", 800, 600);

    canvas.SetLogy();
    mode.tracksPerEvent->SetLineColor(kBlack);
    mode.tracksPerEvent->Draw("HIST");

    std::vector<std::string> labels{
        "Candidates = " + std::to_string(mode.totalCandidates) +
        "; overflow events = " +
        std::to_string(static_cast<Long64_t>(mode.tracksPerEvent->GetBinContent(binCount + 1)))};
    if (annotation8Index() >= 0 && mode.totalCandidates > 0) {
        labels.push_back(count8Label("Candidate response reference (combined)",
                                    mode.passCombined, mode.totalCandidates));
    }
    histogramNotes(*mode.tracksPerEvent, labels);
    canvas.SaveAs((stem + ".pdf").c_str());
}

static void makeS1Plots()
{
    std::cout << "hS1PEs Entries = "
              << hS1PEs->GetEntries() << '\n';

    {
        TCanvas canvas("cS1PEs", "", 800, 600);
        canvas.SetLogy();
        hS1PEs->Draw();
        histogramNotes(*hS1PEs);
        canvas.SaveAs(plotPath("sector1PEs.pdf").c_str());
    }

    {
        TCanvas canvas("cS1SidePEs", "", 1600, 600);
        canvas.Divide(2, 1);

        canvas.cd(1);
        gPad->SetLogy();
        hS1SidePEs->Draw();
        histogramNotes(*hS1SidePEs);

        canvas.cd(2);
        gPad->SetLogy();
        hS1SidePEsZoom->GetXaxis()->SetRangeUser(0, 50);
        hS1SidePEsZoom->Draw();
        histogramNotes(*hS1SidePEsZoom);

        canvas.SaveAs(
            plotPath("sector1SidePEsPerLayer.pdf").c_str());
    }

    {
        // Pads reference these legends; destroy the canvas before their owners.
        std::vector<std::unique_ptr<TLegend>> legends;
        TCanvas canvas("cS1EachS1SidePEs", "", 1000, 2400);
        canvas.Divide(2, N_LAYERS);

        for (int layer = 0; layer < N_LAYERS; ++layer) {
            canvas.cd(2 * layer + 1);
            gPad->SetLogy();

            auto* side0 = hEachS1SidePEs[layer][0];
            auto* side1 = hEachS1SidePEs[layer][1];

            side0->SetLineColor(kBlue);
            side1->SetLineColor(kRed);

            side0->Draw();
            side1->Draw("SAME");
            histogramNotes(*side0, {"Layer " + std::to_string(layer + 1) +
                "; side 1 entries = " +
                std::to_string(static_cast<long long>(side1->GetEntries())) + " (side 0 above)"});

            auto legend =
                std::make_unique<TLegend>(0.65, 0.58, 0.9, 0.72);
            legend->AddEntry(side0, "Side 0", "l");
            legend->AddEntry(side1, "Side 1", "l");
            legend->Draw();
            legends.push_back(std::move(legend));

            canvas.cd(2 * layer + 2);
            gPad->SetLogy();

            auto* zoom0 = hEachS1SidePEsZoom[layer][0];
            auto* zoom1 = hEachS1SidePEsZoom[layer][1];

            zoom0->SetLineColor(kBlue);
            zoom1->SetLineColor(kRed);
            zoom0->GetXaxis()->SetRangeUser(0, 50);
            zoom1->GetXaxis()->SetRangeUser(0, 50);

            zoom0->Draw();
            zoom1->Draw("SAME");
            histogramNotes(*zoom0, {"Layer " + std::to_string(layer + 1) +
                "; side 1 entries = " +
                std::to_string(static_cast<long long>(zoom1->GetEntries())) + " (side 0 above)"});
        }

        canvas.SaveAs(plotPath("s1SidePEsCoinc.pdf").c_str());
    }
}

// ==========================
// NORMALIZED INEFFICIENCY VS PE (post-loop only)
// ==========================
// Candidate-level observed S1 response, not intrinsic or geometry-corrected
// per-layer efficiency. All series share the candidate denominator of the
// mode; candidates in one event and nested PE thresholds are correlated.
// Central 68.27% Clopper-Pearson interval computed on the failure count.
constexpr std::array<const char*, 3> RESPONSE_SIDE_NAMES{"combined_OR", "side0", "side1"};
constexpr std::array<const char*, 3> RESPONSE_SIDE_LABELS{
    "combined (side 0 OR side 1)", "side 0", "side 1"};

struct InefficiencyPoint {
    long long total = 0, passes = 0, failures = 0;
    double efficiency = std::numeric_limits<double>::quiet_NaN();
    double inefficiency = std::numeric_limits<double>::quiet_NaN();
    double lower = std::numeric_limits<double>::quiet_NaN(); // on inefficiency
    double upper = std::numeric_limits<double>::quiet_NaN(); // on inefficiency
};

static InefficiencyPoint inefficiencyPoint(long long total, long long passes)
{
    InefficiencyPoint point;
    point.total = total;
    point.passes = passes;
    point.failures = total - passes;
    if (total <= 0) return point;
    const double n = static_cast<double>(total);
    const double k = static_cast<double>(point.failures);
    point.efficiency = static_cast<double>(passes) / n;
    point.inefficiency = k / n;
    point.lower = TEfficiency::ClopperPearson(n, k, INEFFICIENCY_CL, false);
    point.upper = TEfficiency::ClopperPearson(n, k, INEFFICIENCY_CL, true);
    return point;
}

struct ResponseSeries {
    std::string selectionType; // nominal_at_least_M_of_4, at_least_1_of_4, single_layer
    int requiredLayers;        // 1 for single_layer (one fixed layer)
    int layer;                 // 0-based; -1 if not a fixed layer
    int side;                  // index into RESPONSE_SIDE_NAMES
    const Counts* pass;
    std::string label;
};

static std::string atLeastLabel(int minimum)
{
    return "#geq" + std::to_string(minimum) + " of " + std::to_string(N_LAYERS) +
           " layers";
}

static std::vector<ResponseSeries> responseSeries(const AnalysisMode& mode)
{
    std::vector<ResponseSeries> series;
    const std::array<const Counts*, 3> nominal{
        &mode.passCombined, &mode.passSide0, &mode.passSide1};
    const std::string nominalType = "nominal_at_least_" + std::to_string(MIN_LAYERS) +
                                    "_of_" + std::to_string(N_LAYERS);
    const std::string oneType = "at_least_1_of_" + std::to_string(N_LAYERS);
    for (int s = 0; s < 3; ++s) {
        series.push_back({nominalType, MIN_LAYERS, -1, s, nominal[s],
                          atLeastLabel(MIN_LAYERS)});
    }
    for (int s = 0; s < 3; ++s) {
        series.push_back({oneType, 1, -1, s, &mode.passAtLeastOne[s],
                          "at least 1 of " + std::to_string(N_LAYERS) + " layers"});
    }
    for (int layer = 0; layer < N_LAYERS; ++layer) {
        for (int s = 0; s < 3; ++s) {
            series.push_back({"single_layer", 1, layer, s, &mode.passLayer[layer][s],
                              "layer " + std::to_string(layer+1)});
        }
    }
    return series;
}

static const ResponseSeries& findSeries(const std::vector<ResponseSeries>& series,
                                        const std::string& type, int layer, int side)
{
    for (const auto& entry : series) {
        if (entry.selectionType == type && entry.layer == layer && entry.side == side) {
            return entry;
        }
    }
    throw std::logic_error("Missing inefficiency series " + type);
}

// Post-loop consistency of the layer-level counts with the nominal counts.
static void validateLayerResponse(const AnalysisMode& mode)
{
    const long long total = mode.totalCandidates;
    const std::array<const Counts*, 3> nominal{
        &mode.passCombined, &mode.passSide0, &mode.passSide1};
    const std::array<const Counts*, 3> nominalFail{
        &mode.failCombined, &mode.failSide0, &mode.failSide1};
    const auto fail = [&](const char* what) {
        throw std::runtime_error(mode.prefix + " layer-response check failed: " + what);
    };
    for (int i = 0; i < N_KEYS; ++i) {
        for (int s = 0; s < 3; ++s) {
            const long long one = mode.passAtLeastOne[s][i];
            if ((*nominal[s])[i] + (*nominalFail[s])[i] != total) fail("pass+fail");
            if (one < 0 || one > total) fail("at-least-one range");
            if ((*nominal[s])[i] > one) fail("nominal multiplicity exceeds at-least-one");
            for (int layer = 0; layer < N_LAYERS; ++layer) {
                const long long single = mode.passLayer[layer][s][i];
                if (single < 0 || single > one) fail("single layer exceeds at-least-one");
                if (i > 0 && single > mode.passLayer[layer][s][i - 1]) fail("nesting");
            }
            if (i > 0 && one > mode.passAtLeastOne[s][i - 1]) fail("nesting");
        }
        for (int layer = 0; layer < N_LAYERS; ++layer) {
            const auto& counts = mode.passLayer[layer];
            if (counts[0][i] < std::max(counts[1][i], counts[2][i]) ||
                counts[0][i] > counts[1][i] + counts[2][i]) {
                fail("layer combined is not side0 OR side1");
            }
        }
        if (mode.passAtLeastOne[0][i] <
                std::max(mode.passAtLeastOne[1][i], mode.passAtLeastOne[2][i]) ||
            mode.passAtLeastOne[0][i] >
                mode.passAtLeastOne[1][i] + mode.passAtLeastOne[2][i]) {
            fail("at-least-one combined is not side0 OR side1");
        }
    }
}

// Positive log-y range covering measured inefficiencies, their interval
// endpoints, and zero-failure upper limits. Fallback only if nothing is plotted.
static std::pair<double, double> inefficiencyRange(
    const std::vector<ResponseSeries>& series, long long total)
{
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = 0.0;
    for (const auto& entry : series) {
        for (int i = 0; i < N_KEYS && total > 0; ++i) {
            const auto point = inefficiencyPoint(total, (*entry.pass)[i]);
            if (point.failures > 0) {
                minimum = std::min(minimum, point.inefficiency);
                if (point.lower > 0.0) minimum = std::min(minimum, point.lower);
            } else if (point.upper > 0.0) {
                minimum = std::min(minimum, point.upper);
            }
            if (point.upper > 0.0) maximum = std::max(maximum, point.upper);
        }
    }
    if (!std::isfinite(minimum) || !(maximum > 0.0)) return {1e-4, 10.0};
    return {0.5 * minimum, 2.0 * maximum};
}

// floor > 0 clips only the drawn lower error bar; 0 keeps the true interval.
static void fillInefficiencyGraphs(const ResponseSeries& entry, long long total,
                                   double floor, TGraphAsymmErrors& measured,
                                   TGraph& upperLimits)
{
    if (total <= 0) return;
    for (int i = 0; i < N_KEYS; ++i) {
        const auto point = inefficiencyPoint(total, (*entry.pass)[i]);
        if (point.failures == 0) {
            upperLimits.SetPoint(upperLimits.GetN(), keyList[i], point.upper);
            continue;
        }
        const int n = measured.GetN();
        const double lowEdge = floor > 0.0 ? std::max(point.lower, floor) : point.lower;
        measured.SetPoint(n, keyList[i], point.inefficiency);
        measured.SetPointError(n, 0.0, 0.0, point.inefficiency - lowEdge,
                               point.upper - point.inefficiency);
    }
}

struct SeriesStyle {
    int color, marker, lineStyle;
};

static void drawInefficiencyPad(
    const AnalysisMode& mode, const std::string& title,
    const std::vector<std::pair<const ResponseSeries*, SeriesStyle>>& entries,
    std::pair<double, double> range,
    std::vector<std::unique_ptr<TObject>>& keep)
{
    gPad->SetLogy();
    gPad->SetGridy();
    gPad->SetTopMargin(mode.provenance.empty() ? 0.4 : 0.57);
    const double xMin = keyList.front() - STEP_PE;
    const double xMax = keyList.back() + STEP_PE;
    gPad->DrawFrame(xMin, range.first, xMax, range.second, title.c_str());
    if (mode.totalCandidates <= 0) {
        TLatex latex;
        latex.SetNDC();
        latex.SetTextSize(0.04);
        latex.DrawLatex(0.15, 0.4, "No candidates: N_{cand} = 0, inefficiency undefined (NA)");
    }
    auto legend = std::make_unique<TLegend>(
        0.1, mode.provenance.empty() ? 0.61 : 0.37, 0.96,
        mode.provenance.empty() ? 0.94 : 0.68);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextSize(mode.provenance.empty() ? 0.027 : 0.024);
    for (const auto& [entry, style] : entries) {
        auto measured = std::make_unique<TGraphAsymmErrors>();
        auto limits = std::make_unique<TGraph>();
        fillInefficiencyGraphs(*entry, mode.totalCandidates, range.first, *measured, *limits);
        measured->SetMarkerStyle(style.marker);
        measured->SetMarkerSize(0.7);
        measured->SetMarkerColor(style.color);
        measured->SetLineColor(style.color);
        measured->SetLineStyle(style.lineStyle);
        limits->SetMarkerStyle(32); // open down triangle at the upper bound
        limits->SetMarkerSize(0.9);
        limits->SetMarkerColor(style.color);
        if (measured->GetN() > 0) measured->Draw("P SAME");
        if (limits->GetN() > 0) limits->Draw("P SAME");
        std::string label;
        if (mode.provenance.empty()) {
            label = count8Label(entry->label, *entry->pass, mode.totalCandidates);
        } else {
            const int index = annotation8Index();
            const auto point = inefficiencyPoint(
                mode.totalCandidates, index >= 0 ? (*entry->pass)[index] : 0);
            label = entry->label + ": P/F/D = " +
                (index >= 0 ? std::to_string(point.passes) : "NA") + "/" +
                (index >= 0 ? std::to_string(point.failures) : "NA") + "/" +
                std::to_string(mode.totalCandidates) + "; ineff = " +
                (index >= 0 && mode.totalCandidates > 0 ? format5(point.inefficiency) : "NA");
        }
        legend->AddEntry(measured.get(), label.c_str(), "lep");
        keep.push_back(std::move(measured));
        keep.push_back(std::move(limits));
    }
    auto limitKey = std::make_unique<TGraph>();
    limitKey->SetMarkerStyle(32);
    limitKey->SetMarkerColor(kGray + 2);
    legend->AddEntry(limitKey.get(), "N_{fail}=0: 68.27% CP upper limit", "p");
    legend->Draw();
    if (!mode.provenance.empty()) {
        TLatex annotation;
        annotation.SetNDC();
        annotation.SetTextFont(42);
        annotation.SetTextSize(0.023);
        std::istringstream words(mode.provenance);
        std::string line, word;
        std::vector<std::string> policyLines;
        while (words >> word) {
            if (!line.empty() && line.size() + word.size() + 1 > 105) {
                policyLines.push_back(line);
                line.clear();
            }
            if (!line.empty()) line += ' ';
            line += word;
        }
        if (!line.empty()) policyLines.push_back(line);
        double y = 0.98;
        for (const auto& policyLine : policyLines) {
            annotation.DrawLatex(0.1, y, policyLine.c_str());
            y -= 0.032;
        }
        const double retained = mode.retentionBaseline > 0
            ? static_cast<double>(mode.totalCandidates) / mode.retentionBaseline
            : std::numeric_limits<double>::quiet_NaN();
        const std::string events =
            "Events with candidates = " + std::to_string(modeSelectedEvents(mode)) + "/" +
            std::to_string(modeTotalInputEvents(mode)) + " input events";
        annotation.DrawLatex(0.1, y, events.c_str());
        const std::string retention =
            "Candidate retention vs own noTrkQual baseline (" +
            std::to_string(mode.retentionBaseline) + ") = " + format5(retained);
        annotation.DrawLatex(0.1, y - 0.032, retention.c_str());
    }
    keep.push_back(std::move(limitKey));
    keep.push_back(std::move(legend));
}

static void writeInefficiencyPlots(const AnalysisMode& mode,
                                   const std::vector<ResponseSeries>& series)
{
    const auto range = inefficiencyRange(series, mode.totalCandidates);
    const std::string nominalType = series.front().selectionType;
    const std::string oneType = "at_least_1_of_" + std::to_string(N_LAYERS);
    const std::string nominalTag = "atLeast" + std::to_string(MIN_LAYERS) + "of" +
                                   std::to_string(N_LAYERS);
    const std::string yAxis = ";S1 PE threshold (PE);Inefficiency = N_{fail} / N_{cand}";
    const std::string head = mode.prefix + ", N_{cand} = " +
                             std::to_string(mode.totalCandidates) + ", 68.27% CP: ";
    const std::array<int, 3> sideColors{kBlack, kBlue, kRed};
    const std::array<int, N_LAYERS> layerColors{kBlue, kRed, kGreen + 2, kMagenta + 1};
    const std::array<int, N_LAYERS> layerMarkers{20, 21, 22, 33};
    // Long pad titles; restored below so existing plots keep their style.
    const float titleSize = gStyle->GetTitleFontSize();
    gStyle->SetTitleFontSize(0.035);

    // (a) Nominal multiplicity, per side and combined.
    {
        std::vector<std::unique_ptr<TObject>> keep;
        std::array<ResponseSeries, 3> relabeledSeries{
            findSeries(series, nominalType, -1, 0), findSeries(series, nominalType, -1, 1),
            findSeries(series, nominalType, -1, 2)};
        std::vector<std::pair<const ResponseSeries*, SeriesStyle>> relabeled;
        for (int s = 0; s < 3; ++s) {
            relabeledSeries[s].label = RESPONSE_SIDE_LABELS[s];
            relabeled.push_back({&relabeledSeries[s], {sideColors[s], 20 + s, 1}});
        }
        TCanvas canvas(("cIneff_" + mode.prefix).c_str(), "", 900, 700);
        drawInefficiencyPad(mode, head + atLeastLabel(MIN_LAYERS) +
                                      " in one coincidence" + yAxis,
                            relabeled, range, keep);
        canvas.SaveAs(plotPath(mode.prefix + "_inefficiencyVsPE_" + nominalTag +
                               "_logy.pdf").c_str());
    }

    // (b,c) Side-specific PDFs keep layer comparisons and intervals readable.
    for (int s = 0; s < 3; ++s) {
        std::vector<std::unique_ptr<TObject>> keep;
        TCanvas canvas(("cIneffLayers_" + mode.prefix + "_" +
                        RESPONSE_SIDE_NAMES[s]).c_str(), "", 1200, 800);
        std::vector<std::pair<const ResponseSeries*, SeriesStyle>> entries;
        for (int layer = 0; layer < N_LAYERS; ++layer) {
            entries.push_back({&findSeries(series, "single_layer", layer, s),
                               {layerColors[layer], layerMarkers[layer], 1}});
        }
        entries.push_back({&findSeries(series, nominalType, -1, s), {kBlack, 25, 2}});
        drawInefficiencyPad(mode, head + "single layers, " +
                                      RESPONSE_SIDE_LABELS[s] + yAxis,
                            entries, range, keep);
        canvas.SaveAs(plotPath(mode.prefix + "_inefficiencyVsPE_singleLayer_" +
                               RESPONSE_SIDE_NAMES[s] + "_logy.pdf").c_str());
    }
    for (int s = 0; s < 3; ++s) {
        std::vector<std::unique_ptr<TObject>> keep;
        TCanvas canvas(("cIneffMultiplicity_" + mode.prefix + "_" +
                        RESPONSE_SIDE_NAMES[s]).c_str(), "", 1200, 800);
        std::vector<std::pair<const ResponseSeries*, SeriesStyle>> entries{
            {&findSeries(series, "single_layer", 0, s), {kBlue, 20, 1}},
            {&findSeries(series, "single_layer", 1, s), {kRed, 21, 1}},
            {&findSeries(series, "single_layer", 2, s), {kGreen + 2, 22, 1}},
            {&findSeries(series, "single_layer", 3, s), {kMagenta + 1, 33, 1}},
            {&findSeries(series, nominalType, -1, s), {kBlack, 21, 1}}};
        if (!mode.provenance.empty())
            entries.push_back({&findSeries(series, oneType, -1, s), {kOrange + 7, 24, 2}});
        drawInefficiencyPad(mode, head + "single-layer comparison vs " +
                                      atLeastLabel(MIN_LAYERS) +
                                      ", " + RESPONSE_SIDE_LABELS[s] + yAxis,
                            entries, range, keep);
        const std::string comparisonName = mode.provenance.empty()
            ? "_inefficiencyVsPE_atLeast1of" + std::to_string(N_LAYERS) +
                  "_singleLayer_vs_" + nominalTag
            : "_inefficiencyVsPE_singleLayer_vs_atLeast1orAtLeast" +
                  std::to_string(MIN_LAYERS) + "of" + std::to_string(N_LAYERS);
        canvas.SaveAs(plotPath(mode.prefix + comparisonName + "_" +
                               RESPONSE_SIDE_NAMES[s] + "_logy.pdf").c_str());
    }
    gStyle->SetTitleFontSize(titleSize);
}

// CSV, ROOT (counts tree + unclipped graphs), notes, and log-y PDFs.
static void writeInefficiency(const AnalysisMode& mode)
{
    validateLayerResponse(mode);
    

    const auto series = responseSeries(mode);
    const long long total = mode.totalCandidates;
    const long long inputEventCount = modeTotalInputEvents(mode);
    const long long selectedEventCount = modeSelectedEvents(mode);
    const std::string stem = plotPath(mode.prefix + "_inefficiencyVsPE");

    std::ofstream csv(stem + ".csv");
    std::ofstream notes(stem + ".txt");
    if (!csv || !notes) throw std::runtime_error("Cannot open " + stem + " outputs");
    csv << "mode,selection_type,required_layers,layer_index,side,pe_threshold,total,passes,"
           "failures,efficiency,inefficiency,inefficiency_cp68_lower,inefficiency_cp68_upper,"
           "efficiency_cp68_lower,efficiency_cp68_upper,plotted_as,analysis,policy,provenance,"
           "command_line,retention_baseline,retention_fraction,total_input_events,"
           "events_with_candidates,ambiguous_excluded\n"
        << std::setprecision(17);

    TFile output((stem + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot open " + stem + ".root");
    output.cd();
    TTree tree("inefficiency",
               (mode.prefix + " S1 candidate-level response; inefficiency = failures/total; "
                "layerIndex 0-based, -1 = not a fixed layer").c_str());
    tree.SetDirectory(nullptr);
    std::string modeName = mode.prefix, selectionType, side;
    std::string analysis = mode.prefix.substr(0, mode.prefix.find('_')), policy = mode.description;
    std::string provenance = mode.provenance;
    std::string commandLine = selectionOptions.commandLine;
    Int_t requiredLayers = 0, layerIndex = -1, sideIndex = 0, peThreshold = 0;
    Long64_t totalCount = total, passes = 0, failures = 0;
    Double_t efficiency = 0, inefficiencyValue = 0, lower = 0, upper = 0;
    Double_t efficiencyLower = 0, efficiencyUpper = 0;
    Double_t retentionFraction = mode.retentionBaseline > 0
        ? static_cast<double>(total) / mode.retentionBaseline
        : std::numeric_limits<double>::quiet_NaN();
    Long64_t retentionBaseline = mode.provenance.empty() ? -1 : mode.retentionBaseline;
    Long64_t totalInputEvents = inputEventCount;
    Long64_t eventsWithCandidates = selectedEventCount;
    Long64_t ambiguousMergedComponents = mode.provenance.empty()
        ? -1 : mode.ambiguousMergedComponents;
    Double_t confidence = INEFFICIENCY_CL;
    tree.Branch("mode", &modeName);
    tree.Branch("analysis", &analysis);
    tree.Branch("policy", &policy);
    tree.Branch("provenance", &provenance);
    tree.Branch("commandLine", &commandLine);
    tree.Branch("retentionBaseline", &retentionBaseline, "retentionBaseline/L");
    tree.Branch("retentionFraction", &retentionFraction, "retentionFraction/D");
    tree.Branch("totalInputEvents", &totalInputEvents, "totalInputEvents/L");
    tree.Branch("eventsWithCandidates", &eventsWithCandidates, "eventsWithCandidates/L");
    tree.Branch("ambiguousMergedComponents", &ambiguousMergedComponents,
                "ambiguousMergedComponents/L");
    tree.Branch("selectionType", &selectionType);
    tree.Branch("requiredLayers", &requiredLayers, "requiredLayers/I");
    tree.Branch("layerIndex", &layerIndex, "layerIndex/I");
    tree.Branch("sideIndex", &sideIndex, "sideIndex/I"); // 0=OR, 1=side0, 2=side1
    tree.Branch("side", &side);
    tree.Branch("peThreshold", &peThreshold, "peThreshold/I");
    tree.Branch("total", &totalCount, "total/L");
    tree.Branch("passes", &passes, "passes/L");
    tree.Branch("failures", &failures, "failures/L");
    tree.Branch("efficiency", &efficiency, "efficiency/D");
    tree.Branch("efficiencyLower", &efficiencyLower, "efficiencyLower/D");
    tree.Branch("efficiencyUpper", &efficiencyUpper, "efficiencyUpper/D");
    tree.Branch("inefficiency", &inefficiencyValue, "inefficiency/D");
    tree.Branch("inefficiencyLower", &lower, "inefficiencyLower/D");
    tree.Branch("inefficiencyUpper", &upper, "inefficiencyUpper/D");
    tree.Branch("confidenceLevel", &confidence, "confidenceLevel/D");

    for (const auto& entry : series) {
        selectionType = entry.selectionType;
        requiredLayers = entry.requiredLayers;
        layerIndex = entry.layer;
        sideIndex = entry.side;

        side = RESPONSE_SIDE_NAMES[entry.side];
        for (int i = 0; i < N_KEYS; ++i) {
            const auto point = inefficiencyPoint(total, (*entry.pass)[i]);
            if (point.passes + point.failures != total) {
                throw std::runtime_error("Inefficiency pass/fail accounting disagrees");
            }
            peThreshold = keyList[i];
            passes = point.passes;
            failures = point.failures;
            efficiency = point.efficiency;
            inefficiencyValue = point.inefficiency;
            lower = point.lower;
            upper = point.upper;
            efficiencyLower = 1.0 - upper;
            efficiencyUpper = 1.0 - lower;
            const char* plotted = total <= 0 ? "omitted_no_candidates"
                                : point.failures == 0 ? "upper_limit" : "measured";
            csv << mode.prefix << ',' << selectionType << ',' << requiredLayers << ',';
            if (layerIndex >= 0) csv << layerIndex; else csv << "NA";
            csv << ',' << side << ',' << peThreshold << ',' << total << ',' << passes << ','
                << failures << ',' << efficiency << ',' << inefficiencyValue << ',' << lower << ','
                << upper << ',' << efficiencyLower << ',' << efficiencyUpper << ',' << plotted
                << ',' << analysis << ',' << quotedCSVField(policy) << ','
                << quotedCSVField(provenance) << ',' << quotedCSVField(commandLine) << ',';
            if (retentionBaseline >= 0) csv << retentionBaseline; else csv << "NA";
            csv << ',';
            if (!mode.provenance.empty()) csv << retentionFraction; else csv << "NA";
            csv << ',';
            if (totalInputEvents >= 0) csv << totalInputEvents; else csv << "NA";
            csv << ',';
            if (eventsWithCandidates >= 0) csv << eventsWithCandidates; else csv << "NA";
            csv << ',';
            if (ambiguousMergedComponents >= 0) csv << ambiguousMergedComponents;
            else csv << "NA";
            csv << '\n';

	    if (tree.Fill() < 0) {
                throw std::runtime_error("Cannot fill inefficiency tree");
            }
	}
	    
        // Unclipped graphs: true intervals; zero failures stored as upper limits.
        std::string name = mode.prefix + "_" + entry.selectionType;
        if (entry.layer >= 0) name += "_layer" + std::to_string(entry.layer);
        name += std::string("_") + RESPONSE_SIDE_NAMES[entry.side];
        TGraphAsymmErrors measured;
        TGraph limits;
        fillInefficiencyGraphs(entry, total, 0.0, measured, limits);
        measured.SetName(name.c_str());
        measured.SetTitle((name + " (failures > 0);S1 PE threshold (PE);Inefficiency").c_str());
        limits.SetName((name + "_zeroFailureUpperLimit").c_str());
        limits.SetTitle((name + " (failures = 0: 68.27% CP upper limit);"
                         "S1 PE threshold (PE);Inefficiency upper limit").c_str());
        if (measured.Write() <= 0 || limits.Write() <= 0) {
            throw std::runtime_error("Cannot write inefficiency graph " + name);
        }
    }
    csv.close();
    if (!csv) throw std::runtime_error("Cannot write " + stem + ".csv");


    if (tree.Write() <= 0) throw std::runtime_error("Cannot write inefficiency tree");
    output.Close();
    gROOT->cd();

    notes << mode.prefix << " normalized S1 inefficiency vs PE threshold (data only)\n"
          << "Denominator for every series: the " << total << " " << mode.description
          << " candidates used by the existing efficiency (no S1 requirement).\n"
          << "Selection provenance: " << (mode.provenance.empty() ? "legacy selection" :
                                            mode.provenance) << '\n'
          << "Command line: " << selectionOptions.commandLine << '\n'
          << "Events with selected candidates: "
          << (selectedEventCount >= 0 ? std::to_string(selectedEventCount) : "NA") << " / "
          << (inputEventCount >= 0 ? std::to_string(inputEventCount) : "NA")
          << " input events.\n"
          << "Ambiguous merged components in the baseline (excluded from trkQual): "
          << (mode.provenance.empty() ? "NA" :
              std::to_string(mode.ambiguousMergedComponents))
          << ".\n"
          << (mode.provenance.empty()
                  ? "Candidate retention: NA for the legacy output policy.\n"
                  : "Candidate retention vs own noTrkQual baseline: " +
                        std::to_string(mode.totalCandidates) + " / " +
                        std::to_string(mode.retentionBaseline) + " = " +
                        format5(retentionFraction) + "\n")
          << "Time compatibility: both candidate-window endpoints within " << MAX_TIME_DIFF_S1
          << " time units of the S1 coincidence time, as in the existing selection.\n"
          << "nominal_at_least_" << MIN_LAYERS << "_of_" << N_LAYERS << ": >= " << MIN_LAYERS
          << " layers with PE >= T on one side of ONE compatible S1 coincidence; "
             "combined = side0 OR side1 (existing definition).\n"
          << "at_least_1_of_" << N_LAYERS << ": >= 1 layer with PE >= T on one side of one "
             "compatible coincidence; combined = side0 OR side1.\n"
          << "single_layer: fixed layer (0-based index) with PE >= T on that side in some "
             "compatible coincidence; combined = side0 OR side1 of the same layer.\n"
          << "NaN PE never passes; no compatible S1 coincidence fails every series.\n"
          << "Inefficiency = failures/total = 1 - efficiency. Intervals: central "
          << INEFFICIENCY_CL << " Clopper-Pearson on failures; efficiency interval is "
             "[1 - ineff_upper, 1 - ineff_lower].\n"
          << "Zero failures: inefficiency 0 is stored; plots show an open down-triangle at "
             "the interval upper bound. Zero total: NaN/NA and no plotted points.\n"
          << "Lower error bars are only clipped graphically at the plot floor; CSV/ROOT keep "
             "the true interval.\n"
          << "Candidate-level observed response only: not an intrinsic or geometry-corrected "
             "per-layer efficiency, and not particle identification. Candidates in one event "
             "and nested thresholds are correlated; intervals are pointwise diagnostics, not "
             "independent comparisons or significance tests.\n";
    notes.close();
    if (!notes) throw std::runtime_error("Cannot write " + stem + ".txt");

    writeInefficiencyPlots(mode, series);

    const auto nominal = inefficiencyPoint(total, mode.passCombined.front());
    const auto one = inefficiencyPoint(total, mode.passAtLeastOne[0].front());
    std::cout << mode.prefix << " inefficiency at " << keyList.front() << " PE (combined): "
              << "at least " << MIN_LAYERS << " of " << N_LAYERS << " = "
              << format5(nominal.inefficiency)
              << ", at least 1 of " << N_LAYERS << " = " << format5(one.inefficiency);
    for (int layer = 0; layer < N_LAYERS; ++layer) {
        std::cout << ", layer " << layer << " = "
                  << format5(inefficiencyPoint(total, mode.passLayer[layer][0].front()).inefficiency);
    }
    std::cout << "\nInefficiency outputs: " << stem << ".{csv,root,txt} and *_logy.pdf\n";
}

static void finishMode(AnalysisMode& mode)
{
    if (mode.debugFile) {
        bool writeFailed = false;
        if (mode.debugFile->IsOpen()) {
            mode.debugFile->cd();
            writeFailed = mode.debugTree && mode.debugTree->Write() <= 0;
        }

        // The file owns the tree. Release it while ROOT is still active,
        // rather than leaving a closed TFile in a global AnalysisMode.
        mode.debugTree = nullptr;
        mode.debugFile->Close();
        mode.debugFile.reset();
        gROOT->cd();
        mode.debugText.close();
        if (writeFailed) {
            throw std::runtime_error(
                "Failed to write debug tree for " + mode.prefix);
        }
    }
    if (mode.debugText.is_open()) mode.debugText.close();

    printSummary(mode);

    if (mode.totalCandidates > 0) {
        makeEfficiencyPlot(mode);
    } else {
        std::cerr << "WARNING: no " << mode.description
                  << " candidates; skipping efficiency plot.\n";
    }

    makeFailurePlot(mode);
    makeTracksPlot(mode);
    writeInefficiency(mode);
}

static double ratioOrNaN(long long numerator, long long denominator)
{
    return denominator > 0
        ? static_cast<double>(numerator) / static_cast<double>(denominator)
        : std::numeric_limits<double>::quiet_NaN();
}

static void validateS1Outcomes(const StabilityCounts& counts)
{
    const auto passIndex = static_cast<std::size_t>(S1Outcome::pass);
    for (const auto& row : counts.outcomes) {
        long long total = 0;
        for (const auto count : row) {
            if (count < 0) throw std::runtime_error("Negative S234 S1 outcome count");
            total += count;
        }
        if (total != counts.retained) {
            throw std::runtime_error("Inconsistent S234 S1 outcome population");
        }
    }
    if (counts.outcomes.front()[passIndex] != counts.pass[0]) {
        throw std::runtime_error("S234 S1 outcomes disagree with stability passes");
    }
}

// One CSV row per PE threshold and S1 outcome; prefix supplies leading columns.
static void writeOutcomeRows(std::ostream& csv, const StabilityCounts& counts,
                             const std::string& prefix)
{
    const auto passIndex = static_cast<std::size_t>(S1Outcome::pass);
    for (int i = 0; i < N_KEYS; ++i) {
        const auto failures = counts.retained - counts.outcomes[i][passIndex];
        for (std::size_t outcome = 0; outcome < S1_OUTCOME_NAMES.size(); ++outcome) {
            const auto count = counts.outcomes[i][outcome];
            csv << prefix << keyList[i] << ',' << S1_OUTCOME_NAMES[outcome] << ','
                << count << ',' << counts.retained << ',' << failures << ','
                << ratioOrNaN(count, counts.retained) << ','
                << (outcome == passIndex ? std::numeric_limits<double>::quiet_NaN()
                                         : ratioOrNaN(count, failures)) << '\n';
        }
    }
}

static void writeS234S1Diagnostics(const S234Stability& results)
{
    validateS1Outcomes(results.reference);
    StabilityCounts bandSum;
    for (const auto& band : results.bands) {
        validateS1Outcomes(band);
        bandSum.merge(band);
    }
    if (bandSum.outcomes != results.reference.outcomes) {
        throw std::runtime_error("S234 S1 residual bands do not reconcile with reference");
    }
    const auto passIndex = static_cast<std::size_t>(S1Outcome::pass);
    StabilityCounts cumulativeBands;
    for (std::size_t q = 0; q < results.scan.size(); ++q) {
        validateS1Outcomes(results.scan[q]);
        cumulativeBands.merge(results.bands[q]);
        if (cumulativeBands.retained != results.scan[q].retained ||
            cumulativeBands.outcomes != results.scan[q].outcomes) {
            throw std::runtime_error("S234 S1 residual bands disagree with cumulative scan");
        }
        if (S234_DISTANCE_SCAN_MM[q] == NOMINAL_S234_DISTANCE_MM) {
            if (results.scan[q].retained != modeS234.totalCandidates) {
                throw std::runtime_error("S234 nominal and stability populations disagree");
            }
            for (int i = 0; i < N_KEYS; ++i) {
                if (results.scan[q].outcomes[i][passIndex] != modeS234.passCombined[i] ||
                    results.scan[q].retained - results.scan[q].outcomes[i][passIndex] !=
                        modeS234.failCombined[i]) {
                    throw std::runtime_error("S234 nominal S1 outcomes disagree with efficiency");
                }
            }
        }
    }

    std::ofstream overallCSV(plotPath("S234_s1Outcomes.csv"));
    std::ofstream bandCSV(plotPath("S234_s1OutcomesByResidualBand.csv"));
    std::ofstream summary(plotPath("S234_s1Diagnostics.txt"));
    if (!overallCSV || !bandCSV || !summary) {
        throw std::runtime_error("Cannot open S234 S1 diagnostic outputs");
    }
    overallCSV << "pe_threshold,outcome,count,total,failures,fraction_of_population,"
                  "fraction_of_failures\n" << std::setprecision(17);
    bandCSV << "band_index,lower_mm,upper_mm,lower_inclusive,upper_inclusive,"
               "pe_threshold,outcome,count,band_total,band_failures,fraction_within_band,"
               "fraction_of_band_failures\n" << std::setprecision(17);

    summary << "S234 track-quality / S1-response diagnostics (data only)\n"
            << "Built merged candidates: " << results.built
            << "\nRejected ambiguous candidates: " << results.ambiguous
            << "\nRejected invalid coordinates: " << results.invalidCoordinates
            << "\nRejected degenerate geometries: " << results.degenerateEndpoints
            << "\nRejected invalid metric cases: " << results.invalidMetric
            << "\nValid unambiguous reference (no distance cut): " << results.reference.retained
            << "\nNominal distance <= " << NOMINAL_S234_DISTANCE_MM
            << " mm; retained candidates: " << modeS234.totalCandidates
            << "\nNominal S1 threshold: " << MIN_PE_THRESHOLD
            << " PE; at least " << MIN_LAYERS << " layers on either side of one coincidence.\n"
            << "Time compatibility uses both candidate-window endpoints within "
            << MAX_TIME_DIFF_S1 << " time units, inclusive, as in the efficiency selection.\n"
            << "Only coincidence-level crvcoincs positions are used: S3 distance to the "
               "infinite S2/S4 line, in mm; not a calibrated fit chi-square.\n"
            << "No S1 active-area intersection or spatial matching is required. Small residual "
               "does not establish S1 acceptance, detector failure, or particle identity.\n"
            << "Categories are observational only; geometry, timing, and particle-content "
               "contamination cannot be disentangled by these diagnostics alone.\n"
            << "Fractions with zero denominators and failure fractions for pass are NaN. "
               "Counts are candidates, not independent events.\n"
            << "Overall outcomes: S234_s1Outcomes.csv; disjoint-band cross-tab: "
               "S234_s1OutcomesByResidualBand.csv (all PE thresholds).\n";

    writeOutcomeRows(overallCSV, results.reference, "");
    summary << "\nOverall at nominal PE (no distance cut):\n";
    for (std::size_t outcome = 0; outcome < S1_OUTCOME_NAMES.size(); ++outcome) {
        summary << S1_OUTCOME_NAMES[outcome] << ": "
                << results.reference.outcomes.front()[outcome] << '\n';
    }
    summary << "\nResidual-band cross-tab at nominal PE (counts in category order: "
               "no_s1_coincidence, no_time_compatible_s1, "
               "insufficient_layers_above_threshold, pass):\n";
    for (std::size_t b = 0; b < results.bands.size(); ++b) {
        const double lower = b == 0 ? 0.0 : S234_DISTANCE_SCAN_MM[b - 1];
        const double upper = b < S234_DISTANCE_SCAN_MM.size()
            ? S234_DISTANCE_SCAN_MM[b] : std::numeric_limits<double>::infinity();
        std::ostringstream prefix;
        prefix << std::setprecision(17) << b << ',' << lower << ',' << upper << ','
               << (b == 0) << ',' << (b < S234_DISTANCE_SCAN_MM.size()) << ',';
        writeOutcomeRows(bandCSV, results.bands[b], prefix.str());
        summary << (b == 0 ? '[' : '(') << lower << ',' << upper
                << (b < S234_DISTANCE_SCAN_MM.size() ? ']' : ')') << ':';
        for (const auto count : results.bands[b].outcomes.front()) summary << ' ' << count;
        summary << '\n';
    }
    overallCSV.close();
    bandCSV.close();
    summary.close();
    if (!overallCSV || !bandCSV || !summary) {
        throw std::runtime_error("Cannot write S234 S1 diagnostic outputs");
    }
    std::cout << "S234 S1 outcome summaries: " << plotPath("S234_s1Diagnostics.txt") << '\n';
}

// Called only after ForeachSlot returns: no ROOT graphics or new output objects
// are created by worker threads. CSV shifts are absolute efficiency differences.
static void writeS234Stability()
{
    const auto& results = s234Stability;
    std::vector<PlotCount8> annotationCounts;
    appendCount8(annotationCounts, "No distance cut reference", results.reference);
    for (std::size_t i = 0; i < results.scan.size(); ++i) {
        appendCount8(annotationCounts, "distance <= " +
            std::to_string(static_cast<int>(S234_DISTANCE_SCAN_MM[i])) + " mm",
            results.scan[i]);
    }
    persistCount8(plotPath("S234_distanceStability"), annotationCounts);

    long long bandTotal = 0;
    std::array<long long, 3> bandPass{};
    for (const auto& band : results.bands) {
        bandTotal += band.retained;
        for (std::size_t i = 0; i < bandPass.size(); ++i) bandPass[i] += band.pass[i];
    }
    if (results.built != results.ambiguous + results.invalidCoordinates +
                         results.degenerateEndpoints + results.invalidMetric +
                         results.reference.retained ||
        bandTotal != results.reference.retained || bandPass != results.reference.pass) {
        throw std::runtime_error("Inconsistent S234 stability population accounting");
    }
    writeS234S1Diagnostics(results);

    std::cout << "\n===== S234 DISTANCE STABILITY =====\n"
              << "Infinite S2->S4 line; S3 perpendicular residual in mm.\n"
              << "Nominal distance <= " << NOMINAL_S234_DISTANCE_MM << " mm.\n"
              << "S1 combined = side0 OR side1, at " << MIN_PE_THRESHOLD << " PE.\n"
              << "Built merged candidates: " << results.built
              << "\nExcluded ambiguous (not exactly one index per sector): "
              << results.ambiguous
              << "\nExcluded nonfinite coordinates: " << results.invalidCoordinates
              << "\nExcluded degenerate S2/S4 endpoints: " << results.degenerateEndpoints
              << "\nExcluded other invalid metrics: " << results.invalidMetric
              << "\nNo-cut reference/retained-fraction denominator: "
              << results.reference.retained
              << " unambiguous candidates with valid geometry, without a distance cut.\n"
              << "Efficiency = passes/retained; fraction = retained/reference; "
                 "shift = efficiency - no-cut efficiency (absolute, not percent).\n"
              << "Zero denominators give NaN; exclusions never enter the reference.\n";

    std::ofstream scanCSV(plotPath("S234_distanceStability.csv"));
    std::ofstream bandCSV(plotPath("S234_residualBands.csv"));
    if (!scanCSV || !bandCSV) {
        throw std::runtime_error("Cannot open S234 stability CSV outputs");
    }
    const char* header =
        "selection,side,pe_threshold,nominal_distance_mm,lower_mm,upper_mm,"
        "lower_inclusive,upper_inclusive,retained,passes,fails,efficiency,"
        "retained_fraction,efficiency_shift,reference_count,reference_passes,"
        "reference_efficiency,built,excluded_ambiguous,excluded_nonfinite_coordinates,"
        "excluded_degenerate_endpoints,excluded_invalid_metric\n";
    scanCSV << header << std::setprecision(17);
    bandCSV << header << std::setprecision(17);

    TFile output(plotPath("S234_distanceStability.root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot open S234 stability ROOT output");
    output.cd();
    TTree tree("distanceStability",
               "S234 valid unambiguous reference; S1 combined=side0 OR side1; absolute shifts");
    // A stack-owned tree must not be deleted by TFile::Close().
    tree.SetDirectory(nullptr);
    std::string selection, side;
    Int_t kind = 0, sideIndex = 0, peThreshold = MIN_PE_THRESHOLD;
    Bool_t lowerInclusive = true, upperInclusive = true;
    Double_t lowerMM = 0, upperMM = 0, nominalDistanceMM = NOMINAL_S234_DISTANCE_MM;
    Double_t efficiencyValue = 0, fraction = 0, shift = 0, referenceEfficiency = 0;
    Long64_t retained = 0, passes = 0, fails = 0, referenceCount = 0, referencePasses = 0;
    Long64_t built = results.built, ambiguous = results.ambiguous;
    Long64_t nonfinite = results.invalidCoordinates, degenerate = results.degenerateEndpoints;
    Long64_t invalid = results.invalidMetric;
    tree.Branch("selection", &selection);
    tree.Branch("side", &side);
    tree.Branch("kind", &kind, "kind/I"); // 0=no_cut, 1=cumulative, 2=disjoint band
    tree.Branch("sideIndex", &sideIndex, "sideIndex/I"); // 0=OR, 1=side0, 2=side1
    tree.Branch("peThreshold", &peThreshold, "peThreshold/I");
    tree.Branch("nominalDistanceMM", &nominalDistanceMM, "nominalDistanceMM/D");
    tree.Branch("lowerMM", &lowerMM, "lowerMM/D");
    tree.Branch("upperMM", &upperMM, "upperMM/D");
    tree.Branch("lowerInclusive", &lowerInclusive, "lowerInclusive/O");
    tree.Branch("upperInclusive", &upperInclusive, "upperInclusive/O");
    tree.Branch("retained", &retained, "retained/L");
    tree.Branch("passes", &passes, "passes/L");
    tree.Branch("fails", &fails, "fails/L");
    tree.Branch("efficiency", &efficiencyValue, "efficiency/D");
    tree.Branch("retainedFraction", &fraction, "retainedFraction/D");
    tree.Branch("efficiencyShift", &shift, "efficiencyShift/D");
    tree.Branch("referenceCount", &referenceCount, "referenceCount/L");
    tree.Branch("referencePasses", &referencePasses, "referencePasses/L");
    tree.Branch("referenceEfficiency", &referenceEfficiency, "referenceEfficiency/D");
    tree.Branch("built", &built, "built/L");
    tree.Branch("excludedAmbiguous", &ambiguous, "excludedAmbiguous/L");
    tree.Branch("excludedNonfiniteCoordinates", &nonfinite, "excludedNonfiniteCoordinates/L");
    tree.Branch("excludedDegenerateEndpoints", &degenerate, "excludedDegenerateEndpoints/L");
    tree.Branch("excludedInvalidMetric", &invalid, "excludedInvalidMetric/L");

    const std::array<const char*, 3> sideNames{"combined_OR", "side0", "side1"};
    const auto writeRows = [&](std::ofstream& csv, const StabilityCounts& counts) {
        for (sideIndex = 0; sideIndex < 3; ++sideIndex) {
            side = sideNames[sideIndex];
            retained = counts.retained;
            passes = counts.pass[sideIndex];
            fails = retained - passes;
            referenceCount = results.reference.retained;
            referencePasses = results.reference.pass[sideIndex];
            referenceEfficiency = ratioOrNaN(referencePasses, referenceCount);
            efficiencyValue = ratioOrNaN(passes, retained);
            fraction = ratioOrNaN(retained, referenceCount);
            shift = efficiencyValue - referenceEfficiency;
            csv << '"' << selection << "\"," << side << ',' << peThreshold << ','
                << nominalDistanceMM << ',' << lowerMM << ',' << upperMM << ','
                << lowerInclusive << ',' << upperInclusive << ','
                << retained << ',' << passes << ',' << fails << ','
                << efficiencyValue << ',' << fraction << ',' << shift << ','
                << referenceCount << ',' << referencePasses << ',' << referenceEfficiency << ','
                << built << ',' << ambiguous << ',' << nonfinite << ',' << degenerate
                << ',' << invalid << '\n';
            if (tree.Fill() < 0) throw std::runtime_error("Cannot fill S234 stability tree");
            if (kind != 2 && sideIndex == 0) {
                std::cout << selection << ": retained=" << retained
                          << ", passes=" << passes << ", fails=" << fails
                          << ", efficiency=" << format5(efficiencyValue)
                          << ", retained_fraction=" << format5(fraction)
                          << ", efficiency_shift=" << format5(shift) << '\n';
            }
        }
    };

    selection = "no_cut";
    upperMM = std::numeric_limits<double>::infinity();
    upperInclusive = false;
    writeRows(scanCSV, results.reference);
    kind = 1;
    upperInclusive = true;
    for (std::size_t i = 0; i < results.scan.size(); ++i) {
        upperMM = S234_DISTANCE_SCAN_MM[i];
        selection = "distance_le_" + std::to_string(static_cast<int>(upperMM)) + "_mm";
        writeRows(scanCSV, results.scan[i]);
    }

    // lower_bound assigns each finite nonnegative residual to exactly one band:
    // [0,10], (10,20], ..., (300,500], (500,inf).
    kind = 2;
    for (std::size_t i = 0; i < results.bands.size(); ++i) {
        lowerMM = i == 0 ? 0.0 : S234_DISTANCE_SCAN_MM[i - 1];
        upperMM = i < S234_DISTANCE_SCAN_MM.size()
            ? S234_DISTANCE_SCAN_MM[i] : std::numeric_limits<double>::infinity();
        lowerInclusive = i == 0;
        upperInclusive = i < S234_DISTANCE_SCAN_MM.size();
        std::ostringstream label;
        label << (lowerInclusive ? '[' : '(') << lowerMM << ',' << upperMM
              << (upperInclusive ? ']' : ')');
        selection = label.str();
        writeRows(bandCSV, results.bands[i]);
    }
    scanCSV.close();
    bandCSV.close();
    if (!scanCSV || !bandCSV) throw std::runtime_error("Cannot write S234 stability CSV outputs");
    if (tree.Write() <= 0) throw std::runtime_error("Cannot write S234 stability tree");
    output.Close();
    gROOT->cd();

    std::array<TGraphAsymmErrors, 3> efficiencyGraphs;
    TGraph fractionGraph, referenceGraph;
    const std::array<int, 3> colors{kBlack, kBlue, kRed};
    for (std::size_t s = 0; s < efficiencyGraphs.size(); ++s) {
        auto& graph = efficiencyGraphs[s];
        graph.SetLineColor(colors[s]);
        graph.SetMarkerColor(colors[s]);
        graph.SetMarkerStyle(20 + static_cast<int>(s));
        for (std::size_t i = 0; i < results.scan.size(); ++i) {
            const auto& counts = results.scan[i];
            addEfficiencyPoint(graph, S234_DISTANCE_SCAN_MM[i],
                               counts.pass[s], counts.retained);
        }
    }
    for (std::size_t i = 0; i < results.scan.size(); ++i) {
        if (results.reference.retained > 0) {
            fractionGraph.SetPoint(fractionGraph.GetN(), S234_DISTANCE_SCAN_MM[i],
                                   ratioOrNaN(results.scan[i].retained,
                                              results.reference.retained));
        }
    }
    if (results.reference.retained > 0) {
        const double reference = ratioOrNaN(results.reference.pass[0], results.reference.retained);
        referenceGraph.SetPoint(0, S234_DISTANCE_SCAN_MM.front(), reference);
        referenceGraph.SetPoint(1, S234_DISTANCE_SCAN_MM.back(), reference);
    }
    referenceGraph.SetLineColor(kBlack);
    referenceGraph.SetLineStyle(2);
    fractionGraph.SetMarkerStyle(20);
    TCanvas canvas("cS234DistanceStability", "", 1400, 600);
    canvas.Divide(2, 1);
    canvas.cd(1);
    const std::string title = "S234 distance stability, S1 at " +
        std::to_string(MIN_PE_THRESHOLD) +
        " PE (empty selections omitted);Maximum distance (mm);Efficiency";
    gPad->DrawFrame(0.0, 0.0, S234_DISTANCE_SCAN_MM.back() * 1.05, 1.05, title.c_str());
    for (auto& graph : efficiencyGraphs) {
        if (graph.GetN() > 0) graph.Draw("LP SAME");
    }
    if (referenceGraph.GetN() > 0) referenceGraph.Draw("L SAME");
    TLegend legend(0.48, 0.15, 0.89, 0.4);
    legend.AddEntry(&efficiencyGraphs[0], "Combined (side0 OR side1)", "lep");
    legend.AddEntry(&efficiencyGraphs[1], "Side 0", "lep");
    legend.AddEntry(&efficiencyGraphs[2], "Side 1", "lep");
    if (referenceGraph.GetN() > 0) {
        legend.AddEntry(&referenceGraph, "No distance cut: combined reference", "l");
    }
    legend.Draw();
    plotNotes({"68.27% CP errors; 8 PE N_{pass}/D on following count pages",
               "D = candidates retained by that distance cut; reference labeled separately"});
    canvas.cd(2);
    gPad->DrawFrame(0.0, 0.0, S234_DISTANCE_SCAN_MM.back() * 1.05, 1.05,
                   "Valid unambiguous reference only (empty reference: NaN);"
                   "Maximum distance (mm);Retained / no-cut reference");
    if (fractionGraph.GetN() > 0) fractionGraph.Draw("LP SAME");
    plotNotes({"S1 N_{pass}(8 PE)/D: N/A for retained-fraction curve",
               "Actual retained/reference counts on following pages"});
    auto table = count8Table(annotationCounts);
    for (std::size_t i = 0; i < results.scan.size(); ++i) {
        table.push_back("distance <= " + std::to_string(static_cast<int>(S234_DISTANCE_SCAN_MM[i])) +
            " mm: retained/reference = " + std::to_string(results.scan[i].retained) + "/" +
            std::to_string(results.reference.retained) +
            (results.reference.retained <= 0 ? " (NA)" : ""));
    }
    saveWithCountTable(canvas, plotPath("S234_distanceStability.pdf"), table);
}

// Track-quality acceptance of the S234 reference sample, independent of S1.
// Denominator: valid, unambiguous S2/S3/S4 triplets (no residual cut).
// Numerator: those with S3 residual from the S2/S4 line <= cut.
// Called only after ForeachSlot returns and after writeS234Stability().
static void writeS234TrackQuality()
{
    const auto& results = s234Stability;
    const auto& quality = results.trackQuality;

    // The same population and cuts are already counted by the stability scan
    // and by the nominal S234 selection; any disagreement is a bookkeeping bug.
    if (quality.total != results.reference.retained ||
        quality.passNominal != modeS234.totalCandidates) {
        throw std::runtime_error("S234 track-quality population accounting disagrees");
    }
    for (std::size_t i = 0; i < quality.passScan.size(); ++i) {
        if (quality.passScan[i] != results.scan[i].retained ||
            quality.passScan[i] > quality.total ||
            (i > 0 && quality.passScan[i] < quality.passScan[i - 1]) ||
            (S234_DISTANCE_SCAN_MM[i] == NOMINAL_S234_DISTANCE_MM &&
             quality.passScan[i] != quality.passNominal)) {
            throw std::runtime_error("S234 track-quality scan disagrees with stability scan");
        }
    }

    // Central 68.27% Clopper-Pearson interval, matching TEfficiency::kFCP.
    constexpr double CONFIDENCE = INEFFICIENCY_CL;
    struct Point {
        double cutMM, efficiency, binomialError, lower, upper;
        long long passed;
        long long vetoTotal, vetoPassed;
        double vetoEfficiency, vetoBinomialError, vetoLower, vetoUpper;
    };
    const auto evaluate = [&](double cutMM, long long passed,
                              long long vetoTotal, long long vetoPassed) {
        const long long total = quality.total;
        const double nan = std::numeric_limits<double>::quiet_NaN();
        if (vetoTotal != passed || vetoPassed < 0 || vetoPassed > vetoTotal) {
            throw std::runtime_error("S234 track-quality veto population disagrees");
        }
        const double efficiency = ratioOrNaN(passed, total);
        const double vetoEfficiency = ratioOrNaN(vetoPassed, vetoTotal);
        return Point{
            cutMM, efficiency,
            total > 0 ? std::sqrt(efficiency * (1.0 - efficiency) / total) : nan,
            total > 0 ? TEfficiency::ClopperPearson(total, passed, CONFIDENCE, false) : nan,
            total > 0 ? TEfficiency::ClopperPearson(total, passed, CONFIDENCE, true) : nan,
            passed, vetoTotal, vetoPassed, vetoEfficiency,
            vetoTotal > 0
                ? std::sqrt(vetoEfficiency * (1.0 - vetoEfficiency) / vetoTotal) : nan,
            vetoTotal > 0
                ? TEfficiency::ClopperPearson(vetoTotal, vetoPassed, CONFIDENCE, false) : nan,
            vetoTotal > 0
                ? TEfficiency::ClopperPearson(vetoTotal, vetoPassed, CONFIDENCE, true) : nan};
    };

    std::vector<Point> scanPoints;
    for (std::size_t i = 0; i < quality.passScan.size(); ++i) {
        scanPoints.push_back(evaluate(S234_DISTANCE_SCAN_MM[i], quality.passScan[i],
                                     results.scan[i].retained, results.scan[i].pass[0]));
    }
    const Point nominal = evaluate(NOMINAL_S234_DISTANCE_MM, quality.passNominal,
                                  modeS234.totalCandidates, modeS234.passCombined.front());

    std::ofstream csv(plotPath("S234_trackQualityEfficiency.csv"));
    if (!csv) throw std::runtime_error("Cannot open S234 track-quality CSV output");
    csv << "selection,residual_cut_mm,is_nominal,total_valid_unambiguous,passed,failed,"
           "efficiency,binomial_error,cp68_lower,cp68_upper,"
           "veto_total_retained,veto_passed,veto_failed,veto_efficiency,veto_inefficiency,"
           "veto_binomial_error,veto_efficiency_cp68_lower,veto_efficiency_cp68_upper,"
           "veto_inefficiency_cp68_lower,veto_inefficiency_cp68_upper\n"
        << std::setprecision(17);

    std::cout << "\n===== S234 TRACK-QUALITY ACCEPTANCE =====\n"
              << "Denominator: valid, unambiguous S2/S3/S4 triplets (no residual cut, "
                 "no S1 requirement): " << quality.total << '\n'
              << "Pass: S3 perpendicular residual from infinite S2->S4 line <= cut (mm).\n"
              << "Geometric/observational only; does not establish particle identity.\n"
              << "Existing efficiency columns describe geometric acceptance, not S1 response.\n"
              << "Veto efficiency = S1 combined-OR passes / candidates retained at each cut; "
                 "veto inefficiency = failures / same denominator, at "
              << MIN_PE_THRESHOLD << " PE. No S1 requirement in that denominator.\n"
              << "Errors: binomial sqrt(e(1-e)/N) and 68.27% Clopper-Pearson interval.\n";

    const auto writeRow = [&](const std::string& selection, const Point& point, bool isNominal) {
        csv << selection << ',' << point.cutMM << ',' << isNominal << ','
            << quality.total << ',' << point.passed << ','
            << quality.total - point.passed << ',' << point.efficiency << ','
            << point.binomialError << ',' << point.lower << ',' << point.upper << ','
            << point.vetoTotal << ',' << point.vetoPassed << ','
            << point.vetoTotal - point.vetoPassed << ',' << point.vetoEfficiency << ','
            << 1.0 - point.vetoEfficiency << ',' << point.vetoBinomialError << ','
            << point.vetoLower << ',' << point.vetoUpper << ','
            << 1.0 - point.vetoUpper << ',' << 1.0 - point.vetoLower << '\n';
        std::cout << (isNominal ? "NOMINAL " : "") << "residual <= " << point.cutMM
                  << " mm: passed=" << point.passed << '/' << quality.total
                  << ", efficiency=" << format5(point.efficiency)
                  << " +/- " << format5(point.binomialError)
                  << " (CP68 [" << format5(point.lower) << ", " << format5(point.upper) << "])"
                  << "; S1 veto passes/retained=" << point.vetoPassed << '/' << point.vetoTotal
                  << ", veto efficiency=" << format5(point.vetoEfficiency)
                  << ", veto inefficiency=" << format5(1.0 - point.vetoEfficiency)
                  << " (inefficiency CP68 [" << format5(1.0 - point.vetoUpper) << ", "
                  << format5(1.0 - point.vetoLower) << "])\n";
    };
    for (std::size_t i = 0; i < scanPoints.size(); ++i) {
        writeRow("distance_le_" + std::to_string(static_cast<int>(S234_DISTANCE_SCAN_MM[i])) +
                     "_mm",
                 scanPoints[i], S234_DISTANCE_SCAN_MM[i] == NOMINAL_S234_DISTANCE_MM);
    }
    writeRow("nominal", nominal, true);
    csv.close();
    if (!csv) throw std::runtime_error("Cannot write S234 track-quality CSV output");

    // Points with an empty denominator are omitted from graphs (NaN in CSV).
    TGraphAsymmErrors graph;
    graph.SetName("S234_trackQualityEfficiency");
    graph.SetTitle("S234 track-quality acceptance (valid unambiguous S2/S3/S4, "
                   "68.27% Clopper-Pearson);S3 residual cut (mm);Track-quality efficiency");
    for (const auto& point : scanPoints) {
        if (quality.total <= 0) continue;
        const int n = graph.GetN();
        graph.SetPoint(n, point.cutMM, point.efficiency);
        graph.SetPointError(n, 0.0, 0.0, point.efficiency - point.lower,
                            point.upper - point.efficiency);
    }
    graph.SetMarkerStyle(20);
    graph.SetMarkerColor(kBlack);
    graph.SetLineColor(kBlack);

    TGraphAsymmErrors nominalGraph;
    nominalGraph.SetName("S234_trackQualityEfficiencyNominal");
    nominalGraph.SetTitle("Nominal S234 residual cut;S3 residual cut (mm);"
                          "Track-quality efficiency");
    if (quality.total > 0) {
        nominalGraph.SetPoint(0, nominal.cutMM, nominal.efficiency);
        nominalGraph.SetPointError(0, 0.0, 0.0, nominal.efficiency - nominal.lower,
                                   nominal.upper - nominal.efficiency);
    }
    nominalGraph.SetMarkerStyle(29);
    nominalGraph.SetMarkerSize(1.8);
    nominalGraph.SetMarkerColor(kRed);
    nominalGraph.SetLineColor(kRed);

    TFile output(plotPath("S234_trackQualityEfficiency.root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot open S234 track-quality ROOT output");
    output.cd();
    TTree countsTree("trackQualityCounts", "Integer counts underlying track-quality acceptance");
    countsTree.SetDirectory(nullptr);
    Double_t countCut = 0;
    Long64_t countPassed = 0, countTotal = quality.total;
    Long64_t vetoTotal = 0, vetoPassed = 0, vetoFailed = 0;
    Double_t vetoEfficiency = 0, vetoInefficiency = 0, vetoError = 0;
    Double_t vetoLower = 0, vetoUpper = 0, vetoIneffLower = 0, vetoIneffUpper = 0;
    Bool_t countNominal = false;
    countsTree.Branch("residualCutMM", &countCut, "residualCutMM/D");
    countsTree.Branch("passes", &countPassed, "passes/L");
    countsTree.Branch("total", &countTotal, "total/L");
    countsTree.Branch("isNominal", &countNominal, "isNominal/O");
    countsTree.Branch("veto_total_retained", &vetoTotal, "veto_total_retained/L");
    countsTree.Branch("veto_passed", &vetoPassed, "veto_passed/L");
    countsTree.Branch("veto_failed", &vetoFailed, "veto_failed/L");
    countsTree.Branch("veto_efficiency", &vetoEfficiency, "veto_efficiency/D");
    countsTree.Branch("veto_inefficiency", &vetoInefficiency, "veto_inefficiency/D");
    countsTree.Branch("veto_binomial_error", &vetoError, "veto_binomial_error/D");
    countsTree.Branch("veto_efficiency_cp68_lower", &vetoLower, "veto_efficiency_cp68_lower/D");
    countsTree.Branch("veto_efficiency_cp68_upper", &vetoUpper, "veto_efficiency_cp68_upper/D");
    countsTree.Branch("veto_inefficiency_cp68_lower", &vetoIneffLower,
                     "veto_inefficiency_cp68_lower/D");
    countsTree.Branch("veto_inefficiency_cp68_upper", &vetoIneffUpper,
                     "veto_inefficiency_cp68_upper/D");
    const auto setVetoCounts = [&](const Point& point) {
        vetoTotal = point.vetoTotal;
        vetoPassed = point.vetoPassed;
        vetoFailed = vetoTotal - vetoPassed;
        vetoEfficiency = point.vetoEfficiency;
        vetoInefficiency = 1.0 - vetoEfficiency;
        vetoError = point.vetoBinomialError;
        vetoLower = point.vetoLower;
        vetoUpper = point.vetoUpper;
        vetoIneffLower = 1.0 - vetoUpper;
        vetoIneffUpper = 1.0 - vetoLower;
    };
    for (const auto& point : scanPoints) {
        countCut = point.cutMM;
        countPassed = point.passed;
        countNominal = countCut == NOMINAL_S234_DISTANCE_MM;
        setVetoCounts(point);
        if (countsTree.Fill() < 0) throw std::runtime_error("Cannot fill track-quality counts");
    }
    countCut = nominal.cutMM;
    countPassed = nominal.passed;
    countNominal = true;
    setVetoCounts(nominal);
    if (countsTree.Fill() < 0 || countsTree.Write() <= 0) {
        throw std::runtime_error("Cannot write track-quality counts");
    }
    if (graph.Write() <= 0 || nominalGraph.Write() <= 0) {
        throw std::runtime_error("Cannot write S234 track-quality graphs");
    }
    output.Close();
    gROOT->cd();

    TCanvas canvas("cS234TrackQuality", "", 900, 600);
    canvas.SetLogx();
    const double xMin = 0.5 * S234_DISTANCE_SCAN_MM.front();
    const double xMax = 2.0 * S234_DISTANCE_SCAN_MM.back();
    gPad->DrawFrame(xMin, 0.0, xMax, 1.05, graph.GetTitle());
    if (graph.GetN() > 0) graph.Draw("LP SAME");
    if (nominalGraph.GetN() > 0) nominalGraph.Draw("P SAME");
    TLine nominalLine(NOMINAL_S234_DISTANCE_MM, 0.0, NOMINAL_S234_DISTANCE_MM, 1.05);
    nominalLine.SetLineColor(kRed);
    nominalLine.SetLineStyle(2);
    nominalLine.Draw();
    TLegend legend(0.45, 0.15, 0.89, 0.32);
    legend.AddEntry(&graph, "Passed / valid unambiguous S234", "lp");
    legend.AddEntry(&nominalGraph, "Nominal residual cut", "p");
    legend.Draw();
    plotNotes({"Curve: geometric acceptance, not S1 veto efficiency",
               "CSV/ROOT: S1 veto efficiency and inefficiency conditional on retained candidates"});
    std::vector<std::string> table{
        "S1 veto D = retained candidates at each cut, with no S1 requirement",
        "S1 combined OR at " + std::to_string(MIN_PE_THRESHOLD) +
            " PE; inefficiency = 1 - efficiency; complementary CP68 bounds"};
    for (const auto& point : scanPoints) {
        table.push_back("distance <= " + std::to_string(static_cast<int>(point.cutMM)) +
            " mm: track-quality pass/D = " + std::to_string(point.passed) + "/" +
            std::to_string(quality.total) + (quality.total <= 0 ? " (NA)" : ""));
        table.push_back("S1 veto pass/retained = " + std::to_string(point.vetoPassed) +
            "/" + std::to_string(point.vetoTotal) + "; efficiency = " +
            format5(point.vetoEfficiency) + "; inefficiency = " +
            format5(1.0 - point.vetoEfficiency));
    }
    table.push_back("Nominal cut: track-quality pass/D = " + std::to_string(nominal.passed) +
        "/" + std::to_string(quality.total) + (quality.total <= 0 ? " (NA)" : ""));
    table.push_back("Nominal S1 veto efficiency = " + format5(nominal.vetoEfficiency) +
        "; veto inefficiency = " + format5(1.0 - nominal.vetoEfficiency));
    saveWithCountTable(canvas, plotPath("S234_trackQualityEfficiency.pdf"), table);
}

// Independent of the nominal residual selection; all output is post-loop.
static void writeS234LineFitQuality()
{
    const auto& results = s234Stability;
    std::vector<PlotCount8> annotationCounts;
    appendCount8(annotationCounts, "No-cut reference", results.reference);
    for (std::size_t i = 0; i < results.lineFitScan.size(); ++i) {
        appendCount8(annotationCounts, "Q <= " +
            std::to_string(static_cast<int>(S234_LINE_FIT_Q_SCAN_MM2[i])) + " mm2",
            results.lineFitScan[i]);
    }
    persistCount8(plotPath("S234_lineFitQuality"), annotationCounts);
    StabilityCounts bandSum, cumulative;
    for (const auto& band : results.lineFitBands) {
        validateS1Outcomes(band);
        bandSum.merge(band);
    }
    if (bandSum.retained + results.invalidLineFit != results.reference.retained ||
        (results.invalidLineFit == 0 && bandSum.outcomes != results.reference.outcomes)) {
        throw std::runtime_error("S234 line-fit bands disagree with reference");
    }
    for (std::size_t i = 0; i < results.lineFitScan.size(); ++i) {
        cumulative.merge(results.lineFitBands[i]);
        validateS1Outcomes(results.lineFitScan[i]);
        if (cumulative.retained != results.lineFitScan[i].retained ||
            cumulative.outcomes != results.lineFitScan[i].outcomes) {
            throw std::runtime_error("S234 line-fit scan disagrees with bands");
        }
    }

    std::ofstream csv(plotPath("S234_lineFitQuality.csv"));
    std::ofstream summary(plotPath("S234_lineFitQuality.txt"));
    if (!csv || !summary) throw std::runtime_error("Cannot open S234 line-fit summaries");
    csv << "selection,q_cut_mm2,side,pe_threshold,reference_count,retained,passes,fails,"
           "efficiency,retained_fraction,efficiency_shift,invalid_fit_count\n"
        << std::setprecision(17);
    summary << "S234 unweighted orthogonal three-point line-fit quality (data only)\n"
            << "Q = sum of squared perpendicular distances of S2/S3/S4 to their "
               "best-fit infinite 3D line through the centroid, in mm^2.\n"
            << "No position uncertainties are assumed: Q is chi-squared-like only, "
               "not a calibrated chi-square or reduced chi-square; no p-value.\n"
            << "Track quality does not establish particle identity or S1 acceptance.\n"
            << "Inclusive Q cuts are independent of the nominal residual cut. "
               "Existing selections and residual outputs are unchanged.\n"
            << "Reference: all " << results.reference.retained
            << " valid unambiguous S234 candidates before any residual cut or S1 requirement.\n"
            << "Invalid Q values fail all finite cuts but remain in the reference: "
            << results.invalidLineFit << "\nS1 at " << MIN_PE_THRESHOLD
            << " PE; combined = side0 OR side1. Fractions with zero denominators are NaN; "
               "empty graph points are omitted. Counts are candidates, not independent events.\n";

    TFile output(plotPath("S234_lineFitQuality.root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot open S234 line-fit ROOT output");
    output.cd();
    TTree tree("lineFitQuality", "Unweighted Q in mm^2, not calibrated chi-square");
    tree.SetDirectory(nullptr);
    std::string selection, side;
    Double_t cut = 0, efficiencyValue = 0, fraction = 0, shift = 0;
    Long64_t reference = results.reference.retained, retained = 0, passes = 0, fails = 0;
    Long64_t invalid = results.invalidLineFit;
    Int_t peThreshold = MIN_PE_THRESHOLD;
    tree.Branch("selection", &selection);
    tree.Branch("side", &side);
    tree.Branch("qCutMM2", &cut, "qCutMM2/D");
    tree.Branch("peThreshold", &peThreshold, "peThreshold/I");
    tree.Branch("referenceCount", &reference, "referenceCount/L");
    tree.Branch("retained", &retained, "retained/L");
    tree.Branch("passes", &passes, "passes/L");
    tree.Branch("fails", &fails, "fails/L");
    tree.Branch("efficiency", &efficiencyValue, "efficiency/D");
    tree.Branch("retainedFraction", &fraction, "retainedFraction/D");
    tree.Branch("efficiencyShift", &shift, "efficiencyShift/D");
    tree.Branch("invalidFitCount", &invalid, "invalidFitCount/L");

    std::array<TGraphAsymmErrors, 3> efficiencyGraphs;
    TGraph fractionGraph;
    const std::array<const char*, 3> sides{"combined_OR", "side0", "side1"};
    const std::array<int, 3> colors{kBlack, kBlue, kRed};
    const auto writeRows = [&](const StabilityCounts& counts, bool noCut) {
        retained = counts.retained;
        fraction = ratioOrNaN(retained, reference);
        for (std::size_t s = 0; s < sides.size(); ++s) {
            side = sides[s];
            passes = counts.pass[s];
            fails = retained - passes;
            efficiencyValue = ratioOrNaN(passes, retained);
            shift = efficiencyValue - ratioOrNaN(results.reference.pass[s], reference);
            csv << selection << ',' << cut << ',' << side << ',' << peThreshold << ','
                << reference << ',' << retained << ',' << passes << ',' << fails << ','
                << efficiencyValue << ',' << fraction << ',' << shift << ',' << invalid << '\n';
            if (tree.Fill() < 0) throw std::runtime_error("Cannot fill S234 line-fit tree");
            if (!noCut && retained > 0) {
                auto& graph = efficiencyGraphs[s];
                addEfficiencyPoint(graph, cut, passes, retained);
            }
            if (s == 0) {
                summary << selection << ": retained=" << retained << ", S1 passes=" << passes
                        << ", efficiency=" << format5(efficiencyValue) << ", retained_fraction="
                        << format5(fraction) << ", efficiency_shift=" << format5(shift) << '\n';
            }
        }
        if (!noCut && reference > 0) {
            fractionGraph.SetPoint(fractionGraph.GetN(), cut, fraction);
        }
    };
    selection = "no_cut";
    cut = std::numeric_limits<double>::infinity();
    writeRows(results.reference, true);
    for (std::size_t i = 0; i < results.lineFitScan.size(); ++i) {
        cut = S234_LINE_FIT_Q_SCAN_MM2[i];
        selection = "q_le_" + std::to_string(static_cast<int>(cut)) + "_mm2";
        writeRows(results.lineFitScan[i], false);
    }
    csv.close();
    summary.close();
    if (!csv || !summary) throw std::runtime_error("Cannot write S234 line-fit summaries");
    if (tree.Write() <= 0) throw std::runtime_error("Cannot write S234 line-fit tree");
    for (std::size_t s = 0; s < sides.size(); ++s) {
        auto& graph = efficiencyGraphs[s];
        graph.SetName(("lineFitEfficiency_" + std::string(sides[s])).c_str());
        graph.SetTitle("S234 unweighted line fit;Maximum Q (mm^{2});S1 efficiency");
        graph.SetMarkerStyle(20 + static_cast<int>(s));
        graph.SetMarkerColor(colors[s]);
        graph.SetLineColor(colors[s]);
        if (graph.Write() <= 0) throw std::runtime_error("Cannot write S234 line-fit graph");
    }
    fractionGraph.SetName("lineFitRetainedFraction");
    fractionGraph.SetTitle("S234 unweighted line fit;Maximum Q (mm^{2});Retained / no-cut reference");
    fractionGraph.SetMarkerStyle(20);
    if (fractionGraph.Write() <= 0) throw std::runtime_error("Cannot write S234 line-fit fraction");
    output.Close();
    gROOT->cd();

    TCanvas canvas("cS234LineFitQuality", "", 1400, 600);
    canvas.Divide(2, 1);
    const double xMin = S234_LINE_FIT_Q_SCAN_MM2.front() * 0.5;
    const double xMax = S234_LINE_FIT_Q_SCAN_MM2.back() * 2.0;
    canvas.cd(1);
    gPad->SetLogx();
    const std::string title = "S234 unweighted line fit, S1 at " +
        std::to_string(MIN_PE_THRESHOLD) + " PE;Maximum Q (mm^{2});S1 efficiency";
    gPad->DrawFrame(xMin, 0.0, xMax, 1.05, title.c_str());
    for (auto& graph : efficiencyGraphs) {
        if (graph.GetN() > 0) graph.Draw("LP SAME");
    }
    const double baseline = ratioOrNaN(results.reference.pass[0], reference);
    TLine referenceLine(xMin, baseline, xMax, baseline);
    referenceLine.SetLineStyle(2);
    if (reference > 0) referenceLine.Draw();
    TLegend legend(0.48, 0.15, 0.89, 0.4);
    for (std::size_t s = 0; s < sides.size(); ++s) {
        legend.AddEntry(&efficiencyGraphs[s], sides[s], "lep");
    }
    if (reference > 0) legend.AddEntry(&referenceLine, "No-cut combined reference", "l");
    legend.Draw();
    plotNotes({"68.27% CP errors; 8 PE N_{pass}/D on following count pages",
               "D = candidates retained by that Q cut; reference labeled separately"});
    canvas.cd(2);
    gPad->SetLogx();
    gPad->DrawFrame(xMin, 0.0, xMax, 1.05, fractionGraph.GetTitle());
    if (fractionGraph.GetN() > 0) fractionGraph.Draw("LP SAME");
    plotNotes({"S1 N_{pass}(8 PE)/D: N/A for retained-fraction curve",
               "Actual retained/reference counts on following pages"});
    auto table = count8Table(annotationCounts);
    for (std::size_t i = 0; i < results.lineFitScan.size(); ++i) {
        table.push_back("Q <= " + std::to_string(static_cast<int>(S234_LINE_FIT_Q_SCAN_MM2[i])) +
            " mm2: retained/reference = " + std::to_string(results.lineFitScan[i].retained) +
            "/" + std::to_string(reference) + (reference <= 0 ? " (NA)" : ""));
    }
    saveWithCountTable(canvas, plotPath("S234_lineFitQuality.pdf"), table);
    std::cout << "\nS234 line-fit Q scan: " << plotPath("S234_lineFitQuality.txt") << '\n';
}

// Exploratory regions only: no candidate selection or denominator is changed.
static void writeS234TimingRegions()
{
    constexpr int threshold = 8;
    constexpr std::array<const char*, 8> names{
        "A", "B", "C", "D", "E", "F", "G", "H"};
    constexpr std::array<const char*, 8> definitions{
        "free<=6 && fixed<=7", "free<=6 && fixed>7.5",
        "free>7.5 && fixed<=7 (expected empty)", "free>7.5 && fixed>7.5",
        "residual<=100 && delta<=1", "residual<=100 && delta>2",
        "residual>100 && delta<=1", "residual>100 && delta>2"};
    constexpr std::array<const char*, 2> references{
        "all_valid_timing", "nominal_valid_timing"};
    struct Region {
        long long total = 0;
        std::array<long long, 3> pass{};
        double sumFree = 0, sumFixed = 0, sumDelta = 0, sumResidual = 0;
    };
    std::array<std::array<Region, 8>, 2> regions{};
    std::array<long long, 2> referenceCounts{};
    for (const auto& slot : slotDiagnostics) {
        for (const auto& record : slot.s234) {
            if (record.quality != CandidateQuality::valid ||
                !record.time.valid || !record.time.fixedSpeedValid ||
                !std::isfinite(record.time.rms) ||
                !std::isfinite(record.time.fixedSpeedBestRMS) ||
                !std::isfinite(record.time.deltaRMS) ||
                !std::isfinite(record.residualMM)) continue;
            const double free = record.time.rms, fixed = record.time.fixedSpeedBestRMS;
            const double delta = record.time.deltaRMS, residual = record.residualMM;
            const bool p0 = record.response.side0 >= threshold;
            const bool p1 = record.response.side1 >= threshold;
            const std::array<bool, 8> inside{
                free <= 6 && fixed <= 7, free <= 6 && fixed > 7.5,
                free > 7.5 && fixed <= 7, free > 7.5 && fixed > 7.5,
                residual <= 100 && delta <= 1, residual <= 100 && delta > 2,
                residual > 100 && delta <= 1, residual > 100 && delta > 2};
            for (std::size_t ref = 0; ref < references.size(); ++ref) {
                if (ref == 1 && residual > NOMINAL_S234_DISTANCE_MM) continue;
                ++referenceCounts[ref];
                for (std::size_t i = 0; i < inside.size(); ++i) {
                    if (!inside[i]) continue;
                    auto& region = regions[ref][i];
                    ++region.total;
                    region.pass[0] += p0 || p1;
                    region.pass[1] += p0;
                    region.pass[2] += p1;
                    region.sumFree += free;
                    region.sumFixed += fixed;
                    region.sumDelta += delta;
                    region.sumResidual += residual;
                }
            }
        }
    }

    const std::string stem = plotPath("S234_timingSidebands");
    std::ofstream csv(stem + ".csv"), text(stem + ".txt");
    TFile output((stem + ".root").c_str(), "RECREATE");
    if (!csv || !text || output.IsZombie())
        throw std::runtime_error("Cannot open S234 timing-region outputs");
    csv << std::setprecision(17)
        << "region_group,region,reference,reference_count,count,fraction,side,pe_threshold,"
           "passes,efficiency,cp68_low,cp68_high,mean_free_rms,mean_fixed_rms,"
           "mean_delta_rms,mean_residual_mm\n";
    text << "S234 exploratory timing regions; S1 at 8 PE, pointwise 68.27% CP intervals.\n"
         << "Reference requires valid unambiguous geometry and finite valid timing fits.\n"
         << "Regions have gaps and are not an exhaustive partition; C is a model consistency check.\n"
         << "Nominal reference additionally requires residual <= "
         << NOMINAL_S234_DISTANCE_MM << " mm. Counts are candidates, not independent events.\n";
    for (std::size_t i = 0; i < names.size(); ++i)
        text << names[i] << ": " << definitions[i] << '\n';
    const std::array<int, 3> colors{kBlack, kBlue, kRed};
    for (std::size_t ref = 0; ref < references.size(); ++ref) {
        text << "\nReference " << references[ref] << ": " << referenceCounts[ref] << '\n';
        for (std::size_t side = 0; side < RESPONSE_SIDE_NAMES.size(); ++side) {
            TGraphAsymmErrors graph;
            const std::string tag = std::string(references[ref]) + "_" + RESPONSE_SIDE_NAMES[side];
            graph.SetName(("regionEfficiency_" + tag).c_str());
            graph.SetMarkerStyle(20);
            graph.SetMarkerColor(colors[side]);
            graph.SetLineColor(colors[side]);
            std::vector<std::string> table;
            for (std::size_t i = 0; i < names.size(); ++i) {
                const auto& region = regions[ref][i];
                const auto point = inefficiencyPoint(region.total, region.pass[side]);
                const double fraction = ratioOrNaN(region.total, referenceCounts[ref]);
                const double low = 1.0 - point.upper, high = 1.0 - point.lower;
                const auto mean = [&](double sum) {
                    return region.total > 0 ? sum / region.total :
                        std::numeric_limits<double>::quiet_NaN();
                };
                addEfficiencyPoint(graph, i, region.pass[side], region.total);
                csv << (i < 4 ? "ABCD" : "EFGH") << ',' << names[i] << ','
                    << references[ref] << ',' << referenceCounts[ref] << ','
                    << region.total << ',' << fraction << ',' << RESPONSE_SIDE_NAMES[side]
                    << ",8," << region.pass[side] << ',' << point.efficiency << ','
                    << low << ',' << high << ','
                    << mean(region.sumFree) << ',' << mean(region.sumFixed) << ','
                    << mean(region.sumDelta) << ',' << mean(region.sumResidual) << '\n';
                text << names[i] << " / " << RESPONSE_SIDE_NAMES[side]
                     << ": N=" << region.total << ", fraction=" << format5(fraction)
                     << ", pass(8 PE)=" << region.pass[side]
                     << ", efficiency=" << format5(point.efficiency)
                     << " +" << format5(high - point.efficiency)
                     << " -" << format5(point.efficiency - low) << '\n';
                table.push_back(count8Label(std::string(names[i]) + ": " + definitions[i],
                                            region.pass[side], region.total));
            }
            output.cd();
            if (graph.Write() <= 0) throw std::runtime_error("Cannot write timing-region graph");
            TH1D frame(("regionFrame_" + tag).c_str(),
                       ("S234 " + tag + ";Timing region;S1 efficiency at 8 PE").c_str(),
                       names.size(), -0.5, names.size() - 0.5);
            frame.SetDirectory(nullptr);
            frame.SetStats(false);
            frame.SetMinimum(0);
            frame.SetMaximum(1.05);
            for (std::size_t i = 0; i < names.size(); ++i)
                frame.GetXaxis()->SetBinLabel(i + 1, names[i]);
            TCanvas canvas(("cRegions_" + tag).c_str(), "", 1200, 800);
            frame.Draw("AXIS");
            graph.Draw("P SAME");
            plotNotes({"Pointwise 68.27% CP; empty regions omitted; diagnostic only",
                       "8 PE pass/denominator and efficiencies on following page"});
            saveWithCountTable(canvas, stem + "_" + tag + ".pdf", table);
        }
    }
    csv.close();
    text.close();
    if (!csv || !text) throw std::runtime_error("Cannot write S234 timing-region summaries");
    output.Close();
    gROOT->cd();
    std::cout << "Timing regions written: " << stem << ".{csv,txt,root}\n";
}

// ==========================
// S234 FAILURE COMPOSITION VS TRACK QUALITY (post-loop, diagnostic only)
// ==========================
// Reference: valid unambiguous S234 components (exactly one S2/S3/S4 hit, finite
// positions, distinct S2/S4, finite residual) before any spatial or timing cut.
// Each selection only filters this reference; selection and S1 association of
// the analysis are unchanged. Failure categories at FAILURE_COMPOSITION_PE are
// exclusive: no_s1_coincidence, no_time_compatible_s1,
// insufficient_layers_above_threshold (index = S1Outcome value).
constexpr std::array<const char*, 2> COMPOSITION_LEVEL_NAMES{"candidate", "event"};
constexpr std::array<const char*, 3> COMPOSITION_CATEGORY_LABELS{
    "no reconstructed S1 coincidence", "no time-compatible S1",
    "insufficient layers above threshold"};

struct CompositionCounts {
    long long selected = 0, passes = 0;
    std::array<long long, 3> category{};
    long long failures() const { return selected - passes; }
};

struct CompositionSelection {
    std::string scan, name, label, definition, unit;
    double cut = std::numeric_limits<double>::quiet_NaN();
    bool configured = true;
    std::function<bool(const CandidateDiagnostic&)> keep;
};

struct CompositionPoint {
    CompositionSelection selection;
    // [level: candidate, event][side: combined_OR, side0, side1]
    std::array<std::array<CompositionCounts, 3>, 2> counts{};
};

struct CompositionScanInfo {
    std::string scan, title;
    bool available = false;
    std::string note;
};

struct FailureCompositionResult {
    std::vector<CompositionScanInfo> scans;
    std::vector<CompositionPoint> points;
    long long built = 0, ambiguous = 0, invalidCoordinates = 0;
    long long degenerateEndpoints = 0, invalidMetric = 0;
    std::array<long long, 2> reference{}; // candidates, distinct events
};

static std::string cutText(double value)
{
    std::ostringstream text;
    text << std::setprecision(12) << value;
    return text.str();
}

static bool weightedSpatialConfigured()
{
    return selectionOptions.s2LongAxis && selectionOptions.s3LongAxis &&
           selectionOptions.s4LongAxis;
}

static std::vector<CompositionSelection> failureCompositionSelections(
    std::vector<CompositionScanInfo>& scans)
{
    std::vector<CompositionSelection> selections;
    const auto none = [](const std::string& scan) {
        return CompositionSelection{scan, "none", "none",
            "no additional cuts (reference)", "", std::numeric_limits<double>::quiet_NaN(),
            true, [](const CandidateDiagnostic&) { return true; }};
    };
    const auto& options = selectionOptions;

    // Staged cutflow from the configured options; nothing is defaulted.
    const auto chi2Cut = options.spatialChi2NDoF;
    const auto distanceCut = options.distanceMM;
    const auto freeCut = options.freeRMS;
    const auto deltaCut = options.deltaRMS;
    const bool spatialConfigured = chi2Cut || distanceCut;
    const auto spatial = [chi2Cut, distanceCut](const CandidateDiagnostic& r) {
        if (chi2Cut && !(r.weightedStatus == SpatialFitStatus::valid &&
                         std::isfinite(r.weightedChi2NDoF) &&
                         r.weightedChi2NDoF <= *chi2Cut)) return false;
        if (distanceCut && !(r.residualMM <= *distanceCut)) return false;
        return true;
    };
    const auto freeOK = [freeCut](const CandidateDiagnostic& r) {
        return !freeCut || (r.time.valid && std::isfinite(r.time.rms) && r.time.rms <= *freeCut);
    };
    std::string spatialText;
    if (chi2Cut) spatialText = "weighted spatial chi2/ndof <= " + cutText(*chi2Cut);
    if (distanceCut) {
        if (!spatialText.empty()) spatialText += " AND ";
        spatialText += "legacy S3 residual <= " + cutText(*distanceCut) + " mm";
    }
    if (spatialText.empty()) spatialText = "no spatial cut configured";
    std::string freeText = freeCut
        ? "free-slope timing RMS <= " + cutText(*freeCut) : "";
    scans.push_back({"cutflow", "Staged combined cutflow (configured cuts)", true,
        "Stages: none -> configured spatial -> + configured free RMS -> + configured "
        "delta RMS; unconfigured stages are NA and not plotted"});
    selections.push_back(none("cutflow"));
    selections.push_back({"cutflow", "spatial", "spatial", spatialText, "",
        std::numeric_limits<double>::quiet_NaN(), spatialConfigured, spatial});
    selections.push_back({"cutflow", "spatial_plus_free_rms", "+free RMS",
        freeCut ? spatialText + " AND " + freeText : "free-slope RMS cut not configured", "",
        freeCut ? *freeCut : std::numeric_limits<double>::quiet_NaN(), bool(freeCut),
        [spatial, freeOK](const CandidateDiagnostic& r) { return spatial(r) && freeOK(r); }});
    std::string deltaText = spatialText;
    if (freeCut) deltaText += " AND " + freeText;
    if (deltaCut) deltaText += " AND fixed-speed best RMS - free RMS <= " + cutText(*deltaCut);
    selections.push_back({"cutflow", "spatial_plus_timing_delta", "+#DeltaRMS",
        deltaCut ? deltaText : "delta RMS cut not configured", "",
        deltaCut ? *deltaCut : std::numeric_limits<double>::quiet_NaN(), bool(deltaCut),
        [spatial, freeOK, deltaCut](const CandidateDiagnostic& r) {
            return spatial(r) && freeOK(r) && r.time.fixedSpeedValid &&
                   std::isfinite(r.time.deltaRMS) && r.time.deltaRMS <= *deltaCut;
        }});

    scans.push_back({"distance_free_rms", "Distance scan at configured free-slope RMS", bool(freeCut),
        freeCut ? freeText + "; scan distance, including the configured distance; no other cuts"
                : "UNAVAILABLE: --free-rms not configured"});
    if (freeCut) {
        selections.push_back({"distance_free_rms", "none", "no distance cut", freeText, "",
            std::numeric_limits<double>::quiet_NaN(), true, freeOK});
        std::vector<double> cuts(S234_DISTANCE_SCAN_MM.begin(), S234_DISTANCE_SCAN_MM.end());
        if (distanceCut) cuts.push_back(*distanceCut);
        std::sort(cuts.begin(), cuts.end(), std::greater<double>());
        cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
        for (double cut : cuts)
            selections.push_back({"distance_free_rms", "residual_le_" + cutText(cut) + "_mm",
                "d#leq" + cutText(cut), freeText + " AND legacy S3 residual <= " +
                cutText(cut) + " mm", "mm", cut, true,
                [freeOK, cut](const CandidateDiagnostic& r) {
                    return freeOK(r) && r.residualMM <= cut;
                }});
    }
    scans.push_back({"spatial_free_rms", "Free-slope RMS scan at configured spatial cuts",
        spatialConfigured, spatialConfigured
            ? spatialText + "; scan free RMS, including the configured RMS; no delta RMS cut"
            : "UNAVAILABLE: no spatial cut configured"});
    if (spatialConfigured) {
        selections.push_back({"spatial_free_rms", "none", "no RMS cut", spatialText, "",
            std::numeric_limits<double>::quiet_NaN(), true, spatial});
        std::vector<double> cuts(S234_TIME_RMS_SCAN.begin(), S234_TIME_RMS_SCAN.end());
        if (freeCut) cuts.push_back(*freeCut);
        std::sort(cuts.begin(), cuts.end(), std::greater<double>());
        cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
        for (double cut : cuts)
            selections.push_back({"spatial_free_rms", "rms_le_" + cutText(cut),
                "RMS#leq" + cutText(cut), spatialText + " AND free-slope timing RMS <= " +
                cutText(cut), "ns", cut, true,
                [spatial, cut](const CandidateDiagnostic& r) {
                    return spatial(r) && r.time.valid && std::isfinite(r.time.rms) &&
                           r.time.rms <= cut;
                }});
    }

    // Independent cumulative spatial scans: none, then loosest to tightest.
    const bool weighted = weightedSpatialConfigured();
    scans.push_back({"weighted_chi2ndof", "Weighted spatial #chi^{2}/ndof scan", weighted,
        weighted ? "Coordinate-uncertainty-weighted three-point line fit, ndof = 2; "
                   "invalid/non-converged fits fail every finite cut"
                 : "UNAVAILABLE: --s2-long-axis/--s3-long-axis/--s4-long-axis not all "
                   "configured; no substitute is used"});
    if (weighted) {
        selections.push_back(none("weighted_chi2ndof"));
        for (auto it = S234_WEIGHTED_CHI2NDOF_SCAN.rbegin();
             it != S234_WEIGHTED_CHI2NDOF_SCAN.rend(); ++it) {
            const double cut = *it;
            selections.push_back({"weighted_chi2ndof", "chi2ndof_le_" + cutText(cut),
                "#chi^{2}/ndof#leq" + cutText(cut),
                "weighted spatial chi2/ndof <= " + cutText(cut), "chi2/ndof", cut, true,
                [cut](const CandidateDiagnostic& r) {
                    return r.weightedStatus == SpatialFitStatus::valid &&
                           std::isfinite(r.weightedChi2NDoF) && r.weightedChi2NDoF <= cut;
                }});
        }
    }
    scans.push_back({"legacy_residual_mm", "LEGACY S3 residual scan (unweighted, not #chi^{2})",
        true, "Legacy S3 perpendicular distance from the infinite S2/S4 line, mm; "
              "not a weighted chi2 substitute"});
    selections.push_back(none("legacy_residual_mm"));
    for (auto it = S234_DISTANCE_SCAN_MM.rbegin(); it != S234_DISTANCE_SCAN_MM.rend(); ++it) {
        const double cut = *it;
        selections.push_back({"legacy_residual_mm", "residual_le_" + cutText(cut) + "_mm",
            "d#leq" + cutText(cut), "legacy S3 residual <= " + cutText(cut) + " mm", "mm", cut,
            true, [cut](const CandidateDiagnostic& r) { return r.residualMM <= cut; }});
    }
    scans.push_back({"legacy_unweighted_q_mm2", "LEGACY unweighted line-fit Q scan (not #chi^{2})",
        true, "Unweighted orthogonal three-point line-fit sum of squares Q, mm^2; "
              "invalid Q fails every finite cut; not a weighted chi2 substitute"});
    selections.push_back(none("legacy_unweighted_q_mm2"));
    for (auto it = S234_LINE_FIT_Q_SCAN_MM2.rbegin(); it != S234_LINE_FIT_Q_SCAN_MM2.rend(); ++it) {
        const double cut = *it;
        selections.push_back({"legacy_unweighted_q_mm2", "q_le_" + cutText(cut) + "_mm2",
            "Q#leq" + cutText(cut), "legacy unweighted Q <= " + cutText(cut) + " mm2", "mm2", cut,
            true, [cut](const CandidateDiagnostic& r) {
                return std::isfinite(r.lineFitQMM2) && r.lineFitQMM2 >= 0.0 &&
                       r.lineFitQMM2 <= cut;
            }});
    }
    scans.push_back({"S23", "S23 spatial quality", false,
        "NOT APPLICABLE: two-point S2/S3 tracks have no three-point spatial quality; "
        "S23 is outside the scope of this diagnostic"});
    return selections;
}

static void validateComposition(const CompositionPoint& point,
                                const std::array<long long, 2>& reference)
{
    for (std::size_t level = 0; level < 2; ++level) {
        const auto& sides = point.counts[level];
        for (std::size_t side = 0; side < sides.size(); ++side) {
            const auto& c = sides[side];
            long long sum = 0;
            for (const auto value : c.category) {
                if (value < 0) throw std::runtime_error("Negative failure-category count");
                sum += value;
            }
            if (c.passes < 0 || c.passes > c.selected || sum != c.failures() ||
                c.selected > reference[level] || c.selected != sides[0].selected ||
                c.passes > sides[0].passes)
                throw std::runtime_error("Inconsistent S234 failure composition at " +
                                         point.selection.scan + "/" + point.selection.name);
        }
    }
}

static FailureCompositionResult computeS234FailureComposition(
    const std::vector<const CandidateDiagnostic*>& records)
{
    FailureCompositionResult result;
    std::vector<const CandidateDiagnostic*> reference;
    for (const auto* record : records) {
        ++result.built;
        switch (record->quality) {
        case CandidateQuality::ambiguous: ++result.ambiguous; continue;
        case CandidateQuality::invalidCoordinates: ++result.invalidCoordinates; continue;
        case CandidateQuality::degenerateEndpoints: ++result.degenerateEndpoints; continue;
        case CandidateQuality::invalidMetric: ++result.invalidMetric; continue;
        case CandidateQuality::valid: break;
        }
        reference.push_back(record);
    }
    std::map<std::tuple<int, int, int>, std::vector<std::size_t>> events;
    for (std::size_t i = 0; i < reference.size(); ++i)
        events[{reference[i]->run, reference[i]->subrun, reference[i]->event}].push_back(i);
    result.reference = {static_cast<long long>(reference.size()),
                        static_cast<long long>(events.size())};

    const auto selections = failureCompositionSelections(result.scans);
    // Each scan/cutflow point must be a subset of the previous configured point.
    std::map<std::string, std::size_t> lastConfigured;
    for (std::size_t i = 0; i < selections.size(); ++i) {
        if (!selections[i].configured) continue;
        const auto found = lastConfigured.find(selections[i].scan);
        if (found != lastConfigured.end()) {
            const auto& previous = selections[found->second];
            for (const auto* record : reference) {
                if (selections[i].keep(*record) && !previous.keep(*record))
                    throw std::runtime_error("Non-nested failure-composition selection: " +
                                             selections[i].scan + "/" + selections[i].name);
            }
        }
        lastConfigured[selections[i].scan] = i;
    }

    for (const auto& selection : selections) {
        CompositionPoint point{selection, {}};
        if (selection.configured) {
            std::vector<char> keep(reference.size());
            for (std::size_t i = 0; i < reference.size(); ++i)
                keep[i] = selection.keep(*reference[i]);
            for (std::size_t i = 0; i < reference.size(); ++i) {
                if (!keep[i]) continue;
                for (int side = 0; side < 3; ++side) {
                    auto& counts = point.counts[0][side];
                    ++counts.selected;
                    const auto outcome = classifyS1Side(
                        reference[i]->response, side, FAILURE_COMPOSITION_PE);
                    if (outcome == S1Outcome::pass) ++counts.passes;
                    else ++counts.category[static_cast<std::size_t>(outcome)];
                }
            }
            // Event: fails a side if >=1 selected candidate and none passes it.
            for (const auto& entry : events) {
                bool any = false, s1Exists = false, timeCompatible = false;
                std::array<bool, 3> passes{};
                for (const auto index : entry.second) {
                    if (!keep[index]) continue;
                    const auto& response = reference[index]->response;
                    any = true;
                    s1Exists = s1Exists || response.s1Coincidences > 0;
                    timeCompatible = timeCompatible || response.timeCompatibleS1 > 0;
                    for (int side = 0; side < 3; ++side) {
                        passes[side] = passes[side] || classifyS1Side(
                            response, side, FAILURE_COMPOSITION_PE) == S1Outcome::pass;
                    }
                }
                if (!any) continue;
                for (int side = 0; side < 3; ++side) {
                    auto& counts = point.counts[1][side];
                    ++counts.selected;
                    if (passes[side]) ++counts.passes;
                    else ++counts.category[!s1Exists ? 0 : !timeCompatible ? 1 : 2];
                }
            }
            validateComposition(point, result.reference);
        }
        result.points.push_back(std::move(point));
    }
    return result;
}

struct FractionCP {
    double value = std::numeric_limits<double>::quiet_NaN();
    double low = std::numeric_limits<double>::quiet_NaN();
    double high = std::numeric_limits<double>::quiet_NaN();
};

// Same interval as TEfficiency::kFCP at INEFFICIENCY_CL; NaN for empty denominators.
static FractionCP fractionCP(long long numerator, long long denominator)
{
    FractionCP point;
    if (denominator <= 0) return point;
    point.value = static_cast<double>(numerator) / static_cast<double>(denominator);
    point.low = TEfficiency::ClopperPearson(denominator, numerator, INEFFICIENCY_CL, false);
    point.high = TEfficiency::ClopperPearson(denominator, numerator, INEFFICIENCY_CL, true);
    return point;
}

static std::string csvNumber(double value)
{
    if (std::isnan(value)) return "NA";
    std::ostringstream text;
    text << std::setprecision(17) << value;
    return text.str();
}

static std::string fiveOrNA(double value)
{
    return std::isnan(value) ? "NA" : format5(value);
}

static void printTextPages(const std::string& file, const std::string& header,
                           const std::vector<std::string>& lines)
{
    constexpr std::size_t perPage = 30;
    for (std::size_t begin = 0; begin < std::max<std::size_t>(lines.size(), 1); begin += perPage) {
        TCanvas page("cFailureCompositionText", "", 1400, 1000);
        TLatex text;
        text.SetNDC();
        text.SetTextFont(42);
        text.SetTextSize(0.021);
        text.DrawLatex(0.03, 0.965, header.c_str());
        for (std::size_t i = begin; i < std::min(begin + perPage, lines.size()); ++i)
            text.DrawLatex(0.03, 0.925 - 0.03 * (i - begin), lines[i].c_str());
        page.Print(file.c_str());
    }
}

static void writeFailureCompositionOutputs(const FailureCompositionResult& result)
{
    const std::string stem = plotPath("S234_failureComposition");
    const std::string pe = std::to_string(FAILURE_COMPOSITION_PE);
    std::ofstream csv(stem + ".csv"), text(stem + ".txt"), scansCSV(stem + "_availability.csv");
    if (!csv || !text || !scansCSV)
        throw std::runtime_error("Cannot open S234 failure-composition outputs");

    std::vector<std::string> notes{
        "Reference (no additional cuts): valid unambiguous S234 components = exactly one S2/S3/S4,",
        "  finite positions, distinct S2/S4, finite S3 residual; BEFORE the nominal 100 mm cut and timing cuts.",
        "Excluded from reference: built=" + std::to_string(result.built) +
            ", ambiguous=" + std::to_string(result.ambiguous) +
            ", invalid coordinates=" + std::to_string(result.invalidCoordinates) +
            ", degenerate S2=S4=" + std::to_string(result.degenerateEndpoints) +
            ", invalid residual=" + std::to_string(result.invalidMetric),
        "Reference: " + std::to_string(result.reference[0]) + " candidates in " +
            std::to_string(result.reference[1]) + " distinct (run,subrun,event).",
        "S1 response at " + pe + " PE, >=" + std::to_string(MIN_LAYERS) +
            " of 4 layers in one time-compatible S1 (both window ends within " +
            cutText(MAX_TIME_DIFF_S1) + "); combined = side0 OR side1.",
        "Failure categories (exclusive): no S1 coincidence in event; S1 exists but none time-compatible;",
        "  time-compatible S1 but insufficient layers above threshold (for that side's own response).",
        "Composition = N_category / N_failed at THAT selection (sums to 1); inefficiency = N_failed/N_selected;",
        "  category rate = N_category / N_selected (sums to inefficiency, not a rate per unit time);",
        "  retention = N_selected / N_reference. Empty denominators are NA and not plotted.",
        "Candidate level: each selected component counts once. Event level: an event is selected if >=1",
        "  candidate is selected; it FAILS a side only if none of its selected candidates passes that side.",
        "  Event category: no S1 if none exists; else no time-compatible S1 if no selected candidate has one;",
        "  else insufficient layers. Candidate and event counts are stored separately (never mixed).",
        "Intervals: pointwise central 68.27% Clopper-Pearson (TEfficiency kFCP); categories are correlated.",
        "Command line: " + selectionOptions.commandLine};
    std::vector<std::string> scanNotes;
    scansCSV << "scan,title,available,note\n";
    for (const auto& scan : result.scans) {
        scansCSV << scan.scan << ',' << quotedCSVField(scan.title) << ',' << scan.available
                 << ',' << quotedCSVField(scan.note) << '\n';
        scanNotes.push_back(scan.title + ": " + scan.note);
    }
    for (const auto& point : result.points) {
        if (point.selection.scan == "cutflow")
            scanNotes.push_back("Cutflow stage " + point.selection.name + ": " +
                point.selection.definition + (point.selection.configured ? "" : " (NA)"));
    }
    text << "S234 failure composition versus track-quality selection (diagnostic only)\n";
    for (const auto& line : notes) text << line << '\n';
    for (const auto& line : scanNotes) text << line << '\n';

    csv << "scan,point_index,selection,definition,cut_value,cut_unit,configured,level,side,"
           "pe_threshold,reference_count,selected,passes,failures,n_no_s1_coincidence,"
           "n_no_time_compatible_s1,n_insufficient_layers_above_threshold,"
           "frac_no_s1_coincidence,frac_no_s1_coincidence_cp68_low,frac_no_s1_coincidence_cp68_high,"
           "frac_no_time_compatible_s1,frac_no_time_compatible_s1_cp68_low,"
           "frac_no_time_compatible_s1_cp68_high,frac_insufficient_layers,"
           "frac_insufficient_layers_cp68_low,frac_insufficient_layers_cp68_high,"
           "inefficiency,inefficiency_cp68_low,inefficiency_cp68_high,"
           "retention,retention_cp68_low,retention_cp68_high,"
           "rate_no_s1_coincidence,rate_no_s1_coincidence_cp68_low,rate_no_s1_coincidence_cp68_high,"
           "rate_no_time_compatible_s1,rate_no_time_compatible_s1_cp68_low,"
           "rate_no_time_compatible_s1_cp68_high,rate_insufficient_layers,"
           "rate_insufficient_layers_cp68_low,rate_insufficient_layers_cp68_high\n";

    TFile output((stem + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot open S234 failure-composition ROOT");
    output.cd();
    TTree tree("failureComposition",
               "S234 failure composition; integer counts, -1 when not configured");
    tree.SetDirectory(nullptr);
    std::string scanName, selectionName, definition, unit, level, side;
    Int_t pointIndex = 0, peThreshold = FAILURE_COMPOSITION_PE;
    Bool_t configured = false;
    Double_t cutValue = 0;
    Long64_t referenceCount = 0, selected = 0, passes = 0, failed = 0;
    Long64_t category[3]{};
    Double_t fraction[3]{}, fractionLow[3]{}, fractionHigh[3]{};
    Double_t rate[3]{}, rateLow[3]{}, rateHigh[3]{};
    Double_t inefficiency = 0, inefficiencyLow = 0, inefficiencyHigh = 0;
    Double_t retention = 0, retentionLow = 0, retentionHigh = 0;
    tree.Branch("scan", &scanName);
    tree.Branch("pointIndex", &pointIndex, "pointIndex/I");
    tree.Branch("selection", &selectionName);
    tree.Branch("definition", &definition);
    tree.Branch("cutValue", &cutValue, "cutValue/D");
    tree.Branch("cutUnit", &unit);
    tree.Branch("configured", &configured, "configured/O");
    tree.Branch("level", &level);
    tree.Branch("side", &side);
    tree.Branch("peThreshold", &peThreshold, "peThreshold/I");
    tree.Branch("referenceCount", &referenceCount, "referenceCount/L");
    tree.Branch("selected", &selected, "selected/L");
    tree.Branch("passes", &passes, "passes/L");
    tree.Branch("failures", &failed, "failures/L");
    tree.Branch("category", category, "category[3]/L");
    tree.Branch("fraction", fraction, "fraction[3]/D");
    tree.Branch("fractionLow", fractionLow, "fractionLow[3]/D");
    tree.Branch("fractionHigh", fractionHigh, "fractionHigh[3]/D");
    tree.Branch("rate", rate, "rate[3]/D");
    tree.Branch("rateLow", rateLow, "rateLow[3]/D");
    tree.Branch("rateHigh", rateHigh, "rateHigh[3]/D");
    tree.Branch("inefficiency", &inefficiency, "inefficiency/D");
    tree.Branch("inefficiencyLow", &inefficiencyLow, "inefficiencyLow/D");
    tree.Branch("inefficiencyHigh", &inefficiencyHigh, "inefficiencyHigh/D");
    tree.Branch("retention", &retention, "retention/D");
    tree.Branch("retentionLow", &retentionLow, "retentionLow/D");
    tree.Branch("retentionHigh", &retentionHigh, "retentionHigh/D");

    std::map<std::string, int> positions;
    for (std::size_t l = 0; l < 2; ++l) {
        for (std::size_t s = 0; s < RESPONSE_SIDE_NAMES.size(); ++s) {
            positions.clear();
            text << "\n=== " << COMPOSITION_LEVEL_NAMES[l] << " level, "
                 << RESPONSE_SIDE_LABELS[s] << " ===\n";
            for (const auto& point : result.points) {
                const auto& sel = point.selection;
                const auto& c = point.counts[l][s];
                pointIndex = positions[sel.scan]++;
                scanName = sel.scan;
                selectionName = sel.name;
                definition = sel.definition;
                unit = sel.unit;
                cutValue = sel.cut;
                configured = sel.configured;
                level = COMPOSITION_LEVEL_NAMES[l];
                side = RESPONSE_SIDE_NAMES[s];
                referenceCount = result.reference[l];
                selected = configured ? c.selected : -1;
                passes = configured ? c.passes : -1;
                failed = configured ? c.failures() : -1;
                std::array<FractionCP, 3> fractions{};
                for (std::size_t k = 0; k < 3; ++k) {
                    category[k] = configured ? c.category[k] : -1;
                    if (configured) fractions[k] = fractionCP(c.category[k], c.failures());
                    fraction[k] = fractions[k].value;
                    fractionLow[k] = fractions[k].low;
                    fractionHigh[k] = fractions[k].high;
                    const auto absolute = configured ? fractionCP(c.category[k], c.selected)
                                                     : FractionCP{};
                    rate[k] = absolute.value;
                    rateLow[k] = absolute.low;
                    rateHigh[k] = absolute.high;
                }
                FractionCP ineff, keep;
                if (configured) {
                    ineff = fractionCP(c.failures(), c.selected);
                    keep = fractionCP(c.selected, result.reference[l]);
                }
                inefficiency = ineff.value;
                inefficiencyLow = ineff.low;
                inefficiencyHigh = ineff.high;
                retention = keep.value;
                retentionLow = keep.low;
                retentionHigh = keep.high;
                const auto count = [&](long long value) {
                    return configured ? std::to_string(value) : std::string("NA");
                };
                csv << scanName << ',' << pointIndex << ',' << selectionName << ','
                    << quotedCSVField(definition) << ',' << csvNumber(cutValue) << ','
                    << unit << ',' << configured << ',' << level << ',' << side << ','
                    << peThreshold << ',' << referenceCount << ',' << count(c.selected) << ','
                    << count(c.passes) << ',' << count(c.failures());
                for (std::size_t k = 0; k < 3; ++k) csv << ',' << count(c.category[k]);
                for (std::size_t k = 0; k < 3; ++k)
                    csv << ',' << csvNumber(fraction[k]) << ',' << csvNumber(fractionLow[k])
                        << ',' << csvNumber(fractionHigh[k]);
                csv << ',' << csvNumber(inefficiency) << ',' << csvNumber(inefficiencyLow)
                    << ',' << csvNumber(inefficiencyHigh) << ',' << csvNumber(retention)
                    << ',' << csvNumber(retentionLow) << ',' << csvNumber(retentionHigh);
                for (std::size_t k = 0; k < 3; ++k)
                    csv << ',' << csvNumber(rate[k]) << ',' << csvNumber(rateLow[k])
                        << ',' << csvNumber(rateHigh[k]);
                csv << '\n';
                if (tree.Fill() < 0) throw std::runtime_error("Cannot fill failure-composition tree");
                text << sel.scan << " / " << sel.definition << ": ";
                if (!configured) {
                    text << "NA (not configured)\n";
                    continue;
                }
                text << "selected=" << c.selected << "/" << result.reference[l]
                     << " (retention " << fiveOrNA(retention) << "), passes=" << c.passes
                     << ", failed=" << c.failures() << " (inefficiency "
                     << fiveOrNA(inefficiency) << "); of failed: no_s1=" << c.category[0]
                     << " (" << fiveOrNA(fraction[0]) << "), no_time_compatible_s1="
                     << c.category[1] << " (" << fiveOrNA(fraction[1])
                     << "), insufficient_layers=" << c.category[2] << " ("
                     << fiveOrNA(fraction[2]) << ")\n";
                text << "  Category rates / selected: " << fiveOrNA(rate[0]) << ", "
                     << fiveOrNA(rate[1]) << ", " << fiveOrNA(rate[2]) << '\n';
            }
        }
    }
    csv.close();
    text.close();
    scansCSV.close();
    if (!csv || !text || !scansCSV)
        throw std::runtime_error("Cannot write S234 failure-composition summaries");
    if (tree.Write() <= 0) throw std::runtime_error("Cannot write failure-composition tree");

    TTree availability("scanAvailability", "Scan availability; unavailable scans are not substituted");
    availability.SetDirectory(nullptr);
    std::string title, note;
    Bool_t available = false;
    availability.Branch("scan", &scanName);
    availability.Branch("title", &title);
    availability.Branch("available", &available, "available/O");
    availability.Branch("note", &note);
    for (const auto& scan : result.scans) {
        scanName = scan.scan;
        title = scan.title;
        available = scan.available;
        note = scan.note;
        if (availability.Fill() < 0) throw std::runtime_error("Cannot fill availability tree");
    }
    if (availability.Write() <= 0) throw std::runtime_error("Cannot write availability tree");
    TTree reference("reference", "Reference counts and exclusions (integers)");
    reference.SetDirectory(nullptr);
    Long64_t built = result.built, ambiguous = result.ambiguous;
    Long64_t invalidCoordinates = result.invalidCoordinates;
    Long64_t degenerate = result.degenerateEndpoints, invalidMetric = result.invalidMetric;
    Long64_t referenceCandidates = result.reference[0], referenceEvents = result.reference[1];
    reference.Branch("built", &built, "built/L");
    reference.Branch("ambiguous", &ambiguous, "ambiguous/L");
    reference.Branch("invalidCoordinates", &invalidCoordinates, "invalidCoordinates/L");
    reference.Branch("degenerateEndpoints", &degenerate, "degenerateEndpoints/L");
    reference.Branch("invalidMetric", &invalidMetric, "invalidMetric/L");
    reference.Branch("referenceCandidates", &referenceCandidates, "referenceCandidates/L");
    reference.Branch("referenceEvents", &referenceEvents, "referenceEvents/L");
    if (reference.Fill() < 0 || reference.Write() <= 0)
        throw std::runtime_error("Cannot write failure-composition reference tree");

    // Graph x = position of the plotted (configured) point within its scan.
    const std::array<int, 3> categoryColors{kRed + 1, kBlue + 1, kGray + 2};
    const std::array<int, 3> categoryMarkers{20, 21, 24};
    const std::array<const char*, 3> categoryKeys{"noS1", "noTimeCompatibleS1", "insufficientLayers"};
    for (std::size_t l = 0; l < 2; ++l) {
        for (std::size_t s = 0; s < RESPONSE_SIDE_NAMES.size(); ++s) {
            const std::string levelName = COMPOSITION_LEVEL_NAMES[l];
            const std::string tag = levelName + "_" + RESPONSE_SIDE_NAMES[s];
            const std::string pdf = stem + "_" + tag + ".pdf";
            TCanvas notesCanvas("cFailureCompositionNotes", "", 1400, 1000);
            notesCanvas.Print((pdf + "[").c_str());
            std::vector<std::string> intro = notes;
            intro.insert(intro.end(), scanNotes.begin(), scanNotes.end());
            printTextPages(pdf, "S234 failure composition: " + levelName + " level, " +
                           RESPONSE_SIDE_LABELS[s] + " (notes)", intro);
            for (const auto& scan : result.scans) {
                std::vector<const CompositionPoint*> plotted;
                for (const auto& point : result.points)
                    if (point.selection.scan == scan.scan && point.selection.configured)
                        plotted.push_back(&point);
                if (!scan.available || plotted.empty()) continue;
                const int n = static_cast<int>(plotted.size());
                std::array<TGraphAsymmErrors, 3> fractionGraphs;
                std::array<TGraphAsymmErrors, 3> rateGraphs;
                TGraphAsymmErrors inefficiencyGraph, retentionGraph;
                std::vector<std::string> table;
                for (int i = 0; i < n; ++i) {
                    const auto& c = plotted[i]->counts[l][s];
                    const auto add = [i](TGraphAsymmErrors& graph, const FractionCP& p) {
                        if (std::isnan(p.value)) return;
                        const int k = graph.GetN();
                        graph.SetPoint(k, i, p.value);
                        graph.SetPointError(k, 0, 0, p.value - p.low, p.high - p.value);
                    };
                    std::array<FractionCP, 3> f{};
                    for (std::size_t k = 0; k < 3; ++k) {
                        f[k] = fractionCP(c.category[k], c.failures());
                        add(fractionGraphs[k], f[k]);
                        add(rateGraphs[k], fractionCP(c.category[k], c.selected));
                    }
                    const auto ineff = fractionCP(c.failures(), c.selected);
                    const auto keep = fractionCP(c.selected, result.reference[l]);
                    add(inefficiencyGraph, ineff);
                    add(retentionGraph, keep);
                    table.push_back("[" + std::to_string(i) + "] " + plotted[i]->selection.definition +
                        ": N_{sel}=" + std::to_string(c.selected) + "/" +
                        std::to_string(result.reference[l]) + " (retention " + fiveOrNA(keep.value) +
                        "), N_{pass}(" + pe + " PE)=" + std::to_string(c.passes) + ", N_{fail}=" +
                        std::to_string(c.failures()) + " (ineff " + fiveOrNA(ineff.value) + ")");
                    table.push_back("      of failed: no S1 " + std::to_string(c.category[0]) + "/" +
                        std::to_string(c.failures()) + " = " + fiveOrNA(f[0].value) +
                        ", no time-compatible S1 " + std::to_string(c.category[1]) + "/" +
                        std::to_string(c.failures()) + " = " + fiveOrNA(f[1].value) +
                        ", insufficient layers " + std::to_string(c.category[2]) + "/" +
                        std::to_string(c.failures()) + " = " + fiveOrNA(f[2].value));
                }
                output.cd();
                for (std::size_t k = 0; k < 3; ++k) {
                    fractionGraphs[k].SetName(("frac_" + std::string(categoryKeys[k]) + "_" +
                                               scan.scan + "_" + tag).c_str());
                    fractionGraphs[k].SetTitle((std::string(COMPOSITION_CATEGORY_LABELS[k]) +
                        " / failed " + levelName + "s;selection index;fraction of failures").c_str());
                    fractionGraphs[k].SetMarkerStyle(categoryMarkers[k]);
                    fractionGraphs[k].SetMarkerColor(categoryColors[k]);
                    fractionGraphs[k].SetLineColor(categoryColors[k]);
                    fractionGraphs[k].SetMarkerSize(k < 2 ? 1.5 : 1.0);
                    fractionGraphs[k].SetLineWidth(k < 2 ? 2 : 1);
                    if (k == 2) fractionGraphs[k].SetLineStyle(2);
                    if (fractionGraphs[k].Write() < 0)
                        throw std::runtime_error("Cannot write failure-composition graph");
                    rateGraphs[k].SetName(("rate_" + std::string(categoryKeys[k]) + "_" +
                                           scan.scan + "_" + tag).c_str());
                    rateGraphs[k].SetTitle((std::string(COMPOSITION_CATEGORY_LABELS[k]) +
                        " / selected " + levelName + "s;selection index;category rate").c_str());
                    rateGraphs[k].SetMarkerStyle(categoryMarkers[k]);
                    rateGraphs[k].SetMarkerColor(categoryColors[k]);
                    rateGraphs[k].SetLineColor(categoryColors[k]);
                    if (rateGraphs[k].Write() < 0)
                        throw std::runtime_error("Cannot write failure-category rate graph");
                }
                inefficiencyGraph.SetName(("inefficiency_" + scan.scan + "_" + tag).c_str());
                inefficiencyGraph.SetTitle("N_{failed}/N_{selected};selection index;inefficiency");
                retentionGraph.SetName(("retention_" + scan.scan + "_" + tag).c_str());
                retentionGraph.SetTitle("N_{selected}/N_{reference};selection index;retention");
                inefficiencyGraph.SetMarkerStyle(22);
                retentionGraph.SetMarkerStyle(23);
                retentionGraph.SetMarkerColor(kGreen + 2);
                retentionGraph.SetLineColor(kGreen + 2);
                if (inefficiencyGraph.Write() < 0 || retentionGraph.Write() < 0)
                    throw std::runtime_error("Cannot write failure-composition graph");
                gROOT->cd();

                TCanvas canvas(("cFailureComposition_" + scan.scan + "_" + tag).c_str(), "", 1300, 1800);
                canvas.Divide(1, 3);
                const auto frame = [&](const std::string& name, const std::string& yTitle) {
                    auto histogram = std::make_unique<TH1D>(name.c_str(), (";;" + yTitle).c_str(),
                                                            n, -0.5, n - 0.5);
                    histogram->SetDirectory(nullptr);
                    histogram->SetStats(false);
                    histogram->SetMinimum(0.0);
                    histogram->SetMaximum(1.15);
                    for (int i = 0; i < n; ++i)
                        histogram->GetXaxis()->SetBinLabel(i + 1, plotted[i]->selection.label.c_str());
                    histogram->GetXaxis()->SetLabelSize(0.045);
                    return histogram;
                };
                canvas.cd(1);
                auto top = frame("hCompositionFrameTop", "N_{category} / N_{failed}");
                top->Draw("AXIS");
                TLegend legend(0.6, 0.45, 0.89, 0.72);
                for (std::size_t k = 0; k < 3; ++k) {
                    if (fractionGraphs[k].GetN() > 0) fractionGraphs[k].Draw("PL SAME");
                    legend.AddEntry(&fractionGraphs[k], COMPOSITION_CATEGORY_LABELS[k], "lp");
                }
                legend.Draw();
                plotNotes({"S234 " + scan.title + ": failed " + levelName + "s, " +
                               RESPONSE_SIDE_LABELS[s] + ", S1 at " + pe + " PE",
                           "Fraction of FAILED " + levelName + "s at each selection "
                               "(denominator N_{failed} at that selection; 3 categories sum to 1)",
                           "Points with N_{failed}=0 omitted (NA); pointwise 68.27% CP; counts on later pages"});
                canvas.cd(2);
                auto middle = frame("hCompositionFrameRates", "N_{category} / N_{selected}");
                middle->Draw("AXIS");
                TLegend ratesLegend(0.6, 0.45, 0.89, 0.72);
                for (std::size_t k = 0; k < 3; ++k) {
                    if (rateGraphs[k].GetN() > 0) rateGraphs[k].Draw("PL SAME");
                    ratesLegend.AddEntry(&rateGraphs[k], COMPOSITION_CATEGORY_LABELS[k], "lp");
                }
                ratesLegend.Draw();
                plotNotes({"Absolute category rates among SELECTED " + levelName + "s, " +
                               RESPONSE_SIDE_LABELS[s],
                           scan.title + ": " + scan.note,
                           "Rates sum to inefficiency; N_{selected}=0 omitted (NA); pointwise 68.27% CP"});
                canvas.cd(3);
                auto bottom = frame("hCompositionFrameBottom", "fraction");
                bottom->Draw("AXIS");
                if (inefficiencyGraph.GetN() > 0) inefficiencyGraph.Draw("PL SAME");
                if (retentionGraph.GetN() > 0) retentionGraph.Draw("PL SAME");
                TLegend lower(0.6, 0.45, 0.89, 0.65);
                lower.AddEntry(&inefficiencyGraph, "inefficiency N_{failed}/N_{selected}", "lp");
                lower.AddEntry(&retentionGraph, "retention N_{selected}/N_{reference}", "lp");
                lower.Draw();
                plotNotes({"Inefficiency (N_{failed}/N_{selected}) is NOT the composition denominator",
                           "Retention: N_{reference} = " + std::to_string(result.reference[l]) + " " +
                               levelName + "s (valid unambiguous S234, no additional cuts)",
                           "Scan points are nested (each a subset of the previous point)"});
                canvas.Print(pdf.c_str());
                printTextPages(pdf, "Integer " + levelName + " counts: " + scan.title + ", " +
                               RESPONSE_SIDE_LABELS[s], table);
            }
            notesCanvas.Print((pdf + "]").c_str());
        }
    }
    output.Close();
    gROOT->cd();
    std::cout << "S234 failure composition written: " << stem << ".{csv,txt,root} and "
              << stem << "_{candidate,event}_{combined_OR,side0,side1}.pdf\n";
}

static void writeS234FailureComposition()
{
    std::vector<const CandidateDiagnostic*> records;
    for (const auto& slot : slotDiagnostics)
        for (const auto& record : slot.s234) records.push_back(&record);
    writeFailureCompositionOutputs(computeS234FailureComposition(records));
}

// Time-consistency diagnostic for the S234 reference; all output is post-loop.
// Independent of, and never applied to, the nominal residual selection.
static void writeS234TimingComparison()
{
    gROOT->SetBatch(kTRUE);
    const std::array<const char*, 3> names{"tight_le_20_mm", "nominal_le_100_mm",
                                         "loose_tail_gt_100_mm"};
    const std::array<const char*, 3> sides{"combined_OR", "side0", "side1"};
    struct Partition {
        long long retained = 0, valid = 0, nearZero = 0;
        std::array<long long, 3> pass{};
        double freeSum = 0.0, fixedSum = 0.0;
        std::unique_ptr<TH2D> comparison;
    };
    std::array<Partition, 3> groups;
    TFile output(plotPath("S234_timingComparison.root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot open timing comparison ROOT output");
    // Keep histogram ownership independent of the output file.
    gROOT->cd();
    for (std::size_t p = 0; p < groups.size(); ++p) {
        groups[p].comparison = std::make_unique<TH2D>(
            ("hS234FreeVsFixed_" + std::string(names[p])).c_str(),
            (std::string(names[p]) + ";Free-slope RMS (time units);"
             "Best fixed-speed RMS (time units)").c_str(),
            75, 0.0, 15.0, 75, 0.0, 15.0);
        groups[p].comparison->SetDirectory(nullptr);
    }
    TH2D fixedResidual("hS234FixedRMSVsResidual",
        "Fixed-speed timing;S3 residual (mm);Best fixed-speed RMS (time units)",
        100, 0, 500, 75, 0, 15);
    TH2D fixedQ("hS234FixedRMSVsLog10Q",
        "Fixed-speed timing;log_{10}(Q / mm^{2});Best fixed-speed RMS (time units)",
        70, -1, 6, 75, 0, 15);
    TH2D deltaResidual("hS234DeltaRMSVsResidual",
        "Timing comparison;S3 residual (mm);Fixed - free RMS (time units)",
        100, 0, 500, 80, -1, 15);
    TH2D deltaQ("hS234DeltaRMSVsLog10Q",
        "Timing comparison;log_{10}(Q / mm^{2});Fixed - free RMS (time units)",
        70, -1, 6, 80, -1, 15);
    const std::array<TH2D*, 4> crossPlots{&fixedResidual, &fixedQ, &deltaResidual, &deltaQ};
    for (auto* hist : crossPlots) hist->SetDirectory(nullptr);
    TTree candidates("timingCandidates", "All valid unambiguous S234 geometry, no spatial/S1 cut");
    // Stream baskets to disk rather than retaining the full reference tree in memory.
    candidates.SetDirectory(&output);
    Int_t run, subrun, event, candidateIndex, direction;
    Bool_t freeValid, fixedValid, s1Pass[3];
    Double_t residual, q, freeRMS, fixedRMS, delta, t0[2], squares[2], hypothesisRMS[2];
    candidates.Branch("run", &run, "run/I");
    candidates.Branch("subrun", &subrun, "subrun/I");
    candidates.Branch("event", &event, "event/I");
    candidates.Branch("candidateIndex", &candidateIndex, "candidateIndex/I");
    candidates.Branch("residualMM", &residual, "residualMM/D");
    candidates.Branch("lineFitQMM2", &q, "lineFitQMM2/D");
    candidates.Branch("freeSlopeValid", &freeValid, "freeSlopeValid/O");
    candidates.Branch("fixedSpeedValid", &fixedValid, "fixedSpeedValid/O");
    candidates.Branch("freeSlopeRMS", &freeRMS, "freeSlopeRMS/D");
    candidates.Branch("fixedSpeedBestRMS", &fixedRMS, "fixedSpeedBestRMS/D");
    candidates.Branch("fixedSpeedDirection", &direction, "fixedSpeedDirection/I");
    candidates.Branch("deltaRMS", &delta, "deltaRMS/D");
    candidates.Branch("fixedSpeedT0", t0, "fixedSpeedT0[2]/D");
    candidates.Branch("fixedSpeedSumSquares", squares, "fixedSpeedSumSquares[2]/D");
    candidates.Branch("fixedSpeedRMS", hypothesisRMS, "fixedSpeedRMS[2]/D");
    candidates.Branch("s1Pass", s1Pass, "s1Pass[3]/O");
    long long reference = 0, validTiming = 0;
    for (const auto& slot : slotDiagnostics) {
        for (const auto& record : slot.s234) {
            if (record.quality != CandidateQuality::valid) continue;
            ++reference;
            run = record.run;
            subrun = record.subrun;
            event = record.event;
            candidateIndex = record.candidateIndex;
            residual = record.residualMM;
            q = record.lineFitQMM2;
            const auto& time = record.time;
            freeValid = time.valid && std::isfinite(time.rms);
            fixedValid = freeValid && time.fixedSpeedValid &&
                std::isfinite(time.fixedSpeedBestRMS) && std::isfinite(time.deltaRMS);
            freeRMS = time.rms;
            fixedRMS = time.fixedSpeedBestRMS;
            delta = time.deltaRMS;
            direction = time.fixedSpeedDirection;
            for (std::size_t h = 0; h < 2; ++h) {
                t0[h] = time.fixedSpeedT0[h];
                squares[h] = time.fixedSpeedSumSquares[h];
                hypothesisRMS[h] = time.fixedSpeedRMS[h];
            }
            s1Pass[1] = record.response.side0 >= MIN_PE_THRESHOLD;
            s1Pass[2] = record.response.side1 >= MIN_PE_THRESHOLD;
            s1Pass[0] = s1Pass[1] || s1Pass[2];
            if (candidates.Fill() < 0) throw std::runtime_error("Cannot fill timing candidate tree");
            for (std::size_t p = 0; p < groups.size(); ++p) {
                const bool inGroup = p == 0 ? residual <= 20.0 :
                    p == 1 ? residual <= NOMINAL_S234_DISTANCE_MM :
                             residual > NOMINAL_S234_DISTANCE_MM;
                if (!inGroup) continue;
                auto& group = groups[p];
                ++group.retained;
                for (std::size_t s = 0; s < sides.size(); ++s) group.pass[s] += s1Pass[s];
                if (!fixedValid) continue;
                ++group.valid;
                group.nearZero += std::fabs(delta) <= S234_DELTA_RMS_NEAR_ZERO;
                group.freeSum += freeRMS;
                group.fixedSum += fixedRMS;
                group.comparison->Fill(freeRMS, fixedRMS);
            }
            if (!fixedValid) continue;
            ++validTiming;
            if (delta < -1e-8 * std::max(1.0, fixedRMS))
                throw std::runtime_error("Fixed-speed RMS is smaller than free-slope RMS");
            if (std::isfinite(residual)) {
                fixedResidual.Fill(residual, fixedRMS);
                deltaResidual.Fill(residual, delta);
            }
            if (std::isfinite(q) && q > 0.0) {
                fixedQ.Fill(std::log10(q), fixedRMS);
                deltaQ.Fill(std::log10(q), delta);
            }
        }
    }
    const auto& expected = s234Stability.reference;
    const auto tightEdge = std::find(S234_DISTANCE_SCAN_MM.begin(), S234_DISTANCE_SCAN_MM.end(), 20.0);
    const auto& tight = s234Stability.scan[tightEdge - S234_DISTANCE_SCAN_MM.begin()];
    if (reference != expected.retained || candidates.GetEntries() != reference ||
        groups[1].retained + groups[2].retained != reference ||
        groups[1].valid + groups[2].valid != validTiming ||
        groups[0].retained != tight.retained || groups[0].pass != tight.pass ||
        groups[1].retained != s234Stability.trackQuality.passNominal) {
        throw std::runtime_error("Timing comparison populations disagree with spatial reference");
    }
    for (std::size_t s = 0; s < sides.size(); ++s) {
        if (groups[1].pass[s] + groups[2].pass[s] != expected.pass[s])
            throw std::runtime_error("Timing comparison S1 counts disagree with reference");
    }
    std::ofstream csv(plotPath("S234_timingComparison.csv"));
    std::ofstream text(plotPath("S234_timingComparison.txt"));
    if (!csv || !text) throw std::runtime_error("Cannot open timing comparison summaries");
    csv << std::setprecision(17)
        << "partition,side,pe_threshold,retained,valid_timing,invalid_timing,"
           "free_slope_rms_mean,fixed_speed_rms_mean,near_zero_count,near_zero_fraction,"
           "delta_rms_near_zero_threshold,s1_passes,s1_pass_fraction\n";
    text << std::setprecision(5)
         << "S234 timing comparison: all valid unambiguous geometry; no timing selection.\n"
         << "Free slope: t=t0+k*s, diagnostic linear consistency (one residual degree of freedom).\n"
         << "Fixed speed: t=t0+sign*s/c, fit only t0 for sign=+1 and -1 (two residual degrees "
            "of freedom per hypothesis); choose smaller RMS, ties +1. c="
         << SPEED_OF_LIGHT_MM_PER_NS << " mm/ns; assumes input times in ns.\n"
         << "Both RMS=sqrt(sum residual^2/3), in existing time units. Neither model nor "
            "spatial residual/Q is a calibrated chi-square without measurement uncertainties.\n"
         << "deltaRMS=fixedSpeedBestRMS-freeSlopeRMS; near zero means abs(deltaRMS)<="
         << S234_DELTA_RMS_NEAR_ZERO
         << " time units, an analysis tolerance, not detector calibration or a selection.\n"
         << "Tight (<=20 mm) is a subset of nominal (<=100 mm), not disjoint; "
            "nominal and loose tail (>100 mm) partition the reference.\n"
         << "Timing means and near-zero fractions use valid paired fits only; invalid fits "
            "remain in retained and S1 denominators. Side rows share timing distributions "
            "and populations, differing only in S1 pass (combined=side0 OR side1).\n"
         << "S1 threshold=" << MIN_PE_THRESHOLD << " PE. Zero denominators are NaN.\n"
         << "Reference=" << reference << ", valid paired timing=" << validTiming
         << ", invalid paired timing=" << reference - validTiming << ".\n"
         << "Tree: timingCandidates; hypothesis arrays ordered [+1,-1], direction 0 invalid; "
            "s1Pass ordered [combined_OR,side0,side1]; candidateIndex -1 means non-nominal.\n"
         << "Plots include overflow in ROOT histograms, not necessarily in displayed ranges; "
            "Q<=0/nonfinite is excluded only from log10(Q) plots.\n";
    output.cd();
    if (candidates.Write() <= 0) throw std::runtime_error("Cannot write timing candidate tree");
    for (std::size_t p = 0; p < groups.size(); ++p) {
        const auto& group = groups[p];
        if (group.valid > group.retained || group.nearZero > group.valid ||
            group.comparison->GetEntries() != group.valid)
            throw std::runtime_error("Timing comparison histogram/count mismatch");
        const double meanFree = group.valid ? group.freeSum / group.valid :
            std::numeric_limits<double>::quiet_NaN();
        const double meanFixed = group.valid ? group.fixedSum / group.valid :
            std::numeric_limits<double>::quiet_NaN();
        for (std::size_t s = 0; s < sides.size(); ++s) {
            csv << names[p] << ',' << sides[s] << ',' << MIN_PE_THRESHOLD << ','
                << group.retained << ',' << group.valid << ',' << group.retained - group.valid
                << ',' << meanFree << ',' << meanFixed << ',' << group.nearZero << ','
                << ratioOrNaN(group.nearZero, group.valid) << ',' << S234_DELTA_RMS_NEAR_ZERO
                << ',' << group.pass[s] << ',' << ratioOrNaN(group.pass[s], group.retained) << '\n';
            text << names[p] << ' ' << sides[s] << ": retained=" << group.retained
                 << ", valid_timing=" << group.valid << ", free_RMS_mean=" << meanFree
                 << ", fixed_RMS_mean=" << meanFixed << ", near_zero_fraction="
                 << ratioOrNaN(group.nearZero, group.valid) << ", S1_pass_fraction="
                 << ratioOrNaN(group.pass[s], group.retained) << '\n';
        }
        if (group.comparison->Write() <= 0) throw std::runtime_error("Cannot write timing comparison");
    }
    for (auto* hist : crossPlots) {
        if (hist->Write() <= 0) throw std::runtime_error("Cannot write fixed-speed cross plot");
    }
    csv.close();
    text.close();
    if (!csv || !text) throw std::runtime_error("Cannot write timing comparison summaries");
    candidates.SetDirectory(nullptr);
    output.Close();
    gROOT->cd();
    TCanvas comparison("cS234TimingComparison", "", 1800, 600);
    comparison.Divide(3, 1);
    for (std::size_t p = 0; p < groups.size(); ++p) {
        comparison.cd(p + 1);
        gPad->SetLogz();
        groups[p].comparison->Draw("COLZ");
        histogramNotes(*groups[p].comparison,
            {"Partition candidates = " + std::to_string(groups[p].retained)});
    }
    comparison.SaveAs(plotPath("S234_timingComparison.pdf").c_str());
    TCanvas cross("cS234FixedSpeedCross", "", 1400, 1200);
    cross.Divide(2, 2);
    for (std::size_t i = 0; i < crossPlots.size(); ++i) {
        cross.cd(i + 1);
        gPad->SetLogz();
        crossPlots[i]->Draw("COLZ");
        histogramNotes(*crossPlots[i],
            {"Geometry reference candidates = " + std::to_string(reference)});
    }
    cross.SaveAs(plotPath("S234_spaceVsFixedSpeedTiming.pdf").c_str());
}

static void writeS234TimeConsistency()
{
    auto& results = s234Stability;
    const auto reference = results.reference.retained;
    std::vector<PlotCount8> annotationCounts;
    appendCount8(annotationCounts, "No-cut reference", results.reference);
    for (std::size_t i = 0; i < results.timeScan.size(); ++i) {
        std::ostringstream label;
        label << "RMS <= " << S234_TIME_RMS_SCAN[i];
        appendCount8(annotationCounts, label.str(), results.timeScan[i]);
    }
    persistCount8(plotPath("S234_timeConsistency"), annotationCounts);
    StabilityCounts bandSum, cumulative, orderSum;
    for (const auto& band : results.timeBands) {
        validateS1Outcomes(band);
        bandSum.merge(band);
    }
    for (const auto& group : results.timeOrder) {
        validateS1Outcomes(group);
        orderSum.merge(group);
    }
    if (bandSum.retained + results.invalidTime != reference ||
        orderSum.retained != bandSum.retained || orderSum.outcomes != bandSum.outcomes ||
        (results.invalidTime == 0 && bandSum.outcomes != results.reference.outcomes)) {
        throw std::runtime_error("S234 time-consistency groups disagree with reference");
    }
    for (std::size_t i = 0; i < results.timeScan.size(); ++i) {
        cumulative.merge(results.timeBands[i]);
        validateS1Outcomes(results.timeScan[i]);
        if (cumulative.retained != results.timeScan[i].retained ||
            cumulative.outcomes != results.timeScan[i].outcomes) {
            throw std::runtime_error("S234 time-consistency scan disagrees with bands");
        }
    }

    std::ofstream csv(plotPath("S234_timeConsistency.csv"));
    std::ofstream crossTab(plotPath("S234_s1OutcomesByTimeConsistency.csv"));
    std::ofstream summary(plotPath("S234_timeConsistency.txt"));
    if (!csv || !crossTab || !summary) {
        throw std::runtime_error("Cannot open S234 time-consistency outputs");
    }
    csv << "selection,rms_cut,side,pe_threshold,reference_count,retained,passes,fails,"
           "efficiency,retained_fraction,efficiency_shift,invalid_time_fit_count\n"
        << std::setprecision(17);
    crossTab << "grouping,group_index,lower_rms,upper_rms,lower_inclusive,upper_inclusive,"
                "pe_threshold,outcome,count,group_total,group_failures,fraction_within_group,"
                "fraction_of_group_failures\n" << std::setprecision(17);
    summary << "S234 time-consistency diagnostic (data only; track quality only)\n"
            << "S2/S3/S4 crvcoincs positions are projected onto their unweighted orthogonal "
               "best-fit infinite 3D line (arc length s, mm, from the centroid, + toward S4).\n"
            << "Unweighted least squares t = t0 + k*s with free effective slowness k; "
               "no particle speed or direction is assumed. One degree of freedom.\n"
            << "Metric: RMS time residual sqrt(sum r_i^2 / 3), in crvcoincs time units. "
               "No per-point timing uncertainties are available, so sum r_i^2 is a relative, "
               "diagnostic score only: not a calibrated chi-square; no p-value.\n"
            << "Free-slope RMS measures linear timing consistency, not a speed test.\n"
            << "Fixed-speed t = t0 +/- s/c fits only t0 in each direction; best RMS tests "
               "relativistic plausibility assuming ns. Neither model is a calibrated "
               "chi-square without timing uncertainties. No timing metric changes selection.\n"
            << "Fixed-speed candidate tree and spatial comparisons: "
               "S234_timingComparison.{root,csv,txt,pdf}; "
               "S234_spaceVsFixedSpeedTiming.pdf.\n"
            << "Effective 1/beta = c*k is reported only as a labeled effective model, "
               "assuming positions in mm and times in ns (c = " << SPEED_OF_LIGHT_MM_PER_NS
            << " mm/ns); sign + means times increase from S2 toward S4.\n"
            << "Time order: monotonic if times are monotonic (ties allowed) in s.\n"
            << "Separate from the spatial residual and line-fit Q metrics; "
               "existing selections and outputs are unchanged.\n"
            << "Time consistency does not establish particle identity, direction, "
               "or S1 acceptance.\n"
            << "Reference: all " << reference
            << " valid unambiguous S234 candidates before any residual cut or S1 requirement.\n"
            << "Invalid time fits fail all finite cuts but remain in the reference: "
            << results.invalidTime << "\nS1 at " << MIN_PE_THRESHOLD
            << " PE; combined = side0 OR side1. Fractions with zero denominators are NaN; "
               "empty graph points are omitted. Counts are candidates, not independent events.\n"
            << "Cross-tab (all PE thresholds): S234_s1OutcomesByTimeConsistency.csv\n\n";

    TFile output(plotPath("S234_timeConsistency.root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot open S234 time-consistency ROOT output");
    output.cd();
    TTree tree("timeConsistency",
               "S234 RMS time residual scan; unweighted, not a calibrated chi-square");
    tree.SetDirectory(nullptr);
    std::string selection, side;
    Double_t cut = 0, efficiencyValue = 0, fraction = 0, shift = 0;
    Long64_t referenceCount = reference, retained = 0, passes = 0, fails = 0;
    Long64_t invalid = results.invalidTime;
    Int_t peThreshold = MIN_PE_THRESHOLD;
    tree.Branch("selection", &selection);
    tree.Branch("side", &side);
    tree.Branch("rmsCut", &cut, "rmsCut/D");
    tree.Branch("peThreshold", &peThreshold, "peThreshold/I");
    tree.Branch("referenceCount", &referenceCount, "referenceCount/L");
    tree.Branch("retained", &retained, "retained/L");
    tree.Branch("passes", &passes, "passes/L");
    tree.Branch("fails", &fails, "fails/L");
    tree.Branch("efficiency", &efficiencyValue, "efficiency/D");
    tree.Branch("retainedFraction", &fraction, "retainedFraction/D");
    tree.Branch("efficiencyShift", &shift, "efficiencyShift/D");
    tree.Branch("invalidTimeFitCount", &invalid, "invalidTimeFitCount/L");

    std::array<TGraphAsymmErrors, 3> efficiencyGraphs;
    TGraph fractionGraph;
    const std::array<const char*, 3> sides{"combined_OR", "side0", "side1"};
    const std::array<int, 3> colors{kBlack, kBlue, kRed};
    const auto writeRows = [&](const StabilityCounts& counts, bool scanPoint) {
        retained = counts.retained;
        fraction = ratioOrNaN(retained, reference);
        for (std::size_t s = 0; s < sides.size(); ++s) {
            side = sides[s];
            passes = counts.pass[s];
            fails = retained - passes;
            efficiencyValue = ratioOrNaN(passes, retained);
            shift = efficiencyValue - ratioOrNaN(results.reference.pass[s], reference);
            csv << selection << ',' << cut << ',' << side << ',' << peThreshold << ','
                << reference << ',' << retained << ',' << passes << ',' << fails << ','
                << efficiencyValue << ',' << fraction << ',' << shift << ',' << invalid << '\n';
            if (tree.Fill() < 0) throw std::runtime_error("Cannot fill S234 time-consistency tree");
            if (scanPoint && retained > 0) {
                auto& graph = efficiencyGraphs[s];
                addEfficiencyPoint(graph, cut, passes, retained);
            }
            if (s == 0) {
                summary << selection << ": retained=" << retained << ", S1 passes=" << passes
                        << ", efficiency=" << format5(efficiencyValue) << ", retained_fraction="
                        << format5(fraction) << ", efficiency_shift=" << format5(shift) << '\n';
            }
        }
        if (scanPoint && reference > 0) {
            fractionGraph.SetPoint(fractionGraph.GetN(), cut, fraction);
        }
    };
    selection = "no_cut";
    cut = std::numeric_limits<double>::infinity();
    writeRows(results.reference, false);
    for (std::size_t i = 0; i < results.timeScan.size(); ++i) {
        cut = S234_TIME_RMS_SCAN[i];
        std::ostringstream label;
        label << "time_rms_le_" << cut;
        selection = label.str();
        writeRows(results.timeScan[i], true);
    }
    // Time-order groups carry no RMS cut.
    cut = std::numeric_limits<double>::quiet_NaN();
    selection = "time_order_monotonic";
    writeRows(results.timeOrder[1], false);
    selection = "time_order_not_monotonic";
    writeRows(results.timeOrder[0], false);

    // Failure mode vs disjoint RMS band and vs time ordering.
    summary << "\nS1 outcome counts at nominal PE (no_s1_coincidence, no_time_compatible_s1, "
               "insufficient_layers_above_threshold, pass):\n";
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t b = 0; b < results.timeBands.size(); ++b) {
        const double lower = b == 0 ? 0.0 : S234_TIME_RMS_SCAN[b - 1];
        const double upper = b < S234_TIME_RMS_SCAN.size()
            ? S234_TIME_RMS_SCAN[b] : std::numeric_limits<double>::infinity();
        std::ostringstream prefix;
        prefix << std::setprecision(17) << "time_rms_band," << b << ',' << lower << ','
               << upper << ',' << (b == 0) << ',' << (b < S234_TIME_RMS_SCAN.size()) << ',';
        writeOutcomeRows(crossTab, results.timeBands[b], prefix.str());
        summary << "rms " << (b == 0 ? '[' : '(') << lower << ',' << upper
                << (b < S234_TIME_RMS_SCAN.size() ? ']' : ')') << ':';
        for (const auto count : results.timeBands[b].outcomes.front()) summary << ' ' << count;
        summary << '\n';
    }
    const std::array<const char*, 2> orderNames{"not_monotonic", "monotonic"};
    for (std::size_t g = 0; g < results.timeOrder.size(); ++g) {
        std::ostringstream prefix;
        prefix << "time_order_" << orderNames[g] << ',' << g << ',' << nan << ',' << nan
               << ",0,0,";
        writeOutcomeRows(crossTab, results.timeOrder[g], prefix.str());
        summary << "time order " << orderNames[g] << ':';
        for (const auto count : results.timeOrder[g].outcomes.front()) summary << ' ' << count;
        summary << '\n';
    }
    csv.close();
    crossTab.close();
    summary.close();
    if (!csv || !crossTab || !summary) {
        throw std::runtime_error("Cannot write S234 time-consistency outputs");
    }

    if (tree.Write() <= 0) throw std::runtime_error("Cannot write S234 time-consistency tree");
    for (std::size_t s = 0; s < sides.size(); ++s) {
        auto& graph = efficiencyGraphs[s];
        graph.SetName(("timeConsistencyEfficiency_" + std::string(sides[s])).c_str());
        graph.SetTitle("S234 time consistency;Maximum RMS time residual (time units);"
                       "S1 efficiency");
        graph.SetMarkerStyle(20 + static_cast<int>(s));
        graph.SetMarkerColor(colors[s]);
        graph.SetLineColor(colors[s]);
        if (graph.Write() <= 0) throw std::runtime_error("Cannot write S234 time graph");
    }
    fractionGraph.SetName("timeConsistencyRetainedFraction");
    fractionGraph.SetTitle("S234 time consistency;Maximum RMS time residual (time units);"
                           "Retained / no-cut reference");
    fractionGraph.SetMarkerStyle(20);
    if (fractionGraph.Write() <= 0) throw std::runtime_error("Cannot write S234 time fraction");
    if (results.hTimeRMS->Write() <= 0 || results.hInverseBetaEff->Write() <= 0 ||
        results.hTimeRMSVsResidual->Write() <= 0 || results.hTimeRMSVsLog10Q->Write() <= 0) {
        throw std::runtime_error("Cannot write S234 time-consistency histograms");
    }
    output.Close();
    gROOT->cd();

    {
        TCanvas canvas("cS234TimeConsistency", "", 1400, 1200);
        canvas.Divide(2, 2);
        const double xMin = 0.0;
        const double xMax = S234_TIME_RMS_SCAN.back() * 1.05;
        canvas.cd(1);
        const std::string title = "S234 time consistency, S1 at " +
            std::to_string(MIN_PE_THRESHOLD) +
            " PE;Maximum RMS time residual (time units);S1 efficiency";
        gPad->DrawFrame(xMin, 0.0, xMax, 1.05, title.c_str());
        for (auto& graph : efficiencyGraphs) {
            if (graph.GetN() > 0) graph.Draw("LP SAME");
        }
        const double baseline = ratioOrNaN(results.reference.pass[0], reference);
        TLine referenceLine(xMin, baseline, xMax, baseline);
        referenceLine.SetLineStyle(2);
        if (reference > 0) referenceLine.Draw();
        TLegend legend(0.48, 0.15, 0.89, 0.4);
        for (std::size_t s = 0; s < sides.size(); ++s) {
            legend.AddEntry(&efficiencyGraphs[s], sides[s], "lep");
        }
        if (reference > 0) legend.AddEntry(&referenceLine, "No-cut combined reference", "l");
        legend.Draw();
        plotNotes({"68.27% CP errors; 8 PE N_{pass}/D on following count pages",
                   "D = candidates retained by that RMS cut; reference labeled separately"});
        canvas.cd(2);
        gPad->DrawFrame(xMin, 0.0, xMax, 1.05, fractionGraph.GetTitle());
        if (fractionGraph.GetN() > 0) fractionGraph.Draw("LP SAME");
        plotNotes({"S1 N_{pass}(8 PE)/D: N/A for retained-fraction curve",
                   "Actual retained/reference counts on following pages"});
        canvas.cd(3);
        gPad->SetLogy();
        results.hTimeRMS->SetLineColor(kBlack);
        results.hTimeRMS->Draw("HIST");
        histogramNotes(*results.hTimeRMS);
        canvas.cd(4);
        gPad->SetLogy();
        results.hInverseBetaEff->SetLineColor(kBlack);
        results.hInverseBetaEff->Draw("HIST");
        histogramNotes(*results.hInverseBetaEff);
        auto table = count8Table(annotationCounts);
        for (std::size_t i = 0; i < results.timeScan.size(); ++i) {
            std::ostringstream label;
            label << "RMS <= " << S234_TIME_RMS_SCAN[i] << ": retained/reference = "
                  << results.timeScan[i].retained << '/' << reference
                  << (reference <= 0 ? " (NA)" : "");
            table.push_back(label.str());
        }
        saveWithCountTable(canvas, plotPath("S234_timeConsistency.pdf"), table);

        TCanvas spaceTime("cS234SpaceTime", "", 1400, 600);
        spaceTime.Divide(2, 1);
        spaceTime.cd(1);
        gPad->SetLogz();
        results.hTimeRMSVsResidual->Draw("COLZ");
        histogramNotes(*results.hTimeRMSVsResidual);
        spaceTime.cd(2);
        gPad->SetLogz();
        results.hTimeRMSVsLog10Q->Draw("COLZ");
        histogramNotes(*results.hTimeRMSVsLog10Q);
        spaceTime.SaveAs(plotPath("S234_spaceVsTimeConsistency.pdf").c_str());
    }
    // Release after the canvases are gone and before static destruction.
    results.hTimeRMS.reset();
    results.hInverseBetaEff.reset();
    results.hTimeRMSVsResidual.reset();
    results.hTimeRMSVsLog10Q.reset();

    std::cout << "\nS234 time-consistency scan: " << plotPath("S234_timeConsistency.txt") << '\n';
}

// Additional output only: does not change any candidate selection or counts.
// Uses existing disjoint Q bands and S1 passes at MIN_PE_THRESHOLD.
static void writeS234VetoEfficiencyVsQ()
{
    const auto& results = s234Stability;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<PlotCount8> annotationCounts;
    appendCount8(annotationCounts, "No-cut reference (not a Q-bin)", results.reference);
    for (std::size_t bin = 0; bin < results.lineFitBands.size(); ++bin) {
        std::ostringstream label;
        label << "Q " << (bin == 0 ? "[" : "(")
              << (bin == 0 ? 0.0 : S234_LINE_FIT_Q_SCAN_MM2[bin - 1]) << ',';
        if (bin < S234_LINE_FIT_Q_SCAN_MM2.size()) {
            label << S234_LINE_FIT_Q_SCAN_MM2[bin] << ']';
        } else {
            label << "inf) (overflow, not plotted)";
        }
        appendCount8(annotationCounts, label.str(), results.lineFitBands[bin]);
    }
    persistCount8(plotPath("S234_vetoEfficiencyVsQ"), annotationCounts);

    // Reconcile all finite-Q bands, including the overflow band.
    long long validQCount = 0;
    for (const auto& band : results.lineFitBands) {
        validateS1Outcomes(band);
        validQCount += band.retained;
    }

    if (validQCount + results.invalidLineFit != results.reference.retained) {
        throw std::runtime_error(
            "Q-binned veto efficiency: population accounting disagrees");
    }

    const std::string stem = plotPath("S234_vetoEfficiencyVsQ");
    std::ofstream csv(stem + ".csv");
    if (!csv) {
        throw std::runtime_error("Cannot open " + stem + ".csv");
    }


    csv << "bin_index,q_lower_mm2,q_upper_mm2,lower_inclusive,"
           "upper_inclusive,is_overflow,side,pe_threshold,total,passes,"
           "failures,efficiency,efficiency_lower,efficiency_upper,"
           "confidence_level,invalid_q_count\n"
        << std::setprecision(17);

    std::array<TGraphAsymmErrors, 3> graphs;
    const std::array<int, 3> colors{kBlack, kBlue, kRed};

    for (int side = 0; side < 3; ++side) {
        const std::string name =
            "S234_vetoEfficiencyVsQ_" +
            std::string(RESPONSE_SIDE_NAMES[side]);

	graphs[side].SetName(name.c_str());
        graphs[side].SetTitle(
            "S234 S1 veto efficiency within disjoint Q bins;"
            "Unweighted line-fit Q (mm^{2});S1 veto efficiency");
        graphs[side].SetMarkerStyle(20 + side);
        graphs[side].SetMarkerColor(colors[side]);
        graphs[side].SetLineColor(colors[side]);
        graphs[side].SetMarkerSize(0.9);
    }

    for (std::size_t bin = 0; bin < results.lineFitBands.size(); ++bin) {
        const auto& counts = results.lineFitBands[bin];

	const bool overflow = bin == S234_LINE_FIT_Q_SCAN_MM2.size();
        const double lower =
            bin == 0 ? 0.0 : S234_LINE_FIT_Q_SCAN_MM2[bin - 1];
        const double upper = overflow
            ? std::numeric_limits<double>::infinity()
            : S234_LINE_FIT_Q_SCAN_MM2[bin];

        // Same boundaries as the existing lower_bound-based aggregation:
        // [0,10], (10,50], ..., (100000,500000], (500000,infinity).
        for (int side = 0; side < 3; ++side) {
            const long long total = counts.retained;
            const long long passes = counts.pass[side];

	    if (passes < 0 || passes > total) {
                throw std::runtime_error(
                    "Q-binned veto efficiency: invalid pass count");
            }

            // Reuse existing interval calculation on failures, then transform
            // the interval to efficiency: [1 - failUpper, 1 - failLower].
            const auto point = inefficiencyPoint(total, passes);
            const double efficiencyLower =
                total > 0 ? 1.0 - point.upper : nan;
            const double efficiencyUpper =
                total > 0 ? 1.0 - point.lower : nan;

	    csv << bin << ',' << lower << ',' << upper << ','
                << (bin == 0) << ',' << !overflow << ',' << overflow << ','
                << RESPONSE_SIDE_NAMES[side] << ',' << MIN_PE_THRESHOLD << ','
                << total << ',' << passes << ',' << point.failures << ','
                << point.efficiency << ',' << efficiencyLower << ','
                << efficiencyUpper << ',' << INEFFICIENCY_CL << ','
                << results.invalidLineFit << '\n';

            // Empty bins have undefined efficiency. The unbounded overflow
            // bin has no finite center. Keep both in CSV, not in the graph.
            if (total <= 0 || overflow) continue;

	    // Representative x coordinate, not the sample mean.
            // Use a positive midpoint for the bin containing Q=0.
            const double x = lower == 0.0
                ? upper / 2.0
                : std::sqrt(lower * upper);

            auto& graph = graphs[side];
            const int index = graph.GetN();
            graph.SetPoint(index, x, point.efficiency);

            // No horizontal errors: exact bin boundaries are in the CSV.
            graph.SetPointError(
                index, 0.0, 0.0,
                std::max(0.0, point.efficiency - efficiencyLower),
                std::max(0.0, efficiencyUpper - point.efficiency));
        }
    }

    csv.close();
    if (!csv) {
        throw std::runtime_error("Cannot write " + stem + ".csv");
    }

    TFile output((stem + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) {
        throw std::runtime_error("Cannot open " + stem + ".root");
    }
    output.cd();
    TTree countTree("vetoEfficiencyCounts", "Integer counts for all disjoint Q bins, including overflow");
    countTree.SetDirectory(nullptr);
    Int_t countBin = 0, countSide = 0, countThreshold = MIN_PE_THRESHOLD;
    Double_t countLower = 0, countUpper = 0;
    Long64_t countTotal = 0, countPasses = 0;
    countTree.Branch("binIndex", &countBin, "binIndex/I");
    countTree.Branch("sideIndex", &countSide, "sideIndex/I");
    countTree.Branch("peThreshold", &countThreshold, "peThreshold/I");
    countTree.Branch("qLowerMM2", &countLower, "qLowerMM2/D");
    countTree.Branch("qUpperMM2", &countUpper, "qUpperMM2/D");
    countTree.Branch("total", &countTotal, "total/L");
    countTree.Branch("passes", &countPasses, "passes/L");
    for (std::size_t bin = 0; bin < results.lineFitBands.size(); ++bin) {
        countBin = static_cast<int>(bin);
        countLower = bin == 0 ? 0.0 : S234_LINE_FIT_Q_SCAN_MM2[bin - 1];
        countUpper = bin < S234_LINE_FIT_Q_SCAN_MM2.size()
            ? S234_LINE_FIT_Q_SCAN_MM2[bin] : std::numeric_limits<double>::infinity();
        countTotal = results.lineFitBands[bin].retained;
        for (countSide = 0; countSide < 3; ++countSide) {
            countPasses = results.lineFitBands[bin].pass[countSide];
            if (countTree.Fill() < 0) throw std::runtime_error("Cannot fill Q-bin counts");
        }
    }
    if (countTree.Write() <= 0) throw std::runtime_error("Cannot write Q-bin counts");
    for (auto& graph : graphs) {
        if (graph.Write() <= 0) {
            throw std::runtime_error(
                "Cannot write Q-binned veto efficiency graph");
        }
    }
    output.Close();
    gROOT->cd();

     TCanvas canvas("cS234VetoEfficiencyVsQ", "", 1000, 700);
    canvas.SetLogx();
    canvas.SetGridy();

    const double xMin = S234_LINE_FIT_Q_SCAN_MM2.front() / 4.0;
    const double xMax = S234_LINE_FIT_Q_SCAN_MM2.back() * 1.2;

    const std::string title =
        "S234 reference, S1 at " + std::to_string(MIN_PE_THRESHOLD) +
        " PE, >= " + std::to_string(MIN_LAYERS) +
        " layers;Unweighted line-fit Q (mm^{2});S1 veto efficiency";

    canvas.DrawFrame(xMin, 0.0, xMax, 1.05, title.c_str());

     for (auto& graph : graphs) {
        if (graph.GetN() > 0) graph.Draw("P SAME");
    }

    TLegend legend(0.52, 0.15, 0.89, 0.36);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    for (int side = 0; side < 3; ++side) {
        legend.AddEntry(
            &graphs[side], RESPONSE_SIDE_LABELS[side], "lep");
    }
    legend.Draw();

    plotNotes({"8 PE: each bin and side has its own N_{pass}/D on following count pages",
               "D = candidates in that disjoint Q bin; reference is not a bin"});
    saveWithCountTable(canvas, stem + ".pdf", count8Table(annotationCounts));

    std::cout
        << "\nQ-binned veto efficiency: " << stem << ".{pdf,root,csv}\n"
        << "Reference: valid unambiguous S234, no nominal distance cut.\n"
        << "Invalid Q excluded: " << results.invalidLineFit << '\n'
        << "Q overflow candidates (CSV only): "
        << results.lineFitBands.back().retained << '\n'
        << "Intervals are pointwise; candidates within an event "
           "can be correlated.\n";
}

struct S234TimingQualityMetric {
    const char* name;
    const char* title;
    const char* unit;
    int bins;
    double minimum, maximum;
    std::function<std::optional<double>(const TimeConsistency&)> value;
};

static const std::array<S234TimingQualityMetric, 4>& s234TimingQualityMetrics()
{
    static const std::array<S234TimingQualityMetric, 4> metrics{{
        {"free_rms", "Free-slope RMS", "ns", 150, 0.0, 15.0,
         [](const TimeConsistency& time) -> std::optional<double> {
             if (!time.valid || !std::isfinite(time.rms)) return std::nullopt;
             return time.rms;
         }},
        {"fixed_speed_best_rms", "Best fixed-speed RMS", "ns", 150, 0.0, 15.0,
         [](const TimeConsistency& time) -> std::optional<double> {
             if (!time.valid || !time.fixedSpeedValid ||
                 !std::isfinite(time.fixedSpeedBestRMS)) return std::nullopt;
             return time.fixedSpeedBestRMS;
         }},
        {"delta_rms", "Fixed-best minus free RMS", "ns", 200, -5.0, 15.0,
         [](const TimeConsistency& time) -> std::optional<double> {
             if (!time.valid || !time.fixedSpeedValid ||
                 !std::isfinite(time.deltaRMS)) return std::nullopt;
             return time.deltaRMS;
         }},
        {"inverse_beta_eff", "Signed effective 1/#beta", "dimensionless", 200, -10.0, 10.0,
         [](const TimeConsistency& time) -> std::optional<double> {
             if (!time.valid) return std::nullopt;
             const double value = time.inverseBetaEff();
             return std::isfinite(value) ? std::optional<double>(value) : std::nullopt;
         }}
    }};
    return metrics;
}

struct S234TimingQualityGroup {
    long long candidates = 0, validTiming = 0, invalidTiming = 0;
    long long noReconstructedS1 = 0;
    std::set<std::tuple<int, int, int>> events;
    std::array<std::vector<double>, 4> values;
    std::array<std::unique_ptr<TH1D>, 4> histograms, normalized;
};

struct S234TimingQualitySelection {
    std::string family, name, label, unit;
    double cut = std::numeric_limits<double>::quiet_NaN();
    bool available = true;
    std::function<bool(const CandidateDiagnostic&)> keep;
    std::array<S234TimingQualityGroup, 2> groups;
};

struct S234TimingQualityFamily {
    std::string name, title, unit, note;
    bool available = true;
    std::vector<S234TimingQualitySelection> selections;
};

struct S234TimingQualityResults {
    long long referenceCandidates = 0, referenceEvents = 0;
    std::array<S234TimingQualityFamily, 2> families;
};

static double s234TimingMedian(std::vector<double> values)
{
    if (values.empty()) return std::numeric_limits<double>::quiet_NaN();
    const auto middle = values.begin() + values.size() / 2;
    std::nth_element(values.begin(), middle, values.end());
    if (values.size() % 2) return *middle;
    const double upper = *middle;
    const double lower = *std::max_element(values.begin(), middle);
    return 0.5 * (lower + upper);
}

static S234TimingQualityResults computeS234TimingQualityDiagnostics(
    const std::vector<const CandidateDiagnostic*>& records, bool weightedAvailable)
{
    S234TimingQualityResults result;
    auto& weighted = result.families[0];
    weighted.name = "weighted_spatial_chi2_ndof";
    weighted.title = "Weighted spatial #chi^{2}/ndof";
    weighted.unit = "chi2/ndof";
    weighted.available = weightedAvailable;
    weighted.note = weightedAvailable
        ? "Weighted three-point spatial fit, valid converged status only; inclusive <= cuts."
        : "UNAVAILABLE: all of --s2-long-axis, --s3-long-axis, and --s4-long-axis "
          "are required; no substitute is used.";
    auto& legacy = result.families[1];
    legacy.name = "legacy_s3_residual_mm";
    legacy.title = "LEGACY S3 residual distance (not chi-square)";
    legacy.unit = "mm";
    legacy.available = true;
    legacy.note = "Unweighted S3 distance from the infinite S2/S4 line, in mm; "
                  "not a chi-square or weighted-fit substitute.";

    const auto noCut = [](const std::string& family) {
        return S234TimingQualitySelection{
            family, "no_trkqual_cut", "No trkQual cut", "",
            std::numeric_limits<double>::quiet_NaN(), true,
            [](const CandidateDiagnostic&) { return true; }, {}};
    };
    weighted.selections.push_back(noCut(weighted.name));
    for (const double cut : S234_WEIGHTED_CHI2NDOF_SCAN) {
        weighted.selections.push_back({
            weighted.name, "chi2ndof_le_" + cutText(cut),
            "#chi^{2}/ndof #leq " + cutText(cut), weighted.unit, cut, weightedAvailable,
            [cut](const CandidateDiagnostic& record) {
                return record.weightedStatus == SpatialFitStatus::valid &&
                       std::isfinite(record.weightedChi2NDoF) &&
                       record.weightedChi2NDoF <= cut;
            }, {}});
    }
    legacy.selections.push_back(noCut(legacy.name));
    for (const double cut : S234_DISTANCE_SCAN_MM) {
        legacy.selections.push_back({
            legacy.name, "residual_le_" + cutText(cut) + "_mm",
            "S3 residual #leq " + cutText(cut) + " mm", legacy.unit, cut, true,
            [cut](const CandidateDiagnostic& record) {
                return std::isfinite(record.residualMM) && record.residualMM <= cut;
            }, {}});
    }

    std::set<std::tuple<int, int, int>> referenceEvents;
    for (const auto* record : records) {
        if (!record || record->quality != CandidateQuality::valid) continue;
        ++result.referenceCandidates;
        referenceEvents.emplace(record->run, record->subrun, record->event);
        const int groupIndex = record->response.timeCompatibleS1 > 0 ? 0 :
                               record->response.timeCompatibleS1 == 0 ? 1 : -1;
        if (groupIndex < 0)
            throw std::runtime_error("Negative time-compatible S1 count in timing diagnostics");
        for (auto& family : result.families) {
            for (auto& selection : family.selections) {
                if (!selection.available || !selection.keep(*record)) continue;
                auto& group = selection.groups[groupIndex];
                ++group.candidates;
                group.events.emplace(record->run, record->subrun, record->event);
                group.validTiming += record->time.valid;
                group.invalidTiming += !record->time.valid;
                group.noReconstructedS1 += groupIndex == 1 && record->response.s1Coincidences == 0;
                const auto& metrics = s234TimingQualityMetrics();
                for (std::size_t metric = 0; metric < metrics.size(); ++metric) {
                    if (const auto value = metrics[metric].value(record->time))
                        group.values[metric].push_back(*value);
                }
            }
        }
    }
    result.referenceEvents = static_cast<long long>(referenceEvents.size());

    for (const auto& family : result.families) {
        long long previousCandidates[2]{};
        for (const auto& selection : family.selections) {
            if (!selection.available) continue;
            const auto& compatible = selection.groups[0];
            const auto& incompatible = selection.groups[1];
            const long long selected = compatible.candidates + incompatible.candidates;
            if (compatible.validTiming + compatible.invalidTiming != compatible.candidates ||
                incompatible.validTiming + incompatible.invalidTiming != incompatible.candidates ||
                compatible.noReconstructedS1 > incompatible.candidates ||
                (family.available && selected > result.referenceCandidates))
                throw std::runtime_error("Inconsistent S234 timing-quality selection counts");
            if (selection.name != "no_trkqual_cut") {
                for (int group = 0; group < 2; ++group) {
                    const long long count = selection.groups[group].candidates;
                    if (count < previousCandidates[group])
                        throw std::runtime_error("S234 trkQual selections are not nested");
                    previousCandidates[group] = count;
                }
            }
        }
        const auto& reference = family.selections.front();
        if (reference.available &&
            reference.groups[0].candidates + reference.groups[1].candidates !=
                result.referenceCandidates)
            throw std::runtime_error("S234 timing-quality S1 groups do not reconcile");
    }
    return result;
}

struct S234WindowPopulation {
    long long reference = 0, failing = 0, invalidCandidate = 0, noS1 = 0;
    long long noFiniteS1 = 0, valid = 0, beyondScan = 0;
    long long requiredOverflow = 0, midpointUnderflow = 0, midpointOverflow = 0;
    std::array<long long, S234_S1_WINDOW_SCAN.size()> recovered{};

    void add(const CandidateDiagnostic& record)
    {
        ++reference;
        if (record.response.timeCompatibleS1 != 0) return;
        ++failing;
        const auto& nearest = record.nearestS1;
        invalidCandidate += !nearest.candidateTimeFinite;
        noS1 += !nearest.hasS1;
        noFiniteS1 += nearest.hasS1 && !nearest.hasFiniteS1;
        valid += nearest.valid;
        beyondScan += nearest.valid && nearest.requiredWindow > S234_S1_WINDOW_SCAN.back();
        requiredOverflow += nearest.valid && nearest.requiredWindow >= 300;
        midpointUnderflow += nearest.valid && nearest.midpointOffset < -300;
        midpointOverflow += nearest.valid && nearest.midpointOffset >= 300;
        for (std::size_t w = 0; w < recovered.size(); ++w)
            recovered[w] += record.windowResponses[w].timeCompatibleS1 > 0;
    }
};

static void writeS234TimeWindowDiagnostics()
{
    gROOT->SetBatch(kTRUE);
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    const std::string caveat =
        "Diagnostics only: no selection or existing efficiency counts are changed. "
        "Reference = all valid, unambiguous merged S234 geometry before distance/configured "
        "quality cuts; nominal = reference with S3 residual <=100 mm. "
        "Gain denominators are candidates with existing response.timeCompatibleS1==0, "
        "including missing/nonfinite S1 and nonfinite candidate times. "
        "combined_OR is candidate-level TIMING ONLY: recovery means at least one "
        "timing-compatible S1, independent of PE or readout side. "
        "Windows test BOTH endpoints inclusively using the legacy float arithmetic. "
        "Nearest uses finite times and double arithmetic: requiredWindow=max(abs(t1-tMin),"
        "abs(t1-tMax)); signed differences are S1 minus candidate. Nearest minimizes this "
        "window, first input-cache entry wins ties. This is not proof of the same physical "
        "track. Candidate counts are not independent events; cumulative windows overlap.\n";
    std::ofstream nearestCSV(plotPath("S234_nearestS1Timing.csv"));
    std::ofstream nearestTXT(plotPath("S234_nearestS1Timing.txt"));
    std::ofstream gainCSV(plotPath("S234_timeWindowGain.csv"));
    std::ofstream gainTXT(plotPath("S234_timeWindowGain.txt"));
    std::ofstream failureCSV(plotPath("S234_timingFailures.csv"));
    std::ofstream hitCSV(plotPath("S234_timingFailureCoincidences.csv"));
    std::ofstream failureTXT(plotPath("S234_timingFailures.txt"));
    if (!nearestCSV || !nearestTXT || !gainCSV || !gainTXT || !failureCSV ||
        !hitCSV || !failureTXT) throw std::runtime_error("Cannot open S234 window diagnostics");
    for (auto* stream : {&nearestCSV, &nearestTXT, &gainCSV, &gainTXT, &failureCSV,
                         &hitCSV, &failureTXT}) *stream << std::setprecision(17);
    nearestTXT << caveat
        << "Histograms include only currently timing-failing candidates with valid nearest "
           "metrics. requiredWindow range [0,300), midpointOffset [-300,300); flows retained. "
           "Exactly W=300 can recover but is histogram overflow. Invalid flags are independent "
           "(invalid candidate time may overlap missing/nonfinite S1). "
           "CSV/ROOT contain ALL reference candidates, including currently compatible ones.\n";
    gainTXT << caveat;
    failureTXT << caveat
        << "All currently timing-failing reference candidates, including outside nominal. "
           "All Hits event coincidences are written once per event, joined by run/subrun/event; "
           "candidate indices are zero-based built-component indices (not nominal indices). "
           "No reconstructed S1 and no finite S1 are explicit flags. Raw hit fields are unsanitized.\n";
    const std::string header =
        "run,subrun,event,candidate_index,nominal_candidate_index,nominal,residual_mm,t_min,t_max,"
        "s2_index,s3_index,s4_index,s1_coincidences,time_compatible_s1,currentlyCompatible,candidate_time_finite,"
        "has_s1,has_finite_s1,nearest_valid,nearest_cache_index,nearest_time,dt_min,dt_max,"
        "abs_dt_min,abs_dt_max,midpoint_offset,required_window";
    nearestCSV << header << '\n';
    failureTXT << "Candidate columns: " << header << '\n';
    failureCSV << header;
    for (double w : S234_S1_WINDOW_SCAN)
        failureCSV << ",combined_OR_timing_gain_at_" << w;
    failureCSV << '\n';
    failureTXT << "Coincidence columns: ";
    for (auto* stream : {&hitCSV, &failureTXT}) {
        *stream << "run,subrun,event,index,sector,time_start,time_end,time,PE,x,y,z,n_hits,n_layers,angle";
        for (int l = 0; l < N_LAYERS; ++l) *stream << ",PE_layer_" << l;
        for (int j = 0; j < 2 * N_LAYERS; ++j) *stream << ",side_PE_" << j;
        *stream << '\n';
    }

    TFile nearestFile(plotPath("S234_nearestS1Timing.root").c_str(), "RECREATE");
    TFile failureFile(plotPath("S234_timingFailures.root").c_str(), "RECREATE");
    if (nearestFile.IsZombie() || failureFile.IsZombie())
        throw std::runtime_error("Cannot open S234 nearest/failure ROOT output");
    TTree candidates("nearestS1Candidates", "All reference S234 nearest timing diagnostics");
    TTree failures("timingFailures", "Currently timing-failing reference S234 candidates");
    TTree coincidences("coincidences", "All reconstructed coincidences in timing-failing events");
    candidates.SetDirectory(&nearestFile);
    failures.SetDirectory(&failureFile);
    coincidences.SetDirectory(&failureFile);
    Int_t run = 0, subrun = 0, event = 0, candidateIndex = -1, nominalIndex = -1;
    Int_t sectorIndices[3]{}, nearestIndex = -1;
    Bool_t nominal = false, candidateFinite = false, hasS1 = false, finiteS1 = false;
    Bool_t nearestValid = false, currentlyCompatible = false, combinedGain[7]{};
    Long64_t s1Count = 0, compatible = 0;
    Double_t residual = nan, tMin = nan, tMax = nan, nearestTime = nan;
    Double_t dtMin = nan, dtMax = nan, absMin = nan, absMax = nan, midpoint = nan, required = nan;
    for (auto* tree : {&candidates, &failures}) {
        tree->Branch("run", &run, "run/I");
        tree->Branch("subrun", &subrun, "subrun/I");
        tree->Branch("event", &event, "event/I");
        tree->Branch("candidateIndex", &candidateIndex, "candidateIndex/I");
        tree->Branch("nominalCandidateIndex", &nominalIndex, "nominalCandidateIndex/I");
        tree->Branch("nominal", &nominal, "nominal/O");
        tree->Branch("residualMM", &residual, "residualMM/D");
        tree->Branch("tMin", &tMin, "tMin/D");
        tree->Branch("tMax", &tMax, "tMax/D");
        tree->Branch("sectorIndices", sectorIndices, "sectorIndices[3]/I");
        tree->Branch("s1Coincidences", &s1Count, "s1Coincidences/L");
        tree->Branch("timeCompatibleS1", &compatible, "timeCompatibleS1/L");
        tree->Branch("currentlyCompatible", &currentlyCompatible, "currentlyCompatible/O");
        tree->Branch("candidateTimeFinite", &candidateFinite, "candidateTimeFinite/O");
        tree->Branch("hasS1", &hasS1, "hasS1/O");
        tree->Branch("hasFiniteS1", &finiteS1, "hasFiniteS1/O");
        tree->Branch("nearestValid", &nearestValid, "nearestValid/O");
        tree->Branch("nearestCacheIndex", &nearestIndex, "nearestCacheIndex/I");
        tree->Branch("nearestTime", &nearestTime, "nearestTime/D");
        tree->Branch("dtMin", &dtMin, "dtMin/D");
        tree->Branch("dtMax", &dtMax, "dtMax/D");
        tree->Branch("absDtMin", &absMin, "absDtMin/D");
        tree->Branch("absDtMax", &absMax, "absDtMax/D");
        tree->Branch("midpointOffset", &midpoint, "midpointOffset/D");
        tree->Branch("requiredWindow", &required, "requiredWindow/D");
        tree->Branch("combinedORTimingAtWindow", combinedGain, "combinedORTimingAtWindow[7]/O");
    }
    Int_t hitIndex = 0, sector = 0, nHits = 0, nLayers = 0;
    Float_t start = 0, end = 0, time = 0, pe = 0, x = 0, y = 0, z = 0, angle = 0;
    Float_t layerPE[N_LAYERS]{}, sidePE[2 * N_LAYERS]{};
    coincidences.Branch("run", &run, "run/I");
    coincidences.Branch("subrun", &subrun, "subrun/I");
    coincidences.Branch("event", &event, "event/I");
    coincidences.Branch("index", &hitIndex, "index/I");
    coincidences.Branch("sector", &sector, "sector/I");
    coincidences.Branch("timeStart", &start, "timeStart/F");
    coincidences.Branch("timeEnd", &end, "timeEnd/F");
    coincidences.Branch("time", &time, "time/F");
    coincidences.Branch("PE", &pe, "PE/F");
    coincidences.Branch("x", &x, "x/F");
    coincidences.Branch("y", &y, "y/F");
    coincidences.Branch("z", &z, "z/F");
    coincidences.Branch("nHits", &nHits, "nHits/I");
    coincidences.Branch("nLayers", &nLayers, "nLayers/I");
    coincidences.Branch("angle", &angle, "angle/F");
    coincidences.Branch("PEsPerLayer", layerPE, ("PEsPerLayer[" + std::to_string(N_LAYERS) + "]/F").c_str());
    coincidences.Branch("sidePEsPerLayer", sidePE,
                        ("sidePEsPerLayer[" + std::to_string(2 * N_LAYERS) + "]/F").c_str());
    std::array<S234WindowPopulation, 2> populations{};
    std::array<std::unique_ptr<TH1D>, 2> requiredHist, midpointHist;
    const std::array<std::string, 2> names{"all_reference", "nominal_le100mm"};
    for (std::size_t p = 0; p < names.size(); ++p) {
        requiredHist[p] = std::make_unique<TH1D>(("requiredWindow_" + names[p]).c_str(),
            "Diagnostics only - not proof of same physical track;Required window (ns);Timing-failing candidates",
            100, 0, 300);
        midpointHist[p] = std::make_unique<TH1D>(("midpointOffset_" + names[p]).c_str(),
            "Diagnostics only - not proof of same physical track;Signed S1 minus midpoint (ns);Timing-failing candidates",
            120, -300, 300);
        requiredHist[p]->SetDirectory(nullptr);
        midpointHist[p]->SetDirectory(nullptr);
    }
    std::set<std::tuple<int, int, int>> dumpedEvents;
    for (const auto& slot : slotDiagnostics) for (const auto& record : slot.s234) {
        if (record.quality != CandidateQuality::valid) continue;
        run = record.run; subrun = record.subrun; event = record.event;
        candidateIndex = record.referenceCandidateIndex;
        nominalIndex = record.candidateIndex;
        residual = record.residualMM;
        nominal = residual <= NOMINAL_S234_DISTANCE_MM;
        tMin = record.candidateTMin; tMax = record.candidateTMax;
        std::copy(record.timingSectorIndices.begin(), record.timingSectorIndices.end(), sectorIndices);
        s1Count = record.response.s1Coincidences;
        compatible = record.response.timeCompatibleS1;
        currentlyCompatible = compatible > 0;
        const auto& nearest = record.nearestS1;
        candidateFinite = nearest.candidateTimeFinite; hasS1 = nearest.hasS1;
        finiteS1 = nearest.hasFiniteS1; nearestValid = nearest.valid;
        nearestIndex = nearest.cacheIndex; nearestTime = nearest.time;
        dtMin = nearest.dtMin; dtMax = nearest.dtMax;
        absMin = nearest.absDtMin; absMax = nearest.absDtMax;
        midpoint = nearest.midpointOffset; required = nearest.requiredWindow;
        for (std::size_t w = 0; w < S234_S1_WINDOW_SCAN.size(); ++w) {
            combinedGain[w] = record.windowResponses[w].timeCompatibleS1 > 0;
        }
        const auto row = [&](std::ostream& out) {
            out << run << ',' << subrun << ',' << event << ',' << candidateIndex << ','
                << nominalIndex << ',' << nominal << ',' << residual << ',' << tMin << ',' << tMax;
            for (int index : sectorIndices) out << ',' << index;
            out << ',' << s1Count << ',' << compatible << ',' << currentlyCompatible
                << ',' << candidateFinite << ',' << hasS1
                << ',' << finiteS1 << ',' << nearestValid << ',' << nearestIndex << ','
                << nearestTime << ',' << dtMin << ',' << dtMax << ',' << absMin << ',' << absMax
                << ',' << midpoint << ',' << required;
        };
        row(nearestCSV); nearestCSV << '\n';
        if (candidates.Fill() < 0) throw std::runtime_error("Cannot fill nearest S1 tree");
        for (std::size_t p = 0; p < names.size(); ++p) {
            if (p == 1 && !nominal) continue;
            populations[p].add(record);
            if (compatible == 0 && nearestValid) {
                requiredHist[p]->Fill(required);
                midpointHist[p]->Fill(midpoint);
            }
        }
        if (compatible != 0) continue;
        row(failureCSV);
        for (std::size_t w = 0; w < S234_S1_WINDOW_SCAN.size(); ++w)
            failureCSV << ',' << combinedGain[w];
        failureCSV << '\n';
        if (failures.Fill() < 0) throw std::runtime_error("Cannot fill timing failure tree");
        failureTXT << "Candidate "; row(failureTXT);
        failureTXT << " no_S1=" << !hasS1 << " no_finite_S1=" << !finiteS1 << '\n';
        for (std::size_t w = 0; w < S234_S1_WINDOW_SCAN.size(); ++w)
            failureTXT << " W=" << S234_S1_WINDOW_SCAN[w]
                       << " combined_OR_timing_gain=" << combinedGain[w];
        failureTXT << '\n';
        if (!dumpedEvents.emplace(run, subrun, event).second) continue;
        if (!record.timingFailureHits) {
            failureTXT << "Full event Hits unavailable (synthetic record).\n";
            continue;
        }
        failureTXT << "Event " << run << '/' << subrun << '/' << event
                   << " ALL reconstructed coincidences=" << record.timingFailureHits->size() << '\n';
        hitIndex = 0;
        for (const auto& hit : *record.timingFailureHits) {
            sector = hit.sectorType; start = hit.timeStart; end = hit.timeEnd; time = hit.time;
            pe = hit.PEs; x = hit.pos.x(); y = hit.pos.y(); z = hit.pos.z();
            nHits = hit.nHits; nLayers = hit.nLayers; angle = hit.angle;
            std::copy(hit.PEsPerLayer.begin(), hit.PEsPerLayer.end(), layerPE);
            std::copy(hit.sidePEsPerLayer.begin(), hit.sidePEsPerLayer.end(), sidePE);
            const auto hitRow = [&](std::ostream& out) {
                out << run << ',' << subrun << ',' << event << ',' << hitIndex << ',' << sector
                    << ',' << start << ',' << end << ',' << time << ',' << pe << ',' << x << ','
                    << y << ',' << z << ',' << nHits << ',' << nLayers << ',' << angle;
                for (float value : layerPE) out << ',' << value;
                for (float value : sidePE) out << ',' << value;
                out << '\n';
            };
            hitRow(hitCSV); failureTXT << "Coincidence "; hitRow(failureTXT);
            if (coincidences.Fill() < 0) throw std::runtime_error("Cannot fill coincidence tree");
            ++hitIndex;
        }
    }
    nearestFile.cd();
    candidates.Write();
    for (std::size_t p = 0; p < names.size(); ++p) {
        requiredHist[p]->Write(); midpointHist[p]->Write();
    }
    TCanvas nearestCanvas("s234NearestS1Canvas", "", 1000, 750);
    const auto nearestPDF = plotPath("S234_nearestS1Timing.pdf");
    nearestCanvas.Print((nearestPDF + "[").c_str());
    for (std::size_t p = 0; p < names.size(); ++p) {
        const auto& counts = populations[p];
        for (auto* histogram : {requiredHist[p].get(), midpointHist[p].get()}) {
            nearestCanvas.Clear();
            histogram->SetStats(false);
            histogram->Draw("HIST");
            plotNotes({"Diagnostics only; selection and efficiency counts unchanged",
                "Temporal proximity is NOT proof of the same physical track",
                names[p] + ": timing-failing denominator=" + std::to_string(counts.failing) +
                    ", valid nearest=" + std::to_string(counts.valid),
                "Histogram underflow=" + std::to_string(static_cast<long long>(
                    histogram->GetBinContent(0))) + ", overflow=" +
                    std::to_string(static_cast<long long>(
                        histogram->GetBinContent(histogram->GetNbinsX() + 1)))});
            nearestCanvas.Print(nearestPDF.c_str());
        }
    }
    nearestCanvas.Print((nearestPDF + "]").c_str());
    failureFile.cd(); failures.Write(); coincidences.Write();
    TFile gainFile(plotPath("S234_timeWindowGain.root").c_str(), "RECREATE");
    if (gainFile.IsZombie()) throw std::runtime_error("Cannot open S234 gain ROOT output");
    TTree gains("timeWindowGain", "Candidate-level combined_OR timing-only cumulative gains");
    gains.SetDirectory(nullptr);
    std::string population;
    Double_t window = 0, fraction = nan;
    Long64_t reference = 0, denominator = 0, valid = 0, invalidCandidate = 0;
    Long64_t noS1 = 0, noFinite = 0, beyond = 0, gained = 0;
    Long64_t requiredOverflow = 0, midpointUnderflow = 0, midpointOverflow = 0;
    gains.Branch("population", &population);
    gains.Branch("window", &window, "window/D");
    gains.Branch("reference", &reference, "reference/L");
    gains.Branch("denominator", &denominator, "denominator/L");
    gains.Branch("validNearest", &valid, "validNearest/L");
    gains.Branch("invalidCandidateTime", &invalidCandidate, "invalidCandidateTime/L");
    gains.Branch("noS1", &noS1, "noS1/L");
    gains.Branch("noFiniteS1", &noFinite, "noFiniteS1/L");
    gains.Branch("beyondScan", &beyond, "beyondScan/L");
    gains.Branch("requiredHistogramOverflow", &requiredOverflow, "requiredHistogramOverflow/L");
    gains.Branch("midpointHistogramUnderflow", &midpointUnderflow, "midpointHistogramUnderflow/L");
    gains.Branch("midpointHistogramOverflow", &midpointOverflow, "midpointHistogramOverflow/L");
    gains.Branch("combinedORRecovered", &gained, "combinedORRecovered/L");
    gains.Branch("combinedORFraction", &fraction, "combinedORFraction/D");
    gainCSV << "population,window,reference,denominator,valid_nearest,"
        "invalid_candidate_time,no_S1,no_finite_S1,beyond_scan,required_histogram_overflow,"
        "midpoint_histogram_underflow,midpoint_histogram_overflow,"
        "combined_OR_recovered,combined_OR_fraction\n";
    TCanvas gainCanvas("s234WindowGainCanvas", "", 1000, 750);
    const auto gainPDF = plotPath("S234_timeWindowGain.pdf");
    gainCanvas.Print((gainPDF + "[").c_str());
    for (std::size_t p = 0; p < names.size(); ++p) {
        population = names[p];
        const auto& counts = populations[p];
        reference = counts.reference; denominator = counts.failing; valid = counts.valid;
        invalidCandidate = counts.invalidCandidate; noS1 = counts.noS1;
        noFinite = counts.noFiniteS1; beyond = counts.beyondScan;
        requiredOverflow = counts.requiredOverflow; midpointUnderflow = counts.midpointUnderflow;
        midpointOverflow = counts.midpointOverflow;
        gainTXT << population << " reference=" << reference << " failing_denominator=" << denominator
            << " valid_nearest=" << valid << " invalid_nearest=" << denominator - valid
            << " invalid_candidate=" << invalidCandidate << " no_S1=" << noS1
            << " no_finite_S1=" << noFinite << " beyond_300=" << beyond
            << " required_histogram_overflow=" << requiredOverflow
            << " midpoint_histogram_underflow=" << midpointUnderflow
            << " midpoint_histogram_overflow=" << midpointOverflow << '\n';
        nearestTXT << population << " reference=" << reference << " failing=" << denominator
            << " valid_nearest=" << valid << " invalid_candidate=" << invalidCandidate
            << " no_S1=" << noS1 << " no_finite_S1=" << noFinite << " beyond_300=" << beyond
            << " required_overflow=" << requiredOverflow << " midpoint_underflow="
            << midpointUnderflow << " midpoint_overflow=" << midpointOverflow << '\n';
        TGraph gainGraph;
        gainGraph.SetName(("combined_OR_" + population).c_str());
        gainGraph.SetTitle("Diagnostics only - not proof of same physical track;Window (ns);Fraction of timing-failing candidates");
        for (std::size_t w = 0; w < S234_S1_WINDOW_SCAN.size(); ++w) {
            window = S234_S1_WINDOW_SCAN[w]; gained = counts.recovered[w];
            fraction = denominator ? double(gained) / denominator : nan;
            gainCSV << population << ',' << window << ',' << reference << ','
                << denominator << ',' << valid << ',' << invalidCandidate << ',' << noS1 << ','
                << noFinite << ',' << beyond << ',' << requiredOverflow << ',' << midpointUnderflow
                << ',' << midpointOverflow << ',' << gained << ',' << fraction << '\n';
            gainTXT << population << " W=" << window << " denominator=" << denominator
                << " combined_OR_timing_recovered=" << gained << " fraction=" << fraction << '\n';
            if (gains.Fill() < 0) throw std::runtime_error("Cannot fill gain tree");
            if (denominator) gainGraph.SetPoint(w, window, fraction);
        }
        gainGraph.Write();
        gainCanvas.Clear();
        gainCanvas.DrawFrame(S234_S1_WINDOW_SCAN.front(), 0, S234_S1_WINDOW_SCAN.back(), 1.05,
            ";Window (ns);Fraction of timing-failing candidates");
        if (denominator) {
            gainGraph.SetMarkerStyle(20);
            gainGraph.Draw("LP SAME");
        }
        plotNotes({"Diagnostics only; selection and efficiency counts unchanged",
            "Temporal proximity is NOT proof of the same physical track",
            population + ": combined_OR TIMING ONLY; no PE or side requirement",
            "Denominator=" + std::to_string(denominator) +
                " (includes missing/nonfinite S1); cumulative points are correlated"});
        gainCanvas.Print(gainPDF.c_str());
    }
    gainCanvas.Print((gainPDF + "]").c_str());
    gains.Write();
    for (auto* stream : {&nearestCSV, &nearestTXT, &gainCSV, &gainTXT, &failureCSV,
                         &hitCSV, &failureTXT})
        if (!*stream) throw std::runtime_error("Cannot write S234 window diagnostics");
}

static void writeS234TimingQualitySlices()
{
    gROOT->SetBatch(kTRUE);
    std::vector<const CandidateDiagnostic*> records;
    for (const auto& slot : slotDiagnostics)
        for (const auto& record : slot.s234) records.push_back(&record);
    auto result = computeS234TimingQualityDiagnostics(
        records, weightedSpatialConfigured());
    const auto& metrics = s234TimingQualityMetrics();
    const std::array<const char*, 2> groupNames{
        "has_time_compatible_s1", "no_time_compatible_s1"};
    const std::array<const char*, 2> groupLabels{
        "Time-compatible S1", "No time-compatible S1"};
    const std::array<int, 2> groupColors{kBlue + 1, kRed + 1};
    const std::array<int, 2> groupStyles{1, 2};
    const std::array<int, 11> selectionColors{
        kBlack, kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1, kCyan + 2,
        kOrange + 7, kViolet + 1, kAzure + 2, kPink + 7, kGray + 2};
    const std::string stem = plotPath("S234_timingQualityByTrkQual");
    std::ofstream csv(stem + ".csv");
    std::ofstream notes(stem + ".txt");
    if (!csv || !notes) throw std::runtime_error("Cannot open S234 timing-quality summaries");

    TFile output((stem + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot open S234 timing-quality ROOT output");
    output.cd();
    TTree counts("timingQualityCounts",
                 "S234 timing diagnostics by cumulative trkQual cut and S1 timing group");
    counts.SetDirectory(nullptr);
    TTree availability("timingQualityFamilyAvailability",
                       "Availability and reference counts for each S234 trkQual family");
    availability.SetDirectory(nullptr);
    std::string familyName, selectionName, cutUnit, groupName, metricName, familyNote;
    Double_t cutValue = std::numeric_limits<double>::quiet_NaN();
    Double_t mean = std::numeric_limits<double>::quiet_NaN();
    Double_t rms = std::numeric_limits<double>::quiet_NaN();
    Double_t median = std::numeric_limits<double>::quiet_NaN();
    Bool_t familyAvailable = false, selectionAvailable = false;
    Long64_t candidates = 0, distinctEvents = 0, noS1 = 0, validTiming = 0;
    Long64_t invalidTiming = 0, entries = 0, invalidMetric = 0;
    Long64_t underflow = 0, overflow = 0, normalizationDenominator = 0;
    counts.Branch("family", &familyName);
    counts.Branch("selection", &selectionName);
    counts.Branch("cutValue", &cutValue, "cutValue/D");
    counts.Branch("cutUnit", &cutUnit);
    counts.Branch("familyAvailable", &familyAvailable, "familyAvailable/O");
    counts.Branch("selectionAvailable", &selectionAvailable, "selectionAvailable/O");
    counts.Branch("s1Group", &groupName);
    counts.Branch("metric", &metricName);
    counts.Branch("candidates", &candidates, "candidates/L");
    counts.Branch("distinctEvents", &distinctEvents, "distinctEvents/L");
    counts.Branch("noReconstructedS1Candidates", &noS1, "noReconstructedS1Candidates/L");
    counts.Branch("validTiming", &validTiming, "validTiming/L");
    counts.Branch("invalidTiming", &invalidTiming, "invalidTiming/L");
    counts.Branch("entries", &entries, "entries/L");
    counts.Branch("invalidMetric", &invalidMetric, "invalidMetric/L");
    counts.Branch("underflow", &underflow, "underflow/L");
    counts.Branch("overflow", &overflow, "overflow/L");
    counts.Branch("mean", &mean, "mean/D");
    counts.Branch("rms", &rms, "rms/D");
    counts.Branch("median", &median, "median/D");
    counts.Branch("normalizationDenominator", &normalizationDenominator,
                  "normalizationDenominator/L");
    availability.Branch("family", &familyName);
    availability.Branch("available", &familyAvailable, "available/O");
    availability.Branch("note", &familyNote);
    availability.Branch("referenceCandidates", &candidates, "referenceCandidates/L");
    availability.Branch("referenceEvents", &distinctEvents, "referenceEvents/L");

    csv << std::setprecision(17)
        << "family,selection,cut_value,cut_unit,family_available,selection_available,"
           "s1_group,metric,candidates,distinct_events,no_reconstructed_s1_candidates,"
           "valid_timing,invalid_timing,entries,invalid_metric,underflow,overflow,mean,rms,median,"
           "normalization_denominator\n";
    notes << std::setprecision(12)
          << "S234 timing metrics versus trkQual (diagnostic only)\n"
          << "Reference: valid, unambiguous merged S2/S3/S4 components: exactly one hit "
             "in each sector, finite positions, distinct S2/S4, and finite S3 residual; "
             "before the nominal 100 mm distance cut and before configured trkQual cuts.\n"
          << "S1 split: time-compatible means at least one reconstructed S1 time is within "
          << MAX_TIME_DIFF_S1 << " ns of BOTH candidate tMin and tMax; no PE threshold. "
             "No-time-compatible is response.timeCompatibleS1 == 0. Of that group, "
             "no reconstructed S1 is counted separately.\n"
          << "Metrics are S2/S3/S4 only: free-slope RMS requires time.valid; best fixed-speed "
             "RMS and deltaRMS require fixedSpeedValid; signed effective 1/beta requires "
             "time.valid. RMS/delta units are ns and inverse beta is dimensionless (assuming "
             "input time ns and positions mm).\n"
          << "Weighted family: " << result.families[0].note << '\n'
          << "Legacy family: " << result.families[1].note << '\n'
          << "Histogram ranges: free/fixed RMS [0,15] ns; delta RMS [-5,15] ns; "
             "signed effective 1/beta [-10,10]. Values outside ranges are preserved in "
             "ROOT under/overflow and reported in CSV/counts tree. Normalized histograms "
             "scale by normalization_denominator=all finite valid metric entries, including "
             "flows; empty groups are not divided. Unavailable selections use -1 counts "
             "and denominators. The no-cut reference remains available in both families, "
             "even when weighted cuts are unavailable.\n"
          << "Counts are candidates, not independent events; distinct event counts mean "
             "unique (run,subrun,event) tuples. Timing metrics are unweighted diagnostics, "
             "not calibrated chi-square or timing resolution. Cumulative selections are "
             "nested and correlated. Median summary graphs omit the no-cut reference because "
             "it has no finite cut value. valid_timing/invalid_timing classify the free fit; "
             "invalid_metric=candidates-entries records metric-specific invalid fits, including "
             "invalid fixed-speed fits for fixed-speed metrics.\n"
          << "Reference candidates=" << result.referenceCandidates
          << ", distinct events=" << result.referenceEvents << ".\n";

    gROOT->cd();
    for (std::size_t f = 0; f < result.families.size(); ++f) {
        auto& family = result.families[f];
        familyName = family.name;
        familyAvailable = family.available;
        familyNote = family.note;
        candidates = result.referenceCandidates;
        distinctEvents = result.referenceEvents;
        if (availability.Fill() < 0)
            throw std::runtime_error("Cannot fill S234 timing-quality availability tree");
        for (std::size_t s = 0; s < family.selections.size(); ++s) {
            auto& selection = family.selections[s];
            for (std::size_t g = 0; g < groupNames.size(); ++g) {
                auto& group = selection.groups[g];
                for (std::size_t m = 0; m < metrics.size(); ++m) {
                    if (!selection.available) continue;
                    std::ostringstream histName;
                    histName << "h_" << family.name << '_' << s << '_'
                             << groupNames[g] << '_' << metrics[m].name;
                    const std::string title = family.title + ", " + selection.label + ", " +
                        groupLabels[g] + ';' + metrics[m].title + " (" + metrics[m].unit +
                        ");Candidates/bin";
                    group.histograms[m] = std::make_unique<TH1D>(
                        histName.str().c_str(), title.c_str(), metrics[m].bins,
                        metrics[m].minimum, metrics[m].maximum);
                    group.histograms[m]->SetDirectory(nullptr);
                    group.histograms[m]->Sumw2();
                    group.histograms[m]->SetLineColor(groupColors[g]);
                    group.histograms[m]->SetLineStyle(groupStyles[g]);
                    group.histograms[m]->SetLineWidth(2);
                    for (const double value : group.values[m])
                        group.histograms[m]->Fill(value);
                    group.normalized[m] = std::unique_ptr<TH1D>(
                        static_cast<TH1D*>(group.histograms[m]->Clone(
                            (histName.str() + "_unitArea").c_str())));
                    group.normalized[m]->SetDirectory(nullptr);
                    group.normalized[m]->SetTitle(
                        (family.title + ", " + selection.label + ", " + groupLabels[g] +
                         ';' + metrics[m].title + " (" + metrics[m].unit +
                         ");Unit-area normalized candidates/bin").c_str());
                    group.normalized[m]->SetLineColor(groupColors[g]);
                    group.normalized[m]->SetLineStyle(groupStyles[g]);
                    group.normalized[m]->SetLineWidth(2);
                    if (!group.values[m].empty())
                        group.normalized[m]->Scale(1.0 / group.values[m].size());
                }
            }
        }
    }

    for (const auto& family : result.families) {
        familyName = family.name;
        familyAvailable = family.available;
        for (std::size_t s = 0; s < family.selections.size(); ++s) {
            const auto& selection = family.selections[s];
            selectionName = selection.name;
            cutValue = selection.cut;
            cutUnit = selection.unit;
            selectionAvailable = selection.available;
            for (std::size_t g = 0; g < groupNames.size(); ++g) {
                const auto& group = selection.groups[g];
                groupName = groupNames[g];
                candidates = selection.available ? group.candidates : -1;
                distinctEvents = selection.available ?
                    static_cast<Long64_t>(group.events.size()) : -1;
                noS1 = selection.available ? group.noReconstructedS1 : -1;
                validTiming = selection.available ? group.validTiming : -1;
                invalidTiming = selection.available ? group.invalidTiming : -1;
                for (std::size_t m = 0; m < metrics.size(); ++m) {
                    metricName = metrics[m].name;
                    entries = selection.available ? group.values[m].size() : -1;
                    normalizationDenominator = entries;
                    invalidMetric = selection.available ? candidates - entries : -1;
                    underflow = selection.available
                        ? static_cast<Long64_t>(group.histograms[m]->GetBinContent(0)) : -1;
                    overflow = selection.available
                        ? static_cast<Long64_t>(group.histograms[m]->GetBinContent(
                              group.histograms[m]->GetNbinsX() + 1)) : -1;
                    mean = rms = median = std::numeric_limits<double>::quiet_NaN();
                    if (selection.available && entries > 0) {
                        const auto& values = group.values[m];
                        mean = std::accumulate(values.begin(), values.end(), 0.0) / values.size();
                        double squares = 0.0;
                        for (const double value : values) squares += (value - mean) * (value - mean);
                        rms = std::sqrt(squares / values.size());
                        median = s234TimingMedian(values);
                    }
                    csv << family.name << ',' << selection.name << ',' << cutValue << ','
                        << cutUnit << ',' << family.available << ',' << selection.available
                        << ',' << groupName << ',' << metricName << ',' << candidates << ','
                        << distinctEvents << ',' << noS1 << ',' << validTiming << ','
                        << invalidTiming << ',' << entries << ',' << invalidMetric << ','
                        << underflow << ',' << overflow << ',' << mean << ',' << rms << ','
                        << median << ',' << normalizationDenominator << '\n';
                    notes << "family=" << familyName << " selection=" << selectionName
                        << " family_available=" << familyAvailable
                        << " selection_available=" << selectionAvailable
                        << " s1_group=" << groupName << " metric=" << metricName
                        << " candidates=" << candidates << " distinct_events=" << distinctEvents
                        << " no_reconstructed_s1=" << noS1 << " valid_timing=" << validTiming
                        << " invalid_timing=" << invalidTiming << " entries=" << entries
                        << " invalid_metric=" << invalidMetric << " underflow=" << underflow
                        << " overflow=" << overflow
                        << " normalization_denominator=" << normalizationDenominator << '\n';
                    if (counts.Fill() < 0)
                        throw std::runtime_error("Cannot fill S234 timing-quality counts");
                    if (selection.available &&
                        group.histograms[m]->GetEntries() != group.values[m].size())
                        throw std::runtime_error("S234 timing-quality histogram count mismatch");
                }
            }
        }
    }

    output.cd();
    if (counts.Write() <= 0 || availability.Write() <= 0)
        throw std::runtime_error("Cannot write S234 timing-quality count trees");
    for (const auto& family : result.families)
        for (const auto& selection : family.selections)
            if (selection.available)
                for (const auto& group : selection.groups)
                    for (std::size_t m = 0; m < metrics.size(); ++m)
                        if (group.histograms[m]->Write() <= 0 ||
                            group.normalized[m]->Write() <= 0)
                            throw std::runtime_error("Cannot write S234 timing-quality histogram");

    const auto makeLegend = [&](const S234TimingQualitySelection& selection,
                                std::size_t metric) {
        auto legend = std::make_unique<TLegend>(0.48, 0.68, 0.89, 0.89);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        for (std::size_t g = 0; g < groupNames.size(); ++g) {
            const auto& group = selection.groups[g];
            const std::string label = std::string(groupLabels[g]) + ": N=" +
                std::to_string(group.candidates) + ", events=" +
                std::to_string(group.events.size()) + ", entries=" +
                std::to_string(group.values[metric].size()) + ", invalid=" +
                std::to_string(group.candidates - group.values[metric].size()) +
                (group.values[metric].empty() ? " (EMPTY)" : "");
            legend->AddEntry(group.histograms[metric].get(), label.c_str(), "l");
        }
        return legend;
    };
    for (auto& family : result.families) {
        for (auto& selection : family.selections) {
            if (!selection.available) continue;
            for (std::size_t m = 0; m < metrics.size(); ++m) {
                auto legend = makeLegend(selection, m);
                TCanvas canvas(("cS234TimingQuality_" + family.name + "_" +
                                selection.name + "_" + metrics[m].name).c_str(), "", 1100, 900);
                canvas.Divide(1, 2);
                for (int normalized = 0; normalized < 2; ++normalized) {
                    canvas.cd(normalized + 1);
                    auto* first = normalized ? selection.groups[0].normalized[m].get() :
                                               selection.groups[0].histograms[m].get();
                    auto* second = normalized ? selection.groups[1].normalized[m].get() :
                                                selection.groups[1].histograms[m].get();
                    const double maximum = std::max(first->GetMaximum(), second->GetMaximum());
                    first->SetMinimum(0.0);
                    first->SetMaximum(maximum > 0 ? 1.2 * maximum : 1.0);
                    first->Draw("HIST");
                    second->Draw("HIST SAME");
                    legend->Draw();
                }
                canvas.SaveAs(plotPath("S234_timingQuality_" + family.name + "_" +
                    selection.name + "_" + metrics[m].name + ".pdf").c_str());
            }
        }
    }

    for (std::size_t f = 0; f < result.families.size(); ++f) {
        const auto& family = result.families[f];
        for (std::size_t m = 0; m < metrics.size(); ++m) {
            for (int normalized = 0; normalized < 2; ++normalized) {
                double maxValue = 0.0;
                for (const auto& selection : family.selections) {
                    if (!selection.available) continue;
                    for (const auto& group : selection.groups) {
                        const auto* hist = normalized ? group.normalized[m].get() :
                                                       group.histograms[m].get();
                        maxValue = std::max(maxValue, hist->GetMaximum());
                    }
                }
                const double maximum = maxValue > 0 ? maxValue * 1.2 : 1.0;
                std::vector<std::unique_ptr<TLegend>> panelLegends;
                for (const auto& selection : family.selections) {
                    if (!selection.available) continue;
                    auto legend = std::make_unique<TLegend>(0.50, 0.74, 0.90, 0.90);
                    legend->SetBorderSize(0);
                    legend->SetFillStyle(0);
                    for (std::size_t g = 0; g < groupNames.size(); ++g) {
                        const auto& group = selection.groups[g];
                        const auto* hist = normalized ? group.normalized[m].get() :
                                                       group.histograms[m].get();
                        const std::string label = std::string(groupLabels[g]) + ": N=" +
                            std::to_string(group.candidates) + ", events=" +
                            std::to_string(group.events.size()) + ", entries=" +
                            std::to_string(group.values[m].size()) + ", invalid=" +
                            std::to_string(group.candidates - group.values[m].size()) +
                            (group.values[m].empty() ? " (EMPTY)" : "");
                        legend->AddEntry(hist, label.c_str(), "l");
                    }
                    panelLegends.push_back(std::move(legend));
                }
                TCanvas canvas(("cS234TimingQualityPanels_" + family.name + "_" +
                    metrics[m].name + (normalized ? "_unitArea" : "_raw")).c_str(), "", 1800, 1200);
                const int columns = 4;
                const int rows = static_cast<int>((family.selections.size() + columns - 1) / columns);
                canvas.Divide(columns, rows);
                std::size_t panel = 0;
                for (const auto& selection : family.selections) {
                    if (!selection.available) continue;
                    canvas.cd(++panel);
                    for (const auto& group : selection.groups) {
                        auto* hist = normalized ? group.normalized[m].get() :
                                                  group.histograms[m].get();
                        hist->SetMaximum(maximum);
                        hist->SetMinimum(0.0);
                    }
                    auto* first = normalized ? selection.groups[0].normalized[m].get() :
                                               selection.groups[0].histograms[m].get();
                    auto* second = normalized ? selection.groups[1].normalized[m].get() :
                                                selection.groups[1].histograms[m].get();
                    first->Draw("HIST");
                    second->Draw("HIST SAME");
                    panelLegends[panel - 1]->Draw();
                }
                canvas.SaveAs(plotPath("S234_timingQuality_" + family.name + "_" +
                    metrics[m].name + (normalized ? "_unitArea" : "_raw") +
                    "_multipanel.pdf").c_str());
            }

            for (int normalized = 0; normalized < 2; ++normalized) {
                TLegend overlayLegend(0.58, 0.55, 0.89, 0.89);
                overlayLegend.SetBorderSize(0);
                overlayLegend.SetFillStyle(0);
                overlayLegend.SetNColumns(2);
                for (std::size_t s = 0; s < family.selections.size(); ++s) {
                    const auto& selection = family.selections[s];
                    if (!selection.available) continue;
                    const int color = selectionColors[s % selectionColors.size()];
                    for (std::size_t g = 0; g < groupNames.size(); ++g) {
                        auto* hist = normalized ? selection.groups[g].normalized[m].get() :
                                                  selection.groups[g].histograms[m].get();
                        hist->SetLineColor(color);
                        hist->SetLineStyle(groupStyles[g]);
                        const std::string label = selection.label + " / " + groupLabels[g] +
                            ": N=" + std::to_string(selection.groups[g].candidates) +
                            ", events=" + std::to_string(selection.groups[g].events.size()) +
                            ", entries=" + std::to_string(selection.groups[g].values[m].size()) +
                            ", invalid=" + std::to_string(selection.groups[g].candidates -
                                                            selection.groups[g].values[m].size()) +
                            (selection.groups[g].values[m].empty() ? " (EMPTY)" : "");
                        overlayLegend.AddEntry(hist, label.c_str(), "l");
                    }
                }
                TCanvas overlay(("cS234TimingQualityOverlay_" + family.name + "_" +
                                 metrics[m].name + (normalized ? "_unitArea" : "_raw")).c_str(),
                                "", 1400, 900);
                bool firstDraw = true;
                for (std::size_t s = 0; s < family.selections.size(); ++s) {
                    const auto& selection = family.selections[s];
                    if (!selection.available) continue;
                    const int color = selectionColors[s % selectionColors.size()];
                    for (std::size_t g = 0; g < groupNames.size(); ++g) {
                        auto* hist = normalized ? selection.groups[g].normalized[m].get() :
                                                  selection.groups[g].histograms[m].get();
                        hist->SetLineColor(color);
                        hist->SetLineStyle(groupStyles[g]);
                        hist->SetMinimum(0.0);
                        if (firstDraw) {
                            hist->Draw("HIST");
                            firstDraw = false;
                        } else {
                            hist->Draw("HIST SAME");
                        }
                    }
                }
                overlayLegend.Draw();
                overlay.SaveAs(plotPath("S234_timingQuality_" + family.name + "_" +
                    metrics[m].name + (normalized ? "_allSelections_unitArea.pdf" :
                                                   "_allSelections_raw.pdf")).c_str());
            }

            TGraph medianGraphs[2];
            output.cd();
            for (std::size_t g = 0; g < groupNames.size(); ++g) {
                medianGraphs[g].SetName(("median_" + family.name + "_" +
                    metrics[m].name + "_" + groupNames[g]).c_str());
                medianGraphs[g].SetTitle((family.title + " median " + metrics[m].title +
                    " vs trkQual cut;trkQual cut (" + family.unit + ");Median " +
                    metrics[m].title + " (" + metrics[m].unit + ")").c_str());
                medianGraphs[g].SetLineColor(groupColors[g]);
                medianGraphs[g].SetMarkerColor(groupColors[g]);
                medianGraphs[g].SetLineStyle(groupStyles[g]);
                medianGraphs[g].SetMarkerStyle(20 + g);
                for (const auto& selection : family.selections) {
                    if (!selection.available || !std::isfinite(selection.cut) ||
                        selection.groups[g].values[m].empty()) continue;
                    medianGraphs[g].SetPoint(medianGraphs[g].GetN(), selection.cut,
                        s234TimingMedian(selection.groups[g].values[m]));
                }
                if (medianGraphs[g].Write() <= 0)
                    throw std::runtime_error("Cannot write S234 timing-quality median graph");
            }
            TLegend medianLegend(0.58, 0.72, 0.89, 0.89);
            medianLegend.SetBorderSize(0);
            medianLegend.SetFillStyle(0);
            for (std::size_t g = 0; g < groupNames.size(); ++g)
                medianLegend.AddEntry(&medianGraphs[g], groupLabels[g], "lp");
            TCanvas medians(("cS234TimingQualityMedian_" + family.name + "_" +
                             metrics[m].name).c_str(), "", 1100, 800);
            if (family.name == "weighted_spatial_chi2_ndof") medians.SetLogx();
            bool haveMedian = false;
            for (auto& graph : medianGraphs) {
                if (graph.GetN() > 0) {
                    graph.Draw(haveMedian ? "LP SAME" : "ALP");
                    haveMedian = true;
                }
            }
            if (haveMedian) medianLegend.Draw();
            medians.SaveAs(plotPath("S234_timingQuality_" + family.name + "_" +
                metrics[m].name + "_medianVsCut.pdf").c_str());
        }
    }

    csv.close();
    notes.close();
    if (!csv || !notes) throw std::runtime_error("Cannot write S234 timing-quality summaries");
    counts.SetDirectory(nullptr);
    availability.SetDirectory(nullptr);
    output.Close();
    gROOT->cd();
}



// ==========================
// MAIN
// ==========================
static void mergeResponseCounts(ResponseCounts& target, const ResponseCounts& source)
{
    target.totalCandidates += source.totalCandidates;
    const auto add = [](Counts& a, const Counts& b) {
        for (int i = 0; i < N_KEYS; ++i) a[i] += b[i];
    };
    add(target.passCombined, source.passCombined);
    add(target.passSide0, source.passSide0);
    add(target.passSide1, source.passSide1);
    add(target.failCombined, source.failCombined);
    add(target.failSide0, source.failSide0);
    add(target.failSide1, source.failSide1);
    for (int side = 0; side < 3; ++side) {
        add(target.passAtLeastOne[side], source.passAtLeastOne[side]);
        for (int layer = 0; layer < N_LAYERS; ++layer)
            add(target.passLayer[layer][side], source.passLayer[layer][side]);
    }
}

static std::array<AnalysisMode*, 4> combinationModes()
{
    return {&modeS23All, &modeS234All, &modeS234AllNominal, &modeS234Merged};
}

static void aggregateCombinations()
{
    const auto modes = combinationModes();
    std::array<long long, 4> eventTotals{};
    for (const auto& slot : combinationSlots) {
        for (std::size_t i = 0; i < modes.size(); ++i) {
            if ((i == 0 && !DO_S23) || (i != 0 && !DO_S234)) continue;
            mergeResponseCounts(*modes[i], slot.responses[i]);
            for (int bin = 0; bin <= 20; ++bin) {
                // Weighted Fill preserves event counts, including zero/overflow.
                if (slot.multiplicity[i][bin])
                    modes[i]->tracksPerEvent->Fill(bin, slot.multiplicity[i][bin]);
                eventTotals[i] += slot.multiplicity[i][bin];
            }
        }
    }
    for (std::size_t i = 0; i < modes.size(); ++i) {
        if (modes[i]->tracksPerEvent) modes[i]->tracksPerEvent->SetEntries(eventTotals[i]);
    }
}

static void copyNoTrackQualityBaselines()
{
    static_cast<ResponseCounts&>(modeS234NoTrkQual) = modeS234Merged;
    static_cast<ResponseCounts&>(modeS234AllNoTrkQual) = modeS234All;
    modeS234NoTrkQual.provenance =
        "noTrkQual; merged connected components, including ambiguous components; "
        "no geometry, fit, or quality requirement; ambiguous retained=" +
        std::to_string(modeS234TrkQual.ambiguousMergedComponents);
    modeS234AllNoTrkQual.provenance =
        "noTrkQual; every time-compatible S2/S3/S4 tuple counted independently; "
        "no geometry, fit, or quality requirement";
    const std::string quality = trackQualityPolicyDescription();
    modeS234TrkQual.provenance =
        "trkQual; valid finite, nondegenerate, unambiguous merged component; ambiguous "
        "excluded=" + std::to_string(modeS234TrkQual.ambiguousMergedComponents) + "; " + quality;
    modeS234AllTrkQual.provenance =
        "trkQual; valid finite, nondegenerate geometry evaluated per time-compatible tuple; " +
        quality;
    modeS234NoTrkQual.ambiguousMergedComponents =
        modeS234TrkQual.ambiguousMergedComponents;
    modeS234NoTrkQual.retentionBaseline = modeS234NoTrkQual.totalCandidates;
    modeS234AllNoTrkQual.retentionBaseline = modeS234AllNoTrkQual.totalCandidates;
    modeS234TrkQual.retentionBaseline = modeS234NoTrkQual.totalCandidates;
    modeS234AllTrkQual.retentionBaseline = modeS234AllNoTrkQual.totalCandidates;
}

static void writeS1234Multiplicity()
{
    S1234Multiplicity totals;
    for (const auto& slot : combinationSlots) {
        for (int family = 0; family < 2; ++family)
            for (int mode = 0; mode < 2; ++mode)
                for (int bin = 0; bin <= 20; ++bin)
                    totals.bins[family][mode][bin] += slot.s1234.bins[family][mode][bin];
        totals.events.insert(totals.events.end(), slot.s1234.events.begin(),
                             slot.s1234.events.end());
    }
    std::sort(totals.events.begin(), totals.events.end(), [](const auto& a, const auto& b) {
        return std::tie(a.run, a.subrun, a.event, a.counts) <
               std::tie(b.run, b.subrun, b.event, b.counts);
    });
    for (int family = 0; family < 2; ++family) {
        const std::string tag = family == 0 ? "S1234_noTrkQual" : "S1234_trkQual";
        const std::string stem = plotPath(tag + "_multiplicity");
        TFile output((stem + ".root").c_str(), "RECREATE");
        std::ofstream csv(stem + ".csv"), eventsCSV(stem + "_events.csv"),
                      notes(stem + ".txt");
        if (output.IsZombie() || !csv || !eventsCSV || !notes)
            throw std::runtime_error("Cannot open " + stem);
        TH1D all("allCombinations", (tag + ";S1234 multiplicity;Events").c_str(),
                 20, -0.5, 19.5);
        TH1D unique("uniqueComponents", (tag + ";S1234 multiplicity;Events").c_str(),
                    20, -0.5, 19.5);
        all.SetDirectory(nullptr);
        unique.SetDirectory(nullptr);
        TTree binTree("binCounts", "Exact integer event counts including zero and overflow");
        TTree eventTree("eventCounts", "All input event multiplicities, including zero");
        binTree.SetDirectory(nullptr);
        eventTree.SetDirectory(nullptr);
        std::string mode;
        Int_t bin = 0, multiplicity = 0;
        Bool_t overflow = false;
        Long64_t count = 0;
        binTree.Branch("mode", &mode);
        binTree.Branch("bin", &bin, "bin/I");
        binTree.Branch("multiplicity", &multiplicity, "multiplicity/I");
        binTree.Branch("overflow", &overflow, "overflow/O");
        binTree.Branch("events", &count, "events/L");
        csv << "mode,bin,multiplicity,overflow,events\n";
        for (int m = 0; m < 2; ++m) {
            mode = m == 0 ? "allCombinations" : "uniqueComponents";
            auto& hist = m == 0 ? all : unique;
            for (multiplicity = 0; multiplicity <= 20; ++multiplicity) {
                bin = multiplicity + 1;
                overflow = multiplicity == 20;
                count = totals.bins[family][m][multiplicity];
                hist.SetBinContent(bin, count);
                hist.SetBinError(bin, std::sqrt(static_cast<double>(count)));
                csv << mode << ',' << bin << ',' << multiplicity << ','
                    << static_cast<int>(overflow) << ',' << count << '\n';
                if (binTree.Fill() < 0) throw std::runtime_error("Cannot fill S1234 bins");
            }
            hist.SetEntries(totals.events.size());
        }
        Int_t run = 0, subrun = 0, event = 0;
        Long64_t raw = 0, merged = 0, delta = 0;
        eventTree.Branch("run", &run, "run/I");
        eventTree.Branch("subrun", &subrun, "subrun/I");
        eventTree.Branch("event", &event, "event/I");
        eventTree.Branch("allCombinations", &raw, "allCombinations/L");
        eventTree.Branch("uniqueComponents", &merged, "uniqueComponents/L");
        eventTree.Branch("allMinusUnique", &delta, "allMinusUnique/L");
        eventsCSV << "run,subrun,event,allCombinations,uniqueComponents,allMinusUnique\n";
        for (const auto& row : totals.events) {
            run = row.run; subrun = row.subrun; event = row.event;
            raw = row.counts[family][0]; merged = row.counts[family][1];
            delta = raw - merged;
            eventsCSV << run << ',' << subrun << ',' << event << ','
                      << raw << ',' << merged << ',' << delta << '\n';
            if (eventTree.Fill() < 0) throw std::runtime_error("Cannot fill S1234 events");
        }
        notes << tag << ": all = distinct (S1,S2,S3,S4) index tuples; unique = connected "
                 "components, not independent physical-track truth and not S1 veto denominators.\n"
                 "Each finite S1 time must be within " << MAX_TIME_DIFF_S1
              << " of BOTH S234 tuple time endpoints, inclusive; no S1 PE threshold.\n"
                 "Components join on shared corresponding-sector index OR corresponding-sector "
                 "time separation <= " << MAX_TIME_DIFF_S234
              << ", transitively across all four sectors; every raw tuple belongs to one component.\n"
              << (family == 0 ? "No geometry or track-quality cut.\n" :
                  "Configured track-quality predicate filters underlying S234 tuples BEFORE "
                  "S1 association and merging. " + trackQualityPolicyDescription() + "\n")
              << "Histogram bins show 0..19; ROOT overflow and CSV multiplicity=20 contain >=20. "
                 "Event rows include every input event, including zero counts.\n";
        TLegend legend(0.45, 0.49, 0.89, 0.62);
        TCanvas canvas((tag + "_multiplicityCanvas").c_str(), "", 1200, 800);
        all.SetStats(false);
        unique.SetStats(false);
        all.SetLineColor(kBlue + 1);
        unique.SetLineColor(kRed + 1);
        all.SetLineWidth(2); unique.SetLineWidth(2);
        all.SetMaximum(std::max(1.0, 1.2 * std::max(all.GetMaximum(), unique.GetMaximum())));
        all.Draw("HIST");
        unique.Draw("HIST SAME");
        legend.AddEntry(&all, ("All tuples (overflow: " +
            std::to_string(totals.bins[family][0][20]) + ")").c_str(), "l");
        legend.AddEntry(&unique, ("Unique components (overflow: " +
            std::to_string(totals.bins[family][1][20]) + ")").c_str(), "l");
        legend.SetBorderSize(0);
        legend.Draw();
        std::vector<std::string> plotPolicy{
            "No S1 PE threshold; finite S1 within 50 of BOTH S234 time endpoints, inclusive",
            "Unique = shared-index OR corresponding-sector time #leq 25 connected components",
            "Components are NOT independent track truth or S1 veto-efficiency denominators"};
        if (family == 0) {
            plotPolicy.push_back("noTrkQual: no geometry, fit, or track-quality cut");
        } else {
            const auto cut = [](const std::optional<double>& value) {
                return value ? "#leq " + format5(*value) : std::string("off");
            };
            const std::string distance = selectionOptions.distanceMM
                ? cut(selectionOptions.distanceMM) + " mm"
                : hasExplicitTrackQualityCuts() ? "off" : "#leq 100 mm (default)";
            plotPolicy.push_back(
                "trkQual: filter S234 tuples BEFORE S1 association and merging; valid geometry required");
            plotPolicy.push_back("Distance " + distance + "; free RMS " +
                cut(selectionOptions.freeRMS) + "; delta RMS " + cut(selectionOptions.deltaRMS));
            plotPolicy.push_back("Weighted #chi^{2}/ndof " +
                cut(selectionOptions.spatialChi2NDoF) +
                (selectionOptions.spatialChi2NDoF ? "; all three explicit long axes required" : ""));
        }
        plotNotes(plotPolicy);
        canvas.Print((stem + ".pdf").c_str());
        output.cd();
        if (all.Write() <= 0 || unique.Write() <= 0 ||
            binTree.Write() <= 0 || eventTree.Write() <= 0)
            throw std::runtime_error("Cannot write " + stem);
        csv.close(); eventsCSV.close(); notes.close();
        if (!csv || !eventsCSV || !notes)
            throw std::runtime_error("Cannot write S1234 text outputs");
        output.Close();
        gROOT->cd();
    }
}

static void writeDenominatorComparison()
{
    const std::string stem = plotPath("combinationComparison");
    std::ofstream csv(stem + ".csv"), summary(stem + ".txt");
    TFile output((stem + ".root").c_str(), "RECREATE");
    if (!csv || !summary || output.IsZombie())
        throw std::runtime_error("Cannot open denominator comparison outputs");
    TTree tree("denominatorComparison", "Sparse mismatching events, independent of S1 and debug flags");
    tree.SetDirectory(nullptr);
    std::string analysis, policy;
    Int_t run = 0, subrun = 0, event = 0;
    Long64_t raw = 0, merged = 0, unique = 0, matched = 0;
    Long64_t rawMinusMerged = 0, mergedMinusUnique = 0, matchedMinusUnique = 0;
    tree.Branch("run", &run);
    tree.Branch("subrun", &subrun);
    tree.Branch("event", &event);
    tree.Branch("analysis", &analysis);
    tree.Branch("policy", &policy);
    tree.Branch("allCombinations", &raw);
    tree.Branch("mergedComponents", &merged);
    tree.Branch("finalUnique", &unique);
    tree.Branch("matchedAllCombinations", &matched);
    tree.Branch("rawMinusMerged", &rawMinusMerged);
    tree.Branch("mergedMinusUnique", &mergedMinusUnique);
    tree.Branch("matchedMinusUnique", &matchedMinusUnique);
    const char* columns = "analysis,policy,raw_all,merged_components,final_unique,matched_all,"
                          "raw_minus_merged,merged_minus_unique,matched_minus_unique";
    csv << "run,subrun,event," << columns << '\n';
    std::vector<DenominatorEvent> rows;
    std::array<DenominatorStages, 2> totals{}, deltaSums{};
    std::array<long long, 2> events{}, mismatches{}, rawMismatch{}, nominalMismatch{};
    for (auto& slot : combinationSlots) {
        for (int a = 0; a < 2; ++a) {
            totals[a].add(slot.totals[a]);
            events[a] += slot.events[a];
            mismatches[a] += slot.mismatches[a];
            rawMismatch[a] += slot.rawMergedMismatches[a];
            nominalMismatch[a] += slot.matchedUniqueMismatches[a];
        }
        rows.insert(rows.end(), slot.differences.begin(), slot.differences.end());
        std::vector<DenominatorEvent>().swap(slot.differences);
    }
    std::sort(rows.begin(), rows.end(), [](const auto& a, const auto& b) {
        return std::tie(a.run, a.subrun, a.event, a.analysis, a.counts.raw, a.counts.merged,
                        a.counts.unique, a.counts.matched) <
               std::tie(b.run, b.subrun, b.event, b.analysis, b.counts.raw, b.counts.merged,
                        b.counts.unique, b.counts.matched);
    });
    const auto load = [&](int a, const DenominatorStages& counts) {
        analysis = a == 0 ? "S23" : "S234";
        policy = a == 0 ? "time_only" : "time_only_and_valid_distance_le100";
        raw = counts.raw; merged = counts.merged;
        unique = counts.unique; matched = counts.matched;
        rawMinusMerged = raw - merged;
        mergedMinusUnique = merged - unique;
        matchedMinusUnique = matched - unique;
    };
    const auto writeCounts = [&](std::ostream& stream) {
        stream << analysis << ',' << policy << ',' << raw << ',' << merged << ','
               << unique << ',' << matched << ',' << rawMinusMerged << ','
               << mergedMinusUnique << ',' << matchedMinusUnique;
    };
    for (const auto& row : rows) {
        run = row.run; subrun = row.subrun; event = row.event;
        load(row.analysis, row.counts);
        if (tree.Fill() < 0) throw std::runtime_error("Cannot fill denominatorComparison");
        csv << run << ',' << subrun << ',' << event << ',';
        writeCounts(csv);
        csv << '\n';
        deltaSums[row.analysis].raw += rawMinusMerged;
        deltaSums[row.analysis].merged += mergedMinusUnique;
        deltaSums[row.analysis].matched += matchedMinusUnique;
        std::cout << "Denominator mismatch RUN " << run << ", SUBRUN " << subrun
                  << ", EVENT " << event << " [" << analysis << "]: all=" << raw
                  << ", merged=" << merged << ", final unique=" << unique
                  << ", matched all=" << matched << '\n';
    }
    TTree sums("denominatorTotals", "All-event sums, including omitted equal-count events");
    sums.SetDirectory(nullptr);
    Long64_t eventCount = 0, mismatchCount = 0, rawMismatchCount = 0, nominalMismatchCount = 0;
    sums.Branch("analysis", &analysis);
    sums.Branch("policy", &policy);
    sums.Branch("events", &eventCount);
    sums.Branch("mismatchingEvents", &mismatchCount);
    sums.Branch("rawMergedMismatchingEvents", &rawMismatchCount);
    sums.Branch("matchedUniqueMismatchingEvents", &nominalMismatchCount);
    sums.Branch("allCombinations", &raw);
    sums.Branch("mergedComponents", &merged);
    sums.Branch("finalUnique", &unique);
    sums.Branch("matchedAllCombinations", &matched);
    sums.Branch("rawMinusMerged", &rawMinusMerged);
    sums.Branch("mergedMinusUnique", &mergedMinusUnique);
    sums.Branch("matchedMinusUnique", &matchedMinusUnique);
    std::ofstream totalsCSV(stem + "_totals.csv");
    if (!totalsCSV) throw std::runtime_error("Cannot open denominator totals CSV");
    totalsCSV << "events,mismatching_events,raw_merged_mismatching_events,"
                 "matched_unique_mismatching_events," << columns << '\n';
    summary << "Unique means connected merged components, NOT at most one candidate/event.\n"
               "Raw/time-only comparison: tuple counting versus transitive shared-index OR "
               "corresponding-sector close-time components, no quality cuts on either.\n"
               "S23 accepts all components: final_unique=merged_components and matched_all=raw_all "
               "(no extra quality stage). S234 final unique additionally rejects ambiguous "
               "components, invalid coordinates/degenerate S2-S4 lines and distance >100 mm.\n"
               "S234 matched all: each tuple tested for the same valid distance <=100 mm; "
               "ambiguity rejection applies only to merged components. Thus nominal differences "
               "are not solely deduplication. Raw all never requires geometry/fit validity.\n"
               "S1 never defines a denominator. Counts below require running the input analysis.\n";
    std::cout << "Denominator policies: time-only all tuples versus connected merged components; "
                 "S23 final unique=merged and matched all=raw (no extra quality cuts). "
                 "S234 final unique also requires unambiguity "
                 "and valid distance <=100 mm; nominal all applies the same distance per tuple "
                 "without component ambiguity rejection. Nominal differences are not only merging.\n";
    for (int a = 0; a < 2; ++a) {
        if ((a == 0 && !DO_S23) || (a == 1 && !DO_S234)) continue;
        load(a, totals[a]);
        const auto& all = a == 0 ? modeS23All : modeS234All;
        const auto& finalMode = a == 0 ? modeS23 : modeS234;
        const auto& mergedMode = a == 0 ? modeS23 : modeS234Merged;
        const auto& matchedMode = a == 0 ? modeS23All : modeS234AllNominal;
        if (raw != all.totalCandidates || unique != finalMode.totalCandidates ||
            merged != mergedMode.totalCandidates || matched != matchedMode.totalCandidates ||
            rawMinusMerged != deltaSums[a].raw ||
            mergedMinusUnique != deltaSums[a].merged ||
            matchedMinusUnique != deltaSums[a].matched)
            throw std::runtime_error("Event and aggregate denominator accounting disagrees");
        eventCount = events[a]; mismatchCount = mismatches[a];
        rawMismatchCount = rawMismatch[a]; nominalMismatchCount = nominalMismatch[a];
        if (sums.Fill() < 0) throw std::runtime_error("Cannot fill denominatorTotals");
        totalsCSV << eventCount << ',' << mismatchCount << ',' << rawMismatchCount << ','
                  << nominalMismatchCount << ',';
        writeCounts(totalsCSV);
        totalsCSV << '\n';
        std::ostringstream text;
        text << analysis << ": events=" << eventCount << ", any-stage mismatches=" << mismatchCount
             << "; raw all=" << raw << ", merged=" << merged << ", final unique=" << unique
             << ", matched all=" << matched << "; raw-minus-merged=" << rawMinusMerged
             << " (" << rawMismatchCount << " events), merged-minus-final=" << mergedMinusUnique
             << ", matched-minus-final=" << matchedMinusUnique << " (" << nominalMismatchCount
             << " events)\n";
        summary << text.str();
        std::cout << text.str();
    }
    output.cd();
    if (tree.Write() <= 0 || sums.Write() <= 0)
        throw std::runtime_error("Cannot write denominator comparison trees");
    csv.close();
    totalsCSV.close();
    summary.close();
    if (!csv || !totalsCSV || !summary)
        throw std::runtime_error("Cannot write denominator comparison text outputs");
    output.Close();
    gROOT->cd();
    combinationSlots.clear();
}

static void writeCombinationOverlay(const AnalysisMode& unique, const AnalysisMode& all,
                                    const std::string& tag, const std::string& policy)
{
    const std::string stem = plotPath(tag + "_combinationComparison");
    TFile output((stem + ".root").c_str(), "RECREATE");
    std::ofstream csv(stem + ".csv");
    if (output.IsZombie() || !csv) throw std::runtime_error("Cannot open " + stem);
    csv << "mode,policy,side,pe_threshold,total,passes,failures,efficiency,efficiency_lower,"
           "efficiency_upper,total_input_events,events_with_candidates\n"
        << std::setprecision(17);
    TTree counts("comparisonResponse", "Plotted integer counts and pointwise CP efficiency intervals");
    counts.SetDirectory(nullptr);
    std::string modeName, policyName = policy, sideName;
    Int_t threshold = 0;
    Long64_t denominator = 0, passes = 0, failures = 0;
    Long64_t totalInputEvents = 0, eventsWithCandidates = 0;
    Double_t efficiencyValue = 0, lower = 0, upper = 0;
    counts.Branch("mode", &modeName);
    counts.Branch("policy", &policyName);
    counts.Branch("side", &sideName);
    counts.Branch("peThreshold", &threshold);
    counts.Branch("total", &denominator);
    counts.Branch("passes", &passes);
    counts.Branch("failures", &failures);
    counts.Branch("totalInputEvents", &totalInputEvents, "totalInputEvents/L");
    counts.Branch("eventsWithCandidates", &eventsWithCandidates, "eventsWithCandidates/L");
    counts.Branch("efficiency", &efficiencyValue);
    counts.Branch("efficiencyLower", &lower);
    counts.Branch("efficiencyUpper", &upper);
    std::array<std::array<TGraphAsymmErrors, 2>, 3> graphs;
    // Primitives outlive the canvas, which must be destroyed first.
    for (int side = 0; side < 3; ++side) {
        TLegend legend;
        TCanvas canvas((tag + "_comparison_" + RESPONSE_SIDE_NAMES[side]).c_str(),
                       "", 1200, 800);
        auto& frame = *gPad->DrawFrame(MIN_PE_THRESHOLD, 0, MAX_PE_THRESHOLD, 1.05);
        frame.SetTitle((tag + ": S1 response for S2/S3/S4 candidates, " +
                        RESPONSE_SIDE_NAMES[side] +
                        ";S1 PE threshold (PE);Efficiency (" +
                        atLeastLabel(MIN_LAYERS) + ")").c_str());
        legend.SetX1NDC(0.12); legend.SetX2NDC(0.89);
        legend.SetY1NDC(0.72); legend.SetY2NDC(0.89);
        legend.SetTextSize(0.025); legend.SetBorderSize(0); legend.SetFillStyle(0);
        for (int m = 0; m < 2; ++m) {
            const auto& mode = m == 0 ? unique : all;
            const Counts& pass = side == 0 ? mode.passCombined :
                                 side == 1 ? mode.passSide0 : mode.passSide1;
            auto& graph = graphs[side][m];
            modeName = mode.prefix;
            sideName = RESPONSE_SIDE_NAMES[side];
            totalInputEvents = modeTotalInputEvents(mode);
            eventsWithCandidates = modeSelectedEvents(mode);
            for (int i = 0; i < N_KEYS; ++i) {
                const auto point = inefficiencyPoint(mode.totalCandidates, pass[i]);
                threshold = keyList[i]; denominator = mode.totalCandidates;
                passes = point.passes; failures = point.failures;
                efficiencyValue = point.efficiency;
                lower = 1.0 - point.upper; upper = 1.0 - point.lower;
                if (counts.Fill() < 0) throw std::runtime_error("Cannot fill comparisonResponse");
                csv << mode.prefix << ',' << policy << ',' << RESPONSE_SIDE_NAMES[side]
                    << ',' << keyList[i] << ',' << mode.totalCandidates << ',' << point.passes
                    << ',' << point.failures << ',' << point.efficiency << ','
                    << 1.0 - point.upper << ',' << 1.0 - point.lower << ','
                    << totalInputEvents << ',' << eventsWithCandidates << '\n';
                if (mode.totalCandidates <= 0) continue;
                const int p = graph.GetN();
                graph.SetPoint(p, keyList[i], point.efficiency);
                graph.SetPointError(p, 0, 0, point.upper - point.inefficiency,
                                    point.inefficiency - point.lower);
            }
            graph.SetName((mode.prefix + "_" + RESPONSE_SIDE_NAMES[side]).c_str());
            graph.SetLineColor(m == 0 ? kBlue : kRed);
            graph.SetMarkerColor(m == 0 ? kBlue : kRed);
            graph.SetMarkerStyle(m == 0 ? 20 : 24);
            graph.Draw("LP SAME");
            std::string label;
            if (mode.provenance.empty()) {
                label = count8Label(mode.prefix, pass, mode.totalCandidates);
            } else {
                const int at8 = annotation8Index();
                label = mode.prefix + ": P/F/D = " +
                    (at8 >= 0 ? std::to_string(pass[at8]) : "NA") + "/" +
                    (at8 >= 0 ? std::to_string(mode.totalCandidates - pass[at8]) : "NA") +
                    "/" + std::to_string(mode.totalCandidates);
            }
            legend.AddEntry(&graph, label.c_str(), "lep");
            output.cd();
            if (graph.Write() <= 0) throw std::runtime_error("Cannot write comparison graph");
        }
        legend.Draw();
        TLatex text;
        text.SetNDC(); text.SetTextSize(0.025);
        std::istringstream policyWords(policy);
        std::string policyLine, policyWord;
        double policyY = 0.67;
        while (policyWords >> policyWord) {
            if (!policyLine.empty() && policyLine.size() + policyWord.size() + 1 > 100) {
                text.DrawLatex(0.12, policyY, policyLine.c_str());
                policyY -= 0.035;
                policyLine.clear();
            }
            if (!policyLine.empty()) policyLine += ' ';
            policyLine += policyWord;
        }
        if (!policyLine.empty()) text.DrawLatex(0.12, policyY, policyLine.c_str());
        const double eventY = policyY - 0.04;
        text.DrawLatex(0.12, eventY, ("unique components: " +
                       std::to_string(unique.totalCandidates) + " candidates in " +
                       std::to_string(modeSelectedEvents(unique)) + "/" +
                       std::to_string(modeTotalInputEvents(unique)) + " events").c_str());
        text.DrawLatex(0.12, eventY - 0.04, ("all tuples: " +
                       std::to_string(all.totalCandidates) + " candidates in " +
                       std::to_string(modeSelectedEvents(all)) + "/" +
                       std::to_string(modeTotalInputEvents(all)) + " events").c_str());
        text.DrawLatex(0.12, eventY - 0.08, ("#DeltaD (all - components) = " +
                       std::to_string(all.totalCandidates - unique.totalCandidates)).c_str());
        const double uniqueRetention = unique.retentionBaseline > 0
            ? static_cast<double>(unique.totalCandidates) / unique.retentionBaseline
            : std::numeric_limits<double>::quiet_NaN();
        const double allRetention = all.retentionBaseline > 0
            ? static_cast<double>(all.totalCandidates) / all.retentionBaseline
            : std::numeric_limits<double>::quiet_NaN();
        text.DrawLatex(0.12, eventY - 0.12,
                       ("unique retention vs noTrkQual = " +
                       format5(uniqueRetention)).c_str());
        text.DrawLatex(0.12, eventY - 0.16,
                       ("all-tuples retention vs noTrkQual = " +
                       format5(allRetention)).c_str());
        canvas.SaveAs((stem + "_" + RESPONSE_SIDE_NAMES[side] + ".pdf").c_str());
    }
    output.cd();
    if (counts.Write() <= 0) throw std::runtime_error("Cannot write comparisonResponse");
    csv.close();
    if (!csv) throw std::runtime_error("Cannot write " + stem + ".csv");
    output.Close();
    gROOT->cd();
}

// Define EFFICIENCY_V5_NO_MAIN to include this file in synthetic tests.
#ifndef EFFICIENCY_V5_NO_MAIN
int main(int argc, char** argv)
{
    try {
        if (!parseArguments(argc, argv)) return 0;

        gROOT->SetBatch(true);

        // Histograms must not belong to a debug output file.
        TH1::AddDirectory(false);

        initializeThresholds();

        std::filesystem::create_directories(selectionOptions.outputDir);

        ROOT::EnableImplicitMT(N_THREADS);

        TChain chain("EventNtuple/ntuple");

        std::ifstream input(INPUT_FILE_LIST);
        if (!input) {
            throw std::runtime_error(
                std::string("Cannot open file list: ") + INPUT_FILE_LIST);
        }

        std::string rootPath;
        int nAdded = 0;

        while (std::getline(input, rootPath)) {
            const auto first = rootPath.find_first_not_of(" \t\r\n");

            if (first == std::string::npos || rootPath[first] == '#') {
                continue;
            }

            const auto last = rootPath.find_last_not_of(" \t\r\n");
            rootPath = rootPath.substr(first, last - first + 1);

            const int added = chain.Add(rootPath.c_str());

            if (added == 0) {
                std::cerr << "WARNING: failed to add file: "
                          << rootPath << '\n';
            } else {
                nAdded += added;
                std::cout << "Adding file: " << rootPath << '\n';
            }
        }

        if (nAdded == 0) {
            throw std::runtime_error(
                std::string("No ROOT files added from ") + INPUT_FILE_LIST);
        }

        std::cout << "Number of files in chain: "
                  << chain.GetListOfFiles()->GetEntries() << '\n';

        initializeS1Histograms();

        if (DO_S23) initializeMode(modeS23);
        if (DO_S234) initializeMode(modeS234);
        for (auto* mode : combinationModes()) {
            if ((mode == &modeS23All && DO_S23) || (mode != &modeS23All && DO_S234))
                initializeMode(*mode);
        }

        ROOT::RDataFrame dataFrame(chain);
        slotDiagnostics.resize(dataFrame.GetNSlots());
        combinationSlots.resize(dataFrame.GetNSlots());

        const auto start = std::chrono::steady_clock::now();

        dataFrame.ForeachSlot(
            efficiency,
            {"event", "run", "subrun", "crvcoincs"});

        const double seconds =
            std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start).count();

        const auto diagnosticsStart = std::chrono::steady_clock::now();
        aggregateDiagnostics();
        aggregateCombinations();
        copyNoTrackQualityBaselines();
        if (DO_S234) writeS1234Multiplicity();
        writeDenominatorComparison();
        const double diagnosticsSeconds =
            std::chrono::duration<double>(
                std::chrono::steady_clock::now() - diagnosticsStart).count();

        std::cout << "\nPRINTING THRESHOLD SUMMARIES:\n";

#ifdef EFFICIENCY_DEBUG_CLEANUP
        std::cerr << "[cleanup] finalizing modes\n";
#endif
        if (DO_S23) finishMode(modeS23);
        if (DO_S234) finishMode(modeS234);
        for (auto* mode : combinationModes()) {
            if ((mode == &modeS23All && DO_S23) || (mode != &modeS23All && DO_S234))
                finishMode(*mode);
        }
        if (DO_S23)
            writeCombinationOverlay(modeS23, modeS23All, "S23_timeOnly", "Time only; no quality cuts");
        if (DO_S234) {
            writeCombinationOverlay(modeS234Merged, modeS234All, "S234_timeOnly", "Time only; no quality cuts");
            writeCombinationOverlay(modeS234, modeS234AllNominal, "S234_nominal",
                                    "Valid d#leq100; components also unambiguous");
            writeInefficiency(modeS234NoTrkQual);
            writeInefficiency(modeS234AllNoTrkQual);
            writeInefficiency(modeS234TrkQual);
            writeInefficiency(modeS234AllTrkQual);
            writeCombinationOverlay(
                modeS234NoTrkQual, modeS234AllNoTrkQual,
                "S234_noTrkQual_uniqueVsAllCombinations",
                "noTrkQual: merged unique components vs all raw tuples; S1 response");
            writeCombinationOverlay(
                modeS234TrkQual, modeS234AllTrkQual,
                "S234_trkQual_uniqueVsAllCombinations",
                "trkQual: merged unique components vs all raw tuples; S1 response; " +
                    trackQualityPolicyDescription());
        }
        if (DO_S234) {
            writeS234Stability();
            writeS234TrackQuality();
            writeS234LineFitQuality();
	    writeS234VetoEfficiencyVsQ();
            writeS234TimeConsistency();
        }

        const long long events = totalEvents.load();

        std::cout << "\nTotal number of events: " << events
                  << "\nEvent-loop time: " << seconds << " seconds\n"
                  << "Diagnostic aggregation time: " << diagnosticsSeconds << " seconds\n";

        if (seconds > 0.0) {
            std::cout << "Processing rate: "
                      << events / seconds << " events/second\n";
        }

#ifdef EFFICIENCY_DEBUG_CLEANUP
        std::cerr << "[cleanup] entering final S1 plots\n";
#endif
        makeS1Plots();

#ifdef EFFICIENCY_DEBUG_CLEANUP
        std::cerr << "[cleanup] S1 canvases destroyed; leaving main scope\n";
#endif
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "ERROR: " << error.what() << '\n';
        return 1;
    }
}
#endif // EFFICIENCY_V5_NO_MAIN
