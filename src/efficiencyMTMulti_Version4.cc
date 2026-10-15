#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TChain.h>
#include <TEfficiency.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TPad.h>
#include <TROOT.h>
#include <TString.h>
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
#include <memory>
#include <mutex>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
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

// Disable for timing runs if you do not need failure dumps.
constexpr bool WRITE_DEBUG_FAILS = true;

// Zero lets ROOT choose the thread count.
constexpr unsigned int N_THREADS = 0;

constexpr const char* INPUT_FILE_LIST = "ntuples125026.txt";
constexpr const char* PLOT_DIR = "../../plots/efficiency";

static_assert(STEP_PE > 0);
static_assert(MAX_PE_THRESHOLD >= MIN_PE_THRESHOLD);
static_assert(MIN_LAYERS >= 1 && MIN_LAYERS <= N_LAYERS);

const std::string GREEN = "\033[32m";
const std::string RED = "\033[31m";
const std::string RESET = "\033[0m";

using Hits = std::vector<mu2e::CrvHitInfoReco>;
using Counts = std::array<long long, N_KEYS>;

std::array<int, N_KEYS> keyList{};

std::atomic<long long> totalEvents{0};

std::mutex hMutex;
std::mutex accumMutex;
std::mutex fileMutex;

// ==========================
// HISTOGRAMS
// ==========================
TH1D* hS1PEs = nullptr;
TH1D* hS1SidePEs = nullptr;
TH1D* hS1SidePEsZoom = nullptr;
TH1D* hEachS1SidePEs[N_LAYERS][2]{};
TH1D* hEachS1SidePEsZoom[N_LAYERS][2]{};

// Shared branch buffers: protected by fileMutex.
Long64_t tRun = 0, tSubrun = 0, tEvent = 0;
Int_t tSectorType = 0;
Double_t tTime = 0.0, tPE = 0.0;
Double_t tSidePE[8]{};

struct AnalysisMode {
    std::string prefix;
    std::string description;

    long long totalCandidates = 0;

    Counts passCombined{};
    Counts passSide0{};
    Counts passSide1{};

    Counts failCombined{};
    Counts failSide0{};
    Counts failSide1{};

    TH1D* tracksPerEvent = nullptr;

    std::unique_ptr<TFile> debugFile;
    TTree* debugTree = nullptr;
    std::ofstream debugText;

    AnalysisMode(const char* p, const char* d)
        : prefix(p), description(d)
    {}
};

AnalysisMode modeS23("S23", "S2/S3");
AnalysisMode modeS234("S234", "S2/S3/S4");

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
    return std::fabs(a - b) <= window;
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

static std::vector<Candidate> buildCandidatesS23(const Hits& hits)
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

    return mergeCoincidences(pairs, MAX_TIME_DIFF_S2S3);
}

static std::vector<Candidate> buildCandidatesS234(const Hits& hits)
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
                const float tMin = std::min({t2, t3, t4});
                const float tMax = std::max({t2, t3, t4});

                if (tMax - tMin <= MAX_TIME_DIFF_S234) {
                    triplets.push_back({{i2, i3, i4}, {t2, t3, t4}});
                }
            }
        }
    }

    return mergeCoincidences(triplets, MAX_TIME_DIFF_S234);
}

// ==========================
// S1 CACHE: BUILT ONCE/EVENT
// ==========================
struct S1CachedHit {
    float time;

    // Highest passing PE threshold for each side.
    float limitSide0;
    float limitSide1;
};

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
        values[layer] = std::isnan(pe)
            ? -std::numeric_limits<float>::infinity()
            : pe;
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

        cache.push_back({
            hit.time,
            sideThresholdLimit(hit, 0),
            sideThresholdLimit(hit, 1)
        });
    }

    return cache;
}

struct CandidateResponse {
    float side0 = -std::numeric_limits<float>::infinity();
    float side1 = -std::numeric_limits<float>::infinity();
};

// Scans cached S1 hits once per candidate, independent of N_KEYS.
static CandidateResponse evaluateCandidate(
    const Candidate& candidate,
    const std::vector<S1CachedHit>& cache)
{
    CandidateResponse response;

    for (const auto& hit : cache) {
        // Same time selection as the original implementation.
        if (std::fabs(hit.time - candidate.tMin) > MAX_TIME_DIFF_S1) {
            continue;
        }
        if (std::fabs(hit.time - candidate.tMax) > MAX_TIME_DIFF_S1) {
            continue;
        }

        response.side0 = std::max(response.side0, hit.limitSide0);
        response.side1 = std::max(response.side1, hit.limitSide1);
    }

    return response;
}

// ==========================
// INITIALIZATION
// ==========================
static void initializeMode(AnalysisMode& mode)
{
    mode.tracksPerEvent = new TH1D(
        ("hTracksPerEvent" + mode.prefix).c_str(),
        ("Unique " + mode.description +
         " Candidates per Event;N_{cand};Events").c_str(),
        20, -0.5, 19.5);

    if (!WRITE_DEBUG_FAILS) return;

    const std::string stem = "ineffEvents_" + mode.prefix;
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
    const std::vector<const Candidate*>& failures,
    const Hits& hits,
    int run, int subrun, int event)
{
    if (!WRITE_DEBUG_FAILS || failures.empty()) return;

    // Both modes share the branch buffers.
    std::lock_guard<std::mutex> lock(fileMutex);

    for (const Candidate* candidate : failures) {
        mode.debugText
            << "RUN " << run
            << ", SUBRUN " << subrun
            << ", EVENT " << event
            << " [" << mode.prefix << "]\n"
            << "\tTIME WINDOW: ["
            << candidate->tMin << ", " << candidate->tMax << "]\n";

        std::vector<int> indices = candidate->s2Indices;
        indices.insert(indices.end(),
                       candidate->s3Indices.begin(),
                       candidate->s3Indices.end());
        indices.insert(indices.end(),
                       candidate->s4Indices.begin(),
                       candidate->s4Indices.end());
        sortUnique(indices);

        for (const int index : indices) {
            const auto& hit = hits.at(index);

            tRun = run;
            tSubrun = subrun;
            tEvent = event;
            tSectorType = hit.sectorType;
            tTime = hit.time;
            tPE = hit.PEs;

            std::copy(
                hit.sidePEsPerLayer.begin(),
                hit.sidePEsPerLayer.end(),
                tSidePE);

            if (mode.debugTree->Fill() < 0) {
                throw std::runtime_error(
                    "Failed to fill debug tree for " + mode.prefix);
            }

            mode.debugText
                << "\t SECTOR TYPE: " << hit.sectorType
                << ", TIME: " << hit.time
                << ", PE: " << hit.PEs
                << ", SIDEPEsPERLAYER: [";

            for (int j = 0; j < 8; ++j) {
                if (j != 0) mode.debugText << ", ";
                mode.debugText << hit.sidePEsPerLayer[j];
            }

            // Do not flush after every line.
            mode.debugText << "]\n";
        }
    }
}

// ==========================
// OPTIMIZED MODE EVALUATION
// ==========================
static void processCandidates(
    AnalysisMode& mode,
    const std::vector<Candidate>& candidates,
    const std::vector<S1CachedHit>& cache,
    const Hits& hits,
    int run, int subrun, int event)
{
    if (candidates.empty()) return;

    Counts localCombined{};
    Counts localSide0{};
    Counts localSide1{};

    std::vector<const Candidate*> failures;

    for (const auto& candidate : candidates) {
        const CandidateResponse response =
            evaluateCandidate(candidate, cache);

        // Only inexpensive comparisons remain inside this loop.
        for (int i = 0; i < N_KEYS; ++i) {
            const bool pass0 = response.side0 >= keyList[i];
            const bool pass1 = response.side1 >= keyList[i];

            localSide0[i] += pass0;
            localSide1[i] += pass1;
            localCombined[i] += (pass0 || pass1);
        }

        // Reuse the same response for debug selection.
        if (WRITE_DEBUG_FAILS &&
            !(response.side0 >= keyList.front() ||
              response.side1 >= keyList.front())) {
            failures.push_back(&candidate);
        }
    }

    const long long nCandidates =
        static_cast<long long>(candidates.size());

    {
        std::lock_guard<std::mutex> lock(accumMutex);

        mode.totalCandidates += nCandidates;

        for (int i = 0; i < N_KEYS; ++i) {
            mode.passCombined[i] += localCombined[i];
            mode.passSide0[i] += localSide0[i];
            mode.passSide1[i] += localSide1[i];

            mode.failCombined[i] += nCandidates - localCombined[i];
            mode.failSide0[i] += nCandidates - localSide0[i];
            mode.failSide1[i] += nCandidates - localSide1[i];
        }
    }

    dumpFailures(mode, failures, hits, run, subrun, event);
}

// ==========================
// EVENT LOOP
// ==========================
static void efficiency(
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
    std::vector<Candidate> candidatesS234;

    if (DO_S23) candidatesS23 = buildCandidatesS23(recoHits);
    if (DO_S234) candidatesS234 = buildCandidatesS234(recoHits);

    {
        std::lock_guard<std::mutex> lock(hMutex);

        if (DO_S23) {
            modeS23.tracksPerEvent->Fill(candidatesS23.size());
        }
        if (DO_S234) {
            modeS234.tracksPerEvent->Fill(candidatesS234.size());
        }
    }

    if (candidatesS23.empty() && candidatesS234.empty()) return;

    // Exactly one cache, shared by both analyses for this event.
    const auto cache = buildS1Cache(recoHits);

    if (DO_S23) {
        processCandidates(
            modeS23, candidatesS23, cache,
            recoHits, run, subrun, event);
    }

    if (DO_S234) {
        processCandidates(
            modeS234, candidatesS234, cache,
            recoHits, run, subrun, event);
    }
}

// ==========================
// SUMMARIES AND PLOTS
// ==========================
static std::string plotPath(const std::string& filename)
{
    return (std::filesystem::path(PLOT_DIR) / filename).string();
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
                    << efficiency << RESET << '\n';
            };

        std::cout << "---- KEY " << keyList[i] << " PE ----\n";
        printSide("SIDE 0", mode.passSide0[i]);
        printSide("SIDE 1", mode.passSide1[i]);
        printSide("COMBINED", mode.passCombined[i]);

        std::cout << "\tFAILED CANDIDATES: "
                  << mode.failCombined[i] << "\n\n";
    }

    std::cout << "Total unique " << mode.description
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

    combined.SetTitle(
        (prefix + ";Threshold (PE);Efficiency").c_str());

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

    TCanvas canvas(("c_" + prefix).c_str(), "", 800, 600);

    combined.Draw("AP");
    canvas.Update();
    side0.Draw("P SAME");
    side1.Draw("P SAME");

    TLegend legend(0.65, 0.15, 0.9, 0.35);
    legend.AddEntry(&combined, "Combined", "lep");
    legend.AddEntry(&side0, "Side 0", "lep");
    legend.AddEntry(&side1, "Side 1", "lep");
    legend.Draw();

    canvas.SaveAs(plotPath(prefix + "_thresholdEff.pdf").c_str());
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
         " Failed Candidates;Threshold (PE);Failed Candidates").c_str());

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

    TLegend legend(0.65, 0.72, 0.9, 0.9);
    legend.AddEntry(&combined, "Combined", "lep");
    legend.AddEntry(&side0, "Side 0", "lep");
    legend.AddEntry(&side1, "Side 1", "lep");
    legend.Draw();

    canvas.SaveAs(
        plotPath(mode.prefix + "_thresholdFailedEvents.pdf").c_str());
}

static void makeTracksPlot(const AnalysisMode& mode)
{
    TCanvas canvas(
        ("cTracksPerEvent" + mode.prefix).c_str(), "", 800, 600);

    canvas.SetLogy();
    mode.tracksPerEvent->SetLineColor(kBlack);
    mode.tracksPerEvent->Draw("HIST");

    canvas.SaveAs(
        plotPath("uniqueTracksPerEvent_" + mode.prefix + ".pdf").c_str());
}

static void makeS1Plots()
{
    std::cout << "hS1PEs Entries = "
              << hS1PEs->GetEntries() << '\n';

    {
        TCanvas canvas("cS1PEs", "", 800, 600);
        canvas.SetLogy();
        hS1PEs->Draw();
        canvas.SaveAs(plotPath("sector1PEs.pdf").c_str());
    }

    {
        TCanvas canvas("cS1SidePEs", "", 1600, 600);
        canvas.Divide(2, 1);

        canvas.cd(1);
        gPad->SetLogy();
        hS1SidePEs->Draw();

        canvas.cd(2);
        gPad->SetLogy();
        hS1SidePEsZoom->GetXaxis()->SetRangeUser(0, 50);
        hS1SidePEsZoom->Draw();

        canvas.SaveAs(
            plotPath("sector1SidePEsPerLayer.pdf").c_str());
    }

    {
        TCanvas canvas("cS1EachS1SidePEs", "", 1000, 2400);
        canvas.Divide(2, N_LAYERS);

        // Keep legends alive until the canvas has been saved.
        std::vector<std::unique_ptr<TLegend>> legends;

        for (int layer = 0; layer < N_LAYERS; ++layer) {
            canvas.cd(2 * layer + 1);
            gPad->SetLogy();

            auto* side0 = hEachS1SidePEs[layer][0];
            auto* side1 = hEachS1SidePEs[layer][1];

            side0->SetLineColor(kBlue);
            side1->SetLineColor(kRed);

            side0->Draw();
            side1->Draw("SAME");

            auto legend =
                std::make_unique<TLegend>(0.65, 0.75, 0.9, 0.9);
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
        }

        canvas.SaveAs(plotPath("s1SidePEsCoinc.pdf").c_str());
    }
}

static void finishMode(AnalysisMode& mode)
{
    if (mode.debugFile) {
        mode.debugFile->cd();

        if (mode.debugTree->Write() <= 0) {
            throw std::runtime_error(
                "Failed to write debug tree for " + mode.prefix);
        }

        mode.debugFile->Close();
        mode.debugTree = nullptr;
        mode.debugText.close();
        gROOT->cd();
    }

    printSummary(mode);

    if (mode.totalCandidates > 0) {
        makeEfficiencyPlot(mode);
    } else {
        std::cerr << "WARNING: no " << mode.description
                  << " candidates; skipping efficiency plot.\n";
    }

    makeFailurePlot(mode);
    makeTracksPlot(mode);
}

// ==========================
// MAIN
// ==========================
int main()
{
    try {
        gROOT->SetBatch(true);

        // Histograms must not belong to a debug output file.
        TH1::AddDirectory(false);

        for (int i = 0; i < N_KEYS; ++i) {
            keyList[i] = MIN_PE_THRESHOLD + i * STEP_PE;
        }

        std::filesystem::create_directories(PLOT_DIR);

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

        ROOT::RDataFrame dataFrame(chain);

        const auto start = std::chrono::steady_clock::now();

        dataFrame.Foreach(
            efficiency,
            {"event", "run", "subrun", "crvcoincs"});

        const double seconds =
            std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start).count();

        std::cout << "\nPRINTING THRESHOLD SUMMARIES:\n";

        if (DO_S23) finishMode(modeS23);
        if (DO_S234) finishMode(modeS234);

        const long long events = totalEvents.load();

        std::cout << "\nTotal number of events: " << events
                  << "\nEvent-loop time: " << seconds << " seconds\n";

        if (seconds > 0.0) {
            std::cout << "Processing rate: "
                      << events / seconds << " events/second\n";
        }

        makeS1Plots();

        return 0;
    } catch (const std::exception& error) {
        std::cerr << "ERROR: " << error.what() << '\n';
        return 1;
    }
}