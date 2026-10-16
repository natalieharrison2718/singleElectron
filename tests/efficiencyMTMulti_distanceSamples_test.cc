// Synthetic, data-free checks using the existing ROOT test convention:
// g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
//   tests/efficiencyMTMulti_distanceSamples_test.cc $(root-config --libs) \
//   -o /tmp/efficiency_distance_test && /tmp/efficiency_distance_test
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"
#include <unistd.h>

namespace {
int failures = 0;
#define CHECK(condition) \
    do { if (!(condition)) { ++failures; \
        std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; } } while (false)

Hits eventHits(float residual, int side = -1, float pe = 0)
{
    Hits hits(3);
    for (int i = 0; i < 3; ++i) {
        hits[i].sectorType = i + 2;
        hits[i].pos = XYZVectorF((i - 1) * 300, i == 1 ? residual : 0, 0);
        hits[i].time = i;
    }
    if (side >= 0) {
        mu2e::CrvHitInfoReco s1{};
        s1.sectorType = 1;
        s1.time = 1;
        for (int layer = 0; layer < MIN_LAYERS; ++layer)
            s1.sidePEsPerLayer[2 * layer + side] = pe;
        hits.push_back(s1);
    }
    return hits;
}

void checkOutput(const AnalysisMode& mode, long long total, long long passes)
{
    TFile root(plotPath(mode.prefix + "_inefficiencyVsPE.root").c_str());
    auto* population = root.Get<TNamed>("candidatePopulation");
    CHECK(population && std::string(population->GetTitle()) == mode.description);
    auto* tree = root.Get<TTree>("inefficiency");
    CHECK(tree && tree->GetEntries() == (6 + 3 * N_LAYERS) * N_KEYS);
    if (tree) {
        Long64_t n = -1, p = -1;
        tree->SetBranchAddress("total", &n);
        tree->SetBranchAddress("passes", &p);
        tree->GetEntry(0);
        CHECK(n == total && p == passes);
        tree->ResetBranchAddresses();
    }
    std::ifstream notes(plotPath(mode.prefix + "_inefficiencyVsPE.txt"));
    const std::string text((std::istreambuf_iterator<char>(notes)), {});
    CHECK(text.find(mode.description) != std::string::npos);
    CHECK(text.find("Line-fit Q cut: none. Time-fit cut: none.") != std::string::npos);
    CHECK(std::filesystem::file_size(plotPath(mode.prefix + "_thresholdEff.pdf")) > 0);
    CHECK(std::filesystem::file_size(
        plotPath(mode.prefix + "_inefficiencyVsPE_singleLayer_logy.pdf")) > 0);
}
} // namespace

int main()
{
    namespace fs = std::filesystem;
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    initializeThresholds();
    const auto previous = fs::current_path();
    const auto base = fs::temp_directory_path() /
        ("s234_distance_" + std::to_string(getpid()));
    fs::create_directories(base / "run" / "dir");
    fs::current_path(base / "run" / "dir");
    fs::create_directories(PLOT_DIR);
    initializeS1Histograms();
    for (auto* mode : {&modeS23, &modeS234, &modeS234NoCut, &modeS234DistanceLT100})
        initializeMode(*mode);
    slotDiagnostics.resize(2);

    efficiency(0, 0, 1, 2, eventHits(0, 0, 8));
    efficiency(0, 1, 1, 2, eventHits(99, 1, 10));
    efficiency(1, 2, 1, 2, eventHits(100));
    efficiency(1, 3, 1, 2, eventHits(101));
    // Invalid fit metrics are diagnostic only, not additional sample cuts.
    slotDiagnostics[1].s234.back().time.valid = false;
    slotDiagnostics[1].s234.back().time.fixedSpeedValid = false;
    slotDiagnostics[1].s234.back().lineFitQMM2 = std::numeric_limits<double>::quiet_NaN();
    efficiency(0, 4, 1, 2, eventHits(std::numeric_limits<float>::quiet_NaN()));
    auto ambiguous = eventHits(0);
    ambiguous.push_back(ambiguous.front());
    efficiency(1, 5, 1, 2, ambiguous);
    efficiency(0, 6, 1, 2, {});

    CHECK(modeS234.tracksPerEvent->GetBinContent(
        modeS234.tracksPerEvent->FindBin(1)) == 3);
    CHECK(modeS234NoCut.tracksPerEvent->GetBinContent(
        modeS234NoCut.tracksPerEvent->FindBin(1)) == 4);
    CHECK(modeS234DistanceLT100.tracksPerEvent->GetBinContent(
        modeS234DistanceLT100.tracksPerEvent->FindBin(1)) == 2);
    aggregateDiagnostics();
    CHECK(modeS234.totalCandidates == 3);
    CHECK(modeS234NoCut.totalCandidates == 4);
    CHECK(modeS234DistanceLT100.totalCandidates == 2);
    CHECK(modeS23.totalCandidates == 6);
    CHECK(modeS23.passCombined.front() == 2);
    CHECK(s234Stability.reference.retained == 4);
    CHECK(s234Stability.trackQuality.passNominal == 3);
    CHECK(s234Stability.invalidLineFit == 1 && s234Stability.invalidTime == 1);
    CHECK(s234Stability.invalidCoordinates == 1 && s234Stability.ambiguous == 1);
    for (auto* mode : {&modeS234, &modeS234NoCut, &modeS234DistanceLT100}) {
        CHECK(mode->passCombined[0] == 2 && mode->passCombined[1] == 1);
        CHECK(mode->passCombined[2] == 0);
        validateLayerResponse(*mode);
        finishMode(*mode);
    }
    CHECK(efficiencyAt8PELabel(modeS234, modeS234.passCombined).find("66.67%") !=
          std::string::npos);
    CHECK(efficiencyAt8PELabel(modeS234NoCut, modeS234NoCut.passCombined).find("50.00%") !=
          std::string::npos);
    CHECK(efficiencyAt8PELabel(modeS234DistanceLT100,
                              modeS234DistanceLT100.passCombined).find("100.00%") !=
          std::string::npos);
    CHECK(efficiencyAt8PELabel(modeS23, modeS23.passCombined).empty());
    AnalysisMode empty("EMPTY", "empty sample");
    CHECK(efficiencyAt8PELabel(empty, empty.passCombined).find("NA") != std::string::npos);
    writeInefficiency(empty);
    checkOutput(modeS234, 3, 2);
    checkOutput(modeS234NoCut, 4, 2);
    checkOutput(modeS234DistanceLT100, 2, 2);

    TFile debug(plotPath("ineffEvents_S234.root").c_str());
    auto* debugTree = debug.Get<TTree>("ineffEventsS234");
    CHECK(debugTree && debugTree->GetEntries() == 6); // 100 and 101 mm, three hits each.
    CHECK(debugTree && debugTree->GetBranch("residualMM"));
    debug.Close();
    // Exercise the unchanged legacy consistency checks and reference Q diagnostic.
    writeS234Stability();
    writeS234TrackQuality();
    writeS234TimeConsistency();
    writeS234VetoEfficiencyVsQ();
    ++modeS234.totalCandidates;
    bool threw = false;
    try { writeS234S1Diagnostics(s234Stability); }
    catch (const std::runtime_error&) { threw = true; }
    CHECK(threw);
    --modeS234.totalCandidates;
    finishMode(modeS23);
    for (auto* mode : {&modeS23, &modeS234, &modeS234NoCut, &modeS234DistanceLT100}) {
        CHECK(mode->tracksPerEvent->GetEntries() == 7);
        delete mode->tracksPerEvent;
        mode->tracksPerEvent = nullptr;
    }
    fs::current_path(previous);
    fs::remove_all(base);
    if (failures) return 1;
    std::cout << "All S234 distance sample checks passed\n";
}
