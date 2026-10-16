// Synthetic batch plotting and shutdown checks, with no input dataset:
// g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
//   tests/efficiencyMTMulti_shutdown_test.cc $(root-config --libs) \
//   -o /tmp/efficiency_shutdown_test && /tmp/efficiency_shutdown_test
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"
#include <TError.h>
#include <unistd.h>

namespace {
int failures = 0;
#define CHECK(condition) \
    do { if (!(condition)) { ++failures; \
        std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; } } while (false)

void checkRootMessages(int level, Bool_t abort, const char* location, const char* message)
{
    if (level >= kWarning) ++failures;
    DefaultErrorHandler(level, abort, location, message);
}

void fillCounts(AnalysisMode& mode)
{
    mode.totalCandidates = 2;
    mode.passCombined.fill(1);
    mode.passSide0.fill(1);
    mode.passSide1.fill(1);
    mode.failCombined.fill(1);
    mode.failSide0.fill(1);
    mode.failSide1.fill(1);
    for (auto& counts : mode.passAtLeastOne) counts.fill(1);
    for (auto& layer : mode.passLayer) {
        for (auto& counts : layer) counts.fill(1);
    }
    mode.tracksPerEvent->Fill(1);
}

void checkOutput(const std::string& name)
{
    CHECK(std::filesystem::exists(plotPath(name)));
    if (std::filesystem::exists(plotPath(name))) {
        CHECK(std::filesystem::file_size(plotPath(name)) > 0);
    }
}
}

int main()
{
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    const auto previousHandler = SetErrorHandler(checkRootMessages);
    char directory[] = "/tmp/efficiency_shutdown_XXXXXX";
    const char* output = mkdtemp(directory);
    if (!output) return 1;
    selectionOptions.outputDir = output;
    initializeThresholds();

    // Own only the detached histograms created for this test.
    initializeS1Histograms();
    std::vector<std::unique_ptr<TH1D>> histograms;
    const auto own = [&](TH1D* histogram) {
        CHECK(histogram->GetDirectory() == nullptr);
        histogram->Fill(20);
        histograms.emplace_back(histogram);
    };
    own(hS1PEs);
    own(hS1SidePEs);
    own(hS1SidePEsZoom);
    for (int layer = 0; layer < N_LAYERS; ++layer) {
        for (int side = 0; side < 2; ++side) {
            own(hEachS1SidePEs[layer][side]);
            own(hEachS1SidePEsZoom[layer][side]);
        }
    }

    const int canvases = gROOT->GetListOfCanvases()->GetSize();
    for (int repeat = 0; repeat < 2; ++repeat) {
        // Exercise a global mode, so a retained TFile would survive to teardown.
        initializeMode(modeS23);
        std::unique_ptr<TH1D> tracks(modeS23.tracksPerEvent);
        fillCounts(modeS23);
        CHECK(modeS23.debugTree->Fill() >= 0);
        finishMode(modeS23);
        CHECK(!modeS23.debugFile);
        CHECK(!modeS23.debugTree);
        CHECK(!modeS23.debugText.is_open());
        CHECK(!gROOT->GetListOfFiles()->FindObject(
            plotPath("ineffEvents_S23.root").c_str()));
        {
            TFile saved(plotPath("ineffEvents_S23.root").c_str(), "READ");
            CHECK(!saved.IsZombie());
            auto* tree = saved.Get<TTree>("ineffEventsS23");
            CHECK(tree && tree->GetEntries() == 1);
        }
        checkOutput("S23_inefficiencyVsPE_atLeast3of4_logy.pdf");
        makeS1Plots();
        CHECK(gROOT->GetListOfCanvases()->GetSize() == canvases);
        modeS23.tracksPerEvent = nullptr;
    }

    // A file need not have a debug tree; finalization also tolerates repetition.
    AnalysisMode emptyTree("emptyTree", "synthetic missing-tree mode");
    auto tracks = std::make_unique<TH1D>("shutdownTracks", "", 2, 0, 2);
    emptyTree.tracksPerEvent = tracks.get();
    fillCounts(emptyTree);
    emptyTree.debugFile = std::make_unique<TFile>(
        plotPath("emptyTree.root").c_str(), "RECREATE");
    emptyTree.debugText.open(plotPath("emptyTree.txt"));
    finishMode(emptyTree);
    CHECK(!emptyTree.debugFile && !emptyTree.debugTree);
    CHECK(!emptyTree.debugText.is_open());
    finishMode(emptyTree);
    CHECK(gROOT->GetListOfCanvases()->GetSize() == canvases);

    checkOutput("sector1PEs.pdf");
    checkOutput("sector1SidePEsPerLayer.pdf");
    checkOutput("s1SidePEsCoinc.pdf");
    for (int layer = 0; layer < N_LAYERS; ++layer) {
        for (int side = 0; side < 2; ++side) {
            hEachS1SidePEs[layer][side] = nullptr;
            hEachS1SidePEsZoom[layer][side] = nullptr;
        }
    }
    hS1PEs = hS1SidePEs = hS1SidePEsZoom = nullptr;
    histograms.clear();
    std::filesystem::remove_all(output);
    SetErrorHandler(previousHandler);
    return failures ? 1 : 0;
}
