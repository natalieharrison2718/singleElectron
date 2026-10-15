// Synthetic, data-free checks of the Version5 S1 layer-response bookkeeping
// and normalized inefficiency outputs. Build and run from the repository top:
//   g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
//       tests/efficiencyMTMulti_Version5_inefficiency_test.cc \
//       $(root-config --libs) -o /tmp/v5_ineff_test && /tmp/v5_ineff_test
// Output files are written under a temporary directory, not the repository.
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti_Version5.cc"

#include <unistd.h>

namespace {

int failures = 0;

#define CHECK(condition)                                                     \
    do {                                                                     \
        if (!(condition)) {                                                  \
            ++failures;                                                      \
            std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; \
        }                                                                    \
    } while (false)

using SidePE = std::array<float, 2 * N_LAYERS>;

mu2e::CrvHitInfoReco makeHit(int sector, float time, const SidePE& sidePE = {})
{
    mu2e::CrvHitInfoReco hit;
    hit.sectorType = sector;
    hit.time = time;
    hit.PEs = 0;
    for (int j = 0; j < 2 * N_LAYERS; ++j) hit.sidePEsPerLayer[j] = sidePE[j];
    return hit;
}

// sidePEsPerLayer[2 * layer + side] = pe for each listed layer.
SidePE layers(int side, std::initializer_list<int> passing, float pe)
{
    SidePE values{};
    for (const int layer : passing) values[2 * layer + side] = pe;
    return values;
}

Candidate window(float tMin, float tMax)
{
    Candidate candidate;
    candidate.s2Indices = {0};
    candidate.s3Indices = {1};
    candidate.tMin = tMin;
    candidate.tMax = tMax;
    return candidate;
}

CandidateResponse respond(const Hits& hits, float tMin = 0.0f, float tMax = 10.0f)
{
    return evaluateCandidate(window(tMin, tMax), buildS1Cache(hits));
}

bool nominalSide(const CandidateResponse& r, int side, int threshold)
{
    return (side == 0 ? r.side0 : r.side1) >= threshold;
}

void testThresholdEqualityAndSideIndexing()
{
    // Only layer 2, side 1 is set: index 2 * 2 + 1 = 5.
    SidePE values{};
    values[5] = 8.0f;
    const auto r = respond({makeHit(1, 5.0f, values)});
    CHECK(layerSidePasses(r, 2, 1, 8));   // PE == threshold passes
    CHECK(!layerSidePasses(r, 2, 1, 9));
    CHECK(!layerSidePasses(r, 2, 0, 8));  // other side of the same layer
    for (int layer : {0, 1, 3}) {
        CHECK(!layerSidePasses(r, layer, 0, 8));
        CHECK(!layerSidePasses(r, layer, 1, 8));
    }
    CHECK(atLeastOneLayerPasses(r, 1, 8));
    CHECK(!atLeastOneLayerPasses(r, 0, 8));
    CHECK(!nominalSide(r, 0, 8) && !nominalSide(r, 1, 8));
}

void testNoS1AndOutOfTime()
{
    const auto none = respond({makeHit(2, 0.0f), makeHit(3, 1.0f)});
    CHECK(none.s1Coincidences == 0);
    CHECK(classifyS1(none, MIN_PE_THRESHOLD) == S1Outcome::no_s1_coincidence);
    for (int j = 0; j < 2 * N_LAYERS; ++j) {
        CHECK(std::isinf(none.layerSide[j]) && none.layerSide[j] < 0);
    }
    CHECK(!atLeastOneLayerPasses(none, 0, MIN_PE_THRESHOLD));
    CHECK(!atLeastOneLayerPasses(none, 1, MIN_PE_THRESHOLD));

    // Within MAX_TIME_DIFF_S1 of tMin but not of tMax: incompatible.
    const auto late = respond({makeHit(1, 0.0f, layers(0, {0, 1, 2, 3}, 100.0f))},
                              0.0f, MAX_TIME_DIFF_S1 + 1.0f);
    CHECK(late.s1Coincidences == 1 && late.timeCompatibleS1 == 0);
    CHECK(classifyS1(late, MIN_PE_THRESHOLD) == S1Outcome::no_time_compatible_s1);
    CHECK(!atLeastOneLayerPasses(late, 0, MIN_PE_THRESHOLD));
    CHECK(!layerSidePasses(late, 0, 0, MIN_PE_THRESHOLD));
}

void testDifferentHitsDoNotPoolLayers()
{
    // Hit A: side-0 layers 0,1; hit B: side-0 layers 2,3. All four layer
    // maxima pass, but no single coincidence has MIN_LAYERS layers.
    static_assert(MIN_LAYERS >= 3, "Pooling test assumes MIN_LAYERS >= 3");
    const auto r = respond({makeHit(1, 2.0f, layers(0, {0, 1}, 50.0f)),
                            makeHit(1, 3.0f, layers(0, {2, 3}, 50.0f))});
    CHECK(r.timeCompatibleS1 == 2);
    for (int layer = 0; layer < N_LAYERS; ++layer) CHECK(layerSidePasses(r, layer, 0, 50));
    CHECK(atLeastOneLayerPasses(r, 0, 50));
    CHECK(!nominalSide(r, 0, MIN_PE_THRESHOLD));
    CHECK(classifyS1(r, MIN_PE_THRESHOLD) == S1Outcome::insufficient_layers_above_threshold);
}

void testSidesFromDifferentHits()
{
    // Existing semantics: each side may be satisfied by a different
    // coincidence, and combined = side0 OR side1.
    const auto r = respond({makeHit(1, 2.0f, layers(0, {0, 1, 2}, 50.0f)),
                            makeHit(1, 3.0f, layers(1, {1, 2, 3}, 20.0f))});
    CHECK(nominalSide(r, 0, 50) && !nominalSide(r, 1, 50));
    CHECK(nominalSide(r, 1, 20));
    CHECK(classifyS1(r, 50) == S1Outcome::pass);
    CHECK(layerSidePasses(r, 0, 0, 50) && !layerSidePasses(r, 0, 1, 8));
    CHECK(layerSidePasses(r, 3, 1, 20) && !layerSidePasses(r, 3, 0, 8));
}

void testNaN()
{
    const float nan = std::numeric_limits<float>::quiet_NaN();
    SidePE values = layers(0, {0, 1, 2}, 50.0f);
    values[2 * 3 + 0] = nan;
    values[2 * 0 + 1] = nan;
    const auto r = respond({makeHit(1, 1.0f, values)});
    CHECK(nominalSide(r, 0, 50));            // three finite layers still pass
    CHECK(!layerSidePasses(r, 3, 0, -1000)); // NaN never passes
    CHECK(!layerSidePasses(r, 0, 1, -1000));

    SidePE twoNaN = layers(0, {0, 1}, 50.0f);
    twoNaN[2 * 2] = nan;
    twoNaN[2 * 3] = nan;
    const auto r2 = respond({makeHit(1, 1.0f, twoNaN)});
    CHECK(!nominalSide(r2, 0, -1000));
    CHECK(atLeastOneLayerPasses(r2, 0, 50));
}

void testAggregationAndReconciliation()
{
    AnalysisMode mode("TEST", "synthetic");
    std::vector<CandidateResponse> responses{
        respond({}),                                                   // no S1
        respond({makeHit(1, 1.0f, layers(0, {0, 1, 2, 3}, 30.0f))}),  // 4/4 side0
        respond({makeHit(1, 1.0f, layers(1, {2}, 100.0f))}),          // 1 layer side1
        respond({makeHit(1, 2.0f, layers(0, {0, 1}, 60.0f)),          // pooled layers
                 makeHit(1, 3.0f, layers(0, {2, 3}, 60.0f))}),
        respond({makeHit(1, 1.0f, layers(1, {0, 1, 3}, 12.0f)),       // 3/4 side1
                 makeHit(1, 1.0f, layers(0, {1}, 9.0f))}),
    };
    for (const auto& response : responses) {
        CandidateDiagnostic record{0, 0, 0, 0};
        record.response = response;
        processCandidates(mode, record);
    }
    CHECK(mode.totalCandidates == static_cast<long long>(responses.size()));
    bool threw = false;
    try {
        validateLayerResponse(mode);
    } catch (const std::exception& error) {
        threw = true;
        std::cerr << error.what() << '\n';
    }
    CHECK(!threw);

    for (int i = 0; i < N_KEYS; ++i) {
        const int t = keyList[i];
        long long n0 = 0, n1 = 0, nC = 0, a0 = 0, a1 = 0, aC = 0;
        std::array<std::array<long long, 3>, N_LAYERS> layer{};
        for (const auto& r : responses) {
            // Independent recomputation of the original nominal definition.
            const bool p0 = r.side0 >= t, p1 = r.side1 >= t;
            n0 += p0;
            n1 += p1;
            nC += p0 || p1;
            bool any0 = false, any1 = false;
            for (int l = 0; l < N_LAYERS; ++l) {
                const bool l0 = r.layerSide[2 * l] >= t, l1 = r.layerSide[2 * l + 1] >= t;
                layer[l][0] += l0 || l1;
                layer[l][1] += l0;
                layer[l][2] += l1;
                any0 = any0 || l0;
                any1 = any1 || l1;
            }
            a0 += any0;
            a1 += any1;
            aC += any0 || any1;
        }
        CHECK(mode.passSide0[i] == n0 && mode.passSide1[i] == n1 && mode.passCombined[i] == nC);
        CHECK(mode.failCombined[i] == mode.totalCandidates - nC);
        CHECK(mode.passAtLeastOne[0][i] == aC && mode.passAtLeastOne[1][i] == a0 &&
              mode.passAtLeastOne[2][i] == a1);
        for (int s = 0; s < 3; ++s) {
            CHECK(mode.passAtLeastOne[s][i] >= (s == 0 ? nC : s == 1 ? n0 : n1));
            for (int l = 0; l < N_LAYERS; ++l) {
                CHECK(mode.passLayer[l][s][i] == layer[l][s]);
                CHECK(mode.passLayer[l][s][i] <= mode.passAtLeastOne[s][i]);
            }
        }
    }
    // At the lowest threshold: the pooled-layers candidate passes 1/4 only.
    CHECK(mode.passCombined[0] == 2);
    CHECK(mode.passAtLeastOne[0][0] == 4);

    // Corrupted counts must be rejected.
    const auto saved = mode.passLayer[0][0];
    mode.passLayer[0][0][0] = mode.passAtLeastOne[0][0] + 1;
    threw = false;
    try {
        validateLayerResponse(mode);
    } catch (const std::exception&) {
        threw = true;
    }
    CHECK(threw);
    mode.passLayer[0][0] = saved;
}

void testIntervals()
{
    const auto allPass = inefficiencyPoint(50, 50);
    CHECK(allPass.failures == 0 && allPass.inefficiency == 0.0 && allPass.lower == 0.0);
    CHECK(allPass.upper > 0.0 && allPass.upper < 1.0);
    // Central interval: alpha/2 in the upper tail for k = 0.
    const double expected = 1.0 - std::pow((1.0 - INEFFICIENCY_CL) / 2.0, 1.0 / 50.0);
    CHECK(std::fabs(allPass.upper - expected) < 1e-9);

    const auto empty = inefficiencyPoint(0, 0);
    CHECK(std::isnan(empty.efficiency) && std::isnan(empty.inefficiency) &&
          std::isnan(empty.lower) && std::isnan(empty.upper));

    const auto some = inefficiencyPoint(1000, 990);
    CHECK(some.failures == 10 && std::fabs(some.inefficiency - 0.01) < 1e-15);
    CHECK(some.lower > 0.0 && some.lower < some.inefficiency && some.upper > some.inefficiency);
    // Flipped endpoints agree with the efficiency interval on passes.
    CHECK(std::fabs((1.0 - some.upper) -
                    TEfficiency::ClopperPearson(1000, 990, INEFFICIENCY_CL, false)) < 1e-12);
    CHECK(std::fabs((1.0 - some.lower) -
                    TEfficiency::ClopperPearson(1000, 990, INEFFICIENCY_CL, true)) < 1e-12);

    // Graph split: zero-failure points become upper limits, not epsilon values.
    AnalysisMode mode("G", "graph");
    mode.totalCandidates = 10;
    for (int i = 0; i < N_KEYS; ++i) mode.passCombined[i] = i < 3 ? 10 : 7;
    const auto series = responseSeries(mode);
    TGraphAsymmErrors measured;
    TGraph limits;
    fillInefficiencyGraphs(series.front(), mode.totalCandidates, 0.0, measured, limits);
    CHECK(limits.GetN() == 3 && measured.GetN() == N_KEYS - 3);
    CHECK(std::fabs(limits.GetY()[0] - inefficiencyPoint(10, 10).upper) < 1e-15);
    CHECK(std::fabs(measured.GetY()[0] - 0.3) < 1e-15);
    const auto range = inefficiencyRange(series, mode.totalCandidates);
    CHECK(range.first > 0.0 && range.first <= inefficiencyPoint(10, 7).lower);
    CHECK(range.first <= inefficiencyPoint(10, 10).upper);
}

std::size_t countLines(const std::filesystem::path& path)
{
    std::ifstream input(path);
    std::size_t lines = 0;
    for (std::string line; std::getline(input, line);) ++lines;
    return lines;
}

void testOutputs()
{
    namespace fs = std::filesystem;
    const fs::path base = fs::temp_directory_path() /
        ("v5_ineff_test_" + std::to_string(::getpid()));
    fs::create_directories(base / "run" / "dir");
    const fs::path previous = fs::current_path();
    fs::current_path(base / "run" / "dir");
    fs::create_directories(PLOT_DIR);

    AnalysisMode mode("SYNTH", "synthetic candidates");
    for (int c = 0; c < 200; ++c) {
        CandidateDiagnostic record{0, 0, c, c};
        const float pe = 8.0f + static_cast<float>(c); // all pass at 8 PE
        record.response = respond({makeHit(1, 1.0f, layers(c % 2, {0, 1, 2, c % 4}, pe))});
        processCandidates(mode, record);
    }
    AnalysisMode empty("EMPTY", "no candidates");
    writeInefficiency(mode);
    writeInefficiency(empty);

    const fs::path plots = fs::path(PLOT_DIR);
    const std::size_t rows = (3 + 3 + 3 * N_LAYERS) * N_KEYS + 1;
    for (const char* prefix : {"SYNTH", "EMPTY"}) {
        const std::string p = prefix;
        CHECK(countLines(plots / (p + "_inefficiencyVsPE.csv")) == rows);
        CHECK(fs::exists(plots / (p + "_inefficiencyVsPE.root")));
        CHECK(fs::exists(plots / (p + "_inefficiencyVsPE.txt")));
        CHECK(fs::exists(plots / (p + "_inefficiencyVsPE_atLeast3of4_logy.pdf")));
        CHECK(fs::exists(plots / (p + "_inefficiencyVsPE_singleLayer_logy.pdf")));
        CHECK(fs::exists(plots / (p + "_inefficiencyVsPE_atLeast1of4_vs_atLeast3of4_logy.pdf")));
    }
    std::ifstream emptyCSV(plots / "EMPTY_inefficiencyVsPE.csv");
    std::string header, row;
    std::getline(emptyCSV, header);
    std::getline(emptyCSV, row);
    CHECK(row.find("nan") != std::string::npos);
    CHECK(row.find("omitted_no_candidates") != std::string::npos);
    std::ifstream synthCSV(plots / "SYNTH_inefficiencyVsPE.csv");
    bool sawUpperLimit = false, sawLayerIndex = false;
    while (std::getline(synthCSV, row)) {
        sawUpperLimit = sawUpperLimit ||
            (row.find(",0,1,0,0,") != std::string::npos &&
             row.find("upper_limit") != std::string::npos);
        sawLayerIndex = sawLayerIndex || row.find("single_layer,1,3,side1,") != std::string::npos;
    }
    CHECK(sawUpperLimit);
    CHECK(sawLayerIndex);

    std::cout << "Synthetic outputs in " << fs::canonical(plots) << '\n';
    fs::current_path(previous);
}

} // namespace

int main()
{
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    initializeThresholds();

    testThresholdEqualityAndSideIndexing();
    testNoS1AndOutOfTime();
    testDifferentHitsDoNotPoolLayers();
    testSidesFromDifferentHits();
    testNaN();
    testAggregationAndReconciliation();
    testIntervals();
    testOutputs();

    if (failures != 0) {
        std::cerr << failures << " check(s) failed\n";
        return 1;
    }
    std::cout << "All Version5 inefficiency checks passed\n";
    return 0;
}
